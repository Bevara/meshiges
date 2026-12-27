/*
 *			GPAC - Multimedia Framework C SDK
 *
 *  This file is part of GPAC / IGES reader filter.
 *
 *  It writes the surfaces of IGES files as STEP, for the filter that reads this one
 *  (meshstep) and cuts them into triangles; the filter that draws (mesh3d) comes
 *  next. The conversion (iges.c) has no GPAC dependency.
 */

#include <gpac/filters.h>
#include <gpac/constants.h>
#include <stdlib.h>
#include <string.h>

#include "iges.h"

typedef struct
{
	GF_FilterPid *ipid, *opid;
	Bool done;
} GF_IgesDmxCtx;

static GF_Err igesdmx_configure_pid(GF_Filter *filter, GF_FilterPid *pid, Bool is_remove)
{
	GF_IgesDmxCtx *ctx = (GF_IgesDmxCtx *)gf_filter_get_udta(filter);

	if (is_remove)
	{
		if (ctx->opid)
			gf_filter_pid_remove(ctx->opid);
		ctx->opid = ctx->ipid = NULL;
		return GF_OK;
	}
	if (!gf_filter_pid_check_caps(pid))
		return GF_NOT_SUPPORTED;

	ctx->ipid = pid;
	gf_filter_pid_set_framing_mode(pid, GF_TRUE);
	if (!ctx->opid)
		ctx->opid = gf_filter_pid_new(filter);
	if (!ctx->opid)
		return GF_OUT_OF_MEM;
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STREAM_TYPE, &PROP_UINT(GF_STREAM_FILE));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_FILE_EXT, &PROP_STRING("step"));
	return GF_OK;
}

static Bool igesdmx_process_event(GF_Filter *filter, const GF_FilterEvent *evt)
{
	return GF_FALSE;
}

static void free_text(GF_Filter *filter, GF_FilterPid *pid, GF_FilterPacket *pck)
{
	u32 size;
	free((void *)gf_filter_pck_get_data(pck, &size));
}

static GF_Err igesdmx_process(GF_Filter *filter)
{
	GF_IgesDmxCtx *ctx = (GF_IgesDmxCtx *)gf_filter_get_udta(filter);
	GF_FilterPacket *pck, *dst;
	const u8 *data;
	char *text = NULL;
	size_t len = 0;
	u32 size;
	int res;
	GF_Err e;

	if (ctx->done)
		return GF_EOS;
	pck = gf_filter_pid_get_packet(ctx->ipid);
	if (!pck)
	{
		if (!gf_filter_pid_is_eos(ctx->ipid))
			return GF_OK;
		gf_filter_pid_set_eos(ctx->opid);
		return GF_EOS;
	}
	data = gf_filter_pck_get_data(pck, &size);
	if (!data)
	{
		gf_filter_pid_drop_packet(ctx->ipid);
		return GF_IO_ERR;
	}
	ctx->done = GF_TRUE;
	res = iges_to_step(data, size, &text, &len);
	gf_filter_pid_drop_packet(ctx->ipid);
	if ((res == IGES_OK) && (len < 0x7FFFFFFF))
	{
		dst = gf_filter_pck_new_shared(ctx->opid, (u8 *)text, (u32)len, free_text);
		if (dst)
		{
			gf_filter_pck_set_framing(dst, GF_TRUE, GF_TRUE);
			gf_filter_pck_set_sap(dst, GF_FILTER_SAP_1);
			e = gf_filter_pck_send(dst);
		}
		else
		{
			free(text);
			e = GF_OUT_OF_MEM;
		}
		gf_filter_pid_set_eos(ctx->opid);
		return e ? e : GF_EOS;
	}
	free(text);
	GF_LOG(GF_LOG_ERROR, GF_LOG_CONTAINER, ("[IgesDmx] %s\n", res == IGES_ERR_MEMORY ? "Not enough memory" : res == IGES_ERR_EMPTY ? "No surface in this file" : res == IGES_ERR_VARIANT ? "Unsupported variant of this format" : "Truncated or malformed file"));
	gf_filter_pid_set_eos(ctx->opid);
	return res == IGES_ERR_MEMORY ? GF_OUT_OF_MEM : GF_NON_COMPLIANT_BITSTREAM;
}

/* No MIME type here: a filter that has some is only given the files that come with
 * one of them, and web servers have types of their own for these. */
static const GF_FilterCapability IgesDmxCaps[] =
	{
		CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_FILE),
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_FILE_EXT, "igs|iges"),
		CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_FILE),
};

GF_FilterRegister IgesDmxRegister = {
	.name = "igesdmx",
	GF_FS_SET_DESCRIPTION("IGES reader")
		GF_FS_SET_HELP("This filter reads the 3D models of IGES files and passes their surfaces on to meshstep as STEP, which cuts them into triangles, for mesh3d to draw them as a picture or as an interactive scene.")
			.private_size = sizeof(GF_IgesDmxCtx),
	.flags = GF_FS_REG_HIDE_WEIGHT,
	SETCAPS(IgesDmxCaps),
	.configure_pid = igesdmx_configure_pid,
	.process = igesdmx_process,
	.process_event = igesdmx_process_event,
};

const GF_FilterRegister *EMSCRIPTEN_KEEPALIVE igesdmx_register(GF_FilterSession *session)
{
	return &IgesDmxRegister;
}

#include "filter_register.h"
__attribute__((constructor))
void register_igesdmx(void)
{
	gf_filter_auto_register("igesdmx", igesdmx_register);
}
