/*
 *  Turns an IGES file into the text of a STEP file with the same faces. C library only.
 */

#ifndef _IGES_H_
#define _IGES_H_

#include <stddef.h>

enum
{
	IGES_OK = 0,
	IGES_ERR_BITSTREAM = -1,
	IGES_ERR_MEMORY = -2,
	IGES_ERR_VARIANT = -3,
	IGES_ERR_EMPTY = -4        /* no surface in it */
};

/* *out is to be freed when it returns IGES_OK. */
int iges_to_step(const unsigned char *data, size_t size, char **out, size_t *out_size);

#endif
