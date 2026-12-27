/*
 *  Turns an IGES file into the text of a STEP file with the same faces. C library only.
 *
 *  Curves all become B-splines, which a change of place leaves B-splines, even one that
 *  mirrors; surfaces stay of their kind, but for those that are polynomials, which become
 *  B-splines too. What follows (cutting the faces, making triangles) is the work of the
 *  reader of STEP files.
 */

#include "iges.h"
#include "text.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
#define MAX_DEPTH 24
#define MAX_POINTS 4000000

typedef struct { double m[3][4]; } Move;

typedef struct
{
	int type, form, move, color, blank, depends, used;
	size_t line, lines;    /* of its parameters */
} Entity;

typedef struct
{
	Entity *e;
	int n;
	char *text;            /* the parameter section, 64 characters per line */
	size_t lines;
	char comma, end;
	double unit;           /* millimetres */
	Text out;
	int *face;             /* what has been written */
	size_t nface, cface;
	int style[9];          /* of the numbered colours */
	size_t points;         /* written, to stop files that repeat themselves */
	int failed;            /* faces left out */
	int turned;            /* the shell or the solid takes the faces the other way */
} Iges;

typedef struct
{
	int n, deg;
	double *k;             /* n + deg + 1 */
	double (*p)[4];        /* x y z weight, not multiplied */
	double lo, hi;         /* the part that counts */
} Spline;

typedef struct { Spline *s; int *back; int n, cap; } Chain;   /* curves one after the other */

typedef enum { S_SPLINE, S_REVOLUTION, S_EXTRUSION, S_PLANE, S_CYLINDER, S_CONE, S_SPHERE, S_TORUS, S_OFFSET } Kind;

typedef struct Surface
{
	Kind kind;
	int nu, nv, du, dv;
	double *ku, *kv;
	double (*p)[4];        /* nu rows of nv */
	Spline c;              /* what turns, or is moved */
	double o[3], z[3], x[3];
	double a, b;
	double lo[2], hi[2];
	double tip[2][3], near; /* points on the axis, and what is as good as there */
	int tips;
	int turned;            /* its normals are the other way in STEP */
} Surface;

/* ---- places ---- */

static void identity(Move *m)
{
	memset(m, 0, sizeof(*m));
	m->m[0][0] = m->m[1][1] = m->m[2][2] = 1;
}

static void multiply(const Move *a, const Move *b, Move *r)
{
	Move t;
	int i, j;
	for (i = 0; i < 3; i++)
		for (j = 0; j < 4; j++)
			t.m[i][j] = a->m[i][0] * b->m[0][j] + a->m[i][1] * b->m[1][j] + a->m[i][2] * b->m[2][j] + (j == 3 ? a->m[i][3] : 0);
	*r = t;
}

static void at(const Move *m, const double *p, double *r)
{
	double t[3];
	int i;
	for (i = 0; i < 3; i++)
		t[i] = m->m[i][0] * p[0] + m->m[i][1] * p[1] + m->m[i][2] * p[2] + m->m[i][3];
	memcpy(r, t, sizeof(t));
}

static void along(const Move *m, const double *p, double *r)
{
	double t[3];
	int i;
	for (i = 0; i < 3; i++)
		t[i] = m->m[i][0] * p[0] + m->m[i][1] * p[1] + m->m[i][2] * p[2];
	memcpy(r, t, sizeof(t));
}

static double dot(const double *a, const double *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

static void cross(const double *a, const double *b, double *r)
{
	const double t[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
	memcpy(r, t, sizeof(t));
}

static double unit(double *a)
{
	const double l = sqrt(dot(a, a));
	int i;
	for (i = 0; i < 3 && l > 0; i++)
		a[i] /= l;
	return l;
}

static double dist(const double *a, const double *b)
{
	const double d[3] = {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
	return sqrt(dot(d, d));
}

static double turned_by(const Move *m)
{
	const double x[3] = {m->m[0][0], m->m[1][0], m->m[2][0]}, y[3] = {m->m[0][1], m->m[1][1], m->m[2][1]}, z[3] = {m->m[0][2], m->m[1][2], m->m[2][2]};
	double t[3];
	cross(x, y, t);
	return dot(t, z) < 0 ? -1 : 1;
}

/* by how much it makes things larger */
static double larger(const Move *m)
{
	const double x[3] = {m->m[0][0], m->m[1][0], m->m[2][0]};
	return sqrt(dot(x, x));
}

/* ---- the file ---- */

static double number(const char *p, const char *end)
{
	char t[64];
	size_t n = 0;
	for (; p < end && n < sizeof(t) - 1; p++)
		if (*p != ' ')
			t[n++] = *p == 'D' || *p == 'd' ? 'E' : *p;
	t[n] = 0;
	{
		const double v = text_number(t);
		return v > -1e60 && v < 1e60 ? v : 0;
	}
}

static int whole(double v) { return v > -2e9 && v < 2e9 ? (int)v : 0; }

/* The end of what starts at p: a parameter, or a string, which has its length before H. */
static const char *skip(const char *p, const char *end, char comma, char stop)
{
	const char *q = p;
	size_t n = 0;
	while (q < end && *q == ' ')
		q++;
	while (q < end && *q >= '0' && *q <= '9' && n < 100000000)
		n = n * 10 + (size_t)(*q++ - '0');
	if (q < end && *q == 'H' && n)
	{
		q = (size_t)(end - q - 1) > n ? q + 1 + n : end;
		p = q;
	}
	while (p < end && *p != comma && *p != stop)
		p++;
	return p;
}

/* The parameters of an entity after its type, as numbers. Returns how many, or -1. */
static int parameters(const Iges *t, int i, double **v)
{
	const Entity *e = &t->e[i];
	const char *p, *end;
	int n = 0, cap = 0, type = 1;
	*v = NULL;
	if (e->line >= t->lines)
		return 0;
	p = t->text + e->line * 64;
	end = t->text + (e->lines && e->line + e->lines < t->lines ? e->line + e->lines : t->lines) * 64;
	while (p < end)
	{
		const char *q = skip(p, end, t->comma, t->end);
		if (!type)
		{
			if (n == cap)
			{
				double *g = realloc(*v, (size_t)(cap = cap ? cap * 2 : 32) * sizeof(double));
				if (!g)
				{
					free(*v);
					*v = NULL;
					return -1;
				}
				*v = g;
			}
			(*v)[n++] = number(p, q);
		}
		type = 0;
		if (q >= end || *q == t->end)
			break;
		p = q + 1;
	}
	return n;
}

/* A pointer to a directory entry: the number of its first line. */
static int entry(const Iges *t, double v)
{
	const int k = whole(v);
	return k > 0 && (k & 1) && k / 2 < t->n ? k / 2 : -1;
}

static int field(const char *l, int k)
{
	return whole(number(l + k * 8, l + k * 8 + 8));
}

static void read_global(Iges *t, const char *g, size_t n)
{
	const char *p = g, *end = g + n;
	double flag = 1;
	int k = 1;
	static const double size[] = {0, 25.4, 1, 0, 304.8, 1609344, 1000, 1e6, 0.0254, 0.001, 10, 0.0000254};
	t->comma = ',';
	t->end = ';';
	/* 1H, and 1H; when they are said */
	if (n > 2 && g[0] == '1' && g[1] == 'H')
	{
		t->comma = g[2];
		p = g + 3;
		if (p < end)
			p++;
	}
	else if (n)
		p = g + 1;
	if (end - p > 2 && p[0] == '1' && p[1] == 'H')
	{
		t->end = p[2];
		p += 3;
		if (p < end)
			p++;
	}
	else if (p < end)
	{
		p = skip(p, end, t->comma, t->end);
		p++;
	}
	for (k = 3; p < end; k++)
	{
		const char *q = skip(p, end, t->comma, t->end);
		if (k == 14 && number(p, q) != 0)
			flag = number(p, q);
		if (k == 15 && flag == 3)
		{
			/* the name of the unit */
			const char *h = memchr(p, 'H', (size_t)(q - p));
			static const struct { const char *name; int as; } names[] = {{"INCH", 1}, {"IN", 1}, {"MM", 2}, {"FT", 4}, {"MI", 5}, {"KM", 7}, {"MIL", 8}, {"UM", 9}, {"CM", 10}, {"UIN", 11}, {"M", 6}};
			size_t i;
			flag = 2;
			for (i = 0; h && i < sizeof(names) / sizeof(names[0]); i++)
				if ((size_t)(q - h - 1) == strlen(names[i].name) && !memcmp(h + 1, names[i].name, (size_t)(q - h - 1)))
					flag = names[i].as;
		}
		if (q >= end || *q == t->end)
			break;
		p = q + 1;
	}
	k = whole(flag);
	t->unit = k > 0 && k < 12 && size[k] > 0 ? size[k] : 25.4;
}

/* Lines of 80 characters, the 73rd says of which section. */
static int read_file(Iges *t, const unsigned char *data, size_t size)
{
	const char *d = (const char *)data, *end = d + size;
	size_t nd = 0, np = 0, ng = 0, cd = 0, cp = 0, i;
	char *dir = NULL, *glob = NULL;
	int pass, err = IGES_OK;
	for (pass = 0; pass < 2 && !err; pass++)
	{
		const char *p = d;
		nd = np = ng = 0;
		while (p < end)
		{
			size_t n = 0;
			char s;
			while (p + n < end && n < 80 && p[n] != '\n' && p[n] != '\r')
				n++;
			s = n > 72 ? p[72] : 0;
			if (s == 'C' && !pass && p == d)
				return IGES_ERR_VARIANT;       /* the compressed form */
			if (pass)
			{
				char *to = s == 'D' ? dir + nd * 80 : s == 'P' ? t->text + np * 64 : s == 'G' ? glob + ng * 72 : NULL;
				if (to)
					memcpy(to, p, s == 'D' ? n : s == 'P' ? 64 : 72);
			}
			nd += s == 'D';
			np += s == 'P';
			ng += s == 'G';
			p += n;
			while (p < end && (*p == '\n' || *p == '\r'))
				p++;
		}
		if (!pass)
		{
			cd = nd;
			cp = np;
			if (nd < 2 || !np)
				return IGES_ERR_BITSTREAM;
			dir = malloc(nd * 80 + 80);
			t->text = malloc(np * 64 + 64);
			glob = malloc(ng * 72 + 72);
			if (!dir || !t->text || !glob)
				err = IGES_ERR_MEMORY;
			else
			{
				memset(dir, ' ', nd * 80 + 80);
				memset(t->text, ' ', np * 64 + 64);
			}
		}
	}
	if (!err)
	{
		t->lines = cp;
		t->n = (int)(cd / 2 < 100000000 ? cd / 2 : 100000000);
		t->e = calloc((size_t)t->n + 1, sizeof(Entity));
		if (!t->e)
			err = IGES_ERR_MEMORY;
	}
	if (!err)
	{
		read_global(t, glob, ng * 72);
		for (i = 0; i < (size_t)t->n; i++)
		{
			const char *l = dir + i * 160;
			Entity *e = &t->e[i];
			int k = field(l, 1);
			e->type = field(l, 0);
			e->line = k > 0 ? (size_t)k - 1 : t->lines;
			k = field(l, 6);
			e->move = k > 0 ? entry(t, k) : -1;
			e->blank = l[64] != '0' && l[64] != ' ' ? 1 : l[65] != '0' && l[65] != ' ';
			e->depends = l[67] == '1' || l[67] == '3';
			l += 80;
			e->color = field(l, 2);
			k = field(l, 3);
			e->lines = k > 0 ? (size_t)k : 0;
			e->form = field(l, 4);
		}
	}
	free(dir);
	free(glob);
	return err;
}

/* TRANSFORMATION MATRIX (124), and those it has itself */
static void place(const Iges *t, int i, Move *m, int depth)
{
	Move a;
	double *v;
	int n, j, k;
	identity(m);
	if (i < 0 || depth > MAX_DEPTH || t->e[i].type != 124)
		return;
	n = parameters(t, i, &v);
	if (n >= 12)
	{
		for (j = 0; j < 3; j++)
			for (k = 0; k < 4; k++)
				m->m[j][k] = v[j * 4 + k];
		if (t->e[i].move >= 0)
		{
			place(t, t->e[i].move, &a, depth + 1);
			multiply(&a, m, m);
		}
	}
	free(v);
}

static void with_place(const Iges *t, int i, const Move *m, Move *r)
{
	Move a;
	if (t->e[i].move < 0)
	{
		*r = *m;
		return;
	}
	place(t, t->e[i].move, &a, 0);
	multiply(m, &a, r);
}

/* ---- curves ---- */

static void free_spline(Spline *s)
{
	free(s->k);
	free(s->p);
	memset(s, 0, sizeof(*s));
}

static void free_chain(Chain *c)
{
	int i;
	for (i = 0; i < c->n; i++)
		free_spline(&c->s[i]);
	free(c->s);
	free(c->back);
	memset(c, 0, sizeof(*c));
}

static int new_spline(Spline *s, int n, int deg)
{
	memset(s, 0, sizeof(*s));
	if (n < 2 || n > MAX_POINTS || deg < 1 || deg > 30 || n <= deg)
		return IGES_ERR_BITSTREAM;
	s->n = n;
	s->deg = deg;
	s->k = calloc((size_t)(n + deg + 1), sizeof(double));
	s->p = calloc((size_t)n, sizeof(*s->p));
	if (!s->k || !s->p)
	{
		free_spline(s);
		return IGES_ERR_MEMORY;
	}
	return IGES_OK;
}

/* Pieces of degree deg one after the other: their knots are where they meet. */
static void piece_knots(Spline *s, const double *meet)
{
	const int parts = (s->n - 1) / s->deg;
	int i, j, k = 0;
	s->k[k++] = meet[0];
	for (i = 0; i <= parts; i++)
		for (j = 0; j < s->deg; j++)
			s->k[k++] = meet[i];
	s->k[k] = meet[parts];
	s->lo = meet[0];
	s->hi = meet[parts];
}

static int find_span(const double *k, int n, int deg, double t)
{
	int lo = deg, hi = n;
	if (t >= k[n])
	{
		for (lo = n - 1; lo > deg && k[lo] >= k[n]; lo--)
			;
		return lo;
	}
	while (hi - lo > 1)
	{
		const int m = (lo + hi) / 2;
		if (t < k[m])
			hi = m;
		else
			lo = m;
	}
	return lo;
}

static int basis(const double *k, int n, int deg, double t, double *b)
{
	double l[32], r[32];
	int i, j;
	const int at = find_span(k, n, deg, t);
	b[0] = 1;
	for (j = 1; j <= deg; j++)
	{
		double keep = 0;
		l[j] = t - k[at + 1 - j];
		r[j] = k[at + j] - t;
		for (i = 0; i < j; i++)
		{
			const double w = r[i + 1] + l[j - i], x = w != 0 ? b[i] / w : 0;
			b[i] = keep + r[i + 1] * x;
			keep = l[j - i] * x;
		}
		b[j] = keep;
	}
	return at - deg;
}

static void curve_at(const Spline *s, double t, double *p)
{
	double b[32], w = 0;
	int i, j, from;
	t = t < s->k[s->deg] ? s->k[s->deg] : t > s->k[s->n] ? s->k[s->n] : t;
	from = basis(s->k, s->n, s->deg, t, b);
	p[0] = p[1] = p[2] = 0;
	for (i = 0; i <= s->deg; i++)
	{
		const double *c = s->p[from + i];
		for (j = 0; j < 3; j++)
			p[j] += b[i] * c[3] * c[j];
		w += b[i] * c[3];
	}
	for (j = 0; j < 3 && w != 0; j++)
		p[j] /= w;
}

/* An arc by pieces of at most a quarter: x and y are the ends of its two axes. The
 * knots are the angles, so that it is close to what the file calls its parameter. */
static int arc(Spline *s, const double *o, const double *x, const double *y, double from, double to)
{
	const int parts = (int)ceil((to - from) / (PI / 2) - 1e-9) > 0 ? (int)ceil((to - from) / (PI / 2) - 1e-9) : 1;
	const double half = (to - from) / parts / 2;
	double meet[16];
	int i, j, err;
	if (parts > 12)
		return IGES_ERR_BITSTREAM;
	err = new_spline(s, parts * 2 + 1, 2);
	if (err)
		return err;
	for (i = 0; i <= parts * 2; i++)
	{
		const double a = from + half * i, r = i & 1 ? 1 / cos(half) : 1;
		for (j = 0; j < 3; j++)
			s->p[i][j] = o[j] + r * (cos(a) * x[j] + sin(a) * y[j]);
		s->p[i][3] = i & 1 ? cos(half) : 1;
	}
	for (i = 0; i <= parts; i++)
		meet[i] = from + 2 * half * i;
	piece_knots(s, meet);
	return IGES_OK;
}

static int conic(Spline *s, const double *v, int n)
{
	/* A x2 + B xy + C y2 + D x + E y + F = 0 at a height, between two points */
	const double A = v[0], B = v[1], C = v[2], D = v[3], E = v[4], F = v[5], z = v[6];
	const double a[3] = {v[7], v[8], 1}, b[3] = {v[9], v[10], 1};
	double g[3], h[3], c[3], q, w;
	int i, err;
	(void)n;
	if (B * B - 4 * A * C < 0 && B == 0 && D == 0 && E == 0 && -F / A > 0 && -F / C > 0)
	{
		const double o[3] = {0, 0, z}, x[3] = {sqrt(-F / A), 0, 0}, y[3] = {0, sqrt(-F / C), 0};
		const double from = atan2(a[1] / y[1], a[0] / x[0]);
		double to = atan2(b[1] / y[1], b[0] / x[0]);
		while (to <= from + 1e-9)
			to += 2 * PI;
		return arc(s, o, x, y, from, to);
	}
	/* where the lines that touch it at its ends meet */
	g[0] = A * a[0] + B / 2 * a[1] + D / 2;
	g[1] = B / 2 * a[0] + C * a[1] + E / 2;
	g[2] = D / 2 * a[0] + E / 2 * a[1] + F;
	h[0] = A * b[0] + B / 2 * b[1] + D / 2;
	h[1] = B / 2 * b[0] + C * b[1] + E / 2;
	h[2] = D / 2 * b[0] + E / 2 * b[1] + F;
	cross(g, h, c);
	if (fabs(c[2]) < 1e-14 * (fabs(c[0]) + fabs(c[1]) + 1e-300))
		return IGES_ERR_BITSTREAM;
	c[0] /= c[2];
	c[1] /= c[2];
	c[2] = 1;
	q = (A * c[0] + B / 2 * c[1] + D / 2) * c[0] + (B / 2 * c[0] + C * c[1] + E / 2) * c[1] + D / 2 * c[0] + E / 2 * c[1] + F;
	w = q != 0 ? -dot(g, b) / (2 * q) : 0;
	if (!(w > 0))
		return IGES_ERR_BITSTREAM;
	err = new_spline(s, 3, 2);
	if (err)
		return err;
	for (i = 0; i < 3; i++)
	{
		const double *p = i == 0 ? a : i == 1 ? c : b;
		s->p[i][0] = p[0];
		s->p[i][1] = p[1];
		s->p[i][2] = z;
		s->p[i][3] = i == 1 ? sqrt(w) : 1;
	}
	{
		const double meet[2] = {0, 1};
		piece_knots(s, meet);
	}
	return IGES_OK;
}

/* The four corners of a cubic from its coefficients, over a length h. */
static void corners(const double *c, double h, double *b)
{
	const double x = c[1] * h, y = c[2] * h * h, z = c[3] * h * h * h;
	b[0] = c[0];
	b[1] = c[0] + x / 3;
	b[2] = c[0] + 2 * x / 3 + y / 3;
	b[3] = c[0] + x + y + z;
}

static int read_curve(const Iges *t, int i, const double *v, int n, Spline *s)
{
	const Entity *e = &t->e[i];
	int err, j, k;
	double meet[2] = {0, 1};
	switch (e->type)
	{
	case 110:
		if (n < 6)
			return IGES_ERR_BITSTREAM;
		err = new_spline(s, 2, 1);
		if (err)
			return err;
		for (j = 0; j < 6; j++)
			s->p[j / 3][j % 3] = v[j];
		s->p[0][3] = s->p[1][3] = 1;
		piece_knots(s, meet);
		return IGES_OK;
	case 100:
	{
		double r, from, to, o[3], x[3] = {0, 0, 0}, y[3] = {0, 0, 0};
		if (n < 7)
			return IGES_ERR_BITSTREAM;
		o[0] = v[1];
		o[1] = v[2];
		o[2] = v[0];
		r = sqrt((v[3] - v[1]) * (v[3] - v[1]) + (v[4] - v[2]) * (v[4] - v[2]));
		if (!(r > 0))
			return IGES_ERR_BITSTREAM;
		from = atan2(v[4] - v[2], v[3] - v[1]);
		to = atan2(v[6] - v[2], v[5] - v[1]);
		while (to <= from + 1e-9)
			to += 2 * PI;
		x[0] = y[1] = r;
		return arc(s, o, x, y, from, to);
	}
	case 104:
		return n < 11 ? IGES_ERR_BITSTREAM : conic(s, v, n);
	case 106:
	{
		const int flat = n > 0 && v[0] == 1, step = flat ? 2 : n > 0 && v[0] == 3 ? 6 : 3, from = flat ? 3 : 2, m = n > 1 ? whole(v[1]) : 0;
		if (m < 2 || m > (n - from) / step)
			return IGES_ERR_BITSTREAM;
		err = new_spline(s, m, 1);
		if (err)
			return err;
		for (j = 0; j < m; j++)
		{
			const double *p = v + from + j * step;
			s->p[j][0] = p[0];
			s->p[j][1] = p[1];
			s->p[j][2] = flat ? v[2] : p[2];
			s->p[j][3] = 1;
			s->k[j + 1] = j;
		}
		s->k[m + 1] = m - 1;
		s->hi = m - 1;
		return IGES_OK;
	}
	case 112:
	{
		const int m = n > 3 ? whole(v[3]) : 0;
		if (m < 1 || m > (n - 5) / 13)
			return IGES_ERR_BITSTREAM;
		err = new_spline(s, 3 * m + 1, 3);
		if (err)
			return err;
		for (j = 0; j < m; j++)
			for (k = 0; k < 3; k++)
			{
				double b[4];
				int q;
				corners(v + 5 + m + j * 12 + k * 4, v[5 + j] - v[4 + j], b);
				for (q = 0; q < 4; q++)
				{
					s->p[3 * j + q][k] = b[q];
					s->p[3 * j + q][3] = 1;
				}
			}
		piece_knots(s, v + 4);
		return IGES_OK;
	}
	case 126:
	{
		const int m = n > 1 ? whole(v[0]) : 0, d = n > 1 ? whole(v[1]) : 0;
		if (m < 1 || d < 1 || d > 30 || m > MAX_POINTS || n < 6 + m + d + 2 + 4 * (m + 1) + 2)
			return IGES_ERR_BITSTREAM;
		err = new_spline(s, m + 1, d);
		if (err)
			return err;
		for (j = 0; j < m + d + 2; j++)
			s->k[j] = v[6 + j];
		for (j = 1; j < m + d + 2; j++)
			if (s->k[j] < s->k[j - 1])
				s->k[j] = s->k[j - 1];
		for (j = 0; j <= m; j++)
		{
			s->p[j][3] = v[6 + m + d + 2 + j];
			for (k = 0; k < 3; k++)
				s->p[j][k] = v[6 + m + d + 2 + m + 1 + j * 3 + k];
			if (!(s->p[j][3] > 0))
				s->p[j][3] = 1;
		}
		s->lo = v[6 + m + d + 2 + 4 * (m + 1)];
		s->hi = v[6 + m + d + 2 + 4 * (m + 1) + 1];
		if (s->lo < s->k[d]) s->lo = s->k[d];
		if (s->hi > s->k[m + 1]) s->hi = s->k[m + 1];
		if (!(s->hi > s->lo))
		{
			s->lo = s->k[d];
			s->hi = s->k[m + 1];
		}
		if (!(s->hi > s->lo))
		{
			free_spline(s);
			return IGES_ERR_BITSTREAM;
		}
		return IGES_OK;
	}
	}
	return IGES_ERR_VARIANT;
}

static int add_to_chain(Chain *c, Spline *s, int back)
{
	if (c->n == c->cap)
	{
		const int cap = c->cap ? c->cap * 2 : 8;
		Spline *a = realloc(c->s, (size_t)cap * sizeof(*a));
		int *b;
		if (a)
			c->s = a;
		b = a ? realloc(c->back, (size_t)cap * sizeof(*b)) : NULL;
		if (!b)
		{
			free_spline(s);
			return IGES_ERR_MEMORY;
		}
		c->back = b;
		c->cap = cap;
	}
	c->s[c->n] = *s;
	c->back[c->n++] = back;
	return IGES_OK;
}

/* A curve, or those a COMPOSITE CURVE (102) is made of, in the place m. */
static int chain(const Iges *t, int i, const Move *m, int back, Chain *c, int depth)
{
	double *v = NULL;
	Move a;
	int n, err = IGES_OK, j;
	if (i < 0 || depth > MAX_DEPTH)
		return IGES_ERR_BITSTREAM;
	with_place(t, i, m, &a);
	n = parameters(t, i, &v);
	if (n < 0)
		return IGES_ERR_MEMORY;
	if (t->e[i].type == 102)
	{
		const int k = n ? whole(v[0]) : 0;
		if (k < 1 || k > n - 1)
			err = IGES_ERR_BITSTREAM;
		for (j = 0; j < k && !err; j++)
		{
			const int e = entry(t, v[1 + (back ? k - 1 - j : j)]);
			/* points may be among them */
			if (e >= 0 && (t->e[e].type == 116 || t->e[e].type == 132))
				continue;
			err = chain(t, e, &a, back, c, depth + 1);
		}
	}
	else
	{
		Spline s;
		memset(&s, 0, sizeof(s));
		err = read_curve(t, i, v, n, &s);
		if (!err)
		{
			for (j = 0; j < s.n; j++)
				at(&a, s.p[j], s.p[j]);
			err = add_to_chain(c, &s, back);
		}
	}
	free(v);
	return err;
}

/* One curve: several are put end to end, as lines. */
static int one_curve(const Iges *t, int i, const Move *m, Spline *s)
{
	Chain c;
	int err, j, k, n = 0;
	memset(&c, 0, sizeof(c));
	memset(s, 0, sizeof(*s));
	err = chain(t, i, m, 0, &c, 0);
	if (!err && c.n == 1)
	{
		*s = c.s[0];
		c.n = 0;
	}
	else if (!err && c.n > 1)
	{
		for (j = 0; j < c.n; j++)
			n += c.s[j].deg == 1 ? c.s[j].n - 1 : (c.s[j].n - c.s[j].deg) * 16;
		err = new_spline(s, n + 1, 1);
		for (j = 0, n = 0; j < c.n && !err; j++)
		{
			const Spline *a = &c.s[j];
			const int parts = a->deg == 1 ? a->n - 1 : (a->n - a->deg) * 16;
			for (k = j ? 1 : 0; k <= parts; k++)
			{
				curve_at(a, a->lo + (a->hi - a->lo) * k / parts, s->p[n]);
				s->p[n++][3] = 1;
			}
		}
		for (j = 0; j < s->n && !err; j++)
			s->k[j + 1] = (double)j;
		if (!err)
			s->k[s->n + 1] = s->hi = s->n - 1;
	}
	else if (!err)
		err = IGES_ERR_BITSTREAM;
	free_chain(&c);
	return err;
}

/* ---- surfaces ---- */

static void free_surface(Surface *f)
{
	free(f->ku);
	free(f->kv);
	free(f->p);
	free_spline(&f->c);
	memset(f, 0, sizeof(*f));
}

static int new_grid(Surface *f, int nu, int nv, int du, int dv)
{
	f->kind = S_SPLINE;
	if (nu < 2 || nv < 2 || du < 1 || dv < 1 || du > 30 || dv > 30 || nu <= du || nv <= dv || nu > MAX_POINTS / nv)
		return IGES_ERR_BITSTREAM;
	f->nu = nu;
	f->nv = nv;
	f->du = du;
	f->dv = dv;
	f->ku = calloc((size_t)(nu + du + 1), sizeof(double));
	f->kv = calloc((size_t)(nv + dv + 1), sizeof(double));
	f->p = calloc((size_t)nu * (size_t)nv, sizeof(*f->p));
	return f->ku && f->kv && f->p ? IGES_OK : IGES_ERR_MEMORY;
}

static int same_knots(const Spline *a, const Spline *b)
{
	int i;
	if (a->n != b->n || a->deg != b->deg)
		return 0;
	for (i = 0; i < a->n + a->deg + 1; i++)
		if (fabs((a->k[i] - a->lo) / (a->hi - a->lo) - (b->k[i] - b->lo) / (b->hi - b->lo)) > 1e-9)
			return 0;
	return a->lo == a->k[a->deg] && b->lo == b->k[b->deg] && a->hi == a->k[a->n] && b->hi == b->k[b->n];
}

static int ruled(const Iges *t, const double *v, int n, const Move *m, Surface *f)
{
	Spline a, b;
	int err, i, back = n > 2 && v[2] == 1;
	if (n < 2)
		return IGES_ERR_BITSTREAM;
	err = one_curve(t, entry(t, v[0]), m, &a);
	if (err)
		return err;
	err = one_curve(t, entry(t, v[1]), m, &b);
	if (!err && !back && same_knots(&a, &b))
	{
		err = new_grid(f, a.n, 2, a.deg, 1);
		for (i = 0; i < a.n && !err; i++)
		{
			memcpy(f->p[i * 2], a.p[i], sizeof(*f->p));
			memcpy(f->p[i * 2 + 1], b.p[i], sizeof(*f->p));
		}
		for (i = 0; i < a.n + a.deg + 1 && !err; i++)
			f->ku[i] = (a.k[i] - a.lo) / (a.hi - a.lo);
	}
	else if (!err)
	{
		/* by many points */
		const int many = 200;
		err = new_grid(f, many + 1, 2, 1, 1);
		for (i = 0; i <= many && !err; i++)
		{
			const double u = (double)i / many;
			curve_at(&a, a.lo + (a.hi - a.lo) * u, f->p[i * 2]);
			curve_at(&b, back ? b.hi - (b.hi - b.lo) * u : b.lo + (b.hi - b.lo) * u, f->p[i * 2 + 1]);
			f->p[i * 2][3] = f->p[i * 2 + 1][3] = 1;
			f->ku[i + 1] = u;
		}
		if (!err)
			f->ku[many + 2] = 1;
	}
	if (!err)
	{
		f->kv[2] = f->kv[3] = 1;
		f->hi[0] = f->hi[1] = 1;
	}
	free_spline(&a);
	free_spline(&b);
	return err;
}

/* PARAMETRIC SPLINE SURFACE (114): patches of 16 coefficients */
static int patches(const double *v, int n, const Move *m, Surface *f)
{
	const int M = n > 3 ? whole(v[2]) : 0, N = n > 3 ? whole(v[3]) : 0;
	const double *tu, *tv;
	int i, j, k, a, b, err;
	if (M < 1 || N < 1 || M > 100000 || N > 100000 || (double)(M - 1) * (N + 1) * 48 + (double)N * 48 + 6 + M + N > n)
		return IGES_ERR_BITSTREAM;
	tu = v + 4;
	tv = tu + M + 1;
	err = new_grid(f, 3 * M + 1, 3 * N + 1, 3, 3);
	if (err)
		return err;
	for (i = 0; i < M; i++)
		for (j = 0; j < N; j++)
		{
			const double *c = tv + N + 1 + ((size_t)i * (size_t)(N + 1) + (size_t)j) * 48;
			for (k = 0; k < 3; k++)
			{
				double g[4][4], h[4], q[4];
				for (b = 0; b < 4; b++)
					corners(c + k * 16 + b * 4, tu[i + 1] - tu[i], g[b]);
				for (a = 0; a < 4; a++)
				{
					for (b = 0; b < 4; b++)
						h[b] = g[b][a];
					corners(h, tv[j + 1] - tv[j], q);
					for (b = 0; b < 4; b++)
						f->p[(3 * i + a) * f->nv + 3 * j + b][k] = q[b];
				}
			}
		}
	for (i = 0; i < f->nu * f->nv; i++)
	{
		at(m, f->p[i], f->p[i]);
		f->p[i][3] = 1;
	}
	{
		Spline s;
		memset(&s, 0, sizeof(s));
		s.deg = 3;
		s.n = f->nu;
		s.k = f->ku;
		piece_knots(&s, tu);
		s.n = f->nv;
		s.k = f->kv;
		piece_knots(&s, tv);
	}
	f->lo[0] = tu[0];
	f->hi[0] = tu[M];
	f->lo[1] = tv[0];
	f->hi[1] = tv[N];
	return IGES_OK;
}

static int read_point(const Iges *t, double ptr, const Move *m, double *p, int type)
{
	const int i = entry(t, ptr);
	double *v;
	Move a;
	int n, ok;
	if (i < 0 || t->e[i].type != type)
		return 0;
	with_place(t, i, m, &a);
	n = parameters(t, i, &v);
	ok = n >= 3;
	if (ok && type == 116)
		at(&a, v, p);
	else if (ok)
	{
		along(&a, v, p);
		ok = unit(p) > 0;
	}
	free(v);
	return ok;
}

static void surface_at(const Surface *f, double u, double v, double *p);

static int read_surface(const Iges *t, int i, const Move *m, Surface *f, int depth)
{
	double *v = NULL;
	Move a;
	int n, j, k, err = IGES_ERR_BITSTREAM;
	memset(f, 0, sizeof(*f));
	if (i < 0 || depth > MAX_DEPTH)
		return IGES_ERR_BITSTREAM;
	with_place(t, i, m, &a);
	n = parameters(t, i, &v);
	if (n < 0)
		return IGES_ERR_MEMORY;
	switch (t->e[i].type)
	{
	case 128:
	{
		const int K = n > 8 ? whole(v[0]) : 0, L = n > 8 ? whole(v[1]) : 0, d = n > 8 ? whole(v[2]) : 0, e = n > 8 ? whole(v[3]) : 0;
		const double *w, *q;
		if (K < 1 || L < 1 || d < 1 || e < 1 || K > MAX_POINTS / 4 || L > MAX_POINTS / 4 || d > 30 || e > 30 || 9 + K + d + 2 + L + e + 2 + 4.0 * (K + 1) * (L + 1) + 4 > n)
			break;
		err = new_grid(f, K + 1, L + 1, d, e);
		if (err)
			break;
		q = v + 9;
		for (j = 0; j < K + d + 2; j++)
			f->ku[j] = j && q[j] < f->ku[j - 1] ? f->ku[j - 1] : q[j];
		q += K + d + 2;
		for (j = 0; j < L + e + 2; j++)
			f->kv[j] = j && q[j] < f->kv[j - 1] ? f->kv[j - 1] : q[j];
		w = q + L + e + 2;
		q = w + (K + 1) * (L + 1);
		/* the first index goes faster in the file */
		for (k = 0; k <= L; k++)
			for (j = 0; j <= K; j++, w++, q += 3)
			{
				double *r = f->p[j * f->nv + k];
				at(&a, q, r);
				r[3] = *w > 0 ? *w : 1;
			}
		f->lo[0] = q[0] > f->ku[d] ? q[0] : f->ku[d];
		f->hi[0] = q[1] < f->ku[K + 1] ? q[1] : f->ku[K + 1];
		f->lo[1] = q[2] > f->kv[e] ? q[2] : f->kv[e];
		f->hi[1] = q[3] < f->kv[L + 1] ? q[3] : f->kv[L + 1];
		/* some files give their limits in another order */
		if (!(f->hi[0] > f->lo[0]) || !(f->hi[1] > f->lo[1]))
		{
			f->lo[0] = f->ku[d];
			f->hi[0] = f->ku[K + 1];
			f->lo[1] = f->kv[e];
			f->hi[1] = f->kv[L + 1];
		}
		if (!(f->hi[0] > f->lo[0]) || !(f->hi[1] > f->lo[1]))
			err = IGES_ERR_BITSTREAM;
		break;
	}
	case 114:
		err = patches(v, n, &a, f);
		break;
	case 118:
		err = ruled(t, v, n, &a, f);
		break;
	case 120:
	{
		Spline l;
		const double turn = turned_by(&a);
		if (n < 4)
			break;
		f->kind = S_REVOLUTION;
		err = one_curve(t, entry(t, v[0]), &a, &l);
		if (err)
			break;
		curve_at(&l, l.lo, f->o);
		curve_at(&l, l.hi, f->z);
		free_spline(&l);
		for (j = 0; j < 3; j++)
			f->z[j] = (f->z[j] - f->o[j]) * turn;
		if (!(unit(f->z) > 0))
		{
			err = IGES_ERR_BITSTREAM;
			break;
		}
		err = one_curve(t, entry(t, v[1]), &a, &f->c);
		if (err)
			break;
		f->lo[0] = f->c.lo;
		f->hi[0] = f->c.hi;
		f->lo[1] = v[2];
		f->hi[1] = v[3];
		if (f->hi[1] <= f->lo[1])
			f->hi[1] += 2 * PI;
		if (f->hi[1] > f->lo[1] + 2 * PI)
			f->hi[1] = f->lo[1] + 2 * PI;
		f->turned = 1;
		break;
	}
	case 122:
	{
		double p[3];
		if (n < 4)
			break;
		f->kind = S_EXTRUSION;
		err = one_curve(t, entry(t, v[0]), &a, &f->c);
		if (err)
			break;
		at(&a, v + 1, f->z);
		curve_at(&f->c, f->c.lo, p);
		for (j = 0; j < 3; j++)
			f->z[j] -= p[j];
		if (!(dot(f->z, f->z) > 0))
			err = IGES_ERR_BITSTREAM;
		f->lo[0] = f->c.lo;
		f->hi[0] = f->c.hi;
		f->hi[1] = 1;
		break;
	}
	case 108:
	{
		const double l = n > 3 ? dot(v, v) : 0;
		if (!(l > 0))
			break;
		f->kind = S_PLANE;
		for (j = 0; j < 3; j++)
			f->o[j] = v[j] * v[3] / l;
		at(&a, f->o, f->o);
		along(&a, v, f->z);
		err = unit(f->z) > 0 ? IGES_OK : IGES_ERR_BITSTREAM;
		break;
	}
	case 190:
	case 192:
	case 194:
	case 196:
	case 198:
	{
		/* a point, an axis, sizes, and where angles start */
		const int type = t->e[i].type, axis = type == 196 ? 2 : 1, size = type == 196 ? 1 : 2, from = type == 190 ? 2 : type == 192 ? 3 : type == 196 ? 3 : 4;
		const double by = larger(&a);
		f->kind = type == 190 ? S_PLANE : type == 192 ? S_CYLINDER : type == 194 ? S_CONE : type == 196 ? S_SPHERE : S_TORUS;
		f->z[2] = 1;
		if (n < size + (type == 194 || type == 198 ? 2 : type == 190 ? 0 : 1) || !read_point(t, v[0], &a, f->o, 116))
			break;
		if (n > axis && !read_point(t, v[axis], &a, f->z, 123) && type != 196)
			break;
		if (n > from)
			read_point(t, v[from], &a, f->x, 123);
		if (type != 190)
			f->a = v[size] * by;
		if (type == 194)
			f->b = v[3] * PI / 180;
		if (type == 198)
			f->b = v[3] * by;
		err = IGES_OK;
		break;
	}
	case 140:
	{
		/* an indicator, a distance, a surface */
		double g[3], p[3], q[3], r[3], c, d;
		int turned;
		if (n < 5)
			break;
		err = read_surface(t, entry(t, v[4]), &a, f, depth + 1);
		if (err || f->kind == S_OFFSET || f->a != 0 || f->hi[0] <= f->lo[0])
		{
			err = err ? err : IGES_ERR_VARIANT;
			break;
		}
		c = (f->lo[0] + f->hi[0]) / 2;
		d = (f->lo[1] + f->hi[1]) / 2;
		surface_at(f, c, d, p);
		surface_at(f, c + (f->hi[0] - f->lo[0]) * 1e-4, d, q);
		surface_at(f, c, d + (f->hi[1] - f->lo[1]) * 1e-4, r);
		for (j = 0; j < 3; j++)
		{
			q[j] -= p[j];
			r[j] -= p[j];
		}
		cross(q, r, p);
		along(&a, v, g);
		turned = (dot(p, g) < 0) != f->turned;
		f->b = v[3] * larger(&a) * (turned ? -1 : 1);
		break;
	}
	default:
		err = IGES_ERR_VARIANT;
	}
	free(v);
	if (err)
		free_surface(f);
	return err;
}

/* Turns a point about the axis of the surface. */
static void about(const Surface *f, double angle, double *p)
{
	double d[3], q[3], z;
	int k;
	for (k = 0; k < 3; k++)
		d[k] = p[k] - f->o[k];
	z = dot(d, f->z);
	cross(f->z, d, q);
	for (k = 0; k < 3; k++)
		p[k] = f->o[k] + z * f->z[k] + cos(angle) * (d[k] - z * f->z[k]) + sin(angle) * q[k];
}

/* Of those that have parameters: the first three kinds. */
static void surface_at(const Surface *f, double u, double v, double *p)
{
	int i, j, k;
	if (f->kind == S_SPLINE)
	{
		double a[32], b[32], w = 0;
		const double x = u < f->ku[f->du] ? f->ku[f->du] : u > f->ku[f->nu] ? f->ku[f->nu] : u, y = v < f->kv[f->dv] ? f->kv[f->dv] : v > f->kv[f->nv] ? f->kv[f->nv] : v;
		const int r = basis(f->ku, f->nu, f->du, x, a), s = basis(f->kv, f->nv, f->dv, y, b);
		p[0] = p[1] = p[2] = 0;
		for (i = 0; i <= f->du; i++)
			for (j = 0; j <= f->dv; j++)
			{
				const double *c = f->p[(r + i) * f->nv + s + j], h = a[i] * b[j] * c[3];
				for (k = 0; k < 3; k++)
					p[k] += h * c[k];
				w += h;
			}
		for (k = 0; k < 3 && w != 0; k++)
			p[k] /= w;
		return;
	}
	curve_at(&f->c, u, p);
	if (f->kind == S_EXTRUSION)
		for (k = 0; k < 3; k++)
			p[k] += v * f->z[k];
	else
		about(f, v, p);
}

/* ---- writing ---- */

static int put_point(Iges *t, const double *p)
{
	const int id = text_new(&t->out, "CARTESIAN_POINT('',(");
	int i;
	t->points++;
	for (i = 0; i < 3; i++)
	{
		if (i)
			text_add(&t->out, ",");
		text_real(&t->out, p[i] * t->unit);
	}
	text_add(&t->out, "));\n");
	return id;
}

static int put_direction(Iges *t, const double *p)
{
	double d[3];
	int id, i;
	memcpy(d, p, sizeof(d));
	unit(d);
	id = text_new(&t->out, "DIRECTION('',(");
	for (i = 0; i < 3; i++)
	{
		if (i)
			text_add(&t->out, ",");
		text_real(&t->out, d[i]);
	}
	text_add(&t->out, "));\n");
	return id;
}

static int put_frame(Iges *t, const double *o, const double *z, const double *x)
{
	double q[3], k;
	int a, b, c, i;
	memcpy(q, x, sizeof(q));
	k = dot(q, z);
	for (i = 0; i < 3; i++)
		q[i] -= k * z[i];
	if (!(unit(q) > 1e-9))
	{
		const double e[3] = {fabs(z[0]) < 0.6, fabs(z[0]) >= 0.6, 0};
		cross(z, e, q);
		unit(q);
	}
	a = put_point(t, o);
	b = put_direction(t, z);
	c = put_direction(t, q);
	i = text_new(&t->out, "AXIS2_PLACEMENT_3D('',");
	text_ref(&t->out, a);
	text_add(&t->out, ",");
	text_ref(&t->out, b);
	text_add(&t->out, ",");
	text_ref(&t->out, c);
	text_add(&t->out, ");\n");
	return i;
}

/* The knots once each, with how many times. */
static void put_knots(Iges *t, const double *k, int n, int first)
{
	int i, j;
	text_add(&t->out, "(");
	for (i = 0; i < n; i = j)
	{
		for (j = i + 1; j < n && k[j] == k[i]; j++)
			;
		if (i)
			text_add(&t->out, ",");
		if (first)
			text_int(&t->out, j - i);
		else
			text_real(&t->out, k[i]);
	}
	text_add(&t->out, ")");
}

static int by_weight(const double (*p)[4], int n)
{
	int i;
	for (i = 1; i < n; i++)
		if (fabs(p[i][3] - p[0][3]) > 1e-12 * p[0][3])
			return 1;
	return 0;
}

static int put_curve(Iges *t, const Spline *s)
{
	const int first = t->out.last + 1, weights = by_weight((const double(*)[4])s->p, s->n);
	int i, id;
	for (i = 0; i < s->n; i++)
		put_point(t, s->p[i]);
	id = text_new(&t->out, weights ? "(BOUNDED_CURVE() B_SPLINE_CURVE(" : "B_SPLINE_CURVE_WITH_KNOTS('',");
	text_int(&t->out, s->deg);
	text_add(&t->out, ",(");
	for (i = 0; i < s->n; i++)
	{
		if (i)
			text_add(&t->out, ",");
		text_ref(&t->out, first + i);
	}
	text_add(&t->out, weights ? "),.UNSPECIFIED.,.F.,.F.) B_SPLINE_CURVE_WITH_KNOTS(" : "),.UNSPECIFIED.,.F.,.F.,");
	put_knots(t, s->k, s->n + s->deg + 1, 1);
	text_add(&t->out, ",");
	put_knots(t, s->k, s->n + s->deg + 1, 0);
	text_add(&t->out, ",.UNSPECIFIED.)");
	if (weights)
	{
		text_add(&t->out, " CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE((");
		for (i = 0; i < s->n; i++)
		{
			if (i)
				text_add(&t->out, ",");
			text_real(&t->out, s->p[i][3]);
		}
		text_add(&t->out, ")) REPRESENTATION_ITEM(''))");
	}
	text_add(&t->out, ";\n");
	return id;
}

static int put_grid(Iges *t, const Surface *f)
{
	const int first = t->out.last + 1, weights = by_weight((const double(*)[4])f->p, f->nu * f->nv);
	int i, j, id;
	for (i = 0; i < f->nu * f->nv; i++)
		put_point(t, f->p[i]);
	id = text_new(&t->out, weights ? "(BOUNDED_SURFACE() B_SPLINE_SURFACE(" : "B_SPLINE_SURFACE_WITH_KNOTS('',");
	text_int(&t->out, f->du);
	text_add(&t->out, ",");
	text_int(&t->out, f->dv);
	text_add(&t->out, ",(");
	for (i = 0; i < f->nu; i++)
	{
		text_add(&t->out, i ? "),(" : "(");
		for (j = 0; j < f->nv; j++)
		{
			if (j)
				text_add(&t->out, ",");
			text_ref(&t->out, first + i * f->nv + j);
		}
	}
	text_add(&t->out, weights ? ")),.UNSPECIFIED.,.F.,.F.,.F.) B_SPLINE_SURFACE_WITH_KNOTS(" : ")),.UNSPECIFIED.,.F.,.F.,.F.,");
	put_knots(t, f->ku, f->nu + f->du + 1, 1);
	text_add(&t->out, ",");
	put_knots(t, f->kv, f->nv + f->dv + 1, 1);
	text_add(&t->out, ",");
	put_knots(t, f->ku, f->nu + f->du + 1, 0);
	text_add(&t->out, ",");
	put_knots(t, f->kv, f->nv + f->dv + 1, 0);
	text_add(&t->out, ",.UNSPECIFIED.)");
	if (weights)
	{
		text_add(&t->out, " GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE((");
		for (i = 0; i < f->nu; i++)
		{
			text_add(&t->out, i ? "),(" : "(");
			for (j = 0; j < f->nv; j++)
			{
				if (j)
					text_add(&t->out, ",");
				text_real(&t->out, f->p[i * f->nv + j][3]);
			}
		}
		text_add(&t->out, "))) REPRESENTATION_ITEM('') SURFACE())");
	}
	text_add(&t->out, ";\n");
	return id;
}

static int put_surface(Iges *t, const Surface *f)
{
	int id, a, b;
	if (f->kind == S_SPLINE)
		id = put_grid(t, f);
	else if (f->kind == S_REVOLUTION)
	{
		int c;
		a = put_curve(t, &f->c);
		b = put_point(t, f->o);
		c = put_direction(t, f->z);
		id = text_new(&t->out, "AXIS1_PLACEMENT('',");
		text_ref(&t->out, b);
		text_add(&t->out, ",");
		text_ref(&t->out, c);
		text_add(&t->out, ");\n");
		b = id;
		id = text_new(&t->out, "SURFACE_OF_REVOLUTION('',");
		text_ref(&t->out, a);
		text_add(&t->out, ",");
		text_ref(&t->out, b);
		text_add(&t->out, ");\n");
	}
	else if (f->kind == S_EXTRUSION)
	{
		a = put_curve(t, &f->c);
		b = put_direction(t, f->z);
		id = text_new(&t->out, "VECTOR('',");
		text_ref(&t->out, b);
		text_add(&t->out, ",");
		text_real(&t->out, sqrt(dot(f->z, f->z)) * t->unit);
		text_add(&t->out, ");\n");
		b = id;
		id = text_new(&t->out, "SURFACE_OF_LINEAR_EXTRUSION('',");
		text_ref(&t->out, a);
		text_add(&t->out, ",");
		text_ref(&t->out, b);
		text_add(&t->out, ");\n");
	}
	else
	{
		static const char *const name[] = {"PLANE('',", "CYLINDRICAL_SURFACE('',", "CONICAL_SURFACE('',", "SPHERICAL_SURFACE('',", "TOROIDAL_SURFACE('',"};
		a = put_frame(t, f->o, f->z, f->x);
		id = text_new(&t->out, name[f->kind - S_PLANE]);
		text_ref(&t->out, a);
		if (f->kind != S_PLANE)
		{
			text_add(&t->out, ",");
			text_real(&t->out, f->a * t->unit);
		}
		if (f->kind == S_CONE || f->kind == S_TORUS)
		{
			text_add(&t->out, ",");
			text_real(&t->out, f->kind == S_CONE ? f->b : f->b * t->unit);
		}
		text_add(&t->out, ");\n");
		return id;
	}
	if (f->b != 0)
	{
		a = id;
		id = text_new(&t->out, "OFFSET_SURFACE('',");
		text_ref(&t->out, a);
		text_add(&t->out, ",");
		text_real(&t->out, f->b * t->unit);
		text_add(&t->out, ",.F.);\n");
	}
	return id;
}

static int put_two(Iges *t, const char *name, int a, int b)
{
	const int id = text_new(&t->out, name);
	text_ref(&t->out, a);
	if (b)
	{
		text_add(&t->out, ",");
		text_ref(&t->out, b);
	}
	text_add(&t->out, ");\n");
	return id;
}

/* FACE_BOUND of the curves of c. Returns its number, or 0. */
static int put_loop(Iges *t, const Chain *c)
{
	int i, id, err = 0, *edge = malloc((size_t)(c->n + 1) * sizeof(int));
	if (!edge)
		return 0;
	for (i = 0; i < c->n; i++)
	{
		const Spline *s = &c->s[i];
		double a[3], b[3];
		int p, q, k;
		curve_at(s, s->lo, a);
		curve_at(s, s->hi, b);
		k = put_curve(t, s);
		p = put_two(t, "VERTEX_POINT('',", put_point(t, a), 0);
		/* one vertex when it closes, else there would be nothing between the two */
		q = dist(a, b) < 1e-9 * (1 + fabs(a[0]) + fabs(a[1]) + fabs(a[2])) ? p : put_two(t, "VERTEX_POINT('',", put_point(t, b), 0);
		id = text_new(&t->out, "EDGE_CURVE('',");
		text_ref(&t->out, p);
		text_add(&t->out, ",");
		text_ref(&t->out, q);
		text_add(&t->out, ",");
		text_ref(&t->out, k);
		text_add(&t->out, ",.T.);\n");
		k = id;
		edge[i] = text_new(&t->out, "ORIENTED_EDGE('',*,*,");
		text_ref(&t->out, k);
		text_add(&t->out, c->back[i] ? ",.F.);\n" : ",.T.);\n");
	}
	id = text_new(&t->out, "EDGE_LOOP('',(");
	for (i = 0; i < c->n; i++)
	{
		if (i)
			text_add(&t->out, ",");
		text_ref(&t->out, edge[i]);
	}
	text_add(&t->out, "));\n");
	free(edge);
	if (err || !c->n)
		return 0;
	i = id;
	id = text_new(&t->out, "FACE_BOUND('',");
	text_ref(&t->out, i);
	/* it goes round for the normal of the surface, and STEP has it for that of the face */
	text_add(&t->out, t->turned ? ",.F.);\n" : ",.T.);\n");
	return id;
}

static int copy_spline(const Spline *a, Spline *b)
{
	const int err = new_spline(b, a->n, a->deg);
	if (err)
		return err;
	memcpy(b->k, a->k, (size_t)(a->n + a->deg + 1) * sizeof(double));
	memcpy(b->p, a->p, (size_t)a->n * sizeof(*b->p));
	b->lo = a->lo;
	b->hi = a->hi;
	return IGES_OK;
}

/* The line of a surface where its second parameter (across = 0) or its first is c. */
static int line_at(const Surface *f, int across, double c, Spline *s)
{
	int i, j, k, err;
	if (f->kind != S_SPLINE && !across)
	{
		err = copy_spline(&f->c, s);
		for (i = 0; i < s->n && !err; i++)
			if (f->kind == S_REVOLUTION)
				about(f, c, s->p[i]);
			else
				for (k = 0; k < 3; k++)
					s->p[i][k] += c * f->z[k];
		return err;
	}
	if (f->kind != S_SPLINE)
	{
		double p[3], o[3], x[3], y[3], z;
		curve_at(&f->c, c, p);
		if (f->kind == S_EXTRUSION)
		{
			const double meet[2] = {0, 1};
			err = new_spline(s, 2, 1);
			if (err)
				return err;
			for (k = 0; k < 3; k++)
			{
				s->p[0][k] = p[k];
				s->p[1][k] = p[k] + f->z[k];
			}
			s->p[0][3] = s->p[1][3] = 1;
			piece_knots(s, meet);
			return IGES_OK;
		}
		for (k = 0; k < 3; k++)
			o[k] = p[k] - f->o[k];
		z = dot(o, f->z);
		for (k = 0; k < 3; k++)
		{
			o[k] = f->o[k] + z * f->z[k];
			x[k] = p[k] - o[k];
		}
		cross(f->z, x, y);
		return arc(s, o, x, y, f->lo[1], f->hi[1]);
	}
	{
		const int n = across ? f->nv : f->nu, deg = across ? f->dv : f->du, many = across ? f->du : f->dv;
		const double *knots = across ? f->kv : f->ku;
		double b[32];
		const int from = basis(across ? f->ku : f->kv, across ? f->nu : f->nv, many, c, b);
		err = new_spline(s, n, deg);
		if (err)
			return err;
		for (i = 0; i < n; i++)
		{
			for (j = 0; j <= many; j++)
			{
				const double *p = across ? f->p[(from + j) * f->nv + i] : f->p[i * f->nv + from + j], w = b[j] * p[3];
				for (k = 0; k < 3; k++)
					s->p[i][k] += w * p[k];
				s->p[i][3] += w;
			}
			for (k = 0; k < 3; k++)
				s->p[i][k] /= s->p[i][3];
		}
		memcpy(s->k, knots, (size_t)(n + deg + 1) * sizeof(double));
		s->lo = f->lo[across];
		s->hi = f->hi[across];
	}
	return IGES_OK;
}

/* All around the surface, for one that nothing cuts. */
static int put_outline(Iges *t, const Surface *f)
{
	Chain c;
	int side, i, id = 0, err = IGES_OK;
	if (f->kind > S_EXTRUSION)
		return 0;
	memset(&c, 0, sizeof(c));
	for (side = 0; side < 4 && !err; side++)
	{
		const int across = side & 1;
		double p[3], q[3], length = 0;
		Spline s;
		err = line_at(f, across, side == 0 ? f->lo[1] : side == 1 ? f->hi[0] : side == 2 ? f->hi[1] : f->lo[0], &s);
		if (err)
			break;
		curve_at(&s, s.lo, p);
		for (i = 1; i <= 16; i++)
		{
			curve_at(&s, s.lo + (s.hi - s.lo) * i / 16, q);
			length += dist(p, q);
			memcpy(p, q, sizeof(p));
		}
		/* one that is a point is left out */
		if (length > 1e-9)
			err = add_to_chain(&c, &s, side > 1);
		else
			free_spline(&s);
	}
	if (!err)
		id = put_loop(t, &c);
	free_chain(&c);
	return id;
}

/* ---- colours ---- */

/* The number of the style of a colour, 0 without one */
static int style_of(Iges *t, int color, int depth)
{
	static const unsigned char usual[9][3] = {{0, 0, 0}, {0, 0, 0}, {255, 0, 0}, {0, 255, 0}, {0, 0, 255}, {255, 255, 0}, {255, 0, 255}, {0, 255, 255}, {255, 255, 255}};
	double c[3];
	int i, id, e = -1;
	(void)depth;
	if (!color || color > 8)
		return 0;
	if (color > 0)
	{
		if (t->style[color])
			return t->style[color];
		for (i = 0; i < 3; i++)
			c[i] = usual[color][i] / 255.0;
	}
	else
	{
		double *v;
		int n;
		e = entry(t, -(double)color);
		if (e < 0 || t->e[e].type != 314)
			return 0;
		if (t->e[e].used > 1)
			return t->e[e].used;
		n = parameters(t, e, &v);
		for (i = 0; i < 3; i++)
			c[i] = i < n ? (v[i] < 0 ? 0 : v[i] > 100 ? 1 : v[i] / 100) : 0;
		free(v);
	}
	id = text_new(&t->out, "COLOUR_RGB('',");
	for (i = 0; i < 3; i++)
	{
		if (i)
			text_add(&t->out, ",");
		text_real(&t->out, c[i]);
	}
	text_add(&t->out, ");\n");
	id = put_two(t, "FILL_AREA_STYLE_COLOUR('',", id, 0);
	i = text_new(&t->out, "FILL_AREA_STYLE('',(");
	text_ref(&t->out, id);
	text_add(&t->out, "));\n");
	id = put_two(t, "SURFACE_STYLE_FILL_AREA(", i, 0);
	i = text_new(&t->out, "SURFACE_SIDE_STYLE('',(");
	text_ref(&t->out, id);
	text_add(&t->out, "));\n");
	id = text_new(&t->out, "SURFACE_STYLE_USAGE(.BOTH.,");
	text_ref(&t->out, i);
	text_add(&t->out, ");\n");
	i = text_new(&t->out, "PRESENTATION_STYLE_ASSIGNMENT((");
	text_ref(&t->out, id);
	text_add(&t->out, "));\n");
	if (color > 0)
		t->style[color] = i;
	else
		t->e[e].used = i;
	return i;
}

/* ---- faces ---- */

static int put_face(Iges *t, const Surface *f, const int *loop, int n, int color)
{
	const int s = put_surface(t, f), style = style_of(t, color, 0);
	const int id = text_new(&t->out, "ADVANCED_FACE('',(");
	int i;
	for (i = 0; i < n; i++)
	{
		if (i)
			text_add(&t->out, ",");
		text_ref(&t->out, loop[i]);
	}
	text_add(&t->out, "),");
	text_ref(&t->out, s);
	text_add(&t->out, f->turned != t->turned ? ",.F.);\n" : ",.T.);\n");
	if (style)
	{
		text_new(&t->out, "STYLED_ITEM('',(");
		text_ref(&t->out, style);
		text_add(&t->out, "),");
		text_ref(&t->out, id);
		text_add(&t->out, ");\n");
	}
	if (t->nface == t->cface)
	{
		int *g = realloc(t->face, (t->cface = t->cface ? t->cface * 2 : 256) * sizeof(int));
		if (!g)
			return IGES_ERR_MEMORY;
		t->face = g;
	}
	t->face[t->nface++] = id;
	return IGES_OK;
}

/* Parameters past the seam of a closed surface are those of its other side. */
static void within(const Surface *f, double *p)
{
	int k;
	for (k = 0; k < 2; k++)
	{
		const double l = f->hi[k] - f->lo[k], other = p[!k] < f->lo[!k] ? f->lo[!k] : p[!k] > f->hi[!k] ? f->hi[!k] : p[!k];
		double a[3], b[3];
		if (p[k] >= f->lo[k] - 1e-9 * l && p[k] <= f->hi[k] + 1e-9 * l)
			continue;
		if (k)
		{
			surface_at(f, other, f->lo[1], a);
			surface_at(f, other, f->hi[1], b);
		}
		else
		{
			surface_at(f, f->lo[0], other, a);
			surface_at(f, f->hi[0], other, b);
		}
		if (dist(a, b) < 1e-6 * (1 + fabs(a[0]) + fabs(a[1]) + fabs(a[2])))
			p[k] -= l * floor((p[k] - f->lo[k]) / l);
	}
}

/* Some files that prefer the curves in the parameters have others that are elsewhere. */
static int on_surface(const Iges *t, double ptr, const Surface *f, const Chain *c)
{
	Chain b;
	Move one;
	int i, k, ok = 1;
	if (f->kind > S_EXTRUSION || entry(t, ptr) < 0)
		return 1;
	memset(&b, 0, sizeof(b));
	identity(&one);
	if (!chain(t, entry(t, ptr), &one, 0, &b, 0) && b.n)
	{
		double p[3], q[3], size = 0, near = 1e300;
		curve_at(&b.s[0], b.s[0].lo, p);
		within(f, p);
		surface_at(f, p[0], p[1], q);
		for (i = 0; i < c->n; i++)
			for (k = 0; k <= 8; k++)
			{
				const Spline *s = &c->s[i];
				double d, first[3];
				curve_at(&c->s[0], c->s[0].lo, first);
				curve_at(s, s->lo + (s->hi - s->lo) * k / 8, p);
				d = dist(p, first);
				size = d > size ? d : size;
				d = dist(p, q);
				near = d < near ? d : near;
			}
		ok = near < 0.3 * size;
	}
	free_chain(&b);
	return ok;
}

/* CURVE ON A PARAMETRIC SURFACE (142), or BOUNDARY (141): their curves in space, or the
 * others through the surface. */
static int read_bound(const Iges *t, int i, const Move *m, const Surface *f, Chain *c)
{
	double *v;
	Move a;
	int n, err = IGES_ERR_BITSTREAM, j;
	if (i < 0)
		return err;
	with_place(t, i, m, &a);
	n = parameters(t, i, &v);
	if (n < 0)
		return IGES_ERR_MEMORY;
	if (t->e[i].type == 142 && n >= 4)
	{
		if (entry(t, v[3]) >= 0)
			err = chain(t, entry(t, v[3]), &a, 0, c, 0);
		if (!err && c->n && n > 4 && v[4] == 1 && !on_surface(t, v[2], f, c))
			err = IGES_ERR_BITSTREAM;
		if ((err || !c->n) && f->kind <= S_EXTRUSION && entry(t, v[2]) >= 0)
		{
			Chain b;
			Move one;
			memset(&b, 0, sizeof(b));
			identity(&one);
			free_chain(c);
			err = chain(t, entry(t, v[2]), &one, 0, &b, 0);
			for (j = 0; j < b.n && !err; j++)
			{
				const Spline *q = &b.s[j];
				const int many = (q->n - q->deg) * 32 < 4000 ? (q->n - q->deg) * 32 : 4000;
				Spline s;
				int k;
				err = new_spline(&s, many + 1, 1);
				for (k = 0; k <= many && !err; k++)
				{
					double p[3];
					curve_at(q, q->lo + (q->hi - q->lo) * k / many, p);
					within(f, p);
					surface_at(f, p[0], p[1], s.p[k]);
					s.p[k][3] = 1;
					s.k[k + 1] = k;
				}
				if (!err)
				{
					s.k[many + 2] = s.hi = many;
					err = add_to_chain(c, &s, 0);
				}
			}
			free_chain(&b);
		}
	}
	else if (t->e[i].type == 141 && n >= 4)
	{
		/* kind, preference, surface, how many, then (curve, sense, how many, others) */
		int at_ = 4, k = whole(v[3]);
		err = IGES_OK;
		for (j = 0; j < k && !err; j++)
		{
			if (at_ + 2 >= n)
				err = IGES_ERR_BITSTREAM;
			else
			{
				const int others = whole(v[at_ + 2]);
				err = chain(t, entry(t, v[at_]), &a, v[at_ + 1] == 2, c, 0);
				at_ += 3 + (others > 0 && others < n ? others : 0);
			}
		}
	}
	else if (t->e[i].type == 100 || t->e[i].type == 102 || t->e[i].type == 104 || t->e[i].type == 106 || t->e[i].type == 110 || t->e[i].type == 112 || t->e[i].type == 126)
		err = chain(t, i, m, 0, c, 0);
	free(v);
	return err ? err : c->n ? IGES_OK : IGES_ERR_BITSTREAM;
}

/* Files with few digits have the point of a cone beside its axis: it is put on it, and
 * with it the curves that end there. */
static void points_on_axis(Surface *f)
{
	Spline *s = &f->c;
	double far = 0, foot[2][3], out[2];
	int i, k;
	f->tips = 0;
	if (f->kind != S_REVOLUTION || s->k[0] != s->k[s->deg] || s->k[s->n] != s->k[s->n + s->deg] || s->lo != s->k[0] || s->hi != s->k[s->n])
		return;
	for (i = 0; i < s->n; i++)
	{
		double d[3], z, r;
		for (k = 0; k < 3; k++)
			d[k] = s->p[i][k] - f->o[k];
		z = dot(d, f->z);
		for (k = 0; k < 3; k++)
			d[k] -= z * f->z[k];
		r = sqrt(dot(d, d));
		far = r > far ? r : far;
		if (i && i < s->n - 1)
			continue;
		for (k = 0; k < 3; k++)
			foot[i > 0][k] = f->o[k] + z * f->z[k];
		out[i > 0] = r;
	}
	for (i = 0; i < 2; i++)
		if (out[i] < far * 0.005)
		{
			memcpy(s->p[i ? s->n - 1 : 0], foot[i], 3 * sizeof(double));
			memcpy(f->tip[f->tips++], foot[i], 3 * sizeof(double));
			f->near = far * 0.01;
		}
}

static void to_tips(const Surface *f, Chain *c)
{
	int i, j, k;
	for (i = 0; i < c->n; i++)
		for (j = 0; j < 2; j++)
			for (k = 0; k < f->tips; k++)
			{
				Spline *s = &c->s[i];
				double *p = s->p[j ? s->n - 1 : 0];
				if (dist(p, f->tip[k]) < f->near)
					memcpy(p, f->tip[k], 3 * sizeof(double));
			}
}

/* The edges and points that loops share: read once per solid would be better, but files
 * have few loops per list. */
static int read_edges(const Iges *t, int i, const Move *m, const double *l, int nl, Chain *c)
{
	/* LOOP (508): how many, then (kind, list, index, sense, how many, (flag, curve)...) */
	int n = nl ? whole(l[0]) : 0, k = 1, j, err = IGES_OK;
	(void)i;
	for (j = 0; j < n && !err; j++)
	{
		int more, list;
		if (k + 4 >= nl)
			return IGES_ERR_BITSTREAM;
		more = whole(l[k + 4]);
		list = entry(t, l[k + 1]);
		if (l[k] == 0 && list >= 0 && t->e[list].type == 504)
		{
			double *v;
			const int ne = parameters(t, list, &v), index = whole(l[k + 2]);
			if (ne < 0)
				err = IGES_ERR_MEMORY;
			else if (index < 1 || index > (ne - 1) / 5)
				err = IGES_ERR_BITSTREAM;
			else
				err = chain(t, entry(t, v[1 + (index - 1) * 5]), m, l[k + 3] == 0, c, 0);
			free(v);
		}
		k += 5 + (more > 0 && more < nl ? 2 * more : 0);
	}
	return err;
}

static int add_loop(Iges *t, Chain *c, int *loop, int *n)
{
	const int id = put_loop(t, c);
	if (id)
		loop[(*n)++] = id;
	return id ? IGES_OK : IGES_ERR_BITSTREAM;
}

static int draw(Iges *t, int i, const Move *m, int color, int depth);

/* A surface and what cuts it. */
static int draw_face(Iges *t, int i, const Move *m, int color, const double *v, int n)
{
	const Entity *e = &t->e[i];
	const int of = e->type == 143 ? 1 : 0, from = e->type == 144 ? 3 : 3, surface = n > of ? entry(t, v[of]) : -1;
	int bounds = 0, k = 0, j, err, *loop;
	Surface f;
	if (e->type == 144)
		bounds = n > 3 ? whole(v[2]) + 1 : 0;
	else if (n > 2)
		bounds = whole(e->type == 143 ? v[2] : v[1]);
	if (surface < 0 || bounds < 0 || bounds > n - from)
		return IGES_ERR_BITSTREAM;
	err = read_surface(t, surface, m, &f, 0);
	if (err)
		return err;
	points_on_axis(&f);
	loop = calloc((size_t)bounds + 1, sizeof(int));
	if (!loop)
		err = IGES_ERR_MEMORY;
	if (!err && e->type == 144 && (v[1] == 0 || entry(t, v[3]) < 0))
	{
		/* its own outline */
		j = put_outline(t, &f);
		if (j)
			loop[k++] = j;
	}
	for (j = 0; j < bounds && !err; j++)
	{
		Chain c;
		const int b = entry(t, v[from + j]);
		if (e->type == 144 && !j && (v[1] == 0 || b < 0))
			continue;
		memset(&c, 0, sizeof(c));
		if (e->type == 510)
		{
			double *l = NULL;
			const int nl = b >= 0 && t->e[b].type == 508 ? parameters(t, b, &l) : -2;
			err = nl == -1 ? IGES_ERR_MEMORY : nl < 0 ? IGES_ERR_BITSTREAM : read_edges(t, b, m, l, nl, &c);
			free(l);
		}
		else
			err = read_bound(t, b, m, &f, &c);
		to_tips(&f, &c);
		if (!err && c.n)
			err = add_loop(t, &c, loop, &k);
		free_chain(&c);
		/* a hole that cannot be read is no reason to leave the face out */
		if (err == IGES_ERR_BITSTREAM && j)
			err = IGES_OK;
	}
	if (!err && !k && f.kind != S_SPHERE && f.kind != S_TORUS)
		err = IGES_ERR_BITSTREAM;
	if (!err)
		err = put_face(t, &f, loop, k, color);
	free(loop);
	free_surface(&f);
	return err;
}

/* One of a list, that says after each whether it is the same way round. */
static int draw_part(Iges *t, double ptr, double same, const Move *m, int color, int depth)
{
	const int had = t->turned;
	int err;
	t->turned = had != (same == 0);
	err = draw(t, entry(t, ptr), m, color, depth + 1);
	t->turned = had;
	return err;
}

static int draw(Iges *t, int i, const Move *m, int color, int depth)
{
	const Entity *e;
	double *v = NULL;
	Move a;
	int n, err = IGES_OK, j;
	if (i < 0 || depth > MAX_DEPTH)
		return IGES_OK;
	if (t->points > MAX_POINTS || t->out.failed)
		return t->out.failed ? IGES_ERR_MEMORY : IGES_OK;
	e = &t->e[i];
	if (e->color)
		color = e->color;
	with_place(t, i, m, &a);
	n = parameters(t, i, &v);
	if (n < 0)
		return IGES_ERR_MEMORY;
	switch (e->type)
	{
	case 143:
	case 144:
	case 510:
		err = draw_face(t, i, &a, color, v, n);
		break;
	case 108:
		/* a plane is drawn when a curve bounds it */
		if (e->form == 1 && n > 4 && entry(t, v[4]) >= 0)
		{
			Surface f;
			Chain c;
			int loop, k = 0;
			memset(&c, 0, sizeof(c));
			err = read_surface(t, i, m, &f, 0);
			if (!err)
				err = chain(t, entry(t, v[4]), &a, 0, &c, 0);
			if (!err)
				err = add_loop(t, &c, &loop, &k);
			if (!err)
				err = put_face(t, &f, &loop, 1, color);
			free_chain(&c);
			free_surface(&f);
		}
		break;
	case 114:
	case 118:
	case 120:
	case 122:
	case 128:
	case 140:
	case 196:
	case 198:
	{
		Surface f;
		err = read_surface(t, i, m, &f, 0);
		if (!err)
		{
			const int loop = f.b != 0 && f.kind <= S_EXTRUSION ? 0 : put_outline(t, &f);
			if (loop || f.kind == S_SPHERE || f.kind == S_TORUS)
				err = put_face(t, &f, &loop, loop ? 1 : 0, color);
			free_surface(&f);
		}
		break;
	}
	case 186:
		/* a shell, its sense, and those of the hollows */
		err = n > 1 ? draw_part(t, v[0], v[1], &a, color, depth) : IGES_ERR_BITSTREAM;
		for (j = 3; j + 1 < n && j < 3 + 2 * whole(v[2]) && !err; j += 2)
			err = draw_part(t, v[j], v[j + 1], &a, color, depth);
		break;
	case 514:
		for (j = 1; j + 1 < n && j < 1 + 2 * whole(v[0]) && !err; j += 2)
			err = draw_part(t, v[j], v[j + 1], &a, color, depth);
		break;
	case 184:
		/* solids and then their places */
		for (j = 0; n && j < whole(v[0]) && 1 + j < n && !err; j++)
		{
			const int k = 1 + whole(v[0]) + j;
			Move b;
			place(t, k < n ? entry(t, v[k]) : -1, &b, 0);
			multiply(&a, &b, &b);
			err = draw(t, entry(t, v[1 + j]), &b, color, depth + 1);
		}
		break;
	case 308:
		/* depth, name, how many */
		for (j = 0; n > 2 && j < whole(v[2]) && 3 + j < n && !err; j++)
		{
			const int k = entry(t, v[3 + j]);
			if (k >= 0 && !t->e[k].blank)
				err = draw(t, k, &a, color, depth + 1);
		}
		break;
	case 408:
	case 430:
		if (e->type == 408 && n > 3)
		{
			Move b;
			const double s = n > 4 && v[4] != 0 ? v[4] : 1;
			identity(&b);
			for (j = 0; j < 3; j++)
			{
				b.m[j][j] = s;
				b.m[j][3] = v[1 + j];
			}
			multiply(&a, &b, &a);
		}
		if (n)
			err = draw(t, entry(t, v[0]), &a, color, depth + 1);
		break;
	}
	free(v);
	if (err == IGES_ERR_BITSTREAM || err == IGES_ERR_VARIANT)
	{
		t->failed++;
		err = IGES_OK;
	}
	return err;
}

/* What others are made of is not drawn by itself. */
static int mark_used(Iges *t)
{
	int i, j;
	for (i = 0; i < t->n; i++)
	{
		double *v;
		int n, from = 0, to = 0, step = 1;
		switch (t->e[i].type)
		{
		case 144: from = 0; to = -1; break;
		case 143: from = 1; to = -1; break;
		case 142: from = 1; to = 4; break;
		case 141: from = 2; to = 3; break;
		case 510: from = 0; to = 1; break;
		case 514: from = 1; to = -1; step = 2; break;
		case 186: from = 0; to = -1; break;
		case 184: from = 1; to = -1; break;
		case 140: from = 4; to = 5; break;
		case 308: from = 3; to = -1; break;
		case 430: from = 0; to = 1; break;
		default: continue;
		}
		n = parameters(t, i, &v);
		if (n < 0)
			return IGES_ERR_MEMORY;
		for (j = from; j < n && (to < 0 || j < to); j += step)
		{
			const int k = entry(t, v[j]);
			/* counts are among them, and pointers to notes come after */
			if (k < 0 || (t->e[i].type == 144 && (j == 1 || j == 2 || j >= 4 + whole(v[2]))) || (t->e[i].type == 143 && (j == 2 || j >= 3 + whole(v[2]))) || (t->e[i].type == 186 && j != 0 && (j < 3 || !(j & 1) || j >= 3 + 2 * whole(v[2]))) || (t->e[i].type == 184 && j > whole(v[0])) || (t->e[i].type == 308 && j >= 3 + whole(v[2])) || (t->e[i].type == 514 && j > 2 * whole(v[0])))
				continue;
			t->e[k].used = 1;
		}
		free(v);
	}
	return IGES_OK;
}

int iges_to_step(const unsigned char *data, size_t size, char **out, size_t *out_size)
{
	Iges t;
	Move one;
	int i, pass, err;
	memset(&t, 0, sizeof(t));
	identity(&one);
	err = read_file(&t, data, size);
	if (!err)
		err = mark_used(&t);
	if (!err)
	{
		text_add(&t.out, "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('from IGES'),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n");
		text_new(&t.out, "(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.));\n");
		text_new(&t.out, "(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.));\n");
		text_new(&t.out, "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2)) REPRESENTATION_CONTEXT('',''));\n");
	}
	/* some files say that all of it depends on something else */
	for (pass = 0; pass < 2 && !err && !t.nface; pass++)
		for (i = 0; i < t.n && !err; i++)
		{
			const Entity *e = &t.e[i];
			if (e->used || e->blank || (e->depends && !pass) || e->type == 308 || (e->type == 510 && !pass) || e->type == 314)
				continue;
			err = draw(&t, i, &one, 0, 0);
		}
	if (!err && !t.nface)
		err = IGES_ERR_EMPTY;
	if (!err)
	{
		const int s = text_new(&t.out, "OPEN_SHELL('',(");
		size_t k;
		int m;
		for (k = 0; k < t.nface; k++)
		{
			if (k)
				text_add(&t.out, ",");
			text_ref(&t.out, t.face[k]);
		}
		text_add(&t.out, "));\n");
		m = text_new(&t.out, "SHELL_BASED_SURFACE_MODEL('',(");
		text_ref(&t.out, s);
		text_add(&t.out, "));\n");
		text_new(&t.out, "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(");
		text_ref(&t.out, m);
		text_add(&t.out, "),#3);\nENDSEC;\nEND-ISO-10303-21;\n");
		if (t.out.failed)
			err = IGES_ERR_MEMORY;
	}
	free(t.e);
	free(t.text);
	free(t.face);
	if (err)
		free(t.out.p);
	else
	{
		*out = t.out.p;
		*out_size = t.out.n;
	}
	return err;
}
