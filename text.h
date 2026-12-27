/*
 *  Numbers read and written, and the text of a STEP file as it grows. C library only.
 */

#ifndef _TEXT_H_
#define _TEXT_H_

#include <stddef.h>

typedef struct
{
	char *p;
	size_t n, cap;
	int last;              /* the number of the last instance */
	int failed;            /* no memory left */
} Text;

double text_number(const char *s);

void text_add(Text *t, const char *s);
void text_int(Text *t, int v);
void text_ref(Text *t, int v);            /* #12 */
void text_real(Text *t, double v);
int text_new(Text *t, const char *s);     /* #13=s: returns 13 */

#endif
