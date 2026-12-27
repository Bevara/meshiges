/*
 *  Numbers read and written, and the text of a STEP file as it grows. C library only.
 */

#include "text.h"

#include <stdlib.h>
#include <string.h>
#include <math.h>

static double power(int n)
{
	static const double small[] = {1, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};
	double v = 1;
	while (n > 22)
	{
		v *= 1e22;
		n -= 22;
	}
	return v * small[n];
}

double text_number(const char *s)
{
	double v = 0;
	int minus = 0, digits = 0, e = 0;
	if (*s == '-' || *s == '+')
		minus = *s++ == '-';
	for (; *s >= '0' && *s <= '9'; s++)
		if (digits < 17 && (digits || *s != '0'))
		{
			v = v * 10 + (*s - '0');
			digits++;
		}
		else if (digits)
			e++;
	if (*s == '.')
		for (s++; *s >= '0' && *s <= '9'; s++)
			if (digits < 17)
			{
				v = v * 10 + (*s - '0');
				digits += digits || *s != '0';
				e--;
			}
	if (*s == 'E' || *s == 'e')
	{
		int x = 0, down = 0;
		s++;
		if (*s == '-' || *s == '+')
			down = *s++ == '-';
		for (; *s >= '0' && *s <= '9' && x < 1000; s++)
			x = x * 10 + (*s - '0');
		e += down ? -x : x;
	}
	if (e > 300 || e < -320)
		v = e > 0 && v != 0 ? 1e300 : 0;
	else
		v = e < 0 ? v / power(-e) : v * power(e);
	return minus ? -v : v;
}

static void add(Text *t, const char *s, size_t n)
{
	if (t->failed)
		return;
	if (t->n + n + 1 > t->cap)
	{
		const size_t cap = (t->cap ? t->cap * 2 : 65536) + n;
		char *p = realloc(t->p, cap);
		if (!p)
		{
			t->failed = 1;
			return;
		}
		t->p = p;
		t->cap = cap;
	}
	memcpy(t->p + t->n, s, n);
	t->n += n;
	t->p[t->n] = 0;
}

void text_add(Text *t, const char *s) { add(t, s, strlen(s)); }

void text_int(Text *t, int v)
{
	char b[16];
	int i = 16, minus = v < 0;
	unsigned int u = minus ? 0u - (unsigned int)v : (unsigned int)v;
	do
		b[--i] = (char)('0' + u % 10);
	while (u /= 10);
	if (minus)
		b[--i] = '-';
	add(t, b + i, (size_t)(16 - i));
}

void text_ref(Text *t, int v)
{
	add(t, "#", 1);
	text_int(t, v);
}

/* 16 digits and an exponent */
void text_real(Text *t, double v)
{
	char b[32];
	int n = 0, e = 0, i, last = 0;
	unsigned long long m;
	if (!(v == v) || v == 0 || v > 1e200 || v < -1e200)
	{
		add(t, "0.", 2);
		return;
	}
	if (v < 0)
	{
		b[n++] = '-';
		v = -v;
	}
	if (v < 1e-200)
	{
		add(t, "0.", 2);
		return;
	}
	if (v == floor(v) && v < 1e15)
	{
		/* most are whole numbers or have few digits */
		char d[20];
		int k = 0;
		m = (unsigned long long)v;
		do
			d[k++] = (char)('0' + m % 10);
		while (m /= 10);
		while (k)
			b[n++] = d[--k];
		b[n++] = '.';
		add(t, b, (size_t)n);
		return;
	}
	e = (int)floor(log10(v));
	{
		const double x = 15 - e < 0 ? v / power(e - 15) : v * power(15 - e);
		m = (unsigned long long)(x + 0.5);
	}
	if (m >= 10000000000000000ULL)
	{
		m = (m + 5) / 10;
		e++;
	}
	else if (m < 1000000000000000ULL)
	{
		m = (unsigned long long)((14 - e < 0 ? v / power(e - 14) : v * power(14 - e)) * 100 + 0.5);
		e--;
	}
	{
		char d[17];
		for (i = 15; i >= 0; i--)
		{
			d[i] = (char)('0' + m % 10);
			m /= 10;
			if (!last && d[i] != '0')
				last = i;
		}
		b[n++] = d[0];
		b[n++] = '.';
		for (i = 1; i <= last; i++)
			b[n++] = d[i];
	}
	add(t, b, (size_t)n);
	if (e)
	{
		add(t, "E", 1);
		text_int(t, e);
	}
}

int text_new(Text *t, const char *s)
{
	text_ref(t, ++t->last);
	add(t, "=", 1);
	text_add(t, s);
	return t->last;
}
