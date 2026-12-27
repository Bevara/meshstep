/*
 *  The syntax of STEP files (ISO 10303-21): instances by number, and their
 *  parameters. C library only.
 */

#ifndef _P21_H_
#define _P21_H_

#include <stddef.h>

typedef struct
{
	unsigned int id;
	unsigned int at;       /* where its first parenthesis is */
	unsigned short type;   /* in the order of p21_names; 0: not one of them; 1: several in one */
} P21Entity;

typedef struct
{
	const char *text, *end;
	P21Entity *e;
	size_t n, cap;
} P21;

int p21_open(P21 *s, const char *text, size_t size);
void p21_close(P21 *s);
/* The types that are read, sorted, from 2 on. */
unsigned short p21_type(const char *name, size_t n);

const P21Entity *p21_find(const P21 *s, unsigned int id);
/* The list of parameters: of the instance, or of its part of that name. NULL if there is none. */
const char *p21_list(const P21 *s, const P21Entity *e);
const char *p21_part(const P21 *s, const P21Entity *e, const char *name);
/* The first value of a list and the ones after; NULL at its end. */
const char *p21_first(const P21 *s, const char *list);
const char *p21_next(const P21 *s, const char *value);
const char *p21_nth(const P21 *s, const char *list, int i);
size_t p21_count(const P21 *s, const char *list);

const P21Entity *p21_ref(const P21 *s, const char *value);   /* NULL if it is not one */
double p21_real(const P21 *s, const char *value, double other);
int p21_true(const P21 *s, const char *value);               /* .T. */
int p21_is(const P21 *s, const char *value, const char *word);  /* an enumeration, a string or a type */

#endif
