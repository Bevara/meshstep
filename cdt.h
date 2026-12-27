/*
 *  Triangles in the plane between given points and lines: a constrained Delaunay
 *  triangulation. C library only.
 */

#ifndef _CDT_H_
#define _CDT_H_

#include <stddef.h>

typedef struct
{
	int v[3];
	int n[3];              /* the triangle across the side that faces each corner, or -1 */
	unsigned char fixed[3];
	unsigned char mark;
} CdtTri;

typedef struct
{
	double (*p)[2];
	int *of;               /* a triangle of each point */
	size_t np, cp;
	CdtTri *t;
	size_t nt, ct;
	int *stack;
	size_t cstack;
	int last;
	double eps;            /* points closer than this are one */
	long work;             /* the steps that may still be made to put lines in */
	int err;               /* out of memory */
} Cdt;

int cdt_open(Cdt *c, const double lo[2], const double hi[2], size_t points);
void cdt_close(Cdt *c);
/* The number of the point, from 3 on, or that of one at the same place; -1: failed. */
int cdt_point(Cdt *c, double x, double y);
/* A line between two points, that no triangle will cross. 0 if it could not be. */
int cdt_line(Cdt *c, int a, int b);
/* Marks 1 the triangles that an odd number of these segments (x, y, x, y) have at their
 * right, and 2 the others. Points put in later leave the marks right. */
int cdt_inside(Cdt *c, const double (*seg)[4], size_t n);
/* A point if it is in a triangle marked 1, and not so close to its corners. */
int cdt_point_inside(Cdt *c, double x, double y, double apart);

#endif
