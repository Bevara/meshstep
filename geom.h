/*
 *  The curves and surfaces of STEP files (ISO 10303-42). C library only.
 */

#ifndef _GEOM_H_
#define _GEOM_H_

#include <math.h>
#include "p21.h"

typedef struct { double o[3], x[3], y[3], z[3]; } Frame;

typedef struct
{
	int deg, n;            /* n control points */
	double *k;             /* n + deg + 1 knots */
	double lo, hi;
} Knots;

typedef enum { C_LINE, C_CIRCLE, C_ELLIPSE, C_HYPERBOLA, C_PARABOLA, C_SPLINE } CurveKind;

typedef struct
{
	CurveKind kind;
	Frame f;               /* of a line: o, and x that is not of length 1 */
	double a, b;
	Knots u;
	double (*cp)[4];       /* multiplied by their weights */
	double lo, hi;         /* a part of it, or where it is defined */
	double period;         /* 0 if it is not closed */
	int bounded;
} Curve;

typedef enum { S_PLANE, S_CYLINDER, S_CONE, S_SPHERE, S_TORUS, S_SPLINE, S_EXTRUSION, S_REVOLUTION } SurfaceKind;

typedef struct
{
	SurfaceKind kind;
	Frame f;
	double a, b;           /* radii; of a cone, the radius and the tangent of its angle */
	Knots u, v;
	double (*cp)[4];       /* u.n rows of v.n */
	Curve c;               /* what is extruded or turned */
	double dir[3];
	double offset;
	double lo[2], hi[2];   /* where a spline is defined, or -1e30, 1e30 */
	double period[2];      /* 0 if it is not closed that way */
	int pole[2][2];        /* pole[0]: u says nothing at the lowest, highest v; pole[1]: v, at u */
	double (*grid)[3];     /* points to start from */
	int gu, gv;
} Surface;

/* angle: radians in the unit of the file. They return MESH_OK or an error. */
int geom_point(const P21 *s, const P21Entity *e, double *p);
int geom_frame(const P21 *s, const P21Entity *e, Frame *f);
int geom_curve(const P21 *s, const P21Entity *e, double angle, Curve *c);
int geom_surface(const P21 *s, const P21Entity *e, double angle, Surface *f);
/* A cone goes on past its point, and a torus may go through its axis: when p is
 * there, f becomes that side of it, whose normals are the other way. Returns 1 then. */
int surface_other_side(Surface *f, const double *p);
void geom_free_curve(Curve *c);
void geom_free_surface(Surface *f);

void curve_at(const Curve *c, double t, double *p, double *d);          /* d: the derivative, or NULL */
double curve_find(const Curve *c, const double *p);
void surface_at(const Surface *f, double u, double v, double *p, double *n);  /* n: the normal, or NULL */
/* The place of p. near: uv is where the last one was. Returns 1, or 2 if u says nothing
 * there, 3 if v does. */
int surface_find(const Surface *f, const double *p, double *uv, int near);

double v_dot(const double *a, const double *b);
void v_cross(const double *a, const double *b, double *r);
double v_unit(double *a);
double v_dist(const double *a, const double *b);

/* The solvers of the player do not have the ones of the C library. */
static inline double larger(double a, double b) { return a > b ? a : b; }
static inline double smaller(double a, double b) { return a < b ? a : b; }
static inline double length2(double x, double y) { return sqrt(x * x + y * y); }
static inline double rest(double a, double b) { return a - b * trunc(a / b); }

#endif
