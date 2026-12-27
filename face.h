/*
 *  Triangles for the faces of STEP files. C library only.
 */

#ifndef _FACE_H_
#define _FACE_H_

#include "geom.h"

typedef struct { double p[3], n[3]; } FaceVertex;
typedef struct { unsigned int v[3]; int color; } FaceTri;

typedef struct { size_t at, n; int state; } Edge;   /* state: 0 to be read, 1 read, -1 without one */

typedef struct
{
	const P21 *s;
	double angle;          /* radians in the unit of the file */
	double size;           /* of the models */
	double tol;            /* how far the triangles may be from the surfaces */
	FaceVertex *v;
	size_t nv, cv;
	FaceTri *t;
	size_t nt, ct;
	size_t faces, missed;  /* in all, and that could not be read */
	Edge *edge;            /* one per instance of the file */
	double (*pt)[3];       /* the points of the edges */
	size_t npt, cpt;
	double budget;         /* the points that may still be put in */
} Faces;

int faces_open(Faces *f, const P21 *s);
void faces_close(Faces *f);
/* An ADVANCED_FACE or a FACE_SURFACE. turned: its shell is the other way round. */
int face_add(Faces *f, const P21Entity *e, int turned, int color);

#endif
