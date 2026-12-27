/*
 *  STEP files (ISO 10303, AP203, AP214 and AP242): solids and surfaces, assemblies,
 *  colours, units and models that are triangles already.
 */

#include "mesh_reader.h"
#include "face.h"
#include "types.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
#define MAX_TRIANGLES 40000000
#define MAX_DEPTH 40

#define NO_COLOR (-1)
#define HIDDEN (-2)

typedef struct { double m[3][4]; } Move;

typedef struct { unsigned int item; int color, other; } Style;   /* other: one that may be for a copy only */

typedef struct
{
	const P21Entity *e;
	int group;             /* the first of those that are the same shape */
	double scale, angle;   /* its units: metres, radians */
	int state;             /* 0 to be read, 1 read */
	size_t v0, v1, t0, t1; /* what it has of its own */
	int open;              /* being placed */
	int placed;            /* in another one: 1 if a product leads to it, 2 otherwise */
	int product;           /* the group is a product, not a part of the shape of one */
	int solid;             /* the group has faces, so its triangles are not needed */
} Rep;

typedef struct { int parent, child; Move m; int color; } Link;

typedef struct
{
	P21 s;
	Faces f;
	Mesh *out;
	Style *style;
	size_t nstyle, cstyle;
	Rep *rep;
	size_t nrep, crep;
	Link *link;
	size_t nlink, clink;
	size_t steps;
	int colored;
} Step;

/* ---- places ---- */

static void frame_move(const Frame *f, Move *m)
{
	int i;
	for (i = 0; i < 3; i++)
	{
		m->m[i][0] = f->x[i];
		m->m[i][1] = f->y[i];
		m->m[i][2] = f->z[i];
		m->m[i][3] = f->o[i];
	}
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

static void identity(Move *m, double scale)
{
	memset(m, 0, sizeof(*m));
	m->m[0][0] = m->m[1][1] = m->m[2][2] = scale;
}

/* CARTESIAN_TRANSFORMATION_OPERATOR_3D: directions, a point and a number */
static int operator_move(const Step *t, const P21Entity *e, Move *m)
{
	const P21 *s = &t->s;
	const char *l = p21_list(s, e);
	double d[3][3], o[3] = {0, 0, 0}, scale = 1, k;
	int have[3] = {0, 0, 0}, n, i, after = 0;
	const char *q;
	/* (name, name, description, axis 1, axis 2, origin, scale, axis 3) */
	n = p21_count(s, l) > 5 ? (int)p21_count(s, l) - 5 : 0;
	q = p21_nth(s, l, n);
	for (n = 0; q; q = p21_next(s, q))
	{
		const P21Entity *r = p21_ref(s, q);
		if (r && r->type == T_CARTESIAN_POINT)
		{
			geom_point(s, r, o);
			after = 1;
		}
		else if (r && r->type == T_DIRECTION)
		{
			const int at = after ? 2 : n < 2 ? n : 2;
			geom_point(s, r, d[at]);
			have[at] = v_unit(d[at]) > 0;
			n++;
		}
		else if (*q == '$' && !after && n < 2)
			n++;
		else if (after && *q != '$' && !r)
			scale = p21_real(s, q, 1);
	}
	if (!have[0])
	{
		d[0][0] = 1;
		d[0][1] = d[0][2] = 0;
	}
	if (!have[2])
	{
		if (have[1])
			v_cross(d[0], d[1], d[2]);
		else
		{
			d[2][0] = d[2][1] = 0;
			d[2][2] = 1;
		}
	}
	/* at right angles */
	k = v_dot(d[0], d[2]);
	for (i = 0; i < 3; i++)
		d[0][i] -= k * d[2][i];
	if (!(v_unit(d[0]) > 0) || !(v_unit(d[2]) > 0))
		return 0;
	{
		double y[3];
		v_cross(d[2], d[0], y);
		if (have[1] && v_dot(y, d[1]) < 0)
			for (i = 0; i < 3; i++)
				y[i] = -y[i];
		memcpy(d[1], y, sizeof(y));
	}
	for (i = 0; i < 3; i++)
	{
		m->m[i][0] = d[0][i] * scale;
		m->m[i][1] = d[1][i] * scale;
		m->m[i][2] = d[2][i] * scale;
		m->m[i][3] = o[i];
	}
	return 1;
}

static int place(const Step *t, const P21Entity *e, Move *m)
{
	Frame f;
	if (e && e->type == T_CARTESIAN_TRANSFORMATION_OPERATOR_3D)
		return operator_move(t, e, m);
	if (geom_frame(&t->s, e, &f))
		return 0;
	frame_move(&f, m);
	return 1;
}

/* What brings the place from onto the place to; units is by how much what is moved
 * is made larger. */
static int from_to(const Step *t, const P21Entity *from, const P21Entity *to, double units, Move *m)
{
	Move a, b, c;
	int i, j;
	if (!place(t, from, &a) || !place(t, to, &b))
		return 0;
	/* a has axes at right angles, of length 1 */
	for (i = 0; i < 3; i++)
	{
		c.m[i][3] = 0;
		for (j = 0; j < 3; j++)
		{
			c.m[i][j] = a.m[j][i] * units;
			c.m[i][3] -= a.m[j][i] * a.m[j][3] * units;
		}
	}
	multiply(&b, &c, m);
	return 1;
}

/* ---- colours ---- */

static int by_item(const void *a, const void *b)
{
	const Style *x = a, *y = b;
	return x->item < y->item ? -1 : x->item > y->item;
}

/* The first colour that a style leads to, but for those of lines and points. */
static int find_color(Step *t, const P21Entity *e, int depth)
{
	const P21 *s = &t->s;
	const char *p, *l;
	int c;
	if (!e || depth > 10 || ++t->steps > 400)
		return NO_COLOR;
	l = p21_list(s, e);
	switch (e->type)
	{
	case T_CURVE_STYLE:
	case T_POINT_STYLE:
		return NO_COLOR;
	case T_COLOUR_RGB:
	{
		int i;
		for (c = 0, i = 1; i < 4; i++)
		{
			const double v = p21_real(s, p21_nth(s, l, i), 0.5);
			c = c << 8 | (int)((v < 0 ? 0 : v > 1 ? 1 : v) * 255 + 0.5);
		}
		return c;
	}
	case T_DRAUGHTING_PRE_DEFINED_COLOUR:
	case T_PRE_DEFINED_COLOUR:
	{
		static const struct { const char *name; int c; } names[] = {{"red", 0xFF0000}, {"green", 0x00FF00}, {"blue", 0x0000FF}, {"yellow", 0xFFFF00}, {"magenta", 0xFF00FF}, {"cyan", 0x00FFFF}, {"black", 0x000000}, {"white", 0xFFFFFF}};
		size_t i;
		for (i = 0; i < sizeof(names) / sizeof(*names); i++)
			if (p21_is(s, p21_first(s, l), names[i].name))
				return names[i].c;
		return NO_COLOR;
	}
	}
	for (p = s->text + e->at; p < s->end && *p != ';'; p++)
	{
		if (*p == '\'')
			for (p++; p < s->end && *p != '\''; p++)
				;
		else if (*p == '#' && (c = find_color(t, p21_ref(s, p), depth + 1)) >= 0)
			return c;
		if (p >= s->end)
			break;
	}
	return NO_COLOR;
}

static int read_styles(Step *t)
{
	const P21 *s = &t->s;
	size_t i;
	for (i = 0; i < s->n; i++)
	{
		const P21Entity *e = &s->e[i], *o;
		const char *l = p21_list(s, e), *q;
		Style *y;
		int c = NO_COLOR;
		if (e->type != T_STYLED_ITEM && e->type != T_OVER_RIDING_STYLED_ITEM)
			continue;
		o = p21_ref(s, p21_nth(s, l, 2));
		if (!o)
			continue;
		for (q = p21_first(s, p21_nth(s, l, 1)); q && c < 0; q = p21_next(s, q))
		{
			t->steps = 0;
			c = find_color(t, p21_ref(s, q), 0);
		}
		if (c < 0)
			continue;
		if (mesh_grow((void **)&t->style, &t->cstyle, t->nstyle, 1, sizeof(Style)))
			return MESH_ERR_MEMORY;
		y = &t->style[t->nstyle++];
		y->item = o->id;
		y->color = c;
		y->other = e->type == T_OVER_RIDING_STYLED_ITEM;
	}
	for (i = 0; i < s->n; i++)
	{
		const char *q;
		if (s->e[i].type != T_INVISIBILITY)
			continue;
		for (q = p21_first(s, p21_first(s, p21_list(s, &s->e[i]))); q; q = p21_next(s, q))
		{
			const P21Entity *e = p21_ref(s, q), *o;
			if (!e || e->type != T_STYLED_ITEM || !(o = p21_ref(s, p21_nth(s, p21_list(s, e), 2))))
				continue;
			if (mesh_grow((void **)&t->style, &t->cstyle, t->nstyle, 1, sizeof(Style)))
				return MESH_ERR_MEMORY;
			t->style[t->nstyle].item = o->id;
			t->style[t->nstyle].other = 0;
			t->style[t->nstyle++].color = HIDDEN;
		}
	}
	if (t->nstyle)
		qsort(t->style, t->nstyle, sizeof(Style), by_item);
	return MESH_OK;
}

static int color_of(const Step *t, const P21Entity *e, int other)
{
	size_t lo = 0, hi = t->nstyle;
	int own = 0;
	while (lo < hi)
	{
		const size_t mid = (lo + hi) / 2;
		if (t->style[mid].item < e->id)
			lo = mid + 1;
		else
			hi = mid;
	}
	for (; lo < t->nstyle && t->style[lo].item == e->id; lo++)
	{
		if (t->style[lo].color == HIDDEN)
			return HIDDEN;
		if (own && t->style[lo].other)
			continue;
		other = t->style[lo].color;
		own |= !t->style[lo].other;
	}
	return other;
}

/* ---- units ---- */

static double prefix(const P21 *s, const char *p)
{
	static const struct { const char *name; double v; } names[] = {{"MILLI", 1e-3}, {"CENTI", 1e-2}, {"DECI", 1e-1}, {"MICRO", 1e-6}, {"NANO", 1e-9}, {"KILO", 1e3}, {"DECA", 10}, {"HECTO", 100}};
	size_t i;
	for (i = 0; i < sizeof(names) / sizeof(*names); i++)
		if (p21_is(s, p, names[i].name))
			return names[i].v;
	return 1;
}

/* In metres or radians. */
static double unit(const P21 *s, const P21Entity *e, int depth)
{
	const char *l = p21_part(s, e, "SI_UNIT");
	if (l)
		return prefix(s, p21_first(s, l));
	l = p21_part(s, e, "CONVERSION_BASED_UNIT");
	if (l && depth < 4)
	{
		/* a number of another one: LENGTH_MEASURE_WITH_UNIT(value, unit) */
		const P21Entity *m = p21_ref(s, p21_nth(s, l, 1));
		const char *v = p21_first(s, p21_list(s, m));
		if (m && m->type == T_COMPLEX)
			v = p21_first(s, p21_part(s, m, "MEASURE_WITH_UNIT"));
		if (v)
			return p21_real(s, v, 1) * unit(s, p21_ref(s, p21_next(s, v)), depth + 1);
	}
	return 1;
}

static void read_units(const P21 *s, const P21Entity *context, Rep *r)
{
	const char *q;
	r->scale = 1e-3;
	r->angle = 1;
	for (q = p21_first(s, p21_first(s, p21_part(s, context, "GLOBAL_UNIT_ASSIGNED_CONTEXT"))); q; q = p21_next(s, q))
	{
		const P21Entity *u = p21_ref(s, q);
		const double v = unit(s, u, 0);
		if (!(v > 1e-15 && v < 1e15))
			continue;
		if (p21_part(s, u, "LENGTH_UNIT"))
			r->scale = v;
		else if (p21_part(s, u, "PLANE_ANGLE_UNIT"))
			r->angle = v;
	}
}

/* ---- models that are triangles ---- */

static int triangles(Step *t, const P21Entity *e, int color)
{
	const P21 *s = &t->s;
	Faces *f = &t->f;
	const int complex = e->type == T_COMPLEX_TRIANGULATED_FACE || e->type == T_COMPLEX_TRIANGULATED_SURFACE_SET;
	const int is_face = e->type == T_TRIANGULATED_FACE || e->type == T_COMPLEX_TRIANGULATED_FACE;
	const char *l = p21_list(s, e), *q, *r, *norm, *index, *first;
	const P21Entity *c = p21_ref(s, p21_nth(s, l, 1));
	double (*p)[3] = NULL, (*n)[3] = NULL;
	unsigned int *of = NULL;
	size_t np, nn, ni, i, base = f->nv, count;
	int k, err = MESH_OK, part;
	if (!c || c->type != T_COORDINATES_LIST)
		return MESH_OK;
	norm = p21_nth(s, l, 3);
	index = norm ? p21_next(s, norm) : NULL;
	if (is_face && index)
		index = p21_next(s, index);
	first = index ? p21_next(s, index) : NULL;
	if (!first)
		return MESH_OK;
	q = p21_nth(s, p21_list(s, c), 2);
	np = p21_count(s, q);
	nn = p21_count(s, norm);
	ni = p21_count(s, index);
	count = ni ? ni : np;
	if (!np || !count)
		return MESH_OK;
	p = calloc(np, sizeof(*p));
	n = calloc(nn + 1, sizeof(*n));
	of = calloc(count, sizeof(*of));
	if (!p || !n || !of || mesh_grow((void **)&f->v, &f->cv, f->nv, count, sizeof(FaceVertex)))
		err = MESH_ERR_MEMORY;
	for (i = 0, q = p21_first(s, q); !err && q && i < np; i++, q = p21_next(s, q))
		for (k = 0, r = p21_first(s, q); r && k < 3; k++, r = p21_next(s, r))
			p[i][k] = p21_real(s, r, 0);
	for (i = 0, q = p21_first(s, norm); !err && q && i < nn; i++, q = p21_next(s, q))
		for (k = 0, r = p21_first(s, q); r && k < 3; k++, r = p21_next(s, r))
			n[i][k] = p21_real(s, r, 0);
	for (i = 0; !err && i < count; i++)
		of[i] = (unsigned int)i + 1;
	for (i = 0, q = p21_first(s, index); !err && q && i < ni; i++, q = p21_next(s, q))
		of[i] = (unsigned int)smaller(larger(0, p21_real(s, q, 0)), 4e9);
	for (i = 0; !err && i < count; i++)
	{
		FaceVertex *v = &f->v[f->nv + i];
		memset(v, 0, sizeof(*v));
		if (of[i] && of[i] <= np)
			memcpy(v->p, p[of[i] - 1], sizeof(v->p));
		if (nn == 1 || nn == count)
			memcpy(v->n, n[nn == 1 ? 0 : i], sizeof(v->n));
	}
	if (!err)
		f->nv += count;
	/* lists of three, or of strips, then of fans */
	for (part = 0; !err && part < (complex ? 2 : 1); part++)
	{
		for (q = p21_first(s, first); q && !err; q = p21_next(s, q))
		{
			size_t a = 0, b = 0, d, at = 0;
			for (r = p21_first(s, q); r && !err; r = p21_next(s, r), at++)
			{
				const double x = p21_real(s, r, 0);
				d = x >= 1 && x <= (double)count ? (size_t)x - 1 : 0;
				if (at >= 2 && a != b && b != d && a != d)
				{
					const int back = complex && !part && (at & 1);
					FaceTri *o;
					if (mesh_grow((void **)&f->t, &f->ct, f->nt, 1, sizeof(FaceTri)))
					{
						err = MESH_ERR_MEMORY;
						break;
					}
					o = &f->t[f->nt++];
					o->v[0] = (unsigned int)(base + (back ? b : a));
					o->v[1] = (unsigned int)(base + (back ? a : b));
					o->v[2] = (unsigned int)(base + d);
					o->color = color;
				}
				if (at < 2 ? at == 0 : complex && !part)
					a = at ? b : d;
				b = d;
			}
		}
		first = p21_next(s, first);
		if (!first)
			break;
	}
	free(p);
	free(n);
	free(of);
	return err;
}

/* ---- shapes ---- */

/* What is under e, but for what is placed. */
static int shape(Step *t, const P21Entity *e, int turned, int color, int tessellated, int depth)
{
	const P21 *s = &t->s;
	const char *l, *q;
	int err = MESH_OK, i;
	if (!e || depth > 12)
		return MESH_OK;
	color = color_of(t, e, color);
	if (color == HIDDEN)
		return MESH_OK;
	l = p21_list(s, e);
	switch (e->type)
	{
	case T_ADVANCED_FACE:
	case T_FACE_SURFACE:
		if (t->f.nt > MAX_TRIANGLES)
			return MESH_ERR_MEMORY;
		return face_add(&t->f, e, turned, color);
	case T_ORIENTED_FACE:
	case T_ORIENTED_CLOSED_SHELL:
	case T_ORIENTED_OPEN_SHELL:
		q = p21_nth(s, l, 2);
		return shape(t, p21_ref(s, q), q && !p21_true(s, p21_next(s, q)) ? !turned : turned, color, tessellated, depth + 1);
	case T_MANIFOLD_SOLID_BREP:
	case T_FACETED_BREP:
		return shape(t, p21_ref(s, p21_nth(s, l, 1)), turned, color, tessellated, depth + 1);
	case T_BREP_WITH_VOIDS:
		err = shape(t, p21_ref(s, p21_nth(s, l, 1)), turned, color, tessellated, depth + 1);
		l = p21_nth(s, l, 2);
		i = 0;
		break;
	case T_CLOSED_SHELL:
	case T_OPEN_SHELL:
	case T_CONNECTED_FACE_SET:
	case T_SHELL_BASED_SURFACE_MODEL:
	case T_FACE_BASED_SURFACE_MODEL:
		i = 1;
		break;
	case T_TESSELLATED_SOLID:
	case T_TESSELLATED_SHELL:
	case T_TESSELLATED_GEOMETRIC_SET:
		if (!tessellated)
			return MESH_OK;
		i = 1;
		break;
	case T_TRIANGULATED_FACE:
	case T_COMPLEX_TRIANGULATED_FACE:
	case T_TRIANGULATED_SURFACE_SET:
	case T_COMPLEX_TRIANGULATED_SURFACE_SET:
		return tessellated ? triangles(t, e, color) : MESH_OK;
	case T_COMPLEX:
	{
		/* a solid with more to say about it */
		const char *b = p21_part(s, e, "MANIFOLD_SOLID_BREP");
		if (b)
			err = shape(t, p21_ref(s, p21_first(s, b)), turned, color, tessellated, depth + 1);
		b = p21_first(s, p21_part(s, e, "BREP_WITH_VOIDS"));
		for (q = p21_first(s, b); q && !err; q = p21_next(s, q))
			err = shape(t, p21_ref(s, q), turned, color, tessellated, depth + 1);
		return err;
	}
	default:
		return MESH_OK;
	}
	for (q = p21_first(s, i ? p21_nth(s, l, i) : l); q && !err; q = p21_next(s, q))
		err = shape(t, p21_ref(s, q), turned, color, tessellated, depth + 1);
	return err;
}

static int is_solid(const P21Entity *e)
{
	switch (e->type)
	{
	case T_MANIFOLD_SOLID_BREP:
	case T_FACETED_BREP:
	case T_BREP_WITH_VOIDS:
	case T_SHELL_BASED_SURFACE_MODEL:
	case T_FACE_BASED_SURFACE_MODEL:
	case T_CLOSED_SHELL:
	case T_OPEN_SHELL:
	case T_ADVANCED_FACE:
	case T_FACE_SURFACE: return 1;
	}
	return 0;
}

/* ---- representations ---- */

static const char *rep_list(const P21 *s, const P21Entity *e)
{
	return e->type == T_COMPLEX ? p21_part(s, e, "REPRESENTATION") : p21_list(s, e);
}

static int is_rep(const P21 *s, const P21Entity *e)
{
	switch (e->type)
	{
	case T_REPRESENTATION:
	case T_SHAPE_REPRESENTATION:
	case T_ADVANCED_BREP_SHAPE_REPRESENTATION:
	case T_MANIFOLD_SURFACE_SHAPE_REPRESENTATION:
	case T_FACETED_BREP_SHAPE_REPRESENTATION:
	case T_GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION:
	case T_GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION:
	case T_SHAPE_REPRESENTATION_WITH_PARAMETERS:
	case T_TESSELLATED_SHAPE_REPRESENTATION: return 1;
	case T_COMPLEX: return p21_part(s, e, "REPRESENTATION") && p21_part(s, e, "SHAPE_REPRESENTATION");
	}
	return 0;
}

static int rep_of(const Step *t, const P21Entity *e)
{
	size_t lo = 0, hi = t->nrep;
	if (!e)
		return -1;
	/* in the order of the instances */
	while (lo < hi)
	{
		const size_t mid = (lo + hi) / 2;
		if (t->rep[mid].e < e)
			lo = mid + 1;
		else
			hi = mid;
	}
	return lo < t->nrep && t->rep[lo].e == e ? (int)lo : -1;
}

static int group(const Step *t, int r)
{
	while (t->rep[r].group != r)
		r = t->rep[r].group;
	return r;
}

/* The representation of a PRODUCT_DEFINITION, by SHAPE_DEFINITION_REPRESENTATION. */
typedef struct { const P21Entity *product; int rep; } Product;

static int find_product(const Product *p, size_t n, const P21Entity *e)
{
	size_t i;
	for (i = 0; e && i < n; i++)
		if (p[i].product == e)
			return p[i].rep;
	return -1;
}

static int has_item(const Step *t, int r, const P21Entity *e)
{
	const P21 *s = &t->s;
	const char *q;
	for (q = p21_first(s, p21_nth(s, rep_list(s, t->rep[r].e), 1)); q; q = p21_next(s, q))
		if (p21_ref(s, q) == e)
			return 1;
	return 0;
}

/* From the place from of the part to the place to of the whole; without from, to is
 * what moves the part. */
static int add_link(Step *t, int parent, int child, const P21Entity *from, const P21Entity *to, int color)
{
	Link *k;
	Move m;
	if (mesh_grow((void **)&t->link, &t->clink, t->nlink, 1, sizeof(Link)))
		return MESH_ERR_MEMORY;
	k = &t->link[t->nlink];
	k->parent = parent;
	k->child = child;
	k->color = color;
	identity(&k->m, t->rep[child].scale / t->rep[parent].scale);
	if (!from && place(t, to, &m))
		multiply(&m, &k->m, &k->m);
	else if (from)
		from_to(t, from, to, t->rep[child].scale / t->rep[parent].scale, &k->m);
	t->nlink++;
	return MESH_OK;
}

static int read_structure(Step *t)
{
	const P21 *s = &t->s;
	Product *product = NULL;
	size_t np = 0, cp = 0, i;
	int err = MESH_OK, a, b;
	for (i = 0; i < s->n; i++)
		if (is_rep(s, &s->e[i]))
		{
			Rep *r;
			const char *l = rep_list(s, &s->e[i]);
			if (mesh_grow((void **)&t->rep, &t->crep, t->nrep, 1, sizeof(Rep)))
				return MESH_ERR_MEMORY;
			r = &t->rep[t->nrep];
			memset(r, 0, sizeof(*r));
			r->e = &s->e[i];
			r->group = (int)t->nrep++;
			read_units(s, p21_ref(s, p21_nth(s, l, 2)), r);
		}
	for (i = 0; i < s->n && !err; i++)
		if (s->e[i].type == T_SHAPE_DEFINITION_REPRESENTATION)
		{
			/* (PRODUCT_DEFINITION_SHAPE(name, description, product), representation) */
			const char *l = p21_list(s, &s->e[i]);
			const P21Entity *d = p21_ref(s, p21_first(s, l));
			const int r = rep_of(t, p21_ref(s, p21_nth(s, l, 1)));
			if (!d || d->type != T_PRODUCT_DEFINITION_SHAPE || r < 0)
				continue;
			if (mesh_grow((void **)&product, &cp, np, 1, sizeof(Product)))
				err = MESH_ERR_MEMORY;
			else
			{
				product[np].product = p21_ref(s, p21_nth(s, p21_list(s, d), 2));
				product[np++].rep = r;
			}
		}
	/* the same shape said twice */
	for (i = 0; i < s->n && !err; i++)
	{
		const P21Entity *e = &s->e[i];
		const char *l = e->type == T_SHAPE_REPRESENTATION_RELATIONSHIP || e->type == T_REPRESENTATION_RELATIONSHIP ? p21_list(s, e) : NULL;
		if (e->type == T_COMPLEX && !p21_part(s, e, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"))
			l = p21_part(s, e, "REPRESENTATION_RELATIONSHIP");
		if (!l)
			continue;
		a = rep_of(t, p21_ref(s, p21_nth(s, l, 2)));
		b = rep_of(t, p21_ref(s, p21_nth(s, l, 3)));
		if (a < 0 || b < 0)
			continue;
		a = group(t, a);
		b = group(t, b);
		if (a < b)
			t->rep[b].group = a;
		else
			t->rep[a].group = b;
	}
	for (i = 0; i < t->nrep; i++)
		t->rep[i].group = group(t, (int)i);
	for (i = 0; i < np; i++)
		if (product[i].product && (product[i].product->type == T_PRODUCT_DEFINITION || product[i].product->type == T_PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS))
			t->rep[t->rep[product[i].rep].group].product = 1;
	/* one in another */
	for (i = 0; i < s->n && !err; i++)
	{
		const P21Entity *e = &s->e[i], *n, *d, *x, *y;
		const char *l, *m;
		int swap = 0;
		if (e->type != T_CONTEXT_DEPENDENT_SHAPE_REPRESENTATION)
			continue;
		/* (relationship, PRODUCT_DEFINITION_SHAPE(name, description, use of a product)) */
		l = p21_list(s, e);
		n = p21_ref(s, p21_first(s, l));
		d = p21_ref(s, p21_nth(s, l, 1));
		l = p21_part(s, n, "REPRESENTATION_RELATIONSHIP");
		m = p21_part(s, n, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION");
		if (!l || !m)
			continue;
		a = rep_of(t, p21_ref(s, p21_nth(s, l, 2)));
		b = rep_of(t, p21_ref(s, p21_nth(s, l, 3)));
		if (a < 0 || b < 0 || a == b)
			continue;
		/* most say the part first, some the whole */
		d = p21_ref(s, p21_nth(s, p21_list(s, d), 2));
		if (d && d->type == T_NEXT_ASSEMBLY_USAGE_OCCURRENCE)
		{
			const int whole = find_product(product, np, p21_ref(s, p21_nth(s, p21_list(s, d), 3)));
			const int part = find_product(product, np, p21_ref(s, p21_nth(s, p21_list(s, d), 4)));
			if (whole >= 0 && part >= 0 && t->rep[whole].group == t->rep[a].group && t->rep[part].group == t->rep[b].group && t->rep[a].group != t->rep[b].group)
				swap = 1;
		}
		d = p21_ref(s, p21_first(s, m));
		x = y = NULL;
		if (d && d->type == T_ITEM_DEFINED_TRANSFORMATION)
		{
			x = p21_ref(s, p21_nth(s, p21_list(s, d), 2));
			y = p21_ref(s, p21_nth(s, p21_list(s, d), 3));
			if (x && y && !has_item(t, a, x) && has_item(t, b, x) && has_item(t, a, y))
			{
				/* the places are said the other way round */
				const P21Entity *z = x;
				x = y;
				y = z;
			}
		}
		else if (d && d->type == T_CARTESIAN_TRANSFORMATION_OPERATOR_3D)
		{
			err = add_link(t, swap ? a : b, swap ? b : a, NULL, d, NO_COLOR);
			continue;
		}
		err = swap ? add_link(t, a, b, y, x, NO_COLOR) : add_link(t, b, a, x, y, NO_COLOR);
	}
	/* and copies */
	for (i = 0; i < t->nrep && !err; i++)
	{
		const char *q = p21_first(s, p21_nth(s, rep_list(s, t->rep[i].e), 1));
		for (; q && !err; q = p21_next(s, q))
		{
			const P21Entity *e = p21_ref(s, q), *m;
			if (e && is_solid(e))
				t->rep[t->rep[i].group].solid = 1;
			if (!e || e->type != T_MAPPED_ITEM)
				continue;
			/* MAPPED_ITEM(name, REPRESENTATION_MAP(place, representation), place) */
			m = p21_ref(s, p21_nth(s, p21_list(s, e), 1));
			a = m && m->type == T_REPRESENTATION_MAP ? rep_of(t, p21_ref(s, p21_nth(s, p21_list(s, m), 1))) : -1;
			b = color_of(t, e, NO_COLOR);
			if (a >= 0 && b != HIDDEN)
				err = add_link(t, (int)i, a, p21_ref(s, p21_first(s, p21_list(s, m))), p21_ref(s, p21_nth(s, p21_list(s, e), 2)), b);
		}
	}
	/* what a product leads to; the views and the like, that show it again, do not count */
	for (i = 0; i < t->nrep; i++)
		t->rep[i].placed = 0;
	for (a = 1; a;)
		for (a = 0, i = 0; i < t->nlink; i++)
		{
			const Rep *p = &t->rep[t->rep[t->link[i].parent].group];
			Rep *c = &t->rep[t->rep[t->link[i].child].group];
			if (p != c && (p->product || p->placed == 1) && c->placed != 1)
				a = c->placed = 1;
			else if (p != c && !c->placed)
				c->placed = 2;
		}
	free(product);
	return err;
}

static int read_rep(Step *t, Rep *r)
{
	const P21 *s = &t->s;
	const int color = color_of(t, r->e, NO_COLOR), tessellated = !t->rep[r->group].solid;
	const char *q;
	int err = MESH_OK;
	r->state = 1;
	r->v0 = t->f.nv;
	r->t0 = t->f.nt;
	t->f.angle = r->angle;
	for (q = p21_first(s, p21_nth(s, rep_list(s, r->e), 1)); q && !err; q = p21_next(s, q))
		err = shape(t, p21_ref(s, q), 0, color, tessellated, 0);
	r->v1 = t->f.nv;
	r->t1 = t->f.nt;
	return err;
}

static int copy(Step *t, const Rep *r, const Move *m, int color)
{
	const Faces *f = &t->f;
	Mesh *o = t->out;
	const size_t base = o->nv;
	MeshVertex *v;
	size_t i;
	int k, err, back;
	if (r->t1 == r->t0)
		return MESH_OK;
	if (o->nt + (r->t1 - r->t0) > MAX_TRIANGLES)
		return MESH_ERR_MEMORY;
	err = mesh_add_vertices(o, r->v1 - r->v0, &v);
	if (err)
		return err;
	/* a mirror turns the triangles */
	back = m->m[0][0] * (m->m[1][1] * m->m[2][2] - m->m[1][2] * m->m[2][1]) - m->m[0][1] * (m->m[1][0] * m->m[2][2] - m->m[1][2] * m->m[2][0]) + m->m[0][2] * (m->m[1][0] * m->m[2][1] - m->m[1][1] * m->m[2][0]) < 0;
	for (i = 0; i < r->v1 - r->v0; i++)
	{
		const FaceVertex *a = &f->v[r->v0 + i];
		double n[3];
		for (k = 0; k < 3; k++)
		{
			v[i].p[k] = (float)(m->m[k][0] * a->p[0] + m->m[k][1] * a->p[1] + m->m[k][2] * a->p[2] + m->m[k][3]);
			n[k] = m->m[k][0] * a->n[0] + m->m[k][1] * a->n[1] + m->m[k][2] * a->n[2];
		}
		if (v_unit(n) > 0)
			for (k = 0; k < 3; k++)
				v[i].n[k] = (float)n[k];
	}
	for (i = r->t0; i < r->t1 && !err; i++)
	{
		const FaceTri *a = &f->t[i];
		const int c = a->color >= 0 ? a->color : color;
		const size_t b = base - r->v0;
		if (c >= 0)
		{
			t->colored = 1;
			for (k = 0; k < 3; k++)
			{
				unsigned char *d = o->v[b + a->v[k]].c;
				d[0] = (unsigned char)(c >> 16);
				d[1] = (unsigned char)(c >> 8);
				d[2] = (unsigned char)c;
			}
		}
		err = mesh_add_triangle(o, b + a->v[0], b + a->v[back ? 2 : 1], b + a->v[back ? 1 : 2], c >= 0 ? 0 : 1);
	}
	return err;
}

/* The group g and all that is placed in it. */
static int draw(Step *t, int g, const Move *m, int color, int depth)
{
	size_t i;
	int err = MESH_OK;
	if (depth > MAX_DEPTH || t->rep[g].open || ++t->steps > 2000000)
		return MESH_OK;
	t->rep[g].open = 1;
	for (i = 0; i < t->nrep && !err; i++)
		if (t->rep[i].group == g)
		{
			if (!t->rep[i].state)
				err = read_rep(t, &t->rep[i]);
			if (!err)
				err = copy(t, &t->rep[i], m, color);
		}
	for (i = 0; i < t->nlink && !err; i++)
		if (t->rep[t->link[i].parent].group == g)
		{
			Move n;
			multiply(m, &t->link[i].m, &n);
			err = draw(t, t->rep[t->link[i].child].group, &n, t->link[i].color >= 0 ? t->link[i].color : color, depth + 1);
		}
	t->rep[g].open = 0;
	return err;
}

int mesh_read(Mesh *m, const unsigned char *data, size_t size)
{
	Step t;
	size_t i;
	Move at;
	int err, product;
	memset(&t, 0, sizeof(t));
	t.out = m;
	m->z_up = 1;
	err = p21_open(&t.s, (const char *)data, size);
	if (!err)
		err = faces_open(&t.f, &t.s);
	if (!err)
		err = read_styles(&t);
	if (!err)
		err = read_structure(&t);
	/* what has no colour, beside what has some */
	if (!err)
		err = mesh_grow((void **)&m->mat, &m->cmat, m->nmat, 1, sizeof(MeshMaterial));
	if (!err)
	{
		mesh_material_default(&m->mat[m->nmat++]);
		m->mat[1].color[0] = m->mat[1].color[1] = 0.55f;
		m->mat[1].color[2] = 0.58f;
	}
	t.steps = 0;
	for (product = 1; product >= 0 && !err && !m->nt; product--)
		for (i = 0; i < t.nrep && !err; i++)
			if (t.rep[i].group == (int)i && t.rep[i].placed != 1 && t.rep[i].product == product && (product || !t.rep[i].placed))
			{
				identity(&at, t.rep[i].scale * 1000);
				err = draw(&t, (int)i, &at, NO_COLOR, 0);
			}
	if (!err && !m->nt)
	{
		/* shapes that no representation has */
		Rep r;
		memset(&r, 0, sizeof(r));
		r.v0 = t.f.nv;
		r.t0 = t.f.nt;
		for (i = 0; i < t.s.n && !err; i++)
			if (t.s.e[i].type == T_CLOSED_SHELL || t.s.e[i].type == T_OPEN_SHELL)
				err = shape(&t, &t.s.e[i], 0, NO_COLOR, 0, 0);
		r.v1 = t.f.nv;
		r.t1 = t.f.nt;
		identity(&at, 1);
		if (!err)
			err = copy(&t, &r, &at, NO_COLOR);
	}
	if (!err && !m->nt)
		err = MESH_ERR_EMPTY;
	if (!t.colored)
	{
		/* as models without colours are drawn */
		for (i = 0; i < m->nt; i++)
			m->t[i].mat = 0;
		m->nmat = 1;
	}
	m->colored = t.colored;
#ifdef STEP_REPORT
	STEP_REPORT(&t.f);
#endif
	faces_close(&t.f);
	p21_close(&t.s);
	free(t.style);
	free(t.rep);
	free(t.link);
	return err;
}
