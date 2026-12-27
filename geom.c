/*
 *  The curves and surfaces of STEP files - see geom.h.
 */

#include "geom.h"
#include "mesh.h"
#include "types.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
#define MAX_DEGREE 25
#define FAR 1e30

double v_dot(const double *a, const double *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

void v_cross(const double *a, const double *b, double *r)
{
	const double x = a[1] * b[2] - a[2] * b[1], y = a[2] * b[0] - a[0] * b[2], z = a[0] * b[1] - a[1] * b[0];
	r[0] = x;
	r[1] = y;
	r[2] = z;
}

double v_unit(double *a)
{
	const double n = sqrt(v_dot(a, a));
	int i;
	if (n > 0)
		for (i = 0; i < 3; i++)
			a[i] /= n;
	return n;
}

double v_dist(const double *a, const double *b)
{
	const double d[3] = {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
	return sqrt(v_dot(d, d));
}

/* ---- from the file ---- */

int geom_point(const P21 *s, const P21Entity *e, double *p)
{
	const char *q;
	int i;
	p[0] = p[1] = p[2] = 0;
	if (!e || (e->type != T_CARTESIAN_POINT && e->type != T_DIRECTION))
		return MESH_ERR_BITSTREAM;
	q = p21_first(s, p21_nth(s, p21_list(s, e), 1));
	for (i = 0; i < 3 && q; i++, q = p21_next(s, q))
		p[i] = p21_real(s, q, 0);
	return MESH_OK;
}

static void frame_axes(Frame *f, int has_z, int has_x)
{
	int i;
	double d;
	if (!has_z || !(v_unit(f->z) > 1e-12))
	{
		f->z[0] = f->z[1] = 0;
		f->z[2] = 1;
	}
	if (has_x)
	{
		d = v_dot(f->x, f->z);
		for (i = 0; i < 3; i++)
			f->x[i] -= d * f->z[i];
		has_x = v_unit(f->x) > 1e-9;
	}
	if (!has_x)
	{
		f->x[0] = fabs(f->z[0]) < 0.99999;
		f->x[1] = !(fabs(f->z[0]) < 0.99999);
		f->x[2] = 0;
		d = v_dot(f->x, f->z);
		for (i = 0; i < 3; i++)
			f->x[i] -= d * f->z[i];
		v_unit(f->x);
	}
	v_cross(f->z, f->x, f->y);
}

int geom_frame(const P21 *s, const P21Entity *e, Frame *f)
{
	const char *l = p21_list(s, e), *p;
	const P21Entity *z, *x = NULL;
	memset(f, 0, sizeof(*f));
	if (!e || (e->type != T_AXIS2_PLACEMENT_3D && e->type != T_AXIS1_PLACEMENT))
		return MESH_ERR_BITSTREAM;
	p = p21_nth(s, l, 1);
	if (geom_point(s, p21_ref(s, p), f->o))
		return MESH_ERR_BITSTREAM;
	p = p ? p21_next(s, p) : NULL;
	z = p21_ref(s, p);
	if (z)
		geom_point(s, z, f->z);
	if (e->type == T_AXIS2_PLACEMENT_3D && p)
	{
		x = p21_ref(s, p21_next(s, p));
		if (x)
			geom_point(s, x, f->x);
	}
	frame_axes(f, z != NULL, x != NULL);
	return MESH_OK;
}

static int integer(const P21 *s, const char *p)
{
	const double v = p21_real(s, p, 0);
	return v > -1e9 && v < 1e9 ? (int)v : 0;
}

/* mult, knots: lists, or NULL for the usual ones. kind: 0 even, 1 even with ends met, 2 Bezier. */
static int read_knots(const P21 *s, Knots *k, const char *mult, const char *knots, int kind)
{
	const int n = k->n + k->deg + 1;
	int i = 0, j;
	if (k->deg < 1 || k->deg > MAX_DEGREE || k->n < k->deg + 1 || k->n > 1000000)
		return MESH_ERR_BITSTREAM;
	k->k = malloc((size_t)n * sizeof(double));
	if (!k->k)
		return MESH_ERR_MEMORY;
	if (mult && knots)
	{
		const char *m = p21_first(s, mult), *v = p21_first(s, knots);
		double last = -FAR;
		for (; m && v; m = p21_next(s, m), v = p21_next(s, v))
		{
			const double x = p21_real(s, v, 0);
			if (x < last)
				return MESH_ERR_BITSTREAM;
			last = x;
			for (j = integer(s, m); j > 0 && i < n; j--)
				k->k[i++] = x;
		}
		if (i != n)
			return MESH_ERR_BITSTREAM;
	}
	else
		for (i = 0; i < n; i++)
		{
			if (kind == 0)
				k->k[i] = i - k->deg;
			else if (kind == 1)
				k->k[i] = i <= k->deg ? 0 : i >= k->n ? k->n - k->deg : i - k->deg;
			else
				k->k[i] = i ? (i - 1) / k->deg : 0;
		}
	if (kind == 2 && !knots)
		k->k[n - 1] = k->k[n - 2];
	k->lo = k->k[k->deg];
	k->hi = k->k[k->n];
	return k->hi > k->lo ? MESH_OK : MESH_ERR_BITSTREAM;
}

/* Between knots where only the points meet, the parameter may go at any speed without
 * changing the shape. Files may have a metre in one unit beside a millimetre in a
 * thousand: then each part is given its length, or what is looked for by steps of the
 * parameter would miss it. rows splines of k->n points, each step after the last. */
static void even_knots(Knots *k, const double (*cp)[4], int rows, size_t row, size_t step)
{
	const int last = k->n + k->deg;
	double *from, *length, at, whole = 0, slow = FAR, fast = 0;
	int *to, i, j, n = 0, m;
	if (k->k[0] < k->lo || k->k[last] > k->hi)
		return;
	from = malloc((size_t)(k->n + 2) * 2 * sizeof(double));
	to = malloc((size_t)(k->n + 2) * sizeof(int));
	if (from && to)
	{
		length = from + k->n + 2;
		for (i = 0; i <= last; i = j)
		{
			for (j = i + 1; j <= last && k->k[j] == k->k[i]; j++)
				;
			/* the point it goes through is the one before */
			if (j - i >= k->deg)
			{
				from[n] = k->k[i];
				to[n++] = i ? i - 1 : 0;
			}
		}
		for (i = 0; i + 1 < n; i++)
		{
			length[i] = 0;
			for (m = 0; m < rows; m++)
			{
				double l = 0;
				for (j = to[i]; j < to[i + 1] && j + 1 < k->n; j++)
				{
					const double *a = cp[(size_t)m * row + (size_t)j * step], *b = cp[(size_t)m * row + (size_t)(j + 1) * step];
					double d[3];
					int c;
					for (c = 0; c < 3; c++)
						d[c] = b[c] / b[3] - a[c] / a[3];
					l += sqrt(v_dot(d, d));
				}
				length[i] = larger(length[i], l);
			}
			whole += length[i];
		}
		for (i = 0; i + 1 < n; i++)
		{
			length[i] = larger(length[i], whole * 1e-6);
			slow = smaller(slow, length[i] / (from[i + 1] - from[i]));
			fast = larger(fast, length[i] / (from[i + 1] - from[i]));
		}
		if (n > 2 && fast > 8 * slow && isfinite(fast) && whole > 0)
		{
			at = 0;
			for (i = 0, j = 0; i + 1 < n; i++)
			{
				const double w = length[i] / (from[i + 1] - from[i]);
				for (; j <= last && k->k[j] < from[i + 1]; j++)
					k->k[j] = at + (k->k[j] - from[i]) * w;
				at += length[i];
			}
			for (; j <= last; j++)
				k->k[j] = at;
			k->lo = 0;
			k->hi = at;
		}
	}
	free(from);
	free(to);
}

/* The same for a whole curve. */
static void even_curve(Curve *c)
{
	if (c->kind != C_SPLINE || c->lo != c->u.lo || c->hi != c->u.hi)
		return;
	even_knots(&c->u, (const double(*)[4])c->cp, 1, 0, 1);
	c->lo = c->u.lo;
	c->hi = c->u.hi;
	if (c->period > 0)
		c->period = c->hi - c->lo;
}

static int spline_kind(int type)
{
	return type == T_UNIFORM_CURVE || type == T_UNIFORM_SURFACE ? 0 : type == T_QUASI_UNIFORM_CURVE || type == T_QUASI_UNIFORM_SURFACE ? 1 : 2;
}

static int same(const double (*cp)[4], size_t a, size_t b, double size)
{
	int i;
	for (i = 0; i < 3; i++)
		if (fabs(cp[a][i] / cp[a][3] - cp[b][i] / cp[b][3]) > size)
			return 0;
	return 1;
}

static double spread(const double (*cp)[4], size_t n)
{
	double lo[3], hi[3], d = 0;
	size_t i;
	int k;
	for (k = 0; k < 3; k++)
	{
		lo[k] = FAR;
		hi[k] = -FAR;
		for (i = 0; i < n; i++)
		{
			const double v = cp[i][k] / cp[i][3];
			if (v < lo[k]) lo[k] = v;
			if (v > hi[k]) hi[k] = v;
		}
		if (hi[k] - lo[k] > d)
			d = hi[k] - lo[k];
	}
	return d;
}

/* w: a list of weights beside that of the points, or NULL */
static int read_points(const P21 *s, const char *list, const char *w, double (*cp)[4], int n)
{
	const char *p = p21_first(s, list), *q = p21_first(s, w);
	int i, k;
	for (i = 0; i < n; i++)
	{
		double weight = 1;
		if (!p || geom_point(s, p21_ref(s, p), cp[i]))
			return MESH_ERR_BITSTREAM;
		if (w)
		{
			weight = p21_real(s, q, 1);
			if (!(weight > 1e-12))
				return MESH_ERR_BITSTREAM;
			q = q ? p21_next(s, q) : NULL;
		}
		for (k = 0; k < 3; k++)
			cp[i][k] *= weight;
		cp[i][3] = weight;
		p = p21_next(s, p);
	}
	return MESH_OK;
}

static int spline_curve(const P21 *s, const P21Entity *e, Curve *c)
{
	const char *l = p21_list(s, e), *deg, *pts, *mult = NULL, *knots = NULL, *w = NULL;
	int kind = 2, err;
	if (e->type == T_COMPLEX)
	{
		const char *k = p21_part(s, e, "B_SPLINE_CURVE_WITH_KNOTS");
		l = p21_part(s, e, "B_SPLINE_CURVE");
		if (!l)
			return MESH_ERR_VARIANT;
		deg = p21_first(s, l);
		if (k)
		{
			mult = p21_first(s, k);
			knots = mult ? p21_next(s, mult) : NULL;
		}
		else
			kind = p21_part(s, e, "UNIFORM_CURVE") ? 0 : p21_part(s, e, "QUASI_UNIFORM_CURVE") ? 1 : 2;
		w = p21_first(s, p21_part(s, e, "RATIONAL_B_SPLINE_CURVE"));
	}
	else
	{
		deg = p21_nth(s, l, 1);
		if (e->type == T_B_SPLINE_CURVE_WITH_KNOTS)
		{
			mult = p21_nth(s, l, 6);
			knots = mult ? p21_next(s, mult) : NULL;
		}
		else
			kind = spline_kind(e->type);
	}
	pts = deg ? p21_next(s, deg) : NULL;
	c->kind = C_SPLINE;
	c->u.deg = integer(s, deg);
	c->u.n = (int)p21_count(s, pts);
	err = read_knots(s, &c->u, mult, knots, kind);
	if (err)
		return err;
	c->cp = malloc((size_t)c->u.n * sizeof(*c->cp));
	if (!c->cp)
		return MESH_ERR_MEMORY;
	err = read_points(s, pts, w, c->cp, c->u.n);
	if (err)
		return err;
	c->lo = c->u.lo;
	c->hi = c->u.hi;
	c->bounded = 1;
	{
		double a[3], b[3];
		curve_at(c, c->lo, a, NULL);
		curve_at(c, c->hi, b, NULL);
		if (v_dist(a, b) < 1e-6 * spread((const double(*)[4])c->cp, (size_t)c->u.n))
			c->period = c->hi - c->lo;
	}
	return MESH_OK;
}

static int polyline(Curve *c, const double (*p)[3], size_t n)
{
	size_t i;
	c->kind = C_SPLINE;
	if (n < 2 || n > 1000000)
		return MESH_ERR_BITSTREAM;
	c->u.deg = 1;
	c->u.n = (int)n;
	c->u.k = malloc((n + 2) * sizeof(double));
	c->cp = malloc(n * sizeof(*c->cp));
	if (!c->u.k || !c->cp)
		return MESH_ERR_MEMORY;
	for (i = 0; i < n; i++)
	{
		c->u.k[i + 1] = (double)i;
		memcpy(c->cp[i], p[i], 3 * sizeof(double));
		c->cp[i][3] = 1;
	}
	c->u.k[0] = 0;
	c->u.k[n + 1] = (double)(n - 1);
	c->lo = c->u.lo = 0;
	c->hi = c->u.hi = (double)(n - 1);
	c->bounded = 1;
	if (v_dist(p[0], p[n - 1]) < 1e-9 * spread((const double(*)[4])c->cp, n))
		c->period = c->hi;
	return MESH_OK;
}

static int read_curve(const P21 *s, const P21Entity *e, double angle, Curve *c, int depth);

/* The parts of a composite curve, as one line of points. */
static int composite(const P21 *s, const P21Entity *e, double angle, Curve *c, int depth)
{
	double (*p)[3] = NULL;
	size_t n = 0, cap = 0;
	const char *q;
	int err = MESH_OK, i;
	for (q = p21_first(s, p21_nth(s, p21_list(s, e), 1)); q && !err; q = p21_next(s, q))
	{
		/* COMPOSITE_CURVE_SEGMENT(transition, same sense, curve) */
		const P21Entity *g = p21_ref(s, q);
		const char *l = p21_list(s, g);
		const int forward = p21_true(s, p21_nth(s, l, 1));
		Curve part;
		memset(&part, 0, sizeof(part));
		err = l ? read_curve(s, p21_ref(s, p21_nth(s, l, 2)), angle, &part, depth + 1) : MESH_ERR_BITSTREAM;
		if (!err && !part.bounded)
			err = MESH_ERR_BITSTREAM;
		if (!err && mesh_grow((void **)&p, &cap, n, 65, sizeof(*p)))
			err = MESH_ERR_MEMORY;
		for (i = 0; !err && i <= 64; i++)
		{
			const double t = (forward ? i : 64 - i) / 64.0;
			if (part.kind == C_LINE && i && i < 64)
				continue;
			curve_at(&part, part.lo + (part.hi - part.lo) * t, p[n], NULL);
			if (!n || v_dist(p[n], p[n - 1]) > 0)
				n++;
		}
		geom_free_curve(&part);
	}
	if (!err)
		err = polyline(c, (const double(*)[3])p, n);
	free(p);
	return err;
}

/* An end of a trimmed curve: a number, a point, or both. */
static double trim(const P21 *s, const char *list, const Curve *c, double angle)
{
	const char *p;
	double q[3], t = 0;
	int have = 0;
	for (p = p21_first(s, list); p; p = p21_next(s, p))
	{
		const P21Entity *e = p21_ref(s, p);
		if (e && !have && !geom_point(s, e, q))
			t = curve_find(c, q);
		else if (!e)
		{
			t = p21_real(s, p, 0) * (c->kind == C_CIRCLE || c->kind == C_ELLIPSE ? angle : 1);
			have = 1;
		}
	}
	return t;
}

static int read_curve(const P21 *s, const P21Entity *e, double angle, Curve *c, int depth)
{
	const char *l;
	double d[3];
	int err, i;
	if (!e || depth > 8)
		return MESH_ERR_BITSTREAM;
	l = p21_list(s, e);
	c->lo = -FAR;
	c->hi = FAR;
	switch (e->type)
	{
	case T_LINE:
	{
		const P21Entity *v = p21_ref(s, p21_nth(s, l, 2));
		double k;
		c->kind = C_LINE;
		if (geom_point(s, p21_ref(s, p21_nth(s, l, 1)), c->f.o) || !v || v->type != T_VECTOR || geom_point(s, p21_ref(s, p21_nth(s, p21_list(s, v), 1)), d))
			return MESH_ERR_BITSTREAM;
		k = p21_real(s, p21_nth(s, p21_list(s, v), 2), 1);
		if (!(v_unit(d) > 0))
			return MESH_ERR_BITSTREAM;
		for (i = 0; i < 3; i++)
			c->f.x[i] = d[i] * (k > 0 ? k : 1);
		return MESH_OK;
	}
	case T_CIRCLE:
	case T_ELLIPSE:
	case T_HYPERBOLA:
	case T_PARABOLA:
		c->kind = e->type == T_CIRCLE ? C_CIRCLE : e->type == T_ELLIPSE ? C_ELLIPSE : e->type == T_HYPERBOLA ? C_HYPERBOLA : C_PARABOLA;
		err = geom_frame(s, p21_ref(s, p21_nth(s, l, 1)), &c->f);
		c->a = p21_real(s, p21_nth(s, l, 2), 0);
		c->b = e->type == T_ELLIPSE || e->type == T_HYPERBOLA ? p21_real(s, p21_nth(s, l, 3), 0) : c->a;
		if (e->type == T_CIRCLE || e->type == T_ELLIPSE)
		{
			c->lo = 0;
			c->hi = c->period = 2 * PI;
			c->bounded = 1;
		}
		return err ? err : c->a > 0 && c->b > 0 ? MESH_OK : MESH_ERR_BITSTREAM;
	case T_SURFACE_CURVE:
	case T_SEAM_CURVE:
	case T_INTERSECTION_CURVE:
		return read_curve(s, p21_ref(s, p21_nth(s, l, 1)), angle, c, depth + 1);
	case T_TRIMMED_CURVE:
	{
		double a, b;
		err = read_curve(s, p21_ref(s, p21_nth(s, l, 1)), angle, c, depth + 1);
		if (err)
			return err;
		a = trim(s, p21_nth(s, l, 2), c, angle);
		b = trim(s, p21_nth(s, l, 3), c, angle);
		if (!p21_true(s, p21_nth(s, l, 4)))
		{
			const double t = a;
			a = b;
			b = t;
		}
		if (c->period > 0)
			while (b <= a + 1e-12)
				b += c->period;
		if (!(b > a))
			return MESH_ERR_BITSTREAM;
		c->lo = a;
		c->hi = b;
		if (c->period > 0 && b - a < c->period * (1 - 1e-9))
			c->period = 0;
		c->bounded = 1;
		return MESH_OK;
	}
	case T_POLYLINE:
	{
		const char *q = p21_nth(s, l, 1);
		const size_t n = p21_count(s, q);
		double (*p)[3] = malloc((n + 1) * sizeof(*p));
		size_t k = 0;
		if (!p)
			return MESH_ERR_MEMORY;
		for (q = p21_first(s, q); q && k < n; q = p21_next(s, q))
			if (!geom_point(s, p21_ref(s, q), p[k]) && (!k || v_dist(p[k], p[k - 1]) > 0))
				k++;
		err = polyline(c, (const double(*)[3])p, k);
		free(p);
		return err;
	}
	case T_COMPOSITE_CURVE:
		return composite(s, e, angle, c, depth);
	case T_COMPLEX:
		if (p21_part(s, e, "SURFACE_CURVE"))
			return read_curve(s, p21_ref(s, p21_first(s, p21_part(s, e, "SURFACE_CURVE"))), angle, c, depth + 1);
		return spline_curve(s, e, c);
	case T_B_SPLINE_CURVE_WITH_KNOTS:
	case T_BEZIER_CURVE:
	case T_UNIFORM_CURVE:
	case T_QUASI_UNIFORM_CURVE:
		return spline_curve(s, e, c);
	}
	return MESH_ERR_VARIANT;
}

int geom_curve(const P21 *s, const P21Entity *e, double angle, Curve *c)
{
	memset(c, 0, sizeof(*c));
	{
		const int err = read_curve(s, e, angle, c, 0);
		if (!err)
			even_curve(c);
		return err;
	}
}

void geom_free_curve(Curve *c)
{
	free(c->u.k);
	free(c->cp);
	memset(c, 0, sizeof(*c));
}

/* Whether all the points of a side of a spline are one. */
static int is_pole(const Surface *f, int along_u, int last, double size)
{
	int i;
	const size_t nv = (size_t)f->v.n;
	if (along_u)
	{
		for (i = 1; i < f->u.n; i++)
			if (!same((const double(*)[4])f->cp, last ? nv - 1 : 0, (size_t)i * nv + (last ? nv - 1 : 0), size))
				return 0;
	}
	else
		for (i = 1; i < f->v.n; i++)
			if (!same((const double(*)[4])f->cp, last ? (size_t)(f->u.n - 1) * nv : 0, (last ? (size_t)(f->u.n - 1) * nv : 0) + (size_t)i, size))
				return 0;
	return 1;
}

static int make_grid(Surface *f)
{
	int i, j;
	f->gu = f->u.n * 2 + 6;
	f->gv = f->v.n * 2 + 6;
	if (f->gu > 160) f->gu = 160;
	if (f->gv > 160) f->gv = 160;
	f->grid = malloc((size_t)f->gu * (size_t)f->gv * sizeof(*f->grid));
	if (!f->grid)
		return MESH_ERR_MEMORY;
	for (i = 0; i < f->gu; i++)
		for (j = 0; j < f->gv; j++)
			surface_at(f, f->lo[0] + (f->hi[0] - f->lo[0]) * i / (f->gu - 1), f->lo[1] + (f->hi[1] - f->lo[1]) * j / (f->gv - 1), f->grid[i * f->gv + j], NULL);
	return MESH_OK;
}

static int spline_surface(const P21 *s, const P21Entity *e, Surface *f)
{
	const char *l = p21_list(s, e), *deg, *rows, *mu = NULL, *mv = NULL, *ku = NULL, *kv = NULL, *w = NULL, *r, *q;
	int kind = 2, err, i, j;
	double size;
	if (e->type == T_COMPLEX)
	{
		const char *k = p21_part(s, e, "B_SPLINE_SURFACE_WITH_KNOTS");
		l = p21_part(s, e, "B_SPLINE_SURFACE");
		if (!l)
			return MESH_ERR_VARIANT;
		deg = p21_first(s, l);
		if (k)
		{
			mu = p21_first(s, k);
			mv = mu ? p21_next(s, mu) : NULL;
			ku = mv ? p21_next(s, mv) : NULL;
			kv = ku ? p21_next(s, ku) : NULL;
		}
		else
			kind = p21_part(s, e, "UNIFORM_SURFACE") ? 0 : p21_part(s, e, "QUASI_UNIFORM_SURFACE") ? 1 : 2;
		w = p21_first(s, p21_part(s, e, "RATIONAL_B_SPLINE_SURFACE"));
	}
	else
	{
		deg = p21_nth(s, l, 1);
		if (e->type == T_B_SPLINE_SURFACE_WITH_KNOTS)
		{
			mu = p21_nth(s, l, 8);
			mv = mu ? p21_next(s, mu) : NULL;
			ku = mv ? p21_next(s, mv) : NULL;
			kv = ku ? p21_next(s, ku) : NULL;
		}
		else
			kind = spline_kind(e->type);
	}
	f->kind = S_SPLINE;
	if (!deg || !(r = p21_next(s, deg)) || !(rows = p21_next(s, r)))
		return MESH_ERR_BITSTREAM;
	f->u.deg = integer(s, deg);
	f->v.deg = integer(s, r);
	f->u.n = (int)p21_count(s, rows);
	f->v.n = (int)p21_count(s, p21_first(s, rows));
	err = read_knots(s, &f->u, mu, ku, kind);
	if (!err)
		err = read_knots(s, &f->v, mv, kv, kind);
	if (err)
		return err;
	if ((size_t)f->u.n > (size_t)20000000 / (size_t)f->v.n)
		return MESH_ERR_BITSTREAM;
	f->cp = malloc((size_t)f->u.n * (size_t)f->v.n * sizeof(*f->cp));
	if (!f->cp)
		return MESH_ERR_MEMORY;
	q = p21_first(s, w);
	for (i = 0, r = p21_first(s, rows); i < f->u.n; i++)
	{
		if (!r || read_points(s, r, w ? (q ? q : "()") : NULL, f->cp + (size_t)i * (size_t)f->v.n, f->v.n))
			return MESH_ERR_BITSTREAM;
		r = p21_next(s, r);
		q = q ? p21_next(s, q) : NULL;
	}
	even_knots(&f->u, (const double(*)[4])f->cp, f->v.n, 1, (size_t)f->v.n);
	even_knots(&f->v, (const double(*)[4])f->cp, f->u.n, (size_t)f->v.n, 1);
	f->lo[0] = f->u.lo;
	f->hi[0] = f->u.hi;
	f->lo[1] = f->v.lo;
	f->hi[1] = f->v.hi;
	size = spread((const double(*)[4])f->cp, (size_t)f->u.n * (size_t)f->v.n) * 1e-6;
	for (i = 0; i < 2; i++)
	{
		/* closed: the two sides are the same */
		int closed = 1;
		for (j = 0; j <= 8 && closed; j++)
		{
			const double t = f->lo[!i] + (f->hi[!i] - f->lo[!i]) * j / 8;
			double a[3], b[3];
			surface_at(f, i ? t : f->lo[0], i ? f->lo[1] : t, a, NULL);
			surface_at(f, i ? t : f->hi[0], i ? f->hi[1] : t, b, NULL);
			closed = v_dist(a, b) <= size;
		}
		f->period[i] = closed ? f->hi[i] - f->lo[i] : 0;
	}
	for (i = 0; i < 2; i++)
	{
		f->pole[0][i] = f->v.k[0] == f->v.lo && is_pole(f, 1, i, size);
		f->pole[1][i] = f->u.k[0] == f->u.lo && is_pole(f, 0, i, size);
	}
	/* closed because it is a point */
	if (f->pole[1][0] && f->pole[1][1]) f->period[0] = 0;
	if (f->pole[0][0] && f->pole[0][1]) f->period[1] = 0;
	return make_grid(f);
}

/* The point of a cone, on one side of it. */
static void cone_end(Surface *f)
{
	f->pole[0][f->b < 0] = 1;
	if (f->b > 0)
		f->lo[1] = -f->a / f->b;
	else
		f->hi[1] = -f->a / f->b;
}

/* A torus that goes through its axis: the outside of it, or with a below 0 the inside. */
static void torus_ends(Surface *f)
{
	f->hi[1] = acos(-f->a / f->b);
	f->lo[1] = -f->hi[1];
	f->period[1] = 0;
	f->pole[0][0] = f->pole[0][1] = 1;
}

int surface_other_side(Surface *f, const double *p)
{
	double d[3];
	int i;
	for (i = 0; i < 3; i++)
		d[i] = p[i] - f->f.o[i];
	if (f->kind == S_TORUS && f->pole[0][0])
	{
		const double z = v_dot(d, f->f.z), r = sqrt(fabs(v_dot(d, d) - z * z));
		if (!(fabs(length2(r + f->a, z) - f->b) < fabs(length2(r - f->a, z) - f->b) * 0.1))
			return 0;
		f->a = -f->a;
		torus_ends(f);
		return 1;
	}
	if (f->kind == S_REVOLUTION && f->c.kind == C_LINE && !f->c.bounded && !f->pole[0][0] && !f->pole[0][1])
	{
		/* a line that meets the axis: the side of p, up to there */
		double a[3], d[3], w[2], at = 0;
		int i;
		for (i = 0; i < 3; i++)
			a[i] = f->c.f.o[i] - f->f.o[i];
		w[0] = v_dot(a, f->f.z);
		w[1] = v_dot(f->c.f.x, f->f.z);
		for (i = 0; i < 3; i++)
		{
			a[i] -= w[0] * f->f.z[i];
			d[i] = f->c.f.x[i] - w[1] * f->f.z[i];
		}
		if (v_dot(d, d) > 1e-18 * v_dot(f->c.f.x, f->c.f.x))
		{
			double uv[2] = {0, 0}, q[3];
			at = -v_dot(a, d) / v_dot(d, d);
			for (i = 0; i < 3; i++)
				q[i] = a[i] + at * d[i];
			if (v_dot(q, q) < 1e-12 * (v_dot(a, a) + v_dist(p, f->f.o) * v_dist(p, f->f.o)) && surface_find(f, p, uv, 0) == 1)
			{
				if (uv[1] > at)
					f->lo[1] = at;
				else
					f->hi[1] = at;
				f->pole[0][uv[1] <= at] = 1;
			}
		}
		return 0;
	}
	if (f->kind != S_CONE)
		return 0;
	if (!(f->a + v_dot(d, f->f.z) * f->b < -1e-6 * (fabs(f->a) + sqrt(v_dot(d, d)))))
		return 0;
	f->a = -f->a;
	for (i = 0; i < 3; i++)
	{
		f->f.z[i] = -f->f.z[i];
		f->f.y[i] = -f->f.y[i];
	}
	cone_end(f);
	return 1;
}

static int read_surface(const P21 *s, const P21Entity *e, double angle, Surface *f, int depth)
{
	const char *l;
	int err, i;
	if (!e || depth > 8)
		return MESH_ERR_BITSTREAM;
	l = p21_list(s, e);
	for (i = 0; i < 2; i++)
	{
		f->lo[i] = -FAR;
		f->hi[i] = FAR;
	}
	switch (e->type)
	{
	case T_PLANE:
	case T_CYLINDRICAL_SURFACE:
	case T_CONICAL_SURFACE:
	case T_SPHERICAL_SURFACE:
	case T_TOROIDAL_SURFACE:
	case T_DEGENERATE_TOROIDAL_SURFACE:
		err = geom_frame(s, p21_ref(s, p21_nth(s, l, 1)), &f->f);
		if (err)
			return err;
		f->a = p21_real(s, p21_nth(s, l, 2), 0);
		if (e->type == T_PLANE)
		{
			f->kind = S_PLANE;
			return MESH_OK;
		}
		f->period[0] = 2 * PI;
		if (e->type == T_CYLINDRICAL_SURFACE)
			f->kind = S_CYLINDER;
		else if (e->type == T_CONICAL_SURFACE)
		{
			f->kind = S_CONE;
			f->b = tan(p21_real(s, p21_nth(s, l, 3), 0) * angle);
			if (!(fabs(f->b) > 1e-9 && fabs(f->b) < 1e9))
				return MESH_ERR_BITSTREAM;
			cone_end(f);
			return f->a >= 0 ? MESH_OK : MESH_ERR_BITSTREAM;
		}
		else if (e->type == T_SPHERICAL_SURFACE)
		{
			f->kind = S_SPHERE;
			f->pole[0][0] = f->pole[0][1] = 1;
			f->lo[1] = -PI / 2;
			f->hi[1] = PI / 2;
		}
		else
		{
			f->kind = S_TORUS;
			f->b = p21_real(s, p21_nth(s, l, 3), 0);
			f->period[1] = 2 * PI;
			if (f->b > f->a)
				torus_ends(f);
			return f->a >= 0 && f->b > 0 ? MESH_OK : MESH_ERR_BITSTREAM;
		}
		return f->a > 0 ? MESH_OK : MESH_ERR_BITSTREAM;
	case T_SURFACE_OF_LINEAR_EXTRUSION:
	{
		const P21Entity *v = p21_ref(s, p21_nth(s, l, 2));
		f->kind = S_EXTRUSION;
		err = read_curve(s, p21_ref(s, p21_nth(s, l, 1)), angle, &f->c, 0);
		if (err)
			return err;
		even_curve(&f->c);
		if (!v || v->type != T_VECTOR || geom_point(s, p21_ref(s, p21_nth(s, p21_list(s, v), 1)), f->dir) || !(v_unit(f->dir) > 0))
			return MESH_ERR_BITSTREAM;
		f->period[0] = f->c.period;
		if (f->c.bounded)
		{
			f->lo[0] = f->c.lo;
			f->hi[0] = f->c.hi;
		}
		return MESH_OK;
	}
	case T_SURFACE_OF_REVOLUTION:
		f->kind = S_REVOLUTION;
		err = read_curve(s, p21_ref(s, p21_nth(s, l, 1)), angle, &f->c, 0);
		if (!err)
			err = geom_frame(s, p21_ref(s, p21_nth(s, l, 2)), &f->f);
		if (err)
			return err;
		even_curve(&f->c);
		f->period[0] = 2 * PI;
		f->period[1] = f->c.period;
		if (f->c.bounded)
		{
			f->lo[1] = f->c.lo;
			f->hi[1] = f->c.hi;
			for (i = 0; i < 2 && !(f->c.period > 0); i++)
			{
				/* an end on the axis */
				double p[3], d[3], a[3], b[3];
				int k;
				curve_at(&f->c, i ? f->c.hi : f->c.lo, p, NULL);
				curve_at(&f->c, (f->c.lo + f->c.hi) / 2, a, NULL);
				for (k = 0; k < 3; k++)
					d[k] = p[k] - f->f.o[k];
				v_cross(d, f->f.z, b);
				f->pole[0][i] = sqrt(v_dot(b, b)) < 1e-6 * (v_dist(p, a) + 1e-9);
			}
		}
		return MESH_OK;
	case T_RECTANGULAR_TRIMMED_SURFACE:
		return read_surface(s, p21_ref(s, p21_nth(s, l, 1)), angle, f, depth + 1);
	case T_OFFSET_SURFACE:
	{
		const double d = p21_real(s, p21_nth(s, l, 2), 0);
		err = read_surface(s, p21_ref(s, p21_nth(s, l, 1)), angle, f, depth + 1);
		if (err)
			return err;
		/* the usual ones stay of their kind */
		if (f->kind == S_PLANE)
			for (i = 0; i < 3; i++)
				f->f.o[i] += d * f->f.z[i];
		else if ((f->kind == S_CYLINDER || f->kind == S_SPHERE) && f->a + d > 0)
			f->a += d;
		else if (f->kind == S_TORUS && f->b + d > 0)
			f->b += d;
		else
		{
			f->offset += d;
			memset(f->pole, 0, sizeof(f->pole));
			if (f->kind == S_CONE)
				return MESH_ERR_VARIANT;
			if (f->kind == S_SPLINE)
			{
				free(f->grid);
				return make_grid(f);
			}
		}
		return MESH_OK;
	}
	case T_COMPLEX:
	case T_B_SPLINE_SURFACE_WITH_KNOTS:
	case T_BEZIER_SURFACE:
	case T_QUASI_UNIFORM_SURFACE:
	case T_UNIFORM_SURFACE:
		return spline_surface(s, e, f);
	}
	return MESH_ERR_VARIANT;
}

int geom_surface(const P21 *s, const P21Entity *e, double angle, Surface *f)
{
	memset(f, 0, sizeof(*f));
	return read_surface(s, e, angle, f, 0);
}

void geom_free_surface(Surface *f)
{
	geom_free_curve(&f->c);
	free(f->u.k);
	free(f->v.k);
	free(f->cp);
	free(f->grid);
	memset(f, 0, sizeof(*f));
}

/* ---- points ---- */

static int span(const Knots *k, double t)
{
	int lo = k->deg, hi = k->n;
	if (t >= k->k[k->n])
	{
		for (lo = k->n - 1; lo > k->deg && k->k[lo] >= k->k[k->n]; lo--)
			;
		return lo;
	}
	while (hi - lo > 1)
	{
		const int mid = (lo + hi) / 2;
		if (t < k->k[mid])
			hi = mid;
		else
			lo = mid;
	}
	return lo;
}

/* The functions that are not zero at t, and their derivatives. */
static int basis(const Knots *k, double t, double *n, double *d)
{
	double left[MAX_DEGREE + 1], right[MAX_DEGREE + 1], low[MAX_DEGREE + 1];
	const int p = k->deg;
	int s, i, j;
	if (t < k->lo) t = k->lo;
	if (t > k->hi) t = k->hi;
	s = span(k, t);
	n[0] = 1;
	low[0] = 1;
	for (j = 1; j <= p; j++)
	{
		double saved = 0;
		if (j == p)
			memcpy(low, n, (size_t)j * sizeof(double));
		left[j] = t - k->k[s + 1 - j];
		right[j] = k->k[s + j] - t;
		for (i = 0; i < j; i++)
		{
			const double w = right[i + 1] + left[j - i], v = w > 0 ? n[i] / w : 0;
			n[i] = saved + right[i + 1] * v;
			saved = left[j - i] * v;
		}
		n[j] = saved;
	}
	if (d)
		for (i = 0; i <= p; i++)
		{
			const double a = i ? k->k[s + i] - k->k[s + i - p] : 0, b = i < p ? k->k[s + i + 1] - k->k[s + i + 1 - p] : 0;
			d[i] = p * ((a > 0 ? low[i - 1] / a : 0) - (b > 0 ? low[i] / b : 0));
		}
	return s - p;
}

static double wrap(double t, double lo, double hi, double period)
{
	if (period > 0 && (t < lo || t > hi))
	{
		t = lo + rest(t - lo, period);
		if (t < lo)
			t += period;
	}
	return t;
}

void curve_at(const Curve *c, double t, double *p, double *d)
{
	double x = 0, y = 0, dx = 0, dy = 0;
	int i;
	switch (c->kind)
	{
	case C_LINE:
		x = t;
		dx = 1;
		break;
	case C_CIRCLE:
	case C_ELLIPSE:
		x = c->a * cos(t);
		y = c->b * sin(t);
		dx = -c->a * sin(t);
		dy = c->b * cos(t);
		break;
	case C_HYPERBOLA:
		if (t > 300) t = 300;
		if (t < -300) t = -300;
		dx = c->a * (exp(t) - exp(-t)) / 2;
		dy = c->b * (exp(t) + exp(-t)) / 2;
		x = c->a / c->b * dy;
		y = c->b / c->a * dx;
		break;
	case C_PARABOLA:
		x = c->a * t * t;
		y = 2 * c->a * t;
		dx = 2 * c->a * t;
		dy = 2 * c->a;
		break;
	case C_SPLINE:
	{
		double n[MAX_DEGREE + 1], b[MAX_DEGREE + 1], q[4] = {0, 0, 0, 0}, e[4] = {0, 0, 0, 0};
		int first, k;
		first = basis(&c->u, wrap(t, c->u.lo, c->u.hi, c->u.hi - c->u.lo > 0 && c->period > 0 ? c->u.hi - c->u.lo : 0), n, d ? b : NULL);
		for (i = 0; i <= c->u.deg; i++)
			for (k = 0; k < 4; k++)
			{
				q[k] += n[i] * c->cp[first + i][k];
				if (d)
					e[k] += b[i] * c->cp[first + i][k];
			}
		for (k = 0; k < 3; k++)
		{
			p[k] = q[k] / q[3];
			if (d)
				d[k] = (e[k] - p[k] * e[3]) / q[3];
		}
		return;
	}
	}
	for (i = 0; i < 3; i++)
	{
		p[i] = c->f.o[i] + x * c->f.x[i] + (c->kind == C_LINE ? 0 : y * c->f.y[i]);
		if (d)
			d[i] = dx * c->f.x[i] + (c->kind == C_LINE ? 0 : dy * c->f.y[i]);
	}
}

/* What is looked for on a curve: a point, a line along dir (extrusions), or a circle
 * around an axis (revolutions). */
typedef struct
{
	const Curve *c;
	const double *p;
	const Surface *f;
	double r, z;
} Aim;

static double miss(const Aim *a, double t)
{
	double q[3], d[3], e[3];
	int i;
	curve_at(a->c, t, q, NULL);
	if (!a->f)
	{
		for (i = 0; i < 3; i++)
			d[i] = q[i] - a->p[i];
		return v_dot(d, d);
	}
	if (a->f->kind == S_EXTRUSION)
	{
		for (i = 0; i < 3; i++)
			d[i] = q[i] - a->p[i];
		v_cross(d, a->f->dir, e);
		return v_dot(e, e);
	}
	for (i = 0; i < 3; i++)
		d[i] = q[i] - a->f->f.o[i];
	{
		const double z = v_dot(d, a->f->f.z);
		double r = v_dot(d, d) - z * z;
		r = r > 0 ? sqrt(r) : 0;
		return (r - a->r) * (r - a->r) + (z - a->z) * (z - a->z);
	}
}

static double narrow(const Aim *a, double lo, double hi)
{
	const double g = 0.6180339887498949;
	double x = hi - g * (hi - lo), y = lo + g * (hi - lo), fx = miss(a, x), fy = miss(a, y);
	int i;
	for (i = 0; i < 60 && hi - lo > 1e-13 * (fabs(hi) + fabs(lo)); i++)
		if (fx < fy)
		{
			hi = y;
			y = x;
			fy = fx;
			x = hi - g * (hi - lo);
			fx = miss(a, x);
		}
		else
		{
			lo = x;
			x = y;
			fx = fy;
			y = lo + g * (hi - lo);
			fy = miss(a, y);
		}
	return (lo + hi) / 2;
}

static double seek(const Aim *a, double lo, double hi, int n, double around, int near)
{
	double best = lo, least = FAR, t, w = (hi - lo) / n;
	int i;
	if (near)
	{
		/* close to the last one, if it is right there */
		t = narrow(a, around - w, around + w);
		if (!(a->c->period > 0))
			t = t < lo ? lo : t > hi ? hi : t;
		if (miss(a, t) < 1e-12 * (1 + a->r * a->r) || miss(a, t) < 1e-10 * w * w)
			return t;
		/* or as good as there, and not at an end of what was looked at */
		if (fabs(t - around) < w * 0.98)
		{
			double p[3], q[3];
			curve_at(a->c, around - w, p, NULL);
			curve_at(a->c, around + w, q, NULL);
			if (miss(a, t) < 1e-8 * v_dist(p, q) * v_dist(p, q))
				return t;
		}
	}
	for (i = 0; i <= n; i++)
	{
		t = miss(a, lo + w * i);
		if (t < least)
		{
			least = t;
			best = lo + w * i;
		}
	}
	t = narrow(a, a->c->period > 0 || best - w > lo ? best - w : lo, a->c->period > 0 || best + w < hi ? best + w : hi);
	return miss(a, t) <= least ? t : best;
}

static int samples(const Curve *c)
{
	int n = c->kind == C_SPLINE ? (c->u.n - c->u.deg) * (c->u.deg > 1 ? 6 : 2) + 4 : 48;
	return n > 2000 ? 2000 : n;
}

double curve_find(const Curve *c, const double *p)
{
	double d[3], x, y;
	int i;
	for (i = 0; i < 3; i++)
		d[i] = p[i] - c->f.o[i];
	x = v_dot(d, c->f.x);
	y = v_dot(d, c->f.y);
	switch (c->kind)
	{
	case C_LINE: return x / v_dot(c->f.x, c->f.x);
	case C_CIRCLE:
	case C_ELLIPSE: return atan2(y / c->b, x / c->a);
	case C_HYPERBOLA: y /= c->b; return log(y + sqrt(y * y + 1));
	case C_PARABOLA: return y / (2 * c->a);
	default: break;
	}
	{
		Aim a;
		double q[3];
		memset(&a, 0, sizeof(a));
		a.c = c;
		a.p = p;
		/* most often it is an end */
		x = miss(&a, c->lo);
		y = miss(&a, c->hi);
		curve_at(c, (c->lo + c->hi) / 2, q, NULL);
		if (x < 1e-14 * v_dot(q, q) + 1e-14 && x <= y)
			return c->lo;
		if (y < 1e-14 * v_dot(q, q) + 1e-14)
			return c->hi;
		return seek(&a, c->lo, c->hi, samples(c), 0, 0);
	}
}

static void spline_at(const Surface *f, double u, double v, double *p, double *du, double *dv)
{
	double nu[MAX_DEGREE + 1], nv[MAX_DEGREE + 1], bu[MAX_DEGREE + 1], bv[MAX_DEGREE + 1];
	double q[4] = {0, 0, 0, 0}, a[4] = {0, 0, 0, 0}, b[4] = {0, 0, 0, 0};
	const int i0 = basis(&f->u, wrap(u, f->lo[0], f->hi[0], f->period[0]), nu, du ? bu : NULL), j0 = basis(&f->v, wrap(v, f->lo[1], f->hi[1], f->period[1]), nv, du ? bv : NULL);
	int i, j, k;
	for (i = 0; i <= f->u.deg; i++)
	{
		const double (*row)[4] = (const double(*)[4])f->cp + (size_t)(i0 + i) * (size_t)f->v.n + j0;
		double r[4] = {0, 0, 0, 0}, s[4] = {0, 0, 0, 0};
		for (j = 0; j <= f->v.deg; j++)
			for (k = 0; k < 4; k++)
			{
				r[k] += nv[j] * row[j][k];
				if (du)
					s[k] += bv[j] * row[j][k];
			}
		for (k = 0; k < 4; k++)
		{
			q[k] += nu[i] * r[k];
			if (du)
			{
				a[k] += bu[i] * r[k];
				b[k] += nu[i] * s[k];
			}
		}
	}
	for (k = 0; k < 3; k++)
	{
		p[k] = q[k] / q[3];
		if (du)
		{
			du[k] = (a[k] - p[k] * a[3]) / q[3];
			dv[k] = (b[k] - p[k] * b[3]) / q[3];
		}
	}
}

static void turned(const Frame *f, double a, const double *d, double *r)
{
	/* d turned by a around z */
	const double c = cos(a), s = sin(a), k = v_dot(d, f->z) * (1 - c);
	double x[3];
	int i;
	v_cross(f->z, d, x);
	for (i = 0; i < 3; i++)
		r[i] = d[i] * c + x[i] * s + f->z[i] * k;
}

static void bare_at(const Surface *f, double u, double v, double *p, double *n)
{
	double r[3], du[3], dv[3], d[3];
	int i;
	const double c = cos(u), s = sin(u);
	for (i = 0; i < 3; i++)
		r[i] = c * f->f.x[i] + s * f->f.y[i];
	switch (f->kind)
	{
	case S_PLANE:
		for (i = 0; i < 3; i++)
		{
			p[i] = f->f.o[i] + u * f->f.x[i] + v * f->f.y[i];
			if (n) n[i] = f->f.z[i];
		}
		return;
	case S_CYLINDER:
		for (i = 0; i < 3; i++)
		{
			p[i] = f->f.o[i] + f->a * r[i] + v * f->f.z[i];
			if (n) n[i] = r[i];
		}
		return;
	case S_CONE:
	{
		const double k = 1 / sqrt(1 + f->b * f->b);
		for (i = 0; i < 3; i++)
		{
			p[i] = f->f.o[i] + (f->a + v * f->b) * r[i] + v * f->f.z[i];
			if (n) n[i] = k * r[i] - k * f->b * f->f.z[i];
		}
		return;
	}
	case S_SPHERE:
		for (i = 0; i < 3; i++)
		{
			const double w = cos(v) * r[i] + sin(v) * f->f.z[i];
			p[i] = f->f.o[i] + f->a * w;
			if (n) n[i] = w;
		}
		return;
	case S_TORUS:
		for (i = 0; i < 3; i++)
		{
			const double w = cos(v) * r[i] + sin(v) * f->f.z[i];
			p[i] = f->f.o[i] + f->a * r[i] + f->b * w;
			if (n) n[i] = w;
		}
		return;
	case S_SPLINE:
		spline_at(f, u, v, p, n ? du : NULL, dv);
		if (!n)
			return;
		v_cross(du, dv, n);
		if (!(v_unit(n) > 1e-12 * (v_dot(du, du) + v_dot(dv, dv))))
		{
			/* at a pole: a little inside */
			const double mu = (f->lo[0] + f->hi[0]) / 2, mv = (f->lo[1] + f->hi[1]) / 2;
			spline_at(f, u + (mu - u) * 1e-3, v + (mv - v) * 1e-3, d, du, dv);
			v_cross(du, dv, n);
			v_unit(n);
		}
		return;
	case S_EXTRUSION:
		curve_at(&f->c, u, p, n ? du : NULL);
		for (i = 0; i < 3; i++)
			p[i] += v * f->dir[i];
		if (n)
		{
			v_cross(du, f->dir, n);
			v_unit(n);
		}
		return;
	case S_REVOLUTION:
		curve_at(&f->c, v, d, n ? dv : NULL);
		for (i = 0; i < 3; i++)
			d[i] -= f->f.o[i];
		turned(&f->f, u, d, r);
		for (i = 0; i < 3; i++)
			p[i] = f->f.o[i] + r[i];
		if (n)
		{
			double t[3];
			v_cross(f->f.z, r, du);
			if (v_dot(du, du) < 1e-18 * (1 + v_dot(r, r)))
			{
				/* on the axis: as beside it */
				double q[3];
				const double h = f->c.bounded ? (f->c.hi - f->c.lo) * 1e-3 : 1e-3;
				curve_at(&f->c, f->c.bounded && v > (f->c.lo + f->c.hi) / 2 ? v - h : v + h, q, dv);
				for (i = 0; i < 3; i++)
					q[i] -= f->f.o[i];
				turned(&f->f, u, q, t);
				v_cross(f->f.z, t, du);
			}
			turned(&f->f, u, dv, t);
			v_cross(du, t, n);
			v_unit(n);
		}
		return;
	}
}

void surface_at(const Surface *f, double u, double v, double *p, double *n)
{
	double m[3];
	int i;
	if (f->offset != 0)
	{
		bare_at(f, u, v, p, m);
		for (i = 0; i < 3; i++)
		{
			p[i] += f->offset * m[i];
			if (n) n[i] = m[i];
		}
		return;
	}
	bare_at(f, u, v, p, n);
}

/* Newton on a spline, from uv. Returns the distance. */
static double approach(const Surface *f, const double *p, double *uv)
{
	double best[2] = {uv[0], uv[1]}, least = FAR;
	const double w[2] = {f->hi[0] - f->lo[0], f->hi[1] - f->lo[1]};
	int i, k;
	for (i = 0; i < 30; i++)
	{
		double q[3], du[3], dv[3], d[3], a, b, c, x, y, det, m, step[2];
		if (f->offset != 0)
		{
			double e[3];
			const double h = 1e-5;
			surface_at(f, uv[0], uv[1], q, NULL);
			surface_at(f, uv[0] + (uv[0] + h * w[0] > f->hi[0] ? -h : h) * w[0], uv[1], e, NULL);
			for (k = 0; k < 3; k++) du[k] = (e[k] - q[k]) / ((uv[0] + h * w[0] > f->hi[0] ? -h : h) * w[0]);
			surface_at(f, uv[0], uv[1] + (uv[1] + h * w[1] > f->hi[1] ? -h : h) * w[1], e, NULL);
			for (k = 0; k < 3; k++) dv[k] = (e[k] - q[k]) / ((uv[1] + h * w[1] > f->hi[1] ? -h : h) * w[1]);
		}
		else
			spline_at(f, uv[0], uv[1], q, du, dv);
		for (k = 0; k < 3; k++)
			d[k] = p[k] - q[k];
		m = v_dot(d, d);
		if (m < least)
		{
			least = m;
			best[0] = uv[0];
			best[1] = uv[1];
		}
		else if (i > 3 && m > least * 4)
			break;
		a = v_dot(du, du);
		b = v_dot(du, dv);
		c = v_dot(dv, dv);
		x = v_dot(d, du);
		y = v_dot(d, dv);
		det = a * c - b * b;
		if (det > 1e-14 * a * c)
		{
			step[0] = (c * x - b * y) / det;
			step[1] = (a * y - b * x) / det;
		}
		else
		{
			step[0] = a > 0 ? x / a / 2 : 0;
			step[1] = c > 0 ? y / c / 2 : 0;
		}
		for (k = 0; k < 2; k++)
		{
			if (step[k] > 0.25 * w[k]) step[k] = 0.25 * w[k];
			if (step[k] < -0.25 * w[k]) step[k] = -0.25 * w[k];
			if (!(f->period[k] > 0))
			{
				if (uv[k] + step[k] < f->lo[k]) step[k] = f->lo[k] - uv[k];
				if (uv[k] + step[k] > f->hi[k]) step[k] = f->hi[k] - uv[k];
			}
			uv[k] += step[k];
		}
		if (fabs(step[0]) < 1e-12 * w[0] && fabs(step[1]) < 1e-12 * w[1])
			break;
	}
	uv[0] = best[0];
	uv[1] = best[1];
	return sqrt(least);
}

static int spline_find(const Surface *f, const double *p, double *uv, int near)
{
	const int n = f->gu * f->gv;
	double best[2] = {0, 0}, least = FAR, size = 0;
	int i, k, try;
	size = v_dist(f->grid[0], f->grid[n - 1]) + v_dist(f->grid[f->gv - 1], f->grid[n - f->gv]);
	if (near)
	{
		best[0] = uv[0];
		best[1] = uv[1];
		least = approach(f, p, best);
	}
	if (least > 1e-7 * size)
	{
		double done = -1;
		/* from the closest points of the grid, one after the other */
		for (try = 0; try < 4 && least > 1e-6 * size; try++)
		{
			double d, m = FAR, q[2];
			int at = -1;
			for (i = 0; i < n; i++)
			{
				d = v_dist(p, f->grid[i]);
				if (d < m && d > done)
				{
					m = d;
					at = i;
				}
			}
			if (at < 0)
				break;
			done = m;
			q[0] = f->lo[0] + (f->hi[0] - f->lo[0]) * (at / f->gv) / (f->gu - 1);
			q[1] = f->lo[1] + (f->hi[1] - f->lo[1]) * (at % f->gv) / (f->gv - 1);
			d = approach(f, p, q);
			if (d < least * 0.999)
			{
				least = d;
				best[0] = q[0];
				best[1] = q[1];
			}
		}
	}
	uv[0] = best[0];
	uv[1] = best[1];
	for (k = 0; k < 2; k++)
		for (i = 0; i < 2; i++)
			if (f->pole[k][i])
			{
				double q[3];
				const double end = i ? f->hi[!k] : f->lo[!k];
				surface_at(f, k ? end : best[0], k ? best[1] : end, q, NULL);
				if (v_dist(p, q) < 1e-6 * size)
				{
					uv[!k] = end;
					return 2 + k;
				}
			}
	return 1;
}

int surface_find(const Surface *f, const double *p, double *uv, int near)
{
	double d[3], x, y, z, r;
	int i;
	for (i = 0; i < 3; i++)
		d[i] = p[i] - f->f.o[i];
	x = v_dot(d, f->f.x);
	y = v_dot(d, f->f.y);
	z = v_dot(d, f->f.z);
	r = sqrt(x * x + y * y);
	switch (f->kind)
	{
	case S_PLANE:
		uv[0] = x;
		uv[1] = y;
		return 1;
	case S_CYLINDER:
		uv[0] = atan2(y, x);
		uv[1] = z;
		return 1;
	case S_CONE:
	{
		/* the closest one of its slope */
		const double t = f->b, k = (r - f->a) * t;
		uv[1] = (z + k) / (1 + t * t);
		if (r < 1e-7 * (fabs(z) + fabs(f->a) + 1e-9) || f->a + uv[1] * t < 1e-7 * fabs(f->a))
		{
			uv[1] = f->b > 0 ? f->lo[1] : f->hi[1];
			return 2;
		}
		uv[0] = atan2(y, x);
		return 1;
	}
	case S_SPHERE:
		uv[1] = atan2(z, r);
		if (r < 1e-7 * f->a)
		{
			uv[1] = z > 0 ? PI / 2 : -PI / 2;
			return 2;
		}
		uv[0] = atan2(y, x);
		return 1;
	case S_TORUS:
		if (f->pole[0][0] && r < 1e-7 * f->b)
		{
			uv[1] = z > 0 ? f->hi[1] : f->lo[1];
			return 2;
		}
		uv[0] = atan2(y, x);
		uv[1] = atan2(z, r - f->a);
		return 1;
	case S_SPLINE: return spline_find(f, p, uv, near);
	case S_EXTRUSION:
	{
		Aim a;
		double q[3];
		memset(&a, 0, sizeof(a));
		a.c = &f->c;
		a.p = p;
		a.f = f;
		if (f->c.bounded)
			uv[0] = seek(&a, f->c.lo, f->c.hi, samples(&f->c), uv[0], near);
		else
			uv[0] = curve_find(&f->c, p);
		if (!f->c.bounded)
			uv[0] = narrow(&a, uv[0] - 1 - fabs(uv[0]), uv[0] + 1 + fabs(uv[0]));
		curve_at(&f->c, uv[0], q, NULL);
		for (i = 0; i < 3; i++)
			d[i] = p[i] - q[i];
		uv[1] = v_dot(d, f->dir);
		return 1;
	}
	case S_REVOLUTION:
	{
		Aim a;
		double q[3], e[3], c, s, qz, qr, w = f->offset;
		memset(&a, 0, sizeof(a));
		a.c = &f->c;
		a.p = p;
		a.f = f;
		a.r = r;
		a.z = z;
		(void)w;
		if (f->c.bounded)
			uv[1] = seek(&a, f->c.lo, f->c.hi, samples(&f->c), uv[1], near);
		else
		{
			/* a line that is not closed: from where it is nearest to the axis, both ways */
			const double k = sqrt(v_dot(f->c.f.x, f->c.f.x)), far = (r + fabs(z) + v_dist(f->c.f.o, f->f.o) + 1) * 2 / (k > 0 ? k : 1);
			uv[1] = seek(&a, -far, far, 200, uv[1], near);
		}
		curve_at(&f->c, uv[1], q, NULL);
		for (i = 0; i < 3; i++)
			e[i] = q[i] - f->f.o[i];
		qz = v_dot(e, f->f.z);
		qr = sqrt(fabs(v_dot(e, e) - qz * qz));
		for (i = 0; i < 2; i++)
			if (f->pole[0][i] && r < 1e-7 * (fabs(z) + v_dist(p, f->f.o) + 1e-9) + 1e-6 * qr && fabs(uv[1] - (i ? f->hi[1] : f->lo[1])) < 1e-3 * (f->hi[1] - f->lo[1]))
			{
				uv[1] = i ? f->hi[1] : f->lo[1];
				return 2;
			}
		if (r < 1e-9 * (1 + fabs(z)))
			return 2;
		c = v_dot(e, f->f.x) * x + v_dot(e, f->f.y) * y;
		s = v_dot(e, f->f.x) * y - v_dot(e, f->f.y) * x;
		uv[0] = atan2(s, c);
		return 1;
	}
	}
	return 0;
}
