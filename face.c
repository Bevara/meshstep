/*
 *  Triangles for the faces of STEP files - see face.h.
 *
 *  The edges are cut into lines first, once for the two faces that share each, so
 *  that these meet. Each face is then cut in the plane of the two parameters of its
 *  surface, where the edges are lines that no triangle crosses.
 */

#include "face.h"
#include "cdt.h"
#include "mesh.h"
#include "types.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
#define FAR 1e30
#define MAX_LOOP 2000000

static int by_value(const void *a, const void *b)
{
	const double x = *(const double *)a, y = *(const double *)b;
	return x < y ? -1 : x > y;
}

/* How large the points of one type of entity are together. */
static int extent(const P21 *s, int type, double *size)
{
	double *at[3], p[3];
	size_t i, n = 0;
	int k;
	*size = 0;
	for (i = 0; i < s->n; i++)
		n += s->e[i].type == type;
	for (k = 0; k < 3; k++)
		at[k] = malloc((n + 1) * sizeof(double));
	if (at[0] && at[1] && at[2])
	{
		for (i = 0, n = 0; i < s->n; i++)
			if (s->e[i].type == type && !geom_point(s, type == T_VERTEX_POINT ? p21_ref(s, p21_nth(s, p21_list(s, &s->e[i]), 1)) : &s->e[i], p))
			{
				for (k = 0; k < 3; k++)
					at[k][n] = p[k];
				n++;
			}
		/* a few points may be a kilometre away: they do not count */
		for (k = 0; k < 3 && n; k++)
		{
			double whole, most;
			qsort(at[k], n, sizeof(double), by_value);
			whole = at[k][n - 1] - at[k][0];
			most = (at[k][n - 1 - n / 10] - at[k][n / 10]) * 10;
			if (whole > most && most > 0)
				whole = most;
			if (whole > *size)
				*size = whole;
		}
		k = MESH_OK;
	}
	else
		k = MESH_ERR_MEMORY;
	free(at[0]);
	free(at[1]);
	free(at[2]);
	return k;
}

int faces_open(Faces *f, const P21 *s)
{
	double all;
	memset(f, 0, sizeof(*f));
	f->s = s;
	f->angle = 1;
	f->budget = 6e6;
	f->edge = calloc(s->n, sizeof(Edge));
	if (!f->edge || extent(s, T_VERTEX_POINT, &f->size) || extent(s, T_CARTESIAN_POINT, &all))
		return MESH_ERR_MEMORY;
	/* a disc has one vertex, or two in the same place */
	if (f->size < all * 0.01)
		f->size = all;
	if (!(f->size > 0))
		f->size = 1;
	f->tol = f->size / 2500;
	return MESH_OK;
}

void faces_close(Faces *f)
{
	free(f->v);
	free(f->t);
	free(f->edge);
	free(f->pt);
	memset(f, 0, sizeof(*f));
}

/* ---- edges ---- */

static int put(Faces *f, const double *p)
{
	if (mesh_grow((void **)&f->pt, &f->cpt, f->npt, 1, sizeof(*f->pt)))
		return MESH_ERR_MEMORY;
	memcpy(f->pt[f->npt++], p, sizeof(*f->pt));
	return MESH_OK;
}

/* The points between a and b, both left out. */
static int cut(Faces *f, const Curve *c, double a, const double *pa, const double *da, double b, const double *pb, const double *db, int depth)
{
	double m = (a + b) / 2, p[3], d[3], x[3], y[3], dev, turn, along;
	int i, err;
	curve_at(c, m, p, d);
	for (i = 0; i < 3; i++)
	{
		x[i] = pb[i] - pa[i];
		y[i] = p[i] - pa[i];
	}
	along = v_dot(x, x) > 0 ? v_dot(x, y) / v_dot(x, x) : 0;
	for (i = 0; i < 3; i++)
		y[i] -= along * x[i];
	dev = sqrt(v_dot(y, y));
	turn = v_dot(da, db) / (sqrt(v_dot(da, da) * v_dot(db, db)) + 1e-300);
	/* 25 degrees; 45 whatever the size */
	if (depth > 12 || !(dev > f->tol || (turn < 0.906 && dev > f->tol * 0.1) || (turn < 0.7 && dev > f->tol * 1e-3)))
		return MESH_OK;
	err = cut(f, c, a, pa, da, m, p, d, depth + 1);
	if (!err)
		err = put(f, p);
	if (!err)
		err = cut(f, c, m, p, d, b, pb, db, depth + 1);
	return err;
}

static int cut_curve(Faces *f, const Curve *c, double a, const double *pa, double b, const double *pb)
{
	double p[3], d[3], q[3], e[3], t = a;
	int n = 1, i, err = MESH_OK;
	const double whole = c->period > 0 ? c->period : c->hi - c->lo;
	if (c->kind == C_SPLINE)
	{
		n = (int)smaller(ceil(fabs(b - a) / (whole > 0 ? whole : 1) * (c->u.n - c->u.deg) * (c->u.deg > 1 ? 2 : 1)), 4000);
		n = n < 2 ? 2 : n > 4000 ? 4000 : n;
	}
	else if (c->period > 0)
		n = (int)smaller(ceil(fabs(b - a) / (PI / 4) - 1e-9), 4000);
	else if (c->kind != C_LINE)
		n = 4;
	if (n < 1)
		n = 1;
	if (c->kind == C_SPLINE && c->u.deg == 1)
	{
		/* its corners */
		const int up = b > a;
		for (i = up ? 0 : c->u.n + 1; !err && i >= 0 && i < c->u.n + 2; i += up ? 1 : -1)
			if (up ? c->u.k[i] > a && c->u.k[i] < b && c->u.k[i] > c->u.k[i ? i - 1 : 0] : c->u.k[i] < a && c->u.k[i] > b && i < c->u.n + 1 && c->u.k[i] < c->u.k[i + 1])
			{
				curve_at(c, c->u.k[i], p, NULL);
				err = put(f, p);
			}
		return err;
	}
	memcpy(p, pa, sizeof(p));
	curve_at(c, a, q, d);
	for (i = 1; !err && i <= n; i++)
	{
		const double u = i == n ? b : a + (b - a) * i / n;
		curve_at(c, u, q, e);
		if (i == n)
			memcpy(q, pb, sizeof(q));
		err = cut(f, c, t, p, d, u, q, e, 0);
		if (!err && i < n)
			err = put(f, q);
		memcpy(p, q, sizeof(p));
		memcpy(d, e, sizeof(d));
		t = u;
	}
	return err;
}

/* EDGE_CURVE(name, vertex, vertex, curve, same sense) */
static int read_edge(Faces *f, const P21Entity *e, Edge *o)
{
	const P21 *s = f->s;
	const char *l = p21_list(s, e), *a, *b, *g;
	double pa[3], pb[3], q[3];
	Curve c;
	int err, closed;
	o->state = -1;
	o->at = f->npt;
	if (!e || e->type != T_EDGE_CURVE || !(a = p21_nth(s, l, 1)) || !(b = p21_next(s, a)) || !(g = p21_next(s, b)))
		return MESH_OK;
	if (geom_point(s, p21_ref(s, p21_nth(s, p21_list(s, p21_ref(s, a)), 1)), pa) || geom_point(s, p21_ref(s, p21_nth(s, p21_list(s, p21_ref(s, b)), 1)), pb))
		return MESH_OK;
	closed = p21_ref(s, a) == p21_ref(s, b) || v_dist(pa, pb) < f->size * 1e-9;
	err = put(f, pa);
	if (err)
		return err;
	err = geom_curve(s, p21_ref(s, g), f->angle, &c);
	if (err == MESH_ERR_MEMORY)
	{
		geom_free_curve(&c);
		return err;
	}
	if (!err && c.kind != C_LINE)
	{
		const int forward = p21_true(s, p21_next(s, g));
		double t = curve_find(&c, pa), u = closed ? t : curve_find(&c, pb);
		if (closed && c.period > 0)
			u = forward ? t + c.period : t - c.period;
		else if (c.period > 0)
		{
			while (forward && u <= t + 1e-9 * c.period) u += c.period;
			while (!forward && u >= t - 1e-9 * c.period) u -= c.period;
			while (forward && u > t + c.period * (1 + 1e-9)) u -= c.period;
			while (!forward && u < t - c.period * (1 + 1e-9)) u += c.period;
		}
		/* one that does not go through its vertices is a line instead */
		curve_at(&c, t, q, NULL);
		if (v_dist(q, pa) < f->size * 0.02 && fabs(u) < 1e29 && fabs(t) < 1e29 && t != u)
			err = cut_curve(f, &c, t, pa, u, pb);
		geom_free_curve(&c);
		if (err)
			return err;
	}
	else
		geom_free_curve(&c);
	err = put(f, pb);
	o->n = f->npt - o->at;
	o->state = 1;
	return err;
}

/* ---- loops ---- */

typedef struct
{
	double (*p)[3];        /* where it goes, closed: the last point is not the first again */
	double (*q)[2];        /* the same in the two parameters, one more, back at the start */
	size_t n, cap, cq;
	size_t nq;
	int *of;               /* the point of p that each of q is, or -1 */
	size_t cof;
	int turns[2];          /* how many times around the surface */
	double lo[2], hi[2];
} Loop;

static int loop_put(Loop *l, const double *p, double least)
{
	if (l->n && v_dist(l->p[l->n - 1], p) <= least)
		return MESH_OK;
	if (l->n >= MAX_LOOP || mesh_grow((void **)&l->p, &l->cap, l->n, 1, sizeof(*l->p)))
		return MESH_ERR_MEMORY;
	memcpy(l->p[l->n++], p, sizeof(*l->p));
	return MESH_OK;
}

static void turn_loop(Loop *l)
{
	double p[3];
	size_t i;
	for (i = 0; i < l->n / 2; i++)
	{
		memcpy(p, l->p[i], sizeof(p));
		memcpy(l->p[i], l->p[l->n - 1 - i], sizeof(p));
		memcpy(l->p[l->n - 1 - i], p, sizeof(p));
	}
}

/* FACE_BOUND(name, loop, orientation). turned: the interior is to the right. */
static int read_loop(Faces *f, const P21Entity *b, int turned, Loop *l)
{
	const P21 *s = f->s;
	const char *q = p21_list(s, b);
	const P21Entity *e = p21_ref(s, p21_nth(s, q, 1));
	const double least = f->size * 1e-9;
	double p[3];
	size_t i;
	int err = MESH_OK;
	if (!e)
		return MESH_ERR_BITSTREAM;
	if (!p21_true(s, p21_nth(s, q, 2)))
		turned = !turned;
	if (e->type == T_POLY_LOOP)
		for (q = p21_first(s, p21_nth(s, p21_list(s, e), 1)); q && !err; q = p21_next(s, q))
		{
			if (geom_point(s, p21_ref(s, q), p))
				return MESH_ERR_BITSTREAM;
			err = loop_put(l, p, least);
		}
	else if (e->type == T_EDGE_LOOP)
		for (q = p21_first(s, p21_nth(s, p21_list(s, e), 1)); q && !err; q = p21_next(s, q))
		{
			/* ORIENTED_EDGE(name, *, *, edge, orientation) */
			const P21Entity *o = p21_ref(s, q), *c;
			const char *g = p21_nth(s, p21_list(s, o), 3);
			int forward;
			Edge *r;
			if (!o || o->type != T_ORIENTED_EDGE || !(c = p21_ref(s, g)))
				return MESH_ERR_BITSTREAM;
			forward = p21_true(s, p21_next(s, g));
			r = &f->edge[c - s->e];
			if (!r->state)
				err = read_edge(f, c, r);
			if (err)
				return err;
			if (r->state < 0)
				return MESH_ERR_BITSTREAM;
			for (i = 0; i < r->n && !err; i++)
				err = loop_put(l, f->pt[r->at + (forward ? i : r->n - 1 - i)], least);
		}
	else
		return MESH_OK; /* a vertex: it bounds nothing */
	while (l->n > 1 && v_dist(l->p[0], l->p[l->n - 1]) <= least)
		l->n--;
	if (turned)
		turn_loop(l);
	return err;
}

static int loop_uv(Loop *l, double u, double v, int of)
{
	if (mesh_grow((void **)&l->q, &l->cq, l->nq, 1, sizeof(*l->q)) || mesh_grow((void **)&l->of, &l->cof, l->nq, 1, sizeof(int)))
		return MESH_ERR_MEMORY;
	l->q[l->nq][0] = u;
	l->q[l->nq][1] = v;
	l->of[l->nq++] = of;
	return MESH_OK;
}

static double closest(double t, double to, double period) { return period > 0 ? t + period * floor((to - t) / period + 0.5) : t; }

/* The loop in the two parameters, without jumps where the surface closes. At a pole it
 * turns towards the interior, at its left, or the other way with other. *poles says that
 * it went through some. */
static int place_loop(const Surface *g, Loop *l, int other, int *poles)
{
	double uv[2] = {0, 0}, last[2] = {0, 0}, first[2] = {0, 0};
	size_t i, start = 0;
	int have = 0, err = MESH_OK, k, r, wait = 0;
	l->nq = 0;
	/* not from a pole */
	for (start = 0; start < l->n; start++)
		if (surface_find(g, l->p[start], uv, 0) == 1)
			break;
	if (start == l->n)
		return MESH_ERR_BITSTREAM;
	for (i = 0; i <= l->n && !err; i++)
	{
		const size_t at = (start + i) % l->n;
		uv[0] = last[0];
		uv[1] = last[1];
		r = surface_find(g, l->p[at], uv, have);
		if (r == 1)
		{
			for (k = 0; have && k < 2; k++)
				uv[k] = closest(uv[k], last[k], g->period[k]);
			if (wait)
			{
				/* along the pole: which end of the other parameter it is says which way */
				const int a = wait - 2, high = last[!a] > uv[!a];
				double q[2] = {last[0], last[1]};
				if (g->period[a] > 0)
				{
					const int down = (high != a) != other;
					double by = uv[a] - last[a];
					by -= floor(by / g->period[a]) * g->period[a];
					if (by < 1e-6 * g->period[a])
						by = g->period[a];
					uv[a] = last[a] + (down ? (by > g->period[a] * (1 - 1e-6) ? -g->period[a] : by - g->period[a]) : by);
					*poles = 1;
				}
				q[a] = uv[a];
				err = loop_uv(l, q[0], q[1], (int)((at + l->n - 1) % l->n));
				wait = 0;
			}
		}
		else if (r)
		{
			uv[r - 2] = last[r - 2];
			wait = r;
		}
		else
			return MESH_ERR_BITSTREAM;
		if (!err)
			err = loop_uv(l, uv[0], uv[1], (int)at);
		memcpy(last, uv, sizeof(last));
		if (!have)
			memcpy(first, uv, sizeof(first));
		have = 1;
	}
	if (err)
		return err;
	for (k = 0; k < 2; k++)
	{
		l->turns[k] = g->period[k] > 0 ? (int)larger(-1e6, smaller(floor((last[k] - first[k]) / g->period[k] + 0.5), 1e6)) : 0;
		if (!l->turns[k])
			l->q[l->nq - 1][k] = first[k];
		else
			l->q[l->nq - 1][k] = first[k] + l->turns[k] * g->period[k];
		l->lo[k] = FAR;
		l->hi[k] = -FAR;
		for (i = 0; i < l->nq; i++)
		{
			if (l->q[i][k] < l->lo[k]) l->lo[k] = l->q[i][k];
			if (l->q[i][k] > l->hi[k]) l->hi[k] = l->q[i][k];
		}
	}
	return MESH_OK;
}

static void move_loop(Loop *l, int k, double by)
{
	size_t i;
	if (by == 0)
		return;
	for (i = 0; i < l->nq; i++)
		l->q[i][k] += by;
	l->lo[k] += by;
	l->hi[k] += by;
}

static double area(const Loop *l)
{
	double a = 0;
	size_t i;
	for (i = 1; i < l->nq; i++)
		a += (l->q[i - 1][0] - l->q[0][0]) * (l->q[i][1] - l->q[0][1]) - (l->q[i - 1][1] - l->q[0][1]) * (l->q[i][0] - l->q[0][0]);
	return a / 2;
}

/* ---- faces ---- */

typedef struct
{
	double q[2];           /* the parameters */
	double p[3];
	int known;             /* p is that of an edge */
} Place;

typedef struct
{
	Faces *f;
	const Surface *g;
	Cdt c;
	double (*seg)[4];
	size_t ns, cseg;
	int (*line)[2];        /* the lines, by their points */
	size_t nl, cl;
	Place *at;             /* of each point of c */
	size_t cat;
	double k[2];           /* the parameters are multiplied by these */
	int swap;              /* the second one goes across */
	double lo[2], hi[2];
	int back;              /* its outer loop goes the other way round: so does the face */
	int err;
} Work;

static void to_plane(const Work *w, const double *q, double *x)
{
	x[0] = q[w->swap] * w->k[w->swap];
	x[1] = q[!w->swap] * w->k[!w->swap];
}

static int remember(Work *w, int i, const double *q, const double *p)
{
	const size_t had = w->cat;
	if (i < 0)
		return i;
	if (mesh_grow((void **)&w->at, &w->cat, (size_t)i, 1, sizeof(Place)))
	{
		w->err = MESH_ERR_MEMORY;
		return -1;
	}
	if (w->cat > had)
		memset(w->at + had, 0, (w->cat - had) * sizeof(Place));
	if (!w->at[i].known)
	{
		w->at[i].q[0] = q[0];
		w->at[i].q[1] = q[1];
		if (p)
			memcpy(w->at[i].p, p, 3 * sizeof(double));
		else
			surface_at(w->g, q[0], q[1], w->at[i].p, NULL);
		w->at[i].known = p ? 1 : 0;
	}
	return i;
}

static int add_point(Work *w, const double *q, const double *p)
{
	double x[2];
	to_plane(w, q, x);
	return remember(w, cdt_point(&w->c, x[0], x[1]), q, p);
}

/* The points a and b are to be joined; counts: it bounds the face. */
static int add_line(Work *w, int a, int b, int counts)
{
	if (a < 0 || b < 0)
		return w->err ? w->err : MESH_ERR_MEMORY;
	if (a == b)
		return MESH_OK;
	if (mesh_grow((void **)&w->line, &w->cl, w->nl, 1, sizeof(*w->line)) || mesh_grow((void **)&w->seg, &w->cseg, w->ns, 1, sizeof(*w->seg)))
		return MESH_ERR_MEMORY;
	w->line[w->nl][0] = a;
	w->line[w->nl++][1] = b;
	if (counts)
	{
		w->seg[w->ns][0] = w->c.p[a][0];
		w->seg[w->ns][1] = w->c.p[a][1];
		w->seg[w->ns][2] = w->c.p[b][0];
		w->seg[w->ns++][3] = w->c.p[b][1];
	}
	return MESH_OK;
}

/* How much each parameter matters: 1 is a step that goes as far from the surface as
 * is allowed. */
static void measure(Work *w)
{
	double most[2] = {0, 0}, speed[2] = {0, 0}, r[2];
	int i, j, k, m;
	for (k = 0; k < 2; k++)
		r[k] = w->hi[k] - w->lo[k] > 0 ? w->hi[k] - w->lo[k] : 1e-9;
	for (i = 0; i <= 8; i++)
		for (j = 0; j <= 8; j++)
		{
			double p[3], n[3], a[3], b[3];
			const double q[2] = {w->lo[0] + r[0] * (0.03 + 0.94 * i / 8), w->lo[1] + r[1] * (0.03 + 0.94 * j / 8)};
			surface_at(w->g, q[0], q[1], p, n);
			for (k = 0; k < 2; k++)
			{
				double h = r[k] * 0.03, s = 0, v;
				if (w->g->period[k] > 0 && h > w->g->period[k] / 60)
					h = w->g->period[k] / 60;
				surface_at(w->g, q[0] - (k ? 0 : h), q[1] - (k ? h : 0), a, NULL);
				surface_at(w->g, q[0] + (k ? 0 : h), q[1] + (k ? h : 0), b, NULL);
				for (m = 0; m < 3; m++)
					s += (a[m] + b[m] - 2 * p[m]) * n[m];
				s = fabs(s) / (h * h);
				if (s > most[k]) most[k] = s;
				v = v_dist(a, b) / (2 * h);
				if (v > speed[k]) speed[k] = v;
			}
		}
	for (k = 0; k < 2; k++)
	{
		w->k[k] = sqrt(most[k] / 8 / w->f->tol);
		/* and where it hardly turns, by its length */
		if (!(w->k[k] * r[k] > 1e-2))
			w->k[k] = 0;
	}
	if (w->k[0] == 0 && w->k[1] == 0)
	{
		w->k[0] = speed[0] > 0 ? speed[0] : 1;
		w->k[1] = speed[1] > 0 ? speed[1] : 1;
	}
	else
		for (k = 0; k < 2; k++)
			if (w->k[k] * r[k] < 0.02 * w->k[!k] * r[!k])
				w->k[k] = 0.02 * w->k[!k] * r[!k] / r[k];
}

static int open_plane(Work *w)
{
	double a[2], b[2];
	measure(w);
	to_plane(w, w->lo, a);
	to_plane(w, w->hi, b);
	if (!isfinite(a[0]) || !isfinite(a[1]) || !isfinite(b[0]) || !isfinite(b[1]))
		return MESH_ERR_BITSTREAM;
	return cdt_open(&w->c, a, b, 0) ? MESH_OK : MESH_ERR_MEMORY;
}

/* Loops that do not go around: as they are, holes moved into the outer one. */
static int flat(Work *w, Loop *l, size_t n)
{
	size_t i, j, big = 0;
	int k, err, last, one;
	double most = -1;
	/* the loops say on which side the next face is, so they have the last word */
	for (i = 0; i < n; i++)
	{
		const double a = l[i].nq ? fabs(area(&l[i])) : -1;
		if (a > most)
		{
			most = a;
			big = i;
		}
	}
	w->back = most > 0 && area(&l[big]) < 0;
	for (i = 0; i < n; i++)
		for (k = 0; k < 2 && i != big && l[i].nq; k++)
			if (w->g->period[k] > 0)
			{
				const double p = w->g->period[k];
				double by = p * floor(((l[big].lo[k] + l[big].hi[k]) - (l[i].lo[k] + l[i].hi[k])) / 2 / p + 0.5), best = FAR, m = by;
				int t;
				/* where it is inside */
				for (t = -1; t <= 1; t++)
				{
					const double x = by + t * p, out = larger(l[big].lo[k] - (l[i].lo[k] + x), 0) + larger(l[i].hi[k] + x - l[big].hi[k], 0) + fabs((double)t) * p * 1e-6;
					if (out < best)
					{
						best = out;
						m = x;
					}
				}
				move_loop(&l[i], k, m);
			}
	for (k = 0; k < 2; k++)
	{
		w->lo[k] = l[big].lo[k];
		w->hi[k] = l[big].hi[k];
		for (i = 0; i < n; i++)
			if (l[i].nq)
			{
				if (l[i].lo[k] < w->lo[k]) w->lo[k] = l[i].lo[k];
				if (l[i].hi[k] > w->hi[k]) w->hi[k] = l[i].hi[k];
			}
	}
	err = open_plane(w);
	for (i = 0; i < n && !err; i++)
		for (j = 0, last = -1; j < l[i].nq && !err; j++, last = one)
		{
			one = add_point(w, l[i].q[j], l[i].p[l[i].of[j]]);
			if (one < 0)
				err = MESH_ERR_MEMORY;
			else if (j)
				err = add_line(w, last, one, 1);
		}
	return err;
}

static int side_line(Work *w, int k, double at, const double *across, size_t n)
{
	size_t i;
	int last = -1, err = MESH_OK;
	for (i = 0; i < n && !err; i++)
	{
		double q[2];
		int one;
		q[k] = at;
		q[!k] = across[i];
		one = add_point(w, q, NULL);
		if (one < 0)
			return MESH_ERR_MEMORY;
		if (i)
			err = add_line(w, last, one, 0);
		last = one;
	}
	return err;
}

/* On a surface that closes, loops that all have the interior outside, one beside the
 * other: it is all the rest of the surface. */
static int holes_only(const Surface *g, const Loop *l, size_t n)
{
	size_t i, j, real = 0;
	int k, t;
	if (!(g->period[0] > 0) || !(g->kind == S_SPHERE || g->period[1] > 0))
		return 0;
	for (i = 0; i < n; i++)
		if (l[i].nq)
		{
			if (area(&l[i]) >= 0)
				return 0;
			real++;
			for (j = 0; j < i; j++)
			{
				int apart = 0;
				for (k = 0; k < 2 && l[j].nq; k++)
				{
					int clear = 1;
					for (t = -2; t <= 2; t++)
					{
						const double by = t * g->period[k];
						if (l[i].lo[k] + by < l[j].hi[k] && l[i].hi[k] + by > l[j].lo[k])
							clear = 0;
					}
					apart |= clear;
				}
				if (!apart && l[j].nq)
					return 0;
			}
		}
	return real > 1 || (real == 1 && g->kind == S_TORUS);
}

/* The surface is cut open along its parameter k, and the loops with it. */
static int around(Work *w, Loop *l, size_t n, int k)
{
	const Surface *g = w->g;
	const int o = !k;
	const double P = g->period[k], Q = g->period[o];
	double from = 0, *across = NULL;
	size_t i, j, na = 0, ca = 0, main = n;
	int err = MESH_OK, last, have = 0, up = 0, m;
	double lo = FAR, hi = -FAR;
	for (i = 0; i < n; i++)
		if (l[i].turns[k])
		{
			/* the interior is at its left: towards more of the other one, or less */
			const int more = (l[i].turns[k] > 0) == !k;
			if (main == n || (more && !up))
			{
				main = i;
				up = more;
			}
			have++;
		}
	if (main < n)
	{
		from = l[main].q[0][k];
		if (Q > 0)
			for (i = 0; i < n; i++)
				if (i != main && l[i].nq)
				{
					/* the first one on that side */
					const double c = (l[i].lo[o] + l[i].hi[o]) / 2, z = (l[main].lo[o] + l[main].hi[o]) / 2;
					double by = Q * ceil((z - c) / Q);
					if (c + by - z < Q * 1e-6)
						by += Q;
					if (!up)
						by -= Q;
					move_loop(&l[i], o, by);
				}
	}
	for (i = 0; i < n; i++)
		if (l[i].nq)
		{
			lo = smaller(lo, l[i].lo[o]);
			hi = larger(hi, l[i].hi[o]);
		}
	/* up to a pole, or an end, or all around when nothing else bounds it */
	if (Q > 0)
	{
		if (have < 2)
		{
			if (main < n)
			{
				lo = up ? l[main].lo[o] : l[main].hi[o] - Q;
				hi = lo + Q;
			}
			else
			{
				if (hi > lo)
					lo -= (Q - (hi - lo)) / 2;
				else
					lo = g->lo[o] > -1e29 ? g->lo[o] : 0;
				hi = lo + Q;
			}
		}
	}
	else if (main == n)
	{
		lo = g->lo[o];
		hi = g->hi[o];
	}
	else if (have & 1)
	{
		if (up)
			hi = g->hi[o];
		else
			lo = g->lo[o];
	}
	if (!(hi > lo) || lo < -1e29 || hi > 1e29)
		return MESH_ERR_BITSTREAM;
	w->swap = k == 0;
	w->lo[k] = from;
	w->hi[k] = from + P;
	w->lo[o] = lo;
	w->hi[o] = hi;
	err = open_plane(w);
	/* its ends, when they bound it */
	if (!err && (main == n || (have & 1)))
	{
		const int count = (int)smaller(ceil(P * w->k[k]), 1e4) + 4;
		for (m = 0; m < 2 && !err; m++)
		{
			int a = -1, b;
			if (main < n && m != up)
				continue;
			for (i = 0; i <= (size_t)(count > 400 ? 400 : count) && !err; i++)
			{
				double q[2];
				q[k] = from + P * (double)i / (count > 400 ? 400 : count);
				q[o] = m ? hi : lo;
				b = add_point(w, q, NULL);
				if (i)
					err = add_line(w, a, b, m == 1 || main == n);
				a = b;
			}
		}
	}
	for (i = 0; i < n && !err; i++)
		for (j = 0, last = -1; j < l[i].nq && !err; j++)
		{
			/* each part between two points, cut where it goes from one turn to the next */
			double a[2], b[2], pa[3], pb[3];
			double turn, t;
			int one;
			if (!j)
				continue;
			memcpy(a, l[i].q[j - 1], sizeof(a));
			memcpy(b, l[i].q[j], sizeof(b));
			memcpy(pa, l[i].p[l[i].of[j - 1]], sizeof(pa));
			memcpy(pb, l[i].p[l[i].of[j]], sizeof(pb));
			turn = floor((smaller(a[k], b[k]) - from) / P + 1e-9);
			a[k] -= turn * P;
			b[k] -= turn * P;
			if (fabs(a[k] - from) < 1e-9 * P) a[k] = from;
			if (fabs(b[k] - from) < 1e-9 * P) b[k] = from;
			if (fabs(a[k] - from - P) < 1e-9 * P) a[k] = from + P;
			if (fabs(b[k] - from - P) < 1e-9 * P) b[k] = from + P;
			last = add_point(w, a, pa);
			if (a[k] > from + P || b[k] > from + P)
			{
				double c[2], pc[3];
				int z;
				t = (from + P - a[k]) / (b[k] - a[k]);
				for (z = 0; z < 3; z++)
					pc[z] = pa[z] + t * (pb[z] - pa[z]);
				c[k] = from + P;
				c[o] = a[o] + t * (b[o] - a[o]);
				if (a[k] > from + P)
				{
					/* it comes back */
					a[k] -= P;
					last = add_point(w, a, pa);
					c[k] = from;
					err = add_line(w, last, add_point(w, c, pc), 1);
					c[k] = from + P;
					last = add_point(w, c, pc);
				}
				else
				{
					err = add_line(w, last, add_point(w, c, pc), 1);
					c[k] = from;
					last = add_point(w, c, pc);
					b[k] -= P;
				}
			}
			if (err)
				break;
			one = add_point(w, b, pb);
			err = add_line(w, last, one, 1);
		}
	if (err)
		return err;
	/* the two sides of the cut have the same points */
	{
		const int count = (int)smaller(ceil((hi - lo) * w->k[o]), 1e4) + 1;
		const double near = (w->hi[k] - w->lo[k]) * 1e-7;
		if (mesh_grow((void **)&across, &ca, 0, w->c.np + (size_t)(count > 400 ? 400 : count) + 2, sizeof(double)))
			return MESH_ERR_MEMORY;
		for (i = 3; i < w->c.np; i++)
			if (fabs(w->at[i].q[k] - from) < near || fabs(w->at[i].q[k] - from - P) < near)
				across[na++] = w->at[i].q[o];
		for (i = 0; i <= (size_t)(count > 400 ? 400 : count); i++)
			across[na++] = lo + (hi - lo) * (double)i / (count > 400 ? 400 : count);
		qsort(across, na, sizeof(double), by_value);
		for (i = j = 0; i < na; i++)
			if (!j || across[i] - across[j - 1] > (hi - lo) * 1e-7)
				across[j++] = across[i];
		err = side_line(w, k, from, across, j);
		if (!err)
			err = side_line(w, k, from + P, across, j);
		free(across);
	}
	return err;
}

/* Points inside, where the surface turns. */
static int fill(Work *w)
{
	Cdt *c = &w->c;
	double lo[2], hi[2], step[2];
	int n[2], i, j, k, pass;
	size_t t;
	if (w->g->kind == S_PLANE)
		return MESH_OK;
	to_plane(w, w->lo, lo);
	to_plane(w, w->hi, hi);
	for (k = 0; k < 2; k++)
	{
		const double r = hi[k] - lo[k], real = w->k[k ? !w->swap : w->swap];
		(void)real;
		n[k] = r < 0.3 ? 0 : (int)smaller(ceil(r), 1e4);
		if (n[k] > 250) n[k] = 250;
		step[k] = n[k] ? r / n[k] : 0;
	}
	/* a surface that turns one way only needs none, except around holes */
	if (hi[0] - lo[0] > 0.6 && hi[1] - lo[1] > 0.6 && !(w->g->kind == S_CYLINDER || w->g->kind == S_CONE || w->g->kind == S_EXTRUSION))
		for (i = 1; i < n[0]; i++)
			for (j = 1; j < n[1]; j++)
			{
				const double x = lo[0] + step[0] * (i + ((j & 1) ? 0.25 : -0.25)), y = lo[1] + step[1] * j;
				double q[2];
				int p;
				if (w->f->budget <= 0)
					return MESH_OK;
				q[w->swap] = x / w->k[w->swap];
				q[!w->swap] = y / w->k[!w->swap];
				p = cdt_point_inside(c, x, y, 0.4);
				if (p >= 0)
				{
					remember(w, p, q, NULL);
					w->f->budget--;
				}
				if (c->err)
					return MESH_ERR_MEMORY;
			}
	/* then in the middle of the sides that are too far from it */
	for (pass = 0; pass < 8; pass++)
	{
		const size_t nt = c->nt;
		size_t added = 0;
		for (t = 0; t < nt; t++)
			for (k = 0; k < 3; k++)
			{
				const CdtTri *x = &c->t[t];
				const int a = x->v[(k + 1) % 3], b = x->v[(k + 2) % 3];
				double q[2], p[3], z[3], m[3], d;
				int r;
				if (x->mark != 1 || x->fixed[k] || (x->n[k] >= 0 && x->n[k] < (int)t && c->t[x->n[k]].mark == 1 && pass == 0 && 0))
					continue;
				q[0] = (w->at[a].q[0] + w->at[b].q[0]) / 2;
				q[1] = (w->at[a].q[1] + w->at[b].q[1]) / 2;
				surface_at(w->g, q[0], q[1], p, z);
				for (i = 0; i < 3; i++)
					m[i] = p[i] - (w->at[a].p[i] + w->at[b].p[i]) / 2;
				d = fabs(v_dot(m, z));
				if (!(d > w->f->tol * 1.6) || w->f->budget <= 0 || c->np > 60000)
					continue;
				/* it is on a side of this one */
				c->last = (int)t;
				r = add_point(w, q, NULL);
				if (r < 0)
					return MESH_ERR_MEMORY;
				w->f->budget--;
				added++;
				break;
			}
		if (!added)
			break;
	}
	return MESH_OK;
}

static int give(Work *w, int turned, int color)
{
	Faces *f = w->f;
	Cdt *c = &w->c;
	const size_t first = f->nv;
	int *to = malloc(c->np * sizeof(int));
	size_t i;
	int k, err = MESH_OK;
	if (!to)
		return MESH_ERR_MEMORY;
	for (i = 0; i < c->np; i++)
		to[i] = -1;
	for (i = 0; i < c->nt && !err; i++)
	{
		const CdtTri *t = &c->t[i];
		FaceTri *o;
		double a[3], b[3], n[3], m[3] = {0, 0, 0};
		int flip;
		if (t->mark != 1 || t->v[0] < 3 || t->v[1] < 3 || t->v[2] < 3)
			continue;
		if (mesh_grow((void **)&f->v, &f->cv, f->nv, 3, sizeof(FaceVertex)) || mesh_grow((void **)&f->t, &f->ct, f->nt, 1, sizeof(FaceTri)))
		{
			err = MESH_ERR_MEMORY;
			break;
		}
		for (k = 0; k < 3; k++)
			if (to[t->v[k]] < 0)
			{
				FaceVertex *v = &f->v[f->nv];
				double p[3];
				memcpy(v->p, w->at[t->v[k]].p, sizeof(v->p));
				surface_at(w->g, w->at[t->v[k]].q[0], w->at[t->v[k]].q[1], p, v->n);
				if (turned)
				{
					v->n[0] = -v->n[0];
					v->n[1] = -v->n[1];
					v->n[2] = -v->n[2];
				}
				to[t->v[k]] = (int)(f->nv++ - first);
			}
		o = &f->t[f->nt];
		for (k = 0; k < 3; k++)
		{
			a[k] = f->v[first + to[t->v[1]]].p[k] - f->v[first + to[t->v[0]]].p[k];
			b[k] = f->v[first + to[t->v[2]]].p[k] - f->v[first + to[t->v[0]]].p[k];
			m[k] = f->v[first + to[t->v[0]]].n[k] + f->v[first + to[t->v[1]]].n[k] + f->v[first + to[t->v[2]]].n[k];
		}
		v_cross(a, b, n);
		if (!(v_dot(n, n) > 0))
			continue;
		/* as the plane has them, which holds where the normals do not */
		flip = turned != w->swap;
		(void)m;
		o->v[0] = (unsigned int)(first + (size_t)to[t->v[0]]);
		o->v[1] = (unsigned int)(first + (size_t)to[t->v[flip ? 2 : 1]]);
		o->v[2] = (unsigned int)(first + (size_t)to[t->v[flip ? 1 : 2]]);
		o->color = color;
		f->nt++;
	}
	free(to);
	return err;
}

/* ADVANCED_FACE(name, (bounds), surface, same sense) */
static int face(Faces *f, const P21Entity *e, int turned, int color)
{
	const P21 *s = f->s;
	const char *l = p21_list(s, e), *b = p21_nth(s, l, 1), *q;
	Surface g;
	Work w;
	Loop *loops = NULL;
	size_t n = 0, i, cap;
	size_t bad = 0;
	int err, sense, k = -1;
	memset(&w, 0, sizeof(w));
	if (!b || (e->type != T_ADVANCED_FACE && e->type != T_FACE_SURFACE))
		return MESH_ERR_BITSTREAM;
	q = p21_next(s, b);
	sense = p21_true(s, q ? p21_next(s, q) : NULL);
	err = geom_surface(s, p21_ref(s, q), f->angle, &g);
	cap = p21_count(s, b);
	if (!err)
	{
		loops = calloc(cap + 1, sizeof(Loop));
		if (!loops)
			err = MESH_ERR_MEMORY;
	}
	for (q = p21_first(s, b); q && !err && n < cap; q = p21_next(s, q), n++)
	{
		err = read_loop(f, p21_ref(s, q), !sense, &loops[n]);
		/* a point on the axis does not say which side it is */
		for (i = 0; !err && !n && i < loops[n].n && i < 3; i++)
			if (surface_other_side(&g, loops[n].p[i * loops[n].n / 3]))
			{
				sense = !sense;
				turn_loop(&loops[n]);
				break;
			}
		if (!err && loops[n].n > 1)
		{
			int poles = 0;
			err = place_loop(&g, &loops[n], 0, &poles);
			if (!err && poles && (loops[n].turns[0] || loops[n].turns[1] || area(&loops[n]) < 0))
				err = place_loop(&g, &loops[n], 1, &poles);
		}
		/* a hole that cannot be read is no reason to leave the face out */
		if (err == MESH_ERR_BITSTREAM && cap > 1)
		{
			loops[n].n = loops[n].nq = 0;
			bad++;
			err = MESH_OK;
		}
	}
	if (!err && bad && bad == n)
		err = MESH_ERR_BITSTREAM;
	if (!err)
	{
		int any = 0;
		w.f = f;
		w.g = &g;
		for (i = 0; i < n; i++)
			if (loops[i].nq)
			{
				any = 1;
				if (loops[i].turns[0])
					k = 0;
				else if (loops[i].turns[1] && k < 0)
					k = 1;
			}
		if (!any || (k < 0 && holes_only(&g, loops, n)))
			k = g.period[0] > 0 ? 0 : g.period[1] > 0 ? 1 : -1;
		if (any && k < 0)
			err = flat(&w, loops, n);
		else if (k >= 0)
			err = around(&w, loops, n, k);
		else
			err = MESH_ERR_BITSTREAM;
	}
	if (!err)
	{
		int whole = 1;
		for (i = 0; i < w.nl; i++)
			if (!cdt_line(&w.c, w.line[i][0], w.line[i][1]))
				whole = 0;
		(void)whole;
		if (!cdt_inside(&w.c, (const double(*)[4])w.seg, w.ns))
			err = MESH_ERR_MEMORY;
	}
	if (!err)
		err = fill(&w);
	if (!err)
		err = give(&w, (turned != !sense) != w.back, color);
	cdt_close(&w.c);
	free(w.seg);
	free(w.line);
	free(w.at);
	for (i = 0; loops && i < cap; i++)
	{
		free(loops[i].p);
		free(loops[i].q);
		free(loops[i].of);
	}
	free(loops);
	geom_free_surface(&g);
	return err;
}

int face_add(Faces *f, const P21Entity *e, int turned, int color)
{
	const size_t had = f->nt;
	const int err = face(f, e, turned, color);
	f->faces++;
	if (err || f->nt == had)
		f->missed++;
	return err == MESH_ERR_MEMORY ? err : MESH_OK;
}
