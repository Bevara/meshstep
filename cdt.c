/*
 *  A constrained Delaunay triangulation - see cdt.h. Points are put in one by one
 *  (Lawson), and lines by turning the sides that they cross (Sloan).
 */

#include "cdt.h"
#include "geom.h"
#include "mesh.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static const int NEXT[3] = {1, 2, 0}, PREV[3] = {2, 0, 1};

static double turn(const double *a, const double *b, const double *c) { return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]); }

/* p is in the circle of a, b, c */
static int in_circle(const double *a, const double *b, const double *c, const double *p)
{
	const double ax = a[0] - p[0], ay = a[1] - p[1], bx = b[0] - p[0], by = b[1] - p[1], cx = c[0] - p[0], cy = c[1] - p[1];
	const double aa = ax * ax + ay * ay, bb = bx * bx + by * by, cc = cx * cx + cy * cy;
	const double x = aa * (bx * cy - by * cx), y = bb * (ax * cy - ay * cx), z = cc * (ax * by - ay * bx);
	return x - y + z > 1e-11 * (fabs(x) + fabs(y) + fabs(z));
}

static int new_tri(Cdt *c)
{
	if (mesh_grow((void **)&c->t, &c->ct, c->nt, 1, sizeof(CdtTri)))
	{
		c->err = 1;
		return -1;
	}
	memset(&c->t[c->nt], 0, sizeof(CdtTri));
	return (int)c->nt++;
}

static int new_point(Cdt *c, double x, double y)
{
	size_t cap = c->cp;
	if (mesh_grow((void **)&c->p, &cap, c->np, 1, sizeof(*c->p)))
	{
		c->err = 1;
		return -1;
	}
	if (cap != c->cp)
	{
		int *more = realloc(c->of, cap * sizeof(int));
		if (!more)
		{
			c->err = 1;
			return -1;
		}
		c->of = more;
		c->cp = cap;
	}
	c->p[c->np][0] = x;
	c->p[c->np][1] = y;
	c->of[c->np] = 0;
	return (int)c->np++;
}

int cdt_open(Cdt *c, const double lo[2], const double hi[2], size_t points)
{
	const double w = hi[0] - lo[0], h = hi[1] - lo[1], s = (w > h ? w : h) + 1e-9, x = (lo[0] + hi[0]) / 2, y = (lo[1] + hi[1]) / 2;
	CdtTri *t;
	(void)points;
	memset(c, 0, sizeof(*c));
	c->eps = s * 1e-9;
	c->work = 30000000;
	new_point(c, x - 40 * s, y - 23 * s);
	new_point(c, x + 40 * s, y - 23 * s);
	new_point(c, x, y + 47 * s);
	if (new_tri(c) < 0 || c->err)
		return 0;
	t = c->t;
	t->v[0] = 0;
	t->v[1] = 1;
	t->v[2] = 2;
	t->n[0] = t->n[1] = t->n[2] = -1;
	return 1;
}

void cdt_close(Cdt *c)
{
	free(c->p);
	free(c->of);
	free(c->t);
	free(c->stack);
	memset(c, 0, sizeof(*c));
}

static void set_neighbour(Cdt *c, int t, int from, int to)
{
	int i;
	if (t < 0)
		return;
	for (i = 0; i < 3; i++)
		if (c->t[t].n[i] == from)
		{
			c->t[t].n[i] = to;
			return;
		}
}

/* The side of t that faces its corner i goes to the other diagonal. */
static int flip(Cdt *c, int t, int i)
{
	CdtTri *a = &c->t[t], *b;
	const int u = a->n[i];
	int j, p, q, r, s, an, bn;
	unsigned char af, bf;
	if (u < 0)
		return 0;
	b = &c->t[u];
	for (j = 0; j < 3 && b->n[j] != t; j++)
		;
	if (j == 3)
		return 0;
	/* a is p q r with p at i, b has s in front of q r */
	p = a->v[i];
	q = a->v[NEXT[i]];
	r = a->v[PREV[i]];
	s = b->v[j];
	an = a->n[NEXT[i]];       /* across r p */
	af = a->fixed[NEXT[i]];
	/* b is s r q: across q s is what faces r */
	bn = b->n[NEXT[j]];
	bf = b->fixed[NEXT[j]];
	if (b->v[NEXT[j]] != r)
		return 0;
	{
		/* a becomes p q s, b becomes p s r */
		const int apq = a->n[PREV[i]], bsr = b->n[PREV[j]];
		const unsigned char fpq = a->fixed[PREV[i]], fsr = b->fixed[PREV[j]];
		a->v[0] = p; a->v[1] = q; a->v[2] = s;
		a->n[0] = bn; a->fixed[0] = bf;       /* q s */
		a->n[1] = u; a->fixed[1] = 0;         /* s p */
		a->n[2] = apq; a->fixed[2] = fpq;     /* p q */
		b->v[0] = p; b->v[1] = s; b->v[2] = r;
		b->n[0] = bsr; b->fixed[0] = fsr;     /* s r */
		b->n[1] = an; b->fixed[1] = af;       /* r p */
		b->n[2] = t; b->fixed[2] = 0;         /* p s */
		set_neighbour(c, bn, u, t);
		set_neighbour(c, an, t, u);
	}
	c->of[p] = c->of[q] = c->of[s] = t;
	c->of[r] = u;
	return 1;
}

static int push(Cdt *c, size_t *n, int t)
{
	if (mesh_grow((void **)&c->stack, &c->cstack, *n, 1, sizeof(int)))
	{
		c->err = 1;
		return 0;
	}
	c->stack[(*n)++] = t;
	return 1;
}

/* Whether the two triangles stay the right way round, s being across the side i of t; or
 * are less wrong than they were. Points almost in line need it. */
static int better(const Cdt *c, int t, int i, int s)
{
	const int *v = c->t[t].v;
	const double *P = c->p[v[i]], *Q = c->p[v[NEXT[i]]], *R = c->p[v[PREV[i]]], *S = c->p[s];
	const double x = turn(P, Q, S), y = turn(P, S, R), least = x < y ? x : y;
	if (least > 0)
		return 1;
	{
		const double a = turn(P, Q, R), b = turn(S, R, Q);
		return least > (a < b ? a : b);
	}
}

/* The triangles on the stack have p as a corner: the sides in front of it are turned
 * until none has a point in its circle. */
static void settle(Cdt *c, int p, size_t n)
{
	/* points almost in line may turn the same sides for ever */
	size_t left = c->nt * 2 + 100;
	while (n && left-- && !c->err && c->work-- > 0)
	{
		const int t = c->stack[--n];
		int i, j, u;
		for (i = 0; i < 3 && c->t[t].v[i] != p; i++)
			;
		if (i == 3 || c->t[t].fixed[i] || (u = c->t[t].n[i]) < 0)
			continue;
		for (j = 0; j < 3 && c->t[u].n[j] != t; j++)
			;
		if (j == 3)
			continue;
		if (in_circle(c->p[c->t[t].v[0]], c->p[c->t[t].v[1]], c->p[c->t[t].v[2]], c->p[c->t[u].v[j]]) && better(c, t, i, c->t[u].v[j]) && flip(c, t, i))
		{
			push(c, &n, t);
			push(c, &n, u);
		}
	}
}

static int put(Cdt *c, double x, double y, double apart)
{
	const double q[2] = {x, y};
	int t = c->last, i, p, side = -1;
	size_t steps = c->nt * 2 + 100, n = 0;
	double w[3];
	if (c->err)
		return -1;
	/* walk to its triangle */
	for (;;)
	{
		const CdtTri *a = &c->t[t];
		int worst = -1;
		double least = 0;
		for (i = 0; i < 3; i++)
		{
			const double *u = c->p[a->v[NEXT[i]]], *v = c->p[a->v[PREV[i]]];
			const double len = length2(v[0] - u[0], v[1] - u[1]);
			w[i] = turn(u, v, q) / (len > 0 ? len : 1);
			if (w[i] < -c->eps && w[i] < least && a->n[i] >= 0)
			{
				least = w[i];
				worst = i;
			}
		}
		if (worst < 0 || !steps-- || c->work-- <= 0)
			break;
		t = a->n[worst];
	}
	c->last = t;
	for (i = 0; i < 3; i++)
	{
		const double *u = c->p[c->t[t].v[i]];
		if (fabs(u[0] - x) <= c->eps && fabs(u[1] - y) <= c->eps)
			return c->t[t].v[i];
	}
	if (apart > 0)
	{
		if (c->t[t].mark != 1)
			return -1;
		for (i = 0; i < 3; i++)
			if (length2(c->p[c->t[t].v[i]][0] - x, c->p[c->t[t].v[i]][1] - y) < apart || w[i] < apart * 0.2)
				return -1;
	}
	for (i = 0; i < 3; i++)
		if (fabs(w[i]) <= c->eps && (side < 0 || fabs(w[i]) < fabs(w[side])))
			side = i;
	if (side >= 0 && c->t[t].n[side] < 0)
		side = -1;
	p = new_point(c, x, y);
	if (p < 0)
		return -1;
	if (side < 0)
	{
		const int b = new_tri(c), d = new_tri(c);
		CdtTri *a, old;
		if (b < 0 || d < 0)
			return -1;
		a = &c->t[t];
		old = *a;
		/* t: p v1 v2, b: p v2 v0, d: p v0 v1 */
		for (i = 0; i < 3; i++)
		{
			const int id[3] = {t, b, d};
			CdtTri *z = &c->t[id[i]];
			z->v[0] = p;
			z->v[1] = old.v[NEXT[i]];
			z->v[2] = old.v[PREV[i]];
			z->n[0] = old.n[i];
			z->fixed[0] = old.fixed[i];
			z->n[1] = id[NEXT[i]];
			z->n[2] = id[PREV[i]];
			z->fixed[1] = z->fixed[2] = 0;
			z->mark = old.mark;
			if (id[i] != t)
				set_neighbour(c, old.n[i], t, id[i]);
			c->of[old.v[NEXT[i]]] = id[i];
			push(c, &n, id[i]);
		}
		c->of[p] = t;
	}
	else
	{
		/* on a side: four triangles instead of two */
		const int u = c->t[t].n[side], b = new_tri(c), d = new_tri(c);
		CdtTri a, o;
		int j;
		if (b < 0 || d < 0)
			return -1;
		a = c->t[t];
		o = c->t[u];
		for (j = 0; j < 3 && o.n[j] != t; j++)
			;
		if (j == 3)
			return -1;
		{
			const int s = a.v[side], q1 = a.v[NEXT[side]], r = a.v[PREV[side]], z = o.v[j];
			const unsigned char f = a.fixed[side];
			CdtTri *T;
			/* t: p r s, b: p s q1, u: p q1 z, d: p z r */
			T = &c->t[t];
			T->v[0] = p; T->v[1] = r; T->v[2] = s;
			T->n[0] = a.n[NEXT[side]]; T->fixed[0] = a.fixed[NEXT[side]];
			T->n[1] = b; T->fixed[1] = 0;
			T->n[2] = d; T->fixed[2] = f;
			T = &c->t[b];
			T->v[0] = p; T->v[1] = s; T->v[2] = q1;
			T->n[0] = a.n[PREV[side]]; T->fixed[0] = a.fixed[PREV[side]];
			T->n[1] = u; T->fixed[1] = f;
			T->n[2] = t; T->fixed[2] = 0;
			T->mark = a.mark;
			set_neighbour(c, a.n[PREV[side]], t, b);
			/* o is z r q1 */
			T = &c->t[u];
			T->v[0] = p; T->v[1] = q1; T->v[2] = z;
			T->n[0] = o.n[NEXT[j]]; T->fixed[0] = o.fixed[NEXT[j]];
			T->n[1] = d; T->fixed[1] = 0;
			T->n[2] = b; T->fixed[2] = f;
			T = &c->t[d];
			T->v[0] = p; T->v[1] = z; T->v[2] = r;
			T->n[0] = o.n[PREV[j]]; T->fixed[0] = o.fixed[PREV[j]];
			T->n[1] = t; T->fixed[1] = f;
			T->n[2] = u; T->fixed[2] = 0;
			T->mark = o.mark;
			set_neighbour(c, o.n[PREV[j]], u, d);
			c->of[p] = c->of[r] = c->of[s] = t;
			c->of[q1] = c->of[z] = u;
		}
		push(c, &n, t);
		push(c, &n, b);
		push(c, &n, u);
		push(c, &n, d);
	}
	settle(c, p, n);
	return p;
}

int cdt_point(Cdt *c, double x, double y) { return put(c, x, y, 0); }
int cdt_point_inside(Cdt *c, double x, double y, double apart) { return put(c, x, y, apart); }

/* The next triangle around the corner p of t, against the clock. */
static int around(const Cdt *c, int t, int p)
{
	const CdtTri *a = &c->t[t];
	const int i = a->v[0] == p ? 0 : a->v[1] == p ? 1 : 2;
	return a->n[NEXT[i]];
}

static int find_side(Cdt *c, int a, int b, int *t, int *i)
{
	int k = c->of[a], guard = 100000;
	const int first = k;
	do
	{
		const CdtTri *x = &c->t[k];
		int j;
		if (c->work <= 0)
			return 0;
		c->work--;
		for (j = 0; j < 3; j++)
			if (x->v[j] != a && x->v[j] != b && (x->v[NEXT[j]] == a || x->v[PREV[j]] == a) && (x->v[NEXT[j]] == b || x->v[PREV[j]] == b))
			{
				*t = k;
				*i = j;
				return 1;
			}
		k = around(c, k, a);
	} while (k >= 0 && k != first && guard--);
	return 0;
}

static void fix(Cdt *c, int t, int i)
{
	const int u = c->t[t].n[i];
	int j;
	c->t[t].fixed[i] = 1;
	for (j = 0; u >= 0 && j < 3; j++)
		if (c->t[u].n[j] == t)
			c->t[u].fixed[j] = 1;
}

static int crosses(const Cdt *c, int a, int b, int p, int q)
{
	const double *A = c->p[a], *B = c->p[b], *C = c->p[p], *D = c->p[q];
	if (p == a || p == b || q == a || q == b)
		return 0;
	return (turn(A, B, C) > 0) != (turn(A, B, D) > 0) && (turn(C, D, A) > 0) != (turn(C, D, B) > 0);
}

/* From a towards b, up to b or to the first point that lies on the way: its number, or
 * -1. */
static int stretch(Cdt *c, int a, int b)
{
	const double *A = c->p[a], *B = c->p[b];
	const double len = length2(B[0] - A[0], B[1] - A[1]);
	int t = c->of[a], i, k, guard = 100000, goal = b, r, l;
	const int first = t;
	size_t head = 0;
	size_t n = 0, left;
	if (find_side(c, a, b, &t, &i))
	{
		fix(c, t, i);
		return b;
	}
	t = first;
	/* the side in front of a that the line goes through */
	for (;;)
	{
		const CdtTri *x = &c->t[t];
		double u, v;
		i = x->v[0] == a ? 0 : x->v[1] == a ? 1 : 2;
		r = x->v[NEXT[i]];
		l = x->v[PREV[i]];
		u = turn(A, B, c->p[r]) / len;
		v = turn(A, B, c->p[l]) / len;
		if (fabs(u) <= c->eps && (c->p[r][0] - A[0]) * (B[0] - A[0]) + (c->p[r][1] - A[1]) * (B[1] - A[1]) > 0)
		{
			find_side(c, a, r, &t, &i);
			fix(c, t, i);
			return r;
		}
		if (u < 0 && v > 0 && fabs(v) > c->eps)
			break;
		t = around(c, t, a);
		if (t < 0 || t == first || !guard--)
			return -1;
	}
	/* the sides crossed, by their two ends */
	for (;;)
	{
		const int u = c->t[t].n[i];
		int j, z;
		double w;
		if (c->t[t].fixed[i] || u < 0)
			return -1;
		if (!push(c, &n, r) || !push(c, &n, l))
			return -1;
		for (j = 0; j < 3 && c->t[u].n[j] != t; j++)
			;
		if (j == 3)
			return -1;
		z = c->t[u].v[j];
		if (z == b)
			break;
		w = turn(A, B, c->p[z]) / len;
		if (fabs(w) <= c->eps)
		{
			goal = z;
			break;
		}
		/* on by one of the two other sides of u */
		t = u;
		if (w > 0)
		{
			l = z;
			i = PREV[j];
			if (c->t[t].v[i] == r) i = NEXT[j];
		}
		else
		{
			r = z;
			i = NEXT[j];
			if (c->t[t].v[i] == l) i = PREV[j];
		}
		/* no more than there are sides: it would go round */
		if (n > 4 * c->nt)
			return -1;
	}
	left = n * 20 + 100;
	while (head < n && left--)
	{
		int p, q, j, u, s;
		const double *P, *Q, *S, *Z;
		/* the first in the queue */
		if (head > 1000 && head > n / 2)
		{
			memmove(c->stack, c->stack + head, (n - head) * sizeof(*c->stack));
			n -= head;
			head = 0;
		}
		p = c->stack[head];
		q = c->stack[head + 1];
		head += 2;
		if (!find_side(c, p, q, &t, &k) || (u = c->t[t].n[k]) < 0)
			return -1;
		for (j = 0; j < 3 && c->t[u].n[j] != t; j++)
			;
		if (j == 3)
			return -1;
		s = c->t[t].v[k];
		P = c->p[s];
		Q = c->p[c->t[t].v[NEXT[k]]];
		S = c->p[c->t[u].v[j]];
		Z = c->p[c->t[t].v[PREV[k]]];
		if (turn(P, Q, S) > 0 && turn(P, S, Z) > 0)
		{
			const int o = c->t[u].v[j];
			if (!flip(c, t, k))
				return -1;
			if (crosses(c, a, goal, s, o))
			{
				if (!push(c, &n, s) || !push(c, &n, o))
					return -1;
			}
		}
		else if (!push(c, &n, p) || !push(c, &n, q))
			return -1;
	}
	if (!find_side(c, a, goal, &t, &i))
		return -1;
	fix(c, t, i);
	return goal;
}

int cdt_line(Cdt *c, int a, int b)
{
	int guard = 10000;
	if (a < 0 || b < 0)
		return 0;
	while (a != b && guard-- && !c->err && c->work > 0)
	{
		a = stretch(c, a, b);
		if (a < 0)
			return 0;
	}
	return a == b;
}

static int odd(const double (*l)[4], size_t n, double x, double y)
{
	size_t i;
	int in = 0;
	for (i = 0; i < n; i++)
		if ((l[i][1] > y) != (l[i][3] > y) && x < (l[i][2] - l[i][0]) * (y - l[i][1]) / (l[i][3] - l[i][1]) + l[i][0])
			in = !in;
	return in;
}

static int odd_tri(const Cdt *c, const CdtTri *x, const double (*seg)[4], size_t n)
{
	return odd(seg, n, (c->p[x->v[0]][0] + c->p[x->v[1]][0] + c->p[x->v[2]][0]) / 3, (c->p[x->v[0]][1] + c->p[x->v[1]][1] + c->p[x->v[2]][1]) / 3);
}

int cdt_inside(Cdt *c, const double (*seg)[4], size_t ns)
{
	size_t i, n, k;
	for (i = 0; i < c->nt; i++)
		c->t[i].mark = 0;
	/* the triangles that no line parts are all in or all out: one is asked for each lot */
	for (i = 0; i < c->nt; i++)
	{
		int best = -1, outside = 0, j;
		double most = 0;
		unsigned char is;
		if (c->t[i].mark)
			continue;
		n = 0;
		if (!push(c, &n, (int)i))
			return 0;
		c->t[i].mark = 3;
		for (k = 0; k < n; k++)
		{
			const int t = c->stack[k];
			const CdtTri *x = &c->t[t];
			const double a = turn(c->p[x->v[0]], c->p[x->v[1]], c->p[x->v[2]]);
			if (x->v[0] < 3 || x->v[1] < 3 || x->v[2] < 3)
				outside = 1;
			else if (a > most)
			{
				most = a;
				best = t;
			}
			for (j = 0; j < 3; j++)
				if (c->t[t].n[j] >= 0 && !c->t[t].fixed[j] && !c->t[c->t[t].n[j]].mark)
				{
					c->t[c->t[t].n[j]].mark = 3;
					if (!push(c, &n, c->t[t].n[j]))
						return 0;
				}
		}
		is = 2;
		if (!outside && best >= 0)
		{
			if (odd_tri(c, &c->t[best], seg, ns))
				is = 1;
		}
		for (k = 0; k < n; k++)
			c->t[c->stack[k]].mark = is;
		if (outside && best >= 0 && n < 20000)
		{
			/* a line is missing: each one is asked */
			for (k = 0; k < n; k++)
			{
				CdtTri *x = &c->t[c->stack[k]];
				if (x->v[0] >= 3 && x->v[1] >= 3 && x->v[2] >= 3 && odd_tri(c, x, seg, ns))
					x->mark = 1;
			}
		}
	}
	return !c->err;
}
