/*
 *  The syntax of STEP files (ISO 10303-21) - see p21.h.
 */

#include "p21.h"
#include "mesh.h"
#define P21_NAMES
#include "types.h"

#include <stdlib.h>
#include <string.h>

#define CH(s, p) ((p) < (s)->end ? *(p) : 0)

static const char *blanks(const P21 *s, const char *p)
{
	while (p < s->end)
	{
		if (*p == ' ' || *p == '\n' || *p == '\r' || *p == '\t')
			p++;
		else if (*p == '/' && CH(s, p + 1) == '*')
		{
			for (p += 2; p + 1 < s->end && !(p[0] == '*' && p[1] == '/'); p++)
				;
			p += 2;
		}
		else
			break;
	}
	return p < s->end ? p : s->end;
}

/* After a string. Some files have quotes in it that are not doubled: one that no
 * comma or parenthesis comes after is such a one. */
static const char *quoted(const P21 *s, const char *p)
{
	for (p++; p < s->end; p++)
		if (*p == '\'')
		{
			const char *q;
			if (CH(s, p + 1) == '\'')
			{
				p++;
				continue;
			}
			q = blanks(s, p + 1);
			if (q == s->end || *q == ',' || *q == ')' || *q == ';')
				return p + 1;
		}
	return s->end;
}

/* After what stands at p: up to a comma or the parenthesis that closes its list. */
static const char *skip(const P21 *s, const char *p)
{
	int depth = 0;
	while (p < s->end)
	{
		if (*p == '\'')
		{
			p = quoted(s, p);
			continue;
		}
		if (*p == '/' && CH(s, p + 1) == '*')
		{
			p = blanks(s, p);
			continue;
		}
		if (*p == '(')
			depth++;
		else if (*p == ')')
		{
			if (!depth)
				return p;
			depth--;
		}
		else if (*p == ',' && !depth)
			return p;
		else if (*p == ';')
			return s->end;
		p++;
	}
	return s->end;
}

static int is_name(char c) { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '!'; }

unsigned short p21_type(const char *name, size_t n)
{
	size_t lo = 0, hi = sizeof(p21_names) / sizeof(*p21_names);
	while (lo < hi)
	{
		const size_t mid = (lo + hi) / 2;
		int c = strncmp(name, p21_names[mid], n);
		if (!c && p21_names[mid][n])
			c = -1;
		if (!c)
			return (unsigned short)(mid + 2);
		if (c < 0)
			hi = mid;
		else
			lo = mid + 1;
	}
	return 0;
}

static int by_id(const void *a, const void *b)
{
	const unsigned int x = ((const P21Entity *)a)->id, y = ((const P21Entity *)b)->id;
	return x < y ? -1 : x > y;
}

int p21_open(P21 *s, const char *text, size_t size)
{
	const char *p;
	int sorted = 1;
	memset(s, 0, sizeof(*s));
	s->text = text;
	s->end = text + size;
	if (size > 0xFFFFFFF0u)
		return MESH_ERR_VARIANT;
	p = blanks(s, text);
	if (s->end - p < 13 || memcmp(p, "ISO-10303-21;", 13))
		return MESH_ERR_BITSTREAM;
	while (p < s->end)
	{
		P21Entity *e;
		unsigned int id = 0;
		const char *name;
		p = blanks(s, p);
		if (CH(s, p) != '#')
		{
			/* a section, or what a header has */
			while (p < s->end && *p != ';')
				p = *p == '\'' ? quoted(s, p) : p + 1;
			p++;
			continue;
		}
		for (p++; CH(s, p) >= '0' && CH(s, p) <= '9'; p++)
			id = id * 10 + (unsigned int)(*p - '0');
		p = blanks(s, p);
		if (CH(s, p) == '=')
		{
			p = blanks(s, p + 1);
			name = p;
			while (is_name(CH(s, p)))
				p++;
			if (mesh_grow((void **)&s->e, &s->cap, s->n, 1, sizeof(P21Entity)))
				return MESH_ERR_MEMORY;
			e = &s->e[s->n];
			e->id = id;
			e->type = p > name ? p21_type(name, (size_t)(p - name)) : 1;
			p = blanks(s, p);
			e->at = (unsigned int)(p - text);
			if (CH(s, p) == '(')
			{
				if (s->n && s->e[s->n - 1].id >= id)
					sorted = 0;
				s->n++;
			}
		}
		while (p < s->end && *p != ';')
			p = *p == '\'' ? quoted(s, p) : p + 1;
		p++;
	}
	if (!sorted)
		qsort(s->e, s->n, sizeof(P21Entity), by_id);
	return s->n ? MESH_OK : MESH_ERR_EMPTY;
}

void p21_close(P21 *s)
{
	free(s->e);
	memset(s, 0, sizeof(*s));
}

const P21Entity *p21_find(const P21 *s, unsigned int id)
{
	size_t lo = 0, hi = s->n;
	/* most files number them without holes */
	if (s->n && id >= s->e[0].id && id - s->e[0].id < s->n && s->e[id - s->e[0].id].id == id)
		return &s->e[id - s->e[0].id];
	while (lo < hi)
	{
		const size_t mid = (lo + hi) / 2;
		if (s->e[mid].id < id)
			lo = mid + 1;
		else
			hi = mid;
	}
	return lo < s->n && s->e[lo].id == id ? &s->e[lo] : NULL;
}

const char *p21_list(const P21 *s, const P21Entity *e) { return e && e->type != 1 ? s->text + e->at : NULL; }

const char *p21_part(const P21 *s, const P21Entity *e, const char *name)
{
	const size_t n = strlen(name);
	const char *p, *w;
	if (!e || e->type != 1)
		return NULL;
	p = blanks(s, s->text + e->at + 1);
	while (p < s->end && *p != ')')
	{
		for (w = p; is_name(CH(s, p)); p++)
			;
		if (p == w)
			return NULL;
		if ((size_t)(p - w) == n && !memcmp(w, name, n))
		{
			p = blanks(s, p);
			return CH(s, p) == '(' ? p : NULL;
		}
		p = blanks(s, p);
		if (CH(s, p) != '(')
			return NULL;
		for (p = blanks(s, p + 1); p < s->end && *p != ')'; p = blanks(s, p))
		{
			p = skip(s, p);
			if (CH(s, p) == ',')
				p++;
		}
		p = blanks(s, p + 1);
	}
	return NULL;
}

const char *p21_first(const P21 *s, const char *list)
{
	const char *p;
	if (!list || CH(s, list) != '(')
		return NULL;
	p = blanks(s, list + 1);
	return p < s->end && *p != ')' ? p : NULL;
}

const char *p21_next(const P21 *s, const char *value)
{
	const char *p = skip(s, value);
	if (CH(s, p) != ',')
		return NULL;
	p = blanks(s, p + 1);
	return p < s->end ? p : NULL;
}

const char *p21_nth(const P21 *s, const char *list, int i)
{
	const char *p = p21_first(s, list);
	while (p && i--)
		p = p21_next(s, p);
	return p;
}

size_t p21_count(const P21 *s, const char *list)
{
	const char *p;
	size_t n = 0;
	for (p = p21_first(s, list); p; p = p21_next(s, p))
		n++;
	return n;
}

const P21Entity *p21_ref(const P21 *s, const char *p)
{
	unsigned int id = 0;
	if (!p || CH(s, p) != '#')
		return NULL;
	for (p++; CH(s, p) >= '0' && CH(s, p) <= '9'; p++)
		id = id * 10 + (unsigned int)(*p - '0');
	return p21_find(s, id);
}

double p21_real(const P21 *s, const char *p, double other)
{
	double v;
	/* LENGTH_MEASURE(25.4) */
	if (p && is_name(CH(s, p)) && !(*p >= '0' && *p <= '9'))
	{
		while (is_name(CH(s, p)))
			p++;
		p = p21_first(s, blanks(s, p));
	}
	return p && mesh_number(&p, s->end, &v) && v > -1e100 && v < 1e100 ? v : other;
}

int p21_true(const P21 *s, const char *p) { return p && CH(s, p) == '.' && CH(s, p + 1) == 'T'; }

int p21_is(const P21 *s, const char *p, const char *w)
{
	const size_t n = strlen(w);
	if (!p)
		return 0;
	if (CH(s, p) == '.' || CH(s, p) == '\'')
		p++;
	return (size_t)(s->end - p) > n && !memcmp(p, w, n) && !is_name(p[n]);
}
