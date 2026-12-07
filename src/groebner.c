// Buchberger's algorithm over Q with monic polynomials: S-polynomials m_i·f_i − m_j·f_j and reductions f − c·m·g.
// Pairs by sugar (then the smaller lcm); Gebauer–Möller's update drops pairs Buchberger's criteria prove useless;
// each new polynomial is fully reduced (tails too: top reduction alone let coefficients swell past 200,000 bits in
// lex), and the basis is interreduced at the end.
// A budget of deterministic counts (pairs, terms, coefficient bits) refuses a basis past it, never a partial one.
// groebner_certified checks a result the slow way: every input and every S-pair of the result reduce to 0, with no
// criterion, and the result is reduced.
#include "groebner.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_PAIRS = 20000, MAX_TERMS = 20000, MAX_BITS = 200000 };

// --- reduction ---

// the index of a basis polynomial whose leading monomial divides e (−1 for none)
static int reducer(const GRing* r, const int* e, const GPoly* basis, const bool* active, int n) {
    for (int k = 0; k < n; k++) if ((!active || active[k]) && basis[k].n && gp_divides(r, basis[k].t[0].e, e)) return k;
    return -1;
}

// one step: f's term i eliminated by monic g, f ← f − c_i·m·g with m = mono(i)/lt(g)
static void eliminate(const GRing* r, GPoly* f, int i, const GPoly* g) {
    int m[GB_MAX_VARS];
    for (int k = 0; k < r->nvars; k++) m[k] = f->t[i].e[k] - g->t[0].e[k];
    mpq_t c;
    mpq_init(c);
    mpq_set(c, f->t[i].c);
    long sugar = f->sugar, gs = g->sugar;
    for (int k = 0; k < r->nvars; k++) gs += m[k];
    GPoly next = gp_combine(r, f, g, c, m);
    next.sugar = sugar > gs ? sugar : gs;
    gp_free(f);
    *f = next;
    mpq_clear(c);
}

// f reduced: leading terms only (top) or every term (full); not rescaled (the normal form is linear in f)
static bool reduce(const GRing* r, GPoly* f, const GPoly* basis, const bool* active, int n, bool full) {
    int i = 0;
    while (i < f->n) {
        int k = reducer(r, f->t[i].e, basis, active, n);
        if (k < 0) { if (!full) break; i++; continue; }
        eliminate(r, f, i, &basis[k]);
        if (f->n > MAX_TERMS || gp_coefficient_bits(f) > MAX_BITS) return false;
    }
    return true;
}

GPoly gp_reduce(const GRing* r, const GPoly* f, const GPoly* basis, int n) {
    GPoly g = gp_normal_form(r, f, basis, n);
    gp_monic(&g);
    return g;
}

GPoly gp_normal_form(const GRing* r, const GPoly* f, const GPoly* basis, int n) {
    GPoly g = gp_copy(f);
    reduce(r, &g, basis, NULL, n, true);
    return g;
}

// --- pairs ---

typedef struct {
    int i, j;
    int lcm[GB_MAX_VARS];
    long sugar;
} Pair;

typedef struct {
    Pair* p;
    int n, cap;
} Pairs;

static void lcm_of(const GRing* r, const int* a, const int* b, int* out) {
    for (int k = 0; k < r->nvars; k++) out[k] = a[k] > b[k] ? a[k] : b[k];
}

static bool coprime(const GRing* r, const int* a, const int* b) {
    for (int k = 0; k < r->nvars; k++) if (a[k] && b[k]) return false;
    return true;
}

static bool same_mono(const GRing* r, const int* a, const int* b) { return memcmp(a, b, (size_t)r->nvars * sizeof(int)) == 0; }

static int degree(const GRing* r, const int* e) { int d = 0; for (int k = 0; k < r->nvars; k++) d += e[k]; return d; }

// the pair (i, j) with its lcm and sugar
static Pair make_pair(const GRing* r, const GPoly* polys, int i, int j) {
    Pair p = { i, j, { 0 }, 0 };
    lcm_of(r, polys[i].t[0].e, polys[j].t[0].e, p.lcm);
    int dl = degree(r, p.lcm);
    long si = polys[i].sugar + dl - polys[i].t[0].deg, sj = polys[j].sugar + dl - polys[j].t[0].deg;
    p.sugar = si > sj ? si : sj;
    return p;
}

static void push_pair(Pairs* B, Pair p) {
    if (B->n == B->cap) { B->cap = B->cap ? 2 * B->cap : 64; B->p = realloc(B->p, (size_t)B->cap * sizeof(Pair)); }
    B->p[B->n++] = p;
}

// --- Gebauer–Möller's update with a new polynomial h (index h) ---

typedef struct {
    GPoly* polys;
    bool* active;               // in the current basis
    int n, cap;
} State;

// the new pairs (g, h) worth keeping: those whose lcm no other new pair's lcm properly divides (the first one of equal
// lcms), and not coprime (Buchberger's first criterion)
static void new_pairs(const GRing* r, const State* s, int h, Pairs* B) {
    Pairs C = { NULL, 0, 0 };
    for (int g = 0; g < h; g++) if (s->active[g]) push_pair(&C, make_pair(r, s->polys, g, h));
    for (int a = 0; a < C.n; a++) {
        bool useless = false;
        for (int b = 0; b < C.n && !useless; b++) {
            if (a == b || !gp_divides(r, C.p[b].lcm, C.p[a].lcm)) continue;
            bool equal = same_mono(r, C.p[b].lcm, C.p[a].lcm);
            useless = !equal || b < a;                  // a properly divided, or an equal lcm kept once (the first)
        }
        bool first = coprime(r, s->polys[C.p[a].i].t[0].e, s->polys[h].t[0].e);
        if (!useless && !first) push_pair(B, C.p[a]);
    }
    free(C.p);
}

// the old pairs (i, j) that the new leading monomial lt(h) makes useless: lt(h) | lcm(i, j) with lcm(i, h) and
// lcm(h, j) both different from it (the chain criterion)
static void drop_chained(const GRing* r, const State* s, int h, Pairs* B) {
    const int* lh = s->polys[h].t[0].e;
    int kept = 0;
    for (int k = 0; k < B->n; k++) {
        Pair* p = &B->p[k];
        bool drop = false;
        if (p->j != h && p->i != h && gp_divides(r, lh, p->lcm)) {
            int a[GB_MAX_VARS], b[GB_MAX_VARS];
            lcm_of(r, s->polys[p->i].t[0].e, lh, a);
            lcm_of(r, lh, s->polys[p->j].t[0].e, b);
            drop = !same_mono(r, a, p->lcm) && !same_mono(r, b, p->lcm);
        }
        if (!drop) B->p[kept++] = *p;
    }
    B->n = kept;
}

// h joins the basis: old pairs pruned, new ones added, and basis elements whose leading monomial lt(h) divides retired
static void update(const GRing* r, State* s, int h, Pairs* B) {
    drop_chained(r, s, h, B);
    new_pairs(r, s, h, B);
    for (int g = 0; g < h; g++)
        if (s->active[g] && gp_divides(r, s->polys[h].t[0].e, s->polys[g].t[0].e)) s->active[g] = false;
    s->active[h] = true;
}

static int add_poly(State* s, GPoly f) {
    if (s->n == s->cap) {
        s->cap = s->cap ? 2 * s->cap : 16;
        s->polys = realloc(s->polys, (size_t)s->cap * sizeof(GPoly));
        s->active = realloc(s->active, (size_t)s->cap * sizeof(bool));
    }
    s->polys[s->n] = f;
    s->active[s->n] = false;
    return s->n++;
}

// the pair to take next: the least sugar, then the least lcm, for degree orders; the least lcm (normal strategy) for
// lex, where sugar picked pairs whose reductions swelled to 200,000-bit coefficients
static Pair take_pair(const GRing* r, Pairs* B) {
    int best = 0;
    bool by_sugar = r->order != ORDER_LEX;
    for (int k = 1; k < B->n; k++) {
        if (by_sugar && B->p[k].sugar != B->p[best].sugar) { if (B->p[k].sugar < B->p[best].sugar) best = k; continue; }
        if (gp_mono_cmp(r, B->p[k].lcm, B->p[best].lcm) < 0) best = k;
    }
    Pair p = B->p[best];
    B->p[best] = B->p[--B->n];
    return p;
}

// the S-polynomial of a pair of monic polynomials: (L/lt(i))·f_i − (L/lt(j))·f_j
static GPoly s_polynomial(const GRing* r, const GPoly* fi, const GPoly* fj, const int* lcm) {
    int mi[GB_MAX_VARS], mj[GB_MAX_VARS];
    for (int k = 0; k < r->nvars; k++) { mi[k] = lcm[k] - fi->t[0].e[k]; mj[k] = lcm[k] - fj->t[0].e[k]; }
    mpq_t one, minus;
    mpq_init(one); mpq_init(minus);
    mpq_set_si(one, 1, 1); mpq_set_si(minus, -1, 1);
    GPoly zero = gp_zero(), shifted = gp_combine(r, &zero, fi, minus, mi);   // m_i·f_i
    GPoly s = gp_combine(r, &shifted, fj, one, mj);                          // − m_j·f_j
    gp_free(&shifted);
    mpq_clear(one); mpq_clear(minus);
    return s;
}

// --- the result ---

// the interreduced basis: leading monomials minimal, every polynomial fully reduced by the others, sorted
static void interreduced(const GRing* r, State* s, GBasis* out) {
    int n = 0;
    GPoly* kept = malloc((size_t)(s->n ? s->n : 1) * sizeof(GPoly));
    for (int k = 0; k < s->n; k++) if (s->active[k]) kept[n++] = gp_copy(&s->polys[k]);
    for (int k = 0; k < n; k++) {                       // each one reduced by the others (its own slot empty meanwhile)
        GPoly f = kept[k];
        kept[k] = gp_zero();
        reduce(r, &f, kept, NULL, n, true);
        gp_monic(&f);
        kept[k] = f;
    }
    for (int a = 0; a < n; a++)                         // descending leading monomials
        for (int b = a + 1; b < n; b++)
            if (gp_mono_cmp(r, kept[b].t[0].e, kept[a].t[0].e) > 0) { GPoly t = kept[a]; kept[a] = kept[b]; kept[b] = t; }
    out->polys = kept;
    out->n = n;
}

static void free_state(State* s) {
    for (int k = 0; k < s->n; k++) gp_free(&s->polys[k]);
    free(s->polys); free(s->active);
}

bool groebner_basis(const GRing* r, const GPoly* inputs, int n, GBasis* out) {
    *out = (GBasis){ NULL, 0, NULL };
    State s = { NULL, NULL, 0, 0 };
    Pairs B = { NULL, 0, 0 };
    for (int k = 0; k < n; k++) {                       // each input reduced by those before, then added
        GPoly f = gp_copy(&inputs[k]);
        gp_monic(&f);
        f.sugar = f.n ? f.t[0].deg : 0;
        for (int i = 1; i < f.n; i++) if (f.t[i].deg > f.sugar) f.sugar = f.t[i].deg;
        reduce(r, &f, s.polys, s.active, s.n, false);
        gp_monic(&f);
        if (f.n == 0) { gp_free(&f); continue; }
        update(r, &s, add_poly(&s, f), &B);
    }
    long processed = 0;
    bool ok = true;
    while (B.n > 0 && ok) {
        if (++processed > MAX_PAIRS) { ok = false; out->reason = "more than 20,000 S-pairs"; break; }
        Pair p = take_pair(r, &B);
        GPoly h = s_polynomial(r, &s.polys[p.i], &s.polys[p.j], p.lcm);
        h.sugar = p.sugar;
        if (!reduce(r, &h, s.polys, s.active, s.n, true)) { gp_free(&h); ok = false; out->reason = "coefficients or terms past the budget"; break; }
        if (h.n == 0) { gp_free(&h); continue; }
        gp_monic(&h);
        update(r, &s, add_poly(&s, h), &B);
    }
    if (ok) interreduced(r, &s, out);
    free(B.p);
    free_state(&s);
    return ok;
}

void free_basis(GBasis* g) {
    for (int k = 0; k < g->n; k++) gp_free(&g->polys[k]);
    free(g->polys);
    *g = (GBasis){ NULL, 0, NULL };
}

// --- the certificate ---

static bool reduces_to_zero(const GRing* r, const GPoly* f, const GBasis* g) {
    GPoly h = gp_reduce(r, f, g->polys, g->n);
    bool zero = h.n == 0;
    gp_free(&h);
    return zero;
}

bool groebner_certified(const GRing* r, const GPoly* inputs, int n, const GBasis* g) {
    for (int k = 0; k < n; k++) if (!reduces_to_zero(r, &inputs[k], g)) return false;
    for (int i = 0; i < g->n; i++)                      // every S-pair, no criterion
        for (int j = i + 1; j < g->n; j++) {
            int l[GB_MAX_VARS];
            lcm_of(r, g->polys[i].t[0].e, g->polys[j].t[0].e, l);
            GPoly s = s_polynomial(r, &g->polys[i], &g->polys[j], l);
            bool zero = reduces_to_zero(r, &s, g);
            gp_free(&s);
            if (!zero) return false;
        }
    for (int i = 0; i < g->n; i++)                      // reduced: no term of one divisible by another's leading term
        for (int j = 0; j < g->n; j++)
            for (int t = 0; i != j && t < g->polys[i].n; t++)
                if (gp_divides(r, g->polys[j].t[0].e, g->polys[i].t[t].e)) return false;
    return true;
}
