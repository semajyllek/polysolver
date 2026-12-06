// Polynomials for Gröbner bases: rational coefficients (mpq) on exponent vectors of the ring's variables, kept in
// descending order of the ring's monomial order. Reductions are f − b·m·g against monic g.
#include "groebner.h"
#include <stdlib.h>
#include <string.h>

int gp_mono_cmp(const GRing* r, const int* a, const int* b) {
    int n = r->nvars;
    if (r->order != ORDER_LEX) {                        // total degree first
        int da = 0, db = 0;
        for (int i = 0; i < n; i++) { da += a[i]; db += b[i]; }
        if (da != db) return da > db ? 1 : -1;
    }
    if (r->order == ORDER_GREVLEX) {                    // the last variable that differs: the smaller exponent is larger
        for (int i = n - 1; i >= 0; i--) if (a[i] != b[i]) return a[i] < b[i] ? 1 : -1;
        return 0;
    }
    for (int i = 0; i < n; i++) if (a[i] != b[i]) return a[i] > b[i] ? 1 : -1;   // lex (and grlex's tie-break)
    return 0;
}

GPoly gp_zero(void) { return (GPoly){ NULL, 0, 0, 0 }; }

static void reserve(GPoly* f, int n) {
    if (n <= f->cap) return;
    f->cap = n > 2 * f->cap ? n : 2 * f->cap;
    f->t = realloc(f->t, (size_t)f->cap * sizeof(GTerm));
}

void gp_append(GPoly* f, const mpq_t c, const int* e, int nvars) {
    reserve(f, f->n + 1);
    GTerm* t = &f->t[f->n++];
    mpq_init(t->c);
    mpq_set(t->c, c);
    memset(t->e, 0, sizeof t->e);
    t->deg = 0;
    for (int i = 0; i < nvars; i++) { t->e[i] = e[i]; t->deg += e[i]; }
}

GPoly gp_copy(const GPoly* f) {
    GPoly g = gp_zero();
    reserve(&g, f->n);
    for (int i = 0; i < f->n; i++) {
        mpq_init(g.t[i].c);
        mpq_set(g.t[i].c, f->t[i].c);
        memcpy(g.t[i].e, f->t[i].e, sizeof g.t[i].e);
        g.t[i].deg = f->t[i].deg;
    }
    g.n = f->n;
    g.sugar = f->sugar;
    return g;
}

void gp_free(GPoly* f) {
    for (int i = 0; i < f->n; i++) mpq_clear(f->t[i].c);
    free(f->t);
    *f = gp_zero();
}

static const GRing* sort_ring;                          // qsort's comparator has no context argument

static int term_desc(const void* a, const void* b) {
    return gp_mono_cmp(sort_ring, ((const GTerm*)b)->e, ((const GTerm*)a)->e);
}

void gp_sort(const GRing* r, GPoly* f) {
    sort_ring = r;
    qsort(f->t, (size_t)f->n, sizeof(GTerm), term_desc);
    int kept = 0;
    for (int i = 0; i < f->n; i++) {                    // like terms combined, zeros dropped
        if (kept > 0 && gp_mono_cmp(r, f->t[kept - 1].e, f->t[i].e) == 0) {
            mpq_add(f->t[kept - 1].c, f->t[kept - 1].c, f->t[i].c);
            mpq_clear(f->t[i].c);
            if (mpq_sgn(f->t[kept - 1].c) == 0) { mpq_clear(f->t[kept - 1].c); kept--; }
            continue;
        }
        if (mpq_sgn(f->t[i].c) == 0) { mpq_clear(f->t[i].c); continue; }
        if (kept != i) f->t[kept] = f->t[i];
        kept++;
    }
    f->n = kept;
}

void gp_monic(GPoly* f) {
    if (f->n == 0 || mpq_cmp_ui(f->t[0].c, 1, 1) == 0) return;
    mpq_t lc;
    mpq_init(lc);
    mpq_set(lc, f->t[0].c);
    for (int i = 0; i < f->n; i++) mpq_div(f->t[i].c, f->t[i].c, lc);
    mpq_clear(lc);
}

void gp_primitive_integers(GPoly* f) {
    if (f->n == 0) return;
    mpz_t l, g;
    mpz_init_set_ui(l, 1);
    mpz_init_set_ui(g, 0);
    for (int i = 0; i < f->n; i++) mpz_lcm(l, l, mpq_denref(f->t[i].c));
    mpq_t scale;
    mpq_init(scale);
    mpq_set_z(scale, l);
    for (int i = 0; i < f->n; i++) { mpq_mul(f->t[i].c, f->t[i].c, scale); mpz_gcd(g, g, mpq_numref(f->t[i].c)); }
    if (mpq_sgn(f->t[0].c) < 0) mpz_neg(g, g);          // the leading coefficient made positive too
    mpq_set_z(scale, g);
    for (int i = 0; i < f->n; i++) mpq_div(f->t[i].c, f->t[i].c, scale);
    mpq_clear(scale);
    mpz_clear(l); mpz_clear(g);
}

// f − b·m·g, merging the two sorted lists (m multiplies g's monomials, which keeps them in order)
GPoly gp_combine(const GRing* r, const GPoly* f, const GPoly* g, const mpq_t b, const int* m) {
    GPoly out = gp_zero();
    reserve(&out, f->n + g->n);
    int i = 0, j = 0, n = r->nvars, shifted[GB_MAX_VARS];
    mpq_t c;
    mpq_init(c);
    while (i < f->n || j < g->n) {
        int cmp;
        if (j < g->n) for (int k = 0; k < n; k++) shifted[k] = g->t[j].e[k] + m[k];
        if (i >= f->n) cmp = -1;
        else if (j >= g->n) cmp = 1;
        else cmp = gp_mono_cmp(r, f->t[i].e, shifted);
        if (cmp > 0) { gp_append(&out, f->t[i].c, f->t[i].e, n); i++; continue; }
        mpq_mul(c, b, g->t[j].c);
        if (cmp < 0) { mpq_neg(c, c); gp_append(&out, c, shifted, n); j++; continue; }
        mpq_sub(c, f->t[i].c, c);
        if (mpq_sgn(c) != 0) gp_append(&out, c, shifted, n);
        i++; j++;
    }
    mpq_clear(c);
    return out;
}

bool gp_divides(const GRing* r, const int* a, const int* b) {
    for (int i = 0; i < r->nvars; i++) if (a[i] > b[i]) return false;
    return true;
}

long gp_coefficient_bits(const GPoly* f) {
    long bits = 0;
    for (int i = 0; i < f->n; i++) {
        long s = (long)(mpz_sizeinbase(mpq_numref(f->t[i].c), 2) + mpz_sizeinbase(mpq_denref(f->t[i].c), 2));
        if (s > bits) bits = s;
    }
    return bits;
}
