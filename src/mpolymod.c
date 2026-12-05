// The gcd of polynomials over Q in several letters by Brown's dense modular algorithm:
//   over Z: both made primitive with integer coefficients; γ = gcd of their leading coefficients (lex, x first). For
//     word-size primes p (a fixed list, those dividing a leading coefficient skipped), the gcd mod p is scaled to
//     leading coefficient γ mod p and combined by the Chinese remainder theorem. An image whose leading monomial is
//     higher is dropped (an unlucky prime); a lower one restarts. When the symmetric reconstruction stays the same
//     for two primes, its primitive part is checked by exact division of both inputs over Q: that is the certificate.
//   mod p (pgcd): the last variable v is evaluated at α = 1, 2, ...; with the contents in v removed and
//     γ_v = gcd of the leading coefficients (univariate in v), the images' gcds (recursively, monic) are scaled to
//     γ_v(α), checked by leading monomial as above, and interpolated by Newton until deg γ_v + min deg_v + 1 points;
//     the primitive part of the interpolant times the gcd of the contents is the gcd. One variable: zp_gcd.
// Any failure returns false and mv_gcd goes on to the pseudo-remainder sequence. Deterministic: fixed primes, fixed
// points.
#include "mpoly.h"
#include "poly_zp.h"
#include <gmp.h>
#include <stdlib.h>
#include <string.h>

enum { MAX_VARS = 24, MAX_PRIMES = 40, MAX_DEGREE = 400 };
// dense interpolation evaluates about Π (min deg + 1) points over the letters but the first: sparse inputs of high
// degree in many letters (81 terms of degree 16 in 6 letters: 47 s against the PRS's 0.13 s) are left to the PRS.
// The limits come from the slow gcds of Rubi's timeouts: below them the modular gcd won every time (7 s to 0.05 s)
// Between EASY_POINTS and MAX_POINTS it runs only when the main letter's degree (the PRS's steps) is at least
// STEEP_DEGREE: 44,000 points at degree 10 cost 0.9 s a call where the PRS took milliseconds
enum { EASY_POINTS = 20000, MAX_POINTS = 60000, STEEP_DEGREE = 20, MAX_LETTERS = 6 };
// FEW_POINTS: below MODULAR_DEGREE the PRS's integers can still swell (degree 8 in x over a, b, z: minutes, as FFT-size
// coefficients in the nested contents) while a dense image count this small costs milliseconds
enum { FEW_POINTS = 1000 };

static const char ORDER[] = "xabcdfghjklmnopqrstuvwyz";   // mpoly's lex order

// --- sparse polynomials over F_p in k variables, terms in lex order (variable 0 first) ---

typedef struct {
    unsigned long c;
    int e[MAX_VARS];
} ModTerm;

typedef struct {
    ModTerm* t;
    int n, k;
} Sparse;

static void sp_free(Sparse* a) { free(a->t); a->t = NULL; a->n = 0; }

static int k_cmp(const int* x, const int* y, int k) {
    for (int i = 0; i < k; i++) if (x[i] != y[i]) return x[i] > y[i] ? 1 : -1;
    return 0;
}

static int sort_k;                                       // the variable count the comparator sees
static int term_desc(const void* x, const void* y) { return k_cmp(((const ModTerm*)y)->e, ((const ModTerm*)x)->e, sort_k); }

// sorted, like terms added mod p, zeros dropped
static void sp_normalize(Sparse* a, unsigned long p) {
    sort_k = a->k;
    qsort(a->t, (size_t)a->n, sizeof(ModTerm), term_desc);
    int m = 0;
    for (int i = 0; i < a->n; i++) {
        if (m > 0 && k_cmp(a->t[m - 1].e, a->t[i].e, a->k) == 0) a->t[m - 1].c = (a->t[m - 1].c + a->t[i].c) % p;
        else a->t[m++] = a->t[i];
    }
    int z = 0;
    for (int i = 0; i < m; i++) if (a->t[i].c) a->t[z++] = a->t[i];
    a->n = z;
}

static unsigned long mulmod(unsigned long x, unsigned long y, unsigned long p) { return x * y % p; }

static unsigned long powmod(unsigned long x, int e, unsigned long p) {
    unsigned long r = 1;
    for (; e > 0; e >>= 1, x = mulmod(x, x, p)) if (e & 1) r = mulmod(r, x, p);
    return r;
}

// a at v = α (the last variable): k − 1 variables
static Sparse sp_eval_last(const Sparse* a, unsigned long alpha, unsigned long p) {
    Sparse out = { malloc((size_t)(a->n > 0 ? a->n : 1) * sizeof(ModTerm)), a->n, a->k - 1 };
    for (int i = 0; i < a->n; i++) {
        out.t[i] = a->t[i];
        out.t[i].c = mulmod(a->t[i].c, powmod(alpha, a->t[i].e[a->k - 1], p), p);
        out.t[i].e[a->k - 1] = 0;
    }
    sp_normalize(&out, p);
    return out;
}

static bool sp_is_constant(const Sparse* a) {
    if (a->n != 1) return false;
    for (int i = 0; i < a->k; i++) if (a->t[0].e[i]) return false;
    return true;
}

// --- grouped: monomials in the first k − 1 variables with coefficients univariate in the last ---

typedef struct {
    int e[MAX_VARS];
    ZpPoly c;
} Coef;

typedef struct {
    Coef* m;
    int n, k;                   // k: the variables of the monomials (the sparse polynomial's k − 1)
} Grouped;

static void gr_free(Grouped* g) { for (int i = 0; i < g->n; i++) zp_free(&g->m[i].c); free(g->m); g->m = NULL; g->n = 0; }

// a grouped (a sorted: equal monomials in the first k − 1 variables are adjacent)
static Grouped group(const Sparse* a) {
    Grouped g = { malloc((size_t)(a->n > 0 ? a->n : 1) * sizeof(Coef)), 0, a->k - 1 };
    for (int i = 0; i < a->n; ) {
        int j = i, top = 0;
        while (j < a->n && k_cmp(a->t[j].e, a->t[i].e, g.k) == 0) { if (a->t[j].e[g.k] > top) top = a->t[j].e[g.k]; j++; }
        Coef c;
        memcpy(c.e, a->t[i].e, sizeof c.e);
        c.e[g.k] = 0;
        c.c = zp_alloc(top);
        for (int q = i; q < j; q++) c.c.c[a->t[q].e[g.k]] = a->t[q].c;
        zp_trim(&c.c);
        g.m[g.n++] = c;
        i = j;
    }
    return g;
}

static Sparse ungroup(const Grouped* g, unsigned long p) {
    int total = 0;
    for (int i = 0; i < g->n; i++) total += g->m[i].c.deg + 1;
    Sparse out = { malloc((size_t)(total > 0 ? total : 1) * sizeof(ModTerm)), 0, g->k + 1 };
    for (int i = 0; i < g->n; i++)
        for (int d = 0; d <= g->m[i].c.deg; d++) {
            if (!g->m[i].c.c[d]) continue;
            ModTerm t;
            memcpy(t.e, g->m[i].e, sizeof t.e);
            t.e[g->k] = d;
            t.c = g->m[i].c.c[d];
            out.t[out.n++] = t;
        }
    sp_normalize(&out, p);
    return out;
}

// the gcd of the coefficients (monic), and each divided by it
static ZpPoly content_out(Grouped* g, const ZpField* F) {
    ZpPoly c = zp_copy(&g->m[0].c);
    zp_make_monic(&c, F);
    for (int i = 1; i < g->n && c.deg > 0; i++) { ZpPoly h = zp_gcd(&c, &g->m[i].c, F); zp_free(&c); c = h; }
    for (int i = 0; i < g->n; i++) { ZpPoly q = zp_quo(&g->m[i].c, &c, F); zp_free(&g->m[i].c); g->m[i].c = q; }
    return c;
}

static unsigned long zp_at(const ZpPoly* a, unsigned long x, unsigned long p) {
    unsigned long r = 0;
    for (int d = a->deg; d >= 0; d--) r = (mulmod(r, x, p) + a->c[d]) % p;
    return r;
}

static int max_degree(const Grouped* g) {
    int d = 0;
    for (int i = 0; i < g->n; i++) if (g->m[i].c.deg > d) d = g->m[i].c.deg;
    return d;
}

// --- Newton interpolation in v of the images ---

typedef struct {
    Grouped h;                  // the interpolant
    ZpPoly m;                   // Π (v − α_i)
    int points;
    int lead[MAX_VARS];         // the images' leading monomial
    bool started;
} Interp;

static void interp_reset(Interp* s, int k) {
    gr_free(&s->h); zp_free(&s->m);
    s->h = (Grouped){ malloc(sizeof(Coef)), 0, k };
    s->m = zp_alloc(0); s->m.c[0] = 1;
    s->points = 0;
    s->started = false;
}

// the index of the monomial e in h, adding a zero coefficient when absent
static int coef_index(Grouped* h, const int* e) {
    for (int i = 0; i < h->n; i++) if (k_cmp(h->m[i].e, e, h->k) == 0) return i;
    h->m = realloc(h->m, (size_t)(h->n + 1) * sizeof(Coef));
    Coef c;
    memset(c.e, 0, sizeof c.e);
    memcpy(c.e, e, (size_t)h->k * sizeof(int));
    c.c = zp_alloc(0);
    zp_trim(&c.c);
    h->m[h->n] = c;
    return h->n++;
}

// h ← h + (g − h(α))·m/m(α) at every monomial of h or g (g an image with k variables, scaled)
static void interp_add(Interp* s, const Sparse* g, unsigned long alpha, const ZpField* F) {
    unsigned long p = F->p, inv = zp_inv(zp_at(&s->m, alpha, p), F);
    for (int i = 0; i < g->n; i++) coef_index(&s->h, g->t[i].e);
    for (int i = 0; i < s->h.n; i++) {
        unsigned long target = 0;
        for (int j = 0; j < g->n; j++) if (k_cmp(g->t[j].e, s->h.m[i].e, s->h.k) == 0) { target = g->t[j].c; break; }
        unsigned long diff = (target + p - zp_at(&s->h.m[i].c, alpha, p)) % p, scale = mulmod(diff, inv, p);
        if (!scale) continue;
        ZpPoly step = zp_copy(&s->m);
        for (int d = 0; d <= step.deg; d++) step.c[d] = mulmod(step.c[d], scale, p);
        ZpPoly sum = zp_add(&s->h.m[i].c, &step, F);
        zp_free(&step); zp_free(&s->h.m[i].c);
        s->h.m[i].c = sum;
    }
    ZpPoly lin = zp_alloc(1);
    lin.c[0] = (p - alpha % p) % p; lin.c[1] = 1;
    ZpPoly m2 = zp_mul(&s->m, &lin, F);
    zp_free(&lin); zp_free(&s->m);
    s->m = m2;
    s->points++;
}

// --- the gcd mod p ---

static bool pgcd(const Sparse* a, const Sparse* b, const ZpField* F, Sparse* out);

// one variable: the dense gcd
static Sparse univariate_gcd(const Sparse* a, const Sparse* b, const ZpField* F) {
    Grouped ga = group(a), gb = group(b);            // k − 1 = 0 monomial variables: one coefficient each
    ZpPoly g = zp_gcd(&ga.m[0].c, &gb.m[0].c, F);
    Grouped gg = { malloc(sizeof(Coef)), 1, 0 };
    memset(gg.m[0].e, 0, sizeof gg.m[0].e);
    gg.m[0].c = g;
    Sparse out = ungroup(&gg, F->p);
    gr_free(&ga); gr_free(&gb); gr_free(&gg);
    return out;
}

// a (k variables) scaled by s
static void sp_scale(Sparse* a, unsigned long s, unsigned long p) { for (int i = 0; i < a->n; i++) a->t[i].c = mulmod(a->t[i].c, s, p); }

// the result c·pp(h), monic
static Sparse finished(Interp* s, const ZpPoly* c, const ZpField* F) {
    ZpPoly content = content_out(&s->h, F);
    zp_free(&content);
    for (int i = 0; i < s->h.n; i++) { ZpPoly t = zp_mul(&s->h.m[i].c, c, F); zp_free(&s->h.m[i].c); s->h.m[i].c = t; }
    Sparse out = ungroup(&s->h, F->p);
    if (out.n) sp_scale(&out, zp_inv(out.t[0].c, F), F->p);
    return out;
}

// the images at α = 1, 2, ... interpolated; false when no gcd is found within the points available
static bool interpolated(Grouped* ga, Grouped* gb, const ZpField* F, Sparse* out) {
    unsigned long p = F->p;
    ZpPoly ca = content_out(ga, F), cb = content_out(gb, F), c = zp_gcd(&ca, &cb, F);
    ZpPoly gamma = zp_gcd(&ga->m[0].c, &gb->m[0].c, F);
    int bound = gamma.deg + (max_degree(ga) < max_degree(gb) ? max_degree(ga) : max_degree(gb)) + 1;
    Sparse a = ungroup(ga, p), b = ungroup(gb, p);
    Interp s = { { NULL, 0, ga->k }, { NULL, -1 }, 0, { 0 }, false };
    interp_reset(&s, ga->k);
    bool ok = false, done = false;
    for (unsigned long alpha = 1; !done && alpha < p && alpha < 4UL * (unsigned long)bound + 64; alpha++) {
        if (!zp_at(&ga->m[0].c, alpha, p) || !zp_at(&gb->m[0].c, alpha, p)) continue;
        Sparse ea = sp_eval_last(&a, alpha, p), eb = sp_eval_last(&b, alpha, p), g;
        bool found = pgcd(&ea, &eb, F, &g);
        sp_free(&ea); sp_free(&eb);
        if (!found) break;
        if (sp_is_constant(&g)) {                     // coprime images: the gcd is the content's
            sp_free(&g);
            interp_reset(&s, ga->k);
            Coef one = { { 0 }, zp_alloc(0) };
            one.c.c[0] = 1;
            s.h.m[0] = one; s.h.n = 1;
            ok = done = true;
            break;
        }
        int cmp = s.started ? k_cmp(g.t[0].e, s.lead, ga->k) : -1;
        if (cmp < 0) { interp_reset(&s, ga->k); memcpy(s.lead, g.t[0].e, sizeof s.lead); s.started = true; }
        if (cmp > 0) { sp_free(&g); continue; }       // an unlucky point
        sp_scale(&g, zp_at(&gamma, alpha, p), p);
        interp_add(&s, &g, alpha, F);
        sp_free(&g);
        if (s.points >= bound) ok = done = true;
    }
    if (ok) *out = finished(&s, &c, F);
    gr_free(&s.h); zp_free(&s.m);
    sp_free(&a); sp_free(&b);
    zp_free(&ca); zp_free(&cb); zp_free(&c); zp_free(&gamma);
    return ok;
}

// the monic gcd of a and b mod p (both nonzero, k variables)
static bool pgcd(const Sparse* a, const Sparse* b, const ZpField* F, Sparse* out) {
    if (a->k == 1) { *out = univariate_gcd(a, b, F); return true; }
    Grouped ga = group(a), gb = group(b);
    if (max_degree(&ga) > MAX_DEGREE || max_degree(&gb) > MAX_DEGREE) { gr_free(&ga); gr_free(&gb); return false; }
    bool ok = interpolated(&ga, &gb, F, out);
    gr_free(&ga); gr_free(&gb);
    return ok;
}

// --- over Z ---

// the letters of a and b in lex order, into vars; their count
static int letters_of(const MPoly* a, const MPoly* b, char* vars) {
    int k = 0;
    for (const char* l = ORDER; *l; l++) {
        bool used = false;
        for (int i = 0; i < a->n && !used; i++) used = a->t[i].e[*l - 'a'] > 0;
        for (int i = 0; i < b->n && !used; i++) used = b->t[i].e[*l - 'a'] > 0;
        if (used) vars[k++] = *l;
    }
    return k;
}

// a (integer coefficients) mod p over the variables
static Sparse to_sparse(const MPoly* a, const char* vars, int k, unsigned long p) {
    Sparse s = { malloc((size_t)(a->n > 0 ? a->n : 1) * sizeof(ModTerm)), a->n, k };
    for (int i = 0; i < a->n; i++) {
        memset(s.t[i].e, 0, sizeof s.t[i].e);
        for (int v = 0; v < k; v++) s.t[i].e[v] = a->t[i].e[vars[v] - 'a'];
        s.t[i].c = mpz_fdiv_ui(mpq_numref(a->t[i].c.val), p);
    }
    sp_normalize(&s, p);
    return s;
}

// the combined images: integer coefficients modulo `modulus` at monomials over the variables
typedef struct {
    ModTerm* t;                    // exponents only (c unused)
    mpz_t* c;
    int n;
    mpz_t modulus;
} Crt;

static void crt_clear(Crt* r) { for (int i = 0; i < r->n; i++) mpz_clear(r->c[i]); free(r->c); free(r->t); r->t = NULL; r->c = NULL; r->n = 0; }

static void crt_start(Crt* r, const Sparse* g, unsigned long p) {
    crt_clear(r);
    r->t = malloc((size_t)(g->n > 0 ? g->n : 1) * sizeof(ModTerm));
    r->c = malloc((size_t)(g->n > 0 ? g->n : 1) * sizeof(mpz_t));
    for (int i = 0; i < g->n; i++) { r->t[i] = g->t[i]; mpz_init_set_ui(r->c[i], g->t[i].c); }
    r->n = g->n;
    mpz_set_ui(r->modulus, p);
}

// x ≡ x mod M and ≡ v mod p: x + M·((v − x)·M⁻¹ mod p)
static void crt_one(mpz_t x, const mpz_t m, unsigned long v, unsigned long p, unsigned long m_inv) {
    unsigned long xm = mpz_fdiv_ui(x, p), t = mulmod((v + p - xm) % p, m_inv, p);
    mpz_addmul_ui(x, m, t);
}

// the image g mod p joined (both on the same monomials, a missing one 0); false when the supports differ
static bool crt_join(Crt* r, const Sparse* g, unsigned long p, int k) {
    if (g->n != r->n) return false;
    for (int i = 0; i < g->n; i++) if (k_cmp(g->t[i].e, r->t[i].e, k) != 0) return false;
    unsigned long m_inv;
    { mpz_t inv, pz; mpz_inits(inv, pz, NULL); mpz_set_ui(pz, p); mpz_invert(inv, r->modulus, pz); m_inv = mpz_get_ui(inv); mpz_clears(inv, pz, NULL); }
    for (int i = 0; i < g->n; i++) crt_one(r->c[i], r->modulus, g->t[i].c, p, m_inv);
    mpz_mul_ui(r->modulus, r->modulus, p);
    return true;
}

// the symmetric reconstruction as an MPoly over the variables
static MPoly crt_poly(const Crt* r, const char* vars, int k) {
    MTerm* t = malloc((size_t)(r->n > 0 ? r->n : 1) * sizeof(MTerm));
    mpz_t half, v;
    mpz_inits(half, v, NULL);
    mpz_fdiv_q_2exp(half, r->modulus, 1);
    for (int i = 0; i < r->n; i++) {
        memset(t[i].e, 0, sizeof t[i].e);
        for (int q = 0; q < k; q++) t[i].e[vars[q] - 'a'] = r->t[i].e[q];
        mpz_mod(v, r->c[i], r->modulus);
        if (mpz_cmp(v, half) > 0) mpz_sub(v, v, r->modulus);
        rat_init(&t[i].c);
        mpq_set_z(t[i].c.val, v);
    }
    mpz_clears(half, v, NULL);
    MPoly out = mv_zero();
    for (int i = 0; i < r->n; i++) {                   // summed term by term (the order may differ from mpoly's)
        MPoly one = { malloc(sizeof(MTerm)), 1 }, s;
        one.t[0] = t[i];
        s = mv_add(&out, &one, 1);
        mv_free(&one); mv_free(&out);
        out = s;
    }
    free(t);
    return out;
}

// the next prime below p (odd p)
static unsigned long prime_below(unsigned long p) {
    mpz_t z;
    mpz_init_set_ui(z, p);
    do mpz_sub_ui(z, z, 2); while (!mpz_probab_prime_p(z, 25));
    unsigned long q = mpz_get_ui(z);
    mpz_clear(z);
    return q;
}

// the primitive part of c (integer, positive leading coefficient) when it divides a and b over Q
static bool certified(const MPoly* c, const MPoly* a, const MPoly* b, MPoly* out) {
    Rational unit;
    rat_init(&unit);
    MPoly g = mv_primitive(c, &unit), q;
    rat_clear(&unit);
    if (mv_is_zero(&g)) return false;
    bool ok = mv_divexact(a, &g, &q);
    if (ok) { mv_free(&q); ok = mv_divexact(b, &g, &q); if (ok) mv_free(&q); }
    if (ok) *out = g; else mv_free(&g);
    return ok;
}

// whether the dense interpolation's points, Π over the letters but the first of (min deg + 1), stay within the limits
static bool dense_enough(const MPoly* a, const MPoly* b, const char* vars, int k) {
    long points = 1;
    for (int v = 1; v < k && points <= MAX_POINTS; v++) {
        int da = mv_degree(a, vars[v]), db = mv_degree(b, vars[v]);
        points *= (da < db ? da : db) + 1;
    }
    int da = mv_degree(a, vars[0]), db = mv_degree(b, vars[0]), low = da < db ? da : db;
    return k <= MAX_LETTERS && (points <= EASY_POINTS || (points <= MAX_POINTS && low >= STEEP_DEGREE));
}

bool mv_modular_cheap(const MPoly* a, const MPoly* b) {
    char vars[MAX_VARS];
    int k = letters_of(a, b, vars);
    long points = 1;
    for (int v = 1; v < k && points <= FEW_POINTS; v++) {
        int da = mv_degree(a, vars[v]), db = mv_degree(b, vars[v]);
        points *= (da < db ? da : db) + 1;
    }
    return k >= 1 && k <= MAX_LETTERS && points <= FEW_POINTS;
}

bool mv_modular_gcd(const MPoly* a0, const MPoly* b0, MPoly* out) {
    char vars[MAX_VARS];
    int k = letters_of(a0, b0, vars);
    if (k < 1 || !dense_enough(a0, b0, vars, k)) return false;
    Rational ua, ub;
    rat_init(&ua); rat_init(&ub);
    MPoly a = mv_primitive(a0, &ua), b = mv_primitive(b0, &ub);
    rat_clear(&ua); rat_clear(&ub);
    mpz_t gamma;
    mpz_init(gamma);
    mpz_gcd(gamma, mpq_numref(a.t[0].c.val), mpq_numref(b.t[0].c.val));
    Crt r;
    r.t = NULL; r.c = NULL; r.n = 0;
    mpz_init(r.modulus);
    MPoly last = mv_zero();
    bool ok = false, have_last = false;
    unsigned long p = 2147483647UL;
    for (int round = 0; round < MAX_PRIMES && !ok; round++, p = prime_below(p)) {
        if (!mpz_fdiv_ui(mpq_numref(a.t[0].c.val), p) || !mpz_fdiv_ui(mpq_numref(b.t[0].c.val), p)) continue;
        ZpField F = { p };
        Sparse ap = to_sparse(&a, vars, k, p), bp = to_sparse(&b, vars, k, p), g;
        bool found = ap.n && bp.n && pgcd(&ap, &bp, &F, &g);
        sp_free(&ap); sp_free(&bp);
        if (!found) break;
        if (sp_is_constant(&g)) { sp_free(&g); *out = mv_const_si(1); ok = true; break; }
        sp_scale(&g, mpz_fdiv_ui(gamma, p), p);
        int cmp = r.n ? k_cmp(g.t[0].e, r.t[0].e, k) : -1;
        if (cmp > 0) { sp_free(&g); continue; }        // an unlucky prime
        if (cmp < 0 || !crt_join(&r, &g, p, k)) { crt_start(&r, &g, p); if (have_last) { mv_free(&last); have_last = false; } }
        sp_free(&g);
        MPoly now = crt_poly(&r, vars, k);
        bool stable = have_last && mv_eq(&now, &last);
        if (have_last) mv_free(&last);
        last = now;
        have_last = true;
        if (stable) ok = certified(&now, &a, &b, out);
    }
    if (have_last) mv_free(&last);
    crt_clear(&r); mpz_clear(r.modulus); mpz_clear(gamma);
    mv_free(&a); mv_free(&b);
    return ok;
}
