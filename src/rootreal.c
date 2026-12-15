// Real forms of RootSum(q(t), t -> t·ln(S(t, x))) for an even quartic q = c4·t⁴ + c2·t² + c0: the roots
// are ±τ with z = τ² in Q(sqrt(D)), D = c2² - 4·c4·c0, and S(±τ) = E ± τ·O with E = s0 + s2·z,
// O = s1 + s3·z (S = Σ t^i·s_i). A real pair (z > 0) gives √z·ln|(E + √z·O)/(E - √z·O)|, an imaginary
// one (z = -w < 0) -2√w·atan(√w·O/E), and complex z (D < 0, τ = a + ib) the four roots together
// a·ln(|N|²/|M|²) - 2b·(atan(N_i/N_r) - atan(M_i/M_r)), N = E + τ·O, M = E - τ·O.
#include "rootreal.h"
#include "qsurd.h"
#include "algsqrt.h"
#include <math.h>
#include <stdlib.h>

// --- constants: Σ r_i·sqrt(m_i) (at most four terms, m_i square-free, 1 for none), or one term times
// sqrt(P + Q·sqrt(n)) for integers P, Q when that root does not denest ---

#define CONST_TERMS 4
#define SQUARE_SEARCH 10000UL   // square factors s² taken out of a nested root for s up to this

typedef struct {
    int n;
    Rational r[CONST_TERMS];
    long m[CONST_TERMS];
    bool nested;
    QSurd in;
} Const;

static void const_free(Const* k) {
    for (int i = 0; i < CONST_TERMS; i++) rat_clear(&k->r[i]);
    qs_clear(&k->in);
}

static long gcd_l(long a, long b) { return b ? gcd_l(b, a % b) : a; }

static Const const_zero(void) {
    Const k = { .n = 0, .m = { 1, 1, 1, 1 } };
    for (int i = 0; i < CONST_TERMS; i++) rat_init(&k.r[i]);
    qs_init(&k.in);
    return k;
}

// += r·sqrt(m) (r taken by value)
static void const_add_term(Const* k, const Rational* r, long m) {
    for (int i = 0; i < k->n; i++)
        if (k->m[i] == m) { rat_add(&k->r[i], &k->r[i], r); return; }
    rat_set(&k->r[k->n], r);
    k->m[k->n++] = m;
}

// sqrt(r) for a rational r >= 0: c·sqrt(m)
static Const const_sqrt_rational(const Rational* r) {
    Const k = const_zero();
    Rational c;
    rat_init(&c);
    mpz_t m;
    mpz_init(m);
    rat_sqrt_split(r, &c, m);
    const_add_term(&k, &c, mpz_get_si(m));
    mpz_clear(m);
    rat_clear(&c);
    return k;
}

// p + q·sqrt(m) as a constant
static Const const_surd(const QSurd* a) {
    Const k = const_zero();
    if (!rat_is_zero(&a->p)) const_add_term(&k, &a->p, 1);
    if (!rat_is_zero(&a->q)) const_add_term(&k, &a->q, a->m);
    return k;
}

// sqrt(g) for g = p + q·sqrt(m) > 0: sqrt((p + n)/2) ± sqrt((p - n)/2) when p² - q²·m = n², else
// sqrt(P + Q·sqrt(m))/d with d² clearing the denominators
static Const const_sqrt(const QSurd* g) {
    if (rat_is_zero(&g->q)) return const_sqrt_rational(&g->p);
    Rational N, t, n, x, y, half;
    rat_init(&N); rat_init(&t); rat_init(&n); rat_init(&x); rat_init(&y); rat_init(&half);
    mpq_set_ui(half.val, 1, 2);
    Rational mr = rat_from_int(g->m);
    rat_mul(&N, &g->p, &g->p);
    rat_mul(&t, &g->q, &g->q);
    rat_mul(&t, &t, &mr);
    rat_sub(&N, &N, &t);
    Const k;
    if (mpq_sgn(N.val) >= 0 && mpz_perfect_square_p(mpq_numref(N.val)) && mpz_perfect_square_p(mpq_denref(N.val))) {
        mpz_sqrt(mpq_numref(n.val), mpq_numref(N.val));
        mpz_sqrt(mpq_denref(n.val), mpq_denref(N.val));
        mpq_canonicalize(n.val);
        rat_add(&x, &g->p, &n); rat_mul(&x, &x, &half);
        rat_sub(&y, &g->p, &n); rat_mul(&y, &y, &half);
        k = const_sqrt_rational(&x);
        Const ky = const_sqrt_rational(&y);
        if (rat_is_negative(&g->q)) rat_neg(&ky.r[0], &ky.r[0]);
        if (!rat_is_zero(&y)) const_add_term(&k, &ky.r[0], ky.m[0]);
        const_free(&ky);
    } else {                                                   // sqrt(g) = sqrt(d²·g)/d
        k = const_zero();
        mpz_t d;
        mpz_init(d);
        mpz_lcm(d, mpq_denref(g->p.val), mpq_denref(g->q.val));
        Rational d2, id;
        rat_init(&d2); rat_init(&id);
        mpq_set_z(d2.val, d);
        rat_mul(&d2, &d2, &d2);
        Const sd = const_sqrt_rational(&d2);                   // d itself
        rat_set_si(&id, 1, 1);
        rat_div(&id, &id, &sd.r[0]);
        const_add_term(&k, &id, 1);
        k.nested = true;
        rat_mul(&k.in.p, &g->p, &d2); rat_mul(&k.in.q, &g->q, &d2); k.in.m = g->m;
        mpz_t c, s2;                                           // sqrt(s²·(P' + Q'·sqrt(n))) = s·sqrt(P' + Q'·sqrt(n))
        mpz_inits(c, s2, NULL);
        mpz_gcd(c, mpq_numref(k.in.p.val), mpq_numref(k.in.q.val));
        for (unsigned long f = 2; f <= SQUARE_SEARCH && mpz_cmp_ui(c, f * f) >= 0; f++)   // small squares only
            while (mpz_divisible_ui_p(c, f * f)) {
                mpz_divexact_ui(c, c, f * f);
                Rational ff = rat_from_int((long)(f * f)), fr = rat_from_int((long)f);
                rat_div(&k.in.p, &k.in.p, &ff); rat_div(&k.in.q, &k.in.q, &ff);
                rat_mul(&k.r[0], &k.r[0], &fr);
                rat_clear(&ff); rat_clear(&fr);
            }
        mpz_clears(c, s2, NULL);
        const_free(&sd);
        rat_clear(&d2); rat_clear(&id);
        mpz_clear(d);
    }
    rat_clear(&N); rat_clear(&t); rat_clear(&n); rat_clear(&x); rat_clear(&y); rat_clear(&half); rat_clear(&mr);
    return k;
}

// a·b, at most one of them nested
static Const const_mul(const Const* a, const Const* b) {
    Const k = const_zero();
    for (int i = 0; i < a->n; i++)
        for (int j = 0; j < b->n; j++) {
            long g = gcd_l(a->m[i], b->m[j]), m1 = a->m[i] / g, m2 = b->m[j] / g;   // square-free: sqrt(m1·m2·g²)
            Rational r, gr;
            rat_init(&r);
            gr = rat_from_int(g);
            rat_mul(&r, &a->r[i], &b->r[j]);
            rat_mul(&r, &r, &gr);
            const_add_term(&k, &r, m1 * m2);
            rat_clear(&r); rat_clear(&gr);
        }
    const Const* nest = a->nested ? a : b->nested ? b : NULL;
    if (nest) { k.nested = true; qs_set(&k.in, &nest->in); }
    return k;
}

// a rational multiple
static Const const_scaled(const Const* a, long c) {
    Const q = const_zero();
    Rational r = rat_from_int(c);
    const_add_term(&q, &r, 1);
    Const k = const_mul(a, &q);
    const_free(&q);
    rat_clear(&r);
    return k;
}

// e as a rational constant
static bool rational_of(const Expr* e, Rational* c) {
    Expr* f = canonicalize((Expr*)e);
    bool ok = f && f->type == EXPR_POLY && polynomial_degree(f->poly) <= 0;
    if (ok) poly_coeff(c, f->poly, 0);
    free_expr(f);
    return ok;
}

// r·e with r rational folded into e when e is a polynomial or rational function
static Expr* rat_times(const Rational* r, const Expr* e) {
    Expr* c = canonicalize((Expr*)e);
    if (c && (c->type == EXPR_POLY || c->type == EXPR_RATIONAL_FN)) {
        Expr* m = create_mul(create_const_rat(r), c);          // takes c
        Expr* f = canonicalize(m);
        free_expr(m);
        if (f) return f;
        c = NULL;
    }
    free_expr(c);
    return rat_is_one(r) ? expr_copy(e) : create_mul(create_const_rat(r), expr_copy(e));
}

static Expr* const_expr(const Const* k);

// k·e; NULL when it is 0. A rational e multiplies in exactly; a one-term k scales e (r into a
// polynomial, the radicals as factors in front); a k of several terms stays one factor
static Expr* const_times(const Const* k, const Expr* e) {
    Rational c;
    rat_init(&c);
    bool rat = rational_of(e, &c);
    Expr* out = NULL;
    if (rat && !rat_is_zero(&c)) {
        Const q = const_zero();
        const_add_term(&q, &c, 1);
        Const kc = const_mul(k, &q);
        out = const_expr(&kc);
        const_free(&q); const_free(&kc);
    } else if (!rat && k->n == 1 && !rat_is_zero(&k->r[0])) {
        Expr* rad = k->m[0] != 1 ? create_sqrt(create_const(k->m[0])) : NULL;
        if (k->nested) rad = rad ? create_mul(rad, create_sqrt(qs_expr(&k->in))) : create_sqrt(qs_expr(&k->in));
        Expr* f = canonicalize((Expr*)e);
        bool poly = f && (f->type == EXPR_POLY || f->type == EXPR_RATIONAL_FN);
        free_expr(f);
        if (poly || !rad) { Expr* t = rat_times(&k->r[0], e); out = rad ? create_mul(rad, t) : t; }
        else {                                                 // 1/56 * sqrt(...) * ln(...)
            Expr* t = create_mul(rad, expr_copy(e));
            out = rat_is_one(&k->r[0]) ? t : create_mul(create_const_rat(&k->r[0]), t);
        }
    } else if (!rat && k->n > 1) out = create_mul(const_expr(k), expr_copy(e));
    rat_clear(&c);
    return out;
}

// the constant itself: Σ r_i·sqrt(m_i), times its nested root
static Expr* const_expr(const Const* k) {
    Expr* sum = NULL;
    for (int i = 0; i < k->n; i++) {
        if (rat_is_zero(&k->r[i])) continue;
        Expr* t = k->m[i] == 1 ? create_const_rat(&k->r[i])
                : rat_is_one(&k->r[i]) ? create_sqrt(create_const(k->m[i])) : create_mul(create_const_rat(&k->r[i]), create_sqrt(create_const(k->m[i])));
        sum = sum ? create_add(sum, t) : t;
    }
    if (!sum) return create_const(0);
    return k->nested ? create_mul(sum, create_sqrt(qs_expr(&k->in))) : sum;
}

// k·e, e taken
static Expr* const_times_take(const Const* k, Expr* e) {
    Expr* r = const_times(k, e);
    free_expr(e);
    return r ? r : create_const(0);
}


// --- the expression algebra: rational combinations folded exactly, constants kept as factors ---

// e with rational coefficients, folded to a polynomial or rational function when it is one (takes e)
static Expr* fold(Expr* e) {
    Expr* c = canonicalize(e);
    const char* why = NULL;
    if (!c && expr_has_sqrt(e)) c = simplify_sqrt(e, &why);   // over Q(x)(y): a + b·y
    if (!c) return e;
    free_expr(e);
    return c;
}

static Expr* zero(void) { return create_const(0); }
static Expr* part(const Expr* e) { return e ? expr_copy(e) : zero(); }

// a + k·b, k rational (folded)
static Expr* lin(const Expr* a, const Rational* k, const Expr* b) {
    return fold(create_add(part(a), create_mul(create_const_rat(k), part(b))));
}

// a·b and a² + k·b² (folded)
static Expr* mul2(const Expr* a, const Expr* b) { return fold(create_mul(part(a), part(b))); }
static Expr* sq_plus(const Expr* a, const Rational* k, const Expr* b) {
    return fold(create_add(mul2(a, a), create_mul(create_const_rat(k), mul2(b, b))));
}


// --- the cases ---

// the parts of S: s[i] for t^i (NULL for 0), and the quartic's coefficients
typedef struct {
    Expr* s[4];
    Rational c4, c2, c0;
} Quartic;

// X0 + sqrt(m)·X1 for X = s_e + z·s_o, z = p + q·sqrt(m): (s_e + p·s_o) + sqrt(m)·(q·s_o)
static Expr* in_field(const Expr* se, const Expr* so, const QSurd* z) {
    Expr* x0 = lin(se, &z->p, so);
    if (rat_is_zero(&z->q) || !so) return x0;
    Const k = const_zero();
    const_add_term(&k, &z->q, z->m);
    Expr* x1 = const_times(&k, so);
    const_free(&k);
    if (!x1) return x0;
    return create_add(x0, x1);
}

// atan(num/(A + c·B)) for a constant c = r·sqrt(n) (one term, n > 1) and rational A, B: written
// atan(num·(A - c·B)/(A² - r²·n·B²)), the same value with a rational denominator, whose real roots the
// definite integrals isolate for the jumps; atan(num/A) when B is 0 (num taken)
static Expr* atan_over(Expr* num, const Expr* A, const Const* c, const Expr* B) {
    Expr* cB = B ? const_times(c, B) : NULL;
    if (!cB) return create_atan(create_div(num, expr_copy(A)));
    Rational r2, nr;
    rat_init(&r2);
    nr = rat_from_int(c->m[0]);
    rat_mul(&r2, &c->r[0], &c->r[0]);
    rat_mul(&r2, &r2, &nr);
    Rational mr;
    rat_init(&mr);
    rat_neg(&mr, &r2);
    Expr* W = sq_plus(A, &mr, B);                              // A² - r²·n·B²
    Expr* conj = create_sub(expr_copy(A), cB);
    rat_clear(&r2); rat_clear(&nr); rat_clear(&mr);
    return create_atan(create_div(create_mul(num, conj), W));
}

// X = s_e + z·s_o as a constant when s_e and s_o are rational constants
static bool constant_in_field(const Expr* se, const Expr* so, const QSurd* z, Const* out) {
    Rational a, b;
    rat_init(&a); rat_init(&b);
    bool ok = (!se || rational_of(se, &a)) && (!so || rational_of(so, &b));
    if (ok) {
        QSurd x, bz, as;
        qs_init(&x); qs_init(&bz); qs_init(&as);
        QSurd bs;
        qs_init(&bs);
        rat_set(&bs.p, &b); rat_set(&as.p, &a);
        qs_mul(&bz, &bs, z);
        qs_add(&x, &as, &bz);
        *out = const_surd(&x);
        qs_clear(&x); qs_clear(&bz); qs_clear(&as); qs_clear(&bs);
    }
    rat_clear(&a); rat_clear(&b);
    return ok;
}

// k·X for X = s_e + z·s_o: one exact constant when X is constant, else k·X0 + k·sqrt(m)·X1
static Expr* times_field(const Const* k, const Expr* se, const Expr* so, const QSurd* z) {
    Const c;
    if (constant_in_field(se, so, z, &c)) {
        Const kc = const_mul(k, &c);
        Expr* e = const_expr(&kc);
        const_free(&c); const_free(&kc);
        return e;
    }
    Expr* X = in_field(se, so, z);
    Expr* e = const_times(k, X);
    free_expr(X);
    return e ? e : create_const(0);
}

// √z·ln|(E + √z·O)/(E - √z·O)| for z > 0, or -2√w·atan(√w·O/E) for z = -w < 0 (z ∈ Q(√m))
static Expr* real_pair(const Quartic* Q, const QSurd* z) {
    Expr *E = in_field(Q->s[0], Q->s[2], z), *O = in_field(Q->s[1], Q->s[3], z);
    Expr* r;
    QSurd w;
    qs_init(&w);
    rat_neg(&w.p, &z->p); rat_neg(&w.q, &z->q); w.m = z->m;
    bool pos = qs_sign(z) > 0;
    Const sz = const_sqrt(pos ? z : &w);
    Expr* sO = times_field(&sz, Q->s[1], Q->s[3], z);
    if (pos) r = const_times_take(&sz, create_ln(create_div(create_add(expr_copy(E), expr_copy(sO)), create_sub(expr_copy(E), expr_copy(sO)))));
    else {
        Const m2 = const_scaled(&sz, -2);
        Expr* E0 = lin(Q->s[0], &z->p, Q->s[2]);               // E = E0 + q·sqrt(m)·s2
        Const c = const_zero();
        if (!rat_is_zero(&z->q)) const_add_term(&c, &z->q, z->m);
        r = const_times_take(&m2, c.n ? atan_over(expr_copy(sO), E0, &c, Q->s[2]) : create_atan(create_div(expr_copy(sO), expr_copy(E0))));
        free_expr(E0);
        const_free(&c);
        const_free(&m2);
    }
    free_expr(E); free_expr(O); free_expr(sO);
    const_free(&sz);
    qs_clear(&w);
    return r;
}

// the constants of the complex case: z = zr + i·h (h > 0), |z|, a = sqrt((|z| + zr)/2), b = sqrt((|z| - zr)/2)
typedef struct {
    const Rational* zr;
    const QSurd* h;
    const QSurd* absz;
} ComplexZ;

// P as a polynomial in x (a number or a polynomial), NULL otherwise
static Polynomial* poly_of(const Expr* P) {
    Expr* c = P ? canonicalize((Expr*)P) : create_const(0);
    Polynomial* p = c && c->type == EXPR_POLY ? poly_copy(c->poly) : NULL;
    free_expr(c);
    return p;
}

// 2a·c for c = p + g·q in Q(sqrt(m)) and a = sqrt(a2): one root ±sqrt(4·a2·c²) (denested when it can be)
static Const twice_root_times(const QSurd* a2, const Rational* p, const QSurd* g, const Rational* q) {
    QSurd c, c2, four;
    qs_init(&c); qs_init(&c2); qs_init(&four);
    rat_set(&c.p, q);
    qs_mul(&c, &c, g);                                          // g·q
    QSurd pp;
    qs_init(&pp);
    rat_set(&pp.p, p);
    qs_add(&c, &c, &pp);
    qs_mul(&c2, &c, &c);
    mpq_set_ui(four.p.val, 4, 1);
    qs_mul(&c2, &c2, &four);
    qs_mul(&c2, &c2, a2);
    Const k = const_sqrt(&c2);
    if (qs_sign(&c) < 0) { Const n = const_scaled(&k, -1); const_free(&k); k = n; }
    qs_clear(&c); qs_clear(&c2); qs_clear(&four); qs_clear(&pp);
    return k;
}

// 2a·(P + g·Q) for polynomials P, Q in x, each monomial's constant one root: 2a·Σ (p_k + g·q_k)·x^k; NULL when P or Q
// is no polynomial
// whether two one-term constants have the same radical (r aside)
static bool same_radical(const Const* a, const Const* b) {
    if (a->n != 1 || b->n != 1 || a->m[0] != b->m[0] || a->nested != b->nested) return false;
    return !a->nested || (a->in.m == b->in.m && rat_eq(&a->in.p, &b->in.p) && rat_eq(&a->in.q, &b->in.q));
}

// the monomials of one radical: radical·Σ r_k·x^k
typedef struct {
    Const radical;                                      // r = 1
    Polynomial* poly;
} RootGroup;

// a new group for c's radical, r = 1, its polynomial 0
static void new_group(RootGroup* g, const Const* c) {
    Rational one = rat_one_val();
    g->radical = const_zero();
    const_add_term(&g->radical, &one, c->m[0]);
    g->radical.nested = c->nested;
    if (c->nested) qs_set(&g->radical.in, &c->in);
    g->poly = create_polynomial();
    rat_clear(&one);
}

// c·x^k added to the group of c's radical (a new one when no group has it, and always for a denested sum); c taken
static void add_to_group(RootGroup* g, int* n, Const c, int k) {
    if (c.n == 0 || (c.n == 1 && rat_is_zero(&c.r[0]))) { const_free(&c); return; }
    Rational one = rat_one_val();
    if (c.n != 1) {                                     // Σ r·sqrt(m): its own group, x^k the polynomial
        g[*n].radical = c;
        g[*n].poly = create_polynomial();
        add_term(g[(*n)++].poly, &one, k);
        rat_clear(&one);
        return;
    }
    int i = 0;
    while (i < *n && !same_radical(&g[i].radical, &c)) i++;
    if (i == *n) new_group(&g[(*n)++], &c);
    Polynomial* term = create_polynomial();
    add_term(term, &c.r[0], k);
    Polynomial* sum = poly_add(g[i].poly, term);
    free_polynomial(g[i].poly); free_polynomial(term);
    g[i].poly = sum;
    const_free(&c); rat_clear(&one);
}

// the groups as radical·polynomial terms, a negative leading coefficient as a minus sign between them; frees them
static Expr* groups_expr(RootGroup* g, int n) {
    Expr* sum = NULL;
    for (int i = 0; i < n; i++) {
        Rational lead;
        rat_init(&lead);
        poly_coeff(&lead, g[i].poly, polynomial_degree(g[i].poly));
        bool negative = rat_is_negative(&lead);
        if (negative) { Rational m = rat_from_si(-1, 1); Polynomial* s = poly_scale(g[i].poly, &m); free_polynomial(g[i].poly); g[i].poly = s; rat_clear(&m); }
        Expr* term = const_times_take(&g[i].radical, create_poly_expr(g[i].poly));
        sum = !sum ? (negative ? create_neg(term) : term) : negative ? create_sub(sum, term) : create_add(sum, term);
        const_free(&g[i].radical); rat_clear(&lead);
    }
    return sum ? sum : create_const(0);
}

// 2a·(P + g·Q) for polynomials P, Q in x: each monomial's constant one root 2a·(p_k + g·q_k), the monomials of one
// radical joined into one polynomial; NULL when P or Q is no polynomial
static Expr* twice_root_poly(const QSurd* a2, const Expr* P, const QSurd* g, const Expr* Q) {
    Polynomial *p = poly_of(P), *q = poly_of(Q);
    if (!p || !q) { if (p) free_polynomial(p); if (q) free_polynomial(q); return NULL; }
    int n = polynomial_degree(p) > polynomial_degree(q) ? polynomial_degree(p) : polynomial_degree(q), groups = 0;
    RootGroup* group = malloc((size_t)(n + 2) * sizeof(RootGroup));
    Rational pk, qk;
    rat_init(&pk); rat_init(&qk);
    for (int k = n; k >= 0; k--) {
        poly_coeff(&pk, p, k); poly_coeff(&qk, q, k);
        if (!rat_is_zero(&pk) || !rat_is_zero(&qk)) add_to_group(group, &groups, twice_root_times(a2, &pk, g, &qk), k);
    }
    rat_clear(&pk); rat_clear(&qk);
    free_polynomial(p); free_polynomial(q);
    Expr* out = groups_expr(group, groups);
    free(group);
    return out;
}

// u ± v for terms that may be missing (NULL), both taken
static Expr* two_roots(Expr* u, Expr* v, int sign) {
    if (u && v) return sign > 0 ? create_add(u, v) : create_sub(u, v);
    if (u) return u;
    return v ? (sign > 0 ? v : create_neg(v)) : create_const(0);
}

// with 2a² = |z| + zr and a·b = h/2, b = a·h/(|z| + zr): 2a·Wr − 2b·h·V = 2a·(Wr − g·V), g = h²/(|z| + zr), each
// coefficient one nested root (NULL when Wr or V is no polynomial)
static Expr* one_root_x(const ComplexZ* Z, const QSurd* a2, const Expr* Wr, const Expr* V) {
    QSurd g, s, hh;
    qs_init(&g); qs_init(&s); qs_init(&hh);
    rat_set(&s.p, Z->zr);
    qs_add(&s, &s, Z->absz);
    qs_mul(&hh, Z->h, Z->h);
    qs_div(&g, &hh, &s);
    Rational minus = rat_from_si(-1, 1);
    QSurd mg;
    qs_init(&mg);
    rat_set(&mg.p, &minus);
    qs_mul(&g, &g, &mg);
    Expr* out = twice_root_poly(a2, Wr, &g, V);
    qs_clear(&g); qs_clear(&s); qs_clear(&hh); qs_clear(&mg); rat_clear(&minus);
    return out;
}

// 2a·h·V + 2b·Wr = 2a·(h·V + g·Wr), g = h/(|z| + zr): with h·V as P (h rational) or g' = (|z| + zr)/... the general
// form 2a·(g·Wr + h·V) by Wr's and V's monomials
static Expr* one_root_num(const ComplexZ* Z, const QSurd* a2, const Expr* Wr, const Expr* V) {
    if (!rat_is_zero(&Z->h->q)) {                                // h irrational: as 2a·h·(V + Wr/(|z| + zr))
        QSurd s, inv, one;
        qs_init(&s); qs_init(&inv); qs_init(&one);
        rat_set(&s.p, Z->zr);
        qs_add(&s, &s, Z->absz);
        mpq_set_ui(one.p.val, 1, 1);
        qs_div(&inv, &one, &s);
        QSurd a2h2, hh;
        qs_init(&a2h2); qs_init(&hh);
        qs_mul(&hh, Z->h, Z->h);
        qs_mul(&a2h2, a2, &hh);                                  // (a·h)²
        Expr* out = twice_root_poly(&a2h2, V, &inv, Wr);
        int hs = qs_sign(Z->h);
        qs_clear(&s); qs_clear(&inv); qs_clear(&one); qs_clear(&a2h2); qs_clear(&hh);
        return out && hs < 0 ? create_neg(out) : out;
    }
    QSurd g, s;
    qs_init(&g); qs_init(&s);
    rat_set(&s.p, Z->zr);
    qs_add(&s, &s, Z->absz);
    qs_div(&g, Z->h, &s);
    Polynomial* v = poly_of(V);
    Expr* hV = NULL;
    if (v) { Polynomial* w = poly_scale(v, &Z->h->p); hV = create_poly_expr(w); free_polynomial(v); }
    Expr* out = hV ? twice_root_poly(a2, hV, &g, Wr) : NULL;
    if (hV) free_expr(hV);
    qs_clear(&g); qs_clear(&s);
    return out;
}

// the four complex roots ±τ, ±τ̄ with τ = a + ib: with E = Er + i·h·s2, O = Or + i·h·s3 and
// W = Ē·O = Wr + i·h·V, a·ln((P + 2(a·Wr - b·h·V))/(P - 2(a·Wr - b·h·V))) - 2b·atan(2(a·h·V + b·Wr)/(|E|² - |z|·|O|²)),
// P = |E|² + |z|·|O|²
static Expr* complex_quad(const Quartic* Q, const ComplexZ* Z) {
    QSurd a2, b2, t, zrs, half, hh;
    qs_init(&a2); qs_init(&b2); qs_init(&t); qs_init(&zrs); qs_init(&half); qs_init(&hh);
    rat_set(&zrs.p, Z->zr);
    mpq_set_ui(half.p.val, 1, 2);
    qs_add(&t, Z->absz, &zrs); qs_mul(&a2, &t, &half);
    qs_sub(&t, Z->absz, &zrs); qs_mul(&b2, &t, &half);
    qs_mul(&hh, Z->h, Z->h);                                   // h² is rational
    Expr *Er = lin(Q->s[0], Z->zr, Q->s[2]), *Or = lin(Q->s[1], Z->zr, Q->s[3]);
    Expr *E2 = sq_plus(Er, &hh.p, Q->s[2]), *O2 = sq_plus(Or, &hh.p, Q->s[3]);       // |E|², |O|²
    Expr* Wr = fold(create_add(mul2(Er, Or), create_mul(create_const_rat(&hh.p), mul2(Q->s[2], Q->s[3]))));
    Expr* V = fold(create_sub(mul2(Er, Q->s[3]), mul2(Q->s[2], Or)));                 // Im(Ē·O)/h
    Const a = const_sqrt(&a2), b = const_sqrt(&b2), h = const_surd(Z->h), az = const_surd(Z->absz);
    Const a2c = const_scaled(&a, 2), b2c = const_scaled(&b, 2), a2h = const_mul(&a2c, &h), b2h = const_mul(&b2c, &h);
    Expr* azO2 = const_times(&az, O2);
    Expr* P = azO2 ? create_add(expr_copy(E2), expr_copy(azO2)) : expr_copy(E2);
    Expr *X = one_root_x(Z, &a2, Wr, V), *num = one_root_num(Z, &a2, Wr, V);
    if (!X) X = two_roots(const_times(&a2c, Wr), const_times(&b2h, V), -1);
    if (!num) num = two_roots(const_times(&a2h, V), const_times(&b2c, Wr), 1);
    Expr* lnpart = const_times_take(&a, create_ln(create_div(create_add(expr_copy(P), expr_copy(X)), create_sub(P, X))));
    Expr* at;
    if (az.m[0] != 1 && az.n == 1) {                           // den = E2 - az·O2 with az irrational: rationalized
        Const naz = const_scaled(&az, -1);
        at = atan_over(num, E2, &naz, O2);
        const_free(&naz);
        free_expr(azO2);
    } else at = create_atan(create_div(num, fold(azO2 ? create_sub(expr_copy(E2), azO2) : expr_copy(E2))));
    Expr* atpart = const_times_take(&b2c, at);
    free_expr(Er); free_expr(Or); free_expr(E2); free_expr(O2); free_expr(Wr); free_expr(V);
    const_free(&a); const_free(&b); const_free(&h); const_free(&az); const_free(&a2c); const_free(&b2c); const_free(&a2h); const_free(&b2h);
    qs_clear(&a2); qs_clear(&b2); qs_clear(&t); qs_clear(&zrs); qs_clear(&half); qs_clear(&hh);
    return create_sub(lnpart, atpart);
}

// D = r²·m with m square-free (and sign); r·sqrt(m)/(2c4) as p + q·sqrt(m) with p = 0
static void half_root(QSurd* out, const Rational* D, const Rational* c4) {
    Rational r, a, two;
    rat_init(&r); rat_init(&a); rat_init(&two);
    mpz_t m;
    mpz_init(m);
    rat_abs(&a, D);
    rat_sqrt_split(&a, &r, m);                                 // sqrt|D| = r·sqrt(m)
    rat_set_si(&two, 2, 1);
    rat_mul(&two, &two, c4);
    rat_div(&out->q, &r, &two);
    out->m = mpz_get_si(m);
    rat_clear(&r); rat_clear(&a); rat_clear(&two);
    mpz_clear(m);
}

// the parts of R: q's coefficients (false when q is no even quartic) and S's terms
static bool quartic_of(const Expr* R, Quartic* Q) {
    const Polynomial* q = R->rootsum.q;
    if (polynomial_degree(q) != 4) return false;
    Rational k;
    rat_init(&k);
    bool even = true;
    for (int i = 1; i < 4; i += 2) { poly_coeff(&k, q, i); even = even && rat_is_zero(&k); }
    rat_clear(&k);
    if (!even) return false;
    rat_init(&Q->c4); rat_init(&Q->c2); rat_init(&Q->c0);
    poly_coeff(&Q->c4, q, 4); poly_coeff(&Q->c2, q, 2); poly_coeff(&Q->c0, q, 0);
    for (int i = 0; i < 4; i++) {
        if (R->rootsum.c) { Q->s[i] = R->rootsum.c[i] ? expr_copy(R->rootsum.c[i]) : NULL; continue; }
        Polynomial* p = create_polynomial();                   // Σ_k [t^i]s[k]·x^k
        Rational c;
        rat_init(&c);
        for (int e = 0; e <= R->rootsum.s_deg; e++) { poly_coeff(&c, R->rootsum.s[e], i); add_term(p, &c, e); }
        rat_clear(&c);
        Q->s[i] = poly_is_zero(p) ? (free_polynomial(p), NULL) : create_poly_expr(p);
    }
    return true;
}

static void quartic_free(Quartic* Q) {
    for (int i = 0; i < 4; i++) free_expr(Q->s[i]);
    rat_clear(&Q->c4); rat_clear(&Q->c2); rat_clear(&Q->c0);
}

Expr* rootsum_real_form(const Expr* R) {
    if (R->type != EXPR_ROOTSUM) return NULL;
    Quartic Q;
    if (!quartic_of(R, &Q)) return NULL;
    Rational D, t, zr, two;
    rat_init(&D); rat_init(&t); rat_init(&zr); rat_init(&two);
    rat_mul(&D, &Q.c2, &Q.c2);                                 // D = c2² - 4·c4·c0
    rat_mul(&t, &Q.c4, &Q.c0);
    rat_set_si(&two, 4, 1);
    rat_mul(&t, &t, &two);
    rat_sub(&D, &D, &t);
    rat_set_si(&two, -2, 1);
    rat_mul(&two, &two, &Q.c4);
    rat_div(&zr, &Q.c2, &two);                                 // -c2/(2c4)
    QSurd h;
    qs_init(&h);
    half_root(&h, &D, &Q.c4);                                  // sqrt|D|/(2c4)
    if (mpq_sgn(D.val) < 0) rat_abs(&h.q, &h.q);               // the z with Im z > 0, so that b > 0
    Expr* out;
    if (mpq_sgn(D.val) > 0) {                                  // two real z = zr ± h
        QSurd z1, z2;
        qs_init(&z1); qs_init(&z2);
        rat_set(&z1.p, &zr); rat_set(&z1.q, &h.q); z1.m = h.m;
        rat_set(&z2.p, &zr); rat_neg(&z2.q, &h.q); z2.m = h.m;
        out = create_add(real_pair(&Q, &z1), real_pair(&Q, &z2));
        qs_clear(&z1); qs_clear(&z2);
    } else {                                                   // z = zr + i·h, |z| = sqrt(c0/c4)
        Rational r0;
        rat_init(&r0);
        rat_div(&r0, &Q.c0, &Q.c4);
        QSurd absz;
        qs_init(&absz);
        Rational c;
        rat_init(&c);
        mpz_t m;
        mpz_init(m);
        rat_sqrt_split(&r0, &c, m);
        if (mpz_cmp_ui(m, 1) == 0) rat_set(&absz.p, &c);
        else { rat_set(&absz.q, &c); absz.m = mpz_get_si(m); }
        out = complex_quad(&Q, &(ComplexZ){ &zr, &h, &absz });
        qs_clear(&absz);
        rat_clear(&r0); rat_clear(&c);
        mpz_clear(m);
    }
    qs_clear(&h);
    rat_clear(&D); rat_clear(&t); rat_clear(&zr); rat_clear(&two);
    quartic_free(&Q);
    return out;
}

// G' ≈ R' at sample points where both are finite (at least two), R evaluated as a RootSum
static bool same_derivative(const Expr* G, const Expr* R) {
    static const double pts[] = { -2.7, -1.3, -0.61, 0.17, 0.43, 0.89, 1.71, 3.3 };
    int seen = 0;
    for (size_t i = 0; i < sizeof pts / sizeof pts[0]; i++) {
        bool ok = true;
        double x = pts[i], h = 1e-5 * (1 + fabs(x));
        double dg = (expr_eval(G, x + h, &ok) - expr_eval(G, x - h, &ok)) / (2 * h);
        double dr = (expr_eval(R, x + h, &ok) - expr_eval(R, x - h, &ok)) / (2 * h);
        if (!ok || !isfinite(dg) || !isfinite(dr) || fabs(dr) > 1e6) continue;
        if (fabs(dg - dr) > 1e-5 * (1 + fabs(dr))) return false;
        seen++;
    }
    return seen >= 2;
}

Expr* real_rootsums(const Expr* F) {
    switch (F->type) {
        case EXPR_ROOTSUM: {
            Expr* r = rootsum_real_form(F);
            if (r && same_derivative(r, F)) return r;             // a guard: else the RootSum stays
            free_expr(r);
            return expr_copy(F);
        }
        case EXPR_NEG: return create_neg(real_rootsums(F->operand));
        case EXPR_BINOP:
            if (F->binop.op == OP_ADD) return create_add(real_rootsums(F->binop.left), real_rootsums(F->binop.right));
            if (F->binop.op == OP_SUB) return create_sub(real_rootsums(F->binop.left), real_rootsums(F->binop.right));
            if (F->binop.op == OP_MUL) return create_mul(real_rootsums(F->binop.left), real_rootsums(F->binop.right));
            return expr_copy(F);
        default: return expr_copy(F);
    }
}
