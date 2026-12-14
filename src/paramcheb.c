// ∫ C·x^m·(a + b·x^n)^p dx with parameters in Chebyshev's second case: (m + 1)/n + p = k an integer, p = j/N not one
// (the first case, (m + 1)/n an integer, is u = x^n in parampow.c). With t = ((a + b·x^n)/x^n)^(1/N), so that
// t^N = b + a·v for v = x^(−n), the integrand becomes rational in t:
//   x^m·(a + b·x^n)^p dx = x^(m + n·p)·t^(N·p) dx = −(1/n)·v^(−k−1)·t^(N·p) dv,  dv = (N/a)·t^(N−1) dt
// That rational integral goes through the parameter integrator, and t is put back with t^N = L = b + a·x^(−n): each
// fraction in t is reduced mod t^N − L to Σ A_e(x)·t^e (when its denominator reduces to one power of t), and
// t^e = (a + b·x^n)^(e/N)·x^(−n·e/N). Roots (c·x)^r of a monomial scale x first: w = c·x, put back as (c·x)^r.
// The identities hold for x > 0, and for all x where every power is integral or odd.
//   (a + b·x^3)^(2/3)/x^6 → −(a + b·x^3)^(5/3)/(5a·x^5)
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_ORDER = 12, MAX_K = 40 };                    // the largest N and |k| taken

// the integrand read as C·x^plain·(c·x)^scaled·B^power
typedef struct {
    PFrac coefficient;                                  // C, free of x
    Rational plain, scaled, power;
    PFrac scale, base;                                  // c and B = a + b·x^n
    bool has_scale, has_base, failed;
} Binomial;

static bool is_integer(const Rational* r) { return mpz_cmp_ui(mpq_denref(r->val), 1) == 0; }

// f^k for an integer k (k < 0 through 1/f); false for 0^k with k < 0
static bool pq_power_si(const PFrac* f, long k, PFrac* out) {
    PFrac pos;
    if (!pq_pow(f, labs(k), &pos)) return false;
    if (k >= 0) { *out = pos; return true; }
    PFrac one = pq_const_si(1);
    bool ok = pq_div(&one, &pos, out);
    pq_free(&one); pq_free(&pos);
    return ok;
}

// *acc = *acc·f^k
static bool times_power(PFrac* acc, const PFrac* f, long k) {
    PFrac pk;
    if (!pq_power_si(f, k, &pk)) return false;
    PFrac prod = pq_mul(acc, &pk);
    pq_free(acc); pq_free(&pk);
    *acc = prod;
    return true;
}

// *r += a·b
static void add_product(Rational* r, const Rational* a, const Rational* b) {
    Rational t;
    rat_init(&t);
    rat_mul(&t, a, b);
    rat_add(r, r, &t);
    rat_clear(&t);
}

// --- reading the factors ---

// the x-exponent of a one-term polynomial
static int x_exponent(const MPoly* p) { return p->t[0].e['x' - 'a']; }

// p with x removed from its single term
static MPoly without_x(const MPoly* p) {
    MPoly out = mv_copy(p);
    out.t[0].e['x' - 'a'] = 0;
    return out;
}

// whether f = a + b·x^n (n >= 2, a ≠ 0) over the constant 1: every term's x-exponent 0 or n
static bool is_binomial(const PFrac* f) {
    if (!mv_is_const(&f->den) || !rat_is_one(&f->den.t[0].c)) return false;
    int n = mv_degree(&f->num, 'x');
    bool constant = false;
    for (int i = 0; i < f->num.n; i++) {
        int e = f->num.t[i].e['x' - 'a'];
        if (e != 0 && e != n) return false;
        constant = constant || e == 0;
    }
    return n >= 2 && constant;
}

// (c·x)^k for a fractional k: one scale c for every such root
static void scaled_root(Binomial* B, const PFrac* c, const Rational* k) {
    if (B->has_scale && !pq_eq(&B->scale, c)) { B->failed = true; return; }
    if (!B->has_scale) { B->scale = pq_copy(c); B->has_scale = true; }
    rat_add(&B->scaled, &B->scaled, k);
}

// a monomial c·x^j to the power k
static void monomial(Binomial* B, const PFrac* f, const Rational* k) {
    int j = x_exponent(&f->num) - x_exponent(&f->den);
    PFrac c;
    pq_make(without_x(&f->num), without_x(&f->den), &c);
    Rational jk = rat_from_si(j, 1);
    PFrac one = pq_const_si(1);
    bool unit = pq_eq(&c, &one);                        // x^j itself
    pq_free(&one);
    if (is_integer(k)) {
        if (!times_power(&B->coefficient, &c, mpz_get_si(mpq_numref(k->val)))) B->failed = true;
        add_product(&B->plain, &jk, k);
    } else if (unit) add_product(&B->plain, &jk, k);
    else if (j == 1) scaled_root(B, &c, k);
    else B->failed = true;
    rat_clear(&jk); pq_free(&c);
}

// one factor f^k, f a fraction in x and the parameters
static void leaf(Binomial* B, const PFrac* f, const Rational* k) {
    if (!pq_has_x(f)) {
        if (!is_integer(k) || !times_power(&B->coefficient, f, mpz_get_si(mpq_numref(k->val)))) B->failed = true;
        return;
    }
    if (f->num.n == 1 && f->den.n == 1) { monomial(B, f, k); return; }
    if (!is_binomial(f) || (B->has_base && !pq_eq(&B->base, f))) { B->failed = true; return; }
    if (!B->has_base) { B->base = pq_copy(f); B->has_base = true; }
    rat_add(&B->power, &B->power, k);
}

// a rational constant exponent (a number, or a quotient of numbers); false otherwise
static bool constant_exponent(const Expr* e, Rational* k) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e, &p, &why)) return false;
    bool ok = mv_is_const(&p.num) && mv_is_const(&p.den) && !pq_has_params(&p);
    if (ok && mv_is_zero(&p.num)) rat_set_si(k, 0, 1);
    else if (ok) rat_div(k, &p.num.t[0].c, &p.den.t[0].c);
    pq_free(&p);
    return ok;
}

static void read_factors(Binomial* B, const Expr* e, const Rational* k);

// a root-free subtree as one factor f^k
static void read_leaf(Binomial* B, const Expr* e, const Rational* k) {
    PFrac f;
    const char* why = NULL;
    if (param_has_root(e) || !param_to_pfrac(e, &f, &why)) { B->failed = true; return; }
    leaf(B, &f, k);
    pq_free(&f);
}

// base^(k·q): a root's base read whole ((c·x)^r is not c^r·x^r), an integer power's split further
static void read_power(Binomial* B, const Expr* base, const Rational* k, const Rational* q) {
    Rational kq;
    rat_init(&kq);
    rat_mul(&kq, k, q);
    if (is_integer(q)) read_factors(B, base, &kq);
    else read_leaf(B, base, &kq);
    rat_clear(&kq);
}

// e^k as factors: products and quotients split, powers with constant exponents multiplied in, the rest leaves
static void read_factors(Binomial* B, const Expr* e, const Rational* k) {
    if (B->failed) return;
    Rational q;
    rat_init(&q);
    bool binop = e->type == EXPR_BINOP;
    if (binop && e->binop.op == OP_MUL) { read_factors(B, e->binop.left, k); read_factors(B, e->binop.right, k); }
    else if (binop && e->binop.op == OP_DIV) {
        read_factors(B, e->binop.left, k);
        rat_neg(&q, k);
        read_factors(B, e->binop.right, &q);
    } else if (binop && e->binop.op == OP_POW && constant_exponent(e->binop.right, &q)) read_power(B, e->binop.left, k, &q);
    else if (e->type == EXPR_SQRT) { rat_set_si(&q, 1, 2); read_power(B, e->fn_arg, k, &q); }
    else read_leaf(B, e, k);
    rat_clear(&q);
}

static void free_binomial(Binomial* B) {
    pq_free(&B->coefficient);
    rat_clear(&B->plain); rat_clear(&B->scaled); rat_clear(&B->power);
    if (B->has_scale) pq_free(&B->scale);
    if (B->has_base) pq_free(&B->base);
}

// --- the substitution ---

// the shape in w = c·x (w = x without a scale): C'·w^m·(a + b'·w^n)^p, k = (m + 1)/n + p
typedef struct {
    PFrac coefficient, a, b, base;                      // C', a, b' (b' = b/c^n), B(x)
    Rational m, p;
    long n, order, k;                                   // n, N, k
    Expr* w;                                            // w as an expression in x: x or c·x
    PFrac scale;                                        // c, with has_scale
    bool has_scale, ready;                              // ready: the fields above allocated
} Chebyshev;

// the coefficient of x^j in B as a fraction
static PFrac coefficient_of(const PFrac* f, int j) { return pq_from_mp(mv_coeff(&f->num, 'x', j)); }

// C' = C·c^(−plain − 1) and b' = b/c^n with a scale; false when plain is not an integer there
static bool scaled_shape(const Binomial* B, Chebyshev* S) {
    if (!B->has_scale) { S->w = create_var("x"); return true; }
    if (!is_integer(&B->plain)) return false;
    S->w = create_mul(param_expr(pq_copy(&B->scale)), create_var("x"));
    S->scale = pq_copy(&B->scale);
    S->has_scale = true;
    long plain = mpz_get_si(mpq_numref(B->plain.val));
    return times_power(&S->coefficient, &B->scale, -plain - 1) && times_power(&S->b, &B->scale, -S->n);
}

// whether (m + 1)/n + p is an integer k (and (m + 1)/n is not), within the bounds
static bool second_case(Chebyshev* S) {
    Rational r, inv = rat_from_si(1, S->n);
    rat_init(&r);
    Rational one = rat_from_si(1, 1);
    rat_add(&r, &S->m, &one);
    rat_mul(&r, &r, &inv);
    bool first = is_integer(&r);
    rat_add(&r, &r, &S->p);
    bool ok = !first && is_integer(&r) && mpz_cmpabs_ui(mpq_numref(r.val), MAX_K) <= 0;
    if (ok) S->k = mpz_get_si(mpq_numref(r.val));
    rat_clear(&r); rat_clear(&inv); rat_clear(&one);
    return ok;
}

// whether u = x^g (g = gcd(n, m + 1), m an integer) leaves a root of degree <= 2, which parampow.c's route answers
static bool power_route(const Chebyshev* S) {
    if (!is_integer(&S->m)) return false;
    long a = S->n, b = labs(mpz_get_si(mpq_numref(S->m.val)) + 1);
    while (b) { long r = a % b; a = b; b = r; }
    return S->n / a <= 2;
}

// the shape from the factors; false outside Chebyshev's second case
static bool shape_of(const Binomial* B, Chebyshev* S) {
    if (!B->has_base || is_integer(&B->power) || mpz_cmp_ui(mpq_denref(B->power.val), MAX_ORDER) > 0) return false;
    S->n = mv_degree(&B->base.num, 'x');
    S->order = mpz_get_si(mpq_denref(B->power.val));
    S->coefficient = pq_copy(&B->coefficient);
    S->a = coefficient_of(&B->base, 0);
    S->b = coefficient_of(&B->base, (int)S->n);
    S->base = pq_copy(&B->base);
    rat_init(&S->m); rat_init(&S->p);
    rat_add(&S->m, &B->plain, &B->scaled);
    rat_set(&S->p, &B->power);
    S->w = NULL;
    S->ready = true;
    return scaled_shape(B, S) && !power_route(S) && second_case(S);
}

static void free_shape(Chebyshev* S) {
    pq_free(&S->coefficient); pq_free(&S->a); pq_free(&S->b); pq_free(&S->base);
    rat_clear(&S->m); rat_clear(&S->p);
    if (S->w) free_expr(S->w);
    if (S->has_scale) pq_free(&S->scale);
}

// the integrand in t (the x slot): −(N/(n·a))·C'·((t^N − b')/a)^(−k−1)·t^(N·p + N − 1)
static bool integrand_in_t(const Chebyshev* S, PFrac* out) {
    MPoly one = mv_const_si(1);
    PFrac tn = pq_from_mp(mv_times_power(&one, 'x', (int)S->order)), shifted = pq_add(&tn, &S->b, -1), v;
    PFrac t = pq_from_mp(mv_times_power(&one, 'x', 1)), factor;
    mv_free(&one);
    long t_power = mpz_get_si(mpq_numref(S->p.val)) + S->order - 1;
    Rational r = rat_from_si(-S->order, S->n);
    PFrac front = pq_from_mp(mv_const(&r));
    rat_clear(&r);
    bool ok = pq_div(&shifted, &S->a, &v) && pq_div(&front, &S->a, &factor);
    if (ok) {
        *out = pq_mul(&factor, &S->coefficient);
        ok = times_power(out, &v, -S->k - 1) && times_power(out, &t, t_power);
        if (!ok) pq_free(out);
        pq_free(&v); pq_free(&factor);
    }
    pq_free(&tn); pq_free(&shifted); pq_free(&t); pq_free(&front);
    return ok;
}

// --- putting t back ---

// L = b' + a·w^(−n), the value of t^N, and its powers so far
typedef struct {
    const Chebyshev* S;
    PFrac* powers;                                      // L^0 .. L^(count − 1)
    int count;
} TPowers;

static void make_powers(TPowers* P, const Chebyshev* S) {
    MPoly one = mv_const_si(1);
    PFrac wn = pq_from_mp(mv_times_power(&one, 'x', (int)S->n)), over;
    mv_free(&one);
    pq_div(&S->a, &wn, &over);
    P->S = S; P->count = 2;
    P->powers = malloc(2 * sizeof(PFrac));
    P->powers[0] = pq_const_si(1);
    P->powers[1] = pq_add(&S->b, &over, 1);
    pq_free(&wn); pq_free(&over);
}

// L^q, the table extended as needed
static const PFrac* l_power(TPowers* P, int q) {
    if (q >= P->count) {
        P->powers = realloc(P->powers, (size_t)(q + 1) * sizeof(PFrac));
        for (int i = P->count; i <= q; i++) P->powers[i] = pq_mul(&P->powers[i - 1], &P->powers[1]);
        P->count = q + 1;
    }
    return &P->powers[q];
}

static void free_powers(TPowers* P) {
    for (int i = 0; i < P->count; i++) pq_free(&P->powers[i]);
    free(P->powers);
}

// a polynomial in t reduced mod t^N − L: N residues, fractions in w (the x slot)
static PFrac* residues(TPowers* P, const MPoly* poly) {
    long N = P->S->order;
    PFrac* r = malloc((size_t)N * sizeof(PFrac));
    for (long i = 0; i < N; i++) r[i] = pq_const_si(0);
    for (int j = 0; j <= mv_degree(poly, 'x'); j++) {
        PFrac c = pq_from_mp(mv_coeff(poly, 'x', j)), term = pq_mul(&c, l_power(P, j / (int)N)), sum = pq_add(&r[j % N], &term, 1);
        pq_free(&r[j % N]); pq_free(&c); pq_free(&term);
        r[j % N] = sum;
    }
    return r;
}

static void free_residues(PFrac* r, long N) {
    for (long i = 0; i < N; i++) pq_free(&r[i]);
    free(r);
}

// the only nonzero residue's index; −1 when there are several
static long single_residue(const PFrac* r, long N) {
    long at = -1;
    for (long i = 0; i < N; i++) if (!pq_is_zero(&r[i])) { if (at >= 0) return -1; at = i; }
    return at;
}

// a fraction in w as an expression in x: w = c·x substituted into it when c is a polynomial, else as a subtree
static Expr* in_x(const Chebyshev* S, PFrac f) {
    if (!S->has_scale) return param_expr(f);
    if (mv_is_const(&S->scale.den)) {
        MPoly one = mv_const_si(1), x = mv_times_power(&one, 'x', 1), cx = mv_mul(&S->scale.num, &x), num, den;
        Rational inverse = rat_from_si(1, 1);
        rat_div(&inverse, &inverse, &S->scale.den.t[0].c);
        MPoly w = mv_scale(&cx, &inverse);
        num = mv_substitute(&f.num, 'x', &w); den = mv_substitute(&f.den, 'x', &w);
        PFrac g;
        pq_make(num, den, &g);
        mv_free(&one); mv_free(&x); mv_free(&cx); mv_free(&w); rat_clear(&inverse); pq_free(&f);
        return param_expr(g);
    }
    Expr* e = param_expr(f);
    Expr* out = param_subst_x(e, S->w);
    free_expr(e);
    return out;
}

// w^q for a fractional q
static Expr* w_power(const Chebyshev* S, const Rational* q) { return create_pow(expr_copy(S->w), create_const_rat(q)); }

// B^(e/N): sqrt(B) for 1/2
static Expr* base_power(const Chebyshev* S, long e) {
    Expr* b = param_expr(pq_copy(&S->base));
    Rational q = rat_from_si(e, S->order);
    bool half = mpz_cmp_ui(mpq_denref(q.val), 2) == 0 && mpz_cmp_ui(mpq_numref(q.val), 1) == 0;
    Expr* out = half ? create_sqrt(b) : create_pow(b, create_const_rat(&q));
    rat_clear(&q);
    return out;
}

// A(w)·t^e = A(w)·w^(−⌊n·e/N⌋)·w^(−frac)·B^(e/N)
static Expr* root_term(const Chebyshev* S, PFrac A, long e) {
    Rational q = rat_from_si(-S->n * e, S->order), floor_part, frac;
    mpz_t f;
    mpz_init(f);
    mpz_fdiv_q(f, mpq_numref(q.val), mpq_denref(q.val));
    rat_init(&floor_part); rat_init(&frac);
    mpq_set_z(floor_part.val, f);
    rat_sub(&frac, &q, &floor_part);
    MPoly one = mv_const_si(1);
    PFrac wq;
    long whole = mpz_get_si(f);
    PFrac w = pq_from_mp(mv_times_power(&one, 'x', 1));
    pq_power_si(&w, whole, &wq);
    PFrac coefficient = pq_mul(&A, &wq);
    Expr* out = in_x(S, coefficient);
    if (!rat_is_zero(&frac)) out = create_mul(out, w_power(S, &frac));
    if (e) out = create_mul(out, base_power(S, e));
    pq_free(&A); pq_free(&wq); pq_free(&w); mv_free(&one);
    mpz_clear(f);
    rat_clear(&q); rat_clear(&floor_part); rat_clear(&frac);
    return out;
}

// the term with t^(r − s) for the residues num_r/den_s, t^−j written t^(N−j)/L
static Expr* grouped_term(const TPowers* P, const PFrac* num, const PFrac* den, long shift) {
    PFrac A;
    pq_div(num, den, &A);
    long e = shift;
    if (e < 0) {
        PFrac l = P->powers[1], B;
        pq_div(&A, &l, &B);
        pq_free(&A);
        A = B;
        e += P->S->order;
    }
    return root_term(P->S, A, e);
}

// a fraction in t as Σ A_e(x)·t^e; NULL when its denominator is not one power of t mod t^N − L
static Expr* grouped(TPowers* P, const PFrac* g) {
    long N = P->S->order;
    PFrac* nr = residues(P, &g->num), *dr = residues(P, &g->den);
    long s = single_residue(dr, N);
    Expr* out = NULL;
    for (long r = 0; s >= 0 && r < N; r++) {
        if (pq_is_zero(&nr[r])) continue;
        Expr* term = grouped_term(P, &nr[r], &dr[s], r - s);
        out = out ? create_add(out, term) : term;
    }
    if (s >= 0 && !out) out = create_const(0);
    free_residues(nr, N); free_residues(dr, N);
    return out;
}

// t = B^(1/N)·w^(−n/N), the power of w over it when it is whole: B^(1/N)/w^(n/N)
static Expr* t_expr(const Chebyshev* S) {
    Rational q = rat_from_si(S->n, S->order);
    Expr* w = is_integer(&q) && rat_is_one(&q) ? expr_copy(S->w) : create_pow(expr_copy(S->w), create_const_rat(&q));
    rat_clear(&q);
    return create_div(base_power(S, 1), w);
}

// e with t put back: fractions grouped by powers of t, the rest substituted
static Expr* back(TPowers* P, const Expr* e, const Expr* t) {
    if (e->type == EXPR_PFRAC) {
        Expr* g = grouped(P, e->pfrac);
        return g ? g : param_subst_x(e, t);
    }
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, back(P, e->binop.left, t), back(P, e->binop.right, t));
    if (e->type == EXPR_NEG) return create_neg(back(P, e->operand, t));
    if (e->type == EXPR_LN) return create_ln(back(P, e->ln_arg, t));
    if (e->type == EXPR_ATAN || e->type == EXPR_ATANH || e->type == EXPR_SQRT) return create_function(e->type, back(P, e->fn_arg, t));
    return param_subst_x(e, t);
}

// every answer with t put back
static void put_back(const Chebyshev* S, ParamIntegral* out) {
    TPowers P;
    make_powers(&P, S);
    Expr* t = t_expr(S);
    for (int i = 0; i < out->n_cases; i++) {
        Expr* b = back(&P, out->cases[i].answer, t);
        free_expr(out->cases[i].answer);
        out->cases[i].answer = b;
    }
    free_expr(t);
    free_powers(&P);
}

// p ≠ 0 among out's conditions (p's numerator, primitive), unless constant or there already
static void require_nonzero(ParamIntegral* out, const PFrac* p) {
    Rational unit;
    rat_init(&unit);
    MPoly key = mv_primitive(&p->num, &unit);
    rat_clear(&unit);
    bool known = mv_is_const(&key);
    for (int i = 0; i < out->n_nonzero && !known; i++) known = mv_eq(&out->nonzero[i], &key);
    if (known) { mv_free(&key); return; }
    out->nonzero = realloc(out->nonzero, (size_t)(out->n_nonzero + 1) * sizeof(MPoly));
    out->nonzero[out->n_nonzero++] = key;
}

bool integrate_chebyshev(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    Binomial B = { .coefficient = pq_const_si(1), .failed = false };
    rat_init(&B.plain); rat_init(&B.scaled); rat_init(&B.power);
    Rational one = rat_from_si(1, 1);
    read_factors(&B, e, &one);
    rat_clear(&one);
    Chebyshev S = { 0 };
    bool shaped = !B.failed && B.has_base;
    shaped = shaped && shape_of(&B, &S);
    PFrac integrand;
    bool ok = shaped && integrand_in_t(&S, &integrand);
    if (ok) {
        PFrac* heap = malloc(sizeof(PFrac));
        *heap = integrand;
        Expr* f = create_pfrac(heap);
        ok = integrate_params_generic(f, assume, out);
        free_expr(f);
    }
    if (ok) { put_back(&S, out); require_nonzero(out, &S.a); if (B.has_scale) require_nonzero(out, &B.scale); }
    if (!ok && !out->reason) out->reason = "not Chebyshev's second case";
    if (S.ready) free_shape(&S);
    free_binomial(&B);
    return ok;
}
