// Chebyshev's reduction of ∫ c·x^m·B^p, B = a + b·x^n: G = x^(m0+1)·Q(X)·B^e (X = x^n, e = min(p, p0) + 1) has
// G' = x^m0·B^(e−1)·Σ_j q_j·X^j·((m0 + 1 + n·j)·a + (m0 + 1 + n·j + e·n)·b·X), so G' + c0·x^m0·B^p0 = c·x^m·B^p is,
// divided by x^m0·B^(e−1), a polynomial identity in X: one square linear system for the q_j and c0.
#include "binomreduce.h"
#include "algsqrt.h"
#include "ellcollect.h"
#include "expfield.h"
#include "matrix.h"
#include "sqrtfield.h"
#include <stdlib.h>

typedef struct {
    Rational c, m, p;                                   // the constant, the power of x, the power of B
    Polynomial* B;                                      // a + b·x^n
    bool ok;
} Binomial;

typedef struct {
    long m0, n, i, lo, top;                             // the member's x power, B's degree, (m − m0)/n, the X range
    Rational p0, e;                                     // the member's B power, G's
    long dp, d0;                                        // p − e + 1 and p0 − e + 1 (whole, >= 0)
} Member;

static bool is_whole(const Rational* r) { return mpz_cmp_ui(mpq_denref(r->val), 1) == 0; }

// floor(r) for a rational r
static long floor_of(const Rational* r) {
    mpz_t q;
    mpz_init(q);
    mpz_fdiv_q(q, mpq_numref(r->val), mpq_denref(r->val));
    long out = mpz_get_si(q);
    mpz_clear(q);
    return out;
}

// --- reading f as c·x^m·B^p ---

static void scan(const Expr* e, const Rational* power, Binomial* s);

// c times k^power (power whole)
static void times_constant(Binomial* s, const Rational* k, const Rational* power) {
    if (!is_whole(power) || (rat_is_zero(k) && rat_is_negative(power))) { s->ok = false; return; }
    Rational t;
    rat_init(&t);
    rat_pow_int(&t, k, (int)rat_num_si(power));
    rat_mul(&s->c, &s->c, &t);
    rat_clear(&t);
}

// whether P is a + b·x^n (a, b ≠ 0, n >= 2)
static bool is_binomial(const Polynomial* P) {
    return P->head && P->head->next && !P->head->next->next && P->head->next->exponent == 0 && P->head->exponent >= 2;
}

static bool same_poly(const Polynomial* A, const Polynomial* B) {
    Polynomial* d = poly_subtract(A, B);
    bool same = poly_is_zero(d);
    free_polynomial(d);
    return same;
}

// a polynomial factor to the power: a monomial k·x^j (power whole) or the base B
static void scan_poly(const Polynomial* P, const Rational* power, Binomial* s) {
    if (P->head && !P->head->next) {                    // k·x^j
        times_constant(s, &P->head->coeff, power);
        Rational j = rat_from_si(P->head->exponent, 1);
        rat_mul(&j, &j, power);
        rat_add(&s->m, &s->m, &j);
        rat_clear(&j);
        return;
    }
    if (!is_binomial(P) || (s->B && !same_poly(s->B, P))) { s->ok = false; return; }
    if (!s->B) s->B = poly_copy(P);
    rat_add(&s->p, &s->p, power);
}

// e to the power·q
static void scan_scaled(const Expr* e, const Rational* power, long num, long den, Binomial* s) {
    Rational t = rat_from_si(num, den);
    rat_mul(&t, &t, power);
    scan(e, &t, s);
    rat_clear(&t);
}

// the factors of a product or quotient, or a power of one
static void scan_binop(const Expr* e, const Rational* power, Binomial* s) {
    Rational q;
    rat_init(&q);
    if (e->binop.op == OP_MUL || e->binop.op == OP_DIV) {
        scan(e->binop.left, power, s);
        scan_scaled(e->binop.right, power, e->binop.op == OP_DIV ? -1 : 1, 1, s);
    } else if (e->binop.op == OP_POW && sqf_constant_of(e->binop.right, &q)) {
        Rational t;
        rat_init(&t);
        rat_mul(&t, power, &q);
        scan(e->binop.left, &t, s);
        rat_clear(&t);
    } else s->ok = false;
    rat_clear(&q);
}

// a rational subtree (a sum, x, an integer power of one) read through its canonical polynomial or fraction
static void scan_rational(const Expr* e, const Rational* power, Binomial* s) {
    Expr* c = canonicalize((Expr*)e);
    if (c && c->type == EXPR_POLY) scan_poly(c->poly, power, s);
    else if (c && c->type == EXPR_RATIONAL_FN) scan(c, power, s);
    else s->ok = false;
    if (c) free_expr(c);
}

static void scan(const Expr* e, const Rational* power, Binomial* s) {
    if (!s->ok) return;
    Rational minus = rat_from_si(-1, 1), neg_power;
    rat_init(&neg_power);
    rat_neg(&neg_power, power);
    switch (e->type) {
        case EXPR_CONST: times_constant(s, &e->constant, power); break;
        case EXPR_POLY: scan_poly(e->poly, power, s); break;
        case EXPR_RATIONAL_FN: scan_poly(e->ratfn.num, power, s); scan_poly(e->ratfn.den, &neg_power, s); break;
        case EXPR_NEG:                                  // −P under a fractional power: the polynomial −P
            if (!is_whole(power)) { scan_rational(e, power, s); break; }
            times_constant(s, &minus, power); scan(e->operand, power, s);
            break;
        case EXPR_SQRT: scan_scaled(e->fn_arg, power, 1, 2, s); break;
        case EXPR_BINOP:
            if (e->binop.op == OP_ADD || e->binop.op == OP_SUB) scan_rational(e, power, s);
            else scan_binop(e, power, s);
            break;
        case EXPR_VAR: scan_rational(e, power, s); break;
        default: s->ok = false;
    }
    rat_clear(&minus); rat_clear(&neg_power);
}

// f as c·x^m·B^p with m whole and p not; false otherwise
static bool binomial_form(const Expr* f, Binomial* s) {
    Rational one = rat_from_si(1, 1);
    s->c = rat_from_si(1, 1); rat_init(&s->m); rat_init(&s->p);
    s->B = NULL; s->ok = true;
    scan(f, &one, s);
    rat_clear(&one);
    return s->ok && s->B && is_whole(&s->m) && !is_whole(&s->p) && !rat_is_zero(&s->c);
}

static void binomial_free(Binomial* s) {
    rat_clear(&s->c); rat_clear(&s->m); rat_clear(&s->p);
    if (s->B) free_polynomial(s->B);
}

// --- the linear system ---

// a + b·X (B in X = x^n)
static Polynomial* base_in_X(const Binomial* s) {
    Polynomial* L = create_polynomial();
    add_term(L, &s->B->head->coeff, 1);
    add_term(L, &s->B->head->next->coeff, 0);
    return L;
}

// k·X^shift·(a + b·X)^d
static Polynomial* shifted_power(const Polynomial* L, long d, long shift, const Rational* k) {
    Polynomial* P = poly_pow(L, (unsigned)d), *S = create_polynomial(), *out;
    add_term(S, k, (int)shift);
    out = poly_multiply(P, S);
    free_polynomial(P); free_polynomial(S);
    return out;
}

// the image of q_j: (m0 + 1 + n·j)·a·X^(j − lo) + (m0 + 1 + n·j + e·n)·b·X^(j + 1 − lo)
static Polynomial* q_image(const Member* M, const Binomial* s, long j) {
    Rational lowc = rat_from_si(M->m0 + 1 + M->n * j, 1), highc, en = rat_from_si(M->n, 1);
    rat_init(&highc);
    rat_mul(&en, &en, &M->e);
    rat_add(&highc, &lowc, &en);
    rat_mul(&lowc, &lowc, &s->B->head->next->coeff);
    rat_mul(&highc, &highc, &s->B->head->coeff);
    Polynomial* P = create_polynomial();
    if (!rat_is_zero(&highc)) add_term(P, &highc, (int)(j + 1 - M->lo));
    if (!rat_is_zero(&lowc)) add_term(P, &lowc, (int)(j - M->lo));
    rat_clear(&lowc); rat_clear(&highc); rat_clear(&en);
    return P;
}

// the member's exponents for f's (m, p); false when (m0, p0) is f's own
static bool member_for(const Binomial* s, long m0, const Rational* p0, Member* M) {
    long m = rat_num_si(&s->m), n = polynomial_degree(s->B);
    if (m0 == m && rat_eq(p0, &s->p)) return false;
    Rational one = rat_from_si(1, 1), d;
    rat_init(&d);
    *M = (Member){ .m0 = m0, .n = n, .i = (m - m0) / n };
    rat_init(&M->p0); rat_set(&M->p0, p0);
    rat_init(&M->e); rat_add(&M->e, rat_cmp(&s->p, p0) < 0 ? &s->p : p0, &one);
    rat_sub(&d, &s->p, &M->e); M->dp = rat_num_si(&d) + 1;
    rat_sub(&d, p0, &M->e); M->d0 = rat_num_si(&d) + 1;
    M->lo = M->i < 0 ? M->i : 0;
    M->top = M->i + M->dp > M->d0 ? M->i + M->dp : M->d0;
    rat_clear(&one); rat_clear(&d);
    return true;
}

static void member_free(Member* M) { rat_clear(&M->p0); rat_clear(&M->e); }

// the q_j (j = lo .. top − 1) and c0 (last), or NULL when the system has no unique solution
static Vector* solved(const Member* M, const Binomial* s) {
    int unknowns = (int)(M->top - M->lo) + 1, rows = unknowns;
    Polynomial* L = base_in_X(s), *images[unknowns];
    for (long j = M->lo; j < M->top; j++) images[j - M->lo] = q_image(M, s, j);
    Rational one = rat_from_si(1, 1);
    images[unknowns - 1] = shifted_power(L, M->d0, -M->lo, &one);
    Polynomial* rhs = shifted_power(L, M->dp, M->i - M->lo, &s->c);
    Matrix* A = matrix_create(rows, unknowns);
    Vector* b = vector_create(rows);
    for (int r = 0; r < rows; r++) {
        for (int j = 0; j < unknowns; j++) poly_coeff(&MAT_AT(A, r, j), images[j], r);
        poly_coeff(&b->data[r], rhs, r);
    }
    LinSysResult* res = linsys_solve(A, b);
    Vector* out = res->status == LINSYS_UNIQUE && !rat_is_zero(&res->solution->data[unknowns - 1]) ? vector_copy(res->solution) : NULL;
    linsys_result_free(res); matrix_free(A); vector_free(b);
    for (int j = 0; j < unknowns; j++) free_polynomial(images[j]);
    free_polynomial(L); free_polynomial(rhs); rat_clear(&one);
    return out;
}

// --- the answer ---

// B^q as a tree (√ for ±1/2; a negative q as a quotient is the caller's)
static Expr* base_power(const Polynomial* B, const Rational* q) {
    Rational half = rat_from_si(1, 2);
    Expr* out = rat_eq(q, &half) ? create_sqrt(create_poly_expr(poly_copy(B))) : create_pow(create_poly_expr(poly_copy(B)), create_const_rat(q));
    rat_clear(&half);
    return out;
}

// num/den as a tree (a constant den folded)
static Expr* fraction_expr(const QFn* q) {
    if (polynomial_degree(q->den) > 0) return create_rational_fn(poly_copy(q->num), poly_copy(q->den));
    Rational d, one = rat_from_si(1, 1);
    rat_init(&d);
    poly_coeff(&d, q->den, 0);
    rat_div(&d, &one, &d);
    Expr* e = create_poly_expr(poly_scale(q->num, &d));
    rat_clear(&d); rat_clear(&one);
    return e;
}

// R·B^k for a whole k
static QFn times_base_power(const QFn* R, const Polynomial* B, long k) {
    Polynomial* Bk = poly_pow(B, (unsigned)(k < 0 ? -k : k));
    QFn bq = qfn_poly(Bk), inv = k < 0 ? qfn_inv(&bq) : qfn_copy(&bq), out = qfn_mul(R, &inv);
    free_polynomial(Bk); qfn_free(&bq); qfn_free(&inv);
    return out;
}

// R·B^e written as (R·B^(e − q))·B^q, q = e − whole
static Expr* algebraic_with(const QFn* R, const Polynomial* B, const Rational* e, long whole) {
    Rational q = rat_from_si(-whole, 1);
    rat_add(&q, &q, e);
    QFn P = times_base_power(R, B, whole);
    Expr* out;
    if (rat_is_negative(&q)) { rat_neg(&q, &q); out = create_div(fraction_expr(&P), base_power(B, &q)); }
    else out = create_mul(fraction_expr(&P), base_power(B, &q));
    qfn_free(&P); rat_clear(&q);
    return out;
}

// the shorter of the two (both taken)
static Expr* shorter_of(Expr* a, Expr* b) {
    if (elliptic_answer_cost(b) < elliptic_answer_cost(a)) { free_expr(a); return b; }
    free_expr(b);
    return a;
}

// G = x^(m0+1)·Q(x^n)·B^e from the solution, the shorter split of e; NULL when Q = 0
static Expr* algebraic_part(const Member* M, const Binomial* s, const Vector* v) {
    long low = M->m0 + 1 + M->n * M->lo, shift = low < 0 ? -low : 0;
    Polynomial* num = create_polynomial(), *den = create_polynomial();
    for (long j = M->top - 1; j >= M->lo; j--)
        if (!rat_is_zero(&v->data[j - M->lo])) add_term(num, &v->data[j - M->lo], (int)(M->m0 + 1 + M->n * j + shift));
    Rational one = rat_from_si(1, 1);
    add_term(den, &one, (int)shift);
    rat_clear(&one);
    if (poly_is_zero(num)) { free_polynomial(num); free_polynomial(den); return NULL; }
    QFn R = qfn_from(num, den);
    long fl = floor_of(&M->e);
    Expr* out = shorter_of(algebraic_with(&R, s->B, &M->e, fl), algebraic_with(&R, s->B, &M->e, fl + 1));
    qfn_free(&R);
    return out;
}

// x^m0·B^p0 as an integrand
static Expr* member_integrand(const Member* M, const Binomial* s) {
    Rational one = rat_from_si(1, 1), q;
    rat_init(&q); rat_abs(&q, &M->p0);
    Polynomial* xm = create_polynomial();
    add_term(xm, &one, (int)(M->m0 < 0 ? -M->m0 : M->m0));
    Expr* root = base_power(s->B, &q), *xpow = create_poly_expr(xm), *out;
    bool down = rat_is_negative(&M->p0);
    if (M->m0 >= 0) out = down ? create_div(xpow, root) : create_mul(xpow, root);
    else out = down ? create_div(create_const(1), create_mul(xpow, root)) : create_div(root, xpow);
    rat_clear(&one); rat_clear(&q);
    return out;
}

// G + c0·F0 for one member, or NULL
static Expr* through_member(const Member* M, const Binomial* s, Expr* (*integral)(const Expr*)) {
    Vector* v = solved(M, s);
    if (!v) return NULL;
    Expr* g = member_integrand(M, s), *F0 = integral(g), *out = NULL;
    free_expr(g);
    if (F0) {
        const Rational* c0 = &v->data[M->top - M->lo];
        Expr* tail = rat_is_one(c0) ? F0 : create_mul(create_const_rat(c0), F0);
        Expr* G = algebraic_part(M, s, v);
        out = G ? create_add(G, tail) : tail;
    }
    vector_free(v);
    return out;
}

Expr* binomial_reduced(const Expr* f, Expr* (*integral)(const Expr*)) {
    Binomial s;
    if (!binomial_form(f, &s)) { binomial_free(&s); return NULL; }
    long n = polynomial_degree(s.B), m = rat_num_si(&s.m), r = ((m % n) + n) % n;
    Rational pbar = rat_from_si(-floor_of(&s.p), 1), p0;
    rat_add(&pbar, &pbar, &s.p);                        // p's fraction in (0, 1)
    rat_init(&p0);
    Expr* best = NULL;
    for (int k = 0; k < 3; k++)
        for (int side = 0; side < 2; side++) {
            Rational shift = rat_from_si(-k, 1);
            rat_add(&p0, &pbar, &shift);
            rat_clear(&shift);
            Member M;
            if (!member_for(&s, side ? r - n : r, &p0, &M)) continue;
            Expr* F = through_member(&M, &s, integral);
            member_free(&M);
            if (F) best = best ? shorter_of(best, F) : F;
        }
    if (best && !sqrt_agrees(best, f)) { free_expr(best); best = NULL; }
    rat_clear(&pbar); rat_clear(&p0);
    binomial_free(&s);
    return best;
}
