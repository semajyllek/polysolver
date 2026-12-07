// Elliptic integrals of the first and second kind (elliptic.h): ∫ (A + B·ρ) dx where ρ is the product of the
// integrand's square roots as written, ρ² = U a cubic with three rational roots e1 > e2 > e3 and leading coefficient k.
//
// The reduction: B·ρ = N/(D·ρ) with N = num(B)·U, D = den(B), and N/(D·ρ) = (Q·ρ)' + (α + β·x)/ρ for a rational
// Q = P/W, W holding D's factors that divide U to their power and the others to one less (a simple pole off the
// branch points is a third-kind integral: no solution, refused). That is one linear system over Q, checked exactly.
//
// Legendre: on the bounded interval (a, b) where U > 0 (k > 0: (e3, e2); k < 0: (e2, e1)), with c the third root,
// w = (x − a)/(b − a) runs over (0, 1) and m = (b − a)/(c − a). With φ = asin(√w),
//   F(φ|m)' = w'/(2·√w·√(1 − w)·√(1 − m·w)),  E(φ|m)' = F(φ|m)'·(1 − m·w),
// and R = 2·(b − a)·√w·√(1 − w)·√(1 − m·w)/ρ satisfies R·F' = 1/ρ and R·E' = (1 − m·w)/ρ identically. R² is the
// constant 4/(k·(c − a)), so R is constant on every interval where the integrand is real, and d/dx (R·F) = R·F' there:
// the answer holds on each of them (off (a, b) its value is complex, with a constant imaginary part). Built from the
// written roots, not √U: where two radicands are negative the integrand is −1/√U.
// Then ∫ (α + β·x)/ρ = R·(A·F + B·E) with B = −β·(c − a) and A = α + β·c, since 1 − m·w = (c − x)/(c − a).
#include "elliptic.h"
#include "sqrtfield.h"
#include "factor.h"
#include "matrix.h"
#include <stdlib.h>

static const char* const NOT_CUBIC = "an elliptic integral whose radicand is not a cubic with three rational roots (not yet)";

// --- the integrand as A + B·ρ ---

typedef struct {
    SqfCtx c;
    Sqf s;
    int full;                   // the subset of every root: y_full = ρ
    Polynomial* U;              // ρ²
} Split;

static void split_free(Split* sp) {
    sqf_free(&sp->s);
    for (int i = 0; i < sp->c.n; i++) free_polynomial(sp->c.U[i]);
    if (sp->U) free_polynomial(sp->U);
}

// f = c[0] + c[full]·y_full with nothing on the other subsets; false otherwise
static bool split_integrand(const Expr* f, Split* sp, const char** why) {
    *sp = (Split){ .c = { 0 } };
    if (!sqf_form(f, &sp->c, &sp->s)) { *why = sp->c.why; return false; }
    sp->full = (1 << sp->c.n) - 1;
    bool ok = sp->c.n >= 1;
    for (int i = 0; i < sp->c.n && ok; i++) ok = !sp->c.sign[i];
    for (int S = 1; S < sp->s.size && ok; S++)
        if (S != sp->full && !poly_is_zero(sp->s.c[S].num)) ok = false;
    if (ok) sp->U = sqf_root_product(&sp->c, sp->full);
    if (!ok) *why = "square roots that do not combine into one elliptic radicand";
    return ok;
}

// --- the roots ---

typedef struct {
    Rational e[3];              // e[0] > e[1] > e[2]
    Rational k;                 // U's leading coefficient
} Cubic;

static void cubic_clear(Cubic* q) { for (int i = 0; i < 3; i++) rat_clear(&q->e[i]); rat_clear(&q->k); }

// U = k·(x − e1)(x − e2)(x − e3) with distinct rational roots; false otherwise
static bool cubic_roots(const Polynomial* U, Cubic* q) {
    if (polynomial_degree(U) != 3) return false;
    Factorization* fz = factorize(U);
    bool ok = fz && fz->count == 3;
    for (int i = 0; ok && i < 3; i++) ok = polynomial_degree(fz->factors[i]) == 1 && fz->multiplicities[i] == 1;
    for (int i = 0; i < 3; i++) rat_init(&q->e[i]);
    rat_init(&q->k);
    for (int i = 0; ok && i < 3; i++) {                 // the root −c0/c1 of c1·x + c0
        Rational c0, c1;
        rat_init(&c0); rat_init(&c1);
        poly_coeff(&c0, fz->factors[i], 0); poly_coeff(&c1, fz->factors[i], 1);
        rat_div(&q->e[i], &c0, &c1);
        rat_neg(&q->e[i], &q->e[i]);
        rat_clear(&c0); rat_clear(&c1);
    }
    if (fz) free_factorization(fz);
    for (int i = 0; ok && i < 3; i++)                   // sorted descending
        for (int j = i + 1; j < 3; j++) if (rat_cmp(&q->e[j], &q->e[i]) > 0) { Rational t = q->e[i]; q->e[i] = q->e[j]; q->e[j] = t; }
    if (ok) poly_coeff(&q->k, U, 3);
    if (!ok) cubic_clear(q);
    return ok;
}

// --- the reduction N/(D·ρ) = (P/W·ρ)' + (α + β·x)/ρ ---

typedef struct {
    Polynomial *P, *W;
    Rational alpha, beta;
} Reduced;

static void reduced_free(Reduced* r) { free_polynomial(r->P); free_polynomial(r->W); rat_clear(&r->alpha); rat_clear(&r->beta); }

// W: D's factors that divide U to their power, the others to one less
static Polynomial* pole_part(const Polynomial* D, const Polynomial* U) {
    Rational one = rat_from_si(1, 1);
    Polynomial* W = poly_constant(&one);
    rat_clear(&one);
    if (polynomial_degree(D) <= 0) return W;
    Factorization* fz = factorize(D);
    for (int i = 0; fz && i < fz->count; i++) {
        Polynomial* r = poly_mod(U, fz->factors[i]);
        int power = poly_is_zero(r) ? fz->multiplicities[i] : fz->multiplicities[i] - 1;
        free_polynomial(r);
        Polynomial* g = poly_pow(fz->factors[i], (unsigned)power), *t = poly_multiply(W, g);
        free_polynomial(g); free_polynomial(W);
        W = t;
    }
    if (fz) free_factorization(fz);
    return W;
}

// the image of one unknown: D·(2·(P'·W − P·W')·U + P·U'·W) for P = x^j (j >= 0), 2·D·W²·x^(−j−1) for α (j = −1), β (j = −2)
typedef struct {
    const Polynomial *N, *D, *U, *W;
} System;

static Polynomial* monomial_poly(int j) {
    Polynomial* p = create_polynomial();
    Rational one = rat_from_si(1, 1);
    add_term(p, &one, j);
    rat_clear(&one);
    return p;
}

static Polynomial* image_of(const System* s, int j) {
    Polynomial* W2 = poly_multiply(s->W, s->W), *D2 = poly_multiply(s->D, W2);
    Rational two = rat_from_si(2, 1);
    Polynomial* out;
    if (j < 0) {                                        // α: 2·D·W², β: 2·D·W²·x
        Polynomial* m = monomial_poly(j == -1 ? 0 : 1), *t = poly_multiply(D2, m);
        out = poly_scale(t, &two);
        free_polynomial(m); free_polynomial(t);
    } else {
        Polynomial* P = monomial_poly(j), *dP = poly_derivative(P), *dW = poly_derivative(s->W), *dU = poly_derivative(s->U);
        Polynomial* a = poly_multiply(dP, s->W), *b = poly_multiply(P, dW), *ab = poly_subtract(a, b), *abU = poly_multiply(ab, s->U);
        Polynomial* two_abU = poly_scale(abU, &two), *c = poly_multiply(P, dU), *cW = poly_multiply(c, s->W), *sum = poly_add(two_abU, cW);
        out = poly_multiply(s->D, sum);
        free_polynomial(P); free_polynomial(dP); free_polynomial(dW); free_polynomial(dU); free_polynomial(a); free_polynomial(b);
        free_polynomial(ab); free_polynomial(abU); free_polynomial(two_abU); free_polynomial(c); free_polynomial(cW); free_polynomial(sum);
    }
    free_polynomial(W2); free_polynomial(D2);
    rat_clear(&two);
    return out;
}

// 2·N·W²
static Polynomial* right_side(const System* s) {
    Polynomial* W2 = poly_multiply(s->W, s->W), *t = poly_multiply(s->N, W2);
    Rational two = rat_from_si(2, 1);
    Polynomial* out = poly_scale(t, &two);
    free_polynomial(W2); free_polynomial(t); rat_clear(&two);
    return out;
}

// Σ x_j·image_j − rhs, zero exactly when the solution is one
static bool identity_holds(const System* s, const Vector* x, int dp, const Polynomial* rhs) {
    Rational minus = rat_from_si(-1, 1);
    Polynomial* acc = poly_scale(rhs, &minus);
    for (int j = -2; j <= dp; j++) {
        Polynomial* im = image_of(s, j), *t = poly_scale(im, &x->data[j + 2]), *u = poly_add(acc, t);
        free_polynomial(im); free_polynomial(t); free_polynomial(acc);
        acc = u;
    }
    bool zero = poly_is_zero(acc);
    free_polynomial(acc); rat_clear(&minus);
    return zero;
}

static bool reduce(const System* s, Reduced* out) {
    int dn = polynomial_degree(s->N), dd = polynomial_degree(s->D), dw = polynomial_degree(s->W);
    int dp = dw + (dn - dd - 2 > 0 ? dn - dd - 2 : 0) + 1, n = dp + 3;   // unknowns β, α, p_0 .. p_dp
    Polynomial* images[n], *rhs = right_side(s);
    int rows = polynomial_degree(rhs) + 1;
    for (int j = 0; j < n; j++) { images[j] = image_of(s, j - 2); if (polynomial_degree(images[j]) + 1 > rows) rows = polynomial_degree(images[j]) + 1; }
    Matrix* A = matrix_create(rows, n);
    Vector* b = vector_create(rows);
    for (int r = 0; r < rows; r++) {
        for (int j = 0; j < n; j++) poly_coeff(&MAT_AT(A, r, j), images[j], r);
        poly_coeff(&b->data[r], rhs, r);
    }
    LinSysResult* res = linsys_solve(A, b);
    bool ok = res->status == LINSYS_UNIQUE && identity_holds(s, res->solution, dp, rhs);
    if (ok) {
        out->P = create_polynomial();
        for (int j = 0; j <= dp; j++) if (!rat_is_zero(&res->solution->data[j + 2])) add_term(out->P, &res->solution->data[j + 2], j);
        out->W = poly_copy(s->W);
        rat_init(&out->beta); rat_set(&out->beta, &res->solution->data[0]);
        rat_init(&out->alpha); rat_set(&out->alpha, &res->solution->data[1]);
    }
    linsys_result_free(res); matrix_free(A); vector_free(b);
    for (int j = 0; j < n; j++) free_polynomial(images[j]);
    free_polynomial(rhs);
    return ok;
}

// --- Legendre's form ---

// the polynomial (x − p)/q
static Polynomial* linear(const Rational* p, const Rational* q) {
    Polynomial* l = create_polynomial();
    Rational one = rat_from_si(1, 1), a, b;
    rat_init(&a); rat_init(&b);
    rat_div(&a, &one, q);
    rat_div(&b, p, q);
    rat_neg(&b, &b);
    add_term(l, &a, 1);
    add_term(l, &b, 0);
    rat_clear(&one); rat_clear(&a); rat_clear(&b);
    return l;
}

typedef struct {
    Rational a, b, c, m;        // w = (x − a)/(b − a), m = (b − a)/(c − a)
} Legendre;

static void legendre_clear(Legendre* L) { rat_clear(&L->a); rat_clear(&L->b); rat_clear(&L->c); rat_clear(&L->m); }

static Legendre legendre_of(const Cubic* q) {
    Legendre L;
    rat_init(&L.a); rat_init(&L.b); rat_init(&L.c); rat_init(&L.m);
    bool positive = !rat_is_negative(&q->k);           // k > 0: (e3, e2), else (e2, e1)
    rat_set(&L.a, &q->e[positive ? 2 : 0]);
    rat_set(&L.b, &q->e[1]);
    rat_set(&L.c, &q->e[positive ? 0 : 2]);
    Rational ba, ca;
    rat_init(&ba); rat_init(&ca);
    rat_sub(&ba, &L.b, &L.a); rat_sub(&ca, &L.c, &L.a);
    rat_div(&L.m, &ba, &ca);
    rat_clear(&ba); rat_clear(&ca);
    return L;
}

// 4·(x − a)·(b − x)·(c − x)/(c − a) = κ·U with κ > 0 (so R² = κ/(...) and R is real on (a, b))
static bool radicand_identity(const Legendre* L, const Polynomial* U) {
    Rational one = rat_from_si(1, 1), minus = rat_from_si(-1, 1), ca, four = rat_from_si(4, 1);
    rat_init(&ca);
    rat_sub(&ca, &L->c, &L->a);
    Polynomial* xa = linear(&L->a, &one), *xb = linear(&L->b, &minus), *xc = linear(&L->c, &minus);   // (x − b)/(−1) = b − x
    Polynomial* t1 = poly_multiply(xa, xb), *t2 = poly_multiply(t1, xc);
    Rational scale;
    rat_init(&scale);
    rat_div(&scale, &four, &ca);
    Polynomial* T = poly_scale(t2, &scale);
    Rational lt, lu;
    rat_init(&lt); rat_init(&lu);
    poly_coeff(&lt, T, 3); poly_coeff(&lu, U, 3);
    Polynomial* a = poly_scale(T, &lu), *b = poly_scale(U, &lt), *d = poly_subtract(a, b);
    Rational kappa;
    rat_init(&kappa);
    rat_div(&kappa, &lt, &lu);
    bool ok = poly_is_zero(d) && !rat_is_negative(&kappa) && !rat_is_zero(&kappa);
    free_polynomial(xa); free_polynomial(xb); free_polynomial(xc); free_polynomial(t1); free_polynomial(t2); free_polynomial(T);
    free_polynomial(a); free_polynomial(b); free_polynomial(d);
    rat_clear(&one); rat_clear(&minus); rat_clear(&ca); rat_clear(&four); rat_clear(&scale); rat_clear(&lt); rat_clear(&lu); rat_clear(&kappa);
    return ok;
}

static Expr* sqrt_of(Polynomial* p) { return create_sqrt(create_poly_expr(p)); }

// c with U = c·ℓ for linear U and ℓ, c > 0; false otherwise
static bool positive_multiple(const Polynomial* U, const Polynomial* l, Rational* c) {
    if (polynomial_degree(U) != 1) return false;
    Rational u1, l1, u0, l0, t;
    rat_init(&u1); rat_init(&l1); rat_init(&u0); rat_init(&l0); rat_init(&t);
    poly_coeff(&u1, U, 1); poly_coeff(&l1, l, 1); poly_coeff(&u0, U, 0); poly_coeff(&l0, l, 0);
    rat_div(c, &u1, &l1);
    rat_mul(&t, c, &l0);
    bool ok = rat_cmp(&t, &u0) == 0 && mpq_sgn(c->val) > 0;
    rat_clear(&u1); rat_clear(&l1); rat_clear(&u0); rat_clear(&l0); rat_clear(&t);
    return ok;
}

// R as κ·√s·rest: κ rational, s a squarefree integer (1 when there is none), rest the roots that do not cancel
typedef struct {
    Rational kappa;
    long s;
    Expr* rest;                 // NULL when R is the constant κ·√s
} Factor;

// √P = r·√s for a positive rational P (s squarefree, by trial division of the numerator·denominator)
static void square_part(const Rational* P, Rational* r, long* s) {
    mpz_t n;
    mpz_init(n);
    mpz_mul(n, mpq_numref(P->val), mpq_denref(P->val));   // √(p/q) = √(p·q)/q
    long out = 1, root = 1;
    for (long d = 2; mpz_cmp_ui(n, 1) > 0 && d < 100000; d++)
        while (mpz_divisible_ui_p(n, (unsigned long)d)) {
            mpz_divexact_ui(n, n, (unsigned long)d);
            if (mpz_divisible_ui_p(n, (unsigned long)d)) { mpz_divexact_ui(n, n, (unsigned long)d); root *= d; }
            else out *= d;
        }
    out *= mpz_get_si(n);                               // a large prime left over stays under the root
    *s = out;
    Rational rr = rat_from_si(root, 1), q;
    rat_init(&q);
    mpq_set_z(q.val, mpq_denref(P->val));
    rat_div(r, &rr, &q);
    rat_clear(&rr); rat_clear(&q);
    mpz_clear(n);
}

static Expr* times(Expr* acc, Expr* f) { return acc ? create_mul(acc, f) : f; }

// R = 2·(b − a)·√w·√(1 − w)·√(1 − m·w)/ρ, each √ℓ over a written √U_i = c·ℓ (c > 0) cancelled to 1/√c (exact on every
// branch): κ·√s·rest, a constant when all three cancel
static Factor locally_constant(const Legendre* L, const Split* sp) {
    Rational ba, ab, ca, c, P;
    rat_init(&ba); rat_init(&ab); rat_init(&ca); rat_init(&c);
    P = rat_from_si(1, 1);
    rat_sub(&ba, &L->b, &L->a); rat_sub(&ab, &L->a, &L->b); rat_sub(&ca, &L->a, &L->c);
    Polynomial* l[3] = { linear(&L->a, &ba), linear(&L->b, &ab), linear(&L->c, &ca) };   // w, 1 − w, 1 − m·w
    bool used[SQF_ROOTS] = { false };
    Expr* top = NULL, *divisor = NULL;
    for (int j = 0; j < 3; j++) {
        int hit = -1;
        for (int i = 0; i < sp->c.n && hit < 0; i++) if (!used[i] && positive_multiple(sp->c.U[i], l[j], &c)) hit = i;
        if (hit >= 0) { used[hit] = true; rat_mul(&P, &P, &c); free_polynomial(l[j]); }
        else top = times(top, sqrt_of(l[j]));
    }
    for (int i = 0; i < sp->c.n; i++)                   // the written roots left over
        if (!used[i]) divisor = times(divisor, create_sqrt(create_poly_expr(poly_copy(sp->c.U[i]))));
    Factor f = { .s = 1, .rest = NULL };
    rat_init(&f.kappa);
    Rational r;                                         // 2·(b − a)/√P = 2·(b − a)·r·√s/P
    rat_init(&r);
    square_part(&P, &r, &f.s);
    rat_add(&f.kappa, &ba, &ba);
    rat_mul(&f.kappa, &f.kappa, &r);
    rat_div(&f.kappa, &f.kappa, &P);
    if (top || divisor) f.rest = divisor ? create_div(top ? top : create_const(1), divisor) : top;
    rat_clear(&ba); rat_clear(&ab); rat_clear(&ca); rat_clear(&c); rat_clear(&P); rat_clear(&r);
    return f;
}

// κ·(A·F(φ|m) + B·E(φ|m)) with B = −β·(c − a), A = α + β·c; NULL when both are 0
static Expr* legendre_terms(const Legendre* L, const Reduced* r, const Rational* kappa) {
    Rational A, B, ca;
    rat_init(&A); rat_init(&B); rat_init(&ca);
    rat_sub(&ca, &L->c, &L->a);
    rat_mul(&B, &r->beta, &ca); rat_neg(&B, &B);
    rat_mul(&A, &r->beta, &L->c); rat_add(&A, &A, &r->alpha);
    rat_mul(&A, &A, kappa); rat_mul(&B, &B, kappa);
    Rational ba;
    rat_init(&ba);
    rat_sub(&ba, &L->b, &L->a);
    Expr* phi_F = create_function(EXPR_ASIN, sqrt_of(linear(&L->a, &ba)));
    Expr* phi_E = expr_copy(phi_F);
    Expr* F = rat_is_zero(&A) ? NULL : create_mul(create_const_rat(&A), create_elliptic(EXPR_ELLIPTIC_F, phi_F, create_const_rat(&L->m)));
    Expr* E = rat_is_zero(&B) ? NULL : create_mul(create_const_rat(&B), create_elliptic(EXPR_ELLIPTIC_E, phi_E, create_const_rat(&L->m)));
    if (!F) free_expr(phi_F);
    if (!E) free_expr(phi_E);
    rat_clear(&A); rat_clear(&B); rat_clear(&ca); rat_clear(&ba);
    return F && E ? create_add(F, E) : F ? F : E;
}

// A + B·(c − x)/(c − a) ≡ α + β·x (the coefficients of the two kinds, checked)
static bool kinds_identity(const Legendre* L, const Reduced* r) {
    Rational A, B, ca, lhs0, lhs1, t;
    rat_init(&A); rat_init(&B); rat_init(&ca); rat_init(&lhs0); rat_init(&lhs1); rat_init(&t);
    rat_sub(&ca, &L->c, &L->a);
    rat_mul(&B, &r->beta, &ca); rat_neg(&B, &B);
    rat_mul(&A, &r->beta, &L->c); rat_add(&A, &A, &r->alpha);
    rat_div(&t, &B, &ca);                               // B/(c − a)
    rat_mul(&lhs0, &t, &L->c); rat_add(&lhs0, &lhs0, &A);
    rat_neg(&lhs1, &t);
    bool ok = rat_cmp(&lhs0, &r->alpha) == 0 && rat_cmp(&lhs1, &r->beta) == 0;
    rat_clear(&A); rat_clear(&B); rat_clear(&ca); rat_clear(&lhs0); rat_clear(&lhs1); rat_clear(&t);
    return ok;
}

// --- the answer ---

static Expr* rational_part(const QFn* a) {
    if (poly_is_zero(a->num)) return NULL;
    Expr* r = create_rational_fn(poly_copy(a->num), poly_copy(a->den));
    Expr* out = integrate(r, "x");
    free_expr(r);
    return out;
}

static Expr* plus(Expr* acc, Expr* t) { return !t ? acc : !acc ? t : create_add(acc, t); }

// (P/W)·ρ + R·(A·F + B·E)
static Expr* algebraic_and_elliptic(const Split* sp, const Reduced* r, const Legendre* L) {
    Expr* rho = sqf_root_expr(&sp->c, sp->full);
    Expr* out = NULL;
    if (!poly_is_zero(r->P)) out = create_mul(create_rational_fn(poly_copy(r->P), poly_copy(r->W)), expr_copy(rho));
    Factor R = locally_constant(L, sp);
    Expr* terms = legendre_terms(L, r, &R.kappa);
    if (terms && R.s != 1) terms = create_mul(create_sqrt(create_const(R.s)), terms);
    if (terms && R.rest) terms = create_mul(R.rest, terms);
    else if (R.rest) free_expr(R.rest);
    if (terms) out = plus(out, terms);
    rat_clear(&R.kappa);
    free_expr(rho);
    return out;
}

Expr* integrate_elliptic(const Expr* f, const char** why) {
    Split sp;
    if (!split_integrand(f, &sp, why)) { split_free(&sp); return NULL; }
    Cubic q;
    if (!cubic_roots(sp.U, &q)) { *why = NOT_CUBIC; split_free(&sp); return NULL; }
    const QFn* B = &sp.s.c[sp.full];
    Polynomial* N = poly_multiply(B->num, sp.U), *W = pole_part(B->den, sp.U);
    System sys = { N, B->den, sp.U, W };
    Reduced r;
    Legendre L = legendre_of(&q);
    Expr* out = NULL;
    if (!reduce(&sys, &r)) *why = "an elliptic integral of the third kind (not yet)";
    else {
        if (radicand_identity(&L, sp.U) && kinds_identity(&L, &r)) {
            Expr* a = rational_part(&sp.s.c[0]);
            Expr* e = algebraic_and_elliptic(&sp, &r, &L);
            out = plus(a, e);
            if (!out) out = create_const(0);
        } else *why = "an internal identity of the Legendre form failed";
        reduced_free(&r);
    }
    legendre_clear(&L); cubic_clear(&q);
    free_polynomial(N); free_polynomial(W);
    split_free(&sp);
    return out;
}
