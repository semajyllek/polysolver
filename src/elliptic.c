// Elliptic integrals of the first and second kind (elliptic.h): ∫ (A + B·ρ) dx where ρ is the product of the
// integrand's square roots as written and ρ² = U is a cubic with three rational roots, or a biquadratic
// C·(x² − p)·(x² − q) with rational p ≠ q, both nonzero, or A + B·x² + C·x⁴ positive on the whole line (φ = 2·atan(q·x)),
// or a cubic with one rational root and a complex pair (through u = √(±(x − r))), or a binomial a + b·xⁿ (n = 3, 4)
// with irrational roots (through x = k·t, kⁿ = |a/b|), both at the end.
//
// Legendre's data: a rational function w with values in (0, 1) on a bounded interval of U > 0 (or a whole half-line
// or line when there is none), and m, such that 4·w·(1 − w)·(1 − m·w)/(w'²·U) is a positive constant (checked
// exactly). With φ = asin(s), s² = w,
//   F(φ|m)' = w'/(2·s·√(1 − w)·√(1 − m·w)),  E(φ|m)' = F(φ|m)'·(1 − m·w),
// and R = 2·s·√(1 − w)·√(1 − m·w)/(w'·ρ) gives R·F' = 1/ρ and R·E' = (1 − m·w)/ρ identically. R² is that constant,
// so R is constant on every interval where the integrand is real and d/dx (R·F) = R·F' there, as long as φ is real:
// asin(√w) is real only where 0 <= w <= 1, and past it (on a cut of asin) F is complex and its derivative a matter of
// convention, so the answer holds on the intervals where w is in [0, 1]. w is chosen on the interval where the written
// roots are all real (the principal domain), and every answer must be real somewhere there (covers_principal_domain).
// R is built from the written roots, not √U (where two radicands are negative the integrand is −1/√U).
//
// The reduction: B·ρ = N/(D·ρ), N = num(B)·U, D = den(B), and N/(D·ρ) = (P/W·ρ)' + Σ c_i·K_i/ρ with the kinds
// K = 1 and g = 1 − m·w (and x for a biquadratic, elementary through u = x²): one linear system over Q, checked
// exactly. W holds the factors of D·den(g) that divide U to their power and the others to one less; no solution
// means a third-kind integral (a simple pole off the branch points), refused. Then ∫ = (P/W)·ρ + R·(c_0·F + c_1·E).
#include "elliptic.h"
#include "sqrtfield.h"
#include "factor.h"
#include "matrix.h"
#include "expfield.h"
#include "kpoly.h"
#include "algsqrt.h"
#include "roots.h"
#include "surd.h"
#include "surdfold.h"
#include "radicalbase.h"
#include "answerrules.h"
#include "binomreduce.h"
#include "ellcollect.h"
#include <stdlib.h>
#include <math.h>

static const char* const NOT_HANDLED = "an elliptic integral whose radicand is not a cubic with three rational roots or a biquadratic with rational roots in x^2 or positive on the whole line (not yet)";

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
} CubicRoots;

static void cubic_clear(CubicRoots* q) { for (int i = 0; i < 3; i++) rat_clear(&q->e[i]); rat_clear(&q->k); }

// U = k·(x − e1)(x − e2)(x − e3) with distinct rational roots; false otherwise
static bool cubic_roots(const Polynomial* U, CubicRoots* q) {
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

// --- the biquadratic C·(x² − p)·(x² − q) ---

typedef struct {
    Rational p, q, C;           // p > q, the roots of C·t² + B·t + A
} Biquadratic;

static void biquadratic_clear(Biquadratic* b) { rat_clear(&b->p); rat_clear(&b->q); rat_clear(&b->C); }

// U = C·x⁴ + B·x² + A with rational, distinct, nonzero roots in x²; false otherwise
static bool biquadratic_roots(const Polynomial* U, Biquadratic* b) {
    if (polynomial_degree(U) != 4) return false;
    Rational c[5];
    for (int k = 0; k < 5; k++) { rat_init(&c[k]); poly_coeff(&c[k], U, k); }
    bool ok = rat_is_zero(&c[1]) && rat_is_zero(&c[3]) && !rat_is_zero(&c[0]);
    Rational d, t, root;
    rat_init(&d); rat_init(&t); rat_init(&root);
    rat_mul(&d, &c[2], &c[2]);                          // Δ = B² − 4·A·C, a nonzero square
    rat_mul(&t, &c[0], &c[4]);
    Rational four = rat_from_si(4, 1);
    rat_mul(&t, &t, &four);
    rat_sub(&d, &d, &t);
    ok = ok && mpq_sgn(d.val) > 0 && sqf_rational_square(&d);
    rat_init(&b->p); rat_init(&b->q); rat_init(&b->C);
    if (ok) {
        mpz_t n, m;
        mpz_inits(n, m, NULL);
        mpz_sqrt(n, mpq_numref(d.val)); mpz_sqrt(m, mpq_denref(d.val));
        mpq_set_num(root.val, n); mpq_set_den(root.val, m); mpq_canonicalize(root.val);
        mpz_clears(n, m, NULL);
        Rational two_c = rat_from_si(2, 1), minus_b;   // t = (−B ± √Δ)/(2C)
        rat_init(&minus_b);
        rat_mul(&two_c, &two_c, &c[4]);
        rat_neg(&minus_b, &c[2]);
        rat_add(&b->p, &minus_b, &root); rat_div(&b->p, &b->p, &two_c);
        rat_sub(&b->q, &minus_b, &root); rat_div(&b->q, &b->q, &two_c);
        if (rat_cmp(&b->q, &b->p) > 0) { Rational s = b->p; b->p = b->q; b->q = s; }
        rat_set(&b->C, &c[4]);
        rat_clear(&two_c); rat_clear(&minus_b);
    }
    for (int k = 0; k < 5; k++) rat_clear(&c[k]);
    rat_clear(&d); rat_clear(&t); rat_clear(&root); rat_clear(&four);
    if (!ok) biquadratic_clear(b);
    return ok;
}

// --- Legendre's data ---

typedef struct {
    QFn w;
    Rational m;
    bool odd_kind;              // x/ρ is a kind of its own (biquadratics)
    bool atan_form;             // complex roots in x²: φ = 2·atan(q·x), q² = √(C/A) rational, w = sin²φ
    Rational q2, A;
    bool quartic_q;             // the same with C/A not a square: kinds 1, x², x over Q, constants in (A·C)^(1/4)
    Rational B, C;
} Legendre;

static void legendre_free(Legendre* L) {
    qfn_free(&L->w);
    if (!L->quartic_q) rat_clear(&L->m);
    if (L->atan_form || L->quartic_q) { rat_clear(&L->q2); rat_clear(&L->A); }
    if (L->quartic_q) { rat_clear(&L->B); rat_clear(&L->C); }
}

// c0 + c1·x + c2·x² as a polynomial (c1, c2 NULL for 0)
static Polynomial* quadratic(const Rational* c0, const Rational* c1, const Rational* c2) {
    Polynomial* p = create_polynomial();
    if (c2 && !rat_is_zero(c2)) add_term(p, c2, 2);
    if (c1 && !rat_is_zero(c1)) add_term(p, c1, 1);
    if (!rat_is_zero(c0)) add_term(p, c0, 0);
    return p;
}

static QFn ratio(Polynomial* num, Polynomial* den) { return qfn_from(num, den); }

// U > 0 on a bounded interval (a, b) between two roots and on the half-line past the third root c, with
// m = (b − a)/(c − a) on both: w = (x − a)/(b − a) on the bounded one, w = (c − a)/(x − a) on the half-line (both in
// (0, 1) there). The amplitude asin(√w) is real only on its own interval (past it the derivative flips sign under
// asin's branch cut), so the interval chosen is the one where every written root is real, the bounded one otherwise.
static Legendre cubic_legendre(const CubicRoots* q, bool half_line) {
    bool positive = !rat_is_negative(&q->k);           // k > 0: (e3, e2) and x > e1, else (e2, e1) and x < e3
    const Rational *a = &q->e[positive ? 2 : 0], *b = &q->e[1], *c = &q->e[positive ? 0 : 2];
    Rational ba, ca, na, one = rat_from_si(1, 1), zero;
    rat_init(&ba); rat_init(&ca); rat_init(&na); rat_init(&zero);
    rat_sub(&ba, b, a); rat_sub(&ca, c, a); rat_neg(&na, a);
    Legendre L = { .w = half_line ? ratio(poly_constant(&ca), quadratic(&na, &one, NULL))
                                  : ratio(quadratic(&na, &one, &zero), poly_constant(&ba)) };
    rat_init(&L.m);
    rat_div(&L.m, &ba, &ca);
    rat_clear(&ba); rat_clear(&ca); rat_clear(&na); rat_clear(&one); rat_clear(&zero);
    return L;
}

// whether every written root (not the sign roots) is real at x0
static bool roots_real_at(const SqfCtx* c, double x0) {
    for (int i = 0; i < c->n; i++) if (!c->sign[i] && poly_evaluate(c->U[i], x0) <= 0) return false;
    return true;
}

// a point of the interval to take, set while a substitution integrates (the image of a point where the original
// written roots are real; NAN when none is set)
static double interval_hint = NAN;

// the half-line past the outer root when the written roots are all real there and not on the bounded interval (or the
// hint is on it)
static bool prefers_half_line(const CubicRoots* q, const SqfCtx* c) {
    bool positive = !rat_is_negative(&q->k);
    double a = rat_to_double(&q->e[positive ? 2 : 0]), b = rat_to_double(&q->e[1]), outer = rat_to_double(&q->e[positive ? 0 : 2]);
    if (!isnan(interval_hint)) return positive ? interval_hint > outer : interval_hint < outer;
    return roots_real_at(c, outer + (positive ? 1 : -1)) && !roots_real_at(c, (a + b) / 2);
}

// U = C·(x² − p)·(x² − q), p > q: by the signs of C, p and q (false where U > 0 nowhere)
//   C > 0, 0 < q < p: w = x²/q, m = q/p (x² < q), or w = p/x² (x² > p, when the written roots are real only there)
//                                                  C < 0, 0 < q < p: w = (p − x²)/(p − q), m = (p − q)/p
//   C < 0, q < 0 < p: w = x²/p, m = p/q           C > 0, q < 0 < p: w = p/x², m = q/p
//   C > 0, q < p < 0: w = x²/(x² − q), m = (p − q)/p
static bool biquadratic_legendre(const Biquadratic* b, bool outside, Legendre* L) {
    int sc = mpq_sgn(b->C.val), sp = mpq_sgn(b->p.val), sq = mpq_sgn(b->q.val);
    Rational one = rat_from_si(1, 1), mone = rat_from_si(-1, 1), zero, nq, pq;
    rat_init(&zero); rat_init(&nq); rat_init(&pq);
    rat_neg(&nq, &b->q); rat_sub(&pq, &b->p, &b->q);
    rat_init(&L->m);
    L->odd_kind = true;
    L->atan_form = false;
    L->quartic_q = false;
    bool ok = true;
    if (sc > 0 && sq > 0 && outside) { L->w = ratio(poly_constant(&b->p), quadratic(&zero, NULL, &one)); rat_div(&L->m, &b->q, &b->p); }
    else if (sc > 0 && sq > 0) { L->w = ratio(quadratic(&zero, NULL, &one), poly_constant(&b->q)); rat_div(&L->m, &b->q, &b->p); }
    else if (sc < 0 && sq > 0) { L->w = ratio(quadratic(&b->p, NULL, &mone), poly_constant(&pq)); rat_div(&L->m, &pq, &b->p); }
    else if (sc < 0 && sq < 0 && sp > 0) { L->w = ratio(quadratic(&zero, NULL, &one), poly_constant(&b->p)); rat_div(&L->m, &b->p, &b->q); }
    else if (sc > 0 && sq < 0 && sp > 0) { L->w = ratio(poly_constant(&b->p), quadratic(&zero, NULL, &one)); rat_div(&L->m, &b->q, &b->p); }
    else if (sc > 0 && sp < 0) { L->w = ratio(quadratic(&zero, NULL, &one), quadratic(&nq, NULL, &one)); rat_div(&L->m, &pq, &b->p); }
    else ok = false;
    if (!ok) rat_clear(&L->m);
    rat_clear(&one); rat_clear(&mone); rat_clear(&zero); rat_clear(&nq); rat_clear(&pq);
    return ok;
}

// U = C·x⁴ + B·x² + A with A, C > 0 and U > 0 on the whole line (B² < 4·A·C, or B > 0): q⁴ = C/A, m = 1/2 − B·q²/(4·C),
// φ = 2·atan(q·x), w = sin²φ = 4·q²·x²/(1 + q²·x²)²; then 1 − m·w = U/(A·(1 + q²·x²)²) and F' = 2·q·√A/√U everywhere.
// C/A a rational square: w over Q (atan_form); otherwise q² is irrational and only A, B, C are kept (quartic_q)
static bool positive_on_line(const Rational c[5]) {
    if (!rat_is_zero(&c[1]) || !rat_is_zero(&c[3]) || mpq_sgn(c[0].val) <= 0 || mpq_sgn(c[4].val) <= 0) return false;
    Rational d, t, four = rat_from_si(4, 1);
    rat_init(&d); rat_init(&t);
    rat_mul(&d, &c[2], &c[2]); rat_mul(&t, &c[0], &c[4]); rat_mul(&t, &t, &four); rat_sub(&d, &d, &t);
    bool ok = mpq_sgn(d.val) < 0 || (mpq_sgn(d.val) > 0 && mpq_sgn(c[2].val) > 0);
    rat_clear(&d); rat_clear(&t); rat_clear(&four);
    return ok;
}

// q² = √(C/A), m and w over Q
static void square_ratio_legendre(const Rational c[5], const Rational* ratio_ca, Legendre* L) {
    L->atan_form = true;
    rat_init(&L->q2); rat_init(&L->A); rat_init(&L->m);
    mpz_t a, b;
    mpz_inits(a, b, NULL);
    mpz_sqrt(a, mpq_numref(ratio_ca->val)); mpz_sqrt(b, mpq_denref(ratio_ca->val));
    mpq_set_num(L->q2.val, a); mpq_set_den(L->q2.val, b); mpq_canonicalize(L->q2.val);
    mpz_clears(a, b, NULL);
    rat_set(&L->A, &c[0]);
    Rational half = rat_from_si(1, 2), four = rat_from_si(4, 1), bq;   // m = 1/2 − B·q²/(4C)
    rat_init(&bq);
    rat_mul(&bq, &c[2], &L->q2); rat_div(&bq, &bq, &four); rat_div(&bq, &bq, &c[4]);
    rat_sub(&L->m, &half, &bq);
    Rational zero, one = rat_from_si(1, 1), q4;            // w = 4q²x²/(1 + q²x²)²
    rat_init(&zero); rat_init(&q4);
    rat_mul(&q4, &four, &L->q2);
    Polynomial* top = quadratic(&zero, NULL, &q4), *base = quadratic(&one, NULL, &L->q2), *base2 = poly_multiply(base, base);
    L->w = ratio(top, base2);
    free_polynomial(base);
    rat_clear(&half); rat_clear(&bq); rat_clear(&four); rat_clear(&zero); rat_clear(&one); rat_clear(&q4);
}

// A, B, C kept, C/A in q2; w a placeholder (unused)
static void quartic_legendre(const Rational c[5], const Rational* ratio_ca, Legendre* L) {
    L->quartic_q = true;
    rat_init(&L->q2); rat_init(&L->A); rat_init(&L->B); rat_init(&L->C);
    rat_set(&L->q2, ratio_ca); rat_set(&L->A, &c[0]); rat_set(&L->B, &c[2]); rat_set(&L->C, &c[4]);
    L->w = qfn_const(1, 1);
}

static bool complex_biquadratic_legendre(const Polynomial* U, Legendre* L) {
    if (polynomial_degree(U) != 4) return false;
    Rational c[5], ratio_ca;
    for (int k = 0; k < 5; k++) { rat_init(&c[k]); poly_coeff(&c[k], U, k); }
    rat_init(&ratio_ca);
    bool ok = positive_on_line(c);
    if (ok) {
        *L = (Legendre){ .odd_kind = true };
        rat_div(&ratio_ca, &c[4], &c[0]);
        if (sqf_rational_square(&ratio_ca)) square_ratio_legendre(c, &ratio_ca, L);
        else quartic_legendre(c, &ratio_ca, L);
    }
    for (int k = 0; k < 5; k++) rat_clear(&c[k]);
    rat_clear(&ratio_ca);
    return ok;
}

// g = 1 − m·w
static QFn second_kind(const Legendre* L) {
    QFn m = qfn_rat(&L->m), mw = qfn_mul(&m, &L->w), one = qfn_const(1, 1), g = qfn_add(&one, &mw, -1);
    qfn_free(&m); qfn_free(&mw); qfn_free(&one);
    return g;
}

// 4·w·(1 − w)·(1 − m·w)/(w'²·U) is a positive constant (R², into *K)
static bool radicand_identity(const Legendre* L, const Polynomial* U, Rational* K) {
    if (L->quartic_q) return true;                      // no rational w: the kinds are 1, x², x, see quartic_answer
    if (L->atan_form) {                                 // g·A·(1 + q²x²)² ≡ U, and R = 1/(2·q·√A): K = 1/(4·q²·A)
        Rational one = rat_from_si(1, 1);
        Polynomial* base = quadratic(&one, NULL, &L->q2), *b2 = poly_multiply(base, base), *bA = poly_scale(b2, &L->A);
        QFn g = second_kind(L), side = qfn_poly(bA), prod = qfn_mul(&g, &side), u = qfn_poly(U), diff = qfn_add(&prod, &u, -1);
        bool ok = qfn_is_zero(&diff);
        rat_set_si(K, 4, 1);
        rat_mul(K, K, &L->q2); rat_mul(K, K, &L->A);
        rat_div(K, &one, K);
        free_polynomial(base); free_polynomial(b2); free_polynomial(bA);
        qfn_free(&g); qfn_free(&side); qfn_free(&prod); qfn_free(&u); qfn_free(&diff); rat_clear(&one);
        return ok;
    }
    QFn one = qfn_const(1, 1), four = qfn_const(4, 1), w1 = qfn_add(&one, &L->w, -1), g = second_kind(L), dw = qfn_derivative(&L->w);
    QFn a = qfn_mul(&four, &L->w), b = qfn_mul(&a, &w1), c = qfn_mul(&b, &g), dw2 = qfn_mul(&dw, &dw), u = qfn_poly(U), du = qfn_mul(&dw2, &u);
    QFn inv = qfn_inv(&du), r = qfn_mul(&c, &inv);
    bool ok = qfn_constant(&r, K) && mpq_sgn(K->val) > 0;
    qfn_free(&one); qfn_free(&four); qfn_free(&w1); qfn_free(&g); qfn_free(&dw); qfn_free(&a); qfn_free(&b); qfn_free(&c);
    qfn_free(&dw2); qfn_free(&u); qfn_free(&du); qfn_free(&inv); qfn_free(&r);
    return ok;
}

// --- the reduction N/(D·ρ) = (P/W·ρ)' + Σ c_i·K_i/ρ ---

enum { MAX_POLES = 4, MAX_KINDS = 5 + MAX_POLES };

typedef struct {
    const Polynomial *N, *D, *U;
    Polynomial* W;              // the poles of P/W
    Polynomial* G;              // the kinds' common denominator
    Polynomial* KG[MAX_KINDS];  // K_i·G, polynomials
    int kinds;
    int base_kinds;             // 1, g, x, the atan form's third kinds; then 1/(1 − n_i·w) for Π(n_i)
    Rational pn[MAX_POLES];
    int poles;
} System;

static void system_free(System* s) {
    free_polynomial(s->W); free_polynomial(s->G);
    for (int i = 0; i < s->kinds; i++) free_polynomial(s->KG[i]);
    for (int i = 0; i < s->poles; i++) rat_clear(&s->pn[i]);
}

// c with w ≡ c on the roots of d (w constant there: a rational pole in x, or in x² for even w); false otherwise
static bool w_on_factor(const QFn* w, const Polynomial* d, Rational* c) {
    Polynomial* a = poly_mod(w->num, d), *b = poly_mod(w->den, d);
    bool ok = !poly_is_zero(b);
    if (ok && poly_is_zero(a)) rat_set_si(c, 0, 1);
    else if (ok) {
        Rational la, lb;
        rat_init(&la); rat_init(&lb);
        poly_coeff(&la, a, polynomial_degree(a)); poly_coeff(&lb, b, polynomial_degree(b));
        rat_div(c, &la, &lb);
        Polynomial* cb = poly_scale(b, c);
        ok = polynomial_degree(a) == polynomial_degree(b) && sqf_same_poly(cb, a);
        free_polynomial(cb);
        rat_clear(&la); rat_clear(&lb);
    }
    free_polynomial(a); free_polynomial(b);
    return ok;
}

// n = 1/c for each factor of D off U's roots where w ≡ c ≠ 0 (and n ≠ 1, m: not a branch point), distinct, into s
static void pole_characteristics(System* s, const Legendre* L) {
    s->poles = 0;
    if (L->quartic_q || polynomial_degree(s->D) <= 0) return;
    Factorization* fz = factorize(s->D);
    Rational c, n;
    rat_init(&c); rat_init(&n);
    for (int i = 0; fz && i < fz->count && s->poles < MAX_POLES; i++) {
        Polynomial* r = poly_mod(s->U, fz->factors[i]);
        bool off = !poly_is_zero(r);
        free_polynomial(r);
        if (!off || !w_on_factor(&L->w, fz->factors[i], &c) || rat_is_zero(&c)) continue;
        Rational one = rat_from_si(1, 1);
        rat_div(&n, &one, &c);
        rat_clear(&one);
        bool fresh = !rat_is_one(&n) && rat_cmp(&n, &L->m) != 0;
        for (int j = 0; j < s->poles && fresh; j++) fresh = rat_cmp(&s->pn[j], &n) != 0;
        if (fresh) { rat_init(&s->pn[s->poles]); rat_set(&s->pn[s->poles++], &n); }
    }
    if (fz) free_factorization(fz);
    rat_clear(&c); rat_clear(&n);
}

// 1/(1 − n·w)
static QFn pi_kind(const Legendre* L, const Rational* n) {
    QFn nq = qfn_rat(n), nw = qfn_mul(&nq, &L->w), one = qfn_const(1, 1), d = qfn_add(&one, &nw, -1), k = qfn_inv(&d);
    qfn_free(&nq); qfn_free(&nw); qfn_free(&one); qfn_free(&d);
    return k;
}

// the factors of a product that divide U to their power, the others to one less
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

static Polynomial* monomial_poly(int j) {
    Polynomial* p = create_polynomial();
    Rational one = rat_from_si(1, 1);
    add_term(p, &one, j);
    rat_clear(&one);
    return p;
}

// the kinds K_i over one denominator G, and W from D·G
// the third kinds of the atan form: (U − x·U'/2)/(U + sign·c²·x²) with U + sign·c²·x² = A·(1 ± q²·x²)², the
// derivatives over ρ of atan(c·x/ρ)/c (sign +1, c² = 2·A·q² − B) and atanh(c·x/ρ)/c (sign −1, c² = 2·A·q² + B)
static void third_kind_c2(const Legendre* L, const Polynomial* U, int sign, Rational* c2) {
    Rational b, two = rat_from_si(2, 1);
    rat_init(&b);
    poly_coeff(&b, U, 2);
    rat_mul(c2, &two, &L->A); rat_mul(c2, c2, &L->q2);
    if (sign > 0) rat_sub(c2, c2, &b); else rat_add(c2, c2, &b);
    rat_clear(&b); rat_clear(&two);
}

static QFn third_kind(const Legendre* L, const Polynomial* U, int sign) {
    Rational c2, half = rat_from_si(1, 2), zero;
    rat_init(&c2); rat_init(&zero);
    third_kind_c2(L, U, sign, &c2);
    if (sign < 0) rat_neg(&c2, &c2);
    Polynomial* x = monomial_poly(1), *dU = poly_derivative(U), *xdU = poly_multiply(x, dU), *h = poly_scale(xdU, &half);
    Polynomial* top = poly_subtract(U, h), *cx2 = quadratic(&zero, NULL, &c2), *den = poly_add(U, cx2);
    QFn k = qfn_from(top, den);
    free_polynomial(x); free_polynomial(dU); free_polynomial(xdU); free_polynomial(h); free_polynomial(cx2);
    rat_clear(&c2); rat_clear(&half); rat_clear(&zero);
    return k;
}

// the kinds K_i over one denominator G (their lcm), and W from D·G
static System system_of(const Polynomial* N, const Polynomial* D, const Polynomial* U, const Legendre* L) {
    System s = { N, D, U, NULL, NULL, { NULL }, L->atan_form ? 5 : L->odd_kind ? 3 : 2, 0, { { { 0 } } }, 0 };
    s.base_kinds = s.kinds;
    pole_characteristics(&s, L);
    QFn K[MAX_KINDS];
    K[0] = qfn_const(1, 1);
    if (L->quartic_q) { Polynomial* x2 = monomial_poly(2); K[1] = qfn_poly(x2); free_polynomial(x2); }
    else K[1] = second_kind(L);
    if (s.kinds > 2) { Polynomial* x = monomial_poly(1); K[2] = qfn_poly(x); free_polynomial(x); }
    if (s.kinds > 3) { K[3] = third_kind(L, U, 1); K[4] = third_kind(L, U, -1); }
    for (int i = 0; i < s.poles; i++) K[s.kinds++] = pi_kind(L, &s.pn[i]);   // the third kind: Π(n_i; φ|m)
    s.G = poly_copy(K[0].den);
    for (int i = 1; i < s.kinds; i++) { Polynomial* l = poly_lcm(s.G, K[i].den); free_polynomial(s.G); s.G = l; }
    for (int i = 0; i < s.kinds; i++) {                 // K_i·G
        Polynomial* q = poly_divide(s.G, K[i].den);
        s.KG[i] = poly_multiply(K[i].num, q);
        free_polynomial(q); qfn_free(&K[i]);
    }
    Polynomial* DG = poly_multiply(D, s.G);
    s.W = pole_part(DG, U);
    free_polynomial(DG);
    return s;
}

static Polynomial* scaled(Polynomial* p, long k) {
    Rational r = rat_from_si(k, 1);
    Polynomial* out = poly_scale(p, &r);
    rat_clear(&r); free_polynomial(p);
    return out;
}

// the image of an unknown: kind i (j = −1 − i): 2·D·W²·K_i·G; p_j: D·G·(2·(P'·W − P·W')·U + P·U'·W), P = x^j
static Polynomial* image_of(const System* s, int j) {
    Polynomial* W2 = poly_multiply(s->W, s->W);
    Polynomial* out;
    if (j < 0) {
        Polynomial* DW2 = poly_multiply(s->D, W2);
        out = scaled(poly_multiply(DW2, s->KG[-1 - j]), 2);
        free_polynomial(DW2);
    } else {
        Polynomial* P = monomial_poly(j), *dP = poly_derivative(P), *dW = poly_derivative(s->W), *dU = poly_derivative(s->U);
        Polynomial* a = poly_multiply(dP, s->W), *b = poly_multiply(P, dW), *ab = poly_subtract(a, b), *abU = scaled(poly_multiply(ab, s->U), 2);
        Polynomial* c = poly_multiply(P, dU), *cW = poly_multiply(c, s->W), *sum = poly_add(abU, cW), *DG = poly_multiply(s->D, s->G);
        out = poly_multiply(DG, sum);
        free_polynomial(P); free_polynomial(dP); free_polynomial(dW); free_polynomial(dU); free_polynomial(a); free_polynomial(b);
        free_polynomial(ab); free_polynomial(abU); free_polynomial(c); free_polynomial(cW); free_polynomial(sum); free_polynomial(DG);
    }
    free_polynomial(W2);
    return out;
}

// 2·N·W²·G
static Polynomial* right_side(const System* s) {
    Polynomial* W2 = poly_multiply(s->W, s->W), *t = poly_multiply(s->N, W2), *u = poly_multiply(t, s->G);
    free_polynomial(W2); free_polynomial(t);
    return scaled(u, 2);
}

typedef struct {
    Polynomial* P;              // over W
    Rational c[MAX_KINDS];
} Reduced;

static void reduced_free(Reduced* r, int kinds) { free_polynomial(r->P); for (int i = 0; i < kinds; i++) rat_clear(&r->c[i]); }

// Σ x_j·image_j = rhs exactly
static bool identity_holds(const System* s, const Vector* x, int dp, const Polynomial* rhs) {
    Rational minus = rat_from_si(-1, 1);
    Polynomial* acc = poly_scale(rhs, &minus);
    for (int j = -s->kinds; j <= dp; j++) {
        Polynomial* im = image_of(s, j), *t = poly_scale(im, &x->data[j + s->kinds]), *u = poly_add(acc, t);
        free_polynomial(im); free_polynomial(t); free_polynomial(acc);
        acc = u;
    }
    bool zero = poly_is_zero(acc);
    free_polynomial(acc); rat_clear(&minus);
    return zero;
}

static bool reduce(const System* s, Reduced* out) {
    int dn = polynomial_degree(s->N), dd = polynomial_degree(s->D), dw = polynomial_degree(s->W);
    int dp = dw + (dn - dd - 2 > 0 ? dn - dd - 2 : 0) + 2, n = dp + 1 + s->kinds;   // the kinds, then p_0 .. p_dp
    Polynomial* images[n], *rhs = right_side(s);
    int rows = polynomial_degree(rhs) + 1;
    for (int j = 0; j < n; j++) {
        images[j] = image_of(s, j - s->kinds);
        if (polynomial_degree(images[j]) + 1 > rows) rows = polynomial_degree(images[j]) + 1;
    }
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
        for (int j = dp; j >= 0; j--) if (!rat_is_zero(&res->solution->data[j + s->kinds])) add_term(out->P, &res->solution->data[j + s->kinds], j);
        for (int i = 0; i < s->kinds; i++) { rat_init(&out->c[i]); rat_set(&out->c[i], &res->solution->data[s->kinds - 1 - i]); }
    }
    linsys_result_free(res); matrix_free(A); vector_free(b);
    for (int j = 0; j < n; j++) free_polynomial(images[j]);
    free_polynomial(rhs);
    return ok;
}

// --- R = 2·s·√(1 − w)·√(1 − m·w)/(w'·ρ), as short as it goes ---

// U = c·ℓ for a positive constant c (ℓ with a constant denominator); false otherwise
static bool positive_multiple(const Polynomial* U, const QFn* l, Rational* c) {
    if (polynomial_degree(l->den) > 0 || polynomial_degree(U) != polynomial_degree(l->num) || polynomial_degree(U) < 1) return false;
    QFn u = qfn_poly(U), inv = qfn_inv(l), r = qfn_mul(&u, &inv);
    bool ok = qfn_constant(&r, c) && mpq_sgn(c->val) > 0;
    qfn_free(&u); qfn_free(&inv); qfn_free(&r);
    return ok;
}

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

static Expr* fraction_expr(const QFn* q) {
    if (polynomial_degree(q->den) <= 0) {
        Rational d;
        rat_init(&d);
        poly_coeff(&d, q->den, 0);
        Polynomial* p = poly_copy(q->num);
        Rational inv = rat_from_si(1, 1);
        rat_div(&inv, &inv, &d);
        Polynomial* s = poly_scale(p, &inv);
        free_polynomial(p); rat_clear(&d); rat_clear(&inv);
        return create_poly_expr(s);
    }
    return create_rational_fn(poly_copy(q->num), poly_copy(q->den));
}

// R as rational·√s·rest: the constants folded (κ, s squarefree), rest the roots that remain (NULL: none)
typedef struct {
    QFn rational;               // a rational function (often a constant)
    long s;
    Expr* rest;
} Factor;

// x^k out of w (even powers of x above and below): w = x^(2i − 2j)·rem, so s = x^(i − j)·√rem
static int x_power_of(const QFn* w, QFn* rem) {
    int i = 0, j = 0;
    Polynomial* num = poly_copy(w->num), *den = poly_copy(w->den), *x2 = monomial_poly(2);
    for (;;) { Polynomial* r = poly_mod(num, x2); bool divides = poly_is_zero(r) && !poly_is_zero(num); free_polynomial(r); if (!divides) break; Polynomial* q = poly_divide(num, x2); free_polynomial(num); num = q; i++; }
    for (;;) { Polynomial* r = poly_mod(den, x2); bool divides = poly_is_zero(r); free_polynomial(r); if (!divides) break; Polynomial* q = poly_divide(den, x2); free_polynomial(den); den = q; j++; }
    free_polynomial(x2);
    *rem = qfn_from(num, den);
    return i - j;
}

// each √ℓ: a constant under the one root; over a written √U_i = √(c·ℓ) (c > 0): 1/√c, U_i used; else a root left
static void absorb(const QFn* l, const SqfCtx* c, bool* used, Rational* under, Expr** top) {
    Rational k;
    rat_init(&k);
    if (qfn_constant(l, &k)) { rat_mul(under, under, &k); rat_clear(&k); return; }
    for (int i = 0; i < c->n; i++)
        if (!used[i] && positive_multiple(c->U[i], l, &k)) { used[i] = true; rat_div(under, under, &k); rat_clear(&k); return; }
    rat_clear(&k);
    *top = times(*top, create_sqrt(fraction_expr(l)));
}

static Factor locally_constant(const Legendre* L, const Split* sp) {
    QFn rem, one = qfn_const(1, 1), w1 = qfn_add(&one, &L->w, -1), g = second_kind(L), dw = qfn_derivative(&L->w);
    int k = x_power_of(&L->w, &rem);
    Polynomial* xk = monomial_poly(k > 0 ? k : -k);     // 2·x^k/w'
    QFn xq = k >= 0 ? qfn_poly(xk) : qfn_from(poly_copy(L->w.den), poly_copy(L->w.den));
    if (k < 0) { qfn_free(&xq); Rational r1 = rat_from_si(1, 1); xq = qfn_from(poly_constant(&r1), poly_copy(xk)); rat_clear(&r1); }
    QFn two = qfn_const(2, 1), t = qfn_mul(&two, &xq), inv = qfn_inv(&dw);
    Factor f = { qfn_mul(&t, &inv), 1, NULL };
    bool used[SQF_ROOTS] = { false };
    Rational under = rat_from_si(1, 1);
    Expr* top = NULL, *divisor = NULL;
    absorb(&rem, &sp->c, used, &under, &top);
    absorb(&w1, &sp->c, used, &under, &top);
    absorb(&g, &sp->c, used, &under, &top);
    for (int i = 0; i < sp->c.n; i++)                   // the written roots left over
        if (!used[i]) divisor = times(divisor, create_sqrt(create_poly_expr(poly_copy(sp->c.U[i]))));
    Rational r;
    rat_init(&r);
    square_part(&under, &r, &f.s);                      // √under = r·√s
    QFn rq = qfn_rat(&r), scaled_q = qfn_mul(&f.rational, &rq);
    qfn_free(&f.rational); f.rational = scaled_q;
    if (top || divisor) f.rest = divisor ? create_div(top ? top : create_const(1), divisor) : top;
    rat_clear(&under); rat_clear(&r);
    free_polynomial(xk);
    qfn_free(&rem); qfn_free(&one); qfn_free(&w1); qfn_free(&g); qfn_free(&dw); qfn_free(&xq); qfn_free(&two); qfn_free(&t);
    qfn_free(&inv); qfn_free(&rq);
    return f;
}

// --- R's sign on each interval where the integrand is real ---

// the phase of e at x = t as a power of i (0: 1, 1: i, 2: −1, 3: −i), or −1 when e is 0 or undefined there; e built
// of numbers, polynomials, rational functions, √, ·, / and −
static int phase_at(const Expr* e, const Rational* t) {
    Rational v;
    rat_init(&v);
    int out = -1;
    switch (e->type) {
        case EXPR_CONST: rat_set(&v, &e->constant); out = mpq_sgn(v.val) ? (mpq_sgn(v.val) > 0 ? 0 : 2) : -1; break;
        case EXPR_VAR: out = mpq_sgn(t->val) ? (mpq_sgn(t->val) > 0 ? 0 : 2) : -1; break;
        case EXPR_POLY: poly_eval_rat(&v, e->poly, t); out = mpq_sgn(v.val) ? (mpq_sgn(v.val) > 0 ? 0 : 2) : -1; break;
        case EXPR_RATIONAL_FN: {
            Rational d;
            rat_init(&d);
            poly_eval_rat(&v, e->ratfn.num, t); poly_eval_rat(&d, e->ratfn.den, t);
            int sv = mpq_sgn(v.val), sd = mpq_sgn(d.val);
            out = sv && sd ? (sv * sd > 0 ? 0 : 2) : -1;
            rat_clear(&d);
            break;
        }
        case EXPR_NEG: { int a = phase_at(e->operand, t); out = a < 0 ? -1 : (a + 2) % 4; break; }
        case EXPR_SQRT: { int a = phase_at(e->fn_arg, t); out = a == 0 ? 0 : a == 2 ? 1 : -1; break; }   // √ of a real
        case EXPR_BINOP: {
            int a = phase_at(e->binop.left, t), b = phase_at(e->binop.right, t);
            if (a < 0 || b < 0) break;
            if (e->binop.op == OP_MUL) out = (a + b) % 4;
            else if (e->binop.op == OP_DIV) out = (a + 4 - b) % 4;
            break;
        }
        default: break;
    }
    rat_clear(&v);
    return out;
}

// rational points in the open intervals between the real roots of U (and beyond them), into pts (at most max);
// each interval offers a few, in case R's factors vanish at one
static int sample_points(const Polynomial* U, Rational* pts, int max) {
    RootIntervalList L = isolate_real_roots(U);
    Rational width = rat_from_si(1, 1000000), one = rat_from_si(1, 1), half = rat_from_si(1, 2);
    for (int i = 0; i < L.count; i++) refine_root(&L.items[i], U, &width);
    int n = 0;
    for (int i = 0; i <= L.count && n + 3 <= max; i++) {
        Rational lo, hi;                                // the interval (lo, hi) between roots i − 1 and i
        rat_init(&lo); rat_init(&hi);
        if (i == 0 && L.count == 0) { rat_set_si(&lo, -1, 1); rat_set_si(&hi, 1, 1); }
        else if (i == 0) { rat_set(&hi, &L.items[0].lo); rat_sub(&lo, &hi, &one); rat_sub(&lo, &lo, &one); }
        else if (i == L.count) { rat_set(&lo, &L.items[i - 1].hi); rat_add(&hi, &lo, &one); rat_add(&hi, &hi, &one); }
        else { rat_set(&lo, &L.items[i - 1].hi); rat_set(&hi, &L.items[i].lo); }
        for (int k = 1; k <= 3; k++) {                  // lo + (hi − lo)·k/4
            Rational t = rat_from_si(k, 4), d;
            rat_init(&d);
            rat_sub(&d, &hi, &lo); rat_mul(&t, &t, &d); rat_add(&t, &t, &lo);
            rat_init(&pts[n]); rat_set(&pts[n], &t); n++;
            rat_clear(&t); rat_clear(&d);
        }
        rat_clear(&lo); rat_clear(&hi);
    }
    root_interval_list_free(&L);
    rat_clear(&width); rat_clear(&one); rat_clear(&half);
    return n;
}

// R's sign where the integrand is real (ρ real), the same on every such interval: ±1, or 0 when it is not one sign
static int uniform_sign(const Expr* R, const Expr* rho, const Polynomial* U) {
    enum { MAX_POINTS = 30 };
    Rational pts[MAX_POINTS];
    int n = sample_points(U, pts, MAX_POINTS), sign = 0;
    bool consistent = true;
    for (int i = 0; i < n && consistent; i += 3) {      // one usable point per interval
        for (int k = 0; k < 3; k++) {
            int pr = phase_at(rho, &pts[i + k]), pR = phase_at(R, &pts[i + k]);
            if (pr != 0 && pr != 2) { if (pr >= 0) break; continue; }   // ρ not real here: not an interval of the integrand
            if (pR != 0 && pR != 2) continue;           // a factor 0 or undefined at this point: the next one
            int s = pR == 0 ? 1 : -1;
            if (sign && s != sign) consistent = false;
            sign = s;
            break;
        }
    }
    for (int i = 0; i < n; i++) rat_clear(&pts[i]);
    return consistent ? sign : 0;
}

// --- the answer ---

static bool is_one_const(const Expr* e) { return e->type == EXPR_CONST && rat_is_one(&e->constant); }

// the divisor of a quotient node, the node itself freed
static Expr* take_right(Expr* q) {
    Expr* r = q->binop.right;
    q->binop.right = create_const(1);
    free_expr(q);
    return r;
}

// φ = asin(s), s = x^k·√rem
static Expr* phi_expr(const Legendre* L) {
    if (L->atan_form) {                                 // 2·atan(q·x), q = √(q²) = r·√s
        Rational r;
        long s;
        rat_init(&r);
        square_part(&L->q2, &r, &s);
        Expr* q = s == 1 ? create_const_rat(&r) : create_mul(create_const_rat(&r), create_sqrt(create_const(s)));
        rat_clear(&r);
        Expr* qx = rat_is_one(&L->q2) ? create_var("x") : create_mul(q, create_var("x"));
        if (rat_is_one(&L->q2)) free_expr(q);
        return create_mul(create_const(2), create_atan(qx));
    }
    QFn rem;
    int k = x_power_of(&L->w, &rem);
    Rational c;
    rat_init(&c);
    Expr* root;
    if (qfn_constant(&rem, &c)) {                       // a rational constant: exact when a square
        Rational r;
        long s;
        rat_init(&r);
        square_part(&c, &r, &s);
        root = s == 1 ? create_const_rat(&r) : create_mul(create_const_rat(&r), create_sqrt(create_const(s)));
        rat_clear(&r);
    } else if (polynomial_degree(rem.num) <= 0) {      // c/den: √c/√den
        Rational n;
        rat_init(&n);
        poly_coeff(&n, rem.num, 0);
        QFn d = qfn_from(poly_copy(rem.den), poly_constant(&n));
        root = create_div(create_const(1), create_sqrt(fraction_expr(&d)));
        qfn_free(&d); rat_clear(&n);
    } else root = create_sqrt(fraction_expr(&rem));
    rat_clear(&c); qfn_free(&rem);
    Expr* xk = k == 0 ? NULL : create_var("x");
    if (xk && (k > 1 || k < -1)) xk = create_pow(xk, create_const(k > 0 ? k : -k));
    Expr* s = !xk ? root : k > 0 ? (root->type == EXPR_BINOP && root->binop.op == OP_DIV && is_one_const(root->binop.left)
                                    ? create_div(xk, take_right(root)) : create_mul(root, xk))
                         : create_div(root, xk);
    return create_function(EXPR_ASIN, s);
}

// the parts of an answer: the split, the system and its solution
typedef struct {
    const Split* sp;
    const System* sys;
    const Reduced* r;
} Parts;

// c_0·F(φ|m) + c_1·E(φ|m) + Σ c_i·Π(n_i; φ|m), each coefficient times κ; NULL when all are 0
static Expr* legendre_terms(const Parts* in, const Legendre* L, const Rational* kappa) {
    Expr* out = NULL;
    int base = in->sys->base_kinds;
    for (int i = 0; i < in->sys->kinds; i++) {
        if (i >= 2 && i < base) continue;              // x and the atan form's kinds are not elliptic
        Rational c;
        rat_init(&c);
        rat_mul(&c, &in->r->c[i], kappa);
        if (!rat_is_zero(&c)) {
            Expr* phi = phi_expr(L), *m = create_const_rat(&L->m);
            Expr* fn = i >= base ? create_elliptic_pi(create_const_rat(&in->sys->pn[i - base]), phi, m)
                                 : create_elliptic(i ? EXPR_ELLIPTIC_E : EXPR_ELLIPTIC_F, phi, m);
            Expr* t = create_mul(create_const_rat(&c), fn);
            out = out ? create_add(out, t) : t;
        }
        rat_clear(&c);
    }
    return out;
}

static Expr* rational_part(const QFn* a) {
    if (poly_is_zero(a->num)) return NULL;
    Expr* r = create_rational_fn(poly_copy(a->num), poly_copy(a->den));
    Expr* out = integrate(r, "x");
    free_expr(r);
    return out;
}

static Expr* plus(Expr* acc, Expr* t) { return !t ? acc : !acc ? t : create_add(acc, t); }

// ∫ c·x/ρ, elementary for a biquadratic (u = x²); false when it does not integrate
static bool odd_part(const Split* sp, const Rational* c, Expr** out) {
    *out = NULL;
    if (rat_is_zero(c)) return true;
    Expr* f = create_div(create_mul(create_const_rat(c), create_var("x")), sqf_root_expr(&sp->c, sp->full));
    RischResult r = integrate_sqrt(f);
    free_expr(f);
    if (r.status == RISCH_OK) { *out = r.result; return true; }
    if (r.result) free_expr(r.result);
    return false;
}

// c·atan(k·x/ρ)/k (sign +1) or c·atanh(k·x/ρ)/k (sign −1), k = √(k²) = r·√s; NULL for c = 0
typedef struct {
    const Legendre* L;
    const Rational* c;
    int sign;
} Third;

static Expr* inverse_term(const Split* sp, const Third* t) {
    if (rat_is_zero(t->c)) return NULL;
    Rational c2, r, coeff;
    long s;
    rat_init(&c2); rat_init(&r); rat_init(&coeff);
    third_kind_c2(t->L, sp->U, t->sign, &c2);
    square_part(&c2, &r, &s);                           // k = r·√s; c/k = c·√s/(r·s)
    Expr* k = s == 1 ? create_const_rat(&r) : create_mul(create_const_rat(&r), create_sqrt(create_const(s)));
    Expr* arg = create_div(create_mul(k, create_var("x")), sqf_root_expr(&sp->c, sp->full));
    Expr* fn = t->sign > 0 ? create_atan(arg) : create_function(EXPR_ATANH, arg);
    rat_div(&coeff, t->c, &r);
    Rational ss = rat_from_si(s, 1);
    rat_div(&coeff, &coeff, &ss);
    Expr* front = s == 1 ? create_const_rat(&coeff) : create_mul(create_const_rat(&coeff), create_sqrt(create_const(s)));
    rat_clear(&c2); rat_clear(&r); rat_clear(&coeff); rat_clear(&ss);
    return create_mul(front, fn);
}

// (P/W)·ρ + R·(c_0·F + c_1·E + Σ c_i·Π_i)

static Expr* algebraic_and_elliptic(const Parts* in, const Legendre* L, const Rational* K) {
    const Split* sp = in->sp;
    const System* sys = in->sys;
    const Reduced* r = in->r;
    Expr* rho = sqf_root_expr(&sp->c, sp->full);
    Expr* out = NULL;
    if (!poly_is_zero(r->P)) { QFn q = qfn_from(poly_copy(r->P), poly_copy(sys->W)); out = create_mul(fraction_expr(&q), expr_copy(rho)); qfn_free(&q); }
    Factor R = { qfn_const(1, 1), 1, NULL };
    Expr* whole;
    int sigma;
    if (L->atan_form) {                                 // R = ±1/(2·q·√A): ρ = ±√U, its sign at x = 0
        Rational zero;
        rat_init(&zero);
        int phase = phase_at(rho, &zero);
        sigma = phase == 0 ? 1 : phase == 2 ? -1 : 0;
        rat_clear(&zero);
        whole = create_const(1);
    } else {
        qfn_free(&R.rational);
        R = locally_constant(L, sp);
        whole = fraction_expr(&R.rational);             // R as one expression, for its sign
        if (R.s != 1) whole = create_mul(whole, create_sqrt(create_const(R.s)));
        if (R.rest) whole = create_mul(whole, R.rest);
        sigma = uniform_sign(whole, rho, sp->U);
    }
    Rational kappa, root;
    long s = 1;
    rat_init(&kappa); rat_init(&root);
    Expr* terms;
    if (sigma) {                                        // R = σ·√K on every real interval: a constant
        square_part(K, &root, &s);
        rat_set_si(&kappa, sigma, 1);
        rat_mul(&kappa, &kappa, &root);
        terms = legendre_terms(in, L, &kappa);
        if (terms && s != 1) terms = create_mul(create_sqrt(create_const(s)), terms);
        free_expr(whole);
    } else {
        rat_set_si(&kappa, 1, 1);
        terms = legendre_terms(in, L, &kappa);
        terms = terms ? create_mul(whole, terms) : (free_expr(whole), NULL);
    }
    out = plus(out, terms);
    rat_clear(&kappa); rat_clear(&root); qfn_free(&R.rational);
    free_expr(rho);
    return out;
}

// --- C/A not a square: ∫ (c_0 + c_1·x²)/ρ through q⁴ = C/A, n = A·C, σ the sign of ρ/√U ---
//   ∫ 1/ρ = σ·F/(2·n^(1/4)),   ∫ x²/ρ = x·ρ/(C·x² + √n) + σ·n^(1/4)·(F − 2·E)/(2·C)   (φ = 2·atan(q·x))
// from d/dx (x·ρ/(1 + q²x²)) = A·(q²x² − 1)/ρ + 2·U/((1 + q²x²)²·ρ) and E' = 2·q·√U/(√A·(1 + q²x²)²)

// c·n^e as one monomial
static void add_power(RealConst* k, const Rational* c, const Power* pw) {
    if (rat_is_zero(c)) return;
    Mono t;
    mono_init_radical(&t, c, pw);
    rc_add(k, &t);
}

// the parts of the quartic answer
typedef struct {
    Rational n, quarter, mquarter, half;
} QuarticData;

static void quartic_data_init(QuarticData* d, const Legendre* L) {
    rat_init(&d->n);
    rat_mul(&d->n, &L->A, &L->C);
    d->quarter = rat_from_si(1, 4); d->mquarter = rat_from_si(-1, 4); d->half = rat_from_si(1, 2);
}

static void quartic_data_clear(QuarticData* d) { rat_clear(&d->n); rat_clear(&d->quarter); rat_clear(&d->mquarter); rat_clear(&d->half); }

// m = 1/2 − B·√n/(4·n)
static Expr* quartic_m(const Legendre* L, const QuarticData* d) {
    RealConst k = rc_zero();
    Rational c, one = rat_from_si(1, 1), zero;
    rat_init(&c); rat_init(&zero);
    add_power(&k, &d->half, &(Power){ &one, &zero });
    Rational four = rat_from_si(-4, 1);
    rat_mul(&c, &d->n, &four); rat_div(&c, &L->B, &c); rat_clear(&four);   // −B/(4n)
    add_power(&k, &c, &(Power){ &d->n, &d->half });
    Expr* m = rc_add_terms(NULL, &k, -1);
    rc_clear(&k); rat_clear(&c); rat_clear(&one); rat_clear(&zero);
    return m;
}

// φ = 2·atan((C/A)^(1/4)·x)
static Expr* quartic_phi(const Legendre* L, const QuarticData* d) {
    RealConst k = rc_zero();
    Rational one = rat_from_si(1, 1);
    add_power(&k, &one, &(Power){ &L->q2, &d->quarter });
    Expr* qx = rc_scale(&k, create_var("x"));
    rc_clear(&k); rat_clear(&one);
    return create_mul(create_const(2), create_atan(qx));
}

// k·elliptic(φ, m), NULL when k = 0
static Expr* quartic_elliptic(const RealConst* k, ExprType type, const Expr* phi, const Expr* m) {
    if (rc_is_zero(k)) return NULL;
    return rc_scale(k, create_elliptic(type, expr_copy(phi), expr_copy(m)));
}

// c_1·x·ρ/(C·x² + √n)
static Expr* quartic_algebraic(const Rational* c1, const Legendre* L, const QuarticData* d, const Expr* rho) {
    if (rat_is_zero(c1)) return NULL;
    RealConst k = rc_zero();
    Rational one = rat_from_si(1, 1);
    add_power(&k, &one, &(Power){ &d->n, &d->half });
    Rational zero;
    rat_init(&zero);
    Expr* den = create_add(create_poly_expr(quadratic(&zero, NULL, &L->C)), rc_scale(&k, NULL));
    Polynomial* cx = quadratic(&zero, c1, &zero);
    Expr* out = create_div(create_mul(create_poly_expr(cx), expr_copy(rho)), den);
    rc_clear(&k); rat_clear(&one); rat_clear(&zero);
    return out;
}

static Expr* quartic_answer(const Parts* in, const Legendre* L) {
    Expr* rho = sqf_root_expr(&in->sp->c, in->sp->full);
    Rational zero;
    rat_init(&zero);
    int phase = phase_at(rho, &zero), sigma = phase == 0 ? 1 : phase == 2 ? -1 : 0;
    rat_clear(&zero);
    if (!sigma) { free_expr(rho); return NULL; }
    QuarticData d;
    quartic_data_init(&d, L);
    const Rational *c0 = &in->r->c[0], *c1 = &in->r->c[1];
    Rational a, b;
    rat_init(&a); rat_init(&b);
    RealConst kf = rc_zero(), ke = rc_zero();
    rat_set_si(&a, sigma, 2); rat_mul(&a, &a, c0);                      // σ·c_0/2 · n^(−1/4)
    add_power(&kf, &a, &(Power){ &d.n, &d.mquarter });
    rat_set_si(&b, sigma, 2); rat_mul(&b, &b, c1); rat_div(&b, &b, &L->C);   // σ·c_1/(2C) · n^(1/4)
    add_power(&kf, &b, &(Power){ &d.n, &d.quarter });
    rat_set_si(&b, -sigma, 1); rat_mul(&b, &b, c1); rat_div(&b, &b, &L->C);   // −σ·c_1/C · n^(1/4)
    add_power(&ke, &b, &(Power){ &d.n, &d.quarter });
    Expr* phi = quartic_phi(L, &d), *m = quartic_m(L, &d), *out = NULL;
    if (!poly_is_zero(in->r->P)) { QFn q = qfn_from(poly_copy(in->r->P), poly_copy(in->sys->W)); out = create_mul(fraction_expr(&q), expr_copy(rho)); qfn_free(&q); }
    out = plus(out, quartic_algebraic(c1, L, &d, rho));
    out = plus(out, quartic_elliptic(&kf, EXPR_ELLIPTIC_F, phi, m));
    out = plus(out, quartic_elliptic(&ke, EXPR_ELLIPTIC_E, phi, m));
    free_expr(phi); free_expr(m); free_expr(rho);
    rc_clear(&kf); rc_clear(&ke); rat_clear(&a); rat_clear(&b);
    quartic_data_clear(&d);
    return out ? out : create_const(0);
}

// x² > p rather than x² < q (C > 0, 0 < q < p) when the written roots are real there and not at 0
static bool prefers_outside(const Biquadratic* b, const SqfCtx* c) {
    if (mpq_sgn(b->C.val) <= 0 || mpq_sgn(b->q.val) <= 0) return false;
    double past = sqrt(rat_to_double(&b->p)) + 1;
    return roots_real_at(c, past) && !roots_real_at(c, 0);
}

// Legendre's data for U (on the interval where the written roots are real, for a cubic), or false (the radicand is
// not one handled yet)
static bool legendre_for(const Polynomial* U, const SqfCtx* roots, Legendre* L) {
    CubicRoots q;
    if (cubic_roots(U, &q)) { *L = cubic_legendre(&q, prefers_half_line(&q, roots)); cubic_clear(&q); return true; }
    Biquadratic b;
    if (!biquadratic_roots(U, &b)) return complex_biquadratic_legendre(U, L);
    bool ok = biquadratic_legendre(&b, prefers_outside(&b, roots), L);
    biquadratic_clear(&b);
    return ok;
}

// --- a cubic with one rational root r and a complex pair: u = √L, L = ±(x − r), gives an even quartic in u ---
//
// U = L·Q̃ with Q̃ > 0 on the line, so the integrand is real exactly where L > 0, and there ρ = σ·√L·√Q̃ (σ = ±1, read
// at L = 1). With x = X(u) = (u² − b)/a (L = a·x + b), √L = u and dx = (2u/a)·du, B·ρ·dx = σ·(2/a)·u²·B(X)·√(Q̃(X)) du:
// Q̃(X(u)) is an even quartic positive on the line, the case above. The answer in u is put back with u = √L
// (u^(2k) = L^k) and checked numerically.

// p(X) by Horner
static Polynomial* composed(const Polynomial* p, const Polynomial* X) {
    Polynomial* acc = create_polynomial();
    for (int k = polynomial_degree(p); k >= 0; k--) {
        Rational c;
        rat_init(&c);
        poly_coeff(&c, p, k);
        Polynomial* t = poly_multiply(acc, X), *ck = poly_constant(&c), *s = poly_add(t, ck);
        free_polynomial(acc); free_polynomial(t); free_polynomial(ck);
        acc = s;
        rat_clear(&c);
    }
    return acc;
}

// L = ±(x − r) for U = (x − r)·Q with Q quadratic of negative discriminant (the sign making U/L > 0); NULL otherwise
static Polynomial* rational_root_line(const Polynomial* U) {
    if (polynomial_degree(U) != 3) return NULL;
    Factorization* fz = factorize(U);
    Polynomial* L = NULL;
    bool shape = fz && fz->count == 2 && fz->multiplicities[0] == 1 && fz->multiplicities[1] == 1;
    for (int i = 0; shape && i < 2; i++) {
        const Polynomial* line = fz->factors[i], *quad = fz->factors[1 - i];
        if (polynomial_degree(line) != 1 || polynomial_degree(quad) != 2) continue;
        Rational lead, c;
        rat_init(&lead); rat_init(&c);
        poly_coeff(&lead, U, 3);
        poly_coeff(&c, line, 1);
        rat_div(&c, &lead, &c);                         // U/line has the sign of c everywhere: L = sign(c)·line
        Rational unit = rat_from_si(mpq_sgn(c.val) < 0 ? -1 : 1, 1);
        L = poly_scale(line, &unit);                    // the written factor, primitive: √(11x + 7), not √(x + 7/11)
        rat_clear(&lead); rat_clear(&c); rat_clear(&unit);
    }
    if (fz) free_factorization(fz);
    return L;
}

static Expr* integrate_elliptic_inner(const Expr* f, const char** why);

// Σ c_k·L^((k − parity)/2) over the terms of p with k ≡ parity (mod 2): p's even part (parity 0) or odd part over u
static Polynomial* parity_part_in_L(const Polynomial* p, const Polynomial* L, int parity) {
    Polynomial* acc = create_polynomial();
    for (const Term* t = p->head; t; t = t->next) {
        if (t->exponent % 2 != parity) continue;
        Polynomial* Lk = poly_pow(L, (unsigned)(t->exponent - parity) / 2), *c = poly_scale(Lk, &t->coeff), *s = poly_add(acc, c);
        free_polynomial(acc); free_polynomial(Lk); free_polynomial(c);
        acc = s;
    }
    return acc;
}

// (n/d)·r written n·r/d (r alone for n = 1), r taken
static Expr* times_root_over(const QFn* q, Expr* r) {
    if (polynomial_degree(q->den) <= 0) return create_mul(fraction_expr(q), r);
    Rational n;
    rat_init(&n);
    bool unit = polynomial_degree(q->num) == 0 && (poly_coeff(&n, q->num, 0), rat_is_one(&n));
    rat_clear(&n);
    Expr* top = unit ? r : create_mul(create_poly_expr(poly_copy(q->num)), r);
    return create_div(top, create_poly_expr(poly_copy(q->den)));
}

// num/den in u = √L as A/D + (B/D)·√L, each fraction reduced (den even in u); otherwise num and den apart
static Expr* root_fraction(const Polynomial* num, const Polynomial* den, const void* Lv) {
    const Polynomial* L = Lv;
    if (!den) return sqrt_poly_in_root(num, L);
    Polynomial* odd_den = parity_part_in_L(den, L, 1);
    bool even = poly_is_zero(odd_den);
    free_polynomial(odd_den);
    if (!even) return create_div(sqrt_poly_in_root(num, L), sqrt_poly_in_root(den, L));
    Polynomial* D = parity_part_in_L(den, L, 0);
    QFn A = qfn_from(parity_part_in_L(num, L, 0), poly_copy(D)), B = qfn_from(parity_part_in_L(num, L, 1), D);
    Expr* out = poly_is_zero(A.num) ? NULL : fraction_expr(&A);
    if (!poly_is_zero(B.num)) out = plus(out, times_root_over(&B, create_sqrt(create_poly_expr(poly_copy(L)))));
    qfn_free(&A); qfn_free(&B);
    return out ? out : create_const(0);
}

// each √(c·Q) (c > 0) written r·√s·√Q, c = r²·s; e taken
static Expr* rescaled_roots(Expr* e, const QFn* Q) {
    Rational c;
    rat_init(&c);
    if (e->type == EXPR_SQRT && e->fn_arg->type == EXPR_POLY && positive_multiple(e->fn_arg->poly, Q, &c) && !rat_is_one(&c)) {
        Rational r;
        long sq;
        rat_init(&r);
        square_part(&c, &r, &sq);
        Expr* root = create_sqrt(fraction_expr(Q)), *k = create_const_rat(&r);
        if (sq != 1) k = create_mul(k, create_sqrt(create_const(sq)));
        free_expr(e);
        e = create_mul(k, root);
        rat_clear(&r);
    } else if (e->type == EXPR_BINOP) {
        e->binop.left = rescaled_roots(e->binop.left, Q);
        e->binop.right = rescaled_roots(e->binop.right, Q);
    } else if (e->type == EXPR_NEG) e->operand = rescaled_roots(e->operand, Q);
    rat_clear(&c);
    return e;
}

static Expr* elliptic_in_root(const Split* sp, const Polynomial* L, const char** why) {
    Rational a, b, at, zero;
    rat_init(&a); rat_init(&b); rat_init(&at); rat_init(&zero);
    poly_coeff(&a, L, 1); poly_coeff(&b, L, 0);
    rat_set_si(&at, 1, 1); rat_sub(&at, &at, &b); rat_div(&at, &at, &a);   // L = 1
    Expr* rho = sqf_root_expr(&sp->c, sp->full);
    int phase = phase_at(rho, &at), sigma = phase == 0 ? 1 : phase == 2 ? -1 : 0;
    free_expr(rho);
    Expr* out = NULL;
    if (sigma) {
        Rational inv_a, minus_b, scale;
        rat_init(&inv_a); rat_init(&minus_b); rat_init(&scale);
        mpq_inv(inv_a.val, a.val); rat_neg(&minus_b, &b); rat_mul(&minus_b, &minus_b, &inv_a);
        Polynomial* X = quadratic(&minus_b, NULL, &inv_a);                    // (u² − b)/a
        Polynomial* Q = poly_divide(sp->U, L), *W = composed(Q, X);
        const QFn* B = &sp->s.c[sp->full];
        Polynomial* num = composed(B->num, X), *den = composed(B->den, X), *u2 = monomial_poly(2);
        rat_set_si(&scale, 2 * sigma, 1); rat_mul(&scale, &scale, &inv_a);   // σ·2/a·u²
        Polynomial* top0 = poly_multiply(num, u2), *top = poly_scale(top0, &scale);
        Expr* g = create_mul(create_rational_fn(top, poly_copy(den)), create_sqrt(create_poly_expr(poly_copy(W))));
        Expr* G = integrate_elliptic_inner(g, why);
        if (G) {
            Polynomial* Q0 = poly_primitive_part(Q);       // roots of multiples of Q written over its primitive part
            QFn Qq = qfn_poly(Q0);
            free_polynomial(Q0);
            Expr* back = rescaled_roots(expr_map_fractions(G, root_fraction, L), &Qq);
            qfn_free(&Qq);
            out = plus(rational_part(&sp->s.c[0]), back);
            free_expr(G);
        }
        free_expr(g);
        free_polynomial(X); free_polynomial(Q); free_polynomial(W); free_polynomial(num); free_polynomial(den);
        free_polynomial(u2); free_polynomial(top0);
        rat_clear(&inv_a); rat_clear(&minus_b); rat_clear(&scale);
    } else *why = "the sign of the written roots is not settled";
    rat_clear(&a); rat_clear(&b); rat_clear(&at); rat_clear(&zero);
    return out;
}

// --- a binomial a + b·x^n (n = 3, 4) with an irrational root: x = k·t, kⁿ = |a/b|, makes the radicand a·(1 ± tⁿ) ---
//
// B = N/D with D's exponents all ≡ j (mod n): N(k·t) = Σ_r k^r·N_r(t) and D(k·t) = k^j·D_t(t) over Q (exponents
// e ≡ r carry k^(e − r) = (kⁿ)^((e − r)/n)), so B·ρ·dx = Σ_r k^(r − j + 1)·σ·(N_r/D_t)·√(U(k·t)) dt, each integral
// over Q (U(k·t) has a rational root, the cases above), put back with t = x/k the same way, and checked.

typedef struct {
    int n;
    Rational kn;                // kⁿ
    bool back;                  // t = x/k (factors k^−(e − r)) instead of x = k·t
    int sigma;                  // the sign of ρ/√U where the integrand is real
} Scale;

static void scale_clear(Scale* sc) { rat_clear(&sc->kn); }

// q a perfect n-th power of a rational
static bool rational_power(const Rational* q, int n) {
    mpz_t r;
    mpz_init(r);
    bool ok = mpz_root(r, mpq_numref(q->val), (unsigned long)n) && mpz_root(r, mpq_denref(q->val), (unsigned long)n);
    mpz_clear(r);
    return ok;
}

// U = a + b·xⁿ, n = 3 or 4, with |a/b| not an n-th power: the scale k (kⁿ = |a/b|); false otherwise
static bool binomial_scale(const Polynomial* U, Scale* sc) {
    int n = polynomial_degree(U);
    const Term* top = U->head, *low = top ? top->next : NULL;
    if ((n != 3 && n != 4) || !low || low->next || low->exponent != 0) return false;
    sc->n = n; sc->back = false; sc->sigma = 0;
    rat_init(&sc->kn);
    rat_div(&sc->kn, &low->coeff, &top->coeff);
    mpq_abs(sc->kn.val, sc->kn.val);
    if (!rational_power(&sc->kn, n)) return true;
    rat_clear(&sc->kn);
    return false;
}

// the exponents of p all ≡ j (mod n): j, else −1
static int single_class(const Polynomial* p, int n) {
    int j = -1;
    for (const Term* t = p->head; t; t = t->next) {
        if (j >= 0 && t->exponent % n != j) return -1;
        j = t->exponent % n;
    }
    return j < 0 ? 0 : j;
}

// Σ over p's terms with e ≡ r (mod n) of c_e·(kⁿ)^(±(e − r)/n)·x^e
static Polynomial* class_part(const Polynomial* p, const Scale* sc, int r) {
    Polynomial* out = create_polynomial();
    for (const Term* t = p->head; t; t = t->next) {
        if (t->exponent % sc->n != r) continue;
        Rational c;
        rat_init(&c);
        rat_set(&c, &t->coeff);
        for (int i = 0; i < (t->exponent - r) / sc->n; i++) sc->back ? rat_div(&c, &c, &sc->kn) : rat_mul(&c, &c, &sc->kn);
        add_term(out, &c, t->exponent);
        rat_clear(&c);
    }
    return out;
}

// k^e·body (body alone for e = 0); takes body
static Expr* times_k_power(Expr* body, const Scale* sc, int e) {
    if (e == 0) return body;
    RealConst k = rc_zero();
    Rational one = rat_from_si(1, 1), q = rat_from_si(e, sc->n);
    add_power(&k, &one, &(Power){ &sc->kn, &q });
    Expr* out = rc_scale(&k, body);
    rc_clear(&k); rat_clear(&one); rat_clear(&q);
    return out;
}

// Σ_e c_e·k^(shift − e)·x^e, one exact monomial per term: k^shift·p(x/k)
static Expr* unscaled_terms(const Polynomial* p, const Scale* sc, int shift) {
    int r = single_class(p, sc->n);
    if (r >= 0) return times_k_power(create_poly_expr(class_part(p, sc, r)), sc, shift - r);   // k^(shift − r)·p_r
    Expr* acc = NULL;
    for (const Term* t = p->head; t; t = t->next) {
        RealConst k = rc_zero();
        Rational q = rat_from_si(shift - t->exponent, sc->n);
        add_power(&k, &t->coeff, &(Power){ &sc->kn, &q });
        acc = rc_add_terms(acc, &k, t->exponent);
        rc_clear(&k); rat_clear(&q);
    }
    return acc ? acc : create_const(0);
}

// num/den at t = x/k: k^j·num(x/k)/den_j when den's exponents are one class j (den(x/k) = k^(−j)·den_j), else the
// quotient of the two
static Expr* unscaled_fraction(const Polynomial* num, const Polynomial* den, const void* scv) {
    const Scale* sc = scv;
    int j = den ? single_class(den, sc->n) : 0;
    if (!den) return unscaled_terms(num, sc, 0);
    if (j < 0) return create_div(unscaled_terms(num, sc, 0), unscaled_terms(den, sc, 0));
    Polynomial* dj = class_part(den, sc, j);
    Expr* top = unscaled_terms(num, sc, j);
    if (polynomial_degree(dj) > 0) return create_div(top, create_poly_expr(dj));
    Rational d;
    rat_init(&d);
    poly_coeff(&d, dj, 0);
    free_polynomial(dj);
    Expr* out = create_div(top, create_const_rat(&d));
    rat_clear(&d);
    return out;
}

// the sign of ρ/√U where the integrand is real (read at the first such sample point), 0 when unsettled
static int written_sign(const Split* sp) {
    enum { MAX_POINTS = 30 };
    Rational pts[MAX_POINTS];
    int n = sample_points(sp->U, pts, MAX_POINTS), sigma = 0;
    Expr* rho = sqf_root_expr(&sp->c, sp->full);
    for (int i = 0; i < n && !sigma; i++) { int p = phase_at(rho, &pts[i]); sigma = p == 0 ? 1 : p == 2 ? -1 : 0; }
    for (int i = 0; i < n; i++) rat_clear(&pts[i]);
    free_expr(rho);
    return sigma;
}

// one class's integrand in t: (num/den)·√V
typedef struct {
    Polynomial* num;            // taken
    const Polynomial* den;
    const Polynomial* V;
} ClassIntegrand;

// ∫ (num/den)·√V dt over Q, folded; NULL when it does not integrate
static Expr* class_integral(const ClassIntegrand* c, const char** why) {
    Expr* g = create_mul(create_rational_fn(c->num, poly_copy(c->den)), create_sqrt(create_poly_expr(poly_copy(c->V))));
    Expr* G = integrate_elliptic(g, why);
    if (!G) {                                   // an elementary class (Chebyshev's cases: 1/(t·√(1 + t³)) is a log)
        RischResult r = integrate_sqrt(g);
        if (r.status == RISCH_OK) G = r.result;
        else if (r.result) free_expr(r.result);
    }
    free_expr(g);
    return G ? fold_surd_products(G) : NULL;     // √(t + 1)·√(t² − t + 1) joined to √(t³ + 1) before t = x/k
}

// the integrand's classes in t, integrated, put back with t = x/k and summed
static Expr* scaled_classes(const Split* sp, const Scale* sc, const char** why) {
    const QFn* B = &sp->s.c[sp->full];
    int j = single_class(B->den, sc->n);
    if (j < 0) { *why = "an elliptic integral of a binomial with a denominator not in x^n (not yet)"; return NULL; }
    Polynomial* Dt = class_part(B->den, sc, j), *V = class_part(sp->U, sc, 0);
    Rational sg = rat_from_si(sc->sigma, 1);
    Scale back = *sc;                                   // shares kn, read only
    back.back = true;
    Expr* out = NULL;
    bool ok = true;
    for (int r = 0; r < sc->n && ok; r++) {
        Polynomial* Nr0 = class_part(B->num, sc, r);
        if (poly_is_zero(Nr0)) { free_polynomial(Nr0); continue; }
        Polynomial* Nr = poly_scale(Nr0, &sg);
        free_polynomial(Nr0);
        Expr* G = class_integral(&(ClassIntegrand){ Nr, Dt, V }, why);
        if (!G) { ok = false; continue; }
        out = plus(out, times_k_power(expr_map_fractions(G, unscaled_fraction, &back), sc, r - j + 1));
        free_expr(G);
    }
    free_polynomial(Dt); free_polynomial(V); rat_clear(&sg);
    if (!ok && out) { free_expr(out); out = NULL; }
    return ok && !out ? create_const(0) : out;
}

static Expr* elliptic_scaled(const Split* sp, const char** why) {
    Scale sc;
    if (!binomial_scale(sp->U, &sc)) return NULL;
    sc.sigma = written_sign(sp);
    Expr* out = NULL;
    if (!sc.sigma) *why = "the sign of the written roots is not settled";
    else if ((out = scaled_classes(sp, &sc, why))) {
        Polynomial* U0 = poly_primitive_part(sp->U);
        QFn Uq = qfn_poly(U0);
        free_polynomial(U0);
        out = plus(rational_part(&sp->s.c[0]), fold_surd_products(rescaled_roots(out, &Uq)));
        qfn_free(&Uq);
    }
    scale_clear(&sc);
    return out;
}

// --- a square factor: ρ² = h²·V, so ρ = ε·h·√V with ε = ±1 on each interval where ρ is real ---

// h with h² the largest square dividing U (NULL when it is a constant)
static Polynomial* square_root_part(const Polynomial* U) {
    SquareFreeDecomp d = square_free_decompose(U);
    Rational one = rat_from_si(1, 1);
    Polynomial* h = poly_constant(&one);
    rat_clear(&one);
    for (int i = 1; i < d.count; i++) {                 // parts[i] has multiplicity i + 1
        Polynomial* p = poly_pow(d.parts[i], (unsigned)(i + 1) / 2), *t = poly_multiply(h, p);
        free_polynomial(h); free_polynomial(p);
        h = t;
    }
    free_square_free(&d);
    if (polynomial_degree(h) > 0) return h;
    free_polynomial(h);
    return NULL;
}

// ρ/(h·√V), locally constant: ±1 on each interval where ρ is real
static Expr* square_ratio(const Split* sp, const Polynomial* h, const Polynomial* V) {
    Expr* hv = create_mul(create_poly_expr(poly_copy(h)), create_sqrt(create_poly_expr(poly_copy(V))));
    return create_div(sqf_root_expr(&sp->c, sp->full), hv);
}

// how a term of ∫ B·h·√V becomes one of ε·∫ B·h·√V when ε is not one sign
typedef struct {
    const Polynomial* V;
    const Expr* rho;            // replaces a factor √V, the term divided by h
    const Polynomial* h;
    const Expr* ratio;          // multiplies the other terms
    const Polynomial* W;        // U's square-free part, for signs where ρ is real
} RootSwap;

// the square-root factors of a term, reached through products, numerators and negations
enum { MAX_ROOT_SLOTS = 8 };
typedef struct {
    Expr** slot[MAX_ROOT_SLOTS];
    int n;
} RootSlots;

static void collect_root_slots(Expr** e, RootSlots* rs) {
    Expr* n = *e;
    if (n->type == EXPR_SQRT && (n->fn_arg->type == EXPR_POLY || n->fn_arg->type == EXPR_CONST)) {
        if (rs->n < MAX_ROOT_SLOTS) rs->slot[rs->n++] = e;
        return;
    }
    if (n->type == EXPR_NEG) { collect_root_slots(&n->operand, rs); return; }
    if (n->type != EXPR_BINOP || (n->binop.op != OP_MUL && n->binop.op != OP_DIV)) return;
    collect_root_slots(&n->binop.left, rs);
    if (n->binop.op == OP_MUL) collect_root_slots(&n->binop.right, rs);
}

// r > 0 with Π √(slot radicands) = r·√V; false when they are not
static bool root_multiple(const RootSlots* rs, const Polynomial* V, Rational* r) {
    Rational one = rat_from_si(1, 1);
    Polynomial* prod = poly_constant(&one);
    for (int i = 0; i < rs->n; i++) {
        const Expr* arg = (*rs->slot[i])->fn_arg;
        Polynomial* k = arg->type == EXPR_CONST ? poly_constant(&arg->constant) : poly_copy(arg->poly);
        Polynomial* t = poly_multiply(prod, k);
        free_polynomial(prod); free_polynomial(k);
        prod = t;
    }
    Rational c, lv;
    rat_init(&c); rat_init(&lv);
    poly_coeff(&c, prod, polynomial_degree(prod)); poly_coeff(&lv, V, polynomial_degree(V));
    rat_div(&c, &c, &lv);                               // Π = c·V with c = r²
    Polynomial* cV = poly_scale(V, &c);
    long sq = 0;
    bool ok = rs->n > 0 && mpq_sgn(c.val) > 0 && sqf_same_poly(cV, prod);
    if (ok) { square_part(&c, r, &sq); ok = sq == 1; }
    free_polynomial(prod); free_polynomial(cV);
    rat_clear(&c); rat_clear(&lv); rat_clear(&one);
    return ok;
}

// a polynomial or fraction factor of *e (through products, numerators, negations) divided by h, or a polynomial
// divisor times h; false if neither
static bool divided_factor(Expr** e, const Polynomial* h) {
    Expr* n = *e;
    if (n->type == EXPR_POLY && polynomial_degree(n->poly) <= 0) return false;   // a number keeps its form
    if (n->type == EXPR_POLY || n->type == EXPR_RATIONAL_FN) {
        bool fn = n->type == EXPR_RATIONAL_FN;
        QFn q = qfn_from(poly_copy(fn ? n->ratfn.num : n->poly), fn ? poly_multiply(n->ratfn.den, h) : poly_copy(h));
        free_expr(n);
        *e = fraction_expr(&q);
        qfn_free(&q);
        return true;
    }
    if (n->type == EXPR_NEG) return divided_factor(&n->operand, h);
    if (n->type != EXPR_BINOP || (n->binop.op != OP_MUL && n->binop.op != OP_DIV)) return false;
    if (divided_factor(&n->binop.left, h)) return true;
    if (n->binop.op == OP_MUL) return divided_factor(&n->binop.right, h);
    if (n->binop.right->type != EXPR_POLY) return false;
    Polynomial* d = poly_multiply(n->binop.right->poly, h);   // a polynomial divisor takes h
    free_expr(n->binop.right);
    n->binop.right = create_poly_expr(d);
    return true;
}

// Π √(slot radicands) = √(Π) where ρ is real, not only as squares (√(−x)·√(x + 1) = −√(−x² − x) for x < −1)
static bool slots_agree(const RootSlots* slots, const RootSwap* rs) {
    Expr* prod = NULL;
    for (int i = 0; i < slots->n; i++) prod = prod ? create_mul(prod, expr_copy(*slots->slot[i])) : expr_copy(*slots->slot[i]);
    Expr* q = create_div(prod, create_sqrt(create_poly_expr(poly_copy(rs->V))));
    bool ok = uniform_sign(q, rs->rho, rs->W) == 1;
    free_expr(q);
    return ok;
}

// e times ε term by term: √V·ε = ρ/h where a term's root factors make r·√V; e taken
static Expr* swapped_terms(Expr* e, const RootSwap* rs) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB)) {
        e->binop.left = swapped_terms(e->binop.left, rs);
        e->binop.right = swapped_terms(e->binop.right, rs);
        return e;
    }
    RootSlots slots = { .n = 0 };
    collect_root_slots(&e, &slots);
    Rational r;
    rat_init(&r);
    bool swap = root_multiple(&slots, rs->V, &r) && slots_agree(&slots, rs);
    if (swap) {                                         // Π √ = r·√V becomes r·ρ/h
        for (int i = 0; i < slots.n; i++) { free_expr(*slots.slot[i]); *slots.slot[i] = create_const(1); }
        free_expr(*slots.slot[0]);
        *slots.slot[0] = rat_is_one(&r) ? expr_copy(rs->rho) : create_mul(create_const_rat(&r), expr_copy(rs->rho));
    }
    rat_clear(&r);
    if (!swap) return create_mul(expr_copy(rs->ratio), e);
    if (polynomial_degree(rs->h) <= 0) return e;        // h = 1
    return divided_factor(&e, rs->h) ? e : create_div(e, create_poly_expr(poly_copy(rs->h)));
}

// U/gcd(U, U′): the same real roots, each simple (sample_points needs them simple)
static Polynomial* squarefree_part(const Polynomial* U) {
    Polynomial* d = poly_derivative(U), *g = poly_gcd(U, d), *out = poly_divide(U, g);
    free_polynomial(d); free_polynomial(g);
    return out;
}

// ∫ B·h·√V = G times ε: a number when it is one sign wherever ρ is real, else term by term; G taken
static Expr* signed_integral(const Split* sp, Expr* G, const Polynomial* h, const Polynomial* V) {
    Expr* rho = sqf_root_expr(&sp->c, sp->full), *ratio = square_ratio(sp, h, V);
    Polynomial* W = squarefree_part(sp->U);
    int s = uniform_sign(ratio, rho, W);
    Expr* out = s > 0 ? G : s < 0 ? create_neg(G) : swapped_terms(G, &(RootSwap){ V, rho, h, ratio, W });
    free_polynomial(W); free_expr(rho); free_expr(ratio);
    return out;
}

// ∫ f = ∫ A + ε·∫ B·h·√V, V square-free; NULL when there is no square factor or ∫ B·h·√V refuses
static Expr* elliptic_square_part(const Split* sp, const char** why) {
    Polynomial* h = square_root_part(sp->U);
    if (!h) return NULL;
    Polynomial* V = poly_divide(sp->U, h), *V2 = poly_divide(V, h);
    const QFn* B = &sp->s.c[sp->full];
    Expr* g = create_mul(create_rational_fn(poly_multiply(B->num, h), poly_copy(B->den)), create_sqrt(create_poly_expr(poly_copy(V2))));
    Expr* G = integrate_elliptic(g, why), *out = NULL;
    if (G) {
        out = plus(rational_part(&sp->s.c[0]), fold_surd_products(signed_integral(sp, G, h, V2)));
    }
    free_expr(g);
    free_polynomial(h); free_polynomial(V); free_polynomial(V2);
    return out;
}

// --- a locally constant factor K of an elliptic term (K² a rational constant) folded to ±√(K²) ---

enum { MAX_TERM_FACTORS = 16 };
typedef struct {
    Expr** slot[MAX_TERM_FACTORS];
    bool below[MAX_TERM_FACTORS];
    int n;
    bool elliptic;              // the term holds elliptic_f or elliptic_e
    bool overflow;
} TermFactors;

static bool is_elliptic_node(const Expr* e) { return e->type == EXPR_ELLIPTIC_F || e->type == EXPR_ELLIPTIC_E || e->type == EXPR_ELLIPTIC_PI; }

// the factors of a term that depend on x (through products, quotients, negations), elliptic ones noted apart
static void term_factors(Expr** e, bool below, TermFactors* tf) {
    Expr* n = *e;
    if (n->type == EXPR_NEG) { term_factors(&n->operand, below, tf); return; }
    if (n->type == EXPR_BINOP && (n->binop.op == OP_MUL || n->binop.op == OP_DIV)) {
        term_factors(&n->binop.left, below, tf);
        term_factors(&n->binop.right, n->binop.op == OP_DIV ? !below : below, tf);
        return;
    }
    if (is_elliptic_node(n)) { tf->elliptic = true; return; }
    if (!answer_has_x(n)) return;
    if (tf->n == MAX_TERM_FACTORS) { tf->overflow = true; return; }
    tf->slot[tf->n] = e; tf->below[tf->n++] = below;
}

static bool square_of(const Expr* f, QFn* out);

// the value of a rational expression (numbers, polynomials, fractions, products, quotients); false otherwise
static bool value_of(const Expr* f, QFn* out) {
    if (f->type == EXPR_CONST) { *out = qfn_rat(&f->constant); return true; }
    if (f->type == EXPR_POLY) { *out = qfn_poly(f->poly); return true; }
    if (f->type == EXPR_RATIONAL_FN) { *out = qfn_from(poly_copy(f->ratfn.num), poly_copy(f->ratfn.den)); return true; }
    if (f->type != EXPR_BINOP || (f->binop.op != OP_MUL && f->binop.op != OP_DIV)) return false;
    QFn a, b;
    if (!value_of(f->binop.left, &a)) return false;
    if (!value_of(f->binop.right, &b) || (f->binop.op == OP_DIV && qfn_is_zero(&b))) { qfn_free(&a); return false; }
    QFn inv = f->binop.op == OP_DIV ? qfn_inv(&b) : qfn_copy(&b);
    *out = qfn_mul(&a, &inv);
    qfn_free(&a); qfn_free(&b); qfn_free(&inv);
    return true;
}

// f² as a fraction: a rational expression squared, or the radicand of its square root; false otherwise
static bool square_of(const Expr* f, QFn* out) {
    if (f->type == EXPR_SQRT) return value_of(f->fn_arg, out);
    QFn v;
    if (!value_of(f, &v)) return false;
    *out = qfn_mul(&v, &v);
    qfn_free(&v);
    return true;
}

// K² for the term's x-factors, true when it is a rational constant (into q)
static bool constant_square(const TermFactors* tf, Rational* q) {
    Rational one = rat_from_si(1, 1);
    Polynomial* unit = poly_constant(&one);
    QFn acc = qfn_poly(unit);
    free_polynomial(unit);
    bool ok = !tf->overflow && tf->n > 0;
    for (int i = 0; i < tf->n && ok; i++) {
        QFn sq;
        if (!(ok = square_of(*tf->slot[i], &sq))) break;
        QFn use = tf->below[i] ? qfn_inv(&sq) : qfn_copy(&sq), m = qfn_mul(&acc, &use);
        qfn_free(&sq); qfn_free(&use); qfn_free(&acc);
        acc = m;
    }
    ok = ok && polynomial_degree(acc.num) <= 0 && polynomial_degree(acc.den) <= 0;
    if (ok) {
        Rational d;
        rat_init(&d);
        poly_coeff(q, acc.num, 0); poly_coeff(&d, acc.den, 0);
        rat_div(q, q, &d);
        rat_clear(&d);
        ok = mpq_sgn(q->val) > 0;
    }
    qfn_free(&acc); rat_clear(&one);
    return ok;
}

// K as an expression (copies of the factors)
static Expr* factor_product(const TermFactors* tf) {
    Expr* top = create_const(1), *bottom = create_const(1);
    for (int i = 0; i < tf->n; i++) {
        Expr* f = expr_copy(*tf->slot[i]);
        if (tf->below[i]) bottom = create_mul(bottom, f); else top = create_mul(top, f);
    }
    return create_div(top, bottom);
}

// the sign context: ρ and U's square-free part
typedef struct {
    const Expr* rho;
    const Polynomial* W;
} SignContext;

// a term's K replaced by ±√(K²) when K² is a rational constant and K is one sign wherever ρ is real
static void fold_term_constant(Expr** term, const SignContext* sc) {
    TermFactors tf = { .n = 0 };
    term_factors(term, false, &tf);
    Rational q;
    rat_init(&q);
    if (tf.elliptic && constant_square(&tf, &q)) {
        Expr* K = factor_product(&tf);
        int sign = uniform_sign(K, sc->rho, sc->W);
        free_expr(K);
        for (int i = 0; sign && i < tf.n; i++) { free_expr(*tf.slot[i]); *tf.slot[i] = create_const(1); }
        if (sign) {
            Expr* root = create_sqrt(create_const_rat(&q));
            free_expr(*tf.slot[0]);
            *tf.slot[0] = sign > 0 ? root : create_neg(root);
        }
    }
    rat_clear(&q);
}

// each term of e folded so (e changed in place)
static void fold_term_constants(Expr** e, const SignContext* sc) {
    Expr* n = *e;
    if (n->type == EXPR_BINOP && (n->binop.op == OP_ADD || n->binop.op == OP_SUB)) {
        fold_term_constants(&n->binop.left, sc);
        fold_term_constants(&n->binop.right, sc);
    } else fold_term_constant(e, sc);
}

// e with its elliptic terms' constant factors folded, then surd-folded; e taken
static Expr* folded_constants(Expr* e, const Split* sp) {
    Expr* rho = sqf_root_expr(&sp->c, sp->full);
    Polynomial* W = squarefree_part(sp->U);
    fold_term_constants(&e, &(SignContext){ rho, W });
    free_expr(rho); free_polynomial(W);
    return fold_surd_products(e);
}

// --- a quartic with a rational root r: x = r + 1/s makes it a cubic in s ---
//
// U(r + 1/s) = C(s)/s⁴ with C a cubic (U(r) = 0), so √U = √C/s² and B·√U·dx = −B(r + 1/s)·√C(s)/s⁴ ds, integrated
// by the cubic routes (on the image of the written roots' interval, interval_hint) and signed by ρ/√U as for a square factor (h = 1); s = 1/(x − r) goes back exactly: √P(s) = √(P̃(x)/(x − r)^k)
// is √P̃/(x − r)^(k/2) when k/2 is even (√C(s) = √U/(x − r)²), else kept as the root of that fraction.

typedef struct {
    Rational r;
} RootShift;

// y^d·p(1/y)
static Polynomial* reversed(const Polynomial* p, int d) {
    Polynomial* out = create_polynomial();
    for (int k = d; k >= 0; k--) {                      // descending exponents d − k
        Rational c;
        rat_init(&c);
        poly_coeff(&c, p, k);
        if (!rat_is_zero(&c)) add_term(out, &c, d - k);
        rat_clear(&c);
    }
    return out;
}

// y + c
static Polynomial* plus_constant(const Rational* c) {
    Rational one = rat_from_si(1, 1);
    Polynomial* out = quadratic(c, &one, NULL);
    rat_clear(&one);
    return out;
}

// q with p(r + 1/s) = q(s)/s^(deg p)
static Polynomial* in_s(const Polynomial* p, const Rational* r) {
    Polynomial* X = plus_constant(r), *shifted = composed(p, X), *q = reversed(shifted, polynomial_degree(p));
    free_polynomial(X); free_polynomial(shifted);
    return q;
}

// (x − r)^k
static Polynomial* side_power(const RootShift* rs, int k) {
    Rational c;
    rat_init(&c);
    rat_neg(&c, &rs->r);
    Polynomial* X = plus_constant(&c), *out = poly_pow(X, (unsigned)k);
    free_polynomial(X);
    rat_clear(&c);
    return out;
}

// q with p(1/(x − r)) = q(x)/(x − r)^(deg p)
static Polynomial* in_x(const Polynomial* p, const RootShift* rs) {
    Polynomial* rev = reversed(p, polynomial_degree(p)), *X = side_power(rs, 1), *q = composed(rev, X);
    free_polynomial(rev); free_polynomial(X);
    return q;
}

// num/den in s as a reduced fraction in x
static Expr* fraction_in_x(const Polynomial* num, const Polynomial* den, const void* rsv) {
    const RootShift* rs = rsv;
    if (poly_is_zero(num)) return create_const(0);
    Rational one = rat_from_si(1, 1);
    Polynomial* N = in_x(num, rs), *D = den ? in_x(den, rs) : poly_constant(&one);
    int e = (den ? polynomial_degree(den) : 0) - polynomial_degree(num);   // (x − r)^e over the two
    Polynomial* xr = side_power(rs, e > 0 ? e : -e), **side = e > 0 ? &N : &D, *t = poly_multiply(*side, xr);
    free_polynomial(*side); free_polynomial(xr);
    *side = t;
    QFn q = qfn_from(N, D);
    Rational c;
    rat_init(&c);
    bool constant_top = polynomial_degree(q.num) == 0 && polynomial_degree(q.den) > 0;
    if (constant_top) poly_coeff(&c, q.num, 0);
    Expr* out = constant_top ? create_div(create_const_rat(&c), create_poly_expr(poly_copy(q.den))) : fraction_expr(&q);   // 1/x, not (1)/(x)
    qfn_free(&q); rat_clear(&one); rat_clear(&c);
    return out;
}

// √P(s) in x: √(P̃(x)·(x − r)^(k − d))/(x − r)^(k/2), k the even one of d, d + 1, when k/2 is even (no sign
// to read); otherwise √ of the fraction P(1/(x − r))
static Expr* root_in_x(const Polynomial* P, const RootShift* rs) {
    int d = polynomial_degree(P);
    if (d <= 0) return create_sqrt(create_poly_expr(poly_copy(P)));
    if ((d + d % 2) % 4) return create_sqrt(fraction_in_x(P, NULL, rs));
    Polynomial* N = in_x(P, rs);
    if (d % 2) {
        Polynomial* xr = side_power(rs, 1), *t = poly_multiply(N, xr);
        free_polynomial(N); free_polynomial(xr);
        N = t;
    }
    return create_div(create_sqrt(create_poly_expr(N)), create_poly_expr(side_power(rs, (d + d % 2) / 2)));
}

static Expr* back_in_x(const Expr* e, const RootShift* rs);

// op(a, b) when both mapped, NULL otherwise (both taken)
static Expr* binop_or_null(BinOp op, Expr* a, Expr* b) {
    if (a && b) return create_binop_expr(op, a, b);
    if (a) free_expr(a);
    if (b) free_expr(b);
    return NULL;
}

// e with s = 1/(x − r); NULL at a node it does not know (fail closed)
static Expr* back_in_x(const Expr* e, const RootShift* rs) {
    Expr* a = NULL;
    switch (e->type) {
        case EXPR_CONST: case EXPR_TRIG: return expr_copy(e);
        case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: return expr_map_fractions(e, fraction_in_x, rs);
        case EXPR_SQRT:
            if (e->fn_arg->type == EXPR_POLY) return root_in_x(e->fn_arg->poly, rs);
            return (a = back_in_x(e->fn_arg, rs)) ? create_sqrt(a) : NULL;
        case EXPR_NEG: return (a = back_in_x(e->operand, rs)) ? create_neg(a) : NULL;
        case EXPR_LN: return (a = back_in_x(e->ln_arg, rs)) ? create_ln(a) : NULL;
        case EXPR_ATAN: case EXPR_ASIN: case EXPR_ATANH: return (a = back_in_x(e->fn_arg, rs)) ? create_function(e->type, a) : NULL;
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI: {   // n and m are numbers: copied
            Expr* phi = back_in_x(e->elliptic.phi, rs);
            if (!phi) return NULL;
            Expr* m = expr_copy(e->elliptic.m);
            return e->type == EXPR_ELLIPTIC_PI ? create_elliptic_pi(expr_copy(e->elliptic.n), phi, m) : create_elliptic(e->type, phi, m);
        }
        case EXPR_BINOP: return binop_or_null(e->binop.op, back_in_x(e->binop.left, rs), back_in_x(e->binop.right, rs));
        default: return NULL;
    }
}

// a rational root of U; false when there is none
static bool shift_root(const Split* sp, RootShift* rs) {
    Factorization* fz = factorize(sp->U);
    bool found = false;
    rat_init(&rs->r);
    for (int i = 0; fz && i < fz->count && !found; i++) {
        if (polynomial_degree(fz->factors[i]) != 1) continue;
        Rational c0, c1;
        rat_init(&c0); rat_init(&c1);
        poly_coeff(&c0, fz->factors[i], 0); poly_coeff(&c1, fz->factors[i], 1);
        rat_div(&rs->r, &c0, &c1);
        rat_neg(&rs->r, &rs->r);
        found = true;
        rat_clear(&c0); rat_clear(&c1);
    }
    if (fz) free_factorization(fz);
    return found;
}

// the integrand in s: −B(r + 1/s)/s⁴ as num/den, for √C(s)
static void shifted_integrand(const Split* sp, const RootShift* rs, Polynomial** num, Polynomial** den) {
    const QFn* B = &sp->s.c[sp->full];
    Polynomial* Ns = in_s(B->num, &rs->r), *Ds = in_s(B->den, &rs->r);
    int e = polynomial_degree(B->den) - polynomial_degree(B->num) - 4;   // s^e beside Ns/Ds
    Polynomial* se = monomial_poly(e > 0 ? e : -e), *top = e > 0 ? poly_multiply(Ns, se) : poly_copy(Ns);
    *den = e < 0 ? poly_multiply(Ds, se) : poly_copy(Ds);
    Rational ms = rat_from_si(-1, 1);
    *num = poly_scale(top, &ms);
    free_polynomial(Ns); free_polynomial(Ds); free_polynomial(se); free_polynomial(top);
    rat_clear(&ms);
}

// ∫ f for a quartic U with such a root; NULL with *why untouched when U is not one
// s = 1/(x0 − r) at a sample x0 where U > 0 and every written root is real, when at another point with U > 0 one is
// not (the written roots pick an interval); NAN otherwise (the cubic's own choice)
static double principal_in_s(const Split* sp, const Rational* r) {
    static const double PTS[] = { 0.13, -0.31, 0.87, -0.77, 1.37, -1.63, 2.71, -2.9, 6.1, -5.3, 17.3, -13.7, 0.42, -0.0731 };
    double root = rat_to_double(r), hint = NAN;
    bool excluded = false;
    for (size_t k = 0; k < sizeof PTS / sizeof PTS[0]; k++) {
        if (PTS[k] == root || poly_evaluate(sp->U, PTS[k]) <= 0) continue;
        if (!roots_real_at(&sp->c, PTS[k])) excluded = true;
        else if (isnan(hint)) hint = 1 / (PTS[k] - root);
    }
    return excluded ? hint : NAN;
}

static Expr* elliptic_root_shift(const Split* sp, const char** why) {
    RootShift rs;
    if (polynomial_degree(sp->U) != 4) return NULL;
    if (!shift_root(sp, &rs)) { rat_clear(&rs.r); return NULL; }
    Expr* out = NULL;
    Rational one = rat_from_si(1, 1);
    Polynomial* num, *den, *C = in_s(sp->U, &rs.r), *h = poly_constant(&one);
    shifted_integrand(sp, &rs, &num, &den);
    double saved = interval_hint;
    interval_hint = principal_in_s(sp, &rs.r);         // the cubic's interval: the image of the written roots' one
    Expr* G = class_integral(&(ClassIntegrand){ num, den, C }, why);
    interval_hint = saved;
    Expr* F = G ? back_in_x(G, &rs) : NULL;
    if (G && !F) *why = "an answer in s that does not map back to x";
    if (F) out = plus(rational_part(&sp->s.c[0]), folded_constants(signed_integral(sp, fold_surd_products(F), h, sp->U), sp));
    if (G) free_expr(G);
    free_polynomial(den); free_polynomial(C); free_polynomial(h);
    rat_clear(&one);
    rat_clear(&rs.r);
    return out;
}

// a written root of a quotient N/D (D not constant) that is imaginary at a sample point where f is real: f is real
// there only through two imaginary roots, which the split √(N/D) = √N/√D gets wrong (fail closed)
static bool quotient_root_imaginary(const Expr* e, double x0) {
    if (e->type == EXPR_SQRT) {
        Expr* c = canonicalize((Expr*)e->fn_arg);
        bool ok = true, quotient = c && c->type == EXPR_RATIONAL_FN && polynomial_degree(c->ratfn.den) > 0;
        double v = quotient ? expr_eval(c, x0, &ok) : 0;
        if (c) free_expr(c);
        if (quotient && ok && v < 0) return true;
        return quotient_root_imaginary(e->fn_arg, x0);
    }
    if (e->type == EXPR_BINOP) return quotient_root_imaginary(e->binop.left, x0) || quotient_root_imaginary(e->binop.right, x0);
    if (e->type == EXPR_NEG) return quotient_root_imaginary(e->operand, x0);
    return false;
}

// the sample points where f is real only through imaginary roots of quotients, into pts (at most max): how many
static int imaginary_quotient_points(const Expr* f, double* pts, int max) {
    static const double PTS[] = { -13.7, -5.3, -2.9, -1.63, -0.77, -0.31, 0.13, 0.42, 0.87, 1.37, 2.71, 6.1, 17.3 };
    int n = 0;
    for (size_t k = 0; k < sizeof PTS / sizeof PTS[0] && n < max; k++)
        if (sqrt_real_at(f, PTS[k]) && quotient_root_imaginary(f, PTS[k])) pts[n++] = PTS[k];
    return n;
}

// F' = f at each such point, compared there (an amplitude off the real line, not evaluated, fails)
static bool checked_at_imaginary_quotients(const Expr* F, const Expr* f) {
    double pts[16];
    int n = imaginary_quotient_points(f, pts, 16);
    return !n || sqrt_agree_only(F, f, &(PointSet){ pts, n, false, 1e6, 1e-6, 1 }) == n;
}

// whether every written root of e (square roots, non-integer powers) has a positive radicand at x0
static bool written_roots_real(const Expr* e, double x0) {
    bool ok = true;
    switch (e->type) {
        case EXPR_SQRT: return expr_eval(e->fn_arg, x0, &ok) > 0 && ok && written_roots_real(e->fn_arg, x0);
        case EXPR_NEG: return written_roots_real(e->operand, x0);
        case EXPR_BINOP: {
            const Expr* q = e->binop.right;
            bool root = e->binop.op == OP_POW && q->type == EXPR_CONST && mpz_cmp_ui(mpq_denref(q->constant.val), 1) != 0;
            if (root && !(expr_eval(e->binop.left, x0, &ok) > 0 && ok)) return false;
            return written_roots_real(e->binop.left, x0) && written_roots_real(q, x0);
        }
        default: return true;
    }
}

// at x0 of the principal domain (f and every written root real): 1 when F is real there, 0 when not, −1 off the domain
static int principal_value_at(const Expr* F, const Expr* f, double x0) {
    if (!sqrt_real_at(f, x0) || !written_roots_real(f, x0)) return -1;
    bool ok = true;
    double v = expr_eval(F, x0, &ok);
    return ok && isfinite(v) ? 1 : 0;
}

// one sample point in each interval between the real roots of U (ρ²), into pts (at most max): how many
static int interval_points(const Expr* f, double* pts, int max) {
    Split sp;
    const char* why = NULL;
    int n = 0;
    if (split_integrand(f, &sp, &why)) {
        SqfCuts C = sqf_cuts(sp.U);
        Rational t;
        rat_init(&t);
        for (int k = 0; k <= C.L.count && n < max; k++) { sqf_cut_point(&C, k, &t); pts[n++] = rat_to_double(&t); }
        rat_clear(&t);
        sqf_cuts_free(&C);
    }
    split_free(&sp);
    return n;
}

// the answer is real somewhere on the principal domain (where f and every written root are real): an amplitude past
// its own interval there makes F complex on the whole natural domain, which the derivative checks skip (fail closed).
// Sampled once in each interval between U's roots (some are short), then on a grid
static bool covers_principal_domain(const Expr* F, const Expr* f) {
    enum { MAX_CUTS = 16, GRID = 400 };
    double cuts[MAX_CUTS];
    int n = interval_points(f, cuts, MAX_CUTS), principal = 0;
    for (int k = 0; k < n + GRID; k++) {
        int v = principal_value_at(F, f, k < n ? cuts[k] : -20 + 0.1 * (k - n) + 0.0371);
        if (v > 0) return true;
        principal += v == 0;
    }
    return principal == 0;
}

static Expr* integrate_elliptic_direct(const Expr* f, const char** why) {
    const char* quarter = NULL;                 // cube and fourth roots of one base: w = L^(1/N) first
    Expr* F = integrate_radical_base(f, &quarter);
    if (F || quarter) { if (quarter) *why = quarter; return F; }
    F = integrate_elliptic_inner(f, why);
    if (F && sqrt_agrees(F, f) && checked_at_imaginary_quotients(F, f) && covers_principal_domain(F, f)) return F;   // the identity is exact; the roots' signs checked here
    if (F) { free_expr(F); *why = "internal check failed: the elliptic answer does not differentiate back where the roots' signs differ"; return NULL; }
    const char* first = *why;                   // a binomial is scaled after any refusal (its odd classes: u = x²)
    Split sp;
    if (!split_integrand(f, &sp, why)) { split_free(&sp); return NULL; }
    Polynomial* h = square_root_part(sp.U);
    Polynomial* L = !h && first == NOT_HANDLED ? rational_root_line(sp.U) : NULL;
    const char* inner = NULL;
    if (h) F = elliptic_square_part(&sp, &inner);
    else if (L) F = elliptic_in_root(&sp, L, &inner);
    else if (!(F = first == NOT_HANDLED ? elliptic_root_shift(&sp, &inner) : NULL) && !inner) F = elliptic_scaled(&sp, &inner);
    if (h) free_polynomial(h);
    if (F && (!sqrt_agrees(F, f) || !checked_at_imaginary_quotients(F, f) || !covers_principal_domain(F, f))) { free_expr(F); F = NULL; inner = "internal check failed: the substituted answer does not differentiate back"; }
    *why = !F && inner && first == NOT_HANDLED ? inner : first;
    if (L) free_polynomial(L);
    split_free(&sp);
    return F;
}

static int reducing = 0;                        // inside a binomial reduction: its members are not reduced again

// ∫ g for a member of a binomial's class
static Expr* member_integral(const Expr* g) {
    const char* why = NULL;
    return integrate_elliptic(g, &why);
}

// the direct answer, or Chebyshev's reduction to the class member whose answer is shortest when that is shorter
Expr* integrate_elliptic(const Expr* f, const char** why) {
    Expr* F = integrate_elliptic_direct(f, why);
    if (reducing) return F;
    reducing++;
    Expr* R = binomial_reduced(f, member_integral);
    reducing--;
    if (!R) return F;
    if (F && elliptic_answer_cost(F) <= elliptic_answer_cost(R)) { free_expr(R); return F; }
    if (F) free_expr(F);
    return R;
}

static Expr* integrate_elliptic_inner(const Expr* f, const char** why) {
    Split sp;
    if (!split_integrand(f, &sp, why)) { split_free(&sp); return NULL; }
    Legendre L;
    if (!legendre_for(sp.U, &sp.c, &L)) { *why = NOT_HANDLED; split_free(&sp); return NULL; }
    Rational K;
    rat_init(&K);
    if (!radicand_identity(&L, sp.U, &K)) { *why = "an internal identity of the Legendre form failed"; rat_clear(&K); legendre_free(&L); split_free(&sp); return NULL; }
    const QFn* B = &sp.s.c[sp.full];
    Polynomial* N = poly_multiply(B->num, sp.U);
    System sys = system_of(N, B->den, sp.U, &L);
    Reduced r;
    Expr* out = NULL, *odd = NULL;
    if (!reduce(&sys, &r)) *why = "an elliptic integral of the third kind (not yet)";
    else {
        if (sys.base_kinds < 3 || odd_part(&sp, &r.c[2], &odd)) {
            Parts parts = { &sp, &sys, &r };
            Expr* main_part = L.quartic_q ? quartic_answer(&parts, &L) : algebraic_and_elliptic(&parts, &L, &K);
            if (!main_part && L.quartic_q) { *why = "the sign of the written roots is not settled"; if (odd) free_expr(odd); }
            else {
                out = plus(plus(rational_part(&sp.s.c[0]), main_part), odd);
                if (sys.base_kinds > 3) out = plus(plus(out, inverse_term(&sp, &(Third){ &L, &r.c[3], 1 })), inverse_term(&sp, &(Third){ &L, &r.c[4], -1 }));
                if (!out) out = create_const(0);
            }
        } else *why = "the odd part did not integrate";
        reduced_free(&r, sys.kinds);
    }
    system_free(&sys);
    free_polynomial(N);
    rat_clear(&K);
    legendre_free(&L);
    split_free(&sp);
    return out;
}
