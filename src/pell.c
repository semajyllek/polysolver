// Residues at infinity under one square root of even degree n (Pell's equation): when the split leaves P/y with
// deg P <= genus and no finite poles, the log part sits at the two places ∞± (rational when lc(U) is a square). A
// function g = A + B·y with divisor m·(∞+) - m·(∞-) satisfies A² - B²·U = κ, a constant, and with t = 1/x and
// S(t) = sqrt(t^n·U(1/t)) (S(0) = sqrt(lc U)) its zero at ∞- reads Ã(t) - B̃(t)·S(t) = O(t^(2m)), Ã = t^m·A(1/t),
// B̃ = t^(m - n/2)·B(1/t): a Padé system, linear over Q, nontrivial exactly when ∞+ - ∞- has order dividing m.
// d/dx ln(A + B·y) = W·y/(2κ·U) with W = 2U·(A·B' - A'·B) + A·B·U', so 2κ·P = λ·W gives the answer λ·ln|A + B·y|.
#include "algsqrt.h"
#include "matrix.h"
#include <stdlib.h>

enum { MAX_PELL = 24, MAX_TERMS = 2 * MAX_PELL + 2 };          // the order searched; series terms kept

// the coefficients s[0 .. k-1] of S(t) = sqrt(V(t)), V = t^n·U(1/t), s[0] = sqrt(lc U); false when lc U is no square
static bool root_series(const Polynomial* U, Rational* s, int k) {
    int n = polynomial_degree(U);
    Rational v0, two, acc, t;
    rat_init(&v0); rat_init(&acc); rat_init(&t);
    two = rat_from_si(2, 1);
    poly_coeff(&v0, U, n);
    mpz_t a, b;
    mpz_init(a); mpz_init(b);
    bool ok = !rat_is_negative(&v0) && !rat_is_zero(&v0) && mpz_root(a, mpq_numref(v0.val), 2) && mpz_root(b, mpq_denref(v0.val), 2);
    if (ok) { mpq_set_num(s[0].val, a); mpq_set_den(s[0].val, b); mpq_canonicalize(s[0].val); }
    for (int j = 1; ok && j < k; j++) {                         // 2·s0·s_j = v_j - Σ s_i·s_(j-i)
        poly_coeff(&acc, U, n - j);                             // v_j, 0 past the constant term
        for (int i = 1; i < j; i++) { rat_mul(&t, &s[i], &s[j - i]); rat_sub(&acc, &acc, &t); }
        rat_mul(&t, &two, &s[0]);
        rat_div(&s[j], &acc, &t);
    }
    mpz_clear(a); mpz_clear(b);
    rat_clear(&v0); rat_clear(&two); rat_clear(&acc); rat_clear(&t);
    return ok;
}

// the Padé system for order m: rows t^0 .. t^(2m-1) of Ã - B̃·S, columns Ã's m + 1 coefficients, then B̃'s
static Matrix* pade_matrix(const Rational* s, int m, int h) {
    int rows = 2 * m, cols = (m + 1) + (m - h + 1);
    Matrix* M = matrix_create(rows, cols);
    for (int j = 0; j < rows; j++) {
        if (j <= m) rat_set_si(&MAT_AT(M, j, j), 1, 1);
        for (int i = 0; i <= m - h && i <= j; i++) rat_neg(&MAT_AT(M, j, m + 1 + i), &s[j - i]);
    }
    return M;
}

// the fixed inputs: U, P, the series S of sqrt(U) at ∞, and the order m tried
typedef struct {
    const Polynomial *U, *P;
    const Rational* s;
    int m;
} PellSys;

// a candidate g = A + B·y, A² - B²·U = κ ≠ 0, with its λ; rest: 2κ·P - λ·W ≠ 0 has no residues (no_residue_rest)
typedef struct {
    Polynomial *A, *B;
    Rational kappa, lambda;
    bool rest;
} Pell;

// A and B of a candidate
typedef struct {
    Polynomial *A, *B;
} Pair;

// the null vector of E for free column f as A(x) = x^m·Ã(1/x), B(x) = x^(m-h)·B̃(1/x)
static Pair pell_pair(const Matrix* E, int f, const PellSys* S) {
    Pair g;
    int m = S->m, cols = E->cols, h = 2 * m + 2 - cols;                   // cols = (m + 1) + (m - h + 1)
    Rational* v = calloc((size_t)cols, sizeof(Rational));
    for (int k = 0; k < cols; k++) { rat_init(&v[k]); rat_set_si(&v[k], k == f ? 1 : 0, 1); }
    for (int r = 0, k = 0; r < E->rows && k < cols; k++) {
        if (rat_is_zero(&MAT_AT(E, r, k))) continue;            // row r's pivot is column k
        rat_neg(&v[k], &MAT_AT(E, r, f));
        r++;
    }
    g.A = create_polynomial(); g.B = create_polynomial();
    for (int k = 0; k <= m; k++) if (!rat_is_zero(&v[k])) add_term(g.A, &v[k], m - k);
    for (int k = m + 1; k < cols; k++) if (!rat_is_zero(&v[k])) add_term(g.B, &v[k], (m - h) - (k - m - 1));
    for (int k = 0; k < cols; k++) rat_clear(&v[k]);
    free(v);
    return g;
}

// whether column c of E is a pivot column
static bool pivot_column(const Matrix* E, int c) {
    for (int r = 0, k = 0; r < E->rows && k <= c; k++) {
        if (rat_is_zero(&MAT_AT(E, r, k))) continue;
        if (k == c) return true;
        r++;
    }
    return false;
}

// A² - B²·U as the constant κ ≠ 0; false otherwise
static bool norm_constant(const Polynomial* U, Pell* g) {
    Polynomial *a2 = poly_multiply(g->A, g->A), *b2 = poly_multiply(g->B, g->B), *b2u = poly_multiply(b2, U), *N = poly_subtract(a2, b2u);
    bool ok = !poly_is_zero(N) && polynomial_degree(N) == 0;
    if (ok) poly_coeff(&g->kappa, N, 0);
    free_polynomial(a2); free_polynomial(b2); free_polynomial(b2u); free_polynomial(N);
    return ok;
}

// λ with 2κ·P = λ·W, W = 2U·(A·B' - A'·B) + A·B·U', or up to a differential without residues (g->rest); false
// when no constant fits
static bool pell_lambda(const Polynomial* U, const Polynomial* P, Pell* g) {
    Polynomial *dA = poly_derivative(g->A), *dB = poly_derivative(g->B), *dU = poly_derivative(U);
    Polynomial *t1 = poly_multiply(g->A, dB), *t2 = poly_multiply(dA, g->B), *w = poly_subtract(t1, t2), *u2 = poly_add(U, U);
    Polynomial *a = poly_multiply(u2, w), *ab = poly_multiply(g->A, g->B), *b = poly_multiply(ab, dU), *W = poly_add(a, b);
    Rational k2, lp, lw;
    rat_init(&lp); rat_init(&lw);
    k2 = rat_from_si(2, 1);
    rat_mul(&k2, &k2, &g->kappa);
    Polynomial* lhs = poly_scale(P, &k2);
    int d = polynomial_degree(W);                               // the genus: W/y has simple poles at ∞±
    bool ok = !poly_is_zero(W);
    if (ok) {
        poly_coeff(&lp, lhs, d); poly_coeff(&lw, W, d);
        ok = !rat_is_zero(&lp);
    }
    if (ok) {
        rat_div(&g->lambda, &lp, &lw);                          // the residues at ∞± agree
        Polynomial *s = poly_scale(W, &g->lambda), *diff = poly_subtract(lhs, s);
        g->rest = no_residue_rest(U, diff);                     // what is left has no residues and is not exact
        ok = poly_is_zero(diff) || g->rest;
        free_polynomial(s); free_polynomial(diff);
    }
    Polynomial* tmp[] = { dA, dB, dU, t1, t2, w, u2, a, ab, b, W, lhs };
    for (size_t i = 0; i < sizeof tmp / sizeof tmp[0]; i++) free_polynomial(tmp[i]);
    rat_clear(&k2); rat_clear(&lp); rat_clear(&lw);
    return ok;
}

// the first null vector of order m's system that solves Pell's equation and matches P; false if none
static bool pell_at(const PellSys* S, Pell* g) {
    const Polynomial *U = S->U, *P = S->P;
    Matrix *M = pade_matrix(S->s, S->m, polynomial_degree(U) / 2), *E = matrix_rref(M);
    bool found = false;
    for (int f = 0; f < E->cols && !found; f++) {
        if (pivot_column(E, f)) continue;
        Pair p = pell_pair(E, f, S);
        g->A = p.A; g->B = p.B;
        found = !poly_is_zero(g->B) && norm_constant(U, g) && pell_lambda(U, P, g);
        if (!found) { free_polynomial(g->A); free_polynomial(g->B); }
    }
    matrix_free(M); matrix_free(E);
    return found;
}

// λ·ln|A + B·y| with A and B scaled to integer coefficients (a constant inside the ln)
static Expr* pell_term(const Polynomial* U, const Pell* g) {
    mpz_t l;
    mpz_init_set_ui(l, 1);
    for (const Term* t = g->A->head; t; t = t->next) mpz_lcm(l, l, mpq_denref(t->coeff.val));
    for (const Term* t = g->B->head; t; t = t->next) mpz_lcm(l, l, mpq_denref(t->coeff.val));
    Rational k;
    rat_init(&k);
    mpq_set_z(k.val, l);
    Polynomial *A = poly_scale(g->A, &k), *B = poly_scale(g->B, &k);
    Expr* y = create_sqrt(create_poly_expr(poly_copy(U)));
    Expr* arg = create_add(create_poly_expr(A), create_mul(create_poly_expr(B), y));
    Expr* t = create_mul(create_const_rat(&g->lambda), create_ln(arg));
    mpz_clear(l); rat_clear(&k);
    return t;
}

Expr* pell_log_part(const Polynomial* U, const Polynomial* P, bool* first_kind) {
    int n = polynomial_degree(U);
    if (n % 2 || poly_is_zero(P)) return NULL;
    Rational s[MAX_TERMS];
    for (int i = 0; i < MAX_TERMS; i++) rat_init(&s[i]);
    Expr* F = NULL;
    if (root_series(U, s, MAX_TERMS)) {
        Pell g;
        rat_init(&g.kappa); rat_init(&g.lambda);
        for (int m = n / 2; m <= MAX_PELL && !F; m++)
            if (pell_at(&(PellSys){ U, P, s, m }, &g)) {
                if (g.rest) *first_kind = true;                    // the logs leave a differential of the first kind
                else F = pell_term(U, &g);
                free_polynomial(g.A); free_polynomial(g.B);
                if (g.rest) break;
            }
        rat_clear(&g.kappa); rat_clear(&g.lambda);
    }
    for (int i = 0; i < MAX_TERMS; i++) rat_clear(&s[i]);
    return F;
}
