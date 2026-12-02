// Purely algebraic antiderivatives under one square root of any degree: ∫ b·sqrt(U) = Q·sqrt(U) with Q
// rational exactly when Q' + Q·U'/(2U) = b has a rational solution. At a pole of b of order e + 1 (a root of U
// or not) Q has order e, so Q = A/W with W = gcd(M, M') for b = N/M; at infinity Q ~ x^d gives b ~ (d + n/2)·x^(d-1)
// (n = deg U), so deg Q is deg b + 1, or -n/2 when the leading terms cancel. A's coefficients solve the linear
// system (2U·(A'·W - A·W') + A·W·U')·M = 2U·N·W²; the solution is checked exactly. Elliptic integrands whose
// integral is elementary without logarithms, such as 1/cos(x)^(3/2) + sqrt(cos(x)) in u = cos(x), take this path.
#include "algsqrt.h"
#include "expfield.h"
#include "matrix.h"
#include <stdlib.h>

enum { MAX_UNKNOWNS = 64 };                                    // coefficients of A

// the problem: U, b = N/M and W
typedef struct {
    const Polynomial *U, *N, *M;
    Polynomial* W;
} Sys;

// L(x^i) = (2U·(i·x^(i-1)·W - x^i·W') + x^i·W·U')·M, one column of the system
static Polynomial* column(int i, const Sys* S) {
    Polynomial* x = create_polynomial();
    Rational one = rat_one_val();
    add_term(x, &one, i);
    Polynomial *dx = poly_derivative(x), *dW = poly_derivative(S->W), *dU = poly_derivative(S->U);
    Polynomial *a = poly_multiply(dx, S->W), *b = poly_multiply(x, dW), *ab = poly_subtract(a, b);
    Polynomial *u2 = poly_add(S->U, S->U), *t1 = poly_multiply(u2, ab), *xw = poly_multiply(x, S->W), *t2 = poly_multiply(xw, dU);
    Polynomial *s = poly_add(t1, t2), *col = poly_multiply(s, S->M);
    Polynomial* tmp[] = { x, dx, dW, dU, a, b, ab, u2, t1, xw, t2, s };
    for (size_t k = 0; k < sizeof tmp / sizeof tmp[0]; k++) free_polynomial(tmp[k]);
    rat_clear(&one);
    return col;
}

// the right side 2U·N·W²
static Polynomial* right_side(const Sys* S) {
    Polynomial *u2 = poly_add(S->U, S->U), *un = poly_multiply(u2, S->N), *w2 = poly_multiply(S->W, S->W), *r = poly_multiply(un, w2);
    free_polynomial(u2); free_polynomial(un); free_polynomial(w2);
    return r;
}

// a linear system Σ v_i·col[i] = rhs over n columns
typedef struct {
    Polynomial** col;
    int n;
    const Polynomial* rhs;
} Linear;

// a solution (free unknowns 0) into v; false when there is none
static bool solve(const Linear* S, Rational* v) {
    Polynomial** col = S->col;
    int n = S->n;
    const Polynomial* rhs = S->rhs;
    int rows = polynomial_degree(rhs) + 1;
    for (int c = 0; c < n; c++) { int d = polynomial_degree(col[c]) + 1; if (d > rows) rows = d; }
    Matrix* A = matrix_create(rows, n + 1);
    for (int r = 0; r < rows; r++) {
        for (int c = 0; c < n; c++) poly_coeff(&MAT_AT(A, r, c), col[c], r);
        poly_coeff(&MAT_AT(A, r, n), rhs, r);
    }
    Matrix* E = matrix_rref(A);
    bool ok = true;
    for (int c = 0; c < n; c++) rat_set_si(&v[c], 0, 1);
    for (int r = 0; r < rows && ok; r++) {
        int p = 0;
        while (p < n && rat_is_zero(&MAT_AT(E, r, p))) p++;
        if (p == n) ok = rat_is_zero(&MAT_AT(E, r, n));       // 0 = c ≠ 0: inconsistent
        else rat_set(&v[p], &MAT_AT(E, r, n));                // a pivot (rref: its entry is 1)
    }
    matrix_free(A); matrix_free(E);
    return ok;
}

// Q' + Q·U'/(2U) == b exactly
static bool derivative_is(const QFn* Q, const Sys* S) {
    QFn dQ = qfn_derivative(Q), dU = qfn_from(poly_derivative(S->U), poly_add(S->U, S->U)), m = qfn_mul(Q, &dU);
    QFn sum = qfn_add(&dQ, &m, 1), b = qfn_from(poly_copy(S->N), poly_copy(S->M)), diff = qfn_add(&sum, &b, -1);
    bool same = qfn_is_zero(&diff);
    qfn_free(&dQ); qfn_free(&dU); qfn_free(&m); qfn_free(&sum); qfn_free(&b); qfn_free(&diff);
    return same;
}

// the degree bound for A: deg W + deg Q, deg Q = deg b + 1 or -n/2 (n even)
static int numerator_bound(const Sys* S) {
    int n = polynomial_degree(S->U), d = polynomial_degree(S->N) - polynomial_degree(S->M) + 1;
    if (n % 2 == 0 && -n / 2 > d) d = -n / 2;
    return polynomial_degree(S->W) + d;
}

bool algebraic_antiderivative(const Polynomial* U, const QFn* b, QFn* Q) {
    Polynomial* dM = poly_derivative(b->den);
    Sys S = { U, b->num, b->den, poly_gcd(b->den, dM) };
    free_polynomial(dM);
    int k = numerator_bound(&S);
    bool found = false;
    if (!qfn_is_zero(b) && k >= 0 && k < MAX_UNKNOWNS) {
        Polynomial* col[MAX_UNKNOWNS];
        Rational v[MAX_UNKNOWNS];
        for (int i = 0; i <= k; i++) { col[i] = column(i, &S); rat_init(&v[i]); }
        Polynomial* rhs = right_side(&S);
        if (solve(&(Linear){ col, k + 1, rhs }, v)) {
            Polynomial* A = create_polynomial();
            for (int i = 0; i <= k; i++) if (!rat_is_zero(&v[i])) add_term(A, &v[i], i);
            *Q = qfn_from(A, poly_copy(S.W));
            found = derivative_is(Q, &S);
            if (!found) qfn_free(Q);
        }
        for (int i = 0; i <= k; i++) { free_polynomial(col[i]); rat_clear(&v[i]); }
        free_polynomial(rhs);
    }
    free_polynomial(S.W);
    return found;
}

// --- the split b·y = (Q·y)' + P/(D·y), D the simple poles off U (for the log part, trager.c) ---

// the distinct factors of M that do not divide U, monic
static Polynomial* log_denominator(const Polynomial* M, const Polynomial* U) {
    Polynomial *dM = poly_derivative(M), *g = poly_gcd(M, dM), *rad = poly_divide(M, g);
    Polynomial *h = poly_gcd(rad, U), *D = poly_divide(rad, h);
    poly_make_monic(D);
    free_polynomial(dM); free_polynomial(g); free_polynomial(rad); free_polynomial(h);
    return D;
}

// the numbers of unknowns: A's coefficients 0 .. kA, P's 0 .. kP
typedef struct {
    int kA, kP;
} Unknowns;

// the columns: L(x^i)·D for A's unknowns (i <= kA), then 2·W²·M·x^j for P's (j <= kP)
static Polynomial** split_columns(const Sys* S, const Polynomial* D, Unknowns k) {
    int kA = k.kA, kP = k.kP;
    Polynomial** col = calloc((size_t)(kA + kP + 2), sizeof(Polynomial*));
    for (int i = 0; i <= kA; i++) { Polynomial* c = column(i, S); col[i] = poly_multiply(c, D); free_polynomial(c); }
    Rational two = rat_from_si(2, 1);
    Polynomial *w2 = poly_multiply(S->W, S->W), *w2m = poly_multiply(w2, S->M), *base = poly_scale(w2m, &two);
    for (int j = 0; j <= kP; j++) {
        Polynomial* x = create_polynomial();
        Rational one = rat_one_val();
        add_term(x, &one, j);
        col[kA + 1 + j] = poly_multiply(base, x);
        free_polynomial(x); rat_clear(&one);
    }
    free_polynomial(w2); free_polynomial(w2m); free_polynomial(base); rat_clear(&two);
    return col;
}

// the polynomial Σ v[off + i]·x^i, i <= k
static Polynomial* from_coeffs(const Rational* v, int off, int k) {
    Polynomial* p = create_polynomial();
    for (int i = 0; i <= k; i++) if (!rat_is_zero(&v[off + i])) add_term(p, &v[off + i], i);
    return p;
}

// Q' + Q·U'/(2U) + P/(D·U) == b exactly
static bool split_holds(const HermiteLog* H, const Sys* S) {
    QFn L = qfn_from(poly_copy(H->P), poly_multiply(H->D, S->U)), b = qfn_from(poly_copy(S->N), poly_copy(S->M));
    QFn rest = qfn_add(&b, &L, -1);
    Sys R = { S->U, rest.num, rest.den, NULL };
    bool ok = qfn_is_zero(&rest) ? qfn_is_zero(&H->Q) : derivative_is(&H->Q, &R);
    qfn_free(&L); qfn_free(&b); qfn_free(&rest);
    return ok;
}

// the split b·y = (Q·y)' + P/(D·y) for any D (D = 1 included); false when the system has no solution
static bool split(const Polynomial* U, const QFn* b, HermiteLog* out) {
    Polynomial* D = log_denominator(b->den, U);
    Polynomial* dM = poly_derivative(b->den);
    Sys S = { U, b->num, b->den, poly_gcd(b->den, dM) };
    free_polynomial(dM);
    int n = polynomial_degree(U), g = (n - 1) / 2;
    int kA = numerator_bound(&S), kP = polynomial_degree(D) + 2 * g - 1 + (n % 2 == 0);   // P/(D·y) up to x^(2g-1 or 2g)/y
    int kQ = polynomial_degree(S.W) - 1;                        // deg Q >= -1: (Q·y)' meets the second-kind x^j/y
    if (kA < kQ) kA = kQ;
    if (kA < -1) kA = -1;
    bool found = false;
    int cols = kA + kP + 2;
    if (cols <= MAX_UNKNOWNS) {
        Polynomial** col = split_columns(&S, D, (Unknowns){ kA, kP });
        Polynomial *r = right_side(&S), *rhs = poly_multiply(r, D);
        Rational v[MAX_UNKNOWNS];
        for (int i = 0; i < cols; i++) rat_init(&v[i]);
        if (solve(&(Linear){ col, cols, rhs }, v)) {
            *out = (HermiteLog){ qfn_from(from_coeffs(v, 0, kA), poly_copy(S.W)), from_coeffs(v, kA + 1, kP), poly_copy(D) };
            found = split_holds(out, &S);
            if (!found) hermite_log_free(out);
        }
        for (int i = 0; i < cols; i++) { free_polynomial(col[i]); rat_clear(&v[i]); }
        free(col); free_polynomial(r); free_polynomial(rhs);
    }
    free_polynomial(S.W); free_polynomial(D);
    return found;
}

bool hermite_log_split(const Polynomial* U, const QFn* b, HermiteLog* out) {
    Polynomial* D = log_denominator(b->den, U);
    bool none = polynomial_degree(D) < 1 && polynomial_degree(U) % 2;   // no poles off U, one ∞: no logs
    free_polynomial(D);
    return !none && split(U, b, out);
}

bool squarefree_root(const Polynomial* U) {
    Polynomial *dU = poly_derivative(U), *g = poly_gcd(U, dU);
    bool ok = polynomial_degree(g) == 0;
    free_polynomial(dU); free_polynomial(g);
    return ok;
}

bool no_residue_rest(const Polynomial* U, const Polynomial* R) {
    int n = polynomial_degree(U), g = (n - 1) / 2;
    if (poly_is_zero(R) || polynomial_degree(R) > 2 * g - (n % 2)) return false;
    if (n % 2) return true;
    Rational c;
    rat_init(&c);
    poly_coeff(&c, R, g);                                       // x^g·dx/y has residues at ∞±
    bool none = rat_is_zero(&c);
    rat_clear(&c);
    return none;
}

bool first_kind_remains(const Polynomial* U, const QFn* b) {
    HermiteLog H;
    if (polynomial_degree(U) < 3 || !squarefree_root(U) || !split(U, b, &H)) return false;
    PolyDivResult q = poly_divmod(H.P, H.D);                    // D | P: every residue at D's roots is 0
    bool rest = poly_is_zero(q.remainder) && no_residue_rest(U, q.quotient);
    free_polynomial(q.quotient); free_polynomial(q.remainder);
    hermite_log_free(&H);
    return rest;
}

void hermite_log_free(HermiteLog* H) { qfn_free(&H->Q); free_polynomial(H->P); free_polynomial(H->D); }
