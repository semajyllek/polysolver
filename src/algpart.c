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

// a solution of Σ v_i·col[i] = rhs (free unknowns 0) into v; false when there is none
static bool solve(Polynomial** col, int n, const Polynomial* rhs, Rational* v) {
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
        if (solve(col, k + 1, rhs, v)) {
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
