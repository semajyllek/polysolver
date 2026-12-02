// The logarithmic part of ∫ b·y, y = sqrt(U), deg U >= 3 (Trager's method restricted to rational s): after the
// split b·y = (Q·y)' + P/(D·y) (algpart.c), the simple poles a of P/(D·y) off U have residues
// ±ρ(a)/y(a), ρ = P/D'. Where s = ρ²/U is the same rational constant on a set of poles (one class, modulus D_c),
// the residue there is ±sqrt(s), and y = sqrt(s)·Z near the places with residue +sqrt(s), Z ≡ ρ/s (mod D_c),
// Z² ≡ U/s. A function g = sqrt(s)·A + B·y vanishing m times at those places is A + B·Z ≡ 0 (mod D_c^m): a linear
// system over Q for A, B (Abel's and Chebyshev's torsion: m is searched up to MAX_ORDER). Then
// d/dx[sqrt(s)·ln(g/ḡ)] = s·T·y/U with T = (2U·(A·B' - A'·B) + A·B·U')/(s·A² - B²·U), and P/D = Σ κ_c·s_c·T_c is
// solved exactly for the κ_c. The answer is checked numerically; failing anywhere is "not found", never a proof.
#include "algsqrt.h"
#include "expfield.h"
#include "factor.h"
#include "matrix.h"
#include "residue.h"
#include <stdlib.h>

enum { MAX_ORDER = 12, MAX_CLASSES = 6, MAX_COLS = 80 };       // torsion order searched; residue classes; unknowns

// a^-1 mod m (s·a + t·m = 1 from the extended gcd); NULL when they share a factor
static Polynomial* inverse_mod(const Polynomial* a, const Polynomial* m) {
    PolyBezout z = poly_xgcd(a, m);
    Polynomial* inv = polynomial_degree(z.g) == 0 ? poly_mod(z.s, m) : NULL;   // g is monic: 1
    free_bezout(&z);
    return inv;
}

// p·q mod m
static Polynomial* mul_mod(const Polynomial* p, const Polynomial* q, const Polynomial* m) {
    Polynomial *pq = poly_multiply(p, q), *r = poly_mod(pq, m);
    free_polynomial(pq);
    return r;
}

// one residue class: the places whose residue has the component ±sqrt(s) (all of it when s = ρ²/U is rational there)
typedef struct {
    Rational s;
    Polynomial* D;                                              // the product of its factors, monic
    Polynomial* Z0;                                             // y/sqrt(s) at the places with +sqrt(s), mod D
    Polynomial* P0;                                             // the component's residue numerator s·Z0·D' mod D
    Polynomial *A, *B;                                          // g = sqrt(s)·A + B·y, once found
    Rational kappa;
} Class;

typedef struct {
    const Polynomial *U, *P, *D;                                // the split's P/(D·y)
    Polynomial* dD;                                             // D'
    Class c[MAX_CLASSES];
    int n;
} Logs;

static void logs_free(Logs* L) {
    for (int i = 0; i < L->n; i++) {
        Class* c = &L->c[i];
        rat_clear(&c->s); rat_clear(&c->kappa); free_polynomial(c->D); free_polynomial(c->Z0); free_polynomial(c->P0);
        if (c->A) free_polynomial(c->A);
        if (c->B) free_polynomial(c->B);
    }
    free_polynomial(L->dD);
}

// ρ = P/D' mod F
static Polynomial* rho_mod(const Logs* L, const Polynomial* F) {
    Polynomial* inv = inverse_mod(L->dD, F);
    Polynomial* r = inv ? mul_mod(L->P, inv, F) : NULL;
    if (inv) free_polynomial(inv);
    return r;
}

// one factor's share of a class: the component s and y/sqrt(s) mod F at its places
typedef struct {
    const Polynomial* F;
    Rational s;
    Polynomial* z0;
} Part;

// the CRT combination of Z ≡ a (mod D) and Z ≡ b (mod F), mod D·F
static Polynomial* crt(const Polynomial* a, const Polynomial* D, const Part* p) {
    Polynomial *diff = poly_subtract(p->z0, a), *inv = inverse_mod(D, p->F), *k = mul_mod(diff, inv, p->F);
    Polynomial *dk = poly_multiply(D, k), *z = poly_add(a, dk);
    free_polynomial(diff); free_polynomial(inv); free_polynomial(k); free_polynomial(dk);
    return z;
}

// the part joined to the class of its s (a new class when none has it); false when too many
static bool join_class(Logs* L, const Part* p) {
    Class* c = NULL;
    for (int i = 0; i < L->n && !c; i++) if (rat_eq(&L->c[i].s, &p->s)) c = &L->c[i];
    if (c) {
        Polynomial *z = crt(c->Z0, c->D, p), *d = poly_multiply(c->D, p->F);
        free_polynomial(c->Z0); free_polynomial(c->D);
        c->Z0 = z; c->D = d;
        return true;
    }
    if (L->n == MAX_CLASSES) return false;
    c = &L->c[L->n++];
    *c = (Class){ .D = poly_copy(p->F), .Z0 = poly_copy(p->z0) };
    rat_init(&c->s); rat_init(&c->kappa); rat_set(&c->s, &p->s);
    return true;
}

// the residue numerator of each class's component: s·Z0·D' mod D_c (P itself when s is the whole residue square)
static void class_targets(Logs* L) {
    for (int i = 0; i < L->n; i++) {
        Class* c = &L->c[i];
        Polynomial *sz = poly_scale(c->Z0, &c->s);
        c->P0 = mul_mod(sz, L->dD, c->D);
        free_polynomial(sz);
    }
}

// p->z0 = ρ·(s + S')^-1 mod F, S' = (S - u)/2: y/sqrt(s) at the places where the component sqrt(s) is +
static void component_root(const Polynomial* rho, const Polynomial* Sh, Part* p) {
    Polynomial *kc = poly_constant(&p->s), *d = poly_add(kc, Sh), *inv = inverse_mod(d, p->F);
    p->z0 = inv ? mul_mod(rho, inv, p->F) : NULL;
    free_polynomial(kc); free_polynomial(d);
    if (inv) free_polynomial(inv);
}

// S = ρ²/U mod F of degree 2 over Q: S² = α·S + β; with u = α/2 and N = -β a rational square, the residue is
// ±sqrt(X) ± sqrt(Y), X, Y = (u ± sqrt(N))/2, and 2·(±sqrt(X·Y)) = S - u at each place
typedef struct {
    Rational X, Y;
    Polynomial* Sh;                                             // (S - u)/2
} Split;

static bool quadratic_split(const Polynomial* S, const Polynomial* F, Split* q) {
    Polynomial* S2 = mul_mod(S, S, F);
    Rational a, b, ls, u, N, r;
    rat_init(&a); rat_init(&b); rat_init(&ls); rat_init(&u); rat_init(&N); rat_init(&r);
    int d = polynomial_degree(S);
    poly_coeff(&a, S2, d); poly_coeff(&ls, S, d);
    rat_div(&a, &a, &ls);                                       // α from the top coefficient
    Polynomial *aS = poly_scale(S, &a), *rest = poly_subtract(S2, aS);
    bool ok = d > 0 && polynomial_degree(rest) <= 0;
    mpz_t m;
    mpz_init(m);
    if (ok) {
        poly_coeff(&b, rest, 0);
        rat_set_si(&r, 2, 1); rat_div(&u, &a, &r);
        rat_neg(&N, &b);
        ok = !rat_is_negative(&N) && !rat_is_zero(&N);
        if (ok) { rat_sqrt_split(&N, &r, m); ok = mpz_cmp_ui(m, 1) == 0; }   // sqrt(N) = r rational
    }
    if (ok) {
        Rational two = rat_from_si(2, 1);
        rat_add(&q->X, &u, &r); rat_div(&q->X, &q->X, &two);
        rat_sub(&q->Y, &u, &r); rat_div(&q->Y, &q->Y, &two);
        Rational mu, half = rat_from_si(1, 2);
        rat_init(&mu); rat_neg(&mu, &u);
        Polynomial *uc = poly_constant(&mu), *Su = poly_add(S, uc);
        q->Sh = poly_scale(Su, &half);
        free_polynomial(uc); free_polynomial(Su);
        rat_clear(&two); rat_clear(&mu); rat_clear(&half);
        ok = !rat_is_zero(&q->X) && !rat_is_zero(&q->Y);
        if (!ok) free_polynomial(q->Sh);
    }
    mpz_clear(m);
    free_polynomial(S2); free_polynomial(aS); free_polynomial(rest);
    rat_clear(&a); rat_clear(&b); rat_clear(&ls); rat_clear(&u); rat_clear(&N); rat_clear(&r);
    return ok;
}

// the factor F's parts joined to the classes: one class when S is a rational constant s (y/sqrt(s) = ρ/s), two when
// S is quadratic with the residue ±sqrt(X) ± sqrt(Y); false otherwise
static bool factor_parts(Logs* L, const Polynomial* F, const Polynomial* rho) {
    Polynomial *iu = inverse_mod(L->U, F), *r2 = iu ? mul_mod(rho, rho, F) : NULL, *S = iu ? mul_mod(r2, iu, F) : NULL;
    bool ok = false;
    if (S && polynomial_degree(S) == 0 && !poly_is_zero(S)) {
        Part p = { F, rat_one_val(), NULL };
        poly_coeff(&p.s, S, 0);
        Polynomial* zero = create_polynomial();
        component_root(rho, zero, &p);
        ok = p.z0 && join_class(L, &p);
        free_polynomial(zero);
        if (p.z0) free_polynomial(p.z0);
        rat_clear(&p.s);
    } else if (S) {
        Split q;
        rat_init(&q.X); rat_init(&q.Y);
        if (quadratic_split(S, F, &q)) {
            Part px = { F, q.X, NULL }, py = { F, q.Y, NULL };
            component_root(rho, q.Sh, &px); component_root(rho, q.Sh, &py);
            ok = px.z0 && py.z0 && join_class(L, &px) && join_class(L, &py);
            if (px.z0) free_polynomial(px.z0);
            if (py.z0) free_polynomial(py.z0);
            free_polynomial(q.Sh);
        }
        rat_clear(&q.X); rat_clear(&q.Y);
    }
    if (iu) free_polynomial(iu);
    if (r2) free_polynomial(r2);
    if (S) free_polynomial(S);
    return ok;
}

// the classes of D's irreducible factors; false when some residue is not of the forms above
static bool classes_of(Logs* L) {
    Factorization* f = factorize(L->D);
    bool ok = f != NULL;
    for (int i = 0; ok && i < f->count; i++) {
        Polynomial* F = poly_copy(f->factors[i]);
        poly_make_monic(F);
        Polynomial* rho = rho_mod(L, F);
        ok = rho != NULL;
        if (ok && !poly_is_zero(rho)) ok = factor_parts(L, F, rho);   // residue 0: no logarithm there
        if (rho) free_polynomial(rho);
        free_polynomial(F);
    }
    if (f) free_factorization(f);
    if (ok) class_targets(L);
    return ok && L->n > 0;
}

// Z mod D^m with Z ≡ Z0 (mod D) and Z² ≡ U/s, by Newton's iteration
static Polynomial* lifted_root(const Logs* L, const Class* c, const Polynomial* Dm) {
    Rational is = rat_one_val();
    rat_div(&is, &is, &c->s);
    Polynomial *Z = poly_mod(c->Z0, Dm), *Us = poly_scale(L->U, &is), *W = poly_mod(Us, Dm);
    free_polynomial(Us);
    for (int k = 1; k < 2 * MAX_ORDER && Z; k *= 2) {           // each step doubles the precision
        Polynomial *z2 = mul_mod(Z, Z, Dm), *e = poly_subtract(z2, W), *z2x = poly_add(Z, Z), *inv = inverse_mod(z2x, Dm);
        Polynomial* step = inv ? mul_mod(e, inv, Dm) : NULL;
        Polynomial* next = step ? poly_subtract(Z, step) : NULL;
        free_polynomial(z2); free_polynomial(e); free_polynomial(z2x);
        if (inv) free_polynomial(inv);
        if (step) free_polynomial(step);
        free_polynomial(Z);
        Z = next;
    }
    free_polynomial(W); rat_clear(&is);
    return Z;
}

// --- the function g for one class ---

// the place conditions A + B·Z ≡ 0 (mod Dm) with deg A <= dA, deg B <= dB
typedef struct {
    const Polynomial *Z, *Dm;
    int dA, dB;
} Places;

// x^i·base mod Dm
static Polynomial* shifted(const Polynomial* base, int i, const Polynomial* Dm) {
    Polynomial* x = create_polynomial();
    Rational one = rat_one_val();
    add_term(x, &one, i);
    Polynomial* r = mul_mod(x, base, Dm);
    free_polynomial(x); rat_clear(&one);
    return r;
}

// the columns x^i (i <= dA) and x^j·Z (j <= dB), reduced mod Dm, as a matrix of their coefficients
static Matrix* place_matrix(const Places* d) {
    const Polynomial *Z = d->Z, *Dm = d->Dm;
    int rows = polynomial_degree(Dm), cols = d->dA + d->dB + 2;
    Matrix* M = matrix_create(rows, cols);
    for (int c = 0; c < cols; c++) {
        Polynomial* unit = create_polynomial();
        Rational u = rat_one_val();
        add_term(unit, &u, 0);
        Polynomial* col = c <= d->dA ? shifted(unit, c, Dm) : shifted(Z, c - d->dA - 1, Dm);
        for (int r = 0; r < rows; r++) poly_coeff(&MAT_AT(M, r, c), col, r);
        free_polynomial(col); free_polynomial(unit); rat_clear(&u);
    }
    return M;
}

// A and B of a candidate
typedef struct {
    Polynomial *A, *B;
} Pair;

// the null vector of E (reduced) for free column f, as A and B
static Pair null_pair(const Matrix* E, int f, const Places* d) {
    Pair c;
    int cols = d->dA + d->dB + 2;
    Rational v[MAX_COLS];
    for (int k = 0; k < cols; k++) { rat_init(&v[k]); rat_set_si(&v[k], k == f ? 1 : 0, 1); }
    for (int r = 0, k = 0; r < E->rows && k < cols; k++) {
        if (rat_is_zero(&MAT_AT(E, r, k))) continue;            // the pivot of row r is column k
        rat_neg(&v[k], &MAT_AT(E, r, f));
        r++;
    }
    c.A = create_polynomial(); c.B = create_polynomial();
    for (int k = 0; k < cols; k++) if (!rat_is_zero(&v[k])) add_term(k <= d->dA ? c.A : c.B, &v[k], k <= d->dA ? k : k - d->dA - 1);
    for (int k = 0; k < cols; k++) rat_clear(&v[k]);
    return c;
}

// whether column c of E is a pivot column
static bool is_pivot(const Matrix* E, int c) {
    for (int r = 0, k = 0; r < E->rows && k <= c; k++) {
        if (rat_is_zero(&MAT_AT(E, r, k))) continue;
        if (k == c) return true;
        r++;
    }
    return false;
}

// T = (2U·(A·B' - A'·B) + A·B·U')/(s·A² - B²·U): d/dx[sqrt(s)·ln(g/ḡ)] = s·T·y/U
static QFn log_coefficient(const Polynomial* U, const Class* c) {
    Polynomial *dA = poly_derivative(c->A), *dB = poly_derivative(c->B), *dU = poly_derivative(U);
    Polynomial *t1 = poly_multiply(c->A, dB), *t2 = poly_multiply(dA, c->B), *w = poly_subtract(t1, t2), *u2 = poly_add(U, U);
    Polynomial *a = poly_multiply(u2, w), *ab = poly_multiply(c->A, c->B), *b = poly_multiply(ab, dU), *num = poly_add(a, b);
    Polynomial *a2 = poly_multiply(c->A, c->A), *sa2 = poly_scale(a2, &c->s), *b2 = poly_multiply(c->B, c->B), *b2u = poly_multiply(b2, U);
    Polynomial* den = poly_subtract(sa2, b2u);
    Polynomial* tmp[] = { dA, dB, dU, t1, t2, w, u2, a, ab, b, a2, sa2, b2, b2u };
    for (size_t i = 0; i < sizeof tmp / sizeof tmp[0]; i++) free_polynomial(tmp[i]);
    if (poly_is_zero(den)) { free_polynomial(num); free_polynomial(den); return qfn_zero(); }
    return qfn_from(num, den);
}

// κ·s·T - P_c/D_c is a polynomial: g adds no poles elsewhere (the polynomial parts are settled by logs_match)
static bool exact_part(const QFn* T, const Class* c, const Polynomial* Pc) {
    Rational ks;
    rat_init(&ks);
    rat_mul(&ks, &c->kappa, &c->s);
    QFn k = qfn_rat(&ks), lhs = qfn_mul(T, &k), rhs = qfn_from(poly_copy(Pc), poly_copy(c->D)), d = qfn_add(&lhs, &rhs, -1);
    bool same = polynomial_degree(d.den) == 0;
    qfn_free(&k); qfn_free(&lhs); qfn_free(&rhs); qfn_free(&d); rat_clear(&ks);
    return same;
}

// κ with κ·s·T ≡ P/D near D_c (their residues agree up to the constant κ); false when no constant does
static bool class_kappa(const Logs* L, Class* c) {
    QFn T = log_coefficient(L->U, c), dc = qfn_poly(c->D), sc = qfn_rat(&c->s), m = qfn_mul(&T, &dc), X = qfn_mul(&m, &sc);
    Polynomial *rest = poly_divide(L->D, c->D), *ir = inverse_mod(rest, c->D), *ix = inverse_mod(X.den, c->D);
    bool ok = false;
    if (ir && ix && !qfn_is_zero(&T)) {
        Polynomial *Pc = mul_mod(c->P0, ir, c->D), *Xc = mul_mod(X.num, ix, c->D);   // this component's residues
        Rational lp, lx;
        rat_init(&lp); rat_init(&lx);
        int d = polynomial_degree(Xc);
        if (!poly_is_zero(Xc) && polynomial_degree(Pc) == d) {
            poly_coeff(&lp, Pc, d); poly_coeff(&lx, Xc, d);
            rat_div(&c->kappa, &lp, &lx);
            Polynomial *k = poly_scale(Xc, &c->kappa), *diff = poly_subtract(Pc, k);
            ok = poly_is_zero(diff) && exact_part(&T, c, Pc);
            free_polynomial(k); free_polynomial(diff);
        }
        rat_clear(&lp); rat_clear(&lx);
        free_polynomial(Pc); free_polynomial(Xc);
    }
    if (ir) free_polynomial(ir);
    if (ix) free_polynomial(ix);
    free_polynomial(rest);
    qfn_free(&T); qfn_free(&dc); qfn_free(&sc); qfn_free(&m); qfn_free(&X);
    return ok;
}

// the first null vector of the place conditions with B ≠ 0 whose residues match (into c); false if none
static bool try_degrees(const Logs* L, Class* c, const Places* d) {
    Matrix *M = place_matrix(d), *E = matrix_rref(M);
    bool found = false;
    for (int f = 0; f < d->dA + d->dB + 2 && !found; f++) {
        if (is_pivot(E, f)) continue;
        Pair p = null_pair(E, f, d);
        c->A = p.A; c->B = p.B;
        found = !poly_is_zero(c->B) && !poly_is_zero(c->A) && class_kappa(L, c);
        if (!found) { free_polynomial(c->A); free_polynomial(c->B); c->A = c->B = NULL; }
    }
    matrix_free(M); matrix_free(E);
    return found;
}

// g for the class: vanishing order m = 1 .. MAX_ORDER at its places, pole order at ∞ up to m·deg D_c + deg U
static bool find_function(const Logs* L, Class* c) {
    int n = polynomial_degree(L->U), k = polynomial_degree(c->D);
    Polynomial* Dm = poly_copy(c->D);
    bool found = false;
    for (int m = 1; m <= MAX_ORDER && !found; m++) {
        if (m > 1) { Polynomial* t = poly_multiply(Dm, c->D); free_polynomial(Dm); Dm = t; }
        Polynomial* Z = lifted_root(L, c, Dm);
        for (int N = m * k; Z && N <= m * k + n && !found; N++) {
            Places d = { Z, Dm, N / 2, n % 2 ? (N - n) / 2 : N / 2 - n / 2 };
            if ((n % 2 && N < n) || d.dB < 0 || d.dA + d.dB + 2 > MAX_COLS) continue;
            found = try_degrees(L, c, &d);
        }
        if (Z) free_polynomial(Z);
    }
    free_polynomial(Dm);
    return found;
}

// --- the answer ---

// how P/D compares with the logs' Σ κ_c·s_c·T_c
typedef enum { LOGS_DIFFER, LOGS_MATCH, LOGS_FIRST_KIND } LogsFit;

// P/D - Σ κ_c·s_c·T_c: 0, or a polynomial R with R·dx/y not exact and without residues, or anything else
static LogsFit logs_match(const Logs* L) {
    QFn sum = qfn_zero();
    for (int i = 0; i < L->n; i++) {
        QFn T = log_coefficient(L->U, &L->c[i]);
        Rational ks;
        rat_init(&ks);
        rat_mul(&ks, &L->c[i].kappa, &L->c[i].s);
        QFn k = qfn_rat(&ks), t = qfn_mul(&T, &k), next = qfn_add(&sum, &t, 1);
        qfn_free(&sum); qfn_free(&T); qfn_free(&k); qfn_free(&t);
        sum = next;
        rat_clear(&ks);
    }
    QFn pd = qfn_from(poly_copy(L->P), poly_copy(L->D)), diff = qfn_add(&sum, &pd, -1);
    LogsFit fit = qfn_is_zero(&diff) ? LOGS_MATCH
                : polynomial_degree(diff.den) == 0 && no_residue_rest(L->U, diff.num) ? LOGS_FIRST_KIND : LOGS_DIFFER;
    qfn_free(&sum); qfn_free(&pd); qfn_free(&diff);
    return fit;
}

// the printed form of g = sqrt(s)·A + B·y: sqrt(m)·A2 + B2·y with sqrt(|s|) = r·sqrt(m), A2 = λ·r·A and B2 = λ·B for
// one λ (B2 monic, then integer coefficients), which leaves g/ḡ and A/(B·y) unchanged; flip when A2 led negative
typedef struct {
    Polynomial *A, *B;
    mpz_t m;
    bool flip;
} Printed;

// the lcm of the denominators of p's and q's coefficients
static void denominator_lcm(const Polynomial* p, const Polynomial* q, mpz_t l) {
    mpz_set_ui(l, 1);
    for (const Term* t = p->head; t; t = t->next) mpz_lcm(l, l, mpq_denref(t->coeff.val));
    for (const Term* t = q->head; t; t = t->next) mpz_lcm(l, l, mpq_denref(t->coeff.val));
}

static Printed printed_of(const Class* c) {
    Printed P;
    mpz_init(P.m);
    Rational a, r, lb, k;
    rat_init(&a); rat_init(&r); rat_init(&lb); rat_init(&k);
    rat_abs(&a, &c->s);
    rat_sqrt_split(&a, &r, P.m);
    poly_coeff(&lb, c->B, polynomial_degree(c->B));
    rat_div(&k, &r, &lb);
    Polynomial *A1 = poly_scale(c->A, &k), *B1 = poly_copy(c->B);
    poly_make_monic(B1);
    mpz_t l;
    mpz_init(l);
    denominator_lcm(A1, B1, l);
    mpq_set_z(k.val, l);
    P.A = poly_scale(A1, &k); P.B = poly_scale(B1, &k);
    poly_coeff(&a, P.A, polynomial_degree(P.A));
    P.flip = rat_is_negative(&a);
    if (P.flip) { Rational mo = rat_from_si(-1, 1); Polynomial* t = poly_scale(P.A, &mo); free_polynomial(P.A); P.A = t; rat_clear(&mo); }
    free_polynomial(A1); free_polynomial(B1); mpz_clear(l);
    rat_clear(&a); rat_clear(&r); rat_clear(&lb); rat_clear(&k);
    return P;
}

// sqrt(m)·p (p alone when m = 1)
static Expr* root_m_times(const mpz_t m, const Polynomial* p) {
    Rational one = rat_one_val();
    Expr* e = mpz_cmp_ui(m, 1) == 0 ? create_poly_expr(poly_copy(p)) : surd_times(&one, m, create_poly_expr(poly_copy(p)));
    rat_clear(&one);
    return e;
}

// b·y (y alone when b = 1)
static Expr* poly_times_root(const Polynomial* b, const Polynomial* U) {
    Expr* y = create_sqrt(create_poly_expr(poly_copy(U)));
    Rational b0;
    rat_init(&b0);
    poly_coeff(&b0, b, 0);
    bool one = polynomial_degree(b) == 0 && rat_is_one(&b0);
    rat_clear(&b0);
    return one ? y : create_mul(create_poly_expr(poly_copy(b)), y);
}

// k·sqrt(|s|)·e, the coefficient in front of a term
static Expr* coefficient_times(const Class* c, const Rational* k, Expr* e) {
    Rational a, r, kk;
    rat_init(&a); rat_init(&r); rat_init(&kk);
    rat_abs(&a, &c->s);
    mpz_t m;
    mpz_init(m);
    rat_sqrt_split(&a, &r, m);
    rat_mul(&kk, &r, k);
    Expr* out = surd_times(&kk, m, e);
    mpz_clear(m); rat_clear(&a); rat_clear(&r); rat_clear(&kk);
    return out;
}

// κ·sqrt(s)·ln|(sqrt(s)·A + B·y)/(sqrt(s)·A - B·y)| for s > 0; -2κ·sqrt(-s)·atan(sqrt(-s)·A/(B·y)) for s < 0
static Expr* class_term(const Polynomial* U, const Class* c) {
    Printed P = printed_of(c);
    Expr *sA = root_m_times(P.m, P.A), *By = poly_times_root(P.B, U), *t;
    Rational k = rat_from_si(rat_is_negative(&c->s) ? -2 : 1, 1);   // -2κ for atan, κ for ln; negated when flipped
    rat_mul(&k, &k, &c->kappa);
    if (P.flip) rat_neg(&k, &k);
    if (!rat_is_negative(&c->s)) t = coefficient_times(c, &k, create_ln(create_div(create_add(expr_copy(sA), expr_copy(By)), create_sub(sA, By))));
    else t = coefficient_times(c, &k, create_atan(create_div(sA, By)));
    rat_clear(&k);
    free_polynomial(P.A); free_polynomial(P.B); mpz_clear(P.m);
    return t;
}

Expr* algebraic_with_logs(const Polynomial* U, const QFn* b, bool* first_kind) {
    HermiteLog H;
    if (!hermite_log_split(U, b, &H)) return NULL;
    if (polynomial_degree(H.D) == 0) {                          // residues at infinity only: Pell's equation (pell.c)
        Expr* t = pell_log_part(U, H.P, first_kind);
        Expr* F = t && !qfn_is_zero(&H.Q) ? create_add(create_mul(qfn_expr(&H.Q), create_sqrt(create_poly_expr(poly_copy(U)))), t) : t;
        hermite_log_free(&H);
        return F;
    }
    Logs L = { U, H.P, H.D, poly_derivative(H.D), .n = 0 };
    bool ok = classes_of(&L);
    for (int i = 0; ok && i < L.n; i++) ok = find_function(&L, &L.c[i]);
    Expr* F = NULL;
    LogsFit fit = ok ? logs_match(&L) : LOGS_DIFFER;
    *first_kind = fit == LOGS_FIRST_KIND;
    if (fit == LOGS_MATCH) {
        F = qfn_is_zero(&H.Q) ? NULL : create_mul(qfn_expr(&H.Q), create_sqrt(create_poly_expr(poly_copy(U))));
        for (int i = 0; i < L.n; i++) { Expr* t = class_term(U, &L.c[i]); F = F ? create_add(F, t) : t; }
    }
    logs_free(&L);
    hermite_log_free(&H);
    return F;
}
