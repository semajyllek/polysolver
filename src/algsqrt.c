// Q(x)(y), y = sqrt(U): arithmetic, derivative, output, and the integral of a + b·y through a
// rational parametrization of y² = U or a reduction (deg U <= 2); with several roots (converted
// in sqrtfield.c), the integral piece by piece over their products.
#include "paramexpr.h"
#include "algsqrt.h"
#include "arcsubst.h"
#include "fracpow.h"
#include "sqrtfield.h"
#include "rootreal.h"
#include "expfield.h"
#include "kpoly.h"
#include "factor.h"
#include "residue.h"
#include "sqrtlog.h"
#include "roots.h"
#include "partial_frac.h"
#include <complex.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

// a + b·y
typedef struct {
    QFn a, b;
} SqFn;

// the radicand U (NULL until the first square root), and why a conversion failed
typedef struct {
    Polynomial* U;
    const char* why;
} SqCtx;

// --- arithmetic ---

static Polynomial* poly_x(void) {
    Polynomial* p = create_polynomial();
    Rational one = rat_one_val();
    add_term(p, &one, 1);
    rat_clear(&one);
    return p;
}

// c2·t² + c1·t + c0 (any of them 0)
static Polynomial* quad_t(const Rational* c2, const Rational* c1, const Rational* c0) {
    Polynomial* p = create_polynomial();
    add_term(p, c2, 2); add_term(p, c1, 1); add_term(p, c0, 0);
    return p;
}

static SqFn sq_zero(void) { return (SqFn){ qfn_zero(), qfn_zero() }; }
static SqFn sq_rat(QFn a) { return (SqFn){ a, qfn_zero() }; }      // takes a
static SqFn sq_copy(const SqFn* f) { return (SqFn){ qfn_copy(&f->a), qfn_copy(&f->b) }; }
static void sq_free(SqFn* f) { qfn_free(&f->a); qfn_free(&f->b); }
static bool sq_is_zero(const SqFn* f) { return qfn_is_zero(&f->a) && qfn_is_zero(&f->b); }

static SqFn sq_add(const SqFn* f, const SqFn* g, int sign) {
    return (SqFn){ qfn_add(&f->a, &g->a, sign), qfn_add(&f->b, &g->b, sign) };
}

// U as an element of Q(x), or 0 before any root (then every b is 0)
static QFn u_of(const SqCtx* c) { return c->U ? qfn_poly(c->U) : qfn_zero(); }

// (a1 + b1·y)(a2 + b2·y) = (a1·a2 + b1·b2·U) + (a1·b2 + a2·b1)·y
static SqFn sq_mul(const SqCtx* c, const SqFn* f, const SqFn* g) {
    QFn u = u_of(c), aa = qfn_mul(&f->a, &g->a), bb = qfn_mul(&f->b, &g->b), ubb = qfn_mul(&u, &bb);
    QFn ab = qfn_mul(&f->a, &g->b), ba = qfn_mul(&f->b, &g->a);
    SqFn r = { qfn_add(&aa, &ubb, 1), qfn_add(&ab, &ba, 1) };
    qfn_free(&u); qfn_free(&aa); qfn_free(&bb); qfn_free(&ubb); qfn_free(&ab); qfn_free(&ba);
    return r;
}

// 1/(a + b·y) = (a - b·y)/(a² - b²·U) for f ≠ 0 (the norm vanishes only at 0: U is not a square)
static SqFn sq_inv(const SqCtx* c, const SqFn* f) {
    QFn u = u_of(c), aa = qfn_mul(&f->a, &f->a), bb = qfn_mul(&f->b, &f->b), ubb = qfn_mul(&u, &bb);
    QFn n = qfn_add(&aa, &ubb, -1), in = qfn_inv(&n), z = qfn_zero(), nb = qfn_add(&z, &f->b, -1);
    SqFn r = { qfn_mul(&f->a, &in), qfn_mul(&nb, &in) };
    qfn_free(&u); qfn_free(&aa); qfn_free(&bb); qfn_free(&ubb); qfn_free(&n); qfn_free(&in); qfn_free(&z); qfn_free(&nb);
    return r;
}

// D(a + b·y) = a' + (b' + b·U'/(2U))·y
static SqFn sq_deriv(const SqCtx* c, const SqFn* f) {
    SqFn r = { qfn_derivative(&f->a), qfn_derivative(&f->b) };
    if (!c->U || qfn_is_zero(&f->b)) return r;
    Rational two = rat_from_int(2);
    QFn half = qfn_from(poly_derivative(c->U), poly_scale(c->U, &two)), bh = qfn_mul(&f->b, &half), s = qfn_add(&r.b, &bh, 1);
    qfn_free(&r.b); qfn_free(&half); qfn_free(&bh);
    r.b = s;
    rat_clear(&two);
    return r;
}

// --- Q(x)(y) -> expressions ---

// b·sqrt(U): c·sqrt(U), p·sqrt(U), or (n·sqrt(U))/d
static Expr* times_root(const QFn* b, const Polynomial* U) {
    Rational u;
    rat_init(&u);
    poly_coeff(&u, U, 0);
    Expr* s = create_sqrt(polynomial_degree(U) == 0 ? create_const_rat(&u) : create_poly_expr(poly_copy(U))); // sqrt(2) a constant
    rat_clear(&u);
    Rational k;
    rat_init(&k);
    Expr* n;
    if (polynomial_degree(b->num) == 0) {                 // a constant numerator folds in front
        poly_coeff(&k, b->num, 0);
        n = rat_is_one(&k) ? s : create_mul(create_const_rat(&k), s);
    } else n = create_mul(create_poly_expr(poly_copy(b->num)), s);
    rat_clear(&k);
    return polynomial_degree(b->den) == 0 ? n : create_div(n, create_poly_expr(poly_copy(b->den)));
}

// a + b·y, over one denominator when a and b have a nonconstant one: (A + B·y)/D
static Expr* sq_expr(const SqFn* f, const Polynomial* U) {
    if (qfn_is_zero(&f->b)) return qfn_expr(&f->a);
    if (qfn_is_zero(&f->a)) return times_root(&f->b, U);
    if (polynomial_degree(f->a.den) == 0 && polynomial_degree(f->b.den) == 0) return create_add(qfn_expr(&f->a), times_root(&f->b, U));
    Polynomial* D = poly_lcm(f->a.den, f->b.den);              // both monic, so D is too
    QFn d = qfn_poly(D), A = qfn_mul(&f->a, &d), B = qfn_mul(&f->b, &d);   // polynomials now
    Expr* e = create_div(create_add(qfn_expr(&A), times_root(&B, U)), create_poly_expr(D));
    qfn_free(&d); qfn_free(&A); qfn_free(&B);
    return e;
}

// e in Q(x)(y), y = sqrt(c->U) when c->U is preset (the caller's), else the root found here
// (then the caller's to free); false with c->why (a second root among them)
static bool form_in(const Expr* e, SqCtx* c, SqFn* f) {
    Polynomial* preset = c->U;
    SqfCtx m = { .n = preset ? 1 : 0, .U = { preset } };
    Sqf g;
    bool ok = sqf_form(e, &m, &g);
    if (ok && m.n > 1) { ok = false; m.why = "two different square roots in a definite integral are not supported yet"; sqf_free(&g); }
    if (ok) { *f = (SqFn){ sqf_take(&g, 0), sqf_take(&g, 1) }; sqf_free(&g); }
    for (int i = 0; i < m.n; i++) if (m.U[i] != preset && !(ok && i == 0)) free_polynomial(m.U[i]);
    if (ok && m.n) c->U = m.U[0];
    c->why = m.why;
    return ok;
}

// e converted with one root at most, or false with c->why (U is freed by the caller)
static bool form_of(const Expr* e, SqCtx* c, SqFn* f) {
    *c = (SqCtx){ NULL, NULL };
    return form_in(e, c, f);
}

// simplify (deriv false) or differentiate e: one root through Q(x)(y), several through sqrtfield.c
static Expr* sqrt_action(const Expr* e, bool deriv, const char** why) {
    if (expr_has_param(e)) { *why = PARAMS_NOT_YET; return NULL; }
    SqfCtx m = { .n = 0 };
    Sqf g;
    Expr* r = NULL;
    if (sqf_form(e, &m, &g) && m.n <= 1) {
        SqCtx c = { m.n ? m.U[0] : NULL, NULL };
        SqFn f = { sqf_take(&g, 0), sqf_take(&g, 1) };
        SqFn d = deriv ? sq_deriv(&c, &f) : sq_copy(&f);
        r = sq_expr(&d, c.U);
        sq_free(&d); sq_free(&f); sqf_free(&g);
    } else if (!m.why) {
        Sqf d = deriv ? sqf_deriv(&m, &g) : (Sqf){ .size = 0 };
        r = sqf_expr(&m, deriv ? &d : &g);
        sqf_free(&d); sqf_free(&g);
    }
    *why = m.why;
    sqf_ctx_free(&m);
    return r;
}

Expr* simplify_sqrt(const Expr* e, const char** why) { return sqrt_action(e, false, why); }
Expr* differentiate_sqrt(const Expr* e, const char** why) { return sqrt_action(e, true, why); }

// a sqrt node, or a power whose exponent is not an integer (half-integers and other fractions)
bool expr_has_sqrt(const Expr* e) {
    switch (e->type) {
        case EXPR_SQRT: return true;
        case EXPR_NEG: return expr_has_sqrt(e->operand);
        case EXPR_LN: return expr_has_sqrt(e->ln_arg);
        case EXPR_ATAN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return expr_has_sqrt(e->fn_arg);
        case EXPR_BINOP: {
            if (expr_has_sqrt(e->binop.left) || expr_has_sqrt(e->binop.right)) return true;
            if (e->binop.op != OP_POW) return false;
            Rational k;
            rat_init(&k);
            bool frac = sqf_constant_of(e->binop.right, &k) && mpz_cmp_ui(mpq_denref(k.val), 1) != 0;
            rat_clear(&k);
            return frac;
        }
        default: return false;
    }
}

// --- a rational parametrization x = X(t), y = Y(t) of y² = U, and its inverse t = T(x, y) ---

typedef struct {
    QFn X, Y;   // rational functions of t (written in the variable x)
    SqFn T;     // t as an element of Q(x)(y)
} Param;

static void param_free(Param* P) { qfn_free(&P->X); qfn_free(&P->Y); sq_free(&P->T); }

// X = Xn/D, Y = Yn/D (takes all three)
static void param_set(Param* P, Polynomial* Xn, Polynomial* Yn, Polynomial* D) {
    P->X = qfn_from(Xn, poly_copy(D));
    P->Y = qfn_from(Yn, D);
}

// U = b·x + c: t = y, X = (t² - c)/b, Y = b·t/b
static void param_linear(const Rational* q, Param* P) {
    Rational one = rat_one_val(), zero = rat_zero_val(), mc;
    rat_init(&mc);
    rat_neg(&mc, &q[0]);
    param_set(P, quad_t(&one, &zero, &mc), quad_t(&zero, &q[1], &zero), poly_constant(&q[1]));
    P->T = (SqFn){ qfn_zero(), qfn_const(1, 1) };
    rat_clear(&one); rat_clear(&zero); rat_clear(&mc);
}

// a = s²: y = t - s·x (Euler), X = (t² - c)/(2s·t + b), Y = (s·t² + b·t + s·c)/(2s·t + b), T = s·x + y
static void param_euler(const Rational* q, const Rational* s, Param* P) {
    Rational one = rat_one_val(), zero = rat_zero_val(), mc, s2, sc;
    rat_init(&mc); rat_init(&s2); rat_init(&sc);
    rat_neg(&mc, &q[0]);
    rat_add(&s2, s, s);
    rat_mul(&sc, s, &q[0]);
    param_set(P, quad_t(&one, &zero, &mc), quad_t(s, &q[1], &sc), quad_t(&zero, &s2, &q[1]));
    Polynomial* sx = quad_t(&zero, s, &zero);
    P->T = (SqFn){ qfn_poly(sx), qfn_const(1, 1) };
    free_polynomial(sx);
    rat_clear(&one); rat_clear(&zero); rat_clear(&mc); rat_clear(&s2); rat_clear(&sc);
}

// a point (x0, y0), y0² = U(x0): t = (y - y0)/(x - x0), with u1 = U'(x0)
//   X = (x0·t² - 2y0·t + u1 - a·x0)/(t² - a),  Y = (-y0·t² + u1·t - a·y0)/(t² - a)
static void param_point(const Rational* q, const Rational* pt, Param* P) {
    const Rational *x0 = &pt[0], *y0 = &pt[1], *a = &q[2];
    Rational one = rat_one_val(), zero = rat_zero_val(), u1, t, m2y, k, ma, my, may;
    rat_init(&u1); rat_init(&t); rat_init(&m2y); rat_init(&k); rat_init(&ma); rat_init(&my); rat_init(&may);
    rat_mul(&u1, a, x0); rat_add(&u1, &u1, &u1); rat_add(&u1, &u1, &q[1]);   // 2a·x0 + b
    rat_add(&m2y, y0, y0); rat_neg(&m2y, &m2y);
    rat_mul(&t, a, x0); rat_sub(&k, &u1, &t);                                // u1 - a·x0
    rat_neg(&ma, a); rat_neg(&my, y0); rat_mul(&may, &ma, y0);
    param_set(P, quad_t(x0, &m2y, &k), quad_t(&my, &u1, &may), quad_t(&one, &zero, &ma));
    Rational mx0;
    rat_init(&mx0);
    rat_neg(&mx0, x0);
    Polynomial* lin = quad_t(&zero, &one, &mx0);                             // x - x0
    QFn d = qfn_poly(lin), id = qfn_inv(&d), ny = qfn_rat(&my);
    P->T = (SqFn){ qfn_mul(&ny, &id), id };
    qfn_free(&d); qfn_free(&ny);
    free_polynomial(lin);
    rat_clear(&one); rat_clear(&zero); rat_clear(&u1); rat_clear(&t); rat_clear(&m2y); rat_clear(&k);
    rat_clear(&ma); rat_clear(&my); rat_clear(&may); rat_clear(&mx0);
}

#define POINT_HEIGHT 40 // rational points x0 = p/q with |p| + q up to this are tried

// the square root of a rational square
static void rat_sqrt_exact(Rational* r, const Rational* q) {
    mpz_sqrt(mpq_numref(r->val), mpq_numref(q->val));
    mpz_sqrt(mpq_denref(r->val), mpq_denref(q->val));
}

// a rational root x0 of the quadratic U as the point (x0, 0): the integrand in t is then even (x rational in t²)
static bool root_point(const Rational* q, Rational* pt) {
    Rational disc, four_ac;
    rat_init(&disc); rat_init(&four_ac);
    rat_mul(&disc, &q[1], &q[1]);
    rat_mul(&four_ac, &q[2], &q[0]);
    mpq_mul_2exp(four_ac.val, four_ac.val, 2);
    rat_sub(&disc, &disc, &four_ac);                             // b² - 4ac
    bool rational = sqf_rational_square(&disc);
    if (rational) {                                              // x0 = (sqrt(disc) - b)/(2a), y0 = 0
        rat_sqrt_exact(&pt[0], &disc);
        rat_sub(&pt[0], &pt[0], &q[1]);
        rat_div(&pt[0], &pt[0], &q[2]);
        mpq_div_2exp(pt[0].val, pt[0].val, 1);
        mpq_set_ui(pt[1].val, 0, 1);
    }
    rat_clear(&disc); rat_clear(&four_ac);
    return rational;
}

// a rational point (x0, y0 >= 0) on y² = U, small x0 first (x0 = 0 is tried first)
static bool rational_point(const Polynomial* U, Rational* pt) {
    Rational v;
    rat_init(&v);
    bool found = false;
    for (int h = 1; !found && h <= POINT_HEIGHT; h++)
        for (int qd = 1; !found && qd <= h; qd++)
            for (int sg = 1; !found && sg >= -1; sg -= 2) {
                int p = sg * (h - qd);
                if (p == 0 && (qd != 1 || sg < 0)) continue;      // 0 once
                mpq_set_si(pt[0].val, p, (unsigned long)qd);
                mpq_canonicalize(pt[0].val);
                if (mpz_cmp_ui(mpq_denref(pt[0].val), (unsigned long)qd) != 0) continue;   // not in lowest terms: seen before
                poly_eval_rat(&v, U, &pt[0]);
                if (sqf_rational_square(&v)) { rat_sqrt_exact(&pt[1], &v); found = true; }
            }
    rat_clear(&v);
    return found;
}

// the point to draw lines through: x0 = 0 when on the conic, else a rational root (t² then rational in x, the
// integrand even in t), else the search
static bool conic_point(const Polynomial* U, const Rational* q, Rational* pt) {
    if (!sqf_rational_square(&q[0]) && root_point(q, pt)) return true;
    return rational_point(U, pt);
}

// U's coefficients q[k] of x^k, k <= 2
static void quad_coeffs(const Polynomial* U, Rational* q) {
    for (int k = 0; k < 3; k++) { rat_init(&q[k]); poly_coeff(&q[k], U, k); }
}

// a parametrization of y² = U for deg U = 1 or 2; false when U is a conic without a rational point
static bool param_of(const Polynomial* U, Param* P) {
    Rational q[3], s, pt[2];
    quad_coeffs(U, q);
    rat_init(&s); rat_init(&pt[0]); rat_init(&pt[1]);
    bool ok = true;
    if (polynomial_degree(U) == 1) param_linear(q, P);
    else if (sqf_rational_square(&q[2])) { rat_sqrt_exact(&s, &q[2]); param_euler(q, &s, P); }
    else if (conic_point(U, q, pt)) param_point(q, pt, P);
    else ok = false;
    for (int k = 0; k < 3; k++) rat_clear(&q[k]);
    rat_clear(&s); rat_clear(&pt[0]); rat_clear(&pt[1]);
    return ok;
}

bool conic_param(const Polynomial* U, ConicParam* out) {
    Param P;
    if (!param_of(U, &P)) return false;
    *out = (ConicParam){ P.X, P.Y, P.T.a, P.T.b };
    return true;
}

void conic_param_free(ConicParam* C) { qfn_free(&C->X); qfn_free(&C->Y); qfn_free(&C->Ta); qfn_free(&C->Tb); }

// --- composition ---

// p(X) for X ∈ Q(t), by Horner
static QFn poly_at_q(const Polynomial* p, const QFn* X) {
    QFn acc = qfn_zero();
    Rational c;
    rat_init(&c);
    for (int k = polynomial_degree(p); k >= 0; k--) {
        poly_coeff(&c, p, k);
        QFn ck = qfn_rat(&c), m = qfn_mul(&acc, X), s = qfn_add(&m, &ck, 1);
        qfn_free(&acc); qfn_free(&ck); qfn_free(&m);
        acc = s;
    }
    rat_clear(&c);
    return acc;
}

// f(X) for f, X ∈ Q(t)
static QFn qfn_at_q(const QFn* f, const QFn* X) {
    QFn n = poly_at_q(f->num, X), d = poly_at_q(f->den, X), id = qfn_inv(&d), r = qfn_mul(&n, &id);
    qfn_free(&n); qfn_free(&d); qfn_free(&id);
    return r;
}

// p(T) for T ∈ Q(x)(y)
static SqFn poly_at_sq(const SqCtx* c, const Polynomial* p, const SqFn* T) {
    SqFn acc = sq_zero();
    Rational k;
    rat_init(&k);
    for (int e = polynomial_degree(p); e >= 0; e--) {
        poly_coeff(&k, p, e);
        SqFn ck = sq_rat(qfn_rat(&k)), m = sq_mul(c, &acc, T), s = sq_add(&m, &ck, 1);
        sq_free(&acc); sq_free(&ck); sq_free(&m);
        acc = s;
    }
    rat_clear(&k);
    return acc;
}

// f(T) for f ∈ Q(t), T ∈ Q(x)(y)
static SqFn qfn_at_sq(const SqCtx* c, const QFn* f, const SqFn* T) {
    SqFn n = poly_at_sq(c, f->num, T), d = poly_at_sq(c, f->den, T), id = sq_inv(c, &d), r = sq_mul(c, &n, &id);
    sq_free(&n); sq_free(&d); sq_free(&id);
    return r;
}

static bool sq_equal(const SqFn* f, const SqFn* g) {
    SqFn d = sq_add(f, g, -1);
    bool z = sq_is_zero(&d);
    sq_free(&d);
    return z;
}

// X(T) = x and Y(T) = y in Q(x)(y): then F(T) has derivative f(x, y) whenever F'(t) = f(X, Y)·X'
static bool param_inverts(const SqCtx* c, const Param* P) {
    Polynomial* x = poly_x();
    SqFn X = qfn_at_sq(c, &P->X, &P->T), Y = qfn_at_sq(c, &P->Y, &P->T), ex = sq_rat(qfn_poly(x)), ey = { qfn_zero(), qfn_const(1, 1) };
    bool ok = sq_equal(&X, &ex) && sq_equal(&Y, &ey);
    sq_free(&X); sq_free(&Y); sq_free(&ex); sq_free(&ey);
    free_polynomial(x);
    return ok;
}

// --- back from t to x ---

typedef struct {
    const SqCtx* c;
    const SqFn* T;
} Back;

static Expr* back(const Expr* F, const Back* B);

// l op r (takes both)
static Expr* binop_of(BinOp op, Expr* l, Expr* r) {
    switch (op) {
        case OP_ADD: return create_add(l, r);
        case OP_SUB: return create_sub(l, r);
        case OP_MUL: return create_mul(l, r);
        case OP_DIV: return create_div(l, r);
        default: return create_pow(l, r);
    }
}

// Σ_k s[k](α)·t^k of a rational RootSum as Σ_i α^i·c_i(x, y), the c_i ∈ Q(x)(y)
static Expr* back_rootsum(const Expr* F, const Back* B) {
    int n = polynomial_degree(F->rootsum.q);
    Expr** c = malloc((size_t)n * sizeof(Expr*));
    Rational k;
    rat_init(&k);
    for (int i = 0; i < n; i++) {
        Polynomial* p = create_polynomial();                  // Σ_k [α^i]s[k]·t^k
        for (int e = 0; e <= F->rootsum.s_deg; e++) { poly_coeff(&k, F->rootsum.s[e], i); add_term(p, &k, e); }
        SqFn v = poly_at_sq(B->c, p, B->T);
        c[i] = sq_is_zero(&v) ? NULL : sq_expr(&v, B->c->U);
        sq_free(&v);
        free_polynomial(p);
    }
    rat_clear(&k);
    return create_rootsum_terms(poly_copy(F->rootsum.q), c);
}

// F(t) with t = T(x, y): rational pieces through Q(x)(y), everything else node by node
static Expr* back(const Expr* F, const Back* B) {
    switch (F->type) {
        case EXPR_VAR: return sq_expr(B->T, B->c->U);
        case EXPR_POLY: { SqFn v = poly_at_sq(B->c, F->poly, B->T); Expr* e = sq_expr(&v, B->c->U); sq_free(&v); return e; }
        case EXPR_RATIONAL_FN: {
            QFn f = qfn_from(poly_copy(F->ratfn.num), poly_copy(F->ratfn.den));
            SqFn v = qfn_at_sq(B->c, &f, B->T);
            Expr* e = sq_expr(&v, B->c->U);
            sq_free(&v); qfn_free(&f);
            return e;
        }
        case EXPR_BINOP: return binop_of(F->binop.op, back(F->binop.left, B), back(F->binop.right, B));
        case EXPR_NEG: return create_neg(back(F->operand, B));
        case EXPR_LN: return create_ln(back(F->ln_arg, B));
        case EXPR_ATAN: return create_atan(back(F->fn_arg, B));
        case EXPR_SQRT: return create_sqrt(back(F->fn_arg, B));   // sqrt(V(u)) -> sqrt(V(x^n)); constants unchanged
        case EXPR_ROOTSUM: return F->rootsum.s ? back_rootsum(F, B) : expr_copy(F);
        default: return expr_copy(F);                         // constants: sqrt(2), cos(pi/5), ...
    }
}

// F's summands: those rational in t (no ln, atan, RootSum or irrational constant) summed in
// Q(t) and substituted once, so they come back as one normal form a + b·y; the rest term by term
typedef struct {
    QFn rat;
    Expr* rest;
} Split;

static void split_terms(const Expr* F, int sign, Split* S, const Back* B) {
    if (F->type == EXPR_BINOP && (F->binop.op == OP_ADD || F->binop.op == OP_SUB)) {
        split_terms(F->binop.left, sign, S, B);
        split_terms(F->binop.right, F->binop.op == OP_ADD ? sign : -sign, S, B);
        return;
    }
    if (F->type == EXPR_NEG) { split_terms(F->operand, -sign, S, B); return; }
    Expr* c = canonicalize((Expr*)F);
    if (c && (c->type == EXPR_POLY || c->type == EXPR_RATIONAL_FN)) {
        QFn q = c->type == EXPR_POLY ? qfn_poly(c->poly) : qfn_from(poly_copy(c->ratfn.num), poly_copy(c->ratfn.den));
        QFn s = qfn_add(&S->rat, &q, sign);
        qfn_free(&S->rat); qfn_free(&q);
        S->rat = s;
    } else {
        Expr* t = back(F, B);
        S->rest = expr_append_sum(S->rest, sign > 0 ? t : create_neg(t));
    }
    free_expr(c);
}

// the whole of F(T): the rational part as one element of Q(x)(y), then the other terms
static Expr* back_sum(const Expr* F, const Back* B) {
    Split S = { qfn_zero(), NULL };
    split_terms(F, 1, &S, B);
    Expr* e = NULL;
    if (!qfn_is_zero(&S.rat)) {
        SqFn v = qfn_at_sq(B->c, &S.rat, B->T);
        Rational k;
        rat_init(&k);
        if (qfn_constant(&v.a, &k)) { qfn_free(&v.a); v.a = qfn_zero(); }   // an additive constant: dropped
        rat_clear(&k);
        if (!sq_is_zero(&v)) e = sq_expr(&v, B->c->U);
        sq_free(&v);
    }
    qfn_free(&S.rat);
    e = S.rest ? expr_append_sum(e, S.rest) : e;
    return e ? e : create_const(0);
}

// --- integration ---

// --- conics without a rational point: ∫ N/(U^m·y) by reduction (U = a·x² + b·x + c) ---

// b·y = N/(U^m·y) for b = P/U^k: (N, m) = (P·U, 0) when k = 0, else (P, k - 1); false when den(b)
// is not a power of U (the monic den is (U/lc)^k, so P = num·lc^k)
static bool as_reduction(const Polynomial* U, const QFn* b, Polynomial** N, int* m) {
    int k = polynomial_degree(b->den) / 2;
    Rational lc, lk;
    rat_init(&lc); rat_init(&lk);
    poly_coeff(&lc, U, 2);
    Polynomial* Um = poly_copy(U);
    poly_make_monic(Um);
    Polynomial* Uk = poly_pow(Um, (unsigned)k);
    bool ok = polynomial_degree(b->den) == 2 * k && sqf_same_poly(Uk, b->den);
    if (ok) {
        rat_pow_int(&lk, &lc, k);
        Polynomial* P = poly_scale(b->num, &lk);
        *N = k == 0 ? poly_multiply(P, U) : poly_copy(P);
        *m = k == 0 ? 0 : k - 1;
        free_polynomial(P);
    }
    free_polynomial(Um); free_polynomial(Uk);
    rat_clear(&lc); rat_clear(&lk);
    return ok;
}

// Q'·U + h·Q·U' for the derivative of Q·y/U^m (h = 1/2 - m): D(Q·y/U^m) = (Q'U + h·Q·U')/(U^m·y)
static Polynomial* deriv_numerator(const Polynomial* U, const Polynomial* Q, const Rational* h) {
    Polynomial *dQ = poly_derivative(Q), *dU = poly_derivative(U), *l = poly_multiply(dQ, U), *qu = poly_multiply(Q, dU);
    Polynomial *r = poly_scale(qu, h), *s = poly_add(l, r);
    free_polynomial(dQ); free_polynomial(dU); free_polynomial(l); free_polynomial(qu); free_polynomial(r);
    return s;
}

// one step for m >= 1: N/(U^m·y) = D(Q·y/U^m) + N1/(U^(m-1)·y), with Q ≡ N·U'^-1/h mod U so that
// U divides N - (Q'U + h·Q·U'); returns N1
static Polynomial* reduce_step(const Polynomial* U, const Polynomial* N, int m, Polynomial** Q) {
    Rational h;
    rat_init(&h);
    mpq_set_si(h.val, 1 - 2 * m, 2);
    Polynomial* dU = poly_derivative(U);
    PolyBezout bz = poly_xgcd(dU, U);                         // s·U' + t·U = 1 (U square-free)
    Polynomial *ns = poly_multiply(N, bz.s), *q = poly_mod(ns, U), *ih = create_polynomial();
    Rational inv;
    rat_init(&inv);
    mpq_inv(inv.val, h.val);
    *Q = poly_scale(q, &inv);
    Polynomial *D = deriv_numerator(U, *Q, &h), *rest = poly_subtract(N, D), *N1 = poly_divide(rest, U);
    free_polynomial(dU); free_polynomial(ns); free_polynomial(q); free_polynomial(ih); free_polynomial(D); free_polynomial(rest);
    free_bezout(&bz);
    rat_clear(&h); rat_clear(&inv);
    return N1;
}

// m = 0: N/y = D(Q·y) + λ/y with N = Q'U + Q·U'/2 + λ, Q solved from the top coefficient down
// (x^j in Q puts a·(j + 1) on x^(j+1)); returns Q
static Polynomial* reduce_base(const Polynomial* U, const Polynomial* N, Rational* lambda) {
    Rational a, c, half;
    rat_init(&a); rat_init(&c); rat_init(&half);
    poly_coeff(&a, U, 2);
    mpq_set_si(half.val, 1, 2);
    Polynomial *Q = create_polynomial(), *R = poly_copy(N);
    for (int j = polynomial_degree(N) - 1; j >= 0; j--) {
        poly_coeff(&c, R, j + 1);
        Rational k = rat_from_int(j + 1);
        rat_mul(&k, &k, &a);
        rat_div(&c, &c, &k);                                  // q_j
        Polynomial* t = create_polynomial();
        add_term(t, &c, j);
        Polynomial *D = deriv_numerator(U, t, &half), *R2 = poly_subtract(R, D), *Q2 = poly_add(Q, t);
        free_polynomial(t); free_polynomial(D); free_polynomial(R); free_polynomial(Q);
        R = R2; Q = Q2;
        rat_clear(&k);
    }
    poly_coeff(lambda, R, 0);                                 // R is the constant λ now
    free_polynomial(R);
    rat_clear(&a); rat_clear(&c); rat_clear(&half);
    return Q;
}

// λ·∫ 1/y for deg U = 2: (λ/√A)·atan(√A·(x + b/(2a))/y), A = -a, or (λ/√a)·ln|2a·x + b + 2√a·y|
static Expr* base_integral(const Polynomial* U, const Rational* lambda) {
    Rational a, b, A, r, c1, z0;
    rat_init(&a); rat_init(&b); rat_init(&A); rat_init(&r); rat_init(&c1); rat_init(&z0);
    poly_coeff(&a, U, 2); poly_coeff(&b, U, 1);
    bool neg = rat_is_negative(&a);
    rat_abs(&A, &a);
    mpz_t m;
    mpz_init(m);
    rat_sqrt_split(&A, &r, m);                                // sqrt|a| = r·sqrt(m)
    Rational mq;
    rat_init(&mq);
    mpq_set_z(mq.val, m);
    rat_mul(&c1, &r, &mq);
    mpq_inv(c1.val, c1.val);
    rat_mul(&c1, &c1, lambda);                                // λ/sqrt|a| = c1·sqrt(m)
    Expr* y = create_sqrt(create_poly_expr(poly_copy(U))), *body;
    Polynomial* lin = create_polynomial();
    if (neg) {                                                // atan(r·sqrt(m)·(x + b/(2a))/y)
        rat_add(&z0, &a, &a);
        rat_div(&z0, &b, &z0);
        Rational one = rat_one_val();
        add_term(lin, &one, 1); add_term(lin, &z0, 0);
        rat_clear(&one);
        body = create_atan(create_div(surd_times(&r, m, create_poly_expr(lin)), y));
    } else {                                                  // ln|2a·x + b + 2r·sqrt(m)·y|
        Rational a2, r2;
        rat_init(&a2); rat_init(&r2);
        rat_add(&a2, &a, &a); rat_add(&r2, &r, &r);
        add_term(lin, &a2, 1); add_term(lin, &b, 0);
        body = create_ln(create_add(create_poly_expr(lin), surd_times(&r2, m, y)));
        rat_clear(&a2); rat_clear(&r2);
    }
    Expr* e = surd_times(&c1, m, body);
    rat_clear(&a); rat_clear(&b); rat_clear(&A); rat_clear(&r); rat_clear(&c1); rat_clear(&z0); rat_clear(&mq);
    mpz_clear(m);
    return e;
}

// b·y split by the partial fractions of b·U: bU·y with den(bU) a power of U, the algebraic part
// G·y from Hermite steps at the other factors, and the simple poles r[i]/(d[i]·y), d[i] monic
typedef struct {
    QFn bU, G;
    Polynomial **d, **r;
    int count;
} PoleSplit;

static void pole_split_free(PoleSplit* S) {
    qfn_free(&S->bU); qfn_free(&S->G);
    for (int i = 0; i < S->count; i++) { free_polynomial(S->d[i]); free_polynomial(S->r[i]); }
    free(S->d); free(S->r);
}

// acc += p/q (takes p and q)
static void qfn_accumulate(QFn* acc, Polynomial* p, Polynomial* q) {
    QFn t = qfn_from(p, q), s = qfn_add(acc, &t, 1);
    qfn_free(acc); qfn_free(&t);
    *acc = s;
}

// a pole d^j of the integrand (d coprime to U)
typedef struct {
    const Polynomial *U, *d;
    int j;
} Pole;

// one Hermite step, j >= 2: p/(d^j·y) = D(Q·y/d^(j-1)) + p1/(d^(j-1)·y), where
// D(Q·y/d^(j-1)) = (Q'·U·d + Q·U'·d/2 - (j-1)·Q·d'·U)/(d^j·y) and Q ≡ -p/((j-1)·d'·U) mod d; returns p1
static Polynomial* hermite_step(const Pole* P, const Polynomial* p, Polynomial** Q) {
    Rational k, half;
    rat_init(&k); rat_init(&half);
    mpq_set_si(k.val, P->j - 1, 1);
    mpq_set_si(half.val, 1, 2);
    Polynomial *dd = poly_derivative(P->d), *dU = poly_derivative(P->U), *ddU = poly_multiply(dd, P->U);
    Polynomial *kddU = poly_scale(ddU, &k), *m = poly_mod(kddU, P->d);
    PolyBezout bz = poly_xgcd(m, P->d);                       // s·m ≡ 1 mod d
    Polynomial *ps = poly_multiply(p, bz.s), *q = poly_mod(ps, P->d), *z = create_polynomial();
    *Q = poly_subtract(z, q);
    Polynomial *dQ = poly_derivative(*Q), *a = poly_multiply(dQ, P->U), *ad = poly_multiply(a, P->d);
    Polynomial *b = poly_multiply(*Q, dU), *bd = poly_multiply(b, P->d), *bh = poly_scale(bd, &half);
    Polynomial *c = poly_multiply(*Q, kddU), *s1 = poly_add(ad, bh), *D = poly_subtract(s1, c);
    Polynomial *rest = poly_subtract(p, D), *p1 = poly_divide(rest, P->d);
    free_polynomial(dd); free_polynomial(dU); free_polynomial(ddU); free_polynomial(kddU); free_polynomial(m);
    free_polynomial(ps); free_polynomial(q); free_polynomial(z); free_polynomial(dQ); free_polynomial(a);
    free_polynomial(ad); free_polynomial(b); free_polynomial(bd); free_polynomial(bh); free_polynomial(c);
    free_polynomial(s1); free_polynomial(D); free_polynomial(rest);
    free_bezout(&bz);
    rat_clear(&k); rat_clear(&half);
    return p1;
}

// numerators[j-1]/F^j for a primitive factor F = l·d (d monic): numerators[j-1]/l^j over d^j
static Polynomial* over_monic(const PFTerm* T, int j, const Rational* l) {
    Rational lj;
    rat_init(&lj);
    rat_pow_int(&lj, l, -j);
    Polynomial* p = poly_scale(T->numerators[j - 1], &lj);
    rat_clear(&lj);
    return p;
}

// a factor F ≠ U of the denominator of b·U: Hermite steps from F^m down to F, then the simple pole
static void split_other(const SqCtx* c, const PFTerm* T, PoleSplit* S) {
    Rational l;
    rat_init(&l);
    poly_coeff(&l, T->factor, polynomial_degree(T->factor));
    Polynomial* d = poly_copy(T->factor);
    poly_make_monic(d);
    Polynomial* p = over_monic(T, T->power, &l);
    for (int j = T->power; j >= 2; j--) {
        Polynomial* Q;
        Polynomial *p1 = hermite_step(&(Pole){ c->U, d, j }, p, &Q), *nx = over_monic(T, j - 1, &l);
        qfn_accumulate(&S->G, Q, poly_pow(d, (unsigned)(j - 1)));
        free_polynomial(p);
        p = poly_add(p1, nx);
        free_polynomial(p1); free_polynomial(nx);
    }
    PolyDivResult qr = poly_divmod(p, d);                     // p/(d·y) = quo/y + rem/(d·y)
    qfn_accumulate(&S->bU, qr.quotient, poly_copy(c->U));
    S->d[S->count] = d;
    S->r[S->count++] = qr.remainder;
    free_polynomial(p);
    rat_clear(&l);
}

// the factor F of the partial fractions is U up to a constant: numerators[j-1]/F^j = n·κ^j/U^j, κ = U/F
static bool split_radicand(const SqCtx* c, const PFTerm* T, PoleSplit* S) {
    Rational lu, lf, k;
    rat_init(&lu); rat_init(&lf); rat_init(&k);
    poly_coeff(&lu, c->U, 2);
    poly_coeff(&lf, T->factor, polynomial_degree(T->factor));
    rat_div(&k, &lu, &lf);
    Polynomial* F = poly_scale(T->factor, &k);
    bool is_u = sqf_same_poly(F, c->U);
    for (int j = 1; is_u && j <= T->power; j++) {             // b gets n·κ^j/U^(j+1)
        Rational kj;
        rat_init(&kj);
        rat_pow_int(&kj, &k, j);
        qfn_accumulate(&S->bU, poly_scale(T->numerators[j - 1], &kj), poly_pow(c->U, (unsigned)(j + 1)));
        rat_clear(&kj);
    }
    free_polynomial(F);
    rat_clear(&lu); rat_clear(&lf); rat_clear(&k);
    return is_u;
}

static void split_poles(const SqCtx* c, const QFn* b, PoleSplit* S) {
    QFn u = qfn_poly(c->U), R = qfn_mul(b, &u);
    PartialFractionDecomp* pf = partial_fractions(R.num, R.den);
    *S = (PoleSplit){ qfn_zero(), qfn_zero(), malloc((size_t)(pf->num_terms + 1) * sizeof(Polynomial*)),
                      malloc((size_t)(pf->num_terms + 1) * sizeof(Polynomial*)), 0 };
    if (pf->poly_part) qfn_accumulate(&S->bU, poly_copy(pf->poly_part), poly_copy(c->U));
    for (int i = 0; i < pf->num_terms; i++)
        if (!split_radicand(c, &pf->terms[i], S)) split_other(c, &pf->terms[i], S);
    free_pf_decomp(pf);
    qfn_free(&u); qfn_free(&R);
}

// a reduction of b·y: the algebraic part alg = G·y, λ of λ·∫ 1/y, the simple poles, their log terms
typedef struct {
    PoleSplit S;
    SqFn alg;
    Rational lambda;
    Expr* logs;
} Reduction;

// the chain for b with den(b) a power of U: b·y = D(G·y) + λ/y with G = Σ Q_i/U^(m_i), into R
static bool reduce_powers(const SqCtx* c, const QFn* b, Reduction* R) {
    Polynomial* N = NULL;
    int m = 0;
    if (!as_reduction(c->U, b, &N, &m)) return false;
    QFn G0 = qfn_zero(), *G = &G0;
    Rational* lambda = &R->lambda;
    for (; m >= 1; m--) {
        Polynomial* Q;
        Polynomial* N1 = reduce_step(c->U, N, m, &Q);
        Polynomial* Um = poly_pow(c->U, (unsigned)m);
        QFn t = qfn_from(Q, Um), s = qfn_add(G, &t, 1);
        qfn_free(G); qfn_free(&t);
        *G = s;
        free_polynomial(N);
        N = N1;
    }
    Polynomial* Q0 = reduce_base(c->U, N, lambda);
    QFn q0 = qfn_poly(Q0), s = qfn_add(G, &q0, 1), all = qfn_add(&s, &R->S.G, 1);
    qfn_free(G); qfn_free(&q0); qfn_free(&s);
    R->alg = (SqFn){ qfn_zero(), all };                      // with the Hermite steps at the other poles
    free_polynomial(N); free_polynomial(Q0);
    return true;
}

// the exact check of the algebraic part: D(G·y) + λ/y + Σ r_i/(d_i·y) = b·y
static bool reduction_checks(const SqCtx* c, const Reduction* R, const QFn* b) {
    const PoleSplit* S = &R->S;
    SqFn d = sq_deriv(c, &R->alg);
    QFn acc = qfn_copy(&d.b);
    qfn_accumulate(&acc, poly_constant(&R->lambda), poly_copy(c->U));
    for (int i = 0; i < S->count; i++) qfn_accumulate(&acc, poly_copy(S->r[i]), poly_multiply(S->d[i], c->U));
    SqFn want = { qfn_zero(), qfn_copy(b) }, got = { qfn_copy(&d.a), acc };
    bool ok = sq_equal(&got, &want);
    sq_free(&d); sq_free(&want); sq_free(&got);
    return ok;
}

// F' ≈ f at points inside the real domain of y (central differences): a guard on the ln, atan and
// RootSum terms of the simple poles, which the exact check does not cover
static bool numeric_agrees(const Expr* F, const Expr* f, const Polynomial* U) {
    static const double u[] = { -0.93, -0.71, -0.52, -0.37, -0.18, 0.11, 0.29, 0.43, 0.61, 0.83 };
    Rational a, b, c0;
    rat_init(&a); rat_init(&b); rat_init(&c0);
    poly_coeff(&a, U, 2); poly_coeff(&b, U, 1); poly_coeff(&c0, U, 0);
    double A = rat_to_double(&a), B = rat_to_double(&b), C = rat_to_double(&c0);
    double mid = -B / (2 * A), disc = B * B - 4 * A * C, h = disc > 0 ? sqrt(disc) / (2 * fabs(A)) : 0;
    rat_clear(&a); rat_clear(&b); rat_clear(&c0);
    int checked = 0;
    for (size_t i = 0; i < 2 * (sizeof u / sizeof u[0]); i++) {
        double v = u[i % 10], x0 = A < 0 ? mid + h * v : mid + (h + 1) * (v + (v > 0 ? 1 : -1)) * (i < 10 ? 1 : 2);
        bool ok = true;
        double s = 1e-4 * (1 + fabs(x0)), g = expr_eval(f, x0, &ok);
        double d1 = (expr_eval(F, x0 + s, &ok) - expr_eval(F, x0 - s, &ok)) / (2 * s);
        double d2 = (expr_eval(F, x0 + s / 2, &ok) - expr_eval(F, x0 - s / 2, &ok)) / s;
        if (!ok || !isfinite(g) || fabs(g) > 1e6 || fabs(d1 - d2) > 1e-6 * (1 + fabs(g))) continue;
        if (fabs(d2 - g) > 1e-6 * (1 + fabs(g))) return false;
        checked++;
    }
    return checked >= 2;
}

// the ln/atan/RootSum terms of the simple poles r_i/(d_i·y) in R->logs (NULL when there are none);
// false with *why when one is unsupported
static bool simple_poles(const SqCtx* c, Reduction* R, const char** why) {
    const PoleSplit* S = &R->S;
    Expr** out = &R->logs;
    *out = NULL;
    for (int i = 0; i < S->count; i++) {
        if (poly_is_zero(S->r[i])) continue;
        Expr* t = sqrt_log_part(&(SqrtLog){ c->U, S->r[i], S->d[i] }, why);
        if (!t) { free_expr(*out); *out = NULL; return false; }
        *out = expr_append_sum(*out, t);
    }
    return true;
}

// ∫ b·y on a conic without a rational point: Hermite steps at every pole (U's powers by the
// chain to ∫ 1/y), λ·∫ 1/y, and the simple poles' logarithmic part; the algebraic part is checked
// exactly, the whole answer numerically; NULL with *why otherwise
static Expr* integrate_by_reduction(const SqCtx* c, const QFn* b, const char** why) {
    Reduction R = { .logs = NULL };
    split_poles(c, b, &R.S);
    rat_init(&R.lambda);
    Expr* F = NULL;
    if (!reduce_powers(c, &R.S.bU, &R)) {
        *why = "internal error: the square-root reduction left a denominator that is not a power of U";
        pole_split_free(&R.S); rat_clear(&R.lambda);
        return NULL;
    }
    bool ok = reduction_checks(c, &R, b);
    if (!ok) *why = "internal check failed: the square-root reduction does not differentiate back";
    if (ok && simple_poles(c, &R, why)) {
        F = sq_is_zero(&R.alg) ? NULL : sq_expr(&R.alg, c->U);
        if (!rat_is_zero(&R.lambda)) F = expr_append_sum(F, base_integral(c->U, &R.lambda));
        if (R.logs) F = expr_append_sum(F, R.logs);
        if (!F) F = create_const(0);
        SqFn fb = { qfn_zero(), qfn_copy(b) };
        Expr* f = sq_expr(&fb, c->U);
        if (R.S.count && !numeric_agrees(F, f, c->U)) {
            *why = "internal check failed: the logarithmic part of the square-root integral does not differentiate back";
            free_expr(F);
            F = NULL;
        }
        free_expr(f);
        sq_free(&fb);
    }
    sq_free(&R.alg);
    pole_split_free(&R.S);
    rat_clear(&R.lambda);
    return F;
}

// ∫ b·y for deg U = 1 or 2: R(t) = b(X)·Y·X', integrated over Q, then t = T(x, y)
static Expr* integrate_root_part(const SqCtx* c, const QFn* b, const char** why) {
    Param P;
    if (!param_of(c->U, &P)) return integrate_by_reduction(c, b, why);    // no rational point: reduce
    Expr* F = NULL;
    if (!param_inverts(c, &P)) *why = "internal check failed: the parametrization of the square root does not invert";
    else {
        QFn bX = qfn_at_q(b, &P.X), dX = qfn_derivative(&P.X), bY = qfn_mul(&bX, &P.Y), R = qfn_mul(&bY, &dX);
        Expr* r = qfn_expr(&R);
        Expr* Ft = integrate(r, "x");
        if (!Ft) *why = integrate_error();
        else { F = back_sum(Ft, &(Back){ c, &P.T }); free_expr(Ft); }
        free_expr(r);
        qfn_free(&bX); qfn_free(&dX); qfn_free(&bY); qfn_free(&R);
    }
    param_free(&P);
    return F;
}

// ∫ a for a ∈ Q(x), NULL with *why on failure
static Expr* integrate_rational_part(const QFn* a, const char** why) {
    Expr* e = qfn_expr(a);
    Expr* F = integrate(e, "x");
    if (!F) *why = integrate_error();
    free_expr(e);
    return F;
}

// ∫ b·sqrt(m) = sqrt(m)·∫ b for a constant radicand (a rational ∫ b written as q·sqrt(m))
static Expr* integrate_constant_root(const SqCtx* c, const QFn* b, const char** why) {
    Expr* F = integrate_rational_part(b, why);
    if (!F) return NULL;
    Expr* k = canonicalize(F);
    Expr* r = NULL;
    if (k && (k->type == EXPR_POLY || k->type == EXPR_RATIONAL_FN)) {
        QFn q = k->type == EXPR_POLY ? qfn_poly(k->poly) : qfn_from(poly_copy(k->ratfn.num), poly_copy(k->ratfn.den));
        r = times_root(&q, c->U);
        qfn_free(&q);
    } else r = create_mul(create_sqrt(create_poly_expr(poly_copy(c->U))), expr_copy(F));
    free_expr(k); free_expr(F);
    return r;
}

// --- binomial radicands of degree >= 3: Chebyshev's theorem ---

// the reason of a proof; integrate_pieces knows it by its address
const char CHEBYSHEV_PROOF[] = "has no elementary antiderivative (Chebyshev: x^m·(a + b·x^n)^p is elementary "
                                      "only when p, (m + 1)/n or (m + 1)/n + p is an integer)";

// the reason of the proofs by a remainder without residues (algpart.c's first_kind_remains)
const char ELLIPTIC_PROOF[] = "has no elementary antiderivative (after Hermite reduction and the logarithms a differential "
                              "with no residues remains that is not exact, as in an elliptic integral)";

// the reason of the proofs by Mazur's bound (mazur.c's torsion_refutes)
const char MAZUR_PROOF[] = "has no elementary antiderivative (an elliptic integral of the third kind: the divisor of "
                           "its residues is not torsion, since a rational point of finite order has order at most 12)";

bool sqrt_is_proof(const char* why) { return why == CHEBYSHEV_PROOF || why == ELLIPTIC_PROOF || why == MAZUR_PROOF; }

// b·sqrt(U) = c·x^m·(a + b·x^n)^p for U = x^j·(a + b·x^n): m2 = 2m, p2 = 2p (odd), lo = a, hi = b
typedef struct {
    Rational lo, hi, c;
    int j, n, m2, p2;
} Binomial;

static void binomial_free(Binomial* B) { rat_clear(&B->lo); rat_clear(&B->hi); rat_clear(&B->c); }

static int term_count(const Polynomial* p) {
    int k = 0;
    for (const Term* t = p->head; t; t = t->next) k++;
    return k;
}

// *p divided by B as often as it goes (*p replaced); how often
static int strip_factor(Polynomial** p, const Polynomial* B) {
    for (int e = 0;; e++) {
        PolyDivResult d = poly_divmod(*p, B);
        bool exact = poly_is_zero(d.remainder);
        free_polynomial(d.remainder);
        if (!exact) { free_polynomial(d.quotient); return e; }
        free_polynomial(*p);
        *p = d.quotient;
    }
}

// U = x^j·B with B = a + b·x^n (U has two terms) and b = c·x^k·B^e (j/2 + k = m, e + 1/2 = p); false otherwise
static bool binomial_of(const Polynomial* U, const QFn* b, Binomial* out) {
    if (term_count(U) != 2) return false;
    const Term *hi = U->head, *lo = hi->next;
    Polynomial* B = create_polynomial();
    add_term(B, &hi->coeff, hi->exponent - lo->exponent);
    add_term(B, &lo->coeff, 0);
    Polynomial *num = poly_copy(b->num), *den = poly_copy(b->den);
    int e = strip_factor(&num, B) - strip_factor(&den, B);
    bool ok = term_count(num) == 1 && term_count(den) == 1;   // what is left: monomials
    if (ok) {
        rat_init_set(&out->lo, &lo->coeff); rat_init_set(&out->hi, &hi->coeff); rat_init(&out->c);
        rat_div(&out->c, &num->head->coeff, &den->head->coeff);
        out->j = lo->exponent;
        out->n = hi->exponent - lo->exponent;
        out->m2 = 2 * (num->head->exponent - den->head->exponent) + out->j;
        out->p2 = 2 * e + 1;
    }
    free_polynomial(B); free_polynomial(num); free_polynomial(den);
    return ok;
}

// x^k for any integer k
static QFn x_power(int k) {
    Rational one = rat_one_val();
    Polynomial *p = create_polynomial(), *q = create_polynomial();
    add_term(k >= 0 ? p : q, &one, abs(k));
    add_term(k >= 0 ? q : p, &one, 0);
    rat_clear(&one);
    return qfn_from(p, q);
}

// P^k for any integer k (P ≠ 0)
static QFn poly_ipow(const Polynomial* P, int k) {
    Rational one = rat_one_val();
    Polynomial* q = poly_pow(P, (unsigned)abs(k));
    QFn r = k >= 0 ? qfn_from(q, poly_constant(&one)) : qfn_from(poly_constant(&one), q);
    rat_clear(&one);
    return r;
}

// the substitution u = x^n (t² = a + b·u: alpha = a, beta = b, sign +1) or u = x^-n (t² = b + a·u: alpha = b,
// beta = a, sign -1), under which c·x^m·(a + b·x^n)^p·dx = sign·(c/n)·u^k·t^p2·du, du = 2t/beta·dt
typedef struct {
    const Rational *alpha, *beta;
    int k, sign;
} Subst;

// R(t) = sign·(2c/(n·beta))·((t² - alpha)/beta)^k·t^(p2 + 1)
static QFn binomial_integrand(const Binomial* B, const Subst* S) {
    Rational s, nb, ib, ab;
    rat_init(&s); rat_init(&nb); rat_init(&ib); rat_init(&ab);
    Rational n = rat_from_int(B->n * S->sign), one = rat_one_val();
    rat_mul(&nb, &n, S->beta);
    rat_div(&s, &B->c, &nb);
    rat_add(&s, &s, &s);                                      // 2c/(sign·n·beta)
    rat_div(&ib, &one, S->beta);
    rat_div(&ab, S->alpha, S->beta);
    rat_neg(&ab, &ab);
    Polynomial* u = create_polynomial();                      // (t² - alpha)/beta
    add_term(u, &ib, 2);
    add_term(u, &ab, 0);
    QFn uk = poly_ipow(u, S->k), tp = x_power(B->p2 + 1), cs = qfn_rat(&s), m = qfn_mul(&uk, &tp), R = qfn_mul(&m, &cs);
    qfn_free(&uk); qfn_free(&tp); qfn_free(&cs); qfn_free(&m);
    free_polynomial(u);
    rat_clear(&s); rat_clear(&nb); rat_clear(&ib); rat_clear(&ab); rat_clear(&n); rat_clear(&one);
    return R;
}

// the rational integrand R(t) and t = T(x, y)
typedef struct {
    const QFn* R;
    const SqFn* T;
} Substituted;

// R(T)·T' = b·y in Q(x)(y): then F(T) has derivative b·y whenever F' = R
static bool binomial_checks(const SqCtx* c, const Substituted* s, const QFn* b) {
    SqFn RT = qfn_at_sq(c, s->R, s->T), dT = sq_deriv(c, s->T), lhs = sq_mul(c, &RT, &dT), rhs = { qfn_zero(), qfn_copy(b) };
    bool ok = sq_equal(&lhs, &rhs);
    sq_free(&RT); sq_free(&dT); sq_free(&lhs); sq_free(&rhs);
    return ok;
}

// ∫ R(t) dt with t = T(x, y) substituted back; NULL with *why
static Expr* integrate_substituted(const SqCtx* c, const Substituted* s, const char** why) {
    Expr* r = qfn_expr(s->R);
    Expr* Ft = integrate(r, "x");
    Expr* F = NULL;
    if (!Ft) *why = integrate_error();
    else { F = back_sum(Ft, &(Back){ c, s->T }); free_expr(Ft); }
    free_expr(r);
    return F;
}

// ∫ b·y for a binomial radicand U = x^j·(a + b·x^n), b·y = c·x^m·(a + b·x^n)^p: t = y (u = x^n) when
// (m + 1)/n is an integer, t = y/x^((n + j)/2) (u = x^-n) when (m + 1)/n + p is, otherwise not elementary
// (Chebyshev; p is never an integer here); NULL with *why (CHEBYSHEV_PROOF for a proof)
static Expr* integrate_binomial(const SqCtx* c, const QFn* b, const char** why) {
    Binomial B;
    if (!binomial_of(c->U, b, &B)) {
        *why = "square roots of polynomials of degree 3 or more (elliptic integrals and beyond) are not supported, "
               "except x^m·(a + b·x^n)^p";
        return NULL;
    }
    int n2 = 2 * B.n, r1 = B.m2 + 2, r2 = r1 + B.n * B.p2;   // (m + 1)/n = r1/n2, (m + 1)/n + p = r2/n2
    bool first = B.j == 0 && r1 % n2 == 0;                     // j = 0: t² = a + b·x^n is U itself
    Expr* F = NULL;
    if (!first && r2 % n2) *why = CHEBYSHEV_PROOF;
    else {
        Subst S = first ? (Subst){ &B.lo, &B.hi, r1 / n2 - 1, 1 } : (Subst){ &B.hi, &B.lo, -r2 / n2 - 1, -1 };
        QFn R = binomial_integrand(&B, &S);
        SqFn T = { qfn_zero(), first ? qfn_const(1, 1) : x_power(-(B.n + B.j) / 2) };   // n + j is even here
        Substituted s = { &R, &T };
        if (!binomial_checks(c, &s, b)) *why = "internal check failed: the binomial substitution does not invert";
        else F = integrate_substituted(c, &s, why);
        qfn_free(&R); sq_free(&T);
    }
    binomial_free(&B);
    return F;
}

// --- the substitution u = x^n ---

static int gcd_int_small(int a, int b) { return b ? gcd_int_small(b, a % b) : a; }

// the gcd of p's exponents (0 for a constant)
static int exponent_gcd(const Polynomial* p) {
    int g = 0;
    for (const Term* t = p->head; t; t = t->next) g = gcd_int_small(t->exponent, g);
    return g;
}

// the residue mod n shared by all of p's exponents, -1 when they differ
static int exponent_residue(const Polynomial* p, int n) {
    int r = p->head->exponent % n;
    for (const Term* t = p->head; t; t = t->next) if (t->exponent % n != r) return -1;
    return r;
}

// Σ c_k·x^((k - r)/n) for p = Σ c_k·x^k, every k ≡ r (mod n)
static Polynomial* exponents_down(const Polynomial* p, int r, int n) {
    Polynomial* q = create_polynomial();
    for (const Term* t = p->head; t; t = t->next) add_term(q, &t->coeff, (t->exponent - r) / n);
    return q;
}

// x·b = C(x^n) for C ∈ Q(u): *C = C/n, false when x·b is not a function of x^n
static bool power_coefficient(const QFn* b, int n, QFn* C) {
    QFn x = x_power(1), xb = qfn_mul(b, &x);
    int r = exponent_residue(xb.num, n);
    bool ok = r >= 0 && exponent_residue(xb.den, n) == r;    // reduced: num and den share the power x^r
    if (ok) {
        QFn q = qfn_from(exponents_down(xb.num, r, n), exponents_down(xb.den, r, n)), k = qfn_const(1, n);
        *C = qfn_mul(&q, &k);
        qfn_free(&q); qfn_free(&k);
    }
    qfn_free(&x); qfn_free(&xb);
    return ok;
}

static Expr* integrate_one_root(const Polynomial* U, const QFn* b, const char** why);

// ∫ b·sqrt(U) for U = V(x^n), x·b = C(x^n), the largest such n > 1: (1/n)·∫ (C(u)/u)·sqrt(V(u)) du of
// lower degree, then u = x^n (exact: d/dx F(x^n) = n·x^(n-1)·F'(x^n)); elementary in u exactly when in x,
// so a proof carries over. NULL with *why unset when no n fits
static Expr* integrate_by_power(const SqCtx* c, const QFn* b, const char** why) {
    int g = exponent_gcd(c->U);
    QFn C;
    int n = g;
    while (n > 1 && (g % n || !power_coefficient(b, n, &C))) n--;
    if (n < 2) return NULL;
    Polynomial* V = exponents_down(c->U, 0, n);
    QFn iu = x_power(-1), B = qfn_mul(&C, &iu);
    Expr* Fu = integrate_one_root(V, &B, why);
    Expr* F = NULL;
    if (Fu) {
        SqFn T = { x_power(n), qfn_zero() };
        F = back_sum(Fu, &(Back){ c, &T });
        sq_free(&T); free_expr(Fu);
    }
    free_polynomial(V); qfn_free(&C); qfn_free(&iu); qfn_free(&B);
    return F;
}

// ∫ b·y as Q·y plus logarithms (trager.c), checked numerically; NULL with *why unchanged otherwise (ELLIPTIC_PROOF
// when the logs leave a differential of the first kind)
static Expr* with_logs(const Polynomial* U, const QFn* b, const char** why) {
    bool first_kind = false;
    Expr* F = algebraic_with_logs(U, b, &first_kind);
    if (first_kind && squarefree_root(U)) *why = ELLIPTIC_PROOF;   // the logs leave a differential of the first kind
    if (!F) return NULL;
    Expr* f = times_root(b, U);
    bool ok = sqrt_agree_points(F, f, NULL, 0) >= 3;
    free_expr(f);
    if (ok) { *why = NULL; return F; }
    free_expr(F);
    return NULL;
}

// the rest after Hermite reduction has no residues and is not exact, in x or, for a quartic with a rational root, in
// t = 1/(x - r), where the places at ∞ are finite
static bool rest_without_residues(const Polynomial* U, const QFn* b) {
    if (first_kind_remains(U, b)) return true;
    Cubic cubic;
    if (!squarefree_root(U) || !quartic_as_cubic(U, b, &cubic)) return false;
    bool rest = first_kind_remains(cubic.radicand, &cubic.cofactor);
    free_polynomial(cubic.radicand); qfn_free(&cubic.cofactor);
    return rest;
}

// ∫ b·sqrt(U) for one radicand (normalized): rationally parametrized or reduced for deg U <= 2,
// sqrt(m)·∫ b for a constant; deg U >= 3 through u = x^n when U and b allow it, else Chebyshev's
// substitutions for a binomial; NULL with *why
static Expr* integrate_one_root(const Polynomial* U, const QFn* b, const char** why) {
    int deg = polynomial_degree(U);
    SqCtx c = { poly_copy(U), NULL };
    *why = NULL;
    Expr* F = deg == 0 ? integrate_constant_root(&c, b, why)
            : deg <= 2 ? integrate_root_part(&c, b, why)
                       : integrate_by_power(&c, b, why);
    if (!F && !*why) F = integrate_binomial(&c, b, why);     // no n fits
    QFn Q;
    if (!F && deg >= 3 && !sqrt_is_proof(*why) && algebraic_antiderivative(U, b, &Q)) {
        F = times_root(&Q, U);                                 // ∫ b·y = Q·y exactly (algpart.c)
        *why = NULL;
        qfn_free(&Q);
    }
    if (!F && deg >= 3 && !sqrt_is_proof(*why)) F = with_logs(U, b, why);   // Trager's log part (trager.c)
    if (!F && deg >= 3 && !sqrt_is_proof(*why) && rest_without_residues(U, b)) *why = ELLIPTIC_PROOF;
    if (!F && deg >= 3 && !sqrt_is_proof(*why) && torsion_refutes(U, b)) *why = MAZUR_PROOF;   // mazur.c
    free_polynomial(c.U);
    return F;
}

// every sqrt(N) in F replaced by k·y, k ∈ Q(x) (F unchanged otherwise)
typedef struct {
    const Polynomial* N;
    const Expr* y;
    const QFn* k;
} Swap;

// e is sqrt(N); a constant N may come back as a constant node (sqrt(3) from ∫ x·sqrt(3), N = 3)
static bool is_root(const Expr* e, const Swap* w) {
    if (e->type != EXPR_SQRT) return false;
    const Expr* radicand = e->fn_arg;
    if (radicand->type == EXPR_POLY) return sqf_same_poly(radicand->poly, w->N);
    if (radicand->type != EXPR_CONST || polynomial_degree(w->N) > 0) return false;
    Rational constant;                                       // N's constant term (0 for the zero polynomial)
    rat_init(&constant);
    poly_coeff(&constant, w->N, 0);
    bool same = rat_eq(&constant, &radicand->constant);
    rat_clear(&constant);
    return same;
}

// a·y for a ∈ Q(x), a ≠ 0: (A·y)/D, a constant A folded in front
static Expr* qfn_times(const QFn* a, Expr* y) {
    Expr* n = polynomial_degree(a->num) > 0 ? create_mul(create_poly_expr(poly_copy(a->num)), y) : NULL;
    if (!n) {
        Rational c;
        rat_init(&c);
        poly_coeff(&c, a->num, 0);
        n = rat_is_one(&c) ? y : create_mul(create_const_rat(&c), y);
        rat_clear(&c);
    }
    return polynomial_degree(a->den) == 0 ? n : create_div(n, create_poly_expr(poly_copy(a->den)));
}

// a·sqrt(N) with a constant or polynomial a: (k·a)·y, so k folds into the coefficient
static Expr* swap_scaled(const Expr* a, const Swap* w) {
    QFn qa = a->type == EXPR_POLY ? qfn_poly(a->poly) : qfn_rat(&a->constant), ka = qfn_mul(&qa, w->k);
    Expr* e = qfn_times(&ka, expr_copy(w->y));
    qfn_free(&qa); qfn_free(&ka);
    return e;
}

static Expr* swap_root(const Expr* F, const Swap* w) {
    switch (F->type) {
        case EXPR_SQRT: return is_root(F, w) ? qfn_times(w->k, expr_copy(w->y)) : expr_copy(F);
        case EXPR_BINOP: {
            const Expr *l = F->binop.left, *r = F->binop.right;
            if (F->binop.op == OP_MUL && is_root(r, w) && (l->type == EXPR_CONST || l->type == EXPR_POLY)) return swap_scaled(l, w);
            return binop_of(F->binop.op, swap_root(l, w), swap_root(r, w));
        }
        case EXPR_NEG: return create_neg(swap_root(F->operand, w));
        case EXPR_LN: return create_ln(swap_root(F->ln_arg, w));
        case EXPR_ATAN: return create_atan(swap_root(F->fn_arg, w));
        case EXPR_ROOTSUM: {
            if (!F->rootsum.c) return expr_copy(F);
            int n = polynomial_degree(F->rootsum.q);
            Expr** c = malloc((size_t)n * sizeof(Expr*));
            for (int i = 0; i < n; i++) c[i] = F->rootsum.c[i] ? swap_root(F->rootsum.c[i], w) : NULL;
            return create_rootsum_terms(poly_copy(F->rootsum.q), c);
        }
        default: return expr_copy(F);
    }
}

// a root product W = (q·h)²·N: h² the square part of W's square-free decomposition, q² a constant
// square, N normalized (±m·w), so y_S = ±q·h·sqrt(N) and k = 1/(q·h)
typedef struct {
    Polynomial* N;
    QFn qh, k;
} RootSplit;

static RootSplit split_square(const Polynomial* W) {
    Rational one = rat_one_val(), q;
    rat_init(&q);
    Polynomial *h = poly_constant(&one), *rest = poly_copy(W);
    if (polynomial_degree(W) > 0) {
        SquareFreeDecomp d = square_free_decompose(W);
        free_polynomial(rest);
        rest = poly_constant(&one);
        for (int i = 0; i < d.count; i++) {                   // parts[i]^(i + 1): (i + 1)/2 of it to h
            Polynomial *hp = poly_pow(d.parts[i], (unsigned)(i + 1) / 2), *hn = poly_multiply(h, hp);
            Polynomial* rn = (i + 1) % 2 ? poly_multiply(rest, d.parts[i]) : poly_copy(rest);
            free_polynomial(h); free_polynomial(hp); free_polynomial(rest);
            h = hn; rest = rn;
        }
        free_square_free(&d);
        Polynomial *h2 = poly_multiply(h, h), *hr = poly_multiply(h2, rest), *r2;
        Rational c, lw, lr;                                    // the parts are monic: W's content back into rest
        rat_init(&c); rat_init(&lw); rat_init(&lr);
        poly_coeff(&lw, W, polynomial_degree(W)); poly_coeff(&lr, hr, polynomial_degree(hr));
        rat_div(&c, &lw, &lr);
        r2 = poly_scale(rest, &c);
        free_polynomial(rest); free_polynomial(h2); free_polynomial(hr);
        rest = r2;
        rat_clear(&c); rat_clear(&lw); rat_clear(&lr);
    }
    RootSplit R;
    R.N = sqf_normal_radicand(rest, &q);
    Polynomial* qh = poly_scale(h, &q);
    R.qh = qfn_poly(qh);
    R.k = qfn_inv(&R.qh);
    free_polynomial(qh); free_polynomial(h); free_polynomial(rest);
    rat_clear(&one); rat_clear(&q);
    return R;
}

// --- answers in canonical form ---

// e an element of Q(x)(y_1, ..., y_n) as written: no ln, atan, RootSum, exp/sin/cos or trig constant
static bool algebraic(const Expr* e) {
    switch (e->type) {
        case EXPR_CONST: case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: return true;
        case EXPR_SQRT: return algebraic(e->fn_arg);
        case EXPR_NEG: return algebraic(e->operand);
        case EXPR_BINOP: return algebraic(e->binop.left) && algebraic(e->binop.right);
        default: return false;
    }
}

// e (algebraic) in its canonical form over m's roots (more join a copy: sqrt(3) from an atan's
// coefficient) when that is no longer: rationalizing can grow an ln argument ((A - √3)/(A + √3)),
// and a copy of e then, or when e has no root or does not convert. Idempotent: the canonical form
// of a canonical form is itself.
static Expr* canonical(const SqfCtx* m, const Expr* e) {
    if (!expr_has_sqrt(e)) return expr_copy(e);
    SqfCtx c = sqf_ctx_copy(m);
    Sqf g;
    Expr* r = sqf_form(e, &c, &g) ? sqf_expr(&c, &g) : NULL;
    if (r) sqf_free(&g);
    sqf_ctx_free(&c);
    if (r) {
        char *a = expr_to_string(e), *b = expr_to_string(r);
        if (strlen(b) > strlen(a)) { free_expr(r); r = NULL; }
        free(a); free(b);
    }
    return r ? r : expr_copy(e);
}

// F with each maximal algebraic subtree (a coefficient, a summand, an ln or atan argument) in
// canonical form, so a second pass changes nothing: sqrt(3)·sqrt(x)/sqrt(3) -> sqrt(x) after the
// roots are put back
static Expr* tidy(const SqfCtx* m, const Expr* F) {
    if (algebraic(F)) return canonical(m, F);
    switch (F->type) {
        case EXPR_BINOP: return binop_of(F->binop.op, tidy(m, F->binop.left), tidy(m, F->binop.right));
        case EXPR_NEG: return create_neg(tidy(m, F->operand));
        case EXPR_LN: return create_ln(tidy(m, F->ln_arg));
        case EXPR_ATAN: return create_atan(tidy(m, F->fn_arg));
        case EXPR_ROOTSUM: {
            if (!F->rootsum.c) return expr_copy(F);
            int n = polynomial_degree(F->rootsum.q);
            Expr** c = malloc((size_t)n * sizeof(Expr*));
            for (int i = 0; i < n; i++) c[i] = F->rootsum.c[i] ? tidy(m, F->rootsum.c[i]) : NULL;
            return create_rootsum_terms(poly_copy(F->rootsum.q), c);
        }
        default: return expr_copy(F);
    }
}

// one piece of the integrand: the roots S of m
typedef struct {
    const SqfCtx* m;
    int S;
} Piece;

// ∫ b·y_S as ∫ (q·h·b)·sqrt(N) by one root (y_S = q·h·sqrt(N) up to sign), then sqrt(N) -> y_S/(q·h)
// in the answer: exact, since y_S/(q·h) squares to N; never the merged root, which differs in sign
// where the roots are imaginary (sqrt(x)·sqrt(x - 1) = -sqrt(x² - x) for x < 0); NULL with *why
static Expr* integrate_product(const Piece* p, const QFn* b, const char** why) {
    Polynomial* W = sqf_root_product(p->m, p->S);
    RootSplit R = split_square(W);
    QFn qb = qfn_mul(b, &R.qh);
    Expr* F = integrate_one_root(R.N, &qb, why);
    if (F && ((p->S & (p->S - 1)) || polynomial_degree(R.qh.num) > 0)) {   // two roots or more, or a square h²
        Expr* y = sqf_root_expr(p->m, p->S);
        Expr* G = swap_root(F, &(Swap){ R.N, y, &R.k });
        free_expr(F); free_expr(y);
        F = tidy(p->m, G);                                   // the swap leaves folds such as sqrt(3)/sqrt(3)
        free_expr(G);
    }
    qfn_free(&qb); qfn_free(&R.qh); qfn_free(&R.k);
    free_polynomial(W); free_polynomial(R.N);
    return F;
}

// every y_S with c_S ≠ 0 real at pt: the U_i in S have a positive product there (none is 0)
static bool real_at(const SqfCtx* m, const Sqf* g, const Rational* pt) {
    int sign[SQF_ROOTS];
    Rational v;
    rat_init(&v);
    for (int i = 0; i < m->n; i++) { poly_eval_rat(&v, m->U[i], pt); sign[i] = mpq_sgn(v.val); }
    rat_clear(&v);
    for (int S = 1; S < g->size; S++) {
        if (qfn_is_zero(&g->c[S])) continue;
        int s = 1;
        for (int i = 0; i < m->n; i++) if (S >> i & 1) s *= sign[i];
        if (s <= 0) return false;
    }
    return true;
}

// g real on some interval: some interval between the real roots of the U_i where every root
// product it uses is positive (sqrt(-9 - 4x^2) and sqrt(x - 2) + sqrt(1 - x) are real on none); off the
// line, an interval inside the domain (x = e^(g·t) > 0, or x = sin, cos in (-1, 1)), the line also cut at its ends
static bool real_somewhere(const SqfCtx* m, const Sqf* g) {
    Polynomial *P = sqf_root_product(m, (1 << m->n) - 1), *x = poly_x(), *x2 = poly_multiply(x, x), *e = poly_x();
    if (m->domain == SQF_UNIT) { Rational one = rat_one_val(); Polynomial* q = poly_constant(&one); free_polynomial(e); e = poly_subtract(x2, q); free_polynomial(q); rat_clear(&one); }
    Polynomial* W = m->domain == SQF_LINE ? poly_copy(P) : poly_multiply(P, e);
    SqfCuts C = sqf_cuts(W);
    Rational pt;
    rat_init(&pt);
    bool found = false;
    for (int k = 0; k <= C.L.count && !found; k++) {
        sqf_cut_point(&C, k, &pt);
        found = sqf_in_domain(m->domain, rat_to_double(&pt)) && real_at(m, g, &pt);   // pt is no domain end
    }
    free_polynomial(P); free_polynomial(x); free_polynomial(x2); free_polynomial(e);
    rat_clear(&pt);
    sqf_cuts_free(&C);
    free_polynomial(W);
    return found;
}

// e at x over C, square roots principal (sqrt(-2) = i·sqrt(2), as for f's own roots); ln|z| and
// atan(z) need z real (|Im z| tiny), RootSums are not evaluated: *ok false
static double complex eval_c(const Expr* e, double x, bool* ok);

// z taken as real when its imaginary part is rounding noise: cpow(-0.31, 2) has Im ≈ -1e-17, and a root of
// -0.45 - 1e-17·i lands on the other side of the cut (csqrt gives -i·sqrt(0.45), not the principal i·sqrt(0.45))
static double complex denoised(double complex z) {
    return fabs(cimag(z)) <= 1e-12 * cabs(z) ? creal(z) : z;
}

// the standard convention (Mathematica, SymPy, mpmath) when this is set: a real argument above 1, on the cut of asin,
// acos and atanh, taken from below (-0·i; C's +0·i takes it from above), and the printed formula read over C as
// written: ln|z| = ln of the modulus, atan(z) principal, for z off the real line. Integrands real only through the cuts
// are checked this way (arcsubst.c, sqrtparts.c); elsewhere ln and atan need a real argument.
static bool cut_from_below = false;

static double complex on_cut(double complex z) {
    z = denoised(z);
    if (cut_from_below && cimag(z) == 0 && creal(z) > 1) return CMPLX(creal(z), -0.0);
    return z;
}

static double complex eval_c_binop(const Expr* e, double x, bool* ok) {
    double complex l = eval_c(e->binop.left, x, ok), r = eval_c(e->binop.right, x, ok);
    switch (e->binop.op) {
        case OP_ADD: return l + r;
        case OP_SUB: return l - r;
        case OP_MUL: return l * r;
        case OP_DIV: if (r == 0) *ok = false; return l / r;
        default: return cpow(denoised(l), r);                 // principal powers, as for f's own roots
    }
}

// z as a real number, when it is one up to rounding
static double real_of(double complex z, bool* ok) {
    if (fabs(cimag(z)) > 1e-9 * (1 + cabs(z))) *ok = false;
    return creal(z);
}

static double complex eval_c(const Expr* e, double x, bool* ok) {
    switch (e->type) {
        case EXPR_SQRT: return csqrt(denoised(eval_c(e->fn_arg, x, ok)));
        case EXPR_BINOP: return eval_c_binop(e, x, ok);
        case EXPR_NEG: return -eval_c(e->operand, x, ok);
        case EXPR_LN: {
            if (cut_from_below) { double m = cabs(eval_c(e->ln_arg, x, ok)); if (m == 0) *ok = false; return log(m); }
            double v = fabs(real_of(eval_c(e->ln_arg, x, ok), ok));
            if (v == 0) *ok = false;
            return log(v);
        }
        case EXPR_ATAN: return cut_from_below ? catan(denoised(eval_c(e->fn_arg, x, ok))) : atan(real_of(eval_c(e->fn_arg, x, ok), ok));
        case EXPR_ASIN: return casin(on_cut(eval_c(e->fn_arg, x, ok)));        // principal branches over C
        case EXPR_ACOS: return cacos(on_cut(eval_c(e->fn_arg, x, ok)));
        case EXPR_ASINH: return casinh(denoised(eval_c(e->fn_arg, x, ok)));
        case EXPR_ACOSH: return cacosh(denoised(eval_c(e->fn_arg, x, ok)));
        case EXPR_ATANH: return catanh(on_cut(eval_c(e->fn_arg, x, ok)));
        case EXPR_EXP: return cexp(eval_c(e->fn_arg, x, ok));
        case EXPR_ROOTSUM: *ok = false; return 0;
        default: return expr_eval(e, x, ok);                 // constants, x, polynomials, rational functions
    }
}

// F' ≈ f at fixed points where f is real, its roots imaginary there too (sqrt(x)·sqrt(x + 1) at
// x < -1, where the merged root has the other sign); central differences with a loose tolerance
// (terms of F can cancel far below their size): a guard against a wrong sign or factor in putting
// the roots back, each piece having been checked on its own
// the points, the domain they must lie in, and the relative tolerance
typedef struct {
    const double* pts;
    int n;
    SqfDomain d;
    double rel;
    double cap;                                                 // points where |f| exceeds it are skipped
    double scale;                                               // the size of f the tolerance is relative to (1 by default)
} Agree;

static const double FIXED_POINTS[] = { -13.7, -5.3, -2.9, -1.63, -0.77, -0.31, 0.13, 0.42, 0.87, 1.37, 2.71, 6.1, 17.3 };

// F' at x0 by central differences with steps s and s/2 (Richardson: (4·d2 - d1)/3), and its spread |d1 - d2|
typedef struct {
    double complex d;
    double spread;
} Slope;

static Slope slope_at(const Expr* F, double x0, double s, bool* ok) {
    double complex d1 = (eval_c(F, x0 + s, ok) - eval_c(F, x0 - s, ok)) / (2 * s);
    double complex d2 = (eval_c(F, x0 + s / 2, ok) - eval_c(F, x0 - s / 2, ok)) / s;
    return (Slope){ (4 * d2 - d1) / 3, cabs(d1 - d2) };
}

// how many points agree, or -1 at a disagreement; the strict check (rel < 1e-4) shrinks the step next to a
// branch point or pole until two differences agree
static int agree_count(const Expr* F, const Expr* f, const Agree* a) {
    int checked = 0;
    for (int i = 0; i < a->n; i++) {
        if (!sqf_in_domain(a->d, a->pts[i])) continue;        // x > 0 for x = e^(g·t), |x| < 1 for sin, cos
        bool ok = true;
        double x0 = a->pts[i], v = real_of(eval_c(f, x0, &ok), &ok);
        double complex F0 = eval_c(F, x0, &ok);
        if (!ok || !isfinite(v) || !isfinite(cabs(F0)) || fabs(v) > a->cap) continue;
        bool strict = a->rel < 1e-4, found = false;
        double tol = 0;
        Slope sl = { 0, 0 };
        for (double s = 1e-4 * (1 + fabs(x0)); !found && s > 1e-9 * (1 + fabs(x0)); s /= 8) {
            bool ok2 = true;
            sl = slope_at(F, x0, s, &ok2);
            tol = a->rel * (a->scale + fabs(v)) + a->rel * 1e-7 * (a->scale + cabs(F0)) / s;   // 1e-4: gross errors only
            found = ok2 && isfinite(cabs(sl.d)) && sl.spread <= tol;
            if (!strict) break;
        }
        if (!found) continue;
        if (cabs(sl.d - v) > tol) return -1;
        checked++;
    }
    return checked;
}

// 1e-3 of the largest |f| at the points where it is real and finite (1 when there is none)
static double size_of(const Expr* f, const PointSet* points) {
    double largest = 0;
    for (int i = 0; i < points->n; i++) {
        bool ok = true;
        double complex v = eval_c(f, points->pts[i], &ok);
        if (ok && isfinite(cabs(v)) && cabs(v) <= points->cap && cabs(v) > largest) largest = cabs(v);
    }
    return largest > 0 ? 1e-3 * largest : 1;
}

int sqrt_agree_only(const Expr* F, const Expr* f, const PointSet* points) {
    bool saved = cut_from_below;
    cut_from_below = points->below;
    double scale = points->scale > 0 ? points->scale : size_of(f, points);
    int count = agree_count(F, f, &(Agree){ points->pts, points->n, SQF_LINE, points->rel, points->cap, scale });
    cut_from_below = saved;
    return count;
}

bool sqrt_real_at(const Expr* f, double x0) {
    bool ok = true;
    double complex v = eval_c(f, x0, &ok);
    return ok && isfinite(cabs(v)) && fabs(cimag(v)) <= 1e-9 * cabs(v);           // relative: tiny f is not real by size
}

static bool agrees_where_real(const Expr* F, const Expr* f, SqfDomain d) {
    return agree_count(F, f, &(Agree){ FIXED_POINTS, sizeof FIXED_POINTS / sizeof FIXED_POINTS[0], d, 1e-4, 1e6, 1 }) >= 0;
}

// c_S·y_S alone, as an expression
static Expr* piece_expr(const SqfCtx* m, const Sqf* g, int S) {
    Sqf h = { .size = g->size };
    for (int T = 0; T < g->size; T++) h.c[T] = T == S ? qfn_copy(&g->c[S]) : qfn_zero();
    Expr* e = sqf_expr(m, &h);
    sqf_free(&h);
    return e;
}

// ∫ c·y_S: with sign roots T in S, y_T = (y_T/P_T)·P_T, y_T/P_T = ±1 constant where no p_i vanishes, so
// ∫ c·y_S = (y_T/P_T)·∫ (c·P_T)·y_(S - T), the answer on each interval between roots of the p_i; NULL with *why
static Expr* integrate_signed(const Piece* p, const QFn* c, const char** why) {
    int T = p->S & sqf_sign_mask(p->m), R = p->S & ~T;
    Polynomial* PT = sqf_sign_product(p->m, T);
    QFn pt = qfn_poly(PT), cp = qfn_mul(c, &pt);
    Expr* P = R == 0 ? integrate_rational_part(&cp, why) : integrate_product(&(Piece){ p->m, R }, &cp, why);
    if (P && T) {
        Expr* G = create_mul(create_div(sqf_root_expr(p->m, T), create_poly_expr(poly_copy(PT))), P);
        P = tidy(p->m, G);                                    // sqrt(x^2) / x * (1/2x^2) -> 1/2x * sqrt(x^2)
        free_expr(G);
    }
    qfn_free(&pt); qfn_free(&cp);
    free_polynomial(PT);
    return P;
}

// why integrate_pieces failed, and the piece with no elementary integral when that is proved
typedef struct {
    const char* why;
    Expr* part;
} Failure;

// ∫ g = Σ_S ∫ c_S·y_S, the rational part first; NULL with *out. One piece proved not elementary proves
// it for g: the automorphisms y_i -> ±y_i carry an elementary ∫ g to elementary integrals of their
// images, whose signed average is ∫ c_S·y_S (Liouville's form survives both steps)
static Expr* integrate_pieces(const SqfCtx* m, const Sqf* g, Failure* out) {
    Expr* F = NULL;
    for (int S = 0; S < g->size && !out->part; S++) {
        if (qfn_is_zero(&g->c[S])) continue;
        const char* why = NULL;
        Expr* P = integrate_signed(&(Piece){ m, S }, &g->c[S], &why);
        if (P) { F = F ? create_add(F, P) : P; continue; }
        if (!why) why = "internal error: a piece failed without a reason";   // never dropped silently
        if (sqrt_is_proof(why)) out->part = piece_expr(m, g, S);   // a proof outranks an unsupported piece
        if (!out->why || out->part) out->why = why;
    }
    if (out->why) { free_expr(F); return NULL; }
    return F ? F : create_const(0);
}

RischResult integrate_algebraic(const Expr* f, const SqrtSetup* s) {
    SqfCtx m = s->trig ? sqf_trig_ctx(s->trig) : (SqfCtx){ .n = 0, .domain = s->domain };
    m.exact_quotients = s->exact_quotients;
    Sqf g;
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    if (!(s->trig ? sqf_form_dx(f, &m, &g) : sqf_form(f, &m, &g))) { r.reason = m.why; sqf_ctx_free(&m); return r; }
    Expr* fu = s->trig ? sqf_expr(&m, &g) : expr_copy(f);    // the integrand in x as converted, for the check
    Failure fail = { NULL, NULL };
    Expr* F = NULL;
    if (!real_somewhere(&m, &g)) fail.why = m.n > 1 ? "the square roots are real together on no interval" : "the square root is real on no interval (its radicand is never positive)";
    else if ((F = integrate_pieces(&m, &g, &fail)) && !agrees_where_real(F, fu, m.domain)) {
        fail.why = "internal check failed: the square-root integral does not differentiate back";
        free_expr(F);
        F = NULL;
    }
    if (F) { r.status = RISCH_OK; r.result = real_rootsums(F); free_expr(F); }   // RootSums over t⁴ + p·t² + q as ln/atan
    else if (fail.part) r = (RischResult){ RISCH_NONELEMENTARY, fail.part, fail.why };
    else r.reason = fail.why;
    free_expr(fu);
    sqf_free(&g);
    sqf_ctx_free(&m);
    return r;
}

// --- exp(k·x) through u = e^(g·x) ---

static long gcd_long(long a, long b) { return b ? gcd_long(b, a % b) : labs(a); }

// the gcd *g of the k in every exp(k·x) of e (k integers); false when x appears outside them, an exponent
// is not k·x, or e has ln, sin or cos
static bool exp_scan(const Expr* e, long* g) {
    long k;
    switch (e->type) {
        case EXPR_CONST: case EXPR_TRIG: return true;
        case EXPR_POLY: return polynomial_degree(e->poly) <= 0;
        case EXPR_EXP: if (!sqf_linear(e->fn_arg, &k)) return false; *g = gcd_long(*g, k); return true;
        case EXPR_NEG: return exp_scan(e->operand, g);
        case EXPR_SQRT: return exp_scan(e->fn_arg, g);
        case EXPR_BINOP: return exp_scan(e->binop.left, g) && exp_scan(e->binop.right, g);
        default: return false;                                 // x, rational functions, ln, sin, cos, ...
    }
}

// e with every exp(k·x) replaced by u^(k/g) (u written as x)
static Expr* to_u(const Expr* e, long g) {
    long k;
    switch (e->type) {
        case EXPR_EXP: sqf_linear(e->fn_arg, &k); { QFn p = x_power((int)(k / g)); Expr* r = qfn_expr(&p); qfn_free(&p); return r; }
        case EXPR_NEG: return create_neg(to_u(e->operand, g));
        case EXPR_SQRT: return create_sqrt(to_u(e->fn_arg, g));
        case EXPR_BINOP: return binop_of(e->binop.op, to_u(e->binop.left, g), to_u(e->binop.right, g));
        default: return expr_copy(e);                          // constants
    }
}

// Σ c_k·e^(k·g·x) for p = Σ c_k·u^k
static Expr* poly_in_exp(const Polynomial* p, long g) {
    Expr* sum = NULL;
    for (const Term* t = p->head; t; t = t->next) {
        Expr* c = create_const_rat(&t->coeff);
        if (t->exponent == 0) { sum = expr_append_sum(sum, c); continue; }
        Rational kg = rat_from_int(t->exponent * g);
        Polynomial* arg = create_polynomial();
        add_term(arg, &kg, 1);
        Expr* e = create_exp(create_poly_expr(arg));
        sum = expr_append_sum(sum, rat_is_one(&t->coeff) ? (free_expr(c), e) : create_mul(c, e));
        rat_clear(&kg);
    }
    return sum ? sum : create_const(0);
}

// ln|c·u^k| = k·g·x + ln|c| for u = e^(g·x), when arg is a monomial c·u^k; false otherwise
static bool monomial_log(const Expr* arg, long g, Expr** out) {
    Expr* c = canonicalize((Expr*)arg);
    bool ok = c && c->type == EXPR_POLY && c->poly->head && !c->poly->head->next;
    if (ok) {
        Rational kg = rat_from_int(c->poly->head->exponent * g), a;
        rat_init(&a);
        rat_abs(&a, &c->poly->head->coeff);
        Polynomial* lin = create_polynomial();
        add_term(lin, &kg, 1);
        *out = create_poly_expr(lin);
        if (!rat_is_one(&a)) *out = create_add(*out, create_ln(create_const_rat(&a)));
        rat_clear(&kg); rat_clear(&a);
    }
    free_expr(c);
    return ok;
}

static Expr* from_u_map(const Expr* c, const void* g);

// F(u) with u = e^(g·x), RootSum terms too; NULL when a part cannot be
static Expr* from_u(const Expr* F, long g) {
    Expr *l, *r;
    switch (F->type) {
        case EXPR_VAR: { Polynomial* x = poly_x(); Expr* e = poly_in_exp(x, g); free_polynomial(x); return e; }
        case EXPR_POLY: return poly_in_exp(F->poly, g);
        case EXPR_RATIONAL_FN: return create_div(poly_in_exp(F->ratfn.num, g), poly_in_exp(F->ratfn.den, g));
        case EXPR_NEG: return (l = from_u(F->operand, g)) ? create_neg(l) : NULL;
        case EXPR_SQRT: return (l = from_u(F->fn_arg, g)) ? create_sqrt(l) : NULL;
        case EXPR_LN: return monomial_log(F->ln_arg, g, &l) ? l : (l = from_u(F->ln_arg, g)) ? create_ln(l) : NULL;
        case EXPR_ATAN: return (l = from_u(F->fn_arg, g)) ? create_atan(l) : NULL;
        case EXPR_BINOP:
            if (!(l = from_u(F->binop.left, g))) return NULL;
            if (!(r = from_u(F->binop.right, g))) { free_expr(l); return NULL; }
            return binop_of(F->binop.op, l, r);
        case EXPR_ROOTSUM: return rootsum_map_terms(F, from_u_map, &g);
        default: return expr_copy(F);                          // constants
    }
}

static Expr* from_u_map(const Expr* c, const void* g) { return from_u(c, *(const long*)g); }

// ∫ f for f algebraic in e^(g·x): ∫ f(u)/(g·u) du over u > 0, then u = e^(g·x) (d/dx F(e^(g·x)) =
// g·e^(g·x)·F'(e^(g·x))); elementary in u exactly when in x, so a proof carries over (its part
// p(u) becomes p(e^(g·x))·g·e^(g·x))
static RischResult integrate_exp_root(const Expr* f, long g, bool exact_quotients) {
    Expr* fu = to_u(f, g);
    Polynomial* gu = create_polynomial();
    Rational gr = rat_from_int(g);
    add_term(gu, &gr, 1);
    Expr* dudx = poly_in_exp(gu, g);                       // g·e^(g·x)
    Expr* h = create_div(fu, create_poly_expr(gu));
    RischResult r = integrate_algebraic(h, &(SqrtSetup){ SQF_POSITIVE, NULL, exact_quotients }), out = { r.status, NULL, r.reason };
    if (r.status != RISCH_UNSUPPORTED) {
        Expr* back = from_u(r.result, g);
        if (back && r.status == RISCH_NONELEMENTARY) back = create_mul(back, expr_copy(dudx));
        if (!back) out = (RischResult){ RISCH_UNSUPPORTED, NULL, "internal error: the answer in u = e^x could not be substituted back" };
        else if (r.status == RISCH_OK && !sqrt_agrees(back, f)) {
            free_expr(back);
            out = (RischResult){ RISCH_UNSUPPORTED, NULL, "internal check failed: the square-root integral does not differentiate back" };
        } else out.result = back;
    }
    free_expr(r.result); free_expr(h); free_expr(dudx);
    rat_clear(&gr);
    return out;
}

bool sqrt_agrees(const Expr* F, const Expr* f) { return agrees_where_real(F, f, SQF_LINE); }
int sqrt_agree_points(const Expr* F, const Expr* f, const double* pts, int n) {
    int fixed = agree_count(F, f, &(Agree){ FIXED_POINTS, sizeof FIXED_POINTS / sizeof FIXED_POINTS[0], SQF_LINE, 1e-6, 1e6, 1 });
    int more = fixed < 0 ? -1 : agree_count(F, f, &(Agree){ pts, n, SQF_LINE, 1e-6, 1e6, 1 });
    return more < 0 ? -1 : fixed + more;
}

RischResult integrate_sqrt(const Expr* f) {
    if (expr_has_param(f)) return (RischResult){ RISCH_UNSUPPORTED, NULL, PARAMS_NOT_YET };
    RischResult inverse;
    if (integrate_inverse_substituted(f, &inverse)) return inverse;   // asin(L), ...: u = asin(L) (arcsubst.c)
    RischResult shifted;
    if (integrate_sqrt_shifted(f, &shifted)) return shifted;  // sin(c + d·x): u = c + d·x first
    if (expr_has_fracpow(f)) return integrate_fracpow(f);     // cube roots and beyond: fracpow.c
    RischResult r = integrate_sqrt_plain(f);
    if (r.status == RISCH_UNSUPPORTED && r.reason && strstr(r.reason, "another square root")) {
        RischResult n = integrate_fracpow(f);                 // sqrt(1 + sqrt(x)): t = sqrt(x) first
        if (n.status != RISCH_UNSUPPORTED) return n;
    }
    if (r.status != RISCH_UNSUPPORTED || !r.reason || !(strstr(r.reason, "together with") || strstr(r.reason, "different or non-linear"))) return r;
    RischResult s = integrate_sqrt_substituted(f);            // u = sqrt(a·x + b) or ln(x)
    if (s.status != RISCH_UNSUPPORTED) return s;
    RischResult p = integrate_sqrt_parts(f);                  // by parts: B·ln(H) or x^k·g (sqrtparts.c)
    return p.status != RISCH_UNSUPPORTED ? p : r;
}

// one attempt of integrate_sqrt_plain, roots of quotients split or exact (SqfCtx.exact_quotients)
static RischResult plain_attempt(const Expr* f, bool exact_quotients) {
    long g = 0;
    if (expr_has_exp(f) && exp_scan(f, &g) && g) return integrate_exp_root(f, g, exact_quotients);
    if (expr_has_trig(f) && !expr_has_exp(f)) return integrate_trig_root(f, exact_quotients);
    return integrate_algebraic(f, &(SqrtSetup){ SQF_LINE, NULL, exact_quotients });
}

// the split sqrt(P)/sqrt(Q) first (shorter answers); when its answer fails the check, sqrt(P·Q)/|Q|
RischResult integrate_sqrt_plain(const Expr* f) {
    RischResult split = plain_attempt(f, false);
    if (split.status != RISCH_UNSUPPORTED || !split.reason || !strstr(split.reason, "internal check failed")) return split;
    RischResult exact = plain_attempt(f, true);
    if (exact.status == RISCH_UNSUPPORTED) return split;
    return exact;
}

// --- values at a point, for definite integrals ---

bool sqrt_shape(const Expr* f, SqrtShape* s, const char** why) {
    SqCtx c;
    SqFn g;
    *s = (SqrtShape){ NULL, NULL, NULL, NULL, NULL };
    if (!form_of(f, &c, &g)) { *why = c.why; free_polynomial(c.U); return false; }
    *s = (SqrtShape){ c.U, poly_copy(g.a.num), poly_copy(g.a.den), poly_copy(g.b.num), poly_copy(g.b.den) };
    sq_free(&g);
    return true;
}

void sqrt_shape_free(SqrtShape* s) {
    free_polynomial(s->U); free_polynomial(s->num_a); free_polynomial(s->den_a);
    free_polynomial(s->num_b); free_polynomial(s->den_b);
    *s = (SqrtShape){ NULL, NULL, NULL, NULL, NULL };
}

// p = (x - x0)^k·q with q(x0) ≠ 0: returns q, sets *k (p ≠ 0)
static Polynomial* strip_root(const Polynomial* p, const Rational* x0, int* k) {
    Rational one = rat_one_val(), m;
    rat_init(&m);
    rat_neg(&m, x0);
    Polynomial *lin = create_polynomial(), *q = poly_copy(p);
    add_term(lin, &one, 1); add_term(lin, &m, 0);
    for (*k = 0;; (*k)++) {
        PolyDivResult d = poly_divmod(q, lin);
        bool divides = poly_is_zero(d.remainder);
        free_polynomial(d.remainder);
        if (!divides) { free_polynomial(d.quotient); break; }
        free_polynomial(q);
        q = d.quotient;
    }
    free_polynomial(lin);
    rat_clear(&one); rat_clear(&m);
    return q;
}

// y0 = sqrt(u0) for u0 >= 0 in Q(sqrt(m)): the context (U0 = m, or none) and y0 as an element
static SqFn root_constant(const Rational* u0, SqCtx* c0) {
    *c0 = (SqCtx){ NULL, NULL };
    if (rat_is_zero(u0)) return sq_zero();
    Expr* e = create_sqrt(create_const_rat(u0));
    SqFn y0;
    form_in(e, c0, &y0);                                // rational, or r·sqrt(m) with c0->U = m
    free_expr(e);
    return y0;
}

// the element A0 + B0·y0 of Q(sqrt(u0)) for polynomials A, B at x0
static SqFn at_point(const SqCtx* c0, const SqFn* y0, const Polynomial* A, const Polynomial* B, const Rational* x0) {
    Rational va, vb;
    rat_init(&va); rat_init(&vb);
    poly_eval_rat(&va, A, x0); poly_eval_rat(&vb, B, x0);
    SqFn a = sq_rat(qfn_rat(&va)), b = sq_rat(qfn_rat(&vb)), by = sq_mul(c0, &b, y0), r = sq_add(&a, &by, 1);
    sq_free(&a); sq_free(&b); sq_free(&by);
    rat_clear(&va); rat_clear(&vb);
    return r;
}

// g = (A + B·y)/D at x0: directly when D(x0) ≠ 0, else (A² - B²·U)/(D·(A - B·y)) with the factor
// (x - x0)^k of D cancelled from A² - B²·U; false when g is infinite at x0
static bool field_value(const SqCtx* c, const SqFn* g, const Rational* x0, Expr** out) {
    Polynomial* D = poly_lcm(g->a.den, g->b.den);
    QFn d = qfn_poly(D), Aq = qfn_mul(&g->a, &d), Bq = qfn_mul(&g->b, &d);
    Rational u0, dv;
    rat_init(&u0); rat_init(&dv);
    if (c->U) poly_eval_rat(&u0, c->U, x0);
    SqCtx c0;
    SqFn y0 = root_constant(&u0, &c0);
    poly_eval_rat(&dv, D, x0);
    bool ok = true;
    SqFn v;
    if (!rat_is_zero(&dv)) {                                  // (A0 + B0·y0)/D0
        SqFn n = at_point(&c0, &y0, Aq.num, Bq.num, x0), id = sq_rat(qfn_rat(&dv)), inv = sq_inv(&c0, &id);
        v = sq_mul(&c0, &n, &inv);
        sq_free(&n); sq_free(&id); sq_free(&inv);
    } else {
        Polynomial *A2 = poly_multiply(Aq.num, Aq.num), *B2 = poly_multiply(Bq.num, Bq.num);
        Polynomial *B2U = c->U ? poly_multiply(B2, c->U) : create_polynomial(), *N = poly_subtract(A2, B2U);
        int kd = 0, kn = 0;
        Polynomial *D1 = strip_root(D, x0, &kd), *N1 = poly_is_zero(N) ? poly_copy(N) : strip_root(N, x0, &kn);
        ok = !poly_is_zero(N) && kn >= kd;
        if (ok) {                                             // N1·(x - x0)^(kn - kd) / (D1·(A - B·y)) at x0
            Rational nv, d1;
            rat_init(&nv); rat_init(&d1);
            poly_eval_rat(&nv, N1, x0);
            if (kn > kd) mpq_set_ui(nv.val, 0, 1);
            poly_eval_rat(&d1, D1, x0);
            Rational m1 = rat_from_int(-1);
            Polynomial* nB = poly_scale(Bq.num, &m1);
            SqFn conj = at_point(&c0, &y0, Aq.num, nB, x0), dd = sq_rat(qfn_rat(&d1)), den = sq_mul(&c0, &dd, &conj);
            ok = !sq_is_zero(&den);
            if (ok) {
                SqFn inv = sq_inv(&c0, &den), nn = sq_rat(qfn_rat(&nv));
                v = sq_mul(&c0, &nn, &inv);
                sq_free(&inv); sq_free(&nn);
            }
            sq_free(&conj); sq_free(&dd); sq_free(&den);
            free_polynomial(nB);
            rat_clear(&nv); rat_clear(&d1); rat_clear(&m1);
        }
        free_polynomial(A2); free_polynomial(B2); free_polynomial(B2U); free_polynomial(N); free_polynomial(D1); free_polynomial(N1);
    }
    if (ok) { *out = c0.U ? sq_expr(&v, c0.U) : qfn_expr(&v.a); sq_free(&v); }
    sq_free(&y0);
    free_polynomial(c0.U); free_polynomial(D);
    qfn_free(&d); qfn_free(&Aq); qfn_free(&Bq);
    rat_clear(&u0); rat_clear(&dv);
    return ok;
}

Expr* sqrt_value_at(const Expr* g, const Polynomial* U, const Rational* x0) {
    SqCtx c = { U ? poly_copy(U) : NULL, NULL };
    SqFn f;
    Expr* out = NULL;
    if (form_in(g, &c, &f)) {
        if (!field_value(&c, &f, x0, &out)) out = NULL;
        sq_free(&f);
    }
    free_polynomial(c.U);
    return out;
}

