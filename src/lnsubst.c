// u = ln(L), L = a·x + b, when every ln in f is ln(L) and sin, cos and exp see x only through ln(L) (`sin(ln(x))`,
// `cos(ln(6 + 3x))`, `1/(x*(1 + sin(ln(x))))`): x = (e^u - b)/a, dx = (e^u/a)·du, so f dx is an exp/sin/cos
// integrand in u for the Risch and exponential-sum integrators. The answer goes back with e^(k·u) = L^k and
// u = ln(L) (L > 0), and is checked numerically where f is real.
#include "risch.h"
#include "algsqrt.h"
#include <stdlib.h>

// the substitution: L and x as a function of u (the variable of the new integrand)
typedef struct {
    Polynomial* L;
    Expr* X;                                                    // (exp(u) - b)/a
    bool ok;
} LnSub;

// e is ln(L) (its argument equal to L)
static bool is_log_L(const Expr* e, const LnSub* s) {
    if (e->type != EXPR_LN) return false;
    Expr* c = canonicalize(e->ln_arg);
    bool same = c && c->type == EXPR_POLY && sqf_same_poly(c->poly, s->L);
    if (c) free_expr(c);
    return same;
}

// the first ln's argument when it is linear
static Polynomial* first_linear_log(const Expr* e) {
    if (e->type == EXPR_LN) {
        Expr* c = canonicalize(e->ln_arg);
        Polynomial* L = c && c->type == EXPR_POLY && polynomial_degree(c->poly) == 1 ? poly_copy(c->poly) : NULL;
        if (c) free_expr(c);
        return L;
    }
    switch (e->type) {
        case EXPR_NEG: return first_linear_log(e->operand);
        case EXPR_ATAN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_SQRT: return first_linear_log(e->fn_arg);
        case EXPR_BINOP: { Polynomial* L = first_linear_log(e->binop.left); return L ? L : first_linear_log(e->binop.right); }
        default: return NULL;
    }
}

static Expr* to_u(const Expr* e, LnSub* s, bool inside);

// sin, cos or exp of an argument that sees x only through ln(L)
static Expr* to_u_function(const Expr* e, LnSub* s) {
    Expr* a = to_u(e->fn_arg, s, true);
    switch (e->type) {
        case EXPR_SIN: return create_sin(a);
        case EXPR_COS: return create_cos(a);
        default: return create_exp(a);
    }
}

// f in u: ln(L) -> u, x -> X(u) (not inside sin, cos or exp: there x may appear only in ln(L)); s->ok false otherwise
static Expr* to_u(const Expr* e, LnSub* s, bool inside) {
    if (is_log_L(e, s)) return create_var("x");
    switch (e->type) {
        case EXPR_CONST: return expr_copy(e);
        case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN:
            if (inside && !(e->type == EXPR_POLY && polynomial_degree(e->poly) <= 0)) s->ok = false;
            return expr_subst_x(e, s->X);
        case EXPR_SIN: case EXPR_COS: case EXPR_EXP: return to_u_function(e, s);
        case EXPR_SQRT: return create_sqrt(to_u(e->fn_arg, s, inside));
        case EXPR_NEG: return create_neg(to_u(e->operand, s, inside));
        case EXPR_BINOP: {
            Expr *l = to_u(e->binop.left, s, inside), *r = to_u(e->binop.right, s, inside);
            Expr* (*make[])(Expr*, Expr*) = { [OP_ADD] = create_add, [OP_SUB] = create_sub, [OP_MUL] = create_mul,
                                               [OP_DIV] = create_div, [OP_POW] = create_pow };
            return make[e->binop.op](l, r);
        }
        default: s->ok = false; return create_const(0);         // another ln, atan, RootSum: not this substitution
    }
}

// --- e^(p(u)) factors of a product merged into one (x·(1/x) leaves e^u/e^u, which the integrators do not cancel) ---

enum { MAX_FACTORS = 32 };

// a product's factors split into numerator and denominator, its exp factors summed into one exponent
typedef struct {
    const Expr* num[MAX_FACTORS];
    const Expr* den[MAX_FACTORS];
    int nn, nd;
    Polynomial* expo;
    bool ok;
} Factors;

// e's factors into F (in the denominator when den)
static void collect(const Expr* e, Factors* F, bool den) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) {
        collect(e->binop.left, F, den);
        collect(e->binop.right, F, e->binop.op == OP_DIV ? !den : den);
        return;
    }
    Expr* a = e->type == EXPR_EXP ? canonicalize(e->fn_arg) : NULL;
    if (a && a->type == EXPR_POLY) {
        Polynomial* t = den ? poly_subtract(F->expo, a->poly) : poly_add(F->expo, a->poly);
        free_polynomial(F->expo);
        F->expo = t;
    } else if (den ? F->nd < MAX_FACTORS : F->nn < MAX_FACTORS) {
        if (den) F->den[F->nd++] = e; else F->num[F->nn++] = e;
    } else F->ok = false;
    if (a) free_expr(a);
}

// the product of the factors (1 when none)
static Expr* product_of(const Expr* const* f, int n) {
    Expr* p = n ? expr_copy(f[0]) : create_const(1);
    for (int i = 1; i < n; i++) p = create_mul(p, expr_copy(f[i]));
    return p;
}

// e with the exp factors of its top product merged into one; a copy when it is no product
static Expr* merge_exps(const Expr* e) {
    Factors F = { .expo = create_polynomial(), .ok = true };
    collect(e, &F, false);
    Expr* r = NULL;
    if (F.ok) {
        Expr* n = product_of(F.num, F.nn);
        if (!poly_is_zero(F.expo)) n = create_mul(n, create_exp(create_poly_expr(poly_copy(F.expo))));
        r = F.nd ? create_div(n, product_of(F.den, F.nd)) : n;
    }
    free_polynomial(F.expo);
    return r ? r : expr_copy(e);
}

// --- back to x ---

// e^(k·u) as L^k (k an integer); s->ok false for any other exp
static Expr* exp_back(const Expr* e, LnSub* s) {
    Expr* c = canonicalize(e->fn_arg);
    Rational k, k0;
    rat_init(&k); rat_init(&k0);
    bool lin = c && c->type == EXPR_POLY && polynomial_degree(c->poly) == 1;
    if (lin) { poly_coeff(&k, c->poly, 1); poly_coeff(&k0, c->poly, 0); }
    bool ok = lin && rat_is_zero(&k0) && mpz_cmp_ui(mpq_denref(k.val), 1) == 0;
    Expr* out = NULL;
    bool neg = ok && rat_is_negative(&k);
    if (neg) rat_neg(&k, &k);                                   // L^-k as 1/L^k
    if (!ok) { s->ok = false; out = create_const(0); }
    else {
        out = rat_is_one(&k) ? create_poly_expr(poly_copy(s->L)) : create_pow(create_poly_expr(poly_copy(s->L)), create_const_rat(&k));
        if (neg) out = create_div(create_const(1), out);
    }
    if (c) free_expr(c);
    rat_clear(&k); rat_clear(&k0);
    return out;
}

// F in u written in x: e^(k·u) = L^k, u = ln(L)
static Expr* to_x(const Expr* e, LnSub* s) {
    switch (e->type) {
        case EXPR_CONST: case EXPR_TRIG: return expr_copy(e);
        case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: {
            Expr* lnL = create_ln(create_poly_expr(poly_copy(s->L)));
            Expr* r = expr_subst_x(e, lnL);
            free_expr(lnL);
            return r;
        }
        case EXPR_EXP: return exp_back(e, s);
        case EXPR_SIN: return create_sin(to_x(e->fn_arg, s));
        case EXPR_COS: return create_cos(to_x(e->fn_arg, s));
        case EXPR_ATAN: return create_atan(to_x(e->fn_arg, s));
        case EXPR_SQRT: return create_sqrt(to_x(e->fn_arg, s));
        case EXPR_LN: return create_ln(to_x(e->ln_arg, s));
        case EXPR_NEG: return create_neg(to_x(e->operand, s));
        case EXPR_BINOP: {
            Expr *l = to_x(e->binop.left, s), *r = to_x(e->binop.right, s);
            Expr* (*make[])(Expr*, Expr*) = { [OP_ADD] = create_add, [OP_SUB] = create_sub, [OP_MUL] = create_mul,
                                               [OP_DIV] = create_div, [OP_POW] = create_pow };
            return make[e->binop.op](l, r);
        }
        default: s->ok = false; return create_const(0);         // a RootSum: not written back here
    }
}

// X(u) = (exp(u) - b)/a and dx/du = exp(u)/a for L = a·x + b
static Expr* x_of_u(const Polynomial* L, bool derivative) {
    Rational a, b;
    rat_init(&a); rat_init(&b);
    poly_coeff(&a, L, 1); poly_coeff(&b, L, 0);
    Expr* e = create_exp(create_var("x"));
    if (!derivative && !rat_is_zero(&b)) e = create_sub(e, create_const_rat(&b));
    Expr* r = rat_is_one(&a) ? e : create_div(e, create_const_rat(&a));
    rat_clear(&a); rat_clear(&b);
    return r;
}

RischResult integrate_ln_substituted(const Expr* f) {
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    LnSub s = { first_linear_log(f), NULL, true };
    if (!s.L) return r;
    s.X = x_of_u(s.L, false);
    Expr* g = to_u(f, &s, false);
    if (s.ok && !expr_has_ln(g)) {
        Expr* prod = create_mul(g, x_of_u(s.L, true)), *gu = merge_exps(prod);
        free_expr(prod);
        g = NULL;
        RischResult R = integrate_exp(gu);
        free_expr(gu);
        if (R.status == RISCH_OK) {
            Expr* F = to_x(R.result, &s);
            if (s.ok && sqrt_agree_points(F, f, NULL, 0) >= 3) r = (RischResult){ RISCH_OK, F, NULL };
            else free_expr(F);
        }
        if (R.result) free_expr(R.result);
    }
    if (g) free_expr(g);
    free_expr(s.X); free_polynomial(s.L);
    return r;
}
