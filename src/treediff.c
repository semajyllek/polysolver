// d/dx of an expression tree as written, special functions included (treediff.h): the oracle for answers in erf,
// Ei, Si, Ci, li and the Fresnel integrals, whose derivatives are elementary (erf(u)' = 2/√π·exp(−u²)·u', Ei(u)' =
// exp(u)/u·u', Si(u)' = sin(u)/u·u', fresnels(u)' = sin(π·u²/2)·u', ...). No simplification: the result is for
// evaluating.
#include "treediff.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>

static Expr* chain(Expr* outer, const Expr* u);

// d/dx of a leaf in x and parameters, through its fraction; NULL when it is not one
static Expr* leaf_derivative(const Expr* e) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e, &p, &why)) return NULL;
    PFrac d = pq_derivative(&p, 'x');
    pq_free(&p);
    if (pq_has_params(&d)) return param_expr(d);
    Expr* out = create_rational_fn(mv_to_poly(&d.num), mv_to_poly(&d.den));   // evaluable by expr_eval
    pq_free(&d);
    return out;
}

static Expr* sum_derivative(const Expr* e) {
    Expr* l = tree_derivative(e->binop.left), *r = l ? tree_derivative(e->binop.right) : NULL;
    if (!r) { if (l) free_expr(l); return NULL; }
    return create_binop_expr(e->binop.op, l, r);
}

// whether e depends on x
static bool depends(const Expr* e) {
    switch (e->type) {
        case EXPR_CONST: case EXPR_TRIG: case EXPR_PARAM: return false;
        case EXPR_VAR: return true;
        case EXPR_POLY: return polynomial_degree(e->poly) > 0;
        case EXPR_RATIONAL_FN: return polynomial_degree(e->ratfn.num) > 0 || polynomial_degree(e->ratfn.den) > 0;
        case EXPR_PFRAC: return pq_has_x(e->pfrac);
        case EXPR_BINOP: return depends(e->binop.left) || depends(e->binop.right);
        case EXPR_NEG: return depends(e->operand);
        case EXPR_LN: return depends(e->ln_arg);
        case EXPR_ROOTSUM: return true;
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI:
            return depends(e->elliptic.phi) || depends(e->elliptic.m) || (e->elliptic.n && depends(e->elliptic.n));
        default: return depends(e->fn_arg);
    }
}

// (l·r)' and (l/r)', factors free of x not differentiated (0·erfi(x) would not evaluate)
static Expr* product_rule(const Expr* e) {
    const Expr *l = e->binop.left, *r = e->binop.right;
    if (!depends(r)) {                                  // (l·c)' = l'·c, (l/c)' = l'/c
        Expr* dl = tree_derivative(l);
        return dl ? create_binop_expr(e->binop.op, dl, expr_copy(r)) : NULL;
    }
    if (!depends(l) && e->binop.op == OP_MUL) { Expr* dr = tree_derivative(r); return dr ? create_mul(expr_copy(l), dr) : NULL; }
    Expr* dl = tree_derivative(l), *dr = dl ? tree_derivative(r) : NULL;
    if (!dr) { if (dl) free_expr(dl); return NULL; }
    Expr* a = create_mul(dl, expr_copy(r)), *b = create_mul(expr_copy(l), dr);
    if (e->binop.op == OP_MUL) return create_add(a, b);
    return create_div(create_sub(a, b), create_pow(expr_copy(r), create_const(2)));
}

// (b^v)': v·b^(v−1)·b' for v free of x, else b^v·(v'·ln b + v·b'/b)
static Expr* power_rule(const Expr* e) {
    const Expr *b = e->binop.left, *v = e->binop.right;
    if (!depends(v)) {                                  // v·b^(v−1)·b'
        Expr* db = tree_derivative(b);
        return db ? create_mul(create_mul(expr_copy(v), create_pow(expr_copy(b), create_sub(expr_copy(v), create_const(1)))), db) : NULL;
    }
    Expr* db = tree_derivative(b), *dv = db ? tree_derivative(v) : NULL;
    if (!dv) { if (db) free_expr(db); return NULL; }
    Expr* lower = create_pow(expr_copy(b), create_sub(expr_copy(v), create_const(1)));
    Expr* constant_part = create_mul(create_mul(expr_copy(v), lower), db);
    Expr* exponent_part = create_mul(create_mul(expr_copy(e), create_ln(expr_copy(b))), dv);
    return create_add(constant_part, exponent_part);
}

static Expr* pi_half_square(const Expr* u) { return create_div(create_mul(create_pi(), create_pow(expr_copy(u), create_const(2))), create_const(2)); }

// f'(u) for a one-argument function f, as an expression in u
static Expr* outer_derivative(ExprType type, const Expr* u) {
    Expr* two_over_root_pi = create_div(create_const(2), create_sqrt(create_pi()));
    Expr* square = create_pow(expr_copy(u), create_const(2));
    Expr* out = NULL;
    switch (type) {
        case EXPR_EXP: out = create_exp(expr_copy(u)); break;
        case EXPR_SIN: out = create_cos(expr_copy(u)); break;
        case EXPR_COS: out = create_neg(create_sin(expr_copy(u))); break;
        case EXPR_SQRT: out = create_div(create_const(1), create_mul(create_const(2), create_sqrt(expr_copy(u)))); break;
        case EXPR_ATAN: out = create_div(create_const(1), create_add(create_const(1), expr_copy(square))); break;
        case EXPR_ASIN: out = create_div(create_const(1), create_sqrt(create_sub(create_const(1), expr_copy(square)))); break;
        case EXPR_ACOS: out = create_neg(create_div(create_const(1), create_sqrt(create_sub(create_const(1), expr_copy(square))))); break;
        case EXPR_ASINH: out = create_div(create_const(1), create_sqrt(create_add(expr_copy(square), create_const(1)))); break;
        case EXPR_ACOSH: out = create_div(create_const(1), create_sqrt(create_sub(expr_copy(square), create_const(1)))); break;
        case EXPR_ATANH: out = create_div(create_const(1), create_sub(create_const(1), expr_copy(square))); break;
        case EXPR_ERF: out = create_mul(expr_copy(two_over_root_pi), create_exp(create_neg(expr_copy(square)))); break;
        case EXPR_ERFI: out = create_mul(expr_copy(two_over_root_pi), create_exp(expr_copy(square))); break;
        case EXPR_EI: out = create_div(create_exp(expr_copy(u)), expr_copy(u)); break;
        case EXPR_LI: out = create_div(create_const(1), create_ln(expr_copy(u))); break;
        case EXPR_SI: out = create_div(create_sin(expr_copy(u)), expr_copy(u)); break;
        case EXPR_CI: out = create_div(create_cos(expr_copy(u)), expr_copy(u)); break;
        case EXPR_FRESNEL_S: out = create_sin(pi_half_square(u)); break;
        case EXPR_FRESNEL_C: out = create_cos(pi_half_square(u)); break;
        default: break;
    }
    free_expr(two_over_root_pi); free_expr(square);
    return out;
}

// f'(u)·u' (outer taken); NULL when either is unknown
static Expr* chain(Expr* outer, const Expr* u) {
    Expr* du = outer ? tree_derivative(u) : NULL;
    if (!du) { if (outer) free_expr(outer); return NULL; }
    return create_mul(outer, du);
}

// F(φ|m)' = φ'/√(1 − m·sin²φ), E(φ|m)' = φ'·√(1 − m·sin²φ), Π(n; φ|m)' = φ'/((1 − n·sin²φ)·√(1 − m·sin²φ)), for m
// and n free of x
static Expr* elliptic_derivative(const Expr* e) {
    if (depends(e->elliptic.m) || (e->elliptic.n && depends(e->elliptic.n))) return NULL;
    Expr* s2 = create_pow(create_sin(expr_copy(e->elliptic.phi)), create_const(2));
    Expr* delta = create_sqrt(create_sub(create_const(1), create_mul(expr_copy(e->elliptic.m), expr_copy(s2))));
    Expr* outer = e->type == EXPR_ELLIPTIC_E ? delta : create_div(create_const(1), delta);
    if (e->type == EXPR_ELLIPTIC_PI) outer = create_div(outer, create_sub(create_const(1), create_mul(expr_copy(e->elliptic.n), expr_copy(s2))));
    free_expr(s2);
    return chain(outer, e->elliptic.phi);
}

Expr* tree_derivative(const Expr* e) {
    if (!depends(e)) return create_const(0);
    switch (e->type) {
        case EXPR_CONST: case EXPR_TRIG: case EXPR_PARAM: return create_const(0);
        case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: case EXPR_PFRAC: return leaf_derivative(e);
        case EXPR_NEG: { Expr* d = tree_derivative(e->operand); return d ? create_neg(d) : NULL; }
        case EXPR_LN: return chain(create_div(create_const(1), expr_copy(e->ln_arg)), e->ln_arg);
        case EXPR_BINOP:
            if (e->binop.op == OP_ADD || e->binop.op == OP_SUB) return sum_derivative(e);
            return e->binop.op == OP_POW ? power_rule(e) : product_rule(e);
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI: return elliptic_derivative(e);
        default: return chain(outer_derivative(e->type, e->fn_arg), e->fn_arg);
    }
}
