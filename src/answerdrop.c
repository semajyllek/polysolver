// Integrator conditions the shorter answers no longer need. integrate_params states p ≠ 0 where its answer divides by
// p; a rewritten answer may not (Δ cancelled, a product of the integrand's factors). A condition goes when every case's
// answer stays continuous where p = 0: no denominator, log argument or negative power there shares a factor with p, and
// no case's sign key does (the cases would not cover p = 0). F' = f holds for p ≠ 0 nearby and F is continuous in p, so
// F(x, p) − F(x0, p) = ∫ f converges to the same at p = 0: F is an antiderivative there too. The special value at p = 0
// stays (still true; its own cases may cover points the others do not). Shapes it cannot read (other functions,
// symbolic exponents) count as discontinuous.
#include "answersimp.h"   // answer_conditions_dropped
#include "paramexpr.h"
#include "paramint.h"
#include <stdlib.h>

// whether q and p share a factor
static bool shares(const MPoly* q, const MPoly* p) {
    if (mv_is_const(q)) return false;
    MPoly g = mv_gcd(q, p);
    bool common = !mv_is_const(&g);
    mv_free(&g);
    return common;
}

// e as a fraction when it has no root or function
static bool fraction_of(const Expr* e, PFrac* out) {
    const char* why = NULL;
    return !param_has_root(e) && param_to_pfrac(e, out, &why);
}

// whether e may vanish identically where p = 0: a fraction whose numerator shares a factor with p, a product, quotient,
// power or root with such a factor; unknown shapes may
static bool may_vanish(const Expr* e, const MPoly* p) {
    PFrac r;
    if (fraction_of(e, &r)) { bool v = shares(&r.num, p); pq_free(&r); return v; }
    switch (e->type) {
        case EXPR_NEG: return may_vanish(e->operand, p);
        case EXPR_SQRT: return may_vanish(e->fn_arg, p);
        case EXPR_EXP: return false;
        case EXPR_BINOP:
            if (e->binop.op == OP_MUL) return may_vanish(e->binop.left, p) || may_vanish(e->binop.right, p);
            if (e->binop.op == OP_DIV || e->binop.op == OP_POW) return may_vanish(e->binop.left, p);
            return true;
        default: return true;
    }
}

static bool continuous(const Expr* e, const MPoly* p);

// a binary node: a divisor or a negative power's base must not vanish, the exponent must be a number
static bool continuous_binop(const Expr* e, const MPoly* p) {
    const Expr* l = e->binop.left, *r = e->binop.right;
    if (e->binop.op == OP_DIV && may_vanish(r, p)) return false;
    if (e->binop.op == OP_POW) {
        if (r->type != EXPR_CONST) return false;
        if (rat_is_negative(&r->constant) && may_vanish(l, p)) return false;
        return continuous(l, p);
    }
    return continuous(l, p) && continuous(r, p);
}

// whether e stays continuous where p = 0 (generic x and other letters)
static bool continuous(const Expr* e, const MPoly* p) {
    switch (e->type) {
        case EXPR_CONST: case EXPR_VAR: case EXPR_PARAM: case EXPR_POLY: return true;
        case EXPR_PFRAC: return !shares(&e->pfrac->den, p);
        case EXPR_RATIONAL_FN: return true;                  // no parameter in it
        case EXPR_NEG: return continuous(e->operand, p);
        case EXPR_BINOP: return continuous_binop(e, p);
        case EXPR_LN: return !may_vanish(e->ln_arg, p) && continuous(e->ln_arg, p);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: return continuous(e->fn_arg, p);
        default: return false;
    }
}

// whether p ≠ 0 can go: every case's answer continuous where p = 0, no case's sign key sharing a factor with p
static bool unneeded(const ParamIntegral* r, const MPoly* p) {
    if (mv_is_const(p) || r->n_cases == 0) return false;
    for (int i = 0; i < r->n_cases; i++) {
        const ParamCase* k = &r->cases[i];
        for (int j = 0; j < k->n_signs; j++) if (shares(&k->signs[j].poly, p)) return false;
        if (!continuous(k->answer, p)) return false;
    }
    return true;
}

void answer_conditions_dropped(ParamIntegral* r) {
    int kept = 0;
    for (int i = 0; i < r->n_nonzero; i++) {
        if (unneeded(r, &r->nonzero[i])) mv_free(&r->nonzero[i]);
        else r->nonzero[kept++] = r->nonzero[i];
    }
    r->n_nonzero = kept;
}
