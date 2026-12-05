// ∫ f dx by parts when f = A + B·F(g) for one inverse function F with A and B algebraic (square roots and fractional
// powers allowed) and g in K(x), after the rational split and u = F(L) refuse:
//   ∫ f = G·F(g) + ∫ (A − G·F'(g)),   G = ∫ B one case with no ln, atan or inverse function,
// the rest through every route: (a + b·asin(c·x))/(d − c²·d·x²)^(3/2) has G = x/(d·sqrt(d − c²·d·x²)) and a rest
// whose roots are proportional (sqrt(d − c²·d·x²)·sqrt(1 − c²·x²)), merged by paramratio.c. F is read as a letter
// that must occur linearly: A is f with the letter 0, B its coefficient read off the tree.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>

// the degree of e in the letter: 0, 1, or -1 when it is not linear (in a denominator, a root, a function, a power)
static int degree_in(const Expr* e, char letter) {
    switch (e->type) {
        case EXPR_PARAM: return e->var_name[0] == letter ? 1 : 0;
        case EXPR_PFRAC: return mv_degree(&e->pfrac->num, letter) <= 0 && mv_degree(&e->pfrac->den, letter) <= 0 ? 0 : -1;
        case EXPR_NEG: return degree_in(e->operand, letter);
        case EXPR_BINOP: {
            int l = degree_in(e->binop.left, letter), r = degree_in(e->binop.right, letter);
            if (l < 0 || r < 0) return -1;
            switch (e->binop.op) {
                case OP_ADD: case OP_SUB: return l > r ? l : r;
                case OP_MUL: return l + r > 1 ? -1 : l + r;
                case OP_DIV: return r ? -1 : l;
                default: return l || r ? -1 : 0;           // a power of something with the letter
            }
        }
        case EXPR_LN: return degree_in(e->ln_arg, letter) ? -1 : 0;
        case EXPR_ATAN: case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: return degree_in(e->fn_arg, letter) ? -1 : 0;
        default: return 0;
    }
}

// the coefficient of the letter in e (degree 1), NULL when e is free of it
static Expr* coefficient_of(const Expr* e, char letter) {
    if (degree_in(e, letter) != 1) return NULL;
    if (e->type == EXPR_PARAM) return create_const(1);
    if (e->type == EXPR_NEG) return create_neg(coefficient_of(e->operand, letter));
    Expr* l = coefficient_of(e->binop.left, letter), *r = coefficient_of(e->binop.right, letter);
    switch (e->binop.op) {
        case OP_ADD: return l && r ? create_add(l, r) : l ? l : r;
        case OP_SUB: return l && r ? create_sub(l, r) : l ? l : create_neg(r);
        case OP_MUL: return l ? create_mul(l, expr_copy(e->binop.right)) : create_mul(expr_copy(e->binop.left), r);
        default: return create_div(l, expr_copy(e->binop.right));     // OP_DIV, the letter above
    }
}

// e with the letter 0 (degree <= 1), NULL when that is 0: the terms free of the letter, read off the tree
static Expr* free_part(const Expr* e, char letter) {
    if (degree_in(e, letter) == 0) return expr_copy(e);
    if (e->type == EXPR_PARAM) return NULL;
    if (e->type == EXPR_NEG) { Expr* o = free_part(e->operand, letter); return o ? create_neg(o) : NULL; }
    Expr* l, *r;
    switch (e->binop.op) {
        case OP_ADD: l = free_part(e->binop.left, letter); r = free_part(e->binop.right, letter); return l && r ? create_add(l, r) : l ? l : r;
        case OP_SUB: l = free_part(e->binop.left, letter); r = free_part(e->binop.right, letter); return l && r ? create_sub(l, r) : l ? l : r ? create_neg(r) : NULL;
        case OP_MUL:                                   // one side has the letter: its free part times the other
            if (degree_in(e->binop.left, letter)) { l = free_part(e->binop.left, letter); return l ? create_mul(l, expr_copy(e->binop.right)) : NULL; }
            r = free_part(e->binop.right, letter);
            return r ? create_mul(expr_copy(e->binop.left), r) : NULL;
        default: l = free_part(e->binop.left, letter); return l ? create_div(l, expr_copy(e->binop.right)) : NULL;
    }
}

// whether e is algebraic: no ln, atan, inverse function, exp, sin or cos
static bool algebraic(const Expr* e) {
    return !expr_has_ln(e) && !expr_has_atan(e) && !expr_has_inverse(e) && !expr_has_exp(e) && !expr_has_trig(e);
}

// G = ∫ B as one algebraic case into *G (owned), its conditions into *conditions; false otherwise
static bool cofactor(const Expr* b, const ParamAssumptions* assume, Expr** G, ParamIntegral* conditions) {
    if (!integrate_params_generic(b, assume, conditions)) { free_param_integral(conditions); return false; }
    bool ok = conditions->n_cases == 1 && conditions->cases[0].n_signs == 0 && algebraic(conditions->cases[0].answer);
    if (ok) *G = expr_copy(conditions->cases[0].answer);
    else free_param_integral(conditions);
    return ok;
}

// c + sign·g² as an expression
static Expr* shifted_square(long c, const PFrac* g, int sign) {
    PFrac g2 = pq_mul(g, g), k = pq_const_si(c), out = pq_add(&k, &g2, sign);
    pq_free(&g2); pq_free(&k);
    return param_expr(out);
}

// F'(g) as an expression: g'/(1 ± g²) for atan and atanh, ±g'/sqrt(...) for the others
static Expr* derivative_expr(ExprType type, const PFrac* g) {
    Expr* dg = param_expr(pq_derivative(g, 'x'));
    switch (type) {
        case EXPR_ATAN: return create_div(dg, shifted_square(1, g, 1));
        case EXPR_ATANH: return create_div(dg, shifted_square(1, g, -1));
        case EXPR_ASIN: return create_div(dg, create_sqrt(shifted_square(1, g, -1)));
        case EXPR_ACOS: return create_neg(create_div(dg, create_sqrt(shifted_square(1, g, -1))));
        case EXPR_ASINH: return create_div(dg, create_sqrt(shifted_square(1, g, 1)));
        default: return create_div(dg, create_sqrt(shifted_square(-1, g, 1)));   // acosh: g² − 1
    }
}

// the pieces of f = A + B·F(g)
typedef struct {
    Expr* a;                    // NULL for 0
    Expr* b;
    PFrac g;
    const Expr* node;
} Parts;

static void parts_free(Parts* p) { if (p->a) free_expr(p->a); free_expr(p->b); pq_free(&p->g); }

// f read as A + B·F(g) with g rational; false when F is not linear in f or g is not rational
static bool parts_of(const Expr* e, Parts* p) {
    const Expr* node = param_single_inverse(e);
    char letter = node ? param_spare_letter(e) : 0, name[2] = { letter, 0 };
    if (!letter) return false;
    char* text = expr_to_string(node);
    Expr* lettered = param_with_letter(e, text, name);
    free(text);
    const char* why = NULL;
    bool ok = degree_in(lettered, letter) == 1 && param_to_pfrac(node->fn_arg, &p->g, &why);
    if (ok) {
        p->b = coefficient_of(lettered, letter);
        p->a = free_part(lettered, letter);
        p->node = node;
    }
    free_expr(lettered);
    return ok;
}

// out = ∫ (A − G·F'(g)), then G·F(g) added to every case
static bool assembled(const Parts* p, const Expr* G, const ParamAssumptions* assume, ParamIntegral* out) {
    Expr* term = create_mul(expr_copy(G), derivative_expr(p->node->type, &p->g));
    Expr* rest = p->a ? create_sub(expr_copy(p->a), term) : create_neg(term);
    bool ok = integrate_params_generic(rest, assume, out);
    free_expr(rest);
    for (int i = 0; ok && i < out->n_cases; i++) {
        Expr* front = create_mul(expr_copy(G), expr_copy(p->node));
        out->cases[i].answer = create_add(front, out->cases[i].answer);
    }
    return ok;
}

bool param_inverse_algebraic_parts(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    Parts p;
    if (!parts_of(e, &p)) return false;
    Expr* G = NULL;
    ParamIntegral conditions = { 0 };
    bool ok = cofactor(p.b, assume, &G, &conditions) && assembled(&p, G, assume, out);
    for (int i = 0; ok && i < conditions.n_nonzero; i++) {     // G's conditions too
        bool known = false;
        for (int j = 0; j < out->n_nonzero && !known; j++) known = mv_eq(&out->nonzero[j], &conditions.nonzero[i]);
        if (known) continue;
        out->nonzero = realloc(out->nonzero, (size_t)(out->n_nonzero + 1) * sizeof(MPoly));
        out->nonzero[out->n_nonzero++] = mv_copy(&conditions.nonzero[i]);
    }
    if (G) { free_expr(G); free_param_integral(&conditions); }
    if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; }
    parts_free(&p);
    return ok;
}
