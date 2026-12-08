// t = x/ρ (ρ > 0) put back into a letter-free answer F(t). The elliptic routes sign their even parts by t/sqrt(t²)
// (radicalbase.c), which a plain substitution writes (sqrt(b/a)·x)/sqrt((sqrt(b/a)·x)²); for ρ > 0 it is x/sqrt(x²):
//   3/20·t·E(φ(t) | −1)/sqrt(t²)  →  3/20·E(φ(sqrt(b/a)·x) | −1)·x/sqrt(x²)
#include "tputback.h"
#include <stdlib.h>

// whether e is sqrt(x²)
static bool is_square_root_of_square(const Expr* e) {
    if (e->type != EXPR_SQRT || e->fn_arg->type != EXPR_POLY) return false;
    const Term* head = e->fn_arg->poly->head;
    return head && !head->next && head->exponent == 2 && rat_is_one(&head->coeff);
}

// e with one factor x taken out (x itself leaves 1, c·x leaves c), NULL when it has none
static Expr* without_x(const Expr* e) {
    if (e->type == EXPR_VAR) return create_const(1);
    if (e->type == EXPR_POLY) {
        const Term* head = e->poly->head;
        return head && !head->next && head->exponent == 1 ? create_const_rat(&head->coeff) : NULL;
    }
    if (e->type == EXPR_NEG) { Expr* in = without_x(e->operand); return in ? create_neg(in) : NULL; }
    if (e->type != EXPR_BINOP || (e->binop.op != OP_MUL && e->binop.op != OP_DIV)) return NULL;
    Expr* left = without_x(e->binop.left);
    if (left) return create_binop_expr(e->binop.op, left, expr_copy(e->binop.right));
    Expr* right = e->binop.op == OP_MUL ? without_x(e->binop.right) : NULL;
    return right ? create_mul(expr_copy(e->binop.left), right) : NULL;
}

// x/sqrt(x²)
static Expr* sign_of_x(void) {
    Rational one = rat_from_si(1, 1);
    Polynomial* x2 = create_polynomial();
    add_term(x2, &one, 2);
    rat_clear(&one);
    return create_div(create_var("x"), create_sqrt(create_poly_expr(x2)));
}

static Expr* put_back(const Expr* e, const Expr* t);

// L/sqrt(t²) with a factor t in L: L/t at t, times x/sqrt(x²); NULL for any other e
static Expr* sign_factor(const Expr* e, const Expr* t) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_DIV || !is_square_root_of_square(e->binop.right)) return NULL;
    Expr* rest = without_x(e->binop.left);
    if (!rest) return NULL;
    bool unit = rest->type == EXPR_CONST && rat_is_one(&rest->constant);
    Expr* out = unit ? sign_of_x() : create_mul(put_back(rest, t), sign_of_x());
    free_expr(rest);
    return out;
}

static Expr* put_back(const Expr* e, const Expr* t) {
    Expr* signed_form = sign_factor(e, t);
    if (signed_form) return signed_form;
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, put_back(e->binop.left, t), put_back(e->binop.right, t));
        case EXPR_NEG: return create_neg(put_back(e->operand, t));
        case EXPR_LN: return create_ln(put_back(e->ln_arg, t));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return create_function(e->type, put_back(e->fn_arg, t));
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: return create_elliptic(e->type, put_back(e->elliptic.phi, t), put_back(e->elliptic.m, t));
        case EXPR_ELLIPTIC_PI:
            return create_elliptic_pi(put_back(e->elliptic.n, t), put_back(e->elliptic.phi, t), put_back(e->elliptic.m, t));
        default: return expr_subst_x(e, t);
    }
}

Expr* scaled_put_back(const Expr* F, const Expr* t_of_x) { return put_back(F, t_of_x); }
