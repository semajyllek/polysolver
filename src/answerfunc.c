// One function as x: when every x of an answer is inside one function H (tan(13x + 11), sin(x), exp(2x)), the answer
// is an answer in u = H; the algebraic rules then see roots of polynomials in u (sqrt(3u + 2)·sqrt(7u + 5)/(u + 2/3)
// = 3·sqrt(7u + 5)/sqrt(3u + 2)), and u is put back. Each rule applies identities, so the value is unchanged.
#include "answerrules.h"
#include "paramexpr.h"
#include <stdlib.h>
#include <string.h>

// whether e is a function of x that the rules take as a variable: exp, sin, cos or tan of an argument with x
static bool is_function(const Expr* e) {
    if (expr_is_tan_ratio(e)) return true;
    return (e->type == EXPR_EXP || e->type == EXPR_SIN || e->type == EXPR_COS) && answer_has_x(e->fn_arg);
}

// whether every x of e is inside a function printed as *text (the first one met sets it; *H points to it)
static bool one_function(const Expr* e, char** text, const Expr** H) {
    if (is_function(e)) {
        char* t = expr_to_string(e);
        if (!*text) { *text = t; *H = e; return true; }
        bool same = strcmp(t, *text) == 0;
        free(t);
        return same;
    }
    switch (e->type) {
        case EXPR_BINOP: return one_function(e->binop.left, text, H) && one_function(e->binop.right, text, H);
        case EXPR_NEG: return one_function(e->operand, text, H);
        case EXPR_LN: return one_function(e->ln_arg, text, H);
        case EXPR_SQRT: case EXPR_ATAN: case EXPR_ATANH: return one_function(e->fn_arg, text, H);
        default: return !answer_has_x(e);               // x outside a function, or a node the rules do not walk
    }
}

// e with its function (one, by one_function) replaced by x
static Expr* function_as_x(const Expr* e) {
    if (is_function(e)) return create_var("x");
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, function_as_x(e->binop.left), function_as_x(e->binop.right));
        case EXPR_NEG: return create_neg(function_as_x(e->operand));
        case EXPR_LN: return create_ln(function_as_x(e->ln_arg));
        case EXPR_SQRT: case EXPR_ATAN: case EXPR_ATANH: return create_function(e->type, function_as_x(e->fn_arg));
        default: return expr_copy(e);
    }
}

// u's rule applied to *u in place when it changes it; whether it did
static bool applied(Expr** u, Expr* (*rule)(const Expr*, const RuleContext*), const RuleContext* c) {
    Expr* next = rule(*u, c);
    if (!next) return false;
    free_expr(*u);
    *u = next;
    return true;
}

Expr* rule_one_function(const Expr* e, const RuleContext* c) {
    (void)c;
    char* text = NULL;
    const Expr* H = NULL;
    bool one = one_function(e, &text, &H) && text;
    if (!one) { free(text); return NULL; }
    free(text);
    Expr* u = function_as_x(e);
    RuleContext none = rule_context(NULL);              // the integrand's bases are in x, not in u
    bool changed = applied(&u, rule_products, &none);
    changed = applied(&u, rule_join_rational, &none) || changed;
    free_rule_context(&none);
    Expr* out = changed ? param_subst_x(u, H) : NULL;
    free_expr(u);
    return out;
}
