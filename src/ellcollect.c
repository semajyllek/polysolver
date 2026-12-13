// Elliptic terms collected over a sum of answers. The letters route integrates each letter coefficient's letter-free
// part on its own, so the same elliptic_f(φ, m) comes back once per coefficient: Σ c_k·(A_k + Σ n_kj·N_j). Each term of
// an answer is n·N (n a number, N the rest); terms with an elliptic node are keyed by N's text and their coefficients
// Σ n_kj·c_k added (one polynomial in the letters when every c_k reads as one), the other terms kept per coefficient.
#include "ellcollect.h"
#include "paramexpr.h"
#include "answersimp.h"
#include "polynomial.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_KEYS = 16 };

bool expr_has_elliptic(const Expr* e) {
    switch (e->type) {
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI: return true;
        case EXPR_BINOP: return expr_has_elliptic(e->binop.left) || expr_has_elliptic(e->binop.right);
        case EXPR_NEG: return expr_has_elliptic(e->operand);
        default: return false;
    }
}

// e with every elliptic node replaced by exp(φ + m) (+ n for Π)
static Expr* readable(const Expr* e) {
    switch (e->type) {
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI: {
            Expr* args = create_add(readable(e->elliptic.phi), readable(e->elliptic.m));
            if (e->elliptic.n) args = create_add(args, readable(e->elliptic.n));
            return create_function(EXPR_EXP, args);
        }
        case EXPR_BINOP: return create_binop_expr(e->binop.op, readable(e->binop.left), readable(e->binop.right));
        case EXPR_NEG: return create_neg(readable(e->operand));
        default: return expr_copy(e);
    }
}

static _Thread_local const Expr* put_back_x;           // x as it will be put back (the letters route's t), or NULL

const Expr* elliptic_cost_put_back(const Expr* x_as) {
    const Expr* before = put_back_x;
    put_back_x = x_as;
    return before;
}

int elliptic_answer_cost(const Expr* e) {
    Expr* r = readable(e);
    if (put_back_x) { Expr* in_x = expr_subst_x(r, put_back_x); free_expr(r); r = in_x; }   // measured as it will read
    int cost = answer_cost(r);
    free_expr(r);
    return cost;
}

void sum_terms_of(const Expr* e, int sign, SumTerms* t) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB)) {
        sum_terms_of(e->binop.left, sign, t);
        sum_terms_of(e->binop.right, e->binop.op == OP_SUB ? -sign : sign, t);
        return;
    }
    if (e->type == EXPR_NEG) { sum_terms_of(e->operand, -sign, t); return; }
    if (t->n == MAX_SUM_TERMS) { t->ok = false; return; }
    t->term[t->n] = e; t->sign[t->n++] = sign;
}

// whether e is a constant: numbers and their roots, sums, products and powers (no x, no letters)
static bool is_constant(const Expr* e) {
    switch (e->type) {
        case EXPR_CONST: return true;
        case EXPR_POLY: return polynomial_degree(e->poly) <= 0;
        case EXPR_NEG: return is_constant(e->operand);
        case EXPR_SQRT: return is_constant(e->fn_arg);
        case EXPR_BINOP: return is_constant(e->binop.left) && is_constant(e->binop.right);
        default: return false;
    }
}

// a product's factors split: the constant ones multiplied into *number, the others into *rest (NULL for 1; owned)
static void numeric_split(const Expr* e, Expr** number, Expr** rest) {
    if (e->type == EXPR_BINOP && e->binop.op == OP_MUL) {
        numeric_split(e->binop.left, number, rest);
        numeric_split(e->binop.right, number, rest);
        return;
    }
    Expr** side = is_constant(e) ? number : rest;
    *side = *side ? create_mul(*side, expr_copy(e)) : expr_copy(e);
}

// one collected elliptic term: its rest's text, the rest, the summed coefficient
typedef struct {
    char* key;
    Expr* rest;
    Expr* coef;
} Collected;

typedef struct {
    Collected c[MAX_KEYS];
    int n;
    bool ok;
} Collection;

// sign·number·coef (number taken; number and coef NULL for 1)
static Expr* scaled(Expr* number, const Expr* coef, int sign) {
    Expr* product = !number ? (coef ? expr_copy(coef) : create_const(1)) : coef ? create_mul(number, expr_copy(coef)) : number;
    return sign < 0 ? create_neg(product) : product;
}

// sign·number·coef added to the term keyed by the rest's text
static void collect(Collection* col, const Expr* term, int sign, const Expr* coef) {
    Expr *number = NULL, *rest = NULL;
    numeric_split(term, &number, &rest);
    char* key = expr_to_string(rest);                   // the rest holds the elliptic node: never NULL
    int i = 0;
    while (i < col->n && strcmp(col->c[i].key, key) != 0) i++;
    Expr* add = scaled(number, coef, sign);
    if (i < col->n) { free(key); free_expr(rest); col->c[i].coef = create_add(col->c[i].coef, add); return; }
    if (col->n == MAX_KEYS) { free(key); free_expr(rest); free_expr(add); col->ok = false; return; }
    col->c[col->n++] = (Collected){ key, rest, add };
}

// a coefficient sum as one polynomial in the letters when it reads as one (letters and numbers only)
static Expr* tidy_coefficient(Expr* sum) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(sum, &p, &why)) return sum;
    free_expr(sum);
    return param_expr(p);
}

// c·(the non-elliptic terms of an answer), NULL when there are none
static Expr* algebraic_part(const SumTerms* t, const Expr* coef) {
    Expr* sum = NULL;
    for (int i = 0; i < t->n; i++) {
        if (expr_has_elliptic(t->term[i])) continue;
        Expr* e = expr_copy(t->term[i]);
        if (t->sign[i] < 0) e = create_neg(e);
        sum = sum ? create_add(sum, e) : e;
    }
    return sum && coef ? create_mul(expr_copy(coef), sum) : sum;
}

static Expr* append(Expr* sum, Expr* e) { return !e ? sum : sum ? create_add(sum, e) : e; }

// the collected terms appended to out, each coefficient tidied; a zero coefficient drops its term
static Expr* collected_terms(Collection* col, Expr* out) {
    for (int i = 0; i < col->n; i++) {
        Expr* coef = tidy_coefficient(col->c[i].coef);
        bool zero = coef->type == EXPR_CONST && rat_is_zero(&coef->constant);
        if (zero) free_expr(coef);
        else out = append(out, create_mul(coef, col->c[i].rest));
        if (zero) free_expr(col->c[i].rest);
        free(col->c[i].key);
    }
    return out;
}

Expr* elliptic_collected(Expr* const* coefs, Expr* const* answers, int n) {
    Collection col = { .n = 0, .ok = true };
    Expr* out = NULL;
    int elliptic_terms = 0;
    for (int k = 0; k < n && col.ok; k++) {
        SumTerms t = { .n = 0, .ok = true };
        sum_terms_of(answers[k], 1, &t);
        col.ok = t.ok;
        for (int i = 0; i < t.n && col.ok; i++)
            if (expr_has_elliptic(t.term[i])) { collect(&col, t.term[i], t.sign[i], coefs[k]); elliptic_terms++; }
        if (col.ok) out = append(out, algebraic_part(&t, coefs[k]));
    }
    if (!col.ok || elliptic_terms <= col.n) {             // nothing repeats: the plain sum is as short
        for (int i = 0; i < col.n; i++) { free(col.c[i].key); free_expr(col.c[i].coef); free_expr(col.c[i].rest); }
        if (out) free_expr(out);
        return NULL;
    }
    return collected_terms(&col, out);
}
