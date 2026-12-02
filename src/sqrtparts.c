// Integration by parts for logarithms of algebraic functions beside roots: f = A + Σ B_i·ln(H_i) with A,
// B_i and H_i algebraic (x, square roots and fractional powers; no exp, ln, sin or cos). When each
// G_i = ∫ B_i is algebraic (no ln or atan of its own), ∫ f = Σ G_i·ln(H_i) + ∫ (A - Σ G_i·H_i'/H_i), and the
// last integral is algebraic: `ln(x + sqrt(1 + x^2))`, `x*ln(x)/sqrt(x^2 - 1)`. Since Σ G_i·ln(H_i) is
// elementary, a proof for the last integral is one for ∫ f. The answer is checked numerically.
#include "algsqrt.h"
#include <stdlib.h>

enum { MAX_LOGS = 4 };                                          // ln terms in one integrand

// a + Σ b[i]·ln(h[i]) (a NULL for 0; h borrowed from the integrand)
typedef struct {
    Expr* a;
    Expr* b[MAX_LOGS];
    const Expr* h[MAX_LOGS];
    int n;
} Lin;

static void lin_free(Lin* L) {
    if (L->a) free_expr(L->a);
    for (int i = 0; i < L->n; i++) free_expr(L->b[i]);
    *L = (Lin){ 0 };
}

// no exp, ln, sin or cos anywhere in e
static bool algebraic(const Expr* e) { return !expr_has_ln(e) && !expr_has_exp(e) && !expr_has_trig(e); }

// b appended to a (negated when sub): the a parts added, the ln terms appended; false when too many
static bool lin_join(Lin* a, Lin* b, bool sub) {
    if (a->n + b->n > MAX_LOGS) return false;
    if (b->a) a->a = !a->a ? (sub ? create_neg(b->a) : b->a) : sub ? create_sub(a->a, b->a) : create_add(a->a, b->a);
    for (int i = 0; i < b->n; i++) { a->b[a->n] = sub ? create_neg(b->b[i]) : b->b[i]; a->h[a->n++] = b->h[i]; }
    *b = (Lin){ 0 };                                            // its parts now belong to a
    return true;
}

// every part of L multiplied by c (divided by c when div; negated when c is NULL); c copied
static void lin_scale(Lin* L, const Expr* c, bool div) {
    Expr* (*op)(Expr*, Expr*) = div ? create_div : create_mul;
    if (L->a) L->a = c ? op(L->a, expr_copy(c)) : create_neg(L->a);
    for (int i = 0; i < L->n; i++) L->b[i] = c ? op(L->b[i], expr_copy(c)) : create_neg(L->b[i]);
}

static bool lin_of(const Expr* e, Lin* L);

// a sum, difference, product or quotient in which ln appears linearly
static bool lin_binop(const Expr* e, Lin* L) {
    const Expr *l = e->binop.left, *r = e->binop.right;
    BinOp op = e->binop.op;
    if (op == OP_ADD || op == OP_SUB) {
        Lin R = { 0 };
        bool ok = lin_of(l, L) && lin_of(r, &R) && lin_join(L, &R, op == OP_SUB);
        lin_free(&R);
        return ok;
    }
    const Expr *c = op == OP_MUL && algebraic(l) ? l : algebraic(r) ? r : NULL, *rest = c == l ? r : l;
    if (!c || (op != OP_MUL && op != OP_DIV) || (op == OP_DIV && c == l)) return false;  // ln·ln, ln in a denominator
    if (!lin_of(rest, L)) return false;
    lin_scale(L, c, op == OP_DIV);
    return true;
}

// e as a + Σ b_i·ln(h_i) with a, b_i, h_i algebraic; false otherwise (L then holds whatever was built)
static bool lin_of(const Expr* e, Lin* L) {
    if (algebraic(e)) { L->a = expr_copy(e); return true; }
    switch (e->type) {
        case EXPR_LN:
            if (!algebraic(e->ln_arg)) return false;
            L->b[0] = create_const(1); L->h[0] = e->ln_arg; L->n = 1;
            return true;
        case EXPR_NEG:
            if (!lin_of(e->operand, L)) return false;
            lin_scale(L, NULL, false);
            return true;
        case EXPR_BINOP: return lin_binop(e, L);
        default: return false;
    }
}

// --- the parts ---

// ∫ g for algebraic g: the root paths when g has a root, else as a rational function
static RischResult integrate_alg(const Expr* g) {
    if (expr_has_sqrt(g)) return integrate_sqrt(g);
    Expr* F = integrate((Expr*)g, "x");
    return F ? (RischResult){ RISCH_OK, F, NULL } : (RischResult){ RISCH_UNSUPPORTED, NULL, integrate_error() };
}

// no ln, atan or RootSum in G: an algebraic antiderivative
static bool purely_algebraic(const Expr* G) {
    switch (G->type) {
        case EXPR_LN: case EXPR_ATAN: case EXPR_ROOTSUM: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return false;
        case EXPR_NEG: return purely_algebraic(G->operand);
        case EXPR_SQRT: return purely_algebraic(G->fn_arg);
        case EXPR_BINOP: return purely_algebraic(G->binop.left) && purely_algebraic(G->binop.right);
        default: return true;
    }
}

// h'/h
static Expr* log_derivative(const Expr* h) {
    const char* why = NULL;
    Expr* d = expr_has_sqrt(h) ? differentiate_sqrt(h, &why) : differentiate((Expr*)h, "x");
    return d ? create_div(d, expr_copy(h)) : NULL;
}

// the parts so far: the ln terms G_i·ln(H_i) and the rest A - Σ G_i·H_i'/H_i still to integrate
typedef struct {
    Expr* logs;
    Expr* rest;
    const char* why;
} Parts;

// G = ∫ b, then G·ln(h) into the ln terms and -G·h'/h into the rest; false with P->why when G is not algebraic
static bool one_part(Parts* P, const Expr* b, const Expr* h) {
    RischResult g = integrate_alg(b);
    if (g.status != RISCH_OK || !purely_algebraic(g.result)) {
        if (g.result) free_expr(g.result);
        P->why = "integration by parts needs an algebraic antiderivative of each ln's cofactor";
        return false;
    }
    Expr* dl = log_derivative(h);
    if (!dl) { free_expr(g.result); P->why = "the derivative of a logarithm's argument was not found"; return false; }
    const char* why = NULL;
    Expr* hs = expr_has_sqrt(h) ? simplify_sqrt(h, &why) : simplify((Expr*)h);  // ln's argument in canonical form
    Expr* term = create_mul(expr_copy(g.result), create_ln(hs ? hs : expr_copy(h)));
    P->logs = P->logs ? create_add(P->logs, term) : term;
    P->rest = create_sub(P->rest, create_mul(g.result, dl));
    return true;
}

// the answer from the parts and the integral of the rest, checked against f
static RischResult finish(Parts* P, const Expr* f) {
    RischResult r = integrate_alg(P->rest);
    if (r.status == RISCH_NONELEMENTARY) { free_expr(P->logs); return r; }   // ∫ f elementary would make ∫ rest elementary
    if (r.status != RISCH_OK) { free_expr(P->logs); return r; }
    Expr* F = create_add(P->logs, r.result);
    if (sqrt_agree_points(F, f, NULL, 0) < 3) {
        free_expr(F);
        return (RischResult){ RISCH_UNSUPPORTED, NULL, "internal check failed: the integral by parts does not differentiate back" };
    }
    return (RischResult){ RISCH_OK, F, NULL };
}

RischResult integrate_sqrt_parts(const Expr* f) {
    Lin L = { 0 };
    RischResult r = { RISCH_UNSUPPORTED, NULL, "ln of an algebraic function, other than linearly, is not supported yet" };
    if (lin_of(f, &L) && L.n > 0) {
        Parts P = { NULL, L.a ? expr_copy(L.a) : create_const(0), NULL };
        bool ok = true;
        for (int i = 0; ok && i < L.n; i++) ok = one_part(&P, L.b[i], L.h[i]);
        if (ok) r = finish(&P, f);
        else { if (P.logs) free_expr(P.logs); r.reason = P.why; }
        free_expr(P.rest);
    }
    lin_free(&L);
    return r;
}
