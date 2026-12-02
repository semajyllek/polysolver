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

static RischResult log_parts(const Expr* f) {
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

// --- polynomial parts: f = Σ x^k·g_k with x only inside exp, sin or cos in each g_k ---

enum { MAX_POWER = 6 };                                         // the highest power of x taken by parts

// Σ x^k·g[k] (g[k] NULL for 0)
typedef struct {
    Expr* g[MAX_POWER + 1];
} XPoly;

static void xp_free(XPoly* P) {
    for (int k = 0; k <= MAX_POWER; k++) if (P->g[k]) free_expr(P->g[k]);
    *P = (XPoly){ 0 };
}

// x somewhere in e outside exp, sin and cos
static bool x_outside(const Expr* e) {
    switch (e->type) {
        case EXPR_VAR: case EXPR_RATIONAL_FN: return true;
        case EXPR_POLY: return polynomial_degree(e->poly) > 0;
        case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return false;
        case EXPR_NEG: return x_outside(e->operand);
        case EXPR_LN: return x_outside(e->ln_arg);
        case EXPR_ATAN: case EXPR_SQRT: return x_outside(e->fn_arg);
        case EXPR_BINOP: return x_outside(e->binop.left) || x_outside(e->binop.right);
        default: return false;
    }
}

// *acc + sign·t (acc NULL for 0); takes t
static void xp_put(Expr** acc, Expr* t, int sign) {
    if (!*acc) *acc = sign < 0 ? create_neg(t) : t;
    else *acc = sign < 0 ? create_sub(*acc, t) : create_add(*acc, t);
}

// a ± b into a; b emptied
static void xp_join(XPoly* a, XPoly* b, int sign) {
    for (int k = 0; k <= MAX_POWER; k++) if (b->g[k]) { xp_put(&a->g[k], b->g[k], sign); b->g[k] = NULL; }
}

// a·b into *out; false when a power passes MAX_POWER
static bool xp_mul(const XPoly* a, const XPoly* b, XPoly* out) {
    for (int i = 0; i <= MAX_POWER; i++) for (int j = 0; j <= MAX_POWER; j++) {
        if (!a->g[i] || !b->g[j]) continue;
        if (i + j > MAX_POWER) return false;
        xp_put(&out->g[i + j], create_mul(expr_copy(a->g[i]), expr_copy(b->g[j])), 1);
    }
    return true;
}

static bool xp_of(const Expr* e, XPoly* P);

// a polynomial's terms c·x^k
static bool xp_poly(const Polynomial* p, XPoly* P) {
    for (const Term* t = p->head; t; t = t->next) {
        if (t->exponent > MAX_POWER) return false;
        xp_put(&P->g[t->exponent], create_const_rat(&t->coeff), 1);
    }
    return true;
}

// a sum, product or quotient (the denominator free of x outside exp, sin, cos), or x^k
static bool xp_binop(const Expr* e, XPoly* P) {
    const Expr *l = e->binop.left, *r = e->binop.right;
    Rational k;
    rat_init(&k);
    bool ok = false;
    if (e->binop.op == OP_POW) {
        ok = l->type == EXPR_VAR && sqf_constant_of(r, &k) && mpz_cmp_ui(mpq_denref(k.val), 1) == 0 &&
             !rat_is_negative(&k) && mpz_cmp_ui(mpq_numref(k.val), MAX_POWER) <= 0;
        if (ok) P->g[mpz_get_ui(mpq_numref(k.val))] = create_const(1);
    } else if (e->binop.op == OP_DIV) {
        ok = !x_outside(r) && xp_of(l, P);
        for (int i = 0; ok && i <= MAX_POWER; i++) if (P->g[i]) P->g[i] = create_div(P->g[i], expr_copy(r));
    } else {
        XPoly A = { 0 }, B = { 0 };
        ok = xp_of(l, &A) && xp_of(r, &B);
        if (ok && e->binop.op == OP_MUL) ok = xp_mul(&A, &B, P);
        else if (ok) { xp_join(P, &A, 1); xp_join(P, &B, e->binop.op == OP_SUB ? -1 : 1); }
        xp_free(&A); xp_free(&B);
    }
    rat_clear(&k);
    return ok;
}

// e as Σ x^k·g_k; false otherwise (P then holds whatever was built)
static bool xp_of(const Expr* e, XPoly* P) {
    if (!x_outside(e)) { P->g[0] = expr_copy(e); return true; }
    switch (e->type) {
        case EXPR_VAR: P->g[1] = create_const(1); return true;
        case EXPR_POLY: return xp_poly(e->poly, P);
        case EXPR_NEG: {
            bool ok = xp_of(e->operand, P);
            for (int i = 0; ok && i <= MAX_POWER; i++) if (P->g[i]) P->g[i] = create_neg(P->g[i]);
            return ok;
        }
        case EXPR_BINOP: return xp_binop(e, P);
        default: return false;
    }
}

// ∫ g by the root paths when g has a root, else by Risch
static RischResult integrate_any(const Expr* g) { return expr_has_sqrt(g) ? integrate_sqrt(g) : integrate_exp(g); }

// x^k (x for k = 1)
static Expr* x_power(int k) { return k == 1 ? create_var("x") : create_pow(create_var("x"), create_const(k)); }

// x^k·G written with G's leading constant in front (c·x^k·rest, not x^k·c·rest); takes G
static Expr* times_power(Expr* G, int k) {
    if (G->type == EXPR_NEG) { Expr* t = times_power(G->operand, k); G->operand = NULL; free_expr(G); return create_neg(t); }
    if (G->type == EXPR_BINOP && G->binop.op == OP_DIV) { G->binop.left = times_power(G->binop.left, k); return G; }
    if (G->type == EXPR_BINOP && G->binop.op == OP_MUL && G->binop.left->type == EXPR_CONST) {
        G->binop.left = create_mul(G->binop.left, x_power(k));
        return G;
    }
    return create_mul(x_power(k), G);
}

// x^k·G_k into the answer and -k·x^(k-1)·G_k into the rest, G_k = ∫ g_k free of x outside exp, sin, cos
static bool power_part(Parts* P, const Expr* g, int k) {
    RischResult G = integrate_any(g);
    if (G.status != RISCH_OK || x_outside(G.result)) {
        if (G.result) free_expr(G.result);
        P->why = "integration by parts needs an antiderivative of each power of x's cofactor";
        return false;
    }
    Expr* dk = k == 1 ? G.result : times_power(create_mul(create_const(k), G.result), k - 1);   // no x^0
    xp_put(&P->logs, times_power(expr_copy(G.result), k), 1);
    P->rest = create_sub(P->rest, dk);
    return true;
}

// ∫ Σ x^k·g_k = Σ x^k·G_k - ∫ Σ k·x^(k-1)·G_k, the rest one power of x lower
static RischResult power_parts(const Expr* f) {
    XPoly X = { 0 };
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    bool any = false;
    if (xp_of(f, &X)) for (int k = 1; k <= MAX_POWER; k++) any = any || X.g[k];
    if (any) {
        Parts P = { NULL, X.g[0] ? expr_copy(X.g[0]) : create_const(0), NULL };
        bool ok = true;
        for (int k = 1; ok && k <= MAX_POWER; k++) if (X.g[k]) ok = power_part(&P, X.g[k], k);
        if (ok) {
            RischResult R = integrate_any(P.rest);
            if (R.status == RISCH_OK) {
                Expr* F = create_add(P.logs, R.result);
                if (sqrt_agree_points(F, f, NULL, 0) >= 3) r = (RischResult){ RISCH_OK, F, NULL };
                else { free_expr(F); r.reason = "internal check failed: the integral by parts does not differentiate back"; }
            } else { free_expr(P.logs); if (R.result) free_expr(R.result); r.reason = R.reason; }
        } else { if (P.logs) free_expr(P.logs); r.reason = P.why; }
        free_expr(P.rest);
    }
    xp_free(&X);
    return r;
}

RischResult integrate_sqrt_parts(const Expr* f) {
    RischResult r = expr_has_ln(f) ? log_parts(f) : (RischResult){ RISCH_UNSUPPORTED, NULL, NULL };
    if (r.status == RISCH_UNSUPPORTED && (expr_has_exp(f) || expr_has_trig(f))) {
        RischResult p = power_parts(f);
        if (p.status == RISCH_OK) return p;
    }
    return r;
}
