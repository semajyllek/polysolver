// Square roots together with sin and cos of k·x (integers k, x nowhere else): x = tan(g·t), sin(g·t) or
// cos(g·t) maps Q(sin, cos) onto Q(x)(y0) as differential fields (D_t = g·(1 + x²)·D_x, g·y0·D_x or
// -g·y0·D_x), so ∫ f dt is the algebraic ∫ f·dt/dx dx (algsqrt.c), exact, its proofs proofs in t;
// then x and y0 are put back as tan, sin or cos (y0 = 1/cos, cos or sin). All three are tried; the shortest
// answer is kept, or else a proof.
#include "algsqrt.h"
#include <stdlib.h>
#include <string.h>

static long gcd_long(long a, long b) { return b ? gcd_long(b, a % b) : labs(a); }

// the gcd *g of the k in every sin/cos(k·x) of e; false when x appears elsewhere or e has exp or ln
static bool trig_scan(const Expr* e, long* g) {
    long k;
    switch (e->type) {
        case EXPR_CONST: case EXPR_TRIG: return true;
        case EXPR_POLY: return polynomial_degree(e->poly) <= 0;
        case EXPR_SIN: case EXPR_COS:
            if (!sqf_linear(e->fn_arg, &k)) return false;
            *g = gcd_long(*g, k);
            return true;
        case EXPR_NEG: return trig_scan(e->operand, g);
        case EXPR_SQRT: return trig_scan(e->fn_arg, g);
        case EXPR_BINOP: return trig_scan(e->binop.left, g) && trig_scan(e->binop.right, g);
        default: return false;                                 // x, rational functions, exp, ln, ...
    }
}

// sin(g·t) or cos(g·t), t written as x
static Expr* trig_of(bool sine, long g) {
    Rational gr = rat_from_int(g);
    Polynomial* arg = create_polynomial();
    add_term(arg, &gr, 1);
    rat_clear(&gr);
    Expr* a = create_poly_expr(arg);
    return sine ? create_sin(a) : create_cos(a);
}

// x itself: tan, sin or cos of g·t
static Expr* x_image(const SqfTrig* t) {
    if (t->kind == SQF_TAN) return create_div(trig_of(true, t->g), trig_of(false, t->g));
    return trig_of(t->kind == SQF_SIN, t->g);
}

// y0: 1/cos for tan, cos for sin, sin for cos
static Expr* y0_image(const SqfTrig* t) {
    if (t->kind == SQF_TAN) return create_div(create_const(1), trig_of(false, t->g));
    return trig_of(t->kind == SQF_COS, t->g);
}

// Σ c_k·X^k for p = Σ c_k·x^k
static Expr* poly_image(const Polynomial* p, const SqfTrig* t) {
    Expr* sum = NULL;
    for (const Term* m = p->head; m; m = m->next) {
        Expr* c = create_const_rat(&m->coeff);
        if (m->exponent == 0) { sum = expr_append_sum(sum, c); continue; }
        Expr* X = x_image(t);
        if (m->exponent > 1) X = create_pow(X, create_const(m->exponent));
        sum = expr_append_sum(sum, rat_is_one(&m->coeff) ? (free_expr(c), X) : create_mul(c, X));
    }
    return sum ? sum : create_const(0);
}

// sqrt(arg) is the reserved root y0 = sqrt(U0)
static bool is_y0(const Expr* arg, const Polynomial* U0) {
    Expr* c = canonicalize((Expr*)arg);
    bool same = c && c->type == EXPR_POLY && sqf_same_poly(c->poly, U0);
    free_expr(c);
    return same;
}

// the images of x and y0 under a map
typedef struct {
    const SqfTrig* t;
    const Polynomial* U0;
} Image;

static Expr* binop_image(BinOp op, Expr* l, Expr* r) {
    switch (op) {
        case OP_ADD: return create_add(l, r);
        case OP_SUB: return create_sub(l, r);
        case OP_MUL: return create_mul(l, r);
        case OP_DIV: return create_div(l, r);
        default: return create_pow(l, r);
    }
}

static Expr* image_map(const Expr* c, const void* I);

// F(x, y0) with x and y0 put back, RootSum terms too; NULL when a part cannot be
static Expr* image(const Expr* F, const Image* I) {
    Expr *l, *r;
    switch (F->type) {
        case EXPR_VAR: return x_image(I->t);
        case EXPR_POLY: return poly_image(F->poly, I->t);
        case EXPR_RATIONAL_FN: return create_div(poly_image(F->ratfn.num, I->t), poly_image(F->ratfn.den, I->t));
        case EXPR_SQRT:
            if (is_y0(F->fn_arg, I->U0)) return y0_image(I->t);
            return (l = image(F->fn_arg, I)) ? create_sqrt(l) : NULL;
        case EXPR_NEG: return (l = image(F->operand, I)) ? create_neg(l) : NULL;
        case EXPR_LN: return (l = image(F->ln_arg, I)) ? create_ln(l) : NULL;
        case EXPR_ATAN: return (l = image(F->fn_arg, I)) ? create_atan(l) : NULL;
        case EXPR_BINOP:
            if (!(l = image(F->binop.left, I))) return NULL;
            if (!(r = image(F->binop.right, I))) { free_expr(l); return NULL; }
            return binop_image(F->binop.op, l, r);
        case EXPR_ROOTSUM: return rootsum_map_terms(F, image_map, I);
        default: return expr_copy(F);                          // constants
    }
}

static Expr* image_map(const Expr* c, const void* I) { return image(c, I); }

// dx/dt in t: g/cos² for tan, g·cos for sin, -g·sin for cos (a proof's part p(x) is p(X(t))·X'(t))
static Expr* dx_dt(const SqfTrig* t) {
    Expr* g = create_const(t->kind == SQF_COS ? -t->g : t->g);
    if (t->kind == SQF_TAN) return create_div(g, create_pow(trig_of(false, t->g), create_const(2)));
    return create_mul(g, trig_of(t->kind != SQF_SIN, t->g));
}

// ∫ f through one map: the answer or proof in t, or unsupported
static RischResult through(const Expr* f, const SqrtSetup* setup) {
    const SqfTrig* t = setup->trig;
    SqfCtx c0 = sqf_trig_ctx(t);                               // for U0 alone
    RischResult r = integrate_algebraic(f, &(SqrtSetup){ c0.domain, t, setup->exact_quotients }), out = { RISCH_UNSUPPORTED, NULL, r.reason };
    if (r.status != RISCH_UNSUPPORTED) {
        Expr* back = image(r.result, &(Image){ t, c0.U[0] });
        if (back && r.status == RISCH_NONELEMENTARY) out = (RischResult){ r.status, create_mul(back, dx_dt(t)), r.reason };
        else if (!back) out.reason = "internal error: the answer in tan, sin or cos could not be substituted back";
        else if (!sqrt_agrees(back, f)) { free_expr(back); out.reason = "internal check failed: the square-root integral does not differentiate back"; }
        else out = (RischResult){ RISCH_OK, back, NULL };
    }
    free_expr(r.result);
    sqf_ctx_free(&c0);
    return out;
}

RischResult integrate_trig_root(const Expr* f, bool exact_quotients) {
    long g = 0;
    RischResult r = { RISCH_UNSUPPORTED, NULL, "a square root together with exp, ln, sin or cos is not supported yet" };
    if (!trig_scan(f, &g) || !g) return r;
    const char* why = NULL;
    RischResult best = { RISCH_UNSUPPORTED, NULL, NULL };
    size_t best_len = 0;
    for (int k = SQF_TAN; k <= SQF_COS; k++) {                // every map: the shortest answer, else a proof
        r = through(f, &(SqrtSetup){ SQF_LINE, &(SqfTrig){ (SqfTrigKind)k, g }, exact_quotients });   // domain unused
        if (r.status == RISCH_UNSUPPORTED) {
            if (!why || strstr(why, "another square root")) why = r.reason;   // the first informative reason
            continue;
        }
        char* t = expr_to_string(r.result);
        size_t len = strlen(t);
        free(t);
        bool better = best.status == RISCH_UNSUPPORTED || (r.status == RISCH_OK && (best.status != RISCH_OK || len < best_len));
        if (better) { free_expr(best.result); best = r; best_len = len; }
        else free_expr(r.result);
    }
    if (best.status != RISCH_UNSUPPORTED) return best;
    r.reason = why;
    return r;
}
