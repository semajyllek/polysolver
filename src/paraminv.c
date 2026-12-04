// ∫ f dx with parameters when f = A + B·F(g) for one inverse function F (asin, acos, atan, asinh, acosh, atanh; the
// same node may be written several times), with A, B and g in K(x), by parts:
//   ∫ f = G·F(g) + ∫ (A − G·F'(g)),   G = ∫ B (one case and a fraction: no ln or atan)
// F' = g'/(1 + g²) for atan and g'/(1 − g²) for atanh make the rest rational. g'/sqrt(1 − g²) for asin (−1 times
// that for acos), g'/sqrt(g² + 1) for asinh and g'/sqrt(g² − 1) for acosh (sqrt(g − 1)·sqrt(g + 1) on its whole real
// domain g ≥ 1) give one square root, of a quadratic when g is linear, for paramquad.c. The rest goes through the
// router, so its cases and conditions are the answer's, with G's conditions added.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <string.h>

static bool is_inverse_node(const Expr* e) { return e->type == EXPR_ATAN || is_inverse_function(e->type); }

// whether e prints as text
static bool same_text(const Expr* e, const char* text) {
    char* t = expr_to_string(e);
    bool same = strcmp(t, text) == 0;
    free(t);
    return same;
}

// --- the inverse function: one node, possibly written several times ---

typedef struct {
    const Expr* node;           // the first one seen
    char* text;                 // its printed form, which every other one must match
    bool several;               // two different ones
} Found;

static void find_inverse(const Expr* e, Found* f) {
    if (f->several) return;
    if (is_inverse_node(e)) {
        if (!f->node) { f->node = e; f->text = expr_to_string(e); }
        else if (!same_text(e, f->text)) f->several = true;
        return;
    }
    switch (e->type) {
        case EXPR_BINOP: find_inverse(e->binop.left, f); find_inverse(e->binop.right, f); return;
        case EXPR_NEG: find_inverse(e->operand, f); return;
        case EXPR_LN: find_inverse(e->ln_arg, f); return;
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: find_inverse(e->fn_arg, f); return;
        default: return;
    }
}

// e with every copy of the node (by its text) replaced by the letter
Expr* param_with_letter(const Expr* e, const char* text, const char* letter) {
    if (is_inverse_node(e)) return same_text(e, text) ? create_var(letter) : expr_copy(e);
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, param_with_letter(e->binop.left, text, letter), param_with_letter(e->binop.right, text, letter));
        case EXPR_NEG: return create_neg(param_with_letter(e->operand, text, letter));
        case EXPR_LN: return create_ln(param_with_letter(e->ln_arg, text, letter));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return create_function(e->type, param_with_letter(e->fn_arg, text, letter));
        default: return expr_copy(e);
    }
}

// --- f as A + B·F ---

typedef struct {
    PFrac a, b, g;              // f = A + B·F(g)
    const Expr* node;           // F(g) as written
} Split;

static void split_free(Split* s) { pq_free(&s->a); pq_free(&s->b); pq_free(&s->g); }

// the coefficient of letter^k of f, in K(x)
static PFrac letter_coeff(const PFrac* f, char letter, int k) {
    PFrac c;
    pq_make(mv_coeff(&f->num, letter, k), mv_copy(&f->den), &c);
    return c;
}

// f linear in F with A, B and g rational; NULL, or why not
static const char* split_of(const Expr* e, const Found* found, Split* s) {
    char letter = param_spare_letter(e), name[2] = { letter, 0 };
    if (!letter) return "no letter left for the inverse function";
    Expr* lettered = param_with_letter(e, found->text, name);
    PFrac f;
    const char* why = NULL;
    bool ok = param_to_pfrac(lettered, &f, &why);
    free_expr(lettered);
    if (!ok) return why;
    bool linear = mv_degree(&f.den, letter) <= 0 && mv_degree(&f.num, letter) == 1;
    if (linear && !param_to_pfrac(found->node->fn_arg, &s->g, &why)) linear = false;
    if (linear) { s->a = letter_coeff(&f, letter, 0); s->b = letter_coeff(&f, letter, 1); s->node = found->node; }
    pq_free(&f);
    if (!linear) return why ? why : "an inverse function to a power other than 1, or in a denominator (with parameters)";
    return NULL;
}

// --- F' ---

typedef struct {
    PFrac factor;               // F' = factor, or factor/sqrt(radicand)
    PFrac radicand;
    bool root;
} Derivative;

static void derivative_free(Derivative* d) { pq_free(&d->factor); if (d->root) pq_free(&d->radicand); }

// c + sign·g²
static PFrac shifted_square(long c, const PFrac* g, int sign) {
    PFrac g2 = pq_mul(g, g), k = pq_const_si(c), out = pq_add(&k, &g2, sign);
    pq_free(&g2); pq_free(&k);
    return out;
}

static Derivative derivative_of(ExprType type, const PFrac* g) {
    PFrac dg = pq_derivative(g, 'x'), zero = pq_const_si(0);
    Derivative d = { { 0 }, { 0 }, type != EXPR_ATAN && type != EXPR_ATANH };
    if (!d.root) {                                      // atan: g'/(1 + g²), atanh: g'/(1 − g²)
        PFrac den = shifted_square(1, g, type == EXPR_ATAN ? 1 : -1);
        pq_div(&dg, &den, &d.factor);
        pq_free(&den);
    } else {
        d.factor = type == EXPR_ACOS ? pq_add(&zero, &dg, -1) : pq_copy(&dg);
        if (type == EXPR_ASIN || type == EXPR_ACOS) d.radicand = shifted_square(1, g, -1);
        else if (type == EXPR_ASINH) d.radicand = shifted_square(1, g, 1);
        else d.radicand = shifted_square(-1, g, 1);     // acosh: g² − 1
    }
    pq_free(&dg); pq_free(&zero);
    return d;
}

// A − G·g'/((1 − g)·(1 + g)) for atanh, the two factors written out for the rational integrator's hints
static Expr* atanh_rest(const Split* s, const PFrac* G) {
    PFrac dg = pq_derivative(&s->g, 'x'), one = pq_const_si(1), minus = pq_add(&one, &s->g, -1), plus = pq_add(&one, &s->g, 1), top = pq_mul(G, &dg);
    Expr* term = create_div(param_expr(top), create_mul(param_expr(minus), param_expr(plus)));
    pq_free(&dg); pq_free(&one);
    return pq_is_zero(&s->a) ? create_neg(term) : create_sub(param_expr(pq_copy(&s->a)), term);
}

// A − G·F', NULL for 0
static Expr* rest_of(const Split* s, const PFrac* G, const Derivative* d) {
    if (!d->root && s->node->type == EXPR_ATANH) return atanh_rest(s, G);
    PFrac gf = pq_mul(G, &d->factor);
    if (!d->root) {
        PFrac r = pq_add(&s->a, &gf, -1);
        pq_free(&gf);
        return pq_is_zero(&r) ? (pq_free(&r), NULL) : param_expr(r);
    }
    Expr* term = create_div(param_expr(gf), create_sqrt(param_expr(pq_copy(&d->radicand))));
    return pq_is_zero(&s->a) ? create_neg(term) : create_sub(param_expr(pq_copy(&s->a)), term);
}

// --- the answer ---

// p ≠ 0 added to out's conditions (copied, unless already there)
static void add_condition(ParamIntegral* out, const MPoly* p) {
    for (int i = 0; i < out->n_nonzero; i++) if (mv_eq(&out->nonzero[i], p)) return;
    out->nonzero = realloc(out->nonzero, (size_t)(out->n_nonzero + 1) * sizeof(MPoly));
    out->nonzero[out->n_nonzero++] = mv_copy(p);
}

// G = ∫ B as one fraction (one case, no ln or atan) into *G, its conditions into *conditions; NULL, or why not
static const char* cofactor_integral(const PFrac* b, const ParamAssumptions* assume, PFrac* G, ParamIntegral* conditions) {
    Expr* be = param_expr(pq_copy(b));
    bool ok = integrate_params_generic(be, assume, conditions);
    free_expr(be);
    if (!ok) return conditions->reason;
    const char* why = NULL;
    ok = conditions->n_cases == 1 && conditions->cases[0].n_signs == 0 && param_to_pfrac(conditions->cases[0].answer, G, &why);
    if (!ok) { free_param_integral(conditions); return "the cofactor of the inverse function does not integrate to a rational function (with parameters)"; }
    return NULL;
}

// whether e reads as the fraction 0
static bool is_zero_expr(const Expr* e) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e, &p, &why)) return false;
    bool zero = pq_is_zero(&p);
    pq_free(&p);
    return zero;
}

// out = ∫ rest (one case 0 when there is none), then G·F(g) added to every case (F(g) written from g, nothing when
// g = 0 and F(0) = 0)
static bool assemble(const Split* s, const PFrac* G, Expr* rest, const ParamAssumptions* assume, ParamIntegral* out) {
    if (rest && !integrate_params_generic(rest, assume, out)) return false;
    if (!rest) {
        out->cases = malloc(sizeof(ParamCase));
        out->cases[0] = (ParamCase){ NULL, 0, create_const(0) };
        out->n_cases = 1;
    }
    bool vanishes = pq_is_zero(&s->g) && s->node->type != EXPR_ACOS && s->node->type != EXPR_ACOSH;   // F(0) = 0
    for (int i = 0; i < out->n_cases && !vanishes; i++) {
        Expr* node = create_function(s->node->type, param_expr(pq_copy(&s->g)));
        Expr* term = create_mul(param_expr(pq_copy(G)), node), *old = out->cases[i].answer;
        bool zero = is_zero_expr(old);
        out->cases[i].answer = zero ? term : create_add(term, old);
        if (zero) free_expr(old);
    }
    return true;
}

const Expr* param_single_inverse(const Expr* e) {
    Found found = { NULL, NULL, false };
    find_inverse(e, &found);
    free(found.text);
    return found.several ? NULL : found.node;
}

// ∫ f by parts; false with out->reason
static bool by_parts(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    Found found = { NULL, NULL, false };
    find_inverse(e, &found);
    if (!found.node || found.several) { free(found.text); out->reason = "several inverse functions (with parameters)"; return false; }
    Split s;
    const char* why = split_of(e, &found, &s);
    free(found.text);
    if (why) { out->reason = why; return false; }
    PFrac G;
    ParamIntegral g_integral = { 0 };
    why = cofactor_integral(&s.b, assume, &G, &g_integral);
    if (why) { split_free(&s); out->reason = why; return false; }
    Derivative d = derivative_of(s.node->type, &s.g);
    Expr* rest = rest_of(&s, &G, &d);
    bool ok = assemble(&s, &G, rest, assume, out);
    for (int i = 0; ok && i < g_integral.n_nonzero; i++) add_condition(out, &g_integral.nonzero[i]);
    if (rest) free_expr(rest);
    derivative_free(&d); pq_free(&G); split_free(&s); free_param_integral(&g_integral);
    return ok;
}

bool integrate_inverse_params(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    if (by_parts(e, assume, out)) return true;
    const char* why = out->reason;                      // a power other than 1: u = F(L) for asin .. acosh
    *out = (ParamIntegral){ 0 };
    if (param_inverse_by_substitution(e, assume, out)) return true;
    *out = (ParamIntegral){ 0 };
    out->reason = why;
    return false;
}
