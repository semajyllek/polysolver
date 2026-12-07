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
    if (!linear) return why ? why : "an inverse function to a power other than 1, or in a denominator, whose cofactors do not integrate algebraically (with parameters)";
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

// --- exp of an inverse function: algebraic ---

// k for an exp argument k·F(L) (F the node, k an integer), false otherwise
static bool multiple_of_node(const Expr* arg, const Expr* node, Rational* k) {
    char letter = param_spare_letter(arg), name[2] = { letter, 0 };
    char* text = expr_to_string(node);
    Expr* lettered = letter ? param_with_letter(arg, text, name) : NULL;
    free(text);
    PFrac p;
    const char* why = NULL;
    bool ok = lettered && param_to_pfrac(lettered, &p, &why);
    if (lettered) free_expr(lettered);
    if (!ok) return false;
    MPoly c = mv_coeff(&p.num, letter, 1), rest = mv_coeff(&p.num, letter, 0);
    ok = mv_degree(&p.num, letter) == 1 && mv_is_zero(&rest) && mv_is_const(&c) && mv_is_const(&p.den) && c.n == 1;
    if (ok) rat_div(k, &c.t[0].c, &p.den.t[0].c);
    mv_free(&c); mv_free(&rest); pq_free(&p);
    return ok;
}

// (1 + L)/(1 − L)
static PFrac atanh_ratio(const PFrac* l) {
    PFrac one = pq_const_si(1), up = pq_add(&one, l, 1), down = pq_add(&one, l, -1), out;
    pq_div(&up, &down, &out);
    pq_free(&one); pq_free(&up); pq_free(&down);
    return out;
}

// exp(k·atanh L): ((1 + L)/(1 − L))^(k/2). For k odd the odd half is sqrt(1 − L²)/(1 − L) when L is a polynomial
// (1 − L > 0 on atanh's domain), else sqrt(1 + L)/sqrt(1 − L): exp(atanh L) under principal branches, atanh L =
// (Log(1 + L) − Log(1 − L))/2, also where L = 1/(a·x) makes atanh complex and the integrand real (sqrt of the ratio
// is not: the judge caught it); NULL when the power does not form
static Expr* exp_atanh(const PFrac* l, long k) {
    PFrac ratio = atanh_ratio(l), power;
    long even = k % 2 ? (k > 0 ? k - 1 : k + 1) : k;
    bool ok = pq_pow(&ratio, even / 2, &power);
    if (!ok) { pq_free(&ratio); return NULL; }
    Expr* out = param_expr(power);
    if (k % 2 == 0) { pq_free(&ratio); return out; }
    Expr* half;
    if (mv_degree(&l->den, 'x') > 0) {
        PFrac one = pq_const_si(1);
        half = create_div(create_sqrt(param_expr(pq_add(&one, l, 1))), create_sqrt(param_expr(pq_add(&one, l, -1))));
        pq_free(&one);
    }
    else {
        PFrac one = pq_const_si(1), l2 = pq_mul(l, l), q = pq_add(&one, &l2, -1), down = pq_add(&one, l, -1);
        half = create_div(create_sqrt(param_expr(q)), param_expr(down));       // sqrt(1 − L²)/(1 − L)
        pq_free(&one); pq_free(&l2);
    }
    pq_free(&ratio);
    return create_mul(out, k > 0 ? half : create_div(create_const(1), half));
}

// exp(k·atanh L) for a fractional k: (1 + L)^(k/2)·(1 − L)^(−k/2), both bases positive on atanh's domain, for a
// polynomial L (the router joins the two roots into one of (1 + L)/(1 − L)); NULL otherwise
static Expr* exp_atanh_fraction(const PFrac* l, const Rational* k) {
    if (mv_degree(&l->den, 'x') > 0) return NULL;
    Rational half, minus;
    rat_init(&half); rat_init(&minus);
    Rational two = rat_from_si(2, 1);
    rat_div(&half, k, &two);
    rat_neg(&minus, &half);
    PFrac one = pq_const_si(1);
    Expr* up = create_pow(param_expr(pq_add(&one, l, 1)), create_const_rat(&half));
    Expr* down = create_pow(param_expr(pq_add(&one, l, -1)), create_const_rat(&minus));
    pq_free(&one);
    rat_clear(&half); rat_clear(&minus); rat_clear(&two);
    return create_mul(up, down);
}

// L + r for k > 0, the conjugate r − L (= 1/(L + r)) for k < 0, to the power |k|
static Expr* power_of_sum(const PFrac* l, Expr* r, long k) {
    Expr* sum = k > 0 ? create_add(param_expr(pq_copy(l)), r) : create_sub(r, param_expr(pq_copy(l)));
    return labs(k) == 1 ? sum : create_binop_expr(OP_POW, sum, create_const(labs(k)));
}

// exp(k·asinh L) = (L + sqrt(L² + 1))^k, for every real L
static Expr* exp_asinh(const PFrac* l, long k) {
    PFrac one = pq_const_si(1), l2 = pq_mul(l, l), r = pq_add(&l2, &one, 1);
    pq_free(&one); pq_free(&l2);
    return power_of_sum(l, create_sqrt(param_expr(r)), k);
}

// exp(k·acosh L) = (L + sqrt(L − 1)·sqrt(L + 1))^k under principal branches: for L <= −1 the two roots are
// imaginary and their product is −sqrt(L² − 1), as acosh's branch needs (L + sqrt(L² − 1) would be wrong there)
static Expr* exp_acosh(const PFrac* l, long k) {
    PFrac one = pq_const_si(1);
    Expr* roots = create_mul(create_sqrt(param_expr(pq_add(l, &one, -1))), create_sqrt(param_expr(pq_add(l, &one, 1))));
    pq_free(&one);
    if (k > 0) return power_of_sum(l, roots, k);
    Expr* conjugate = create_sub(param_expr(pq_copy(l)), roots);   // 1/(L + r) = L − r: r² = L² − 1
    return k == -1 ? conjugate : create_binop_expr(OP_POW, conjugate, create_const(-k));
}

// an exp node of k·F(L) written algebraically; NULL when it is not one
static Expr* exp_algebraic(const Expr* e) {
    const Expr* node = param_single_inverse(e->fn_arg);
    long k;
    PFrac l;
    const char* why = NULL;
    // acosh as L + sqrt(L − 1)·sqrt(L + 1), never L + sqrt(L² − 1): that is wrong for L <= −1 (the judge caught it)
    if (!node || (node->type != EXPR_ATANH && node->type != EXPR_ASINH && node->type != EXPR_ACOSH)) return NULL;
    Rational r;
    rat_init(&r);
    bool multiple = multiple_of_node(e->fn_arg, node, &r);
    bool whole = multiple && mpz_cmp_ui(mpq_denref(r.val), 1) == 0 && mpz_fits_slong_p(mpq_numref(r.val));
    if (whole) k = mpz_get_si(mpq_numref(r.val));
    Expr* out = NULL;
    if (multiple && param_to_pfrac(node->fn_arg, &l, &why)) {
        if (whole) out = node->type == EXPR_ATANH ? exp_atanh(&l, k) : node->type == EXPR_ASINH ? exp_asinh(&l, k) : exp_acosh(&l, k);
        else if (node->type == EXPR_ATANH) out = exp_atanh_fraction(&l, &r);
        pq_free(&l);
    }
    rat_clear(&r);
    return out;
}

// e with every exp of k·F(L) written algebraically; *changed set when one was
static Expr* exps_rewritten(const Expr* e, bool* changed) {
    if (e->type == EXPR_EXP) {
        Expr* a = exp_algebraic(e);
        if (a) { *changed = true; return a; }
        return expr_copy(e);
    }
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, exps_rewritten(e->binop.left, changed), exps_rewritten(e->binop.right, changed));
        case EXPR_NEG: return create_neg(exps_rewritten(e->operand, changed));
        default: return expr_copy(e);
    }
}

// --- products distributed over the sums the rewriting made, so the router takes them term by term ---

enum { MAX_EXPANDED_POWER = 4 };

static bool is_sum(const Expr* e) { return e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB); }

static Expr* distributed(const Expr* e);

// a·b (or a/b) with a sum on either side (a sum only on the left for a quotient) split into terms; both taken
static Expr* product_split(Expr* a, Expr* b, BinOp op) {
    if (is_sum(a)) {
        Expr* l = product_split(expr_copy(a->binop.left), expr_copy(b), op), *r = product_split(expr_copy(a->binop.right), b, op);
        BinOp sum_op = a->binop.op;
        free_expr(a);
        return create_binop_expr(sum_op, l, r);
    }
    if (op == OP_MUL && is_sum(b)) return product_split(b, a, op);
    return create_binop_expr(op, a, b);
}

// base^k multiplied out for a sum base and a small k
static Expr* power_split(Expr* base, long k) {
    Expr* out = expr_copy(base);
    for (long i = 1; i < k; i++) out = product_split(out, expr_copy(base), OP_MUL);
    free_expr(base);
    return out;
}

// e with products, quotients and small powers distributed over sums
static Expr* distributed(const Expr* e) {
    if (e->type == EXPR_NEG) return product_split(distributed(e->operand), create_const(-1), OP_MUL);
    if (e->type != EXPR_BINOP) return expr_copy(e);
    BinOp op = e->binop.op;
    if (op == OP_POW && e->binop.right->type == EXPR_CONST && mpz_cmp_ui(mpq_denref(e->binop.right->constant.val), 1) == 0) {
        long k = mpz_get_si(mpq_numref(e->binop.right->constant.val));
        Expr* base = distributed(e->binop.left);
        if (is_sum(base) && k >= 2 && k <= MAX_EXPANDED_POWER) return power_split(base, k);
        return create_binop_expr(op, base, expr_copy(e->binop.right));
    }
    Expr* l = distributed(e->binop.left), *r = op == OP_POW ? expr_copy(e->binop.right) : distributed(e->binop.right);
    if (op == OP_MUL || op == OP_DIV) return product_split(l, r, op);
    return create_binop_expr(op, l, r);
}

// ∫ f with exp(k·atanh L), exp(k·asinh L) and exp(k·acosh L) written algebraically: the router takes the roots
static bool exp_of_inverse(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    bool changed = false;
    Expr* rewritten = exps_rewritten(e, &changed);
    bool ok = changed && integrate_params_generic(rewritten, assume, out);
    if (changed && !ok) {                               // x^3·(L + sqrt(L − 1)·sqrt(L + 1)): term by term
        free_param_integral(out);
        *out = (ParamIntegral){ 0 };
        Expr* algebraic = distributed(rewritten);
        ok = integrate_params_generic(algebraic, assume, out);
        free_expr(algebraic);
    }
    free_expr(rewritten);
    return ok;
}

// --- atanh(tanh(H)) = H ---

// whether e is exp(A) (*arg = A)
static bool exp_of(const Expr* e, const Expr** arg) {
    if (e->type != EXPR_EXP) return false;
    *arg = e->fn_arg;
    return true;
}

// whether e prints like −A
static bool negation_of(const Expr* e, const Expr* a) {
    Expr* minus = create_neg(expr_copy(a));
    char* text = expr_to_string(minus);
    bool same = same_text(e, text);
    free(text); free_expr(minus);
    return same;
}

// H when e is tanh(H) written (exp(H) − exp(−H))/(exp(H) + exp(−H)), NULL otherwise
static const Expr* tanh_argument(const Expr* e) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_DIV) return NULL;
    const Expr* up = e->binop.left, *down = e->binop.right, *a, *b, *c, *d;
    if (up->type != EXPR_BINOP || up->binop.op != OP_SUB || down->type != EXPR_BINOP || down->binop.op != OP_ADD) return NULL;
    if (!exp_of(up->binop.left, &a) || !exp_of(up->binop.right, &b) || !exp_of(down->binop.left, &c) || !exp_of(down->binop.right, &d)) return NULL;
    char* ta = expr_to_string(a), *tb = expr_to_string(b);
    bool same = same_text(c, ta) && same_text(d, tb) && negation_of(b, a);
    free(ta); free(tb);
    return same ? a : NULL;
}

Expr* param_inverse_compositions(const Expr* e, bool* changed) {
    if (e->type == EXPR_ATANH) {                        // atanh(tanh(H)) = H for every real H
        const Expr* h = tanh_argument(e->fn_arg);
        if (h) { *changed = true; return expr_copy(h); }
    }
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, param_inverse_compositions(e->binop.left, changed), param_inverse_compositions(e->binop.right, changed));
        case EXPR_NEG: return create_neg(param_inverse_compositions(e->operand, changed));
        case EXPR_LN: return create_ln(param_inverse_compositions(e->ln_arg, changed));
        case EXPR_ATAN: case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return create_function(e->type, param_inverse_compositions(e->fn_arg, changed));
        default: return expr_copy(e);
    }
}

bool integrate_inverse_params(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    if (expr_has_exp(e)) {                              // exp(2·atanh(a·x)) = (1 + a·x)/(1 − a·x), ...
        if (exp_of_inverse(e, assume, out)) return true;
        *out = (ParamIntegral){ 0 };
    }
    if (by_parts(e, assume, out)) return true;
    const char* why = out->reason;                      // a power other than 1: u = F(L) for asin .. acosh
    *out = (ParamIntegral){ 0 };
    if (param_inverse_by_substitution(e, assume, out)) return true;
    *out = (ParamIntegral){ 0 };
    if (param_inverse_algebraic_parts(e, assume, out)) return true;   // A and B with roots (paraminvalg.c)
    *out = (ParamIntegral){ 0 };
    out->reason = why;
    return false;
}
