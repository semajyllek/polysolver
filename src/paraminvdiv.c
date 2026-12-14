// ∫ f dx when the derivative divides: f = F'(g)·h(F(g)) for one inverse function F, h rational in F^(1/q) (q the lcm
// of the denominators of F's exponents, at most MAX_DENOMINATOR):
//   ∫ f = ∫ h(u) du at u = F(g) = H(w) at w = F(g)^(1/q),   H = ∫ h(w^q)·q·w^(q−1) dw.
// F is read as w^q (F^(p/r) as w^(p·q/r)), and for asin, acos, asinh and acosh the root of F's radicand R (1 − g²,
// 1 + g², g² − 1) as a letter s; roots proportional to R are merged onto it first (paramratio.c), the ratio a locally
// constant factor of the answer. Then f/F' must be free of x and of s: asin(a·x)^(3/2)/sqrt(c − a²·c·x²) is
// (sqrt(c − a²·c·x²)/sqrt(1 − a²·x²))·w³·s/(a·s)... = w³/a, H = 2·w⁵/(5a). (F^(p/q))^... = F^(p'/q) holds for
// principal powers, so putting w back is exact wherever f is real.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_DENOMINATOR = 6 };

typedef struct {
    const Expr* node;           // F(g) as written
    char* text;                 // its printed form
    PFrac g;
    PFrac radicand;             // R, for asin .. acosh
    bool root;                  // F' has sqrt(R)
    long q;                     // F = w^q
    char w, s;                  // the letters for F^(1/q) and sqrt(R)
} Divides;

static void divides_free(Divides* d) {
    free(d->text);
    pq_free(&d->g);
    if (d->root) pq_free(&d->radicand);
}

// c + sign·g²
static PFrac shifted_square(long c, const PFrac* g, int sign) {
    PFrac g2 = pq_mul(g, g), k = pq_const_si(c), out = pq_add(&k, &g2, sign);
    pq_free(&g2); pq_free(&k);
    return out;
}

// whether e prints as the node
static bool is_node(const Expr* e, const Divides* d) {
    if (e->type != d->node->type) return false;
    char* t = expr_to_string(e);
    bool same = strcmp(t, d->text) == 0;
    free(t);
    return same;
}

// whether e reads as the fraction p
static bool reads_as(const Expr* e, const PFrac* p) {
    PFrac r;
    const char* why = NULL;
    if (!param_to_pfrac(e, &r, &why)) return false;
    bool same = pq_eq(&r, p);
    pq_free(&r);
    return same;
}

// a constant rational exponent (3/2 is parsed as a quotient) into *k; false otherwise
static bool constant_exponent(const Expr* e, Rational* k) {
    if (e->type == EXPR_CONST) { rat_set(k, &e->constant); return true; }
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e, &p, &why)) return false;
    bool ok = mv_is_const(&p.num) && mv_is_const(&p.den) && p.num.n <= 1;
    if (ok && p.num.n == 1) rat_div(k, &p.num.t[0].c, &p.den.t[0].c);
    else if (ok) rat_set_si(k, 0, 1);
    pq_free(&p);
    return ok;
}

// whether e is F^k (a power with a constant exponent, or sqrt(F) as k = 1/2), k into *k
static bool node_power(const Expr* e, const Divides* d, Rational* k) {
    if (e->type == EXPR_SQRT && is_node(e->fn_arg, d)) { rat_set_si(k, 1, 2); return true; }
    return e->type == EXPR_BINOP && e->binop.op == OP_POW && is_node(e->binop.left, d) && constant_exponent(e->binop.right, k);
}

// the lcm of the denominators of F's exponents into d->q; false when one passes MAX_DENOMINATOR
static bool denominators(const Expr* e, Divides* d) {
    Rational k;
    rat_init(&k);
    bool power = node_power(e, d, &k);
    long den = power ? mpz_get_si(mpq_denref(k.val)) : 1;
    rat_clear(&k);
    if (power) {
        mpz_t l;
        mpz_init_set_si(l, d->q);
        mpz_lcm_ui(l, l, (unsigned long)den);
        d->q = mpz_get_si(l);
        mpz_clear(l);
        return d->q <= MAX_DENOMINATOR;
    }
    switch (e->type) {
        case EXPR_BINOP: return denominators(e->binop.left, d) && denominators(e->binop.right, d);
        case EXPR_NEG: return denominators(e->operand, d);
        default: return true;
    }
}

// letter^k
static Expr* letter_power(char letter, long k) {
    char name[2] = { letter, 0 };
    Expr* v = create_var(name);
    return k == 1 ? v : create_pow(v, create_const(k));
}

// F^r as w^(r·q); false when r·q is not an integer
static bool lettered_power(const Rational* r, const Divides* d, Expr** out) {
    Rational m, q;
    rat_init(&m); rat_init(&q);
    mpq_set_si(q.val, d->q, 1);
    rat_mul(&m, r, &q);
    bool ok = mpz_cmp_ui(mpq_denref(m.val), 1) == 0;
    if (ok) *out = letter_power(d->w, mpz_get_si(mpq_numref(m.val)));
    rat_clear(&m); rat_clear(&q);
    return ok;
}

// R^(k/2) (sqrt(R) for k = 1) as s^k; NULL otherwise
static Expr* lettered_root(const Expr* e, const Divides* d) {
    if (!d->root) return NULL;
    if (e->type == EXPR_SQRT && reads_as(e->fn_arg, &d->radicand)) return letter_power(d->s, 1);
    Rational k;
    rat_init(&k);
    bool half = e->type == EXPR_BINOP && e->binop.op == OP_POW && constant_exponent(e->binop.right, &k) &&
                mpz_cmp_ui(mpq_denref(k.val), 2) == 0 && reads_as(e->binop.left, &d->radicand);
    Expr* out = half ? letter_power(d->s, mpz_get_si(mpq_numref(k.val))) : NULL;
    rat_clear(&k);
    return out;
}

// e with F^r → w^(r·q), F → w^q and R^(k/2) → s^k
static Expr* lettered(const Expr* e, const Divides* d) {
    Rational k;
    rat_init(&k);
    Expr* out = NULL;
    if (is_node(e, d)) out = letter_power(d->w, d->q);
    else if (node_power(e, d, &k)) lettered_power(&k, d, &out);
    rat_clear(&k);
    if (out || (out = lettered_root(e, d))) return out;
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, lettered(e->binop.left, d), lettered(e->binop.right, d));
        case EXPR_NEG: return create_neg(lettered(e->operand, d));
        default: return expr_copy(e);
    }
}

// 1/F'(g): (1 ± g²)/g' for atan and atanh, ±s/g' for the others
static Expr* reciprocal_derivative(const Divides* d) {
    Expr* dg = param_expr(pq_derivative(&d->g, 'x'));
    ExprType t = d->node->type;
    if (t == EXPR_ATAN || t == EXPR_ATANH) return create_div(param_expr(shifted_square(1, &d->g, t == EXPR_ATAN ? 1 : -1)), dg);
    Expr* up = letter_power(d->s, 1);
    return create_div(t == EXPR_ACOS ? create_neg(up) : up, dg);
}

// the letters, g and R for e's single inverse function; false otherwise
static bool divides_of(const Expr* e, Divides* d) {
    const Expr* node = param_single_inverse(e);
    const char* why = NULL;
    if (!node || !param_to_pfrac(node->fn_arg, &d->g, &why)) return false;
    d->node = node;
    d->text = expr_to_string(node);
    ExprType t = node->type;
    d->root = t != EXPR_ATAN && t != EXPR_ATANH;
    if (d->root) d->radicand = t == EXPR_ASINH ? shifted_square(1, &d->g, 1) : t == EXPR_ACOSH ? shifted_square(-1, &d->g, 1) : shifted_square(1, &d->g, -1);
    d->q = 1;
    d->w = param_spare_letter(e);
    char name[2] = { d->w, 0 };
    Expr* with_w = create_mul(expr_copy(e), create_var(name));
    d->s = d->w ? param_spare_letter(with_w) : 0;
    free_expr(with_w);
    if (d->w && d->s) return true;
    divides_free(d);
    return false;
}

// h(w^q)·q·w^(q−1) as an integrand in x (w → x); NULL when f/F' is not free of x and s
static Expr* integrand_in_w(const Expr* e, const Divides* d) {
    PFrac h;
    const char* why = NULL;
    Expr* quotient = create_mul(lettered(e, d), reciprocal_derivative(d));
    bool ok = param_to_pfrac(quotient, &h, &why);
    free_expr(quotient);
    if (!ok) return NULL;
    if (pq_has_x(&h) || mv_degree(&h.num, d->s) > 0 || mv_degree(&h.den, d->s) > 0) { pq_free(&h); return NULL; }
    MPoly one = mv_const_si(1), wq = mv_times_power(&one, d->w, (int)d->q - 1), k = mv_const_si(d->q), jacobian = mv_mul(&wq, &k);
    PFrac jac = pq_from_mp(jacobian), whole = pq_mul(&h, &jac);
    mv_free(&one); mv_free(&wq); mv_free(&k); pq_free(&jac); pq_free(&h);
    MPoly x = mv_var('x');
    Expr* in_w = param_expr(whole), *out = param_substitute(in_w, d->w, &x);
    free_expr(in_w); mv_free(&x);
    return out;
}

// F(g)^(1/q)
static Expr* w_back(const Divides* d) {
    if (d->q == 1) return expr_copy(d->node);
    Rational inv = rat_from_si(1, d->q);
    Expr* out = create_pow(expr_copy(d->node), create_const_rat(&inv));
    rat_clear(&inv);
    return out;
}

// F^(k/q) for an integer k: F^j when q | k, F alone for 1
static Expr* node_to(const Divides* d, long k) {
    if (k % d->q == 0) return k == d->q ? expr_copy(d->node) : create_pow(expr_copy(d->node), create_const(k / d->q));
    Rational r = rat_from_si(k, d->q);
    Expr* out = create_pow(expr_copy(d->node), create_const_rat(&r));
    rat_clear(&r);
    return out;
}

// e with (F^(1/q))^k written F^(k/q)
static Expr* folded(const Expr* e, const Divides* d, const char* back) {
    if (e->type == EXPR_BINOP && e->binop.op == OP_POW && e->binop.right->type == EXPR_CONST) {
        const Rational* k = &e->binop.right->constant;
        char* t = expr_to_string(e->binop.left);
        bool same = strcmp(t, back) == 0 && mpz_cmp_ui(mpq_denref(k->val), 1) == 0;
        free(t);
        if (same) return node_to(d, mpz_get_si(mpq_numref(k->val)));
    }
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, folded(e->binop.left, d, back), folded(e->binop.right, d, back));
        case EXPR_NEG: return create_neg(folded(e->operand, d, back));
        case EXPR_LN: return create_ln(folded(e->ln_arg, d, back));
        case EXPR_ATAN: case EXPR_ATANH: case EXPR_SQRT: return create_function(e->type, folded(e->fn_arg, d, back));
        default: return expr_copy(e);
    }
}

// ∫ e by w = F^(1/q) (e already merged); false otherwise
static bool divided(const Expr* e, Divides* d, const ParamAssumptions* assume, ParamIntegral* out) {
    if (!denominators(e, d)) return false;
    Expr* in_w = integrand_in_w(e, d);
    bool ok = in_w && integrate_params_generic(in_w, assume, out);
    if (in_w) free_expr(in_w);
    Expr* back = ok ? w_back(d) : NULL;
    char* text = back ? expr_to_string(back) : NULL;
    for (int i = 0; ok && i < out->n_cases; i++) {
        Expr* answer = param_subst_x(out->cases[i].answer, back), *tidy = folded(answer, d, text);
        free_expr(out->cases[i].answer); free_expr(answer);
        out->cases[i].answer = tidy;
    }
    free(text);
    if (back) free_expr(back);
    return ok;
}

bool param_inverse_divides(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    Divides d;
    if (!divides_of(e, &d)) return false;
    ParamMerge m = { NULL, NULL };
    bool merged = d.root && param_merge_onto(e, &d.radicand, &m);
    bool ok = divided(merged ? m.rewritten : e, &d, assume, out);
    if (ok && merged) param_merge_apply(&m, out);
    if (merged) param_merge_free(&m);
    if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; }
    divides_free(&d);
    return ok;
}
