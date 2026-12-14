// The algebraic rules of --simplify: constants of integration, products folded into roots, polynomials in powers of a
// linear base. Each returns the whole answer rewritten (NULL when nothing changes); the driver judges it.
#include "answerrules.h"
#include "answersimp.h"
#include "paramexpr.h"
#include "paramint.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_ROOTS = 8, MAX_OTHERS = 16 };

// --- helpers ---

bool answer_has_x(const Expr* e) {
    switch (e->type) {
        case EXPR_VAR: return true;
        case EXPR_PFRAC: return pq_has_x(e->pfrac);
        case EXPR_POLY: return polynomial_degree(e->poly) > 0;
        case EXPR_RATIONAL_FN: return true;
        case EXPR_BINOP: return answer_has_x(e->binop.left) || answer_has_x(e->binop.right);
        case EXPR_NEG: return answer_has_x(e->operand);
        case EXPR_LN: return answer_has_x(e->ln_arg);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return answer_has_x(e->fn_arg);
        case EXPR_ROOTSUM: return true;
        default: return false;
    }
}

// whether e has no function, root or fractional power (a fraction in the letters, unless it divides by zero)
bool answer_is_plain(const Expr* e) {
    switch (e->type) {
        case EXPR_CONST: case EXPR_VAR: case EXPR_PARAM: case EXPR_PFRAC: case EXPR_POLY: case EXPR_RATIONAL_FN: return true;
        case EXPR_NEG: return answer_is_plain(e->operand);
        case EXPR_BINOP:
            if (e->binop.op == OP_POW && (e->binop.right->type != EXPR_CONST || mpz_cmp_ui(mpq_denref(e->binop.right->constant.val), 1) != 0)) return false;
            return answer_is_plain(e->binop.left) && (e->binop.op == OP_POW || answer_is_plain(e->binop.right));
        default: return false;
    }
}

// e with its children mapped first, then node() given the rebuilt node (it returns a replacement or NULL)
Expr* answer_map(const Expr* e, Expr* (*node)(const Expr* rebuilt, const RuleContext* c), const RuleContext* c, bool* changed) {
    Expr* rebuilt;
    switch (e->type) {
        case EXPR_BINOP: rebuilt = create_binop_expr(e->binop.op, answer_map(e->binop.left, node, c, changed), answer_map(e->binop.right, node, c, changed)); break;
        case EXPR_NEG: rebuilt = create_neg(answer_map(e->operand, node, c, changed)); break;
        case EXPR_LN: rebuilt = create_ln(answer_map(e->ln_arg, node, c, changed)); break;
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES:
            rebuilt = create_function(e->type, answer_map(e->fn_arg, node, c, changed)); break;
        default: rebuilt = expr_copy(e); break;
    }
    Expr* replaced = node(rebuilt, c);
    if (!replaced) return rebuilt;
    free_expr(rebuilt);
    *changed = true;
    return replaced;
}

// e as a fraction in x and the parameters when it has no root or function; false otherwise
static bool rational_of(const Expr* e, PFrac* out) {
    const char* why = NULL;
    return !param_has_root(e) && param_to_pfrac(e, out, &why);
}

// the primitive part of a polynomial in x: its content in the parameters (and number) divided out
static MPoly x_primitive(const MPoly* p) {
    MPoly content = mv_content(p, 'x'), q;
    if (!mv_divexact(p, &content, &q)) q = mv_copy(p);
    mv_free(&content);
    return q;
}

// --- the context: the integrand's linear factors ---

// a linear p's primitive part, or a square L² written expanded's L, as a base
static void add_base(RuleContext* c, const MPoly* p) {
    long degree = mv_degree(p, 'x');
    if ((degree != 1 && degree != 2) || c->n_bases == MAX_BASES) return;
    MPoly primitive = x_primitive(p), root;
    if (degree == 2) {                                  // (a + b·x)² as a² + 2ab·x + b²·x²
        bool square = mv_sqrt(&primitive, &root);
        mv_free(&primitive);
        if (!square) return;
        primitive = x_primitive(&root);
        mv_free(&root);
    }
    PFrac b = pq_from_mp(primitive);
    for (int i = 0; i < c->n_bases; i++) if (pq_eq(&c->bases[i], &b)) { pq_free(&b); return; }
    c->bases[c->n_bases++] = b;
}

void answer_collect_bases(RuleContext* c, const Expr* e) {
    PFrac f;
    if (rational_of(e, &f)) { add_base(c, &f.num); add_base(c, &f.den); pq_free(&f); }
    switch (e->type) {
        case EXPR_BINOP: answer_collect_bases(c, e->binop.left); answer_collect_bases(c, e->binop.right); return;
        case EXPR_NEG: answer_collect_bases(c, e->operand); return;
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: answer_collect_bases(c, e->fn_arg); return;
        case EXPR_LN: answer_collect_bases(c, e->ln_arg); return;
        default: return;
    }
}

RuleContext rule_context(const Expr* integrand) {
    RuleContext c = { .n_bases = 0 };
    if (integrand) answer_collect_bases(&c, integrand);
    c.product = integrand ? answer_product(integrand) : NULL;
    return c;
}

void free_rule_context(RuleContext* c) {
    for (int i = 0; i < c->n_bases; i++) pq_free(&c->bases[i]);
    c->n_bases = 0;
    c->product = NULL;                                  // remembered by answerpower.c, not owned
}

// --- constants: additive terms free of x dropped, ln|c·u| → ln|u| ---

// ln(abs(u)) with u's content free of x divided out (a constant change); NULL when there is none
static Expr* ln_without_content(const Expr* ln) {
    PFrac u;
    if (ln->type != EXPR_LN || !rational_of(ln->ln_arg, &u)) return NULL;
    bool content = pq_has_x(&u);
    MPoly num = x_primitive(&u.num), den = x_primitive(&u.den);
    content = content && (!mv_eq(&num, &u.num) || !mv_eq(&den, &u.den));
    pq_free(&u);
    if (!content) { mv_free(&num); mv_free(&den); return NULL; }
    PFrac v;
    pq_make(num, den, &v);
    return create_ln(param_expr(v));
}

// a term k·ln|c·u| (k free of x) with the content dropped; NULL when it is not one
static Expr* term_without_log_content(const Expr* t) {
    if (t->type == EXPR_LN) return ln_without_content(t);
    if (t->type == EXPR_NEG) { Expr* inner = term_without_log_content(t->operand); return inner ? create_neg(inner) : NULL; }
    if (t->type != EXPR_BINOP || (t->binop.op != OP_MUL && t->binop.op != OP_DIV)) return NULL;
    bool left_ln = answer_has_x(t->binop.left), right_ln = answer_has_x(t->binop.right);
    if (left_ln && !right_ln) { Expr* l = term_without_log_content(t->binop.left); return l ? create_binop_expr(t->binop.op, l, expr_copy(t->binop.right)) : NULL; }
    if (right_ln && !left_ln && t->binop.op == OP_MUL) { Expr* r = term_without_log_content(t->binop.right); return r ? create_mul(expr_copy(t->binop.left), r) : NULL; }
    return NULL;
}

// the sum without its x-free terms and with log contents dropped; *changed when something was
static Expr* sum_without_constants(const Expr* e, bool* changed, bool* empty) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB)) {
        bool le = false, re = false;
        Expr* l = sum_without_constants(e->binop.left, changed, &le), *r = sum_without_constants(e->binop.right, changed, &re);
        *empty = le && re;
        if (le) { free_expr(l); return e->binop.op == OP_SUB ? create_neg(r) : r; }
        if (re) { free_expr(r); return l; }
        return create_binop_expr(e->binop.op, l, r);
    }
    if (!answer_has_x(e)) { *changed = true; *empty = true; return create_const(0); }
    *empty = false;
    Expr* t = term_without_log_content(e);
    if (t) { *changed = true; return t; }
    return expr_copy(e);
}

Expr* rule_constants(const Expr* e, const RuleContext* c) {
    (void)c;
    bool changed = false, empty = false;
    Expr* out = sum_without_constants(e, &changed, &empty);
    if (!changed || empty) { free_expr(out); return NULL; }
    return out;
}

// --- products: rational factors joined and folded into roots ---

typedef struct {
    PFrac rational;
    PFrac base[MAX_ROOTS];
    Rational power[MAX_ROOTS];
    int n_roots;
    Expr* up[MAX_OTHERS], *down[MAX_OTHERS];            // other factors, over and under
    int n_up, n_down;
    bool failed;
    bool with_params;                                   // roots of the parameters collected too, not left as others
    bool params_folded;                                 // one of them took a power of its base
} Factors;

// a root node: sqrt(B), B^(p/q), sqrt(B)^n; its base and exponent
static bool root_of(const Expr* e, PFrac* base, Rational* k) {
    if (e->type == EXPR_SQRT && rational_of(e->fn_arg, base)) { rat_set_si(k, 1, 2); return true; }
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW || e->binop.right->type != EXPR_CONST) return false;
    const Rational* q = &e->binop.right->constant;
    if (e->binop.left->type == EXPR_SQRT && mpz_cmp_ui(mpq_denref(q->val), 1) == 0 && rational_of(e->binop.left->fn_arg, base)) {
        Rational half = rat_from_si(1, 2);
        rat_mul(k, q, &half);
        rat_clear(&half);
        return true;
    }
    if (mpz_cmp_ui(mpq_denref(q->val), 1) == 0 || !rational_of(e->binop.left, base)) return false;
    rat_set(k, q);
    return true;
}

static void add_root(Factors* f, PFrac base, const Rational* k, int sign) {
    Rational sk;
    rat_init(&sk);
    rat_set(&sk, k);
    if (sign < 0) rat_neg(&sk, &sk);
    for (int i = 0; i < f->n_roots; i++)
        if (pq_eq(&f->base[i], &base)) { rat_add(&f->power[i], &f->power[i], &sk); pq_free(&base); rat_clear(&sk); return; }
    if (f->n_roots == MAX_ROOTS || pq_is_zero(&base)) { f->failed = true; pq_free(&base); rat_clear(&sk); return; }   // x-free: with_params only
    f->base[f->n_roots] = base;
    rat_init(&f->power[f->n_roots]);
    rat_set(&f->power[f->n_roots++], &sk);
    rat_clear(&sk);
}

static void add_other(Factors* f, const Expr* e, int sign) {
    if (sign > 0 && f->n_up < MAX_OTHERS) f->up[f->n_up++] = expr_copy(e);
    else if (sign < 0 && f->n_down < MAX_OTHERS) f->down[f->n_down++] = expr_copy(e);
    else f->failed = true;
}

static void multiply_rational(Factors* f, const PFrac* r, int sign) {
    PFrac next;
    if (sign > 0) next = pq_mul(&f->rational, r);
    else if (!pq_div(&f->rational, r, &next)) { f->failed = true; return; }
    pq_free(&f->rational);
    f->rational = next;
}

static void collect_factors(Factors* f, const Expr* e, int sign) {
    if (f->failed) return;
    PFrac r, base;
    Rational k;
    if (e->type == EXPR_BINOP && e->binop.op == OP_MUL) { collect_factors(f, e->binop.left, sign); collect_factors(f, e->binop.right, sign); return; }
    if (e->type == EXPR_BINOP && e->binop.op == OP_DIV) { collect_factors(f, e->binop.left, sign); collect_factors(f, e->binop.right, -sign); return; }
    if (e->type == EXPR_NEG) { PFrac m = pq_const_si(-1); multiply_rational(f, &m, 1); pq_free(&m); collect_factors(f, e->operand, sign); return; }
    if (rational_of(e, &r)) { multiply_rational(f, &r, sign); pq_free(&r); return; }
    rat_init(&k);
    bool root = root_of(e, &base, &k);
    if (root && !pq_has_x(&base) && !(f->with_params && pq_has_params(&base))) { pq_free(&base); f->failed = true; }   // numbers stay surds
    else if (root) add_root(f, base, &k, sign);
    else add_other(f, e, sign);
    rat_clear(&k);
}

static void free_factors(Factors* f) {
    pq_free(&f->rational);
    for (int i = 0; i < f->n_roots; i++) { pq_free(&f->base[i]); rat_clear(&f->power[i]); }
    for (int i = 0; i < f->n_up; i++) free_expr(f->up[i]);
    for (int i = 0; i < f->n_down; i++) free_expr(f->down[i]);
}

// how often the polynomial p divides by b (0 for a number b)
static long divisions(const MPoly* p, const MPoly* b) {
    long times = 0;
    MPoly cur = mv_copy(p), q;
    while (!mv_is_const(b) && !mv_is_zero(&cur) && mv_divexact(&cur, b, &q)) { mv_free(&cur); cur = q; times++; }
    mv_free(&cur);
    return times;
}

// the rational part's powers of a polynomial root base B (den 1) moved into the root: B^k·B^q = B^(k+q)
static void fold_root(Factors* f, int i) {
    const PFrac* b = &f->base[i];
    if (!mv_is_const(&b->den) || !rat_is_one(&b->den.t[0].c)) return;
    long up = divisions(&f->rational.num, &b->num), down = divisions(&f->rational.den, &b->num), k = up - down;
    if (!k) return;
    f->params_folded = f->params_folded || !pq_has_x(b);
    PFrac bk, next;
    pq_pow(b, labs(k), &bk);
    if (k > 0) pq_div(&f->rational, &bk, &next);
    else next = pq_mul(&f->rational, &bk);
    pq_free(&f->rational); pq_free(&bk);
    f->rational = next;
    Rational kk = rat_from_si(k, 1);
    rat_add(&f->power[i], &f->power[i], &kk);
    rat_clear(&kk);
}

// B^|k| as an expression: sqrt(B) for 1/2, B^(p/q) otherwise
static Expr* root_expr(const PFrac* b, const Rational* k) {
    Rational m;
    rat_init(&m);
    rat_abs(&m, k);
    Expr* base = param_expr(pq_copy(b)), *out;
    Rational half = rat_from_si(1, 2), one = rat_from_si(1, 1);
    if (rat_eq(&m, &half)) out = create_sqrt(base);
    else if (rat_eq(&m, &one)) out = base;
    else out = create_pow(base, create_const_rat(&m));
    rat_clear(&m); rat_clear(&half); rat_clear(&one);
    return out;
}

static Expr* times(Expr* a, Expr* b) { return a ? create_mul(a, b) : b; }

// the product rebuilt: rational · roots up · others up / (roots down · others down)
static Expr* rebuilt_product(Factors* f) {
    Expr* up = NULL, *down = NULL;
    PFrac one = pq_const_si(1), minus = pq_const_si(-1);
    bool negative = pq_eq(&f->rational, &minus), unit = pq_eq(&f->rational, &one) || negative;
    if (!unit) up = param_expr(pq_copy(&f->rational));
    pq_free(&one); pq_free(&minus);
    for (int i = 0; i < f->n_roots; i++) {
        if (rat_is_zero(&f->power[i])) continue;
        Expr* r = root_expr(&f->base[i], &f->power[i]);
        if (rat_is_negative(&f->power[i])) down = times(down, r);
        else up = times(up, r);
    }
    for (int i = 0; i < f->n_up; i++) { up = times(up, f->up[i]); f->up[i] = NULL; }
    for (int i = 0; i < f->n_down; i++) { down = times(down, f->down[i]); f->down[i] = NULL; }
    f->n_up = f->n_down = 0;
    Expr* out = down ? create_div(up ? up : create_const(1), down) : (up ? up : create_const(1));
    return negative ? create_neg(out) : out;
}

static bool is_product(const Expr* e) {
    return (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) || e->type == EXPR_NEG;
}

// whether e reads as a root (sqrt(B), B^(p/q), sqrt(B)^n), by shape only
static bool root_shaped(const Expr* e) {
    if (e->type == EXPR_SQRT) return true;
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW || e->binop.right->type != EXPR_CONST) return false;
    return e->binop.left->type == EXPR_SQRT || mpz_cmp_ui(mpq_denref(e->binop.right->constant.val), 1) != 0;
}

// the factors of a product that could join others (fractions, roots, a sign), by shape: below two nothing joins; a
// fraction written as a sum or quotient counts twice (alone it may still read shorter as one fraction)
static int joinable_factors(const Expr* e) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) return joinable_factors(e->binop.left) + joinable_factors(e->binop.right);
    if (e->type == EXPR_NEG) return 1 + joinable_factors(e->operand);
    if (answer_is_plain(e)) return e->type == EXPR_BINOP && e->binop.op != OP_POW ? 2 : 1;
    return root_shaped(e);
}

// the product rebuilt from its factors (roots of the parameters among them when with_params): NULL when it fails, or
// with with_params when no such root took a power of its base
static Expr* joined_product(const Expr* e, bool with_params) {
    Factors f = { .rational = pq_const_si(1), .with_params = with_params };
    collect_factors(&f, e, 1);
    Expr* out = NULL;
    if (!f.failed) {
        for (int i = 0; i < f.n_roots; i++) fold_root(&f, i);
        if (!with_params || f.params_folded) out = rebuilt_product(&f);
    }
    free_factors(&f);
    return out;
}

// out when it is shorter than best (both taken; the shorter kept, NULL for none)
static Expr* shorter_of(Expr* best, Expr* out, int* cost) {
    if (!out) return best;
    int k = answer_cost(out);
    if (k >= *cost) { free_expr(out); return best; }
    if (best) free_expr(best);
    *cost = k;
    return out;
}

// a product with its factors joined and folded, when that is shorter; NULL otherwise
static Expr* product_node(const Expr* e, const RuleContext* c) {
    (void)c;
    if (!is_product(e) || joinable_factors(e) < 2) return NULL;
    int cost = answer_cost(e);
    return shorter_of(NULL, joined_product(e, false), &cost);
}

// the same with roots of the parameters joined, only when a power of their base folds in ((−c − d)/sqrt(c + d) =
// −sqrt(c + d)); a rule of its own after the root ratios are taken into logs, whose shape it would break
static Expr* parameter_root_node(const Expr* e, const RuleContext* c) {
    (void)c;
    if (!is_product(e) || joinable_factors(e) < 2) return NULL;
    int cost = answer_cost(e);
    return shorter_of(NULL, joined_product(e, true), &cost);
}

Expr* rule_products(const Expr* e, const RuleContext* c) {
    bool changed = false;
    Expr* out = answer_map(e, product_node, c, &changed);
    if (!changed) { free_expr(out); return NULL; }
    return out;
}

Expr* rule_parameter_roots(const Expr* e, const RuleContext* c) {
    bool changed = false;
    Expr* out = answer_map(e, parameter_root_node, c, &changed);
    if (!changed) { free_expr(out); return NULL; }
    return out;
}

// --- polynomials in powers of a linear base ---

// how often the polynomial p divides by b (0 for a number b); p divided by it as often when out is set
static long divided_by(MPoly* p, const MPoly* b) {
    long times = 0;
    MPoly q;
    while (!mv_is_const(b) && !mv_is_zero(p) && mv_divexact(p, b, &q)) { mv_free(p); *p = q; times++; }
    return times;
}

// a coefficient in its shorter form, factored or not (taken)
static Expr* coefficient_expr(PFrac c) {
    Expr* f = answer_factored(&c), *plain = param_expr(c);
    if (f && answer_cost(f) < answer_cost(plain)) { free_expr(plain); return f; }
    if (f) free_expr(f);
    return plain;
}

// N(x)/(κ·L^m) = Σ c_k·L^(k−m) for L = q + r·x: Q(y) = r^d·N((y − q)/r), c_k = Q_k/(r^d·κ); NULL when the
// denominator's x part is not a power of L
Expr* answer_in_powers(const PFrac* f, const PFrac* base) {
    MPoly kappa = mv_copy(&f->den);
    long m = divided_by(&kappa, &base->num);
    if (mv_degree(&kappa, 'x') > 0) { mv_free(&kappa); return NULL; }
    int d = mv_degree(&f->num, 'x');
    MPoly q = mv_coeff(&base->num, 'x', 0), r = mv_coeff(&base->num, 'x', 1), one = mv_const_si(1);
    MPoly y = mv_times_power(&one, 'x', 1), shifted = mv_add(&y, &q, -1), rd = mv_pow(&r, (unsigned)d), sum = mv_zero();
    for (int i = 0; i <= d; i++) {                      // Σ n_i·(y − q)^i·r^(d − i)
        MPoly ni = mv_coeff(&f->num, 'x', i), si = mv_pow(&shifted, (unsigned)i), ri = mv_pow(&r, (unsigned)(d - i));
        MPoly t1 = mv_mul(&ni, &si), t2 = mv_mul(&t1, &ri), s2 = mv_add(&sum, &t2, 1);
        mv_free(&ni); mv_free(&si); mv_free(&ri); mv_free(&t1); mv_free(&t2); mv_free(&sum);
        sum = s2;
    }
    Expr* out = NULL;
    for (int k = d; k >= 0; k--) {
        MPoly ck = mv_coeff(&sum, 'x', k), den = mv_mul(&rd, &kappa);
        if (mv_is_zero(&ck)) { mv_free(&ck); mv_free(&den); continue; }
        PFrac coeff;
        pq_make(ck, den, &coeff);
        long j = k - m;                                 // L^j, j < 0 below
        Expr* power = j == 0 ? NULL : labs(j) == 1 ? param_expr(pq_copy(base)) : create_pow(param_expr(pq_copy(base)), create_const(labs(j)));
        PFrac one = pq_const_si(1), minus = pq_const_si(-1);
        int unit = !power ? 0 : pq_eq(&coeff, &one) ? 1 : pq_eq(&coeff, &minus) ? -1 : 0;   // ±1·L^j: no coefficient
        pq_free(&one); pq_free(&minus);
        Expr* term;
        if (unit) {
            pq_free(&coeff);
            term = j > 0 ? power : create_div(create_const(1), power);
            if (unit < 0) term = create_neg(term);
        } else {
            Expr* ce = coefficient_expr(coeff);
            term = !power ? ce : j > 0 ? create_mul(ce, power) : create_div(ce, power);
        }
        out = out ? create_add(out, term) : term;
    }
    mv_free(&kappa); mv_free(&q); mv_free(&r); mv_free(&one); mv_free(&y); mv_free(&shifted); mv_free(&rd); mv_free(&sum);
    return out ? out : create_const(0);
}

bool answer_slope_known(const PFrac* base, const RuleContext* c) {
    MPoly r = mv_coeff(&base->num, 'x', 1);
    bool known = mv_is_const(&r) || answer_known_nonzero(&r, c->nonzero, c->n_nonzero);
    mv_free(&r);
    return known;
}

// a polynomial part (degree >= 2 in x, a denominator free of x) in powers of the base that prints shortest
static Expr* polynomial_node(const Expr* e, const RuleContext* c) {
    PFrac f;                                            // a fraction node with parameters, or a POLY / RATIONAL_FN without
    bool node = e->type == EXPR_PFRAC || e->type == EXPR_POLY || e->type == EXPR_RATIONAL_FN;
    if (!node || !rational_of(e, &f)) return NULL;
    if (mv_degree(&f.num, 'x') < 2) { pq_free(&f); return NULL; }
    Expr* best = NULL;
    int cost = answer_cost(e);
    for (int i = 0; i < c->n_bases; i++) {
        Expr* t = answer_slope_known(&c->bases[i], c) ? answer_in_powers(&f, &c->bases[i]) : NULL;   // it divides by the slope
        if (!t) continue;
        int n = answer_cost(t);
        if (n < cost) { if (best) free_expr(best); best = t; cost = n; }
        else free_expr(t);
    }
    pq_free(&f);
    return best;
}

Expr* rule_linear_bases(const Expr* e, const RuleContext* c) {
    if (c->n_bases == 0) return NULL;
    bool changed = false;
    Expr* out = answer_map(e, polynomial_node, c, &changed);
    if (!changed) { free_expr(out); return NULL; }
    return out;
}

// --- a sum's rational terms joined ---

static bool is_sum(const Expr* e) { return e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB); }

// the rational terms of a sum added into *total, the others into *rest (signs kept); how many were rational
static int split_sum(const Expr* e, int sign, PFrac* total, Expr** rest) {
    if (is_sum(e)) return split_sum(e->binop.left, sign, total, rest) + split_sum(e->binop.right, e->binop.op == OP_SUB ? -sign : sign, total, rest);
    PFrac r;
    if (answer_has_x(e) && rational_of(e, &r)) {
        PFrac next = pq_add(total, &r, sign);
        pq_free(total); pq_free(&r);
        *total = next;
        return 1;
    }
    Expr* t = sign > 0 ? expr_copy(e) : create_neg(expr_copy(e));
    *rest = *rest ? create_add(*rest, t) : t;
    return 0;
}

// the shortest of a fraction's forms: as it is, factored, or in powers of one of the context's bases
static Expr* shortest_form(const PFrac* f, const RuleContext* c) {
    Expr* best = param_expr(pq_copy(f));
    int cost = answer_cost(best);
    Expr* candidates[MAX_BASES + 2];
    int n = 0;
    candidates[n++] = answer_factored(f);
    candidates[n++] = answer_as_product(f, c);
    for (int i = 0; i < c->n_bases; i++) candidates[n++] = answer_slope_known(&c->bases[i], c) ? answer_in_powers(f, &c->bases[i]) : NULL;
    for (int i = 0; i < n; i++) {
        if (!candidates[i]) continue;
        int k = answer_cost(candidates[i]);
        if (k < cost) { free_expr(best); best = candidates[i]; cost = k; }
        else free_expr(candidates[i]);
    }
    return best;
}

int answer_other_forms_cost(const PFrac* f, const RuleContext* c) {
    Expr* forms[MAX_BASES + 2];
    int n = 0, cost = -1;
    forms[n++] = param_expr(pq_copy(f));
    forms[n++] = answer_factored(f);
    for (int i = 0; i < c->n_bases; i++) forms[n++] = answer_slope_known(&c->bases[i], c) ? answer_in_powers(f, &c->bases[i]) : NULL;
    for (int i = 0; i < n; i++) {
        if (!forms[i]) continue;
        int k = answer_cost(forms[i]);
        if (cost < 0 || k < cost) cost = k;
        free_expr(forms[i]);
    }
    return cost;
}

// a sum with two or more rational terms written as one, in its shortest form; NULL when not shorter
static Expr* joined_sum(const Expr* e, const RuleContext* c) {
    if (!is_sum(e)) return NULL;
    PFrac total = pq_const_si(0);
    Expr* rest = NULL;
    int rational = split_sum(e, 1, &total, &rest);
    Expr* out = NULL;
    if (rational >= 2 && !pq_is_zero(&total)) {
        Expr* form = shortest_form(&total, c);
        out = rest ? create_add(form, rest) : form;
        rest = NULL;
        if (answer_cost(out) >= answer_cost(e)) { free_expr(out); out = NULL; }
    }
    pq_free(&total);
    if (rest) free_expr(rest);
    return out;
}

Expr* rule_join_rational(const Expr* e, const RuleContext* c) {
    Expr* out = joined_sum(e, c);                      // the whole answer's sum only: inner sums are parts of others
    return out;
}

// --- a root ratio on a log term: (roots/sqrt(Q))·ln|sqrt(Q) + w| → ln|roots + w| ---
// The ratio is ±1 and locally constant (paramsqfree.c). Where it is −1, −ln|w − R| = ln|w + R| − ln|w² − Q|, and
// w² − Q is a constant for Euler's logs, so the two differ by a constant on both branches (the check confirms it).

// whether e is sqrt(Q) for the given Q (as text)
static bool is_root_of(const Expr* e, const char* q) {
    if (e->type != EXPR_SQRT) return false;
    char* t = expr_to_string(e->fn_arg);
    bool same = strcmp(t, q) == 0;
    free(t);
    return same;
}

// e with sqrt(Q) replaced by the roots inside ln arguments only; *inside counts replacements, *outside the sqrt(Q)
// met elsewhere
static Expr* roots_in_logs(const Expr* e, const char* q, const Expr* roots, bool in_log, int* inside, int* outside) {
    if (is_root_of(e, q)) {
        if (in_log) { (*inside)++; return expr_copy(roots); }
        (*outside)++;
        return expr_copy(e);
    }
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, roots_in_logs(e->binop.left, q, roots, in_log, inside, outside),
                                                  roots_in_logs(e->binop.right, q, roots, in_log, inside, outside));
        case EXPR_NEG: return create_neg(roots_in_logs(e->operand, q, roots, in_log, inside, outside));
        case EXPR_LN: return create_ln(roots_in_logs(e->ln_arg, q, roots, true, inside, outside));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES:
            return create_function(e->type, roots_in_logs(e->fn_arg, q, roots, in_log, inside, outside));
        default: return expr_copy(e);
    }
}

// whether e is a ratio roots/sqrt(Q), roots a product of square roots
static bool is_ratio(const Expr* e) {
    return e->type == EXPR_BINOP && e->binop.op == OP_DIV && e->binop.right->type == EXPR_SQRT && param_has_root(e->binop.left);
}

// a term ratio·T, T's sqrt(Q) only inside logs: T with the roots there; NULL when it is not one
static Expr* log_term(const Expr* t) {
    if (t->type == EXPR_NEG) { Expr* inner = log_term(t->operand); return inner ? create_neg(inner) : NULL; }
    if (t->type != EXPR_BINOP || t->binop.op != OP_MUL || !is_ratio(t->binop.left)) return NULL;
    const Expr* ratio = t->binop.left;
    char* q = expr_to_string(ratio->binop.right->fn_arg);
    int inside = 0, outside = 0;
    Expr* out = roots_in_logs(t->binop.right, q, ratio->binop.left, false, &inside, &outside);
    free(q);
    if (inside == 0 || outside > 0) { free_expr(out); return NULL; }
    return out;
}

// the answer's top-level terms with their ratios taken into the logs; *changed when one was
static Expr* sum_log_terms(const Expr* e, bool* changed) {
    if (is_sum(e)) return create_binop_expr(e->binop.op, sum_log_terms(e->binop.left, changed), sum_log_terms(e->binop.right, changed));
    Expr* t = log_term(e);
    if (t) { *changed = true; return t; }
    return expr_copy(e);
}

Expr* rule_log_roots(const Expr* e, const RuleContext* c) {
    (void)c;
    bool changed = false;
    Expr* out = sum_log_terms(e, &changed);
    if (!changed) { free_expr(out); return NULL; }
    return out;
}
