// Folding exact constants in answers (surdfold.h): 2^(1/3)·(1/6)·108^(1/4)·F becomes one monomial times F.
// A trig-free monomial c·m^e·√s is c·N^(1/D) (D the denominator of e, doubled when s > 1 needs it), so a product
// or quotient of two is (c₁/c₂^±1)·(N₁^(D/D₁)·N₂^(±D/D₂))^(1/D), put back in canonical form by mono_init_radical.
#include "surdfold.h"
#include "surd.h"
#include "roots.h"
#include "expfield.h"
#include <stdlib.h>
#include <string.h>

// --- monomials as c·N^(1/D) ---

// x = c·N^(1/D); false for a trig factor
static bool mono_radicand(const Mono* x, mpz_t N, unsigned long* D) {
    if (x->kind != TRIG_NONE) return false;
    unsigned long q = mpz_get_ui(mpq_denref(x->e.val)), p = mpz_get_ui(mpq_numref(x->e.val));
    *D = x->s > 1 && q % 2 ? 2 * q : q;
    mpz_pow_ui(N, x->m, p * (*D / q));
    if (x->s > 1) {
        mpz_t t;
        mpz_init(t);
        mpz_ui_pow_ui(t, (unsigned long)x->s, *D / 2);
        mpz_mul(N, N, t);
        mpz_clear(t);
    }
    return true;
}

static unsigned long lcm_ul(unsigned long a, unsigned long b) {
    unsigned long x = a, y = b;
    while (y) { unsigned long t = x % y; x = y; y = t; }
    return a / x * b;
}

// a·b (sign 1) or a/b (sign −1)
typedef struct {
    const Mono* a;
    const Mono* b;
    int sign;
} MonoOp;

// out = op's product or quotient; false for trig factors
static bool mono_combine(Mono* out, const MonoOp* op) {
    const Mono* a = op->a, *b = op->b;
    int sign = op->sign;
    mpz_t Na, Nb;
    mpz_inits(Na, Nb, NULL);
    unsigned long Da, Db;
    bool ok = mono_radicand(a, Na, &Da) && mono_radicand(b, Nb, &Db);
    if (ok) {
        unsigned long D = lcm_ul(Da, Db);
        mpz_pow_ui(Na, Na, D / Da); mpz_pow_ui(Nb, Nb, D / Db);
        Rational c, R, e = rat_from_si(1, (long)D);
        rat_init(&c); rat_init(&R);
        if (sign > 0) { rat_mul(&c, &a->c, &b->c); mpz_mul(Na, Na, Nb); mpq_set_z(R.val, Na); }
        else { rat_div(&c, &a->c, &b->c); mpq_set_num(R.val, Na); mpq_set_den(R.val, Nb); mpq_canonicalize(R.val); }
        mono_init_radical(out, &c, &(Power){ &R, &e });
        rat_clear(&c); rat_clear(&R); rat_clear(&e);
    }
    mpz_clears(Na, Nb, NULL);
    return ok;
}

// the rational c as a monomial
static void mono_rational(Mono* out, const Rational* c) {
    Rational one = rat_from_si(1, 1), zero;
    rat_init(&zero);
    mono_init_radical(out, c, &(Power){ &one, &zero });
    rat_clear(&one); rat_clear(&zero);
}

// --- sums of monomials ---

// the monomials of b moved into k (negated for sign −1); b emptied
static void rc_absorb(RealConst* k, RealConst* b, int sign) {
    for (int i = 0; i < b->count; i++) {
        if (sign < 0) rat_neg(&b->t[i].c, &b->t[i].c);
        rc_add(k, &b->t[i]);
    }
    free(b->t);
    *b = rc_zero();
}

// k = k·b (sign 1) or k/b (b one monomial, sign −1); false for trig factors (k cleared)
static bool rc_combine(RealConst* k, const RealConst* b, int sign) {
    RealConst out = rc_zero();
    bool ok = sign > 0 || b->count == 1;
    for (int i = 0; i < k->count && ok; i++)
        for (int j = 0; j < b->count && ok; j++) {
            Mono t;
            ok = mono_combine(&t, &(MonoOp){ &k->t[i], &b->t[j], sign });
            if (ok) rc_add(&out, &t);
        }
    rc_clear(k);
    if (!ok) { rc_clear(&out); return false; }
    *k = out;
    return true;
}

// k the single monomial c·N^(1/D) with c > 0 and N^(1/D) real: R = c^D·N, so k = R^(1/D)
static bool positive_radicand(const RealConst* k, Rational* R, unsigned long* D) {
    if (k->count != 1 || mpq_sgn(k->t[0].c.val) <= 0) return false;
    mpz_t N;
    mpz_init(N);
    bool ok = mono_radicand(&k->t[0], N, D);
    if (ok) {
        rat_pow_int(R, &k->t[0].c, (int)*D);
        Rational n;
        rat_init(&n);
        mpq_set_z(n.val, N);
        rat_mul(R, R, &n);
        rat_clear(&n);
    }
    mpz_clear(N);
    return ok;
}

// k = base^p for base one positive monomial and p rational
static bool rc_power(RealConst* k, const RealConst* base, const Rational* p) {
    Rational R, e, one = rat_from_si(1, 1);
    rat_init(&R); rat_init(&e);
    unsigned long D;
    bool ok = positive_radicand(base, &R, &D);
    if (ok) {
        Rational d = rat_from_si((long)D, 1);
        rat_div(&e, p, &d);
        Mono t;
        mono_init_radical(&t, &one, &(Power){ &R, &e });
        rc_add(k, &t);
        rat_clear(&d);
    }
    rat_clear(&R); rat_clear(&e); rat_clear(&one);
    return ok;
}

// --- reading constants ---

static bool const_of(const Expr* e, RealConst* k);

// a binary node of constants: k = l op r
static bool const_binop(const Expr* e, RealConst* k) {
    RealConst l = rc_zero(), r = rc_zero();
    BinOp op = e->binop.op;
    bool ok = const_of(e->binop.left, &l) && (op == OP_POW || const_of(e->binop.right, &r));
    if (ok && (op == OP_ADD || op == OP_SUB)) { rc_absorb(k, &l, 1); rc_absorb(k, &r, op == OP_ADD ? 1 : -1); }
    else if (ok && (op == OP_MUL || op == OP_DIV)) { ok = rc_combine(&l, &r, op == OP_MUL ? 1 : -1); if (ok) rc_absorb(k, &l, 1); }
    else if (ok && op == OP_POW) ok = e->binop.right->type == EXPR_CONST && rc_power(k, &l, &e->binop.right->constant);
    rc_clear(&l); rc_clear(&r);
    return ok;
}

// k = e when e is an exact trig-free constant (k empty on entry); false otherwise (k cleared)
static bool const_of(const Expr* e, RealConst* k) {
    bool ok = false;
    Rational half = rat_from_si(1, 2);
    switch (e->type) {
        case EXPR_CONST: { Mono t; mono_rational(&t, &e->constant); rc_add(k, &t); ok = true; break; }
        case EXPR_POLY:
            ok = polynomial_degree(e->poly) <= 0;
            if (ok && e->poly->head) { Mono t; mono_rational(&t, &e->poly->head->coeff); rc_add(k, &t); }
            break;
        case EXPR_NEG: { RealConst a = rc_zero(); ok = const_of(e->operand, &a); if (ok) rc_absorb(k, &a, -1); break; }
        case EXPR_SQRT: { RealConst a = rc_zero(); ok = const_of(e->fn_arg, &a) && rc_power(k, &a, &half); rc_clear(&a); break; }
        case EXPR_BINOP: ok = const_binop(e, k); break;
        default: break;
    }
    rat_clear(&half);
    if (!ok) rc_clear(k);
    return ok;
}

// --- folding ---

static bool is_sum(const Expr* e) { return e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB); }

// the node without its children, freed
static void free_shell(Expr* e) {
    if (e->type == EXPR_NEG) e->operand = NULL;
    else { e->binop.left = NULL; e->binop.right = NULL; }
    free_expr(e);
}

typedef struct {
    RealConst k;                // the constant factor
    Expr** f;                   // the other factors, above (den[i] false) or below the line
    bool* den;
    int n;
    bool failed;                // a constant below the line that cannot be inverted (k is then unusable)
} Product;

static void push_factor(Product* p, Expr* e, bool below) {
    p->f = realloc(p->f, (size_t)(p->n + 1) * sizeof(Expr*));
    p->den = realloc(p->den, (size_t)(p->n + 1) * sizeof(bool));
    p->f[p->n] = e; p->den[p->n++] = below;
}

// k ← k·c or k/c; false when c (below) is not one monomial
static bool scale_by(Product* p, const RealConst* c, bool below) {
    if (below && c->count != 1) return false;
    return rc_combine(&p->k, c, below ? -1 : 1);
}

// the rational coefficient of a one-term polynomial c·x^j moved into k: the factor becomes x^j (NULL for j = 0)
static Expr* polynomial_content(Product* p, Expr* e, bool below) {
    if (e->type != EXPR_POLY || !e->poly->head || e->poly->head->next) return e;
    RealConst c = rc_zero();
    Mono t;
    mono_rational(&t, &e->poly->head->coeff);
    rc_add(&c, &t);
    int j = e->poly->head->exponent;
    bool ok = scale_by(p, &c, below);
    rc_clear(&c);
    if (!ok) { p->failed = true; return e; }
    free_expr(e);
    return j ? rc_x_pow(j) : NULL;
}

// e's factors into p (e taken)
static void collect(Product* p, Expr* e, bool below) {
    if (e->type == EXPR_NEG) {
        RealConst m = rc_zero();
        Rational minus = rat_from_si(-1, 1);
        Mono t;
        mono_rational(&t, &minus); rc_add(&m, &t);
        if (!scale_by(p, &m, false)) p->failed = true;
        rc_clear(&m); rat_clear(&minus);
        Expr* in = e->operand;
        free_shell(e);
        collect(p, in, below);
        return;
    }
    if (expr_is_tan_ratio(e)) { push_factor(p, e, below); return; }    // tan(u) and 1/tan(u) stay one factor
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) {
        Expr* l = e->binop.left, *r = e->binop.right;
        bool flip = e->binop.op == OP_DIV;
        free_shell(e);
        collect(p, l, below);
        collect(p, r, flip ? !below : below);
        return;
    }
    RealConst c = rc_zero();
    if (const_of(e, &c) && scale_by(p, &c, below)) { rc_clear(&c); free_expr(e); return; }
    rc_clear(&c);
    e = polynomial_content(p, fold_surd_products(e), below);
    if (e) push_factor(p, e, below);
}

static Expr* product_of(Expr* acc, Expr* f) { return acc ? create_mul(acc, f) : f; }

// ±1 as a monomial: its sign, else 0
static int unit_sign(const RealConst* k) {
    if (k->count != 1 || mpz_cmp_ui(k->t[0].m, 1) != 0 || k->t[0].s != 1 || k->t[0].kind != TRIG_NONE) return 0;
    const Rational* c = &k->t[0].c;
    return mpz_cmpabs(mpq_numref(c->val), mpq_denref(c->val)) == 0 ? mpq_sgn(c->val) : 0;
}

// the factors other than k: (above)/(below), NULL when there are none; p's factors taken
static Expr* body_of(Product* p) {
    Expr* top = NULL, *bottom = NULL;
    for (int i = 0; i < p->n; i++) p->den[i] ? (bottom = product_of(bottom, p->f[i])) : (top = product_of(top, p->f[i]));
    p->n = 0;
    return bottom ? create_div(top ? top : create_const(1), bottom) : top;
}

// k·body written out (body taken, may be NULL)
static Expr* scaled_body(const RealConst* k, Expr* body) {
    if (rc_is_zero(k)) { free_expr(body); return create_const(0); }
    if (!body) return rc_add_terms(NULL, k, -1);
    int u = unit_sign(k);
    if (u) return u > 0 ? body : create_neg(body);
    if (body->type == EXPR_BINOP && body->binop.op == OP_DIV && body->binop.left->type == EXPR_CONST && rat_is_one(&body->binop.left->constant)) {
        Expr* below = body->binop.right;               // k/below, not k·1/below
        body->binop.right = NULL;
        free_expr(body);
        return create_div(rc_add_terms(NULL, k, -1), below);
    }
    return rc_scale(k, body);
}

static void product_free(Product* p) {
    for (int i = 0; i < p->n; i++) free_expr(p->f[i]);
    rc_clear(&p->k); free(p->f); free(p->den);
}

// p > 0 on the whole real line: no real root and positive at 0
static bool positive_definite(const Polynomial* q) {
    if (polynomial_degree(q) < 2) return false;
    RootIntervalList L = isolate_real_roots(q);
    bool none = L.count == 0;
    root_interval_list_free(&L);
    Rational v, zero;
    rat_init(&v); rat_init(&zero);
    poly_eval_rat(&v, q, &zero);
    bool ok = none && mpq_sgn(v.val) > 0;
    rat_clear(&v); rat_clear(&zero);
    return ok;
}

static bool is_poly_root(const Expr* e) { return e->type == EXPR_SQRT && e->fn_arg->type == EXPR_POLY; }

// √A·√B = √(A·B) on the same side of the line when B > 0 everywhere (A may change sign): pairs joined
static void join_roots(Product* p) {
    for (int i = 0; i < p->n; i++) {
        if (!is_poly_root(p->f[i])) continue;
        for (int j = i + 1; j < p->n; j++) {
            if (!is_poly_root(p->f[j]) || p->den[i] != p->den[j]) continue;
            const Polynomial* a = p->f[i]->fn_arg->poly, *b = p->f[j]->fn_arg->poly;
            if (!positive_definite(a) && !positive_definite(b)) continue;
            Expr* joined = create_sqrt(create_poly_expr(poly_multiply(a, b)));
            free_expr(p->f[i]); free_expr(p->f[j]);
            p->f[i] = joined;
            p->f[j] = p->f[--p->n]; p->den[j] = p->den[p->n];
            j = i;                                       // look again from i with the joined root
        }
    }
}

// a rational k multiplied into the one polynomial factor above the line: 8/27·(x² + 1) as 8/27x² + 8/27
static void rational_into_polynomial(Product* p) {
    if (p->k.count != 1 || mpz_cmp_ui(p->k.t[0].m, 1) != 0 || p->k.t[0].s != 1 || p->k.t[0].kind != TRIG_NONE) return;
    int at = -1;
    for (int i = 0; i < p->n; i++)
        if (!p->den[i] && p->f[i]->type == EXPR_POLY) { if (at >= 0) return; at = i; }
    if (at < 0) return;
    Polynomial* scaled = poly_scale(p->f[at]->poly, &p->k.t[0].c);
    free_expr(p->f[at]);
    p->f[at] = create_poly_expr(scaled);
    Rational one = rat_from_si(1, 1);
    rat_set(&p->k.t[0].c, &one);
    rat_clear(&one);
}

// the factor's value as a fraction, inverted below the line
static QFn factor_fraction(const Expr* f, bool below) {
    QFn q = f->type == EXPR_POLY ? qfn_poly(f->poly) : qfn_from(poly_copy(f->ratfn.num), poly_copy(f->ratfn.den));
    if (!below) return q;
    QFn inv = qfn_inv(&q);
    qfn_free(&q);
    return inv;
}

static bool is_fraction(const Expr* e) { return e->type == EXPR_POLY || e->type == EXPR_RATIONAL_FN; }

// a polynomial factor's rational content moved into k (one term) and the rest pushed, unless it is 1
static void push_polynomial(Product* p, const Polynomial* q, bool below) {
    Expr* f = polynomial_content(p, create_poly_expr(poly_copy(q)), below);
    if (!f) return;
    Rational c;
    rat_init(&c);
    bool unit = f->type == EXPR_POLY && polynomial_degree(f->poly) == 0 && (poly_coeff(&c, f->poly, 0), rat_is_one(&c));
    rat_clear(&c);
    if (unit) free_expr(f);
    else push_factor(p, f, below);
}

// two or more polynomial and fraction factors (or one fraction) multiplied into one reduced num/den
static void join_fractions(Product* p) {
    int count = 0;
    bool quotient = false;                              // a lone fraction is split too: k·N/D
    for (int i = 0; i < p->n; i++) { count += is_fraction(p->f[i]); quotient = quotient || p->f[i]->type == EXPR_RATIONAL_FN; }
    if (count < 2 && !quotient) return;
    Rational one = rat_from_si(1, 1);
    Polynomial* unit = poly_constant(&one);
    QFn acc = qfn_poly(unit);
    free_polynomial(unit); rat_clear(&one);
    int kept = 0;
    for (int i = 0; i < p->n; i++) {
        if (!is_fraction(p->f[i])) { p->f[kept] = p->f[i]; p->den[kept++] = p->den[i]; continue; }
        QFn q = factor_fraction(p->f[i], p->den[i]), m = qfn_mul(&acc, &q);
        qfn_free(&acc); qfn_free(&q); free_expr(p->f[i]);
        acc = m;
    }
    p->n = kept;
    push_polynomial(p, acc.num, false);
    push_polynomial(p, acc.den, true);
    qfn_free(&acc);
}

// e's factors as k·(factors); false when a constant would not combine (p then unusable); e taken
static bool product_split(Product* p, Expr* e) {
    *p = (Product){ .k = rc_zero(), .f = NULL, .den = NULL, .n = 0, .failed = false };
    Mono one;
    Rational r1 = rat_from_si(1, 1);
    mono_rational(&one, &r1); rc_add(&p->k, &one); rat_clear(&r1);
    collect(p, e, false);
    join_fractions(p);
    join_roots(p);
    rational_into_polynomial(p);
    return !p->failed;
}

// a sum's terms k·body, like bodies joined (key: the printed body, "" for constants)
typedef struct {
    RealConst* k;
    Expr** body;
    char** key;
    int n;
} Sum;

static void sum_add(Sum* s, RealConst* k, Expr* body) {
    char* key = body ? expr_to_string(body) : NULL;
    for (int i = 0; i < s->n; i++) {
        bool same = key ? s->key[i] && strcmp(key, s->key[i]) == 0 : !s->key[i];
        if (!same) continue;
        rc_absorb(&s->k[i], k, 1);
        rc_clear(k); free_expr(body); free(key);
        return;
    }
    s->k = realloc(s->k, (size_t)(s->n + 1) * sizeof(RealConst));
    s->body = realloc(s->body, (size_t)(s->n + 1) * sizeof(Expr*));
    s->key = realloc(s->key, (size_t)(s->n + 1) * sizeof(char*));
    s->k[s->n] = *k; s->body[s->n] = body; s->key[s->n++] = key;
    *k = rc_zero();
}

// e's terms into s with sign (e taken); a one-monomial constant times a sum is distributed
static void sum_terms(Sum* s, Expr* e, int sign) {
    if (is_sum(e)) {
        Expr* l = e->binop.left, *r = e->binop.right;
        int rs = e->binop.op == OP_ADD ? sign : -sign;
        free_shell(e);
        sum_terms(s, l, sign); sum_terms(s, r, rs);
        return;
    }
    Expr* copy = expr_copy(e);
    Product p;
    if (!product_split(&p, sign < 0 ? create_neg(e) : e)) {   // kept as it was
        product_free(&p);
        RealConst one = rc_zero();
        Mono t;
        Rational r1 = rat_from_si(sign, 1);
        mono_rational(&t, &r1); rc_add(&one, &t); rat_clear(&r1);
        sum_add(s, &one, fold_surd_products(copy));
        return;
    }
    free_expr(copy);
    Expr* body = body_of(&p);
    if (body && is_sum(body) && p.k.count == 1) {        // k·(a + b): k·a + k·b
        Expr* l = body->binop.left, *r = body->binop.right;
        int rs = body->binop.op == OP_ADD ? 1 : -1;
        free_shell(body);
        sum_terms(s, create_mul(rc_scale(&p.k, NULL), l), 1);
        sum_terms(s, create_mul(rc_scale(&p.k, NULL), r), rs);
    } else sum_add(s, &p.k, body);
    product_free(&p);
}

static Expr* fold_sum(Expr* e) {
    Sum s = { NULL, NULL, NULL, 0 };
    sum_terms(&s, e, 1);
    Expr* out = NULL, *constant = NULL;
    for (int i = 0; i < s.n; i++) {
        if (rc_is_zero(&s.k[i])) free_expr(s.body[i]);
        else if (!s.body[i]) constant = rc_add_terms(NULL, &s.k[i], -1);
        else out = out ? create_add(out, scaled_body(&s.k[i], s.body[i])) : scaled_body(&s.k[i], s.body[i]);
        rc_clear(&s.k[i]); free(s.key[i]);
    }
    free(s.k); free(s.body); free(s.key);
    if (constant) out = out ? create_add(out, constant) : constant;
    return out ? out : create_const(0);
}

static Expr* fold_product(Expr* e) {
    Expr* copy = expr_copy(e);
    Product p;
    if (!product_split(&p, e)) { product_free(&p); return copy; }   // a constant that would not combine: as it was
    free_expr(copy);
    Expr* body = body_of(&p);
    Expr* out = body && is_sum(body) && p.k.count == 1 && !unit_sign(&p.k)
        ? fold_sum(create_mul(rc_scale(&p.k, NULL), body)) : scaled_body(&p.k, body);
    product_free(&p);
    return out;
}

Expr* fold_surd_products(Expr* e) {
    switch (e->type) {
        case EXPR_BINOP:
            if (is_sum(e)) return fold_sum(e);
            if (e->binop.op == OP_MUL || e->binop.op == OP_DIV) return fold_product(e);
            return e;
        case EXPR_NEG: return fold_product(e);
        case EXPR_LN: e->ln_arg = fold_surd_products(e->ln_arg); return e;
        case EXPR_ATAN: case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS:
        case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES:
            e->fn_arg = fold_surd_products(e->fn_arg);
            return e;
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI:
            e->elliptic.phi = fold_surd_products(e->elliptic.phi);
            e->elliptic.m = fold_surd_products(e->elliptic.m);
            if (e->elliptic.n) e->elliptic.n = fold_surd_products(e->elliptic.n);
            return e;
        default: return e;
    }
}
