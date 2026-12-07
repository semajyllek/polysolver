// Fourth roots of a linear base (fourthroot.h): w = L^(1/4) turns f·dx into an integrand with square roots only.
#include "fourthroot.h"
#include "elliptic.h"
#include "algsqrt.h"
#include "sqrtfield.h"
#include "surdfold.h"
#include <stdlib.h>

static const char* const NO_BASE = "fourth roots of more than one base, or of a base that is not linear (not yet)";

// --- the base ---

// e = B^k with k a rational constant whose denominator divides 4 (into k); false otherwise
static bool quarter_power(const Expr* e, Rational* k) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW || !sqf_constant_of(e->binop.right, k)) return false;
    return mpz_cmp_ui(mpq_denref(k->val), 4) == 0 || mpz_cmp_ui(mpq_denref(k->val), 2) == 0 || mpz_cmp_ui(mpq_denref(k->val), 1) == 0;
}

// e as a polynomial in x, NULL when it is not one
static Polynomial* polynomial_of(const Expr* e) {
    Expr* c = canonicalize((Expr*)e);
    Polynomial* p = c && c->type == EXPR_POLY ? poly_copy(c->poly) : NULL;
    if (c) free_expr(c);
    return p;
}

// the bases of e's powers with exponent denominator 4: the one base, or a mismatch
typedef struct {
    Polynomial* B;
    bool mixed;
} BaseScan;

static void scan_bases(const Expr* e, BaseScan* s) {
    Rational k;
    rat_init(&k);
    if (quarter_power(e, &k) && mpz_cmp_ui(mpq_denref(k.val), 4) == 0) {
        Polynomial* b = polynomial_of(e->binop.left);
        if (!b) s->mixed = true;
        else if (!s->B) s->B = b;
        else { s->mixed = s->mixed || !sqf_same_poly(s->B, b); free_polynomial(b); }
    }
    rat_clear(&k);
    if (e->type == EXPR_BINOP) { scan_bases(e->binop.left, s); scan_bases(e->binop.right, s); }
    else if (e->type == EXPR_NEG) scan_bases(e->operand, s);
    else if (e->type == EXPR_SQRT) scan_bases(e->fn_arg, s);
}

// --- the integrand in w (written as x) ---

// p(X) by Horner
static Polynomial* composed(const Polynomial* p, const Polynomial* X) {
    Polynomial* acc = create_polynomial();
    for (int k = polynomial_degree(p); k >= 0; k--) {
        Rational c;
        rat_init(&c);
        poly_coeff(&c, p, k);
        Polynomial* t = poly_multiply(acc, X), *ck = poly_constant(&c), *s = poly_add(t, ck);
        free_polynomial(acc); free_polynomial(t); free_polynomial(ck);
        acc = s;
        rat_clear(&c);
    }
    return acc;
}

// w^m as a polynomial or 1/w^(−m)
static Expr* w_power(long m) {
    Rational one = rat_from_si(1, 1);
    Polynomial* p = create_polynomial();
    add_term(p, &one, (int)(m < 0 ? -m : m));
    Expr* out = m >= 0 ? create_poly_expr(p) : create_rational_fn(poly_constant(&one), p);
    rat_clear(&one);
    return out;
}

// x = X(w) and the base B, for rebuilding a tree in w
typedef struct {
    const Polynomial* B;
    const Polynomial* X;
} InW;

static Expr* in_w(const Expr* e, const InW* s);

// op(a, b) when both were rebuilt, NULL otherwise (both taken)
static Expr* binop_or_null(BinOp op, Expr* a, Expr* b) {
    if (a && b) return create_binop_expr(op, a, b);
    if (a) free_expr(a);
    if (b) free_expr(b);
    return NULL;
}

// B^k as w^(4k) when the base is B; NULL when it is another power
static Expr* base_power_in_w(const Expr* e, const InW* s) {
    Rational k;
    rat_init(&k);
    Expr* out = NULL;
    if (quarter_power(e, &k)) {
        Polynomial* b = polynomial_of(e->binop.left);
        if (b && sqf_same_poly(b, s->B)) {
            Rational four = rat_from_si(4, 1);
            rat_mul(&k, &k, &four);                     // 4k, an integer
            out = w_power(mpz_get_si(mpq_numref(k.val)));
            rat_clear(&four);
        }
        if (b) free_polynomial(b);
    }
    rat_clear(&k);
    return out;
}

// e with x = X(w) and B^k = w^(4k); NULL at a node it does not take (fail closed)
static Expr* in_w(const Expr* e, const InW* s) {
    Expr* a = NULL;
    switch (e->type) {
        case EXPR_CONST: return expr_copy(e);
        case EXPR_VAR: return create_poly_expr(poly_copy(s->X));
        case EXPR_POLY: return create_poly_expr(composed(e->poly, s->X));
        case EXPR_RATIONAL_FN: return create_rational_fn(composed(e->ratfn.num, s->X), composed(e->ratfn.den, s->X));
        case EXPR_NEG: return (a = in_w(e->operand, s)) ? create_neg(a) : NULL;
        case EXPR_SQRT: return (a = in_w(e->fn_arg, s)) ? create_sqrt(a) : NULL;
        case EXPR_BINOP:
            if ((a = base_power_in_w(e, s))) return a;
            return binop_or_null(e->binop.op, in_w(e->binop.left, s), in_w(e->binop.right, s));
        default: return NULL;
    }
}

// --- the answer back in x ---

// B^(r/4) for r = 1, 2, 3
static Expr* root_power(const Polynomial* B, int r) {
    if (r == 2) return create_sqrt(create_poly_expr(poly_copy(B)));
    Rational q = rat_from_si(r, 4);
    Expr* out = create_pow(create_poly_expr(poly_copy(B)), create_const_rat(&q));
    rat_clear(&q);
    return out;
}

// p(w) = Σ_r w^r·P_r(w⁴) as Σ_r P_r(B)·B^(r/4)
static Expr* poly_back(const Polynomial* p, const Polynomial* B) {
    Expr* sum = NULL;
    for (int r = 0; r < 4; r++) {
        Polynomial* Pr = create_polynomial();
        for (const Term* t = p->head; t; t = t->next)
            if (t->exponent % 4 == r) add_term(Pr, &t->coeff, t->exponent / 4);
        if (poly_is_zero(Pr)) { free_polynomial(Pr); continue; }
        Expr* term = create_poly_expr(composed(Pr, B));
        free_polynomial(Pr);
        if (r) term = create_mul(term, root_power(B, r));
        sum = sum ? create_add(sum, term) : term;
    }
    return sum ? sum : create_const(0);
}

static Expr* fraction_back(const Polynomial* num, const Polynomial* den, const void* Bv) {
    const Polynomial* B = Bv;
    Expr* top = poly_back(num, B);
    return den ? create_div(top, poly_back(den, B)) : top;
}

// --- even and odd integrands: f = x^k·h(x²), k = 0 or 1 ---

// f = h0(x²) + x·h1(x²), each part in u = x² (written as x), NULL for 0
typedef struct {
    Expr* even;
    Expr* odd;
} Half;

static bool in_u(const Expr* e, Half* out);

// p(x) = x^k·q(x²): q, or NULL when p has both parities
static Polynomial* poly_half(const Polynomial* p, int* k) {
    *k = p->head ? p->head->exponent % 2 : 0;
    Polynomial* q = create_polynomial();
    for (const Term* t = p->head; t; t = t->next) {
        if (t->exponent % 2 != *k) { free_polynomial(q); return NULL; }
        add_term(q, &t->coeff, (t->exponent - *k) / 2);
    }
    return q;
}

// p's terms of parity k as a polynomial in u (NULL when there are none)
static Expr* poly_part(const Polynomial* p, int k) {
    Polynomial* q = create_polynomial();
    for (const Term* t = p->head; t; t = t->next)
        if (t->exponent % 2 == k) add_term(q, &t->coeff, (t->exponent - k) / 2);
    if (!poly_is_zero(q)) return create_poly_expr(q);
    free_polynomial(q);
    return NULL;
}

static void half_free(Half* h) { if (h->even) free_expr(h->even); if (h->odd) free_expr(h->odd); }

static Expr* opt_copy(const Expr* e) { return e ? expr_copy(e) : NULL; }

// a op b with NULL as 0 (both taken): sums keep the other, products of 0 are 0
static Expr* opt_binop(BinOp op, Expr* a, Expr* b) {
    if (op == OP_MUL || op == OP_DIV) {
        if (a && b) return create_binop_expr(op, a, b);
        if (a) free_expr(a);
        if (b) free_expr(b);
        return NULL;
    }
    if (!b) return a;
    if (!a) return op == OP_SUB ? create_neg(b) : b;
    return create_binop_expr(op, a, b);
}

// a·u
static Expr* times_u(Expr* a) { return a ? create_mul(a, w_power(1)) : NULL; }

// (a0 + x·a1)·(b0 + x·b1) = (a0·b0 + u·a1·b1) + x·(a0·b1 + a1·b0); both taken
static Half half_mul(Half a, Half b) {
    Expr* e = opt_binop(OP_ADD, opt_binop(OP_MUL, opt_copy(a.even), opt_copy(b.even)), times_u(opt_binop(OP_MUL, opt_copy(a.odd), opt_copy(b.odd))));
    Expr* o = opt_binop(OP_ADD, opt_binop(OP_MUL, a.even, b.odd), opt_binop(OP_MUL, a.odd, b.even));
    return (Half){ e, o };
}

// a/b for b of one parity: b0 divides each part, x·b1 swaps them (a0 + x·a1)/(x·b1) = a1/b1 + x·a0/(u·b1); false otherwise
static bool half_div(Half a, Half b, Half* out) {
    if (b.even && b.odd) { half_free(&a); half_free(&b); return false; }
    if (!b.even && !b.odd) { half_free(&a); return false; }
    if (b.even) { *out = (Half){ opt_binop(OP_DIV, a.even, opt_copy(b.even)), opt_binop(OP_DIV, a.odd, b.even) }; return true; }
    Expr* ub = times_u(expr_copy(b.odd));
    *out = (Half){ opt_binop(OP_DIV, a.odd, b.odd), opt_binop(OP_DIV, a.even, ub) };
    return true;
}

// x^n for an integer n
static Half x_power(long n) {
    long m = n < 0 ? -n : n;
    Half h = { create_const(1), NULL };
    for (long i = 0; i < m; i++) h = half_mul(h, (Half){ NULL, create_const(1) });
    if (n >= 0) return h;
    Half inv;
    return half_div((Half){ create_const(1), NULL }, h, &inv) ? inv : (Half){ NULL, NULL };
}

// B^q: an even base takes any exponent, an odd one x·b integers only (x^n·b^n)
static bool half_power(const Expr* e, Half* out) {
    Half base;
    Rational q;
    rat_init(&q);
    bool ok = sqf_constant_of(e->binop.right, &q) && in_u(e->binop.left, &base);
    if (ok && base.even && base.odd) { half_free(&base); ok = false; }
    if (ok && base.odd && mpz_cmp_ui(mpq_denref(q.val), 1) != 0) { half_free(&base); ok = false; }
    if (ok && base.even) *out = (Half){ create_pow(base.even, create_const_rat(&q)), NULL };
    else if (ok && base.odd) *out = half_mul(x_power(mpz_get_si(mpq_numref(q.val))), (Half){ create_pow(base.odd, create_const_rat(&q)), NULL });
    else if (ok) *out = (Half){ NULL, NULL };            // 0^q
    rat_clear(&q);
    return ok;
}

// a rational subtree as one polynomial or fraction (its parity read off whole, not term by term); NULL otherwise
static Expr* rational_subtree(const Expr* e) {
    if (e->type != EXPR_BINOP && e->type != EXPR_NEG) return NULL;
    Expr* c = canonicalize((Expr*)e);
    if (c && (c->type == EXPR_POLY || c->type == EXPR_RATIONAL_FN)) return c;
    if (c) free_expr(c);
    return NULL;
}

static bool in_u(const Expr* e, Half* out) {
    Expr* whole = rational_subtree(e);
    if (whole) { bool ok = in_u(whole, out); free_expr(whole); return ok; }
    switch (e->type) {
        case EXPR_CONST: *out = (Half){ expr_copy(e), NULL }; return true;
        case EXPR_VAR: *out = (Half){ NULL, create_const(1) }; return true;
        case EXPR_POLY: *out = (Half){ poly_part(e->poly, 0), poly_part(e->poly, 1) }; return true;
        case EXPR_RATIONAL_FN:
            return half_div((Half){ poly_part(e->ratfn.num, 0), poly_part(e->ratfn.num, 1) },
                            (Half){ poly_part(e->ratfn.den, 0), poly_part(e->ratfn.den, 1) }, out);
        case EXPR_NEG:
            if (!in_u(e->operand, out)) return false;
            if (out->even) out->even = create_neg(out->even);
            if (out->odd) out->odd = create_neg(out->odd);
            return true;
        case EXPR_SQRT:
            if (!in_u(e->fn_arg, out)) return false;
            if (out->odd) { half_free(out); return false; }
            if (out->even) out->even = create_sqrt(out->even);
            return true;
        case EXPR_BINOP: {
            BinOp op = e->binop.op;
            if (op == OP_POW) return half_power(e, out);
            Half a, b;
            if (!in_u(e->binop.left, &a)) return false;
            if (!in_u(e->binop.right, &b)) { half_free(&a); return false; }
            if (op == OP_MUL) { *out = half_mul(a, b); return true; }
            if (op == OP_DIV) return half_div(a, b, out);
            *out = (Half){ opt_binop(op, a.even, b.even), opt_binop(op, a.odd, b.odd) };
            return true;
        }
        default: return false;
    }
}

// the slot of a factor √(c·x²) (c > 0) of a term (through products, numerators, negations), into c; NULL otherwise
static Expr** abs_x_slot(Expr** e, Rational* c) {
    Expr* n = *e;
    if (n->type == EXPR_SQRT && n->fn_arg->type == EXPR_POLY) {
        const Polynomial* p = n->fn_arg->poly;
        bool ok = p->head && !p->head->next && p->head->exponent == 2 && mpq_sgn(p->head->coeff.val) > 0;
        if (ok) rat_set(c, &p->head->coeff);
        return ok ? e : NULL;
    }
    if (n->type == EXPR_NEG) return abs_x_slot(&n->operand, c);
    if (n->type != EXPR_BINOP || (n->binop.op != OP_MUL && n->binop.op != OP_DIV)) return NULL;
    Expr** s = abs_x_slot(&n->binop.left, c);
    return s || n->binop.op == OP_DIV ? s : abs_x_slot(&n->binop.right, c);
}

// e times sign(x), term by term: √(c·x²)·sign(x) = √c·x, any other term times x/√(x²) (e taken)
static Expr* times_sign_of_x(Expr* e) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB)) {
        e->binop.left = times_sign_of_x(e->binop.left);
        e->binop.right = times_sign_of_x(e->binop.right);
        return e;
    }
    Rational c;
    rat_init(&c);
    Expr** slot = abs_x_slot(&e, &c);
    Rational one = rat_from_si(1, 1);
    Polynomial* x = create_polynomial(), *x2 = create_polynomial();
    add_term(x, &one, 1); add_term(x2, &one, 2);
    if (slot) {
        free_expr(*slot);
        *slot = create_mul(create_sqrt(create_const_rat(&c)), create_poly_expr(poly_copy(x)));
    } else e = create_mul(create_div(create_poly_expr(poly_copy(x)), create_sqrt(create_poly_expr(poly_copy(x2)))), e);
    free_polynomial(x); free_polynomial(x2);
    rat_clear(&c); rat_clear(&one);
    return e;
}

// num(X)/den(X) for the polynomial X in ctx, as one reduced polynomial or fraction
static Expr* fraction_at(const Polynomial* num, const Polynomial* den, const void* Xv) {
    const Polynomial* X = Xv;
    Polynomial* n = composed(num, X);
    if (!den) return create_poly_expr(n);
    return create_rational_fn(n, composed(den, X));
}

// √(c·x^(4j)) with c a rational square written r·x^(2j) everywhere in e (exact: x^(2j) ≥ 0); e taken
static Expr* exact_monomial_roots(Expr* e) {
    if (e->type == EXPR_SQRT && e->fn_arg->type == EXPR_POLY) {
        const Polynomial* p = e->fn_arg->poly;
        if (p->head && !p->head->next && p->head->exponent % 4 == 0 && mpq_sgn(p->head->coeff.val) > 0 && sqf_rational_square(&p->head->coeff)) {
            Rational r;
            rat_init(&r);
            mpz_sqrt(mpq_numref(r.val), mpq_numref(p->head->coeff.val));
            mpz_sqrt(mpq_denref(r.val), mpq_denref(p->head->coeff.val));
            Polynomial* q = create_polynomial();
            add_term(q, &r, p->head->exponent / 2);
            free_expr(e);
            rat_clear(&r);
            return create_poly_expr(q);
        }
    }
    if (e->type == EXPR_BINOP) { e->binop.left = exact_monomial_roots(e->binop.left); e->binop.right = exact_monomial_roots(e->binop.right); }
    else if (e->type == EXPR_NEG) e->operand = exact_monomial_roots(e->operand);
    return e;
}

// ∫ g, elliptic or elementary; NULL with *why
static Expr* integral_of(const Expr* g, const char** why) {
    Expr* G = integrate_elliptic(g, why);
    if (G) return G;
    RischResult r = integrate_sqrt(g);
    if (r.status == RISCH_OK) return r.result;
    if (r.result) free_expr(r.result);
    return NULL;
}

// ∫ x^k·h(x²) by u = x²: ½∫ h(u) du (k = 1), or ½∫ h(u)/√u du on x > 0 and sign(x)·G(x²) (k = 0); h taken
static Expr* half_part(Expr* h, int k, const char** why) {
    Rational half = rat_from_si(1, 2), one = rat_from_si(1, 1);
    Polynomial* x2 = create_polynomial();
    add_term(x2, &one, 2);
    Expr* g = create_mul(create_const_rat(&half), h);
    if (!k) g = create_div(g, create_sqrt(w_power(1)));
    Expr* G = integral_of(g, why), *out = NULL;
    if (G) {
        out = fold_surd_products(exact_monomial_roots(expr_map_fractions(G, fraction_at, x2)));
        if (!k) out = fold_surd_products(times_sign_of_x(out));
        free_expr(G);
    }
    free_expr(g);
    free_polynomial(x2);
    rat_clear(&half); rat_clear(&one);
    return out;
}

// ∫ f for f = h0(x²) + x·h1(x²), each part apart
static Expr* half_route(const Expr* f, const char** why) {
    Half h;
    if (!in_u(f, &h)) { *why = NO_BASE; return NULL; }
    Expr* E = h.even ? half_part(h.even, 0, why) : NULL;
    bool ok = !h.even || E;
    Expr* O = ok && h.odd ? half_part(h.odd, 1, why) : NULL;
    if (!ok && h.odd) free_expr(h.odd);
    ok = ok && (!h.odd || O);
    if (!ok) { if (E) free_expr(E); if (O) free_expr(O); return NULL; }
    return E && O ? create_add(E, O) : E ? E : O ? O : create_const(0);
}

// ∫ f(x) by x = t + s (s = −c1/(2·c2) for the quadratic base): f(t + s) even or odd in t, back with t = x − s
static Expr* shifted_route(const Expr* f, const Polynomial* B, const char** why) {
    Rational c1, c2, sft, one = rat_from_si(1, 1);
    rat_init(&c1); rat_init(&c2); rat_init(&sft);
    poly_coeff(&c1, B, 1); poly_coeff(&c2, B, 2);
    Rational minus_half = rat_from_si(-1, 2);
    rat_div(&sft, &c1, &c2); rat_mul(&sft, &sft, &minus_half);
    Polynomial* to_t = create_polynomial(), *to_x = create_polynomial();   // x = t + s, t = x − s
    Rational neg;
    rat_init(&neg); rat_neg(&neg, &sft);
    add_term(to_t, &one, 1); if (!rat_is_zero(&sft)) add_term(to_t, &sft, 0);
    add_term(to_x, &one, 1); if (!rat_is_zero(&neg)) add_term(to_x, &neg, 0);
    Expr* ft = expr_map_fractions(f, fraction_at, to_t), *G = half_route(ft, why), *out = NULL;
    if (G) { out = fold_surd_products(expr_map_fractions(G, fraction_at, to_x)); free_expr(G); }
    free_expr(ft); free_polynomial(to_t); free_polynomial(to_x);
    rat_clear(&c1); rat_clear(&c2); rat_clear(&sft); rat_clear(&one); rat_clear(&minus_half); rat_clear(&neg);
    return out;
}

// --- the route ---

// ∫ f by w = B^(1/4), B = a·x + b; NULL with *why
static Expr* linear_fourth_root(const Expr* f, const Polynomial* B, const char** why) {
    Rational a, b, four_over_a;
    rat_init(&a); rat_init(&b); rat_init(&four_over_a);
    poly_coeff(&a, B, 1); poly_coeff(&b, B, 0);
    Polynomial* X = create_polynomial();                // (w⁴ − b)/a
    Rational inv = rat_from_si(1, 1), c0;
    rat_init(&c0);
    rat_div(&inv, &inv, &a);
    rat_mul(&c0, &b, &inv); rat_neg(&c0, &c0);
    add_term(X, &inv, 4);
    if (!rat_is_zero(&c0)) add_term(X, &c0, 0);
    rat_set_si(&four_over_a, 4, 1); rat_div(&four_over_a, &four_over_a, &a);
    Expr* body = in_w(f, &(InW){ B, X }), *out = NULL;
    if (!body) *why = "a fourth root beside a function the substitution does not take (not yet)";
    else {
        Polynomial* dw = create_polynomial();           // dx/dw = (4/a)·w³
        add_term(dw, &four_over_a, 3);
        Expr* g = create_mul(body, create_poly_expr(dw));
        Expr* G = integral_of(g, why);
        if (G) {
            out = fold_surd_products(expr_map_fractions(G, fraction_back, B));
            free_expr(G);
        }
        free_expr(g);
    }
    free_polynomial(X);
    rat_clear(&a); rat_clear(&b); rat_clear(&four_over_a); rat_clear(&inv); rat_clear(&c0);
    return out;
}

Expr* integrate_fourth_root(const Expr* f, const char** why) {
    BaseScan s = { NULL, false };
    scan_bases(f, &s);
    Expr* out = NULL;
    if (!s.B) return NULL;
    int k = 0;
    Polynomial* half = s.mixed ? NULL : poly_half(s.B, &k);
    if (!s.mixed && polynomial_degree(s.B) == 1) out = linear_fourth_root(f, s.B, why);
    else if (half && !k) out = half_route(f, why);                         // a base in x²: u = x²
    else if (!s.mixed && polynomial_degree(s.B) == 2) out = shifted_route(f, s.B, why);
    else *why = NO_BASE;
    if (half) free_polynomial(half);
    if (out && !sqrt_agrees(out, f)) { free_expr(out); out = NULL; *why = "internal check failed: the answer with fourth roots does not differentiate back"; }
    free_polynomial(s.B);
    return out;
}
