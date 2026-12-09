// Cube and fourth roots of one base (radicalbase.h): w = L^(1/N) turns f·dx into an integrand with square roots only.
#include "radicalbase.h"
#include "ellcollect.h"
#include "elliptic.h"
#include "algsqrt.h"
#include "sqrtfield.h"
#include "surdfold.h"
#include "expfield.h"
#include "kpoly.h"
#include "factor.h"
#include <stdlib.h>

static const char* const NO_BASE = "cube or fourth roots of more than one base, or of a base that is not linear (not yet)";

// --- the base ---

// e = B^k with k a rational constant whose denominator is 1, 2, 3, 4 or 6 (into k); false otherwise
static bool quarter_power(const Expr* e, Rational* k) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW || !sqf_constant_of(e->binop.right, k)) return false;
    unsigned long d = mpz_fits_ulong_p(mpq_denref(k->val)) ? mpz_get_ui(mpq_denref(k->val)) : 0;
    return d == 1 || d == 2 || d == 3 || d == 4 || d == 6;
}

static long gcd_l(long a, long b) { return b ? gcd_l(b, a % b) : a; }

// e as a polynomial in x, NULL when it is not one
static Polynomial* polynomial_of(const Expr* e) {
    Expr* c = canonicalize((Expr*)e);
    Polynomial* p = c && c->type == EXPR_POLY ? poly_copy(c->poly) : NULL;
    if (c) free_expr(c);
    return p;
}

// the bases of e's powers with exponent denominator 3, 4 or 6: the one base, or a mismatch, and N the lcm of
// those denominators
typedef struct {
    Polynomial* B;
    bool mixed;
    long N;
} BaseScan;

static void scan_bases(const Expr* e, BaseScan* s) {
    Rational k;
    rat_init(&k);
    if (quarter_power(e, &k) && mpz_cmp_ui(mpq_denref(k.val), 2) > 0) {
        long d = (long)mpz_get_ui(mpq_denref(k.val));
        s->N = s->N / gcd_l(s->N, d) * d;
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

// x = X(w), the base B and N (w = B^(1/N)), for rebuilding a tree in w
typedef struct {
    const Polynomial* B;
    const Polynomial* X;
    long N;
} InW;

static Expr* in_w(const Expr* e, const InW* s);

// op(a, b) when both were rebuilt, NULL otherwise (both taken)
static Expr* binop_or_null(BinOp op, Expr* a, Expr* b) {
    if (a && b) return create_binop_expr(op, a, b);
    if (a) free_expr(a);
    if (b) free_expr(b);
    return NULL;
}

// B^k as w^(N·k) when the base is B and N·k is whole; NULL when it is another power
static Expr* base_power_in_w(const Expr* e, const InW* s) {
    Rational k;
    rat_init(&k);
    Expr* out = NULL;
    if (quarter_power(e, &k)) {
        Polynomial* b = polynomial_of(e->binop.left);
        if (b && sqf_same_poly(b, s->B)) {
            Rational n = rat_from_si(s->N, 1);
            rat_mul(&k, &k, &n);                        // N·k
            if (mpz_cmp_ui(mpq_denref(k.val), 1) == 0) out = w_power(mpz_get_si(mpq_numref(k.val)));
            rat_clear(&n);
        }
        if (b) free_polynomial(b);
    }
    rat_clear(&k);
    return out;
}

// e with x = X(w) and B^k = w^(N·k); NULL at a node it does not take (fail closed)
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

// the base and N for the way back
typedef struct {
    const Polynomial* B;
    long N;
} Back;

// B^(r/N) for 0 < r < N (√B for r/N = 1/2)
static Expr* root_power(const Back* bk, int r) {
    Rational q = rat_from_si(r, bk->N);
    bool half = mpz_cmp_ui(mpq_denref(q.val), 2) == 0;
    Expr* out = half ? create_sqrt(create_poly_expr(poly_copy(bk->B))) : create_pow(create_poly_expr(poly_copy(bk->B)), create_const_rat(&q));
    rat_clear(&q);
    return out;
}

// p(w) = Σ_r w^r·P_r(w^N) as Σ_r P_r(B)·B^(r/N)
static Expr* poly_back(const Polynomial* p, const Back* bk) {
    Expr* sum = NULL;
    for (int r = 0; r < bk->N; r++) {
        Polynomial* Pr = create_polynomial();
        for (const Term* t = p->head; t; t = t->next)
            if (t->exponent % bk->N == r) add_term(Pr, &t->coeff, (int)(t->exponent / bk->N));
        if (poly_is_zero(Pr)) { free_polynomial(Pr); continue; }
        Expr* term = create_poly_expr(composed(Pr, bk->B));
        free_polynomial(Pr);
        if (r) term = create_mul(term, root_power(bk, r));
        sum = sum ? create_add(sum, term) : term;
    }
    return sum ? sum : create_const(0);
}

static Expr* fraction_back(const Polynomial* num, const Polynomial* den, const void* bkv) {
    const Back* bk = bkv;
    Expr* top = poly_back(num, bk);
    return den ? create_div(top, poly_back(den, bk)) : top;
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

static bool half_div(Half a, Half b, Half* out);

// a/b for b of both parities: times the conjugate b0 − x·b1 over b0² − u·b1², which is even
static bool conjugate_div(Half a, Half b, Half* out) {
    Half conj = { expr_copy(b.even), create_neg(expr_copy(b.odd)) };
    Expr* norm = opt_binop(OP_SUB, create_mul(expr_copy(b.even), expr_copy(b.even)), times_u(create_mul(expr_copy(b.odd), expr_copy(b.odd))));
    half_free(&b);
    return half_div(half_mul(a, conj), (Half){ norm, NULL }, out);
}

// a/b: b0 divides each part, x·b1 swaps them (a0 + x·a1)/(x·b1) = a1/b1 + x·a0/(u·b1), both parities by the conjugate
static bool half_div(Half a, Half b, Half* out) {
    if (b.even && b.odd) return conjugate_div(a, b, out);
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
    if (ok && base.odd && mpz_cmp_ui(mpq_denref(q.val), 1) != 0) {   // (x·b)^q = (u·b²)^(q/2), exact where x·b > 0
        Rational half_q = rat_from_si(1, 2);
        rat_mul(&half_q, &half_q, &q);
        Expr* b2 = create_mul(expr_copy(base.odd), base.odd);
        *out = (Half){ create_pow(times_u(b2), create_const_rat(&half_q)), NULL };
        rat_clear(&half_q); rat_clear(&q);
        return true;
    }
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
            if (out->odd && out->even) { half_free(out); return false; }
            if (out->odd) {                             // √(x·b) = (u·b²)^(1/4) where x·b > 0
                Rational quarter = rat_from_si(1, 4);
                Expr* b2 = create_mul(expr_copy(out->odd), out->odd);
                *out = (Half){ create_pow(times_u(b2), create_const_rat(&quarter)), NULL };
                rat_clear(&quarter);
                return true;
            }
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

// sign(x)·n for n = √(c·x^(2j)) or (c·x^(2j))^q (c > 0) an odd power k of |x|: c^q·x^k; NULL for other n
static Expr* signed_abs_x(const Expr* n) {
    bool rt = n->type == EXPR_SQRT, pw = n->type == EXPR_BINOP && n->binop.op == OP_POW;
    const Expr* base = rt ? n->fn_arg : pw ? n->binop.left : NULL;
    if (!base || base->type != EXPR_POLY) return NULL;
    const Polynomial* p = base->poly;
    if (!p->head || p->head->next || p->head->exponent % 2 != 0 || mpq_sgn(p->head->coeff.val) <= 0) return NULL;
    Rational q, k;
    rat_init(&q);
    if (rt) rat_set_si(&q, 1, 2);
    else if (!sqf_constant_of(n->binop.right, &q)) { rat_clear(&q); return NULL; }
    k = rat_from_si(p->head->exponent, 1);
    rat_mul(&k, &k, &q);
    Expr* out = NULL;
    if (mpz_cmp_ui(mpq_denref(k.val), 1) == 0 && mpz_odd_p(mpq_numref(k.val))) {
        out = w_power(mpz_get_si(mpq_numref(k.val)));
        if (!rat_is_one(&p->head->coeff)) out = create_mul(create_pow(create_const_rat(&p->head->coeff), create_const_rat(&q)), out);
    }
    rat_clear(&q); rat_clear(&k);
    return out;
}

// the slot of an odd power of |x| in a term, through products, quotients, negations and the odd functions asin, atan,
// F, E and Π of their amplitude (sign(x)·g(|x|·h) = g(x·h) for odd g), with its signed replacement; NULL otherwise
static Expr** odd_x_slot(Expr** e, Expr** replacement) {
    Expr* n = *e;
    if ((*replacement = signed_abs_x(n))) return e;
    switch (n->type) {
        case EXPR_NEG: return odd_x_slot(&n->operand, replacement);
        case EXPR_ASIN: case EXPR_ATAN: return odd_x_slot(&n->fn_arg, replacement);
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI: return odd_x_slot(&n->elliptic.phi, replacement);
        case EXPR_BINOP:
            if (n->binop.op != OP_MUL && n->binop.op != OP_DIV) return NULL;
            Expr** s = odd_x_slot(&n->binop.left, replacement);
            return s ? s : odd_x_slot(&n->binop.right, replacement);
        default: return NULL;
    }
}

// a term (sign applied) times sign(x) when it has an odd power of |x|, else NULL (term taken either way when taken)
static Expr* signed_term(const Expr* term, int sign) {
    Expr* e = expr_copy(term), *replacement = NULL;
    Expr** slot = odd_x_slot(&e, &replacement);
    if (!slot) { free_expr(e); return NULL; }
    free_expr(*slot);
    *slot = replacement;
    return sign < 0 ? create_neg(e) : e;
}

// e times sign(x): the terms with an odd power of |x| made signed, the rest times one x/√(x²) (e taken)
static Expr* times_sign_of_x(Expr* e) {
    SumTerms t = { .n = 0, .ok = true };
    sum_terms_of(e, 1, &t);
    if (!t.ok) return create_mul(create_div(w_power(1), create_sqrt(w_power(2))), e);
    Expr* kept = NULL, *rest = NULL;
    for (int i = 0; i < t.n; i++) {
        Expr* s = signed_term(t.term[i], t.sign[i]);
        if (s) { kept = expr_append_sum(kept, s); continue; }
        Expr* c = expr_copy(t.term[i]);
        rest = expr_append_sum(rest, t.sign[i] < 0 ? create_neg(c) : c);
    }
    free_expr(e);
    if (rest) kept = expr_append_sum(kept, create_mul(create_div(w_power(1), create_sqrt(w_power(2))), rest));
    return kept ? kept : create_const(0);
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
    Rational q;
    rat_init(&q);
    if (e->type == EXPR_BINOP && e->binop.op == OP_POW && e->binop.left->type == EXPR_POLY && sqf_constant_of(e->binop.right, &q)) {
        const Polynomial* p = e->binop.left->poly;     // (x^n)^q = x^(n·q) when n·q is an even integer (both ≥ 0)
        Rational nq = rat_from_si(p->head ? p->head->exponent : 0, 1);
        rat_mul(&nq, &nq, &q);
        bool ok = p->head && !p->head->next && rat_is_one(&p->head->coeff) && p->head->exponent % 2 == 0 &&
                  mpz_cmp_ui(mpq_denref(nq.val), 1) == 0 && mpz_even_p(mpq_numref(nq.val));
        if (ok) { free_expr(e); e = w_power(mpz_get_si(mpq_numref(nq.val))); }
        rat_clear(&nq);
        if (ok) { rat_clear(&q); return e; }
    }
    rat_clear(&q);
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

// a factor of f (through products, quotients, negations) that is a non-integer power of c·x^j, j odd, c > 0: f is
// real only for x > 0
static bool positive_x_factor(const Expr* e) {
    if (e->type == EXPR_NEG) return positive_x_factor(e->operand);
    bool pw = e->type == EXPR_BINOP && e->binop.op == OP_POW, rt = e->type == EXPR_SQRT;
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) return positive_x_factor(e->binop.left) || positive_x_factor(e->binop.right);
    if (!pw && !rt) return false;
    Rational q;
    rat_init(&q);
    bool frac = rt || (sqf_constant_of(e->binop.right, &q) && mpz_cmp_ui(mpq_denref(q.val), 1) != 0);
    rat_clear(&q);
    Polynomial* B = frac ? polynomial_of(rt ? e->fn_arg : e->binop.left) : NULL;
    bool ok = B && B->head && !B->head->next && B->head->exponent % 2 == 1 && mpq_sgn(B->head->coeff.val) > 0;
    if (B) free_polynomial(B);
    return ok;
}

// x^e for a rational e: a polynomial or fraction when e is whole, else a power node
static Expr* x_to(const Rational* e) {
    if (mpz_cmp_ui(mpq_denref(e->val), 1) == 0) return w_power(mpz_get_si(mpq_numref(e->val)));
    if (mpz_cmp_ui(mpq_denref(e->val), 2) == 0) {      // x^m·√x
        Rational m = rat_from_si(-1, 2);
        rat_add(&m, &m, e);
        Expr* root = create_sqrt(w_power(1)), *out = rat_is_zero(&m) ? root : create_mul(w_power(mpz_get_si(mpq_numref(m.val))), root);
        rat_clear(&m);
        return out;
    }
    return create_pow(w_power(1), create_const_rat(e));
}

// for x > 0: √(c·x^(2j)) = √c·x^j and (c·x^(2j))^q = c^q·x^(2jq) everywhere in e; e taken
static Expr* positive_x_powers(Expr* e) {
    bool rt = e->type == EXPR_SQRT, pw = e->type == EXPR_BINOP && e->binop.op == OP_POW;
    Expr* base = rt ? e->fn_arg : pw ? e->binop.left : NULL;
    Rational q;
    rat_init(&q);
    if (base && base->type == EXPR_POLY && base->poly->head && !base->poly->head->next && base->poly->head->exponent % 2 == 0 &&
        base->poly->head->exponent > 0 && mpq_sgn(base->poly->head->coeff.val) > 0 && (rt ? (rat_set_si(&q, 1, 2), true) : sqf_constant_of(e->binop.right, &q))) {
        Rational ex = rat_from_si(base->poly->head->exponent, 1), c;
        rat_init(&c); rat_set(&c, &base->poly->head->coeff);
        rat_mul(&ex, &ex, &q);
        Expr* out = x_to(&ex);
        if (!rat_is_one(&c)) out = create_mul(create_pow(create_const_rat(&c), create_const_rat(&q)), out);
        rat_clear(&ex); rat_clear(&c); rat_clear(&q);
        free_expr(e);
        return out;
    }
    rat_clear(&q);
    if (e->type == EXPR_BINOP) { e->binop.left = positive_x_powers(e->binop.left); e->binop.right = positive_x_powers(e->binop.right); }
    else if (e->type == EXPR_NEG) e->operand = positive_x_powers(e->operand);
    else if (e->type == EXPR_ELLIPTIC_F || e->type == EXPR_ELLIPTIC_E || e->type == EXPR_ELLIPTIC_PI) e->elliptic.phi = positive_x_powers(e->elliptic.phi);
    else if (e->type == EXPR_ATAN || e->type == EXPR_ASIN || e->type == EXPR_SQRT) e->fn_arg = positive_x_powers(e->fn_arg);
    else if (e->type == EXPR_LN) e->ln_arg = positive_x_powers(e->ln_arg);
    return e;
}

// which part of f = h0(x²) + x·h1(x²) is integrated, and how the even one gets its sign
typedef enum { ODD_PART, EVEN_SIGNED, EVEN_POSITIVE } HalfMode;

// ∫ x^k·h(x²) by u = x²: ½∫ h(u) du (odd), or ½∫ h(u)/√u du on x > 0 and sign(x)·G(x²) (even; x > 0 only: G(x²)); h taken
static Expr* half_part(Expr* h, HalfMode mode, const char** why) {
    Rational half = rat_from_si(1, 2), one = rat_from_si(1, 1);
    Polynomial* x2 = create_polynomial();
    add_term(x2, &one, 2);
    Expr* g = create_mul(create_const_rat(&half), h);
    if (mode != ODD_PART) g = create_div(g, create_sqrt(w_power(1)));
    Expr* G = integral_of(g, why), *out = NULL;
    if (G) {
        out = exact_monomial_roots(expr_map_fractions(G, fraction_at, x2));
        if (mode == EVEN_POSITIVE) out = positive_x_powers(out);
        out = fold_surd_products(out);
        if (mode == EVEN_SIGNED) out = fold_surd_products(times_sign_of_x(out));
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
    HalfMode even = positive_x_factor(f) ? EVEN_POSITIVE : EVEN_SIGNED;
    Expr* E = h.even ? half_part(h.even, even, why) : NULL;
    bool ok = !h.even || E;
    Expr* O = ok && h.odd ? half_part(h.odd, ODD_PART, why) : NULL;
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

// --- two linear bases: f = R(x)·B1^α1·B2^α2 with α1 + α2 a half-integer, t⁴ = B2/B1 ---
//
// x = (c1·t⁴ − c2)/(a2 − a1·t⁴) (Bi = ai·x + ci) is rational in t, B1(x(t)) = E/q(t) with q a binomial quartic, and
// B1^α1·B2^α2 = B1^(n + 1/2)·t^(4·α2) (both bases positive where f is real), so f·dx = rational·√(E·q)/(sgn E·q):
// square roots only. The answer comes back with t^k = T^(k div 4)·T^((k mod 4)/4), T = B2/B1.

enum { MAX_BASES = 2 };
typedef struct {
    Polynomial* base[MAX_BASES];
    Rational alpha[MAX_BASES];
    int n;
    QFn R;                      // the rational factor
    Expr* K;                    // a constant from proportional bases (c·B)^α = c^α·B^α, NULL for 1
    bool failed;
} RootProduct;

static void root_product_free(RootProduct* p) {
    for (int i = 0; i < p->n; i++) { free_polynomial(p->base[i]); rat_clear(&p->alpha[i]); }
    qfn_free(&p->R);
    if (p->K) free_expr(p->K);
}

// c with B = c·A (c > 0), false otherwise
static bool positive_multiple_of(const Polynomial* B, const Polynomial* A, Rational* c) {
    if (polynomial_degree(B) != polynomial_degree(A)) return false;
    Rational lb, la;
    rat_init(&lb); rat_init(&la);
    poly_coeff(&lb, B, polynomial_degree(B)); poly_coeff(&la, A, polynomial_degree(A));
    rat_div(c, &lb, &la);
    Polynomial* cA = poly_scale(A, c);
    bool ok = mpq_sgn(c->val) > 0 && sqf_same_poly(cA, B);
    free_polynomial(cA);
    rat_clear(&lb); rat_clear(&la);
    return ok;
}

// R ← R·q^sign (q taken)
static void times_fraction(RootProduct* p, QFn q, int sign) {
    QFn use = sign > 0 ? q : qfn_inv(&q), m = qfn_mul(&p->R, &use);
    if (sign < 0) qfn_free(&use);
    qfn_free(&q); qfn_free(&p->R);
    p->R = m;
}

// B^(sign·α) joined to the bases (B taken): a linear base, matched exactly; fails past two
static void add_root(RootProduct* p, Polynomial* B, const Rational* alpha, int sign) {
    Rational a;
    rat_init(&a);
    rat_set(&a, alpha);
    if (sign < 0) rat_neg(&a, &a);
    Rational c;
    rat_init(&c);
    for (int i = 0; i < p->n; i++)
        if (positive_multiple_of(B, p->base[i], &c)) {  // (c·Bi)^a = c^a·Bi^a
            rat_add(&p->alpha[i], &p->alpha[i], &a);
            if (!rat_is_one(&c)) { Expr* k = create_pow(create_const_rat(&c), create_const_rat(&a)); p->K = p->K ? create_mul(p->K, k) : k; }
            free_polynomial(B); rat_clear(&a); rat_clear(&c);
            return;
        }
    rat_clear(&c);
    if (polynomial_degree(B) != 1 || p->n == MAX_BASES) { p->failed = true; free_polynomial(B); rat_clear(&a); return; }
    p->base[p->n] = B;
    rat_init(&p->alpha[p->n]); rat_set(&p->alpha[p->n], &a);
    p->n++;
    rat_clear(&a);
}

// B^q: integer q into R, otherwise a root
static void power_factor(RootProduct* p, const Expr* e, int sign) {
    Rational q;
    rat_init(&q);
    Polynomial* B = sqf_constant_of(e->binop.right, &q) ? polynomial_of(e->binop.left) : NULL;
    if (!B) p->failed = true;
    else if (mpz_cmp_ui(mpq_denref(q.val), 1) == 0) {
        long n = mpz_get_si(mpq_numref(q.val));
        Polynomial* Bn = poly_pow(B, (unsigned)(n < 0 ? -n : n));
        free_polynomial(B);
        times_fraction(p, qfn_poly(Bn), n < 0 ? -sign : sign);
        free_polynomial(Bn);
    } else add_root(p, B, &q, sign);
    rat_clear(&q);
}

// e's factors into p (sign −1 below the line)
static void product_form(const Expr* e, int sign, RootProduct* p) {
    Expr* whole = rational_subtree(e);
    if (whole) { product_form(whole, sign, p); free_expr(whole); return; }
    Rational half = rat_from_si(1, 2);
    switch (e->type) {
        case EXPR_CONST: times_fraction(p, qfn_rat(&e->constant), sign); break;
        case EXPR_VAR: { Polynomial* x = create_polynomial(); Rational one = rat_from_si(1, 1); add_term(x, &one, 1); times_fraction(p, qfn_poly(x), sign); free_polynomial(x); rat_clear(&one); break; }
        case EXPR_POLY: times_fraction(p, qfn_poly(e->poly), sign); break;
        case EXPR_RATIONAL_FN: times_fraction(p, qfn_from(poly_copy(e->ratfn.num), poly_copy(e->ratfn.den)), sign); break;
        case EXPR_NEG: { QFn m = qfn_const(-1, 1); times_fraction(p, m, 1); product_form(e->operand, sign, p); break; }
        case EXPR_SQRT: { Polynomial* B = polynomial_of(e->fn_arg); if (B) add_root(p, B, &half, sign); else p->failed = true; break; }
        case EXPR_BINOP:
            if (e->binop.op == OP_POW) power_factor(p, e, sign);
            else if (e->binop.op == OP_MUL || e->binop.op == OP_DIV) {
                product_form(e->binop.left, sign, p);
                product_form(e->binop.right, e->binop.op == OP_DIV ? -sign : sign, p);
            } else p->failed = true;
            break;
        default: p->failed = true;
    }
    rat_clear(&half);
}

// p(X) for a fraction X, by Horner over fractions
static QFn compose_fraction(const Polynomial* p, const QFn* X) {
    QFn acc = qfn_zero();
    for (int k = polynomial_degree(p); k >= 0; k--) {
        Rational c;
        rat_init(&c);
        poly_coeff(&c, p, k);
        QFn t = qfn_mul(&acc, X), ck = qfn_rat(&c), s = qfn_add(&t, &ck, 1);
        qfn_free(&acc); qfn_free(&t); qfn_free(&ck);
        acc = s;
        rat_clear(&c);
    }
    return acc;
}

static QFn qfn_compose(const QFn* f, const QFn* X) {
    QFn n = compose_fraction(f->num, X), d = compose_fraction(f->den, X), inv = qfn_inv(&d), out = qfn_mul(&n, &inv);
    qfn_free(&n); qfn_free(&d); qfn_free(&inv);
    return out;
}

// t^m as a fraction
static QFn t_power(long m) {
    Expr* e = w_power(m);
    QFn q = e->type == EXPR_POLY ? qfn_poly(e->poly) : qfn_from(poly_copy(e->ratfn.num), poly_copy(e->ratfn.den));
    free_expr(e);
    return q;
}

// a·x + c's a and c
static void linear_parts(const Polynomial* B, Rational* a, Rational* c) { poly_coeff(a, B, 1); poly_coeff(c, B, 0); }

// x(t) = (c1·t⁴ − c2)/(a2 − a1·t⁴)
static QFn x_of_t(const RootProduct* p) {
    Rational a1, c1, a2, c2;
    rat_init(&a1); rat_init(&c1); rat_init(&a2); rat_init(&c2);
    linear_parts(p->base[0], &a1, &c1); linear_parts(p->base[1], &a2, &c2);
    Polynomial* num = create_polynomial(), *den = create_polynomial();
    Rational m;
    rat_init(&m);
    add_term(num, &c1, 4); rat_neg(&m, &c2); if (!rat_is_zero(&m)) add_term(num, &m, 0);
    rat_neg(&m, &a1); add_term(den, &m, 4); if (!rat_is_zero(&a2)) add_term(den, &a2, 0);
    rat_clear(&a1); rat_clear(&c1); rat_clear(&a2); rat_clear(&c2); rat_clear(&m);
    return qfn_from(num, den);
}

// T = B2/B1 for the way back, with each base as c·B̂ (c > 0 its content, B̂ its sign kept) for writing roots
typedef struct {
    QFn T;
    Rational c;                 // c2/c1
    Polynomial* hat[MAX_BASES];
} RatioBack;

// B/c with c > 0 the content of B
static Polynomial* content_free(const Polynomial* B, Rational* c) {
    *c = poly_content(B);
    mpq_abs(c->val, c->val);
    Rational inv = rat_from_si(1, 1);
    rat_div(&inv, &inv, c);
    Polynomial* out = poly_scale(B, &inv);
    rat_clear(&inv);
    return out;
}

static RatioBack ratio_back(const RootProduct* p) {
    RatioBack rb = { .T = qfn_from(poly_copy(p->base[1]), poly_copy(p->base[0])) };
    Rational c1, c2;
    rb.hat[0] = content_free(p->base[0], &c1);
    rb.hat[1] = content_free(p->base[1], &c2);
    rat_init(&rb.c);
    rat_div(&rb.c, &c2, &c1);
    rat_clear(&c1); rat_clear(&c2);
    return rb;
}

static void ratio_back_free(RatioBack* rb) { qfn_free(&rb->T); rat_clear(&rb->c); free_polynomial(rb->hat[0]); free_polynomial(rb->hat[1]); }

// B^(r/4) for r = 1, 2, 3
static Expr* base_root(const Polynomial* B, int r) {
    if (r == 2) return create_sqrt(create_poly_expr(poly_copy(B)));
    Rational q = rat_from_si(r, 4);
    Expr* out = create_pow(create_poly_expr(poly_copy(B)), create_const_rat(&q));
    rat_clear(&q);
    return out;
}

// T^(r/4) = (c2/c1)^(r/4)·B̂2^(r/4)/B̂1^(r/4) (both bases positive where f is real)
static Expr* ratio_root(const RatioBack* rb, int r) {
    Rational q = rat_from_si(r, 4);
    Expr* k = rat_is_one(&rb->c) ? NULL : create_pow(create_const_rat(&rb->c), create_const_rat(&q));
    Expr* body = create_div(base_root(rb->hat[1], r), base_root(rb->hat[0], r));
    rat_clear(&q);
    return k ? create_mul(k, body) : body;
}

static Expr* fraction_of(const QFn* q) {
    if (polynomial_degree(q->den) <= 0) {
        Rational d, one = rat_from_si(1, 1);
        rat_init(&d);
        poly_coeff(&d, q->den, 0);
        rat_div(&d, &one, &d);
        Expr* e = create_poly_expr(poly_scale(q->num, &d));
        rat_clear(&d); rat_clear(&one);
        return e;
    }
    return create_rational_fn(poly_copy(q->num), poly_copy(q->den));
}

// p(t) = Σ_r t^r·P_r(t⁴) as Σ_r P_r(T)·T^(r/4)
static Expr* poly_back_ratio(const Polynomial* p, const RatioBack* rb) {
    const QFn* T = &rb->T;
    Expr* sum = NULL;
    for (int r = 0; r < 4; r++) {
        Polynomial* Pr = create_polynomial();
        for (const Term* t = p->head; t; t = t->next)
            if (t->exponent % 4 == r) add_term(Pr, &t->coeff, t->exponent / 4);
        if (poly_is_zero(Pr)) { free_polynomial(Pr); continue; }
        QFn v = compose_fraction(Pr, T);
        free_polynomial(Pr);
        Expr* term = fraction_of(&v);
        qfn_free(&v);
        if (r) term = create_mul(term, ratio_root(rb, r));
        sum = sum ? create_add(sum, term) : term;
    }
    return sum ? sum : create_const(0);
}

static Expr* fraction_back_ratio(const Polynomial* num, const Polynomial* den, const void* rbv) {
    const RatioBack* rb = rbv;
    Expr* top = poly_back_ratio(num, rb);
    return den ? create_div(top, poly_back_ratio(den, rb)) : top;
}

// √(n/d) with n a number written √|n|/√(±d) (exact where n/d > 0) everywhere in e; e taken
static Expr* split_number_roots(Expr* e) {
    if (e->type == EXPR_SQRT && e->fn_arg->type == EXPR_RATIONAL_FN && polynomial_degree(e->fn_arg->ratfn.num) == 0) {
        Rational n, sgn;
        rat_init(&n); rat_init(&sgn);
        poly_coeff(&n, e->fn_arg->ratfn.num, 0);
        rat_set_si(&sgn, mpq_sgn(n.val), 1);
        Rational c;                                     // n/d = (n/c)/(d/c), c > 0 the content of ±d
        Polynomial* ds = poly_scale(e->fn_arg->ratfn.den, &sgn), *d = content_free(ds, &c);
        free_polynomial(ds);
        rat_div(&n, &n, &c);
        rat_clear(&c);
        mpq_abs(n.val, n.val);
        Expr* out = create_div(create_sqrt(create_const_rat(&n)), create_sqrt(create_poly_expr(d)));
        rat_clear(&n); rat_clear(&sgn);
        free_expr(e);
        return out;
    }
    if (e->type == EXPR_BINOP) { e->binop.left = split_number_roots(e->binop.left); e->binop.right = split_number_roots(e->binop.right); }
    else if (e->type == EXPR_NEG) e->operand = split_number_roots(e->operand);
    else if (e->type == EXPR_ELLIPTIC_F || e->type == EXPR_ELLIPTIC_E || e->type == EXPR_ELLIPTIC_PI) e->elliptic.phi = split_number_roots(e->elliptic.phi);
    else if (e->type == EXPR_ATAN || e->type == EXPR_ASIN || e->type == EXPR_SQRT) e->fn_arg = split_number_roots(e->fn_arg);
    else if (e->type == EXPR_LN) e->ln_arg = split_number_roots(e->ln_arg);
    return e;
}

// the integrand in t: R(x(t))·B1^n·t^(4·α2)·x′(t)/(sgn E·q) beside √(E·q); false when B1(x(t)) is not E/q
static bool integrand_in_t(const RootProduct* p, long n, QFn* rat, Polynomial** radicand) {
    QFn X = x_of_t(p), B1 = qfn_poly(p->base[0]), B1t = qfn_compose(&B1, &X);
    bool ok = polynomial_degree(B1t.num) == 0;
    if (ok) {
        Rational E, a2;
        rat_init(&E); rat_init(&a2);
        poly_coeff(&E, B1t.num, 0);
        Rational sgn = rat_from_si(mpq_sgn(E.val), 1);
        *radicand = poly_scale(B1t.den, &E);
        QFn Rt = qfn_compose(&p->R, &X), dX = qfn_derivative(&X), acc = qfn_mul(&Rt, &dX);
        for (long i = 0; i < (n < 0 ? -n : n); i++) {   // B1^n
            QFn f = n > 0 ? qfn_copy(&B1t) : qfn_inv(&B1t), m = qfn_mul(&acc, &f);
            qfn_free(&acc); qfn_free(&f); acc = m;
        }
        rat_set_si(&a2, 4, 1); rat_mul(&a2, &a2, &p->alpha[1]);
        QFn tm = t_power(mpz_get_si(mpq_numref(a2.val))), den = qfn_poly(B1t.den), sd = qfn_rat(&sgn), w = qfn_mul(&den, &sd), winv = qfn_inv(&w);
        QFn m1 = qfn_mul(&acc, &tm);
        *rat = qfn_mul(&m1, &winv);
        qfn_free(&Rt); qfn_free(&dX); qfn_free(&acc); qfn_free(&tm); qfn_free(&den); qfn_free(&sd); qfn_free(&w); qfn_free(&winv); qfn_free(&m1);
        rat_clear(&E); rat_clear(&a2); rat_clear(&sgn);
    }
    qfn_free(&X); qfn_free(&B1); qfn_free(&B1t);
    return ok;
}

// α1 + α2 = n + 1/2 with each α of denominator 4 or 2: n; false otherwise
static bool half_integer_sum(const RootProduct* p, long* n) {
    Rational s, half = rat_from_si(1, 2);
    rat_init(&s);
    rat_add(&s, &p->alpha[0], &p->alpha[1]);
    rat_sub(&s, &s, &half);
    bool ok = mpz_cmp_ui(mpq_denref(s.val), 1) == 0;
    for (int i = 0; i < 2; i++) ok = ok && mpz_cmp_ui(mpq_denref(p->alpha[i].val), 4) <= 0 && mpz_cmp_ui(mpq_denref(p->alpha[i].val), 3) != 0;
    if (ok) *n = mpz_get_si(mpq_numref(s.val));
    rat_clear(&s); rat_clear(&half);
    return ok;
}

// R·B1^α1·B2^α2 with α2 − α1 whole as R·B2^(α2 − α1)·(B1·B2)^α1: one quadratic base (both positive where f is real);
// NULL when α2 − α1 is not whole or α1 is a half-integer
static Expr* joined_bases(const RootProduct* p) {
    Rational d;
    rat_init(&d);
    rat_sub(&d, &p->alpha[1], &p->alpha[0]);
    bool ok = mpz_cmp_ui(mpq_denref(d.val), 1) == 0 && mpz_cmp_ui(mpq_denref(p->alpha[0].val), 2) > 0;
    Expr* out = NULL;
    if (ok) {
        long m = mpz_get_si(mpq_numref(d.val));
        Polynomial* Bm = poly_pow(p->base[1], (unsigned)(m < 0 ? -m : m));
        QFn bq = qfn_poly(Bm), R = m >= 0 ? qfn_mul(&p->R, &bq) : qfn_copy(&p->R);
        if (m < 0) { QFn inv = qfn_inv(&bq), t = qfn_mul(&R, &inv); qfn_free(&R); qfn_free(&inv); R = t; }
        Expr* root = create_pow(create_poly_expr(poly_multiply(p->base[0], p->base[1])), create_const_rat(&p->alpha[0]));
        out = create_mul(fraction_of(&R), root);
        if (p->K) out = create_mul(expr_copy(p->K), out);
        free_polynomial(Bm); qfn_free(&bq); qfn_free(&R);
    }
    rat_clear(&d);
    return out;
}

static Expr* two_base_route(const Expr* f, const char** why) {
    Polynomial* one = create_polynomial();
    Rational r1 = rat_from_si(1, 1);
    add_term(one, &r1, 0);
    RootProduct p = { .n = 0, .R = qfn_poly(one), .K = NULL, .failed = false };
    free_polynomial(one); rat_clear(&r1);
    product_form(f, 1, &p);
    long n = 0;
    Expr* out = NULL;
    bool half = !p.failed && p.n == 2 && half_integer_sum(&p, &n);
    Expr* joined = !half && !p.failed && p.n == 2 ? joined_bases(&p) : NULL;   // else one quadratic base, when it joins
    if (joined) { out = integrate_radical_base(joined, why); free_expr(joined); }
    else if (!half) *why = NO_BASE;
    else {
        QFn rat;
        Polynomial* radicand = NULL;
        if (integrand_in_t(&p, n, &rat, &radicand)) {
            Expr* g = create_mul(fraction_of(&rat), create_sqrt(create_poly_expr(radicand)));
            Expr* G = integral_of(g, why);
            if (G) {
                RatioBack rb = ratio_back(&p);
                Expr* back = split_number_roots(expr_map_fractions(G, fraction_back_ratio, &rb));
                out = fold_surd_products(p.K ? create_mul(expr_copy(p.K), back) : back);
                ratio_back_free(&rb); free_expr(G);
            }
            free_expr(g); qfn_free(&rat);
        } else *why = NO_BASE;
    }
    root_product_free(&p);
    return out;
}

// --- the route ---

// ∫ f by w = B^(1/N), B = a·x + b; NULL with *why
static Expr* linear_root(const Expr* f, const Back* bk, const char** why) {
    const Polynomial* B = bk->B;
    Rational a, b, four_over_a;
    rat_init(&a); rat_init(&b); rat_init(&four_over_a);
    poly_coeff(&a, B, 1); poly_coeff(&b, B, 0);
    Polynomial* X = create_polynomial();                // (w^N − b)/a
    Rational inv = rat_from_si(1, 1), c0;
    rat_init(&c0);
    rat_div(&inv, &inv, &a);
    rat_mul(&c0, &b, &inv); rat_neg(&c0, &c0);
    add_term(X, &inv, (int)bk->N);
    if (!rat_is_zero(&c0)) add_term(X, &c0, 0);
    rat_set_si(&four_over_a, bk->N, 1); rat_div(&four_over_a, &four_over_a, &a);
    Expr* body = in_w(f, &(InW){ B, X, bk->N }), *out = NULL;
    if (!body) *why = "a root beside a function the substitution does not take (not yet)";
    else {
        Polynomial* dw = create_polynomial();           // dx/dw = (N/a)·w^(N − 1)
        add_term(dw, &four_over_a, (int)bk->N - 1);
        Expr* g = create_mul(body, create_poly_expr(dw));
        Expr* G = integral_of(g, why);
        if (G) {
            out = fold_surd_products(expr_map_fractions(G, fraction_back, bk));
            free_expr(G);
        }
        free_expr(g);
    }
    free_polynomial(X);
    rat_clear(&a); rat_clear(&b); rat_clear(&four_over_a); rat_clear(&inv); rat_clear(&c0);
    return out;
}

Expr* integrate_radical_base(const Expr* f, const char** why) {
    BaseScan s = { NULL, false, 1 };
    scan_bases(f, &s);
    Expr* out = NULL;
    if (!s.B) return NULL;
    int k = 0;
    Polynomial* half = s.mixed ? NULL : poly_half(s.B, &k);
    if (!s.mixed && s.N > 6) *why = NO_BASE;
    else if (!s.mixed && polynomial_degree(s.B) == 1) out = linear_root(f, &(Back){ s.B, s.N }, why);
    else if (half && !k) out = half_route(f, why);                         // a base in x²: u = x²
    else if (!s.mixed && polynomial_degree(s.B) == 2) out = shifted_route(f, s.B, why);
    else out = two_base_route(f, why);
    if (half) free_polynomial(half);
    if (out && !sqrt_agrees(out, f)) { free_expr(out); out = NULL; *why = "internal check failed: the answer with cube or fourth roots does not differentiate back"; }
    free_polynomial(s.B);
    return out;
}
