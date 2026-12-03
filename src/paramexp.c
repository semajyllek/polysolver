// ∫ f dx for f = Σ r_j·exp(w_j) with r_j in K(i)(x) and w_j in K(i)[x], K = Q(a, b, ...): exponentials, sines and
// cosines with parameters, as complex exponentials (sin F = (e^(iF) − e^(−iF))/(2i), cos F = (e^(iF) + e^(−iF))/2).
//
// The tree is read into such a sum (products merged: exp(u)·exp(w) = exp(u + w)). The part with w = 0 is a rational
// function (paramint.c); a term with w free of x is that constant times a rational integral; any other term needs y in
// K(i)(x) with y' + w'·y = r (the Risch differential equation; then ∫ r·exp(w) = y·exp(w)). As in risch.c, y has poles
// only where r has, one order higher, so a simple pole of r means no solution for generic parameters (∫ exp(a*x)/x,
// ∫ sin(a*x)/x); otherwise y = q/h with h = gcd(D, D') and q from h·q' + (w'·h − h')·q = N·h²/D, solved from the top.
// Each y is checked exactly. The input is real, so the terms come in conjugate pairs: one of each is solved and the
// pair written back as 2·exp(E)·(Re y·cos F − Im y·sin F) for w = E + i·F. Where y's coefficients are defined, the
// answer holds: d/dx (y·exp(w)) = (y' + w'·y)·exp(w) for every value of the parameters, even where w' vanishes.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>

enum { MAX_POWER = 20 };                                // the largest power of a sum expanded

#define ONLY_EXP "only exp, sin and cos are supported together with parameters here (not ln mixed with them, inverse functions or roots)"

// --- K(i)(x): re + i·im ---

typedef struct {
    PFrac re, im;
} CFrac;

static CFrac cf_real(PFrac re) { return (CFrac){ re, pq_const_si(0) }; }
static CFrac cf_const(long re, long im) { return (CFrac){ pq_const_si(re), pq_const_si(im) }; }
static CFrac cf_copy(const CFrac* a) { return (CFrac){ pq_copy(&a->re), pq_copy(&a->im) }; }
static void cf_free(CFrac* a) { pq_free(&a->re); pq_free(&a->im); }
static bool cf_is_zero(const CFrac* a) { return pq_is_zero(&a->re) && pq_is_zero(&a->im); }
static bool cf_eq(const CFrac* a, const CFrac* b) { return pq_eq(&a->re, &b->re) && pq_eq(&a->im, &b->im); }
static bool cf_has_x(const CFrac* a) { return pq_has_x(&a->re) || pq_has_x(&a->im); }

static CFrac cf_add(const CFrac* a, const CFrac* b, int sign) { return (CFrac){ pq_add(&a->re, &b->re, sign), pq_add(&a->im, &b->im, sign) }; }

// f[0]·f[1] + sign·f[2]·f[3], for the parts of a product
static PFrac cross(const PFrac* f[4], int sign) {
    PFrac pq = pq_mul(f[0], f[1]), rs = pq_mul(f[2], f[3]), out = pq_add(&pq, &rs, sign);
    pq_free(&pq); pq_free(&rs);
    return out;
}

// (a + ib)(c + id) = (ac − bd) + i(ad + bc)
static CFrac cf_mul(const CFrac* x, const CFrac* y) {
    return (CFrac){ cross((const PFrac*[4]){ &x->re, &y->re, &x->im, &y->im }, -1), cross((const PFrac*[4]){ &x->re, &y->im, &x->im, &y->re }, 1) };
}

static CFrac cf_conj(const CFrac* a) {
    PFrac zero = pq_const_si(0);
    CFrac c = { pq_copy(&a->re), pq_add(&zero, &a->im, -1) };
    pq_free(&zero);
    return c;
}

// x/y = x·conj(y)/(c² + d²), nonzero over a real field; false for y = 0
static bool cf_div(const CFrac* x, const CFrac* y, CFrac* out) {
    if (cf_is_zero(y)) return false;
    PFrac norm = cross((const PFrac*[4]){ &y->re, &y->re, &y->im, &y->im }, 1);
    CFrac cy = cf_conj(y), t = cf_mul(x, &cy);
    pq_div(&t.re, &norm, &out->re);
    pq_div(&t.im, &norm, &out->im);
    pq_free(&norm); cf_free(&cy); cf_free(&t);
    return true;
}

static CFrac cf_derivative(const CFrac* a) { return (CFrac){ pq_derivative(&a->re, 'x'), pq_derivative(&a->im, 'x') }; }

// the degree in x of a polynomial over K(i) (-1 for 0)
static int cf_degree(const CFrac* a) {
    int r = pq_is_zero(&a->re) ? -1 : mv_degree(&a->re.num, 'x'), i = pq_is_zero(&a->im) ? -1 : mv_degree(&a->im.num, 'x');
    return r > i ? r : i;
}

// --- exponential sums ---

typedef struct {
    CFrac coefficient;              // r, in K(i)(x)
    CFrac exponent;                 // w, in K(i)[x] (0 for the rational part)
} ExpTerm;

typedef struct {
    ExpTerm* t;
    int n;
} ExpSum;

static void sum_free(ExpSum* s) {
    for (int i = 0; i < s->n; i++) { cf_free(&s->t[i].coefficient); cf_free(&s->t[i].exponent); }
    free(s->t);
    *s = (ExpSum){ NULL, 0 };
}

// r·exp(w) added to s (merged with a term of the same w, dropped when it cancels), both taken
static void sum_add_term(ExpSum* s, CFrac r, CFrac w) {
    for (int i = 0; i < s->n; i++) {
        if (!cf_eq(&s->t[i].exponent, &w)) continue;
        CFrac sum = cf_add(&s->t[i].coefficient, &r, 1);
        cf_free(&s->t[i].coefficient); cf_free(&r); cf_free(&w);
        s->t[i].coefficient = sum;
        if (cf_is_zero(&sum)) { cf_free(&s->t[i].coefficient); cf_free(&s->t[i].exponent); s->t[i] = s->t[--s->n]; }
        return;
    }
    if (cf_is_zero(&r)) { cf_free(&r); cf_free(&w); return; }
    s->t = realloc(s->t, (size_t)(s->n + 1) * sizeof(ExpTerm));
    s->t[s->n++] = (ExpTerm){ r, w };
}

static ExpSum single_term(CFrac r, CFrac w) {
    ExpSum s = { NULL, 0 };
    sum_add_term(&s, r, w);
    return s;
}

static ExpSum sum_plus(const ExpSum* a, const ExpSum* b, int sign) {
    ExpSum s = { NULL, 0 };
    CFrac zero = cf_const(0, 0);
    for (int i = 0; i < a->n; i++) sum_add_term(&s, cf_copy(&a->t[i].coefficient), cf_copy(&a->t[i].exponent));
    for (int i = 0; i < b->n; i++) sum_add_term(&s, cf_add(&zero, &b->t[i].coefficient, sign), cf_copy(&b->t[i].exponent));
    cf_free(&zero);
    return s;
}

static ExpSum sum_times(const ExpSum* a, const ExpSum* b) {
    ExpSum s = { NULL, 0 };
    for (int i = 0; i < a->n; i++)
        for (int j = 0; j < b->n; j++)
            sum_add_term(&s, cf_mul(&a->t[i].coefficient, &b->t[j].coefficient), cf_add(&a->t[i].exponent, &b->t[j].exponent, 1));
    return s;
}

// 1/b for a single nonzero term: (1/r)·exp(−w); false otherwise
static bool sum_inverse(const ExpSum* b, ExpSum* out) {
    if (b->n != 1) return false;
    CFrac one = cf_const(1, 0), zero = cf_const(0, 0), r;
    bool ok = cf_div(&one, &b->t[0].coefficient, &r);
    if (ok) *out = single_term(r, cf_add(&zero, &b->t[0].exponent, -1));
    cf_free(&one); cf_free(&zero);
    return ok;
}

// --- reading the tree ---

static const char* sum_of(const Expr* e, ExpSum* out);

// a function's argument: a polynomial in x over K
static const char* polynomial_argument(const Expr* arg, PFrac* w) {
    const char* why = NULL;
    if (!param_to_pfrac(arg, w, &why)) return why;
    if (mv_degree(&w->den, 'x') <= 0) return NULL;
    pq_free(w);
    return "exp, sin and cos of a rational function that is not a polynomial are not supported with parameters";
}

// exp(w), or sin/cos(F) as two exponentials e^(±iF): sin = −(i/2)·e^(iF) + (i/2)·e^(−iF), cos = ½·e^(iF) + ½·e^(−iF)
static const char* function_term(const Expr* e, ExpSum* out) {
    PFrac w;
    const char* why = polynomial_argument(e->fn_arg, &w);
    if (why) return why;
    if (e->type == EXPR_EXP) { *out = single_term(cf_const(1, 0), cf_real(w)); return NULL; }
    PFrac zero = pq_const_si(0), one = pq_const_si(1), two = pq_const_si(2), minus_w = pq_add(&zero, &w, -1), h;
    pq_div(&one, &two, &h);
    bool sine = e->type == EXPR_SIN;
    CFrac c_plus = sine ? (CFrac){ pq_const_si(0), pq_add(&zero, &h, -1) } : (CFrac){ pq_copy(&h), pq_const_si(0) };
    CFrac c_minus = sine ? (CFrac){ pq_const_si(0), pq_copy(&h) } : (CFrac){ pq_copy(&h), pq_const_si(0) };
    *out = single_term(c_plus, (CFrac){ pq_const_si(0), w });
    sum_add_term(out, c_minus, (CFrac){ pq_const_si(0), minus_w });
    pq_free(&zero); pq_free(&one); pq_free(&two); pq_free(&h);
    return NULL;
}

// base^k for an integer k, |k| <= MAX_POWER (a negative k needs a single term)
static const char* power_of(const ExpSum* base, const Expr* exponent, ExpSum* out) {
    PFrac k;
    const char* why = NULL;
    if (!param_to_pfrac(exponent, &k, &why)) return why;
    bool integer = mv_is_const(&k.num) && mv_is_const(&k.den) && (k.num.n == 0 || mpz_cmp_ui(mpq_denref(k.num.t[0].c.val), 1) == 0);
    long n = integer && k.num.n ? mpz_get_si(mpq_numref(k.num.t[0].c.val)) : 0;
    pq_free(&k);
    if (!integer || labs(n) > MAX_POWER) return "exponents must be integers (at most 20 in size) with exp, sin, cos and parameters";
    ExpSum b = { NULL, 0 }, acc = single_term(cf_const(1, 0), cf_const(0, 0));
    if (n < 0 && !sum_inverse(base, &b)) { sum_free(&acc); return "a power below 0 of a sum with exp, sin or cos is not supported with parameters"; }
    const ExpSum* factor = n < 0 ? &b : base;
    for (long i = 0; i < labs(n); i++) { ExpSum next = sum_times(&acc, factor); sum_free(&acc); acc = next; }
    sum_free(&b);
    *out = acc;
    return NULL;
}

// operands[0] op operands[1] for + − · /, and the power for ^ (e's right side)
static const char* combined(const Expr* e, const ExpSum operands[2], ExpSum* out) {
    const ExpSum *l = &operands[0], *r = &operands[1];
    ExpSum inverse;
    switch (e->binop.op) {
        case OP_ADD: *out = sum_plus(l, r, 1); return NULL;
        case OP_SUB: *out = sum_plus(l, r, -1); return NULL;
        case OP_MUL: *out = sum_times(l, r); return NULL;
        case OP_DIV:
            if (!sum_inverse(r, &inverse)) return "division by a sum with exp, sin or cos (or by zero) is not supported with parameters";
            *out = sum_times(l, &inverse);
            sum_free(&inverse);
            return NULL;
        case OP_POW: return power_of(l, e->binop.right, out);
    }
    return "unknown operator";
}

static const char* binop_sum(const Expr* e, ExpSum* out) {
    ExpSum operands[2] = { { NULL, 0 }, { NULL, 0 } };
    const char* why = sum_of(e->binop.left, &operands[0]);
    if (why) return why;
    if (e->binop.op != OP_POW && (why = sum_of(e->binop.right, &operands[1]))) { sum_free(&operands[0]); return why; }
    why = combined(e, operands, out);
    sum_free(&operands[0]); sum_free(&operands[1]);
    return why;
}

static const char* sum_of(const Expr* e, ExpSum* out) {
    PFrac r;
    const char* why = NULL;
    switch (e->type) {
        case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return function_term(e, out);
        case EXPR_BINOP: return binop_sum(e, out);
        case EXPR_NEG: {
            ExpSum inner, zero = { NULL, 0 };
            if ((why = sum_of(e->operand, &inner))) return why;
            *out = sum_plus(&zero, &inner, -1);
            sum_free(&inner);
            return NULL;
        }
        case EXPR_CONST: case EXPR_VAR: case EXPR_PARAM: case EXPR_PFRAC: case EXPR_POLY: case EXPR_RATIONAL_FN:
            if (!param_to_pfrac(e, &r, &why)) return why;
            *out = single_term(cf_real(r), cf_const(0, 0));
            return NULL;
        default: return ONLY_EXP;
    }
}

// --- the Risch differential equation over K(i) ---

// the coefficient of x^k of a polynomial over K(i)
static CFrac coefficient(const CFrac* p, int k) {
    CFrac c;
    pq_make(mv_coeff(&p->re.num, 'x', k), mv_copy(&p->re.den), &c.re);
    pq_make(mv_coeff(&p->im.num, 'x', k), mv_copy(&p->im.den), &c.im);
    return c;
}

// c·x^k
static CFrac monomial(const CFrac* c, int k) {
    MPoly one = mv_const_si(1);
    CFrac xk = cf_real(pq_from_mp(mv_times_power(&one, 'x', k))), t = cf_mul(c, &xk);
    mv_free(&one); cf_free(&xk);
    return t;
}

// the equation A·q' + B·q = C over K(i)[x], A = h real, deg B >= deg A (triangular from the top); y = q/h
typedef struct {
    CFrac a, b, c;
    MPoly h;
} PolyRde;

static void poly_rde_free(PolyRde* r) { cf_free(&r->a); cf_free(&r->b); cf_free(&r->c); mv_free(&r->h); }

// q from the top: each step cancels the leading term of the rest; false when a rest of lower degree than B is left
static bool solve_poly_rde(const PolyRde* r, CFrac* q) {
    CFrac rest = cf_copy(&r->c), lb = coefficient(&r->b, cf_degree(&r->b));
    *q = cf_const(0, 0);
    while (!cf_is_zero(&rest) && cf_degree(&rest) >= cf_degree(&r->b)) {
        CFrac lr = coefficient(&rest, cf_degree(&rest)), c, t, dt, at, bt, s, next, nq;
        cf_div(&lr, &lb, &c);
        t = monomial(&c, cf_degree(&rest) - cf_degree(&r->b));
        dt = cf_derivative(&t); at = cf_mul(&r->a, &dt); bt = cf_mul(&r->b, &t); s = cf_add(&at, &bt, 1);
        next = cf_add(&rest, &s, -1); nq = cf_add(q, &t, 1);
        cf_free(&lr); cf_free(&c); cf_free(&t); cf_free(&dt); cf_free(&at); cf_free(&bt); cf_free(&s);
        cf_free(&rest); cf_free(q);
        rest = next; *q = nq;
    }
    bool solved = cf_is_zero(&rest);
    cf_free(&rest); cf_free(&lb);
    if (!solved) cf_free(q);
    return solved;
}

// r = N/(c·D) with one real denominator: D primitive in x, c its content, N's parts polynomials over K
typedef struct {
    CFrac num;
    MPoly den, content;
} OverOne;

static OverOne over_one(const CFrac* r) {
    MPoly g = mv_gcd(&r->re.den, &r->im.den), prod = mv_mul(&r->re.den, &r->im.den), lcm = mv_zero(), fr = mv_zero(), fi = mv_zero();
    mv_divexact(&prod, &g, &lcm);
    mv_divexact(&lcm, &r->re.den, &fr);
    mv_divexact(&lcm, &r->im.den, &fi);
    OverOne o = { { pq_from_mp(mv_mul(&r->re.num, &fr)), pq_from_mp(mv_mul(&r->im.num, &fi)) }, mv_zero(), mv_content(&lcm, 'x') };
    mv_divexact(&lcm, &o.content, &o.den);
    mv_free(&g); mv_free(&prod); mv_free(&lcm); mv_free(&fr); mv_free(&fi);
    return o;
}

// the equation for q: h = gcd(D, D'); false for a simple pole
static bool reduce_rde(const CFrac* dw, const CFrac* r, PolyRde* out) {
    OverOne o = over_one(r);
    MPoly dd = mv_derivative(&o.den, 'x'), h = mv_gcd(&o.den, &dd), h2 = mv_mul(&h, &h), q = mv_zero();
    bool ok = mv_divexact(&h2, &o.den, &q);              // D | h² iff every pole has order >= 2
    if (ok) {
        CFrac hp = cf_real(pq_from_mp(mv_copy(&h))), dh = cf_derivative(&hp), fh = cf_mul(dw, &hp), scale;
        PFrac factor;
        pq_make(mv_copy(&q), mv_copy(&o.content), &factor);
        scale = cf_real(factor);
        out->a = hp;
        out->b = cf_add(&fh, &dh, -1);
        out->c = cf_mul(&o.num, &scale);
        out->h = h;
        cf_free(&dh); cf_free(&fh); cf_free(&scale);
    } else mv_free(&h);
    cf_free(&o.num); mv_free(&o.den); mv_free(&o.content);
    mv_free(&dd); mv_free(&h2); mv_free(&q);
    return ok;
}

// y with y' + w'·y = r, checked exactly; false when there is none for generic parameters
static bool solve_rde(const CFrac* dw, const CFrac* r, CFrac* y) {
    PolyRde eq;
    CFrac q;
    if (!reduce_rde(dw, r, &eq)) return false;
    bool ok = solve_poly_rde(&eq, &q);
    if (ok) {
        CFrac hp = cf_real(pq_from_mp(mv_copy(&eq.h))), dy, wy, lhs;
        cf_div(&q, &hp, y);
        dy = cf_derivative(y); wy = cf_mul(dw, y); lhs = cf_add(&dy, &wy, 1);
        ok = cf_eq(&lhs, r);                             // the solution is unique, so this checks everything
        if (!ok) cf_free(y);
        cf_free(&q); cf_free(&hp); cf_free(&dy); cf_free(&wy); cf_free(&lhs);
    }
    poly_rde_free(&eq);
    return ok;
}

// --- writing back in real form ---

// whether w = E + iF is the representative of its conjugate pair: F = 0, or F's leading coefficient positive
static bool representative(const CFrac* w) {
    if (pq_is_zero(&w->im)) return true;
    Rational unit;
    rat_init(&unit);
    MPoly p = mv_primitive(&w->im.num, &unit);
    bool positive = !rat_is_negative(&unit);
    rat_clear(&unit); mv_free(&p);
    return positive;
}

// c·e for c in K(x) (NULL for c = 0, e freed), c's conditions recorded
static Expr* times_fraction(ParamAnswer* a, const PFrac* c, Expr* e) {
    if (pq_is_zero(c)) { free_expr(e); return NULL; }
    return create_mul(param_fraction_expr(a, c), e);
}

// y·exp(w) + conj: y·exp(E) for F = 0, else 2·exp(E)·(Re y·cos F − Im y·sin F) (exp(E) left out for E = 0)
static Expr* real_form(ParamAnswer* a, const CFrac* y, const CFrac* w) {
    Expr* trig = NULL;
    if (pq_is_zero(&w->im)) trig = pq_is_zero(&y->re) ? NULL : param_fraction_expr(a, &y->re);
    else {
        PFrac two = pq_const_si(2), minus_two = pq_const_si(-2), p = pq_mul(&two, &y->re), q = pq_mul(&minus_two, &y->im);
        Expr* c = times_fraction(a, &p, create_cos(param_expr(pq_copy(&w->im))));
        Expr* s = times_fraction(a, &q, create_sin(param_expr(pq_copy(&w->im))));
        trig = c && s ? create_add(c, s) : c ? c : s;
        pq_free(&two); pq_free(&minus_two); pq_free(&p); pq_free(&q);
    }
    if (!trig || pq_is_zero(&w->re)) return trig;
    return create_mul(trig, create_exp(param_expr(pq_copy(&w->re))));
}

// --- integration ---

// ∫ r·exp(w) for w with x: y·exp(w) and its conjugate, in real form; NULL, or why not
static const char* exponential_term(ParamAnswer* a, const ExpTerm* t) {
    CFrac dw = cf_derivative(&t->exponent), y;
    bool ok = solve_rde(&dw, &t->coefficient, &y);
    cf_free(&dw);
    if (!ok) return "no elementary antiderivative for generic values of the parameters (a pole of order 1 times exp, sin or cos, "
                    "as in exp(a*x)/x or sin(a*x)/x); values where it may exist are not determined";
    Expr* term = real_form(a, &y, &t->exponent);
    if (term) answer_add(a, term);
    cf_free(&y);
    return NULL;
}

// c (real, in K(x)) times a constant factor (NULL for 1, taken)
typedef struct {
    const PFrac* c;
    Expr* factor;
} Piece;

// ∫ c dx times the factor, into the answer
static const char* constant_times(ParamAnswer* a, Piece piece, const Expr* e) {
    const PFrac* c = piece.c;
    Expr* factor = piece.factor;
    ParamAnswer part = { .assume = a->assume };
    const char* why = add_rational_integral(&part, c, e);
    if (!why) {
        if (factor) answer_times(&part, factor);
        answer_merge(a, &part);
    }
    answer_free(&part);
    if (factor) free_expr(factor);
    return why;
}

// ∫ r·exp(w) + conj for w free of x: exp(E)·∫ r for F = 0, else exp(E)·(cos F·∫ 2·Re r − sin F·∫ 2·Im r)
static const char* constant_factor_term(ParamAnswer* a, const ExpTerm* t, const Expr* e) {
    const CFrac* w = &t->exponent;
    Expr* ee = pq_is_zero(&w->re) ? NULL : create_exp(param_expr(pq_copy(&w->re)));
    if (pq_is_zero(&w->im)) return constant_times(a, (Piece){ &t->coefficient.re, ee }, e);
    PFrac two = pq_const_si(2), minus_two = pq_const_si(-2), p = pq_mul(&two, &t->coefficient.re), q = pq_mul(&minus_two, &t->coefficient.im);
    Expr* c = create_cos(param_expr(pq_copy(&w->im))), *s = create_sin(param_expr(pq_copy(&w->im)));
    if (ee) { c = create_mul(c, expr_copy(ee)); s = create_mul(s, ee); }
    const char* why = constant_times(a, (Piece){ &p, c }, e);
    if (!why) why = constant_times(a, (Piece){ &q, s }, e);
    else free_expr(s);
    pq_free(&two); pq_free(&minus_two); pq_free(&p); pq_free(&q);
    return why;
}

// one term (the representative of its pair) into the answer
static const char* term_integral(ParamAnswer* a, const ExpTerm* t, const Expr* e) {
    if (!representative(&t->exponent)) return NULL;     // written together with its conjugate
    if (cf_is_zero(&t->exponent)) return add_rational_integral(a, &t->coefficient.re, e);
    if (!cf_has_x(&t->exponent)) return constant_factor_term(a, t, e);
    return exponential_term(a, t);
}

bool integrate_exp_params(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    ExpSum s;
    if ((out->reason = sum_of(e, &s))) return false;
    ParamAnswer a = { .assume = assume };
    for (int i = 0; i < s.n && !out->reason; i++) out->reason = term_integral(&a, &s.t[i], e);
    bool ok = !out->reason && answer_cases(&a, out);
    answer_free(&a);
    sum_free(&s);
    return ok;
}
