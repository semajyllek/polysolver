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
#include "factor.h"
#include <stdlib.h>
#include <string.h>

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
    PFrac one = pq_const_si(1);
    bool unit = pq_eq(c, &one);
    pq_free(&one);
    if (unit) return e;                                 // 1·e is e, −1·e is −e
    PFrac minus = pq_const_si(-1);
    bool negative = pq_eq(c, &minus);
    pq_free(&minus);
    if (negative) return create_neg(e);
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


// --- special functions: simple poles under a linear exponent (Ei, or Ci and Si), a quadratic exponent (erf, erfi,
// or the Fresnel integrals). Only for the integrand as given (param_special_allowed): substitutions and parts would
// carry the answer through walkers and back in as an integrand ---

#define NO_ELEMENTARY "no elementary antiderivative for generic values of the parameters (a pole of order 1 times exp, sin or cos, " \
                      "as in exp(a*x)/x or sin(a*x)/x); values where it may exist are not determined"

// p at x = ρ (ρ in K); false when a denominator vanishes there
static bool pq_at(const PFrac* p, const PFrac* rho, PFrac* out) {
    PFrac v[2];
    const MPoly* part[2] = { &p->num, &p->den };
    for (int j = 0; j < 2; j++) {                      // Horner in x over K
        v[j] = pq_const_si(0);
        for (int k = mv_degree(part[j], 'x'); k >= 0; k--) {
            PFrac c = pq_from_mp(mv_coeff(part[j], 'x', k)), t = pq_mul(&v[j], rho), u = pq_add(&t, &c, 1);
            pq_free(&c); pq_free(&t); pq_free(&v[j]);
            v[j] = u;
        }
    }
    bool ok = pq_div(&v[0], &v[1], out);
    pq_free(&v[0]); pq_free(&v[1]);
    return ok;
}

static bool cq_at(const CFrac* a, const PFrac* rho, CFrac* out) {
    if (!pq_at(&a->re, rho, &out->re)) return false;
    if (!pq_at(&a->im, rho, &out->im)) { pq_free(&out->re); return false; }
    return true;
}

// a linear factor p·x + q of the denominator and its multiplicity
typedef struct {
    MPoly factor;
    int mult;
} Linear;

typedef struct {
    Linear* f;
    int n;
} Linears;

static void linears_free(Linears* l) { for (int k = 0; k < l->n; k++) mv_free(&l->f[k].factor); free(l->f); }

static void linears_add(Linears* l, MPoly f, int mult) {
    l->f = realloc(l->f, sizeof(Linear) * (size_t)(l->n + 1));
    l->f[l->n++] = (Linear){ f, mult };
}

// a squarefree part of multiplicity mult as linear factors: itself when linear, else (parameter-free) its factors
// over Q; false when one is not linear
static bool split_part(Linears* l, const MPoly* part, int mult) {
    int d = mv_degree(part, 'x');
    if (d <= 0) return true;
    if (d == 1) { linears_add(l, mv_copy(part), mult); return true; }
    if (mv_has_params(part)) return false;
    Polynomial* p = mv_to_poly(part);
    Factorization* fz = factorize(p);
    bool ok = fz != NULL;
    for (int k = 0; ok && k < fz->count; k++) {
        ok = polynomial_degree(fz->factors[k]) == 1;
        if (ok) linears_add(l, mv_from_poly(fz->factors[k]), mult * fz->multiplicities[k]);
    }
    if (fz) free_factorization(fz);
    free_polynomial(p);
    return ok;
}

// D = Π L^m with L linear (Yun's squarefree parts, then each split); false when a factor is not linear
static bool linear_factors(const MPoly* D, Linears* out) {
    *out = (Linears){ NULL, 0 };
    MPoly dd = mv_derivative(D, 'x'), g = mv_gcd(D, &dd), c = mv_zero(), d = mv_zero(), y = mv_zero();
    mv_divexact(D, &g, &c);
    mv_divexact(&dd, &g, &y);
    MPoly dc = mv_derivative(&c, 'x');
    d = mv_add(&y, &dc, -1);
    bool ok = true;
    for (int i = 1; ok && mv_degree(&c, 'x') > 0; i++) {
        MPoly a = mv_gcd(&c, &d), c2 = mv_zero(), y2 = mv_zero();
        ok = split_part(out, &a, i);
        mv_divexact(&c, &a, &c2);
        mv_divexact(&d, &a, &y2);
        MPoly dc2 = mv_derivative(&c2, 'x'), d2 = mv_add(&y2, &dc2, -1);
        mv_free(&a); mv_free(&c); mv_free(&d); mv_free(&y2); mv_free(&dc2);
        c = c2; d = d2;
    }
    mv_free(&dd); mv_free(&g); mv_free(&c); mv_free(&d); mv_free(&y); mv_free(&dc);
    if (!ok) linears_free(out);
    return ok;
}

// the root ρ = −q/p of p·x + q
static PFrac root_of(const MPoly* L) {
    PFrac p = pq_from_mp(mv_coeff(L, 'x', 1)), q = pq_from_mp(mv_coeff(L, 'x', 0)), zero = pq_const_si(0), mq = pq_add(&zero, &q, -1), rho;
    pq_div(&mq, &p, &rho);
    pq_free(&p); pq_free(&q); pq_free(&zero); pq_free(&mq);
    return rho;
}

// the residue β at ρ of ∫ r·e^(α·x) after parts: Σ_k c_k·α^(k−1)/(k−1)!, c_k the coefficient of (x − ρ)^(−k)
// (∫ e^(αx)/(x − ρ)^k = −e^(αx)/((k − 1)(x − ρ)^(k−1)) + α/(k − 1)·∫ e^(αx)/(x − ρ)^(k−1))
static bool residue_at(const CFrac* r, const Linear* L, const CFrac* alpha, CFrac* beta) {
    OverOne o = over_one(r);
    MPoly Lm = mv_pow(&L->factor, (unsigned)L->mult), rest = mv_zero(), pm = mv_zero();
    MPoly p = mv_coeff(&L->factor, 'x', 1);
    pm = mv_pow(&p, (unsigned)L->mult);
    bool ok = mv_divexact(&o.den, &Lm, &rest);         // g = r·(x − ρ)^m = N/(c·rest·p^m)
    PFrac rho = root_of(&L->factor);
    CFrac g = cf_const(0, 0);
    *beta = cf_const(0, 0);
    if (ok) {
        MPoly below = mv_mul(&rest, &pm), below2 = mv_mul(&below, &o.content);
        PFrac inv;
        pq_make(mv_const_si(1), below2, &inv);
        CFrac scale = cf_real(inv);
        cf_free(&g);
        g = cf_mul(&o.num, &scale);
        cf_free(&scale); mv_free(&below);
    }
    Rational fact = rat_from_si(1, 1);
    for (int j = 0; ok && j < L->mult; j++) {           // c_(m−j) = g^(j)(ρ)/j!, weighted by α^(m−j−1)/(m−j−1)!
        int k = L->mult - j;
        CFrac at;
        ok = cq_at(&g, &rho, &at);
        if (!ok) break;
        CFrac ak = cf_const(1, 0);
        Rational w = rat_from_si(1, 1);
        for (int i = 1; i < k; i++) { CFrac t = cf_mul(&ak, alpha); cf_free(&ak); ak = t; Rational ii = rat_from_si(i, 1); rat_div(&w, &w, &ii); rat_clear(&ii); }
        rat_div(&w, &w, &fact);                         // 1/((k − 1)!·j!)
        CFrac wk = cf_real(pq_from_mp(mv_const(&w))), t1 = cf_mul(&at, &ak), t2 = cf_mul(&t1, &wk), sum = cf_add(beta, &t2, 1);
        cf_free(beta); *beta = sum;
        cf_free(&at); cf_free(&ak); cf_free(&wk); cf_free(&t1); cf_free(&t2); rat_clear(&w);
        CFrac dg = cf_derivative(&g);
        cf_free(&g); g = dg;
        Rational jj = rat_from_si(j + 1, 1);
        rat_mul(&fact, &fact, &jj);
        rat_clear(&jj);
    }
    rat_clear(&fact);
    cf_free(&g); pq_free(&rho);
    mv_free(&Lm); mv_free(&rest); mv_free(&pm); mv_free(&p);
    cf_free(&o.num); mv_free(&o.den); mv_free(&o.content);
    if (!ok) cf_free(beta);
    return ok;
}

// p·e1 + q·e2 for p, q in K (zero terms left out; NULL when both are)
static Expr* combination(ParamAnswer* a, const PFrac* p, Expr* e1, const PFrac* q, Expr* e2) {
    Expr* l = e1 ? times_fraction(a, p, e1) : NULL, *r = e2 ? times_fraction(a, q, e2) : NULL;
    return l && r ? create_add(l, r) : l ? l : r;
}

static Expr* times_exp(Expr* e, const PFrac* k) { return !e || pq_is_zero(k) ? e : create_mul(e, create_exp(param_expr(pq_copy(k)))); }

// e^(w(ρ))·Ei(α·(x − ρ)) times β for a real exponent; for w = E + i·F with F = γ·x + f0 and E free of x, the pair
// 2·Re(β·e^(w(ρ))·(Ci + i·Si)(γ·(x − ρ))) (Ei(i·t) and Ci(t) + i·Si(t) differ by a constant)
static Expr* pole_term(ParamAnswer* a, const CFrac* w, const CFrac* beta, const PFrac* rho) {
    CFrac at, alpha = cf_derivative(w);
    cq_at(w, rho, &at);
    MPoly xm = mv_var('x');
    PFrac x = pq_from_mp(xm), t = pq_add(&x, rho, -1);
    Expr* out;
    if (pq_is_zero(&w->im)) {
        PFrac arg = pq_mul(&alpha.re, &t);
        out = times_exp(times_fraction(a, &beta->re, create_function(EXPR_EI, param_expr(arg))), &at.re);
    } else {                                            // B = β·e^(i·φ): 2·Re B·Ci − 2·Im B·Si
        PFrac arg = pq_mul(&alpha.im, &t), two = pq_const_si(2), m2 = pq_const_si(-2);
        PFrac br = pq_mul(&beta->re, &two), bi = pq_mul(&beta->im, &two), nbr = pq_mul(&beta->re, &m2), nbi = pq_mul(&beta->im, &m2);
        Expr* ci = create_function(EXPR_CI, param_expr(pq_copy(&arg))), *si = create_function(EXPR_SI, param_expr(pq_copy(&arg)));
        Expr *re, *im;
        if (pq_is_zero(&at.im)) { re = times_fraction(a, &br, ci); im = times_fraction(a, &nbi, si); }
        else {                                          // Re B = βr·cos φ − βi·sin φ, Im B = βr·sin φ + βi·cos φ
            Expr* c = create_cos(param_expr(pq_copy(&at.im))), *s = create_sin(param_expr(pq_copy(&at.im)));
            Expr* reB = combination(a, &br, expr_copy(c), &nbi, expr_copy(s)), *imB = combination(a, &nbr, s, &nbi, c);
            re = reB ? create_mul(reB, ci) : (free_expr(ci), NULL);
            im = imB ? create_mul(imB, si) : (free_expr(si), NULL);
        }
        out = times_exp(re && im ? create_add(re, im) : re ? re : im, &at.re);
        pq_free(&arg); pq_free(&two); pq_free(&m2); pq_free(&br); pq_free(&bi); pq_free(&nbr); pq_free(&nbi);
    }
    cf_free(&at); cf_free(&alpha); pq_free(&x); pq_free(&t);
    return out;
}

// the condition k ≠ 0 for k in K (its numerator)
static void nonzero_constant(ParamAnswer* a, const PFrac* k) { if (!mv_is_const(&k->num)) answer_nonzero(a, &k->num); }

// ∫ r·e^w for w = α·x + w0: the poles' residues β as Ei (or Ci, Si) terms, the rest elementary (y·e^w, checked)
static const char* linear_exponent_term(ParamAnswer* a, const ExpTerm* t) {
    const CFrac* w = &t->exponent;
    if (pq_has_x(&w->re) && pq_has_x(&w->im)) return "Ei of a complex argument (exp times sin or cos over a pole)";
    CFrac alpha = cf_derivative(w);
    OverOne o = over_one(&t->coefficient);
    Linears L;
    bool split = linear_factors(&o.den, &L);
    cf_free(&o.num); mv_free(&o.den); mv_free(&o.content);
    if (!split) { cf_free(&alpha); return "a denominator that does not split into linear factors under exp, sin or cos"; }
    CFrac rest = cf_copy(&t->coefficient);
    Expr* specials = NULL;
    bool ok = true;
    for (int k = 0; ok && k < L.n; k++) {
        CFrac beta;
        ok = residue_at(&t->coefficient, &L.f[k], &alpha, &beta);
        if (!ok) break;
        PFrac rho = root_of(&L.f[k].factor), x = pq_from_mp(mv_var('x')), xr = pq_add(&x, &rho, -1), one = pq_const_si(1), inv;
        pq_div(&one, &xr, &inv);
        CFrac pole = cf_real(inv), part = cf_mul(&beta, &pole), next = cf_add(&rest, &part, -1);
        cf_free(&rest); rest = next;
        if (!cf_is_zero(&beta)) { Expr* term = pole_term(a, w, &beta, &rho); if (term) specials = specials ? create_add(specials, term) : term; }
        MPoly slope = mv_coeff(&L.f[k].factor, 'x', 1);
        if (!mv_is_const(&slope)) answer_nonzero(a, &slope);
        mv_free(&slope);
        cf_free(&beta); cf_free(&pole); cf_free(&part); pq_free(&rho); pq_free(&x); pq_free(&xr); pq_free(&one);
    }
    CFrac y;
    if (ok) ok = cf_is_zero(&rest) ? (y = cf_const(0, 0), true) : solve_rde(&alpha, &rest, &y);
    if (ok) {
        Expr* elementary = cf_is_zero(&y) ? NULL : real_form(a, &y, w);
        if (elementary) answer_add(a, elementary);
        if (specials) answer_add(a, specials);
        nonzero_constant(a, pq_is_zero(&alpha.re) ? &alpha.im : &alpha.re);
        cf_free(&y);
    } else if (specials) free_expr(specials);
    cf_free(&rest); cf_free(&alpha); linears_free(&L);
    return ok ? NULL : NO_ELEMENTARY;
}


// sqrt(k) for k in K known positive: exact for a rational square or a monomial with even powers, else sqrt(k)
static Expr* root_expr(const PFrac* k) {
    bool monomial = k->num.n == 1 && k->den.n == 1;
    for (int v = 0; monomial && v < MP_VARS; v++) monomial = k->num.t[0].e[v] % 2 == 0 && k->den.t[0].e[v] % 2 == 0;
    if (monomial) {
        Rational r, root;
        rat_init(&r); rat_init(&root);
        rat_div(&r, &k->num.t[0].c, &k->den.t[0].c);
        mpz_t a, b;
        mpz_inits(a, b, NULL);
        bool square = mpq_sgn(r.val) > 0 && mpz_root(a, mpq_numref(r.val), 2) && mpz_root(b, mpq_denref(r.val), 2);   // never a negative
        if (square) {                                   // Π letter^(e/2) times the rational root
            mpq_set_num(root.val, a); mpq_set_den(root.val, b); mpq_canonicalize(root.val);
            MPoly up = mv_const(&root), down = mv_const_si(1);
            for (int v = 0; v < MP_VARS; v++) {
                MPoly u = mv_times_power(&up, (char)('a' + v), k->num.t[0].e[v] / 2), d = mv_times_power(&down, (char)('a' + v), k->den.t[0].e[v] / 2);
                mv_free(&up); mv_free(&down); up = u; down = d;
            }
            PFrac q;
            pq_make(up, down, &q);
            mpz_clears(a, b, NULL); rat_clear(&r); rat_clear(&root);
            return param_expr(q);
        }
        mpz_clears(a, b, NULL); rat_clear(&r); rat_clear(&root);
    }
    return create_sqrt(param_expr(pq_copy(k)));
}

// the constant 1, as whatever node param_expr made of it
static bool is_one(const Expr* e) {
    char* t = expr_to_string(e);
    bool one = strcmp(t, "1") == 0;
    free(t);
    return one;
}

// l·r and l/r with factors and divisors 1 left out (both taken)
static Expr* product(Expr* l, Expr* r) {
    if (is_one(l)) { free_expr(l); return r; }
    if (is_one(r)) { free_expr(r); return l; }
    return create_mul(l, r);
}

static Expr* quotient(Expr* l, Expr* r) {
    if (is_one(r)) { free_expr(r); return l; }
    return create_div(l, r);
}

// the sign key of k in K (num·den, primitive) and its unit's sign; the sign when the assumptions decide it, else 0
static int constant_sign(ParamAnswer* a, const PFrac* k, MPoly* key, int* unit) {
    MPoly nd = mv_mul(&k->num, &k->den);
    Rational u;
    rat_init(&u);
    *key = mv_primitive(&nd, &u);
    *unit = rat_is_negative(&u) ? -1 : 1;
    rat_clear(&u); mv_free(&nd);
    if (mv_is_const(key)) return *unit;
    bool strict = false;
    return param_sign(key, a->assume, &strict) * *unit;
}

// the term for each sign of k (the key recorded as nonzero): one form when the sign is known, else a split
static void by_sign(ParamAnswer* a, const PFrac* k, Expr* positive, Expr* negative) {
    MPoly key;
    int unit, sign = constant_sign(a, k, &key, &unit);
    if (!mv_is_const(&key)) answer_nonzero(a, &key);
    if (sign > 0) { answer_add(a, positive); free_expr(negative); mv_free(&key); }
    else if (sign < 0) { answer_add(a, negative); free_expr(positive); mv_free(&key); }
    else answer_split(a, unit > 0 ? (SplitTerm){ key, positive, negative } : (SplitTerm){ key, negative, positive });
}

// x + h as an expression
static Expr* shifted_x(const PFrac* h) {
    PFrac x = pq_from_mp(mv_var('x')), s = pq_add(&x, h, 1);
    pq_free(&x);
    return param_expr(s);
}

// c·e^k·∫ e^(q·(x + h)²) for real q: √π/(2√(−q))·erf(√(−q)·(x + h)) when q < 0, √π/(2√q)·erfi(√q·(x + h)) when q > 0
static void erf_terms(ParamAnswer* a, const PFrac* c, const PFrac* q, const PFrac* h, const PFrac* k) {
    PFrac zero = pq_const_si(0), mq = pq_add(&zero, q, -1), half = pq_const_si(1), two = pq_const_si(2), c2;
    pq_div(c, &two, &c2);
    Expr* form[2];
    for (int j = 0; j < 2; j++) {                       // j = 0: q > 0 (erfi), j = 1: q < 0 (erf)
        const PFrac* g = j ? &mq : q;
        Expr* inner = product(root_expr(g), shifted_x(h));
        Expr* f = quotient(create_mul(create_sqrt(create_pi()), create_function(j ? EXPR_ERF : EXPR_ERFI, inner)), root_expr(g));
        form[j] = times_exp(times_fraction(a, &c2, f), k);
    }
    by_sign(a, q, form[0], form[1]);
    pq_free(&zero); pq_free(&mq); pq_free(&half); pq_free(&two); pq_free(&c2);
}

// the Fresnel form's inputs: c·e^(iψ)·∫ e^(iγ·(x + h)²) with g = |γ| and σ its sign
typedef struct {
    const CFrac* c;
    const PFrac* g;
    int sigma;
    const PFrac* psi;
    const PFrac* h;
} FresnelIn;

// 2·Re(B·∫ e^(iγ·t²)) = √π/(√2·√g)·(2·Re B·C(z) − σ·2·Im B·S(z)), B = c·e^(iψ), z = √2·√g/√π·t; with
// Re B = cr·cos ψ − ci·sin ψ and Im B = cr·sin ψ + ci·cos ψ
static Expr* fresnel_form(ParamAnswer* a, const FresnelIn* in) {
    PFrac two = pq_const_si(2), ms = pq_const_si(-2 * in->sigma);
    PFrac cr2 = pq_mul(&in->c->re, &two), ci2 = pq_mul(&in->c->im, &two), crs = pq_mul(&in->c->re, &ms), cis = pq_mul(&in->c->im, &ms);
    PFrac zero = pq_const_si(0), nci2 = pq_add(&zero, &ci2, -1);
    PFrac twice = pq_mul(in->g, &two);                 // √(2g), exact when it can be
    Expr* z = product(create_div(root_expr(&twice), create_sqrt(create_pi())), shifted_x(in->h));
    Expr* cfun = create_function(EXPR_FRESNEL_C, expr_copy(z)), *sfun = create_function(EXPR_FRESNEL_S, z);
    Expr* sum;
    if (pq_is_zero(in->psi)) sum = combination(a, &cr2, cfun, &cis, sfun);      // cr·C − σ·ci·S, doubled
    else {
        Expr* co = create_cos(param_expr(pq_copy(in->psi))), *sn = create_sin(param_expr(pq_copy(in->psi)));
        Expr* reB = combination(a, &cr2, expr_copy(co), &nci2, expr_copy(sn));    // 2·Re B
        Expr* imB = combination(a, &crs, sn, &cis, co);                           // −σ·2·Im B
        Expr* cterm = reB ? create_mul(reB, cfun) : (free_expr(cfun), NULL), *sterm = imB ? create_mul(imB, sfun) : (free_expr(sfun), NULL);
        sum = cterm && sterm ? create_add(cterm, sterm) : cterm ? cterm : sterm;
    }
    if (!sum) { pq_free(&two); pq_free(&ms); pq_free(&cr2); pq_free(&ci2); pq_free(&crs); pq_free(&cis); pq_free(&zero); pq_free(&nci2); pq_free(&twice); return NULL; }
    Expr* scale = quotient(create_sqrt(create_pi()), root_expr(&twice));
    pq_free(&two); pq_free(&ms); pq_free(&cr2); pq_free(&ci2); pq_free(&crs); pq_free(&cis); pq_free(&zero); pq_free(&nci2); pq_free(&twice);
    return create_mul(scale, sum);
}

// h = a1/(2·a2) and the constant left after completing the square, a0 − a1²/(4·a2)
static void completed_square(const PFrac* a2, const PFrac* a1, const PFrac* a0, PFrac* h, PFrac* k) {
    PFrac two = pq_const_si(2), four = pq_const_si(4), d2 = pq_mul(&two, a2), d4 = pq_mul(&four, a2), sq = pq_mul(a1, a1), q;
    pq_div(a1, &d2, h);
    pq_div(&sq, &d4, &q);
    *k = pq_add(a0, &q, -1);
    pq_free(&two); pq_free(&four); pq_free(&d2); pq_free(&d4); pq_free(&sq); pq_free(&q);
}

// the pair 2·Re(c·e^w) integrated for w = e0 + i·(γ2·x² + γ1·x + γ0): Fresnel C and S by the sign of γ2
static void fresnel_terms(ParamAnswer* a, const CFrac* c, const CFrac* w) {
    CFrac w2 = coefficient(w, 2), w1 = coefficient(w, 1), w0 = coefficient(w, 0);
    PFrac h, psi, zero = pq_const_si(0), neg = pq_add(&zero, &w2.im, -1);
    completed_square(&w2.im, &w1.im, &w0.im, &h, &psi);
    Expr* pos = times_exp(fresnel_form(a, &(FresnelIn){ c, &w2.im, 1, &psi, &h }), &w0.re);
    Expr* negf = times_exp(fresnel_form(a, &(FresnelIn){ c, &neg, -1, &psi, &h }), &w0.re);
    if (pos && negf) by_sign(a, &w2.im, pos, negf);
    else { if (pos) free_expr(pos); if (negf) free_expr(negf); }
    cf_free(&w2); cf_free(&w1); cf_free(&w0); pq_free(&h); pq_free(&psi); pq_free(&zero); pq_free(&neg);
}

// ∫ r·e^w for a quadratic w and a polynomial r: r = Q' + w'·Q + c (Q from the top, exactly), so Q·e^w plus c·∫ e^w,
// an erf or erfi for a real w, the Fresnel integrals for w = e0 + i·F (sin, cos of a quadratic)
static const char* quadratic_exponent_term(ParamAnswer* a, const ExpTerm* t) {
    const CFrac* w = &t->exponent;
    if (mv_degree(&t->coefficient.re.den, 'x') > 0 || mv_degree(&t->coefficient.im.den, 'x') > 0)
        return "a pole beside exp, sin or cos of a quadratic (not an erf or Fresnel integral)";
    bool real = pq_is_zero(&w->im), fresnel = !pq_has_x(&w->re) && mv_degree(&w->im.num, 'x') == 2;
    if (!real && !fresnel) return "exp of a quadratic beside sin or cos of another argument";
    CFrac R = cf_copy(&t->coefficient), Q = cf_const(0, 0), dw = cf_derivative(w), w2 = coefficient(w, 2), two = cf_const(2, 0), d2 = cf_mul(&two, &w2);
    for (int k = cf_degree(&R); k >= 1; k--) {          // the top coefficient of R removed by q·x^(k−1)
        CFrac rk = coefficient(&R, k), q, term, dt, wt, both, next, nq;
        cf_div(&rk, &d2, &q);
        term = monomial(&q, k - 1); dt = cf_derivative(&term); wt = cf_mul(&dw, &term); both = cf_add(&dt, &wt, 1);
        next = cf_add(&R, &both, -1); nq = cf_add(&Q, &term, 1);
        cf_free(&R); cf_free(&Q); R = next; Q = nq;
        cf_free(&rk); cf_free(&q); cf_free(&term); cf_free(&dt); cf_free(&wt); cf_free(&both);
    }
    bool ok = cf_degree(&R) <= 0;                       // exact: R a constant
    if (ok) {
        Expr* elementary = cf_is_zero(&Q) ? NULL : real_form(a, &Q, w);
        if (elementary) answer_add(a, elementary);
        if (!cf_is_zero(&R) && real) {
            CFrac w1 = coefficient(w, 1), w0 = coefficient(w, 0);
            PFrac h, k;
            completed_square(&w2.re, &w1.re, &w0.re, &h, &k);
            erf_terms(a, &R.re, &w2.re, &h, &k);
            cf_free(&w1); cf_free(&w0); pq_free(&h); pq_free(&k);
        } else if (!cf_is_zero(&R)) fresnel_terms(a, &R, w);
    }
    cf_free(&R); cf_free(&Q); cf_free(&dw); cf_free(&w2); cf_free(&two); cf_free(&d2);
    return ok ? NULL : "a remainder that is not constant after the erf reduction";
}

// --- integration ---

// ∫ r·exp(w) for w with x: y·exp(w) and its conjugate, in real form; NULL, or why not
static const char* exponential_term(ParamAnswer* a, const ExpTerm* t) {
    CFrac dw = cf_derivative(&t->exponent), y;
    bool ok = solve_rde(&dw, &t->coefficient, &y);
    cf_free(&dw);
    if (!ok) {                                          // special functions, for the integrand as given only
        int degree = cf_degree(&t->exponent);
        if (degree > 2) return "no elementary antiderivative for generic values of the parameters (exp, sin or cos of a polynomial of "
                               "degree 3 or more: an incomplete gamma function); values where it may exist are not determined";
        if (!param_special_allowed()) return NO_ELEMENTARY;
        return degree == 1 ? linear_exponent_term(a, t) : quadratic_exponent_term(a, t);
    }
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
