// ∫ f dx for a rational f with parameters whose denominator the input does not split, when a substitution lowers its
// degree: v = x + s (s = 0, or s = c_(m−1)/(m·c_m) from the denominator's top coefficients, Tschirnhaus's shift), then
// u = v^n when v·f(v − s) = H(v^n) for some n >= 2 (n the gcd of the exponents of v in v·f's numerator and
// denominator):
//   ∫ f dx = ∫ H(u)/(n·u) du,  u = (x + s)^n put back.
// x³/(a + b·x² + c·x⁴)² is (1/2)·∫ u/(a + b·u + c·u²)² du; 1/((d + z·x)·(a + b·(d + z·x)² + c·(d + z·x)⁴)) shifts to
// 1/(z·v·(a + b·v² + c·v⁴)) first. Even integrands without that x (1/(a + c·x⁴)) are not of this form: they need the
// quartic's factors over an extension.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>

// f with x replaced by x − s (an expression), as a fraction; false when it does not convert
static bool shifted(const PFrac* f, const PFrac* s, PFrac* out) {
    Expr* in_x = param_expr(pq_copy(f)), *x_minus = create_sub(create_var("x"), param_expr(pq_copy(s)));
    Expr* moved = param_subst_x(in_x, x_minus);
    const char* why = NULL;
    bool ok = param_to_pfrac(moved, out, &why);
    free_expr(in_x); free_expr(x_minus); free_expr(moved);
    return ok;
}

// the gcd of the nonzero exponents of x in p, folded into *g
static void exponent_gcd(const MPoly* p, int* g) {
    for (int k = 1; k <= mv_degree(p, 'x'); k++) {
        MPoly c = mv_coeff(p, 'x', k);
        if (!mv_is_zero(&c)) {
            int a = *g, b = k;
            while (b) { int t = a % b; a = b; b = t; }
            *g = a;
        }
        mv_free(&c);
    }
}

// p(x^(1/n)): x^(k·n) → x^k (every exponent a multiple of n)
static MPoly deflated(const MPoly* p, int n) {
    MPoly out = mv_zero();
    for (int k = 0; k * n <= mv_degree(p, 'x'); k++) {
        MPoly c = mv_coeff(p, 'x', k * n), term = mv_times_power(&c, 'x', k), sum = mv_add(&out, &term, 1);
        mv_free(&c); mv_free(&term); mv_free(&out);
        out = sum;
    }
    return out;
}

// H(u) with v·g(v) = H(v^n), v·g reduced first (v·1/(v·Q(v²)) = 1/Q(v²)), into *out; false when n < 2
static bool h_of(const PFrac* g, PFrac* out, int* n) {
    PFrac v = pq_from_mp(mv_var('x')), vg = pq_mul(g, &v);
    *n = 0;
    exponent_gcd(&vg.num, n);
    exponent_gcd(&vg.den, n);
    bool ok = *n >= 2 && pq_make(deflated(&vg.num, *n), deflated(&vg.den, *n), out);
    pq_free(&v); pq_free(&vg);
    return ok;
}

// H(u)/(n·u) as an expression whose divisors n·u and H's denominator are written apart (the router splits along the
// factors the input writes)
static Expr* integrand_in_u(PFrac h, int n) {
    return create_div(param_expr(h), create_mul(create_const(n), create_var("x")));
}

// the substitution: the shift s and the power n
typedef struct {
    PFrac shift;
    int n;
} Change;

// g with the input's written factors P(x) as hints in u, each that becomes P_u(u) with P(v − s) = P_u(v^n): the
// router splits (d + z·u)·(a + b·u + c·u²) along them
static Expr* with_hints(Expr* g, const Expr* e, const Change* c) {
    MPoly* hints;
    int count = param_hints(e, &hints);
    for (int i = 0; i < count; i++) {
        PFrac moved, h = pq_from_mp(hints[i]);
        int g_n = 0;
        if (mv_degree(&h.num, 'x') > 0 && shifted(&h, &c->shift, &moved)) {
            exponent_gcd(&moved.num, &g_n);
            if (g_n % c->n == 0 && mv_degree(&moved.den, 'x') <= 0) {
                PFrac in_u = { deflated(&moved.num, c->n), mv_const_si(1) };   // param_with_hint copies it
                g = param_with_hint(g, &in_u);
                pq_free(&in_u);
            }
            pq_free(&moved);
        }
        pq_free(&h);
    }
    free(hints);
    return g;
}

// the shift s = c_(m−1)/(m·c_m) of the denominator (zero when it has no x^(m−1) term)
static PFrac tschirnhaus(const PFrac* f) {
    int m = mv_degree(&f->den, 'x');
    PFrac shift;
    MPoly top = mv_coeff(&f->den, 'x', m), next = mv_coeff(&f->den, 'x', m - 1), mm = mv_const_si(m), down = mv_mul(&top, &mm);
    if (!pq_make(next, down, &shift)) shift = pq_const_si(0);
    mv_free(&top); mv_free(&mm);
    return shift;
}

// an integer exponent of a power node, into *k
static bool constant_exponent(const Expr* e, long* k) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW || e->binop.right->type != EXPR_CONST) return false;
    const Rational* r = &e->binop.right->constant;
    if (mpz_cmp_ui(mpq_denref(r->val), 1) != 0 || !mpz_fits_slong_p(mpq_numref(r->val))) return false;
    *k = mpz_get_si(mpq_numref(r->val));
    return true;
}

Expr* param_folded(const Expr* e) {
    long outer, inner;
    if (constant_exponent(e, &outer) && constant_exponent(e->binop.left, &inner))
        return create_binop_expr(OP_POW, param_folded(e->binop.left->binop.left), create_const(outer * inner));
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, param_folded(e->binop.left), param_folded(e->binop.right));
        case EXPR_NEG: return create_neg(param_folded(e->operand));
        case EXPR_LN: return create_ln(param_folded(e->ln_arg));
        case EXPR_ATAN: case EXPR_ATANH: case EXPR_SQRT: return create_function(e->type, param_folded(e->fn_arg));
        default: return expr_copy(e);
    }
}

// every case's answer in u put back as u = (x + s)^n
static void put_back(ParamIntegral* out, const PFrac* s, int n) {
    Expr* u = create_binop_expr(OP_POW, create_add(create_var("x"), param_expr(pq_copy(s))), create_const(n));
    if (pq_is_zero(s)) { free_expr(u); u = create_binop_expr(OP_POW, create_var("x"), create_const(n)); }
    for (int i = 0; i < out->n_cases; i++) {
        Expr* back = param_subst_x(out->cases[i].answer, u), *tidy = param_folded(back);
        free_expr(out->cases[i].answer); free_expr(back);
        out->cases[i].answer = tidy;
    }
    free_expr(u);
}

// one try with the shift c->shift (c->n found here); e for its written factors
static bool with_shift(const Expr* e, Change* c, const ParamAssumptions* assume, ParamIntegral* out) {
    PFrac f, g, h;
    const char* why = NULL;
    if (!param_to_pfrac(e, &f, &why)) return false;
    bool ok = shifted(&f, &c->shift, &g);
    pq_free(&f);
    if (!ok) return false;
    ok = h_of(&g, &h, &c->n);
    pq_free(&g);
    if (!ok) return false;
    Expr* integrand = with_hints(integrand_in_u(h, c->n), e, c);
    ok = integrate_params_generic(integrand, assume, out);
    free_expr(integrand);
    if (ok) put_back(out, &c->shift, c->n);
    return ok;
}

bool integrate_power_substituted(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    PFrac f;
    const char* why = NULL;
    if (!param_to_pfrac(e, &f, &why)) return false;
    bool high = mv_degree(&f.den, 'x') >= 3;
    Change c[2] = { { pq_const_si(0), 0 }, { high ? tschirnhaus(&f) : pq_const_si(0), 0 } };
    pq_free(&f);
    bool ok = high && with_shift(e, &c[0], assume, out);
    if (!ok && high && !pq_is_zero(&c[1].shift)) { free_param_integral(out); *out = (ParamIntegral){ 0 }; ok = with_shift(e, &c[1], assume, out); }
    if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; }
    pq_free(&c[0].shift); pq_free(&c[1].shift);
    return ok;
}

// --- any integrand: u = x^n when f = x^(n−1)·G(x^n), G with roots and functions too ---
// x^5/((d + z·x²)·sqrt(a + b·x² + c·x⁴)) = x·G(x²): (1/2)·∫ u²/((d + z·u)·sqrt(a + b·u + c·u²)) du; x³·asin(c + d·x²),
// 1/(x⁷·sqrt(a + b·x³)) likewise. Tried only after every route refuses f, so their answers stay.

// x^k: x itself or x to an integer power
static bool x_power(const Expr* e, long* k) {
    if (e->type == EXPR_VAR) { *k = 1; return true; }
    return e->type == EXPR_BINOP && e->binop.op == OP_POW && e->binop.left->type == EXPR_VAR && constant_exponent(e, k);
}

// g ← gcd(g, |k|)
static void fold_gcd(long* g, long k) {
    long a = *g, b = k < 0 ? -k : k;
    while (b) { long t = a % b; a = b; b = t; }
    *g = a;
}

// a polynomial or rational-function node (numbers only) as a fraction
static bool numeric_fraction(const Expr* e, PFrac* out) {
    const char* why = NULL;
    return (e->type == EXPR_POLY || e->type == EXPR_RATIONAL_FN) && param_to_pfrac(e, out, &why);
}

// the gcd of every exponent of x in the fraction into *g
static void fraction_gcd(const PFrac* f, long* g) {
    int n = (int)*g;
    exponent_gcd(&f->num, &n);
    exponent_gcd(&f->den, &n);
    *g = n;
}

// the gcd of every exponent of x in e into *g; false for a node it cannot read (a RootSum)
static bool tree_gcd(const Expr* e, long* g) {
    long k;
    PFrac f;
    if (x_power(e, &k)) { fold_gcd(g, k); return true; }
    if (numeric_fraction(e, &f)) { fraction_gcd(&f, g); pq_free(&f); return true; }
    switch (e->type) {
        case EXPR_CONST: case EXPR_PARAM: case EXPR_TRIG: return true;
        case EXPR_PFRAC: fraction_gcd(e->pfrac, g); return true;
        case EXPR_BINOP: return tree_gcd(e->binop.left, g) && tree_gcd(e->binop.right, g);
        case EXPR_NEG: return tree_gcd(e->operand, g);
        case EXPR_LN: return tree_gcd(e->ln_arg, g);
        case EXPR_ATAN: case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return tree_gcd(e->fn_arg, g);
        default: return false;
    }
}

// the lowest power of x in every term of p
static int lowest_x(const MPoly* p) {
    int k = p->n ? p->t[0].e['x' - 'a'] : 0;
    for (int i = 1; i < p->n; i++) if (p->t[i].e['x' - 'a'] < k) k = p->t[i].e['x' - 'a'];
    return k;
}

// p / x^k (every term divisible)
static MPoly x_divided(const MPoly* p, int k) {
    MPoly out = mv_copy(p);
    for (int i = 0; i < out.n; i++) out.t[i].e['x' - 'a'] -= k;
    return out;
}

// a fraction x^j·N/(x^i·D) as N/D, j − i into *m with the sign
static Expr* fraction_without_x(const PFrac* f, int sign, long* m) {
    int j = lowest_x(&f->num), i = lowest_x(&f->den);
    *m += sign * (j - i);
    PFrac out;
    pq_make(x_divided(&f->num, j), x_divided(&f->den, i), &out);
    return param_expr(out);
}

// the monomial factors x^k of f's top-level product summed into *m (divisors negative), each replaced by 1
static Expr* without_monomials(const Expr* e, int sign, long* m) {
    long k;
    if (x_power(e, &k)) { *m += sign * k; return create_const(1); }
    if (e->type == EXPR_PFRAC) return fraction_without_x(e->pfrac, sign, m);   // x/(c·d·x² + c²)
    PFrac f;
    if (numeric_fraction(e, &f)) { Expr* out = fraction_without_x(&f, sign, m); pq_free(&f); return out; }   // x as a polynomial node
    if (e->type == EXPR_NEG) return create_neg(without_monomials(e->operand, sign, m));
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) {
        Expr* l = without_monomials(e->binop.left, sign, m);
        Expr* r = without_monomials(e->binop.right, e->binop.op == OP_DIV ? -sign : sign, m);
        return create_binop_expr(e->binop.op, l, r);
    }
    return expr_copy(e);
}

// a fraction with x^k → x^(k/n)
static Expr* deflated_fraction(const PFrac* f, long n) {
    PFrac p;
    pq_make(deflated(&f->num, (int)n), deflated(&f->den, (int)n), &p);
    return param_expr(p);
}

// x^k → x^(k/n) everywhere (every k a multiple of n)
static Expr* deflated_tree(const Expr* e, long n) {
    long k;
    PFrac f;
    if (x_power(e, &k)) return k == n ? create_var("x") : create_pow(create_var("x"), create_const(k / n));
    if (numeric_fraction(e, &f)) { Expr* out = deflated_fraction(&f, n); pq_free(&f); return out; }
    switch (e->type) {
        case EXPR_PFRAC: return deflated_fraction(e->pfrac, n);
        case EXPR_BINOP: return create_binop_expr(e->binop.op, deflated_tree(e->binop.left, n), deflated_tree(e->binop.right, n));
        case EXPR_NEG: return create_neg(deflated_tree(e->operand, n));
        case EXPR_LN: return create_ln(deflated_tree(e->ln_arg, n));
        case EXPR_ATAN: case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return create_function(e->type, deflated_tree(e->fn_arg, n));
        default: return expr_copy(e);
    }
}

// x^k for an integer k (1 for 0)
static Expr* x_to(long k) {
    if (!k) return create_const(1);
    return k == 1 ? create_var("x") : create_pow(create_var("x"), create_const(k));
}

bool integrate_any_power_substituted(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    long m = 0, n = 0;
    Expr* rest = without_monomials(e, 1, &m);
    fold_gcd(&n, m + 1);                               // x·f = x^(m+1)·rest
    bool ok = tree_gcd(rest, &n) && n >= 2;
    if (ok) {
        Expr* in_u = create_div(create_mul(x_to((m + 1) / n), deflated_tree(rest, n)), create_mul(create_const(n), create_var("x")));
        ok = integrate_params_generic(in_u, assume, out);
        free_expr(in_u);
        if (!ok) {                                     // x^((m+1)/n − 1) at once: x/x reads as x outside exp, sin and cos
            free_param_integral(out);
            in_u = create_div(create_mul(x_to((m + 1) / n - 1), deflated_tree(rest, n)), create_const(n));
            ok = integrate_params_generic(in_u, assume, out);
            free_expr(in_u);
        }
        PFrac zero = pq_const_si(0);
        if (ok) put_back(out, &zero, (int)n);
        pq_free(&zero);
    }
    free_expr(rest);
    if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; }
    return ok;
}

// whether e is u^0 (a constant exponent 0)
static bool zero_power(const Expr* e) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW) return false;
    PFrac q;
    const char* why = NULL;
    if (!param_to_pfrac(e->binop.right, &q, &why)) return false;
    bool zero = pq_is_zero(&q);
    pq_free(&q);
    return zero;
}

Expr* param_without_zero_powers(const Expr* e, bool* changed) {
    if (zero_power(e)) { *changed = true; return create_const(1); }
    switch (e->type) {
        case EXPR_BINOP:
            return create_binop_expr(e->binop.op, param_without_zero_powers(e->binop.left, changed), param_without_zero_powers(e->binop.right, changed));
        case EXPR_NEG: return create_neg(param_without_zero_powers(e->operand, changed));
        case EXPR_LN: return create_ln(param_without_zero_powers(e->ln_arg, changed));
        case EXPR_ATAN: case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return create_function(e->type, param_without_zero_powers(e->fn_arg, changed));
        default: return expr_copy(e);
    }
}

Expr* param_without_monomials(const Expr* e, long* m) {
    *m = 0;
    return without_monomials(e, 1, m);
}
