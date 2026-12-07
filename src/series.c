// Truncated generalized power series in t (series.h): arithmetic with exact orders, and the elementary functions by
// Taylor series at the constant term (exp, ln, sin, cos, (1 + w)^r) or by f(a) = f(c0) + ∫ f'(a)·a' dt for the
// inverse functions, which gives Puiseux exponents at their branch points (asin near 1).
#include "series.h"
#include <stdlib.h>
#include <string.h>

// the reason a computation needs more terms: the caller retries with a higher working precision
const char* const SER_MORE_TERMS = "more terms are needed";

static long gcd_l(long a, long b) { while (b) { long r = a % b; a = b; b = r; } return a < 0 ? -a : a; }
static long lcm_l(long a, long b) { return a / gcd_l(a, b) * b; }

static Series blank(long n, long val, int count) {
    Series s = { n, val, count < 0 ? 0 : count, NULL };
    s.c = malloc((size_t)(s.count ? s.count : 1) * sizeof(PFrac));
    for (int k = 0; k < s.count; k++) s.c[k] = pq_const_si(0);
    return s;
}

Series ser_constant(const PFrac* c, int count) {
    Series s = blank(1, 0, count);
    if (count > 0) { pq_free(&s.c[0]); s.c[0] = pq_copy(c); }
    return s;
}

Series ser_monomial(long num, long den, int count) {
    Series s = blank(den, num, count);
    if (count > 0) { pq_free(&s.c[0]); s.c[0] = pq_const_si(1); }
    return s;
}

Series ser_copy(const Series* a) {
    Series s = blank(a->n, a->val, a->count);
    for (int k = 0; k < a->count; k++) { pq_free(&s.c[k]); s.c[k] = pq_copy(&a->c[k]); }
    return s;
}

void ser_free(Series* a) {
    for (int k = 0; k < a->count; k++) pq_free(&a->c[k]);
    free(a->c);
    a->c = NULL; a->count = 0;
}

long ser_order_num(const Series* a, long n) { return (a->val + a->count) * (n / a->n); }

void ser_normalize(Series* a) {
    int z = 0;
    while (z < a->count && pq_is_zero(&a->c[z])) z++;
    if (!z) return;
    for (int k = 0; k < z; k++) pq_free(&a->c[k]);
    memmove(a->c, a->c + z, (size_t)(a->count - z) * sizeof(PFrac));
    a->count -= z;
    a->val += z;
}

// a with exponent step 1/n (n a multiple of a->n): zeros between the old terms
static Series spread(const Series* a, long n) {
    long m = n / a->n;
    Series s = blank(n, a->val * m, a->count * (int)m);
    for (int k = 0; k < a->count; k++) { pq_free(&s.c[k * m]); s.c[k * m] = pq_copy(&a->c[k]); }
    return s;
}

Series ser_add(const Series* a, const Series* b, int sign) {
    long n = lcm_l(a->n, b->n);
    Series A = spread(a, n), B = spread(b, n);
    long oa = A.val + A.count, ob = B.val + B.count, order = oa < ob ? oa : ob, val = A.val < B.val ? A.val : B.val;
    if (val > order) val = order;
    Series s = blank(n, val, (int)(order - val));
    for (int k = 0; k < s.count; k++) {
        long e = val + k;
        PFrac* x = (e >= A.val && e < oa) ? &A.c[e - A.val] : NULL, *y = (e >= B.val && e < ob) ? &B.c[e - B.val] : NULL;
        PFrac zero = pq_const_si(0), sum = pq_add(x ? x : &zero, y ? y : &zero, sign);
        pq_free(&s.c[k]); pq_free(&zero);
        s.c[k] = sum;
    }
    ser_free(&A); ser_free(&B);
    return s;
}

Series ser_mul(const Series* a, const Series* b) {
    long n = lcm_l(a->n, b->n);
    Series A = spread(a, n), B = spread(b, n);
    long oa = A.val + A.count, ob = B.val + B.count, val = A.val + B.val;
    long order = A.val + ob < B.val + oa ? A.val + ob : B.val + oa;
    Series s = blank(n, val, (int)(order - val));
    for (int i = 0; i < A.count; i++) {
        if (pq_is_zero(&A.c[i])) continue;
        for (int j = 0; j < B.count && i + j < s.count; j++) {
            if (pq_is_zero(&B.c[j])) continue;
            PFrac p = pq_mul(&A.c[i], &B.c[j]), sum = pq_add(&s.c[i + j], &p, 1);
            pq_free(&p); pq_free(&s.c[i + j]);
            s.c[i + j] = sum;
        }
    }
    ser_free(&A); ser_free(&B);
    return s;
}

bool ser_inverse(const Series* a, Series* out) {
    Series A = ser_copy(a);
    ser_normalize(&A);
    if (A.count == 0) { ser_free(&A); return false; }
    Series s = blank(A.n, -A.val, A.count);
    PFrac one = pq_const_si(1), inv;
    pq_div(&one, &A.c[0], &inv);
    pq_free(&s.c[0]);
    s.c[0] = pq_copy(&inv);
    for (int k = 1; k < s.count; k++) {                 // b_k = −(1/a_0)·Σ_{j=1..k} a_j·b_(k−j)
        PFrac sum = pq_const_si(0);
        for (int j = 1; j <= k; j++) {
            PFrac p = pq_mul(&A.c[j], &s.c[k - j]), t = pq_add(&sum, &p, 1);
            pq_free(&p); pq_free(&sum);
            sum = t;
        }
        PFrac t = pq_mul(&sum, &inv), neg = pq_const_si(0), b = pq_add(&neg, &t, -1);
        pq_free(&sum); pq_free(&t); pq_free(&neg); pq_free(&s.c[k]);
        s.c[k] = b;
    }
    pq_free(&one); pq_free(&inv);
    ser_free(&A);
    *out = s;
    return true;
}

// c·(num/den) for a rational num/den
static PFrac scaled(const PFrac* c, long num, long den) {
    Rational r = rat_from_si(num, den);
    PFrac k = pq_from_mp(mv_const(&r)), out = pq_mul(c, &k);
    pq_free(&k); rat_clear(&r);
    return out;
}

Series ser_derivative(const Series* a) {
    Series s = blank(a->n, a->val - a->n, a->count);
    for (int k = 0; k < a->count; k++) { pq_free(&s.c[k]); s.c[k] = scaled(&a->c[k], a->val + k, a->n); }
    return s;
}

bool ser_has_reciprocal(const Series* a) {
    long k = -a->n - a->val;                            // the exponent −1
    return k >= 0 && k < a->count && !pq_is_zero(&a->c[k]);
}

Series ser_integral(const Series* a) {
    Series s = blank(a->n, a->val + a->n, a->count);
    for (int k = 0; k < a->count; k++) {
        long e = a->val + k + a->n;                     // the new exponent's numerator
        pq_free(&s.c[k]);
        s.c[k] = e ? scaled(&a->c[k], a->n, e) : pq_const_si(0);
    }
    return s;
}

// --- Taylor compositions ---

// Σ d_k·u^k for k = 0, 1, .. while u^k is below u's order (val(u) > 0); d(k, data) gives d_k (new)
typedef PFrac (*Coefficient)(long k, const void* data);

static Series taylor(const Series* u, Coefficient d, const void* data) {
    long order = u->val + u->count;
    PFrac d0 = d(0, data);
    Series power = ser_monomial(0, u->n, (int)order), sum = blank(u->n, 0, (int)order);
    if (sum.count > 0) { pq_free(&sum.c[0]); sum.c[0] = d0; }
    else pq_free(&d0);
    for (long k = 1; ; k++) {
        Series next = ser_mul(&power, u);
        ser_free(&power);
        power = next;
        ser_normalize(&power);
        if (power.count == 0 || power.val >= order) break;
        PFrac dk = d(k, data);
        Series term = ser_copy(&power);
        for (int j = 0; j < term.count; j++) { PFrac t = pq_mul(&term.c[j], &dk); pq_free(&term.c[j]); term.c[j] = t; }
        Series s = ser_add(&sum, &term, 1);
        ser_free(&sum); ser_free(&term); pq_free(&dk);
        sum = s;
    }
    ser_free(&power);
    return sum;
}

// Gruntz's coefficients with slower functions are divided by (or put under ln or a power) only when proved nonzero
// by their sign: a letter for a hidden zero must not be inverted
static bool proved_nonzero(ConstField* f, const PFrac* c) {
    if (!f->lower || !cf_has_lower(f, c)) return true;
    int sign = cf_sign(f, c);
    if (sign == 1 || sign == -1) return true;
    f->why = "a coefficient that could not be proved nonzero";
    return false;
}

// a split as c0 + u, c0 the t^0 coefficient and u with positive exponents only; false when a has a negative power
// (an essential singularity for exp, sin, cos) or no known terms
static bool split_constant(const Series* a, PFrac* c0, Series* u, ConstField* f) {
    Series A = ser_copy(a);
    ser_normalize(&A);
    if (A.val < 0) { ser_free(&A); f->why = "an essential singularity (a pole inside sin or cos oscillates; inside exp it is Gruntz's case)"; return false; }
    if (A.val + A.count <= 0) { ser_free(&A); f->why = SER_MORE_TERMS; return false; }
    *c0 = A.val == 0 ? pq_copy(&A.c[0]) : pq_const_si(0);
    Series c = ser_constant(c0, (int)((A.val + A.count + A.n - 1) / A.n));
    *u = ser_add(&A, &c, -1);
    ser_normalize(u);
    ser_free(&A); ser_free(&c);
    return true;
}

// 1/k! (k <= 20), times the scale
static PFrac over_factorial(long k, const PFrac* scale) {
    Rational r = rat_from_si(1, 1);
    for (long j = 2; j <= k; j++) { Rational jj = rat_from_si(j, 1); rat_div(&r, &r, &jj); rat_clear(&jj); }
    PFrac q = pq_from_mp(mv_const(&r)), out = pq_mul(&q, scale);
    pq_free(&q); rat_clear(&r);
    return out;
}

static PFrac exp_term(long k, const void* data) { return over_factorial(k, (const PFrac*)data); }

bool ser_exp(ConstField* f, const Series* a, Series* out) {
    PFrac c0, e;
    Series u;
    if (!split_constant(a, &c0, &u, f)) return false;
    bool ok = cf_exp(f, &c0, &e);
    if (ok) { *out = taylor(&u, exp_term, &e); pq_free(&e); }
    pq_free(&c0); ser_free(&u);
    return ok;
}

// ln(c0 + u) = ln|c0| + Σ (−1)^(k+1)·(u/c0)^k/k
typedef struct { PFrac inv, ln; } LnData;

static PFrac ln_term(long k, const void* data) {
    const LnData* d = data;
    if (k == 0) return pq_copy(&d->ln);
    PFrac p;
    pq_pow(&d->inv, k, &p);
    PFrac out = scaled(&p, k % 2 ? 1 : -1, k);
    pq_free(&p);
    return out;
}

bool ser_ln(ConstField* f, const Series* a, Series* out) {
    Series A = ser_copy(a);
    ser_normalize(&A);
    bool ok = A.count > 0;
    if (!ok) f->why = SER_MORE_TERMS;
    else if (A.val != 0) { ok = false; f->why = "a logarithmic term such as ln(x) (Gruntz's case)"; }
    ser_free(&A);
    if (!ok) return false;
    PFrac c0;
    Series u;
    if (!split_constant(a, &c0, &u, f)) return false;
    LnData d;
    PFrac one = pq_const_si(1);
    ok = proved_nonzero(f, &c0) && cf_ln(f, &c0, &d.ln);
    if (ok) {
        pq_div(&one, &c0, &d.inv);
        *out = taylor(&u, ln_term, &d);
        pq_free(&d.inv); pq_free(&d.ln);
    }
    pq_free(&one); pq_free(&c0); ser_free(&u);
    return ok;
}

// cos u and sin u: Σ (−1)^j·u^(2j)/(2j)!, Σ (−1)^j·u^(2j+1)/(2j+1)!
static PFrac cos_term(long k, const void* data) {
    (void)data;
    PFrac one = pq_const_si(k % 2 ? 0 : (k / 2) % 2 ? -1 : 1), out = over_factorial(k, &one);
    pq_free(&one);
    return out;
}

static PFrac sin_term(long k, const void* data) {
    (void)data;
    PFrac one = pq_const_si(k % 2 ? ((k / 2) % 2 ? -1 : 1) : 0), out = over_factorial(k, &one);
    pq_free(&one);
    return out;
}

// Σ c·a_k for a series and a constant
static Series times_constant(const Series* a, const PFrac* c) {
    Series s = ser_copy(a);
    for (int k = 0; k < s.count; k++) { PFrac t = pq_mul(&s.c[k], c); pq_free(&s.c[k]); s.c[k] = t; }
    return s;
}

bool ser_sin_cos(ConstField* f, const Series* a, Series* s, Series* c) {
    PFrac c0, sc, cc;
    Series u;
    if (!split_constant(a, &c0, &u, f)) return false;
    bool ok = cf_sin_cos(f, &c0, &sc, &cc);
    if (ok) {                                           // sin(c0 + u) = sin c0·cos u + cos c0·sin u, cos likewise
        Series cu = taylor(&u, cos_term, NULL), su = taylor(&u, sin_term, NULL);
        Series a1 = times_constant(&cu, &sc), a2 = times_constant(&su, &cc), b1 = times_constant(&cu, &cc), b2 = times_constant(&su, &sc);
        *s = ser_add(&a1, &a2, 1);
        *c = ser_add(&b1, &b2, -1);
        ser_free(&cu); ser_free(&su); ser_free(&a1); ser_free(&a2); ser_free(&b1); ser_free(&b2);
        pq_free(&sc); pq_free(&cc);
    }
    pq_free(&c0); ser_free(&u);
    return ok;
}

// --- powers ---

// binom(r, k) for a rational r
static PFrac binomial_term(long k, const void* data) {
    const Rational* r = data;
    Rational b = rat_from_si(1, 1), t;
    rat_init(&t);
    for (long j = 0; j < k; j++) {
        Rational jj = rat_from_si(j, 1), kk = rat_from_si(j + 1, 1);
        rat_sub(&t, r, &jj);
        rat_mul(&b, &b, &t);
        rat_div(&b, &b, &kk);
        rat_clear(&jj); rat_clear(&kk);
    }
    PFrac out = pq_from_mp(mv_const(&b));
    rat_clear(&b); rat_clear(&t);
    return out;
}

bool ser_power(ConstField* f, const Series* a, const Rational* r, Series* out) {
    Series A = ser_copy(a);
    ser_normalize(&A);
    if (A.count == 0) { ser_free(&A); f->why = SER_MORE_TERMS; return false; }
    // a = c0·t^(v/n)·(1 + w): c0^r·t^(v·r/n)·Σ binom(r, k)·w^k
    PFrac c0 = pq_copy(&A.c[0]), cr, inv, one = pq_const_si(1);
    long p = mpz_get_si(mpq_numref(r->val)), q = mpz_get_si(mpq_denref(r->val));
    bool ok = proved_nonzero(f, &c0) && cf_power(f, &c0, r, &cr);
    if (ok) {
        pq_div(&one, &c0, &inv);
        Series w = blank(A.n, 0, A.count);              // a/(c0·t^(v/n)) − 1
        for (int k = 1; k < A.count; k++) { pq_free(&w.c[k]); w.c[k] = pq_mul(&A.c[k], &inv); }
        ser_normalize(&w);
        Series W = spread(&w, A.n * q), sum = taylor(&W, binomial_term, r);
        Series scaled_sum = times_constant(&sum, &cr);
        scaled_sum.val += A.val * p;                    // t^(v/n · p/q) = t^(v·p/(n·q))
        *out = scaled_sum;
        ser_free(&w); ser_free(&W); ser_free(&sum);
        pq_free(&cr); pq_free(&inv);
    }
    pq_free(&c0); pq_free(&one);
    ser_free(&A);
    return ok;
}

// --- inverse functions: f(a) = f(c0) + ∫ f'(a)·a' dt ---

// 1 ± a² and its power, for f' of each kind
static bool derivative_factor(ConstField* f, const Series* a, int kind, Series* out) {
    Series a2 = ser_mul(a, a), one = ser_monomial(0, a->n, (int)(ser_order_num(&a2, a->n) > 0 ? ser_order_num(&a2, a->n) : 1));
    bool minus = kind == EXPR_ATANH || kind == EXPR_ASIN || kind == EXPR_ACOS;
    Series base = kind == EXPR_ACOSH ? ser_add(&a2, &one, -1) : ser_add(&one, &a2, minus ? -1 : 1);
    bool ok;
    Series lead = ser_copy(&base);
    ser_normalize(&lead);
    bool nonzero = lead.count > 0 && proved_nonzero(f, &lead.c[0]);
    ser_free(&lead);
    if (!nonzero) ok = false;
    else if (kind == EXPR_ATAN || kind == EXPR_ATANH) ok = ser_inverse(&base, out);
    else { Rational half = rat_from_si(-1, 2); ok = ser_power(f, &base, &half, out); rat_clear(&half); }
    if (!ok && !f->why) f->why = SER_MORE_TERMS;
    if (ok && kind == EXPR_ACOS) { PFrac m = pq_const_si(-1); Series neg = times_constant(out, &m); ser_free(out); *out = neg; pq_free(&m); }
    ser_free(&a2); ser_free(&one); ser_free(&base);
    return ok;
}

// f(c0) for the inverse function of the kind: 0 at 0 (acos: π/2), ±π/4 for atan(±1), ±π/2 for asin(±1), 0 or π for
// acos(±1), 0 for acosh(1); false otherwise
static bool inverse_value(ConstField* f, int kind, const PFrac* c0, PFrac* out) {
    PFrac one = pq_const_si(1), minus = pq_const_si(-1);
    int at = pq_is_zero(c0) ? 0 : pq_eq(c0, &one) ? 1 : pq_eq(c0, &minus) ? -1 : 2;
    pq_free(&one); pq_free(&minus);
    PFrac pi = cf_pi(f);
    long num = 0, den = 1;
    bool ok = true;
    switch (kind) {
        case EXPR_ATAN: ok = at != 2; num = at; den = 4; break;
        case EXPR_ASIN: ok = at != 2; num = at; den = 2; break;
        case EXPR_ACOS: ok = at != 2; num = at == 0 ? 1 : at == -1 ? 1 : 0; den = at == 0 ? 2 : 1; break;
        case EXPR_ASINH: case EXPR_ATANH: ok = at == 0; break;
        case EXPR_ACOSH: ok = at == 1; break;
    }
    if (ok) *out = scaled(&pi, num, den);
    else f->why = "an inverse function at a constant other than 0 and ±1";
    pq_free(&pi);
    return ok;
}

// atan(a) for a with a pole: sign(c)·π/2 − atan(1/a)
static bool atan_at_pole(ConstField* f, const Series* A, Series* out) {
    int sign = cf_sign(f, &A->c[0]);
    if (sign != 1 && sign != -1) { f->why = "the sign of a leading coefficient is undecided"; return false; }
    Series inv;
    if (!ser_inverse(A, &inv)) { f->why = SER_MORE_TERMS; return false; }
    Series at;
    bool ok = ser_inverse_function(f, &inv, EXPR_ATAN, &at);
    if (ok) {
        PFrac pi = cf_pi(f), half = scaled(&pi, sign, 2);
        Series h = ser_constant(&half, (int)((ser_order_num(&at, at.n) + at.n - 1) / at.n));
        *out = ser_add(&h, &at, -1);
        ser_free(&h); ser_free(&at);
        pq_free(&pi); pq_free(&half);
    }
    ser_free(&inv);
    return ok;
}

bool ser_inverse_function(ConstField* f, const Series* a, int kind, Series* out) {
    Series A = ser_copy(a);
    ser_normalize(&A);
    if (A.count == 0) { ser_free(&A); f->why = SER_MORE_TERMS; return false; }
    if (A.val < 0) {
        bool ok = kind == EXPR_ATAN && atan_at_pole(f, &A, out);
        if (kind != EXPR_ATAN) f->why = "an inverse function of a pole other than atan";
        ser_free(&A);
        return ok;
    }
    PFrac c0 = A.val == 0 ? pq_copy(&A.c[0]) : pq_const_si(0), value;
    Series g, da;
    bool ok = inverse_value(f, kind, &c0, &value) && derivative_factor(f, &A, kind, &g);
    if (ok) {
        da = ser_derivative(&A);
        Series integrand = ser_mul(&g, &da);
        ok = !ser_has_reciprocal(&integrand);
        if (!ok) f->why = "a logarithmic term such as ln(x) (Gruntz's case)";
        else {
            Series integral = ser_integral(&integrand);
            long order = ser_order_num(&integral, integral.n);
            Series v = ser_constant(&value, (int)((order + integral.n - 1) / integral.n));
            *out = ser_add(&v, &integral, 1);
            ser_free(&v); ser_free(&integral);
        }
        ser_free(&integrand); ser_free(&da); ser_free(&g);
    }
    pq_free(&c0);
    if (ok) pq_free(&value);
    ser_free(&A);
    return ok;
}
