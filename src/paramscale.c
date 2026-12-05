// ∫ s/P dx for a part P of degree n >= 3 with parameters that a scaling makes parameter-free: x = ρ·w − σ (σ
// Tschirnhaus's shift, so P(v − σ) has no v^(n−1) term) with P(v − σ) = c·ρ^n·Q(w), Q in Q[w]:
//   ∫ s/P dx = Σ_k (s_k·ρ^(k+1−n)/c)·∫ w^k/Q(w) dw,  s(v − σ) = Σ s_k·v^k,  w = (x + σ)/ρ put back,
// each ∫ w^k/Q by the univariate integrator (radicals for binomials and cyclotomic types). ρ is in K when every
// ratio works out with a monomial root (x³ − 6a·x² + 11a²·x − 6a³: ρ = a; x⁴ − a⁴), else, for a binomial
// c·v^n + c0, ρ = |c0/c|^(1/n) by the sign of c0/c (Q = w^n + 1 or w^n − 1), the root of the whole quotient so that
// it is real and positive in its case: 1/(a·x³ − b) gives ((b/a)^(1/3)) for a·b > 0.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>

// the coefficient of x^k of p (a polynomial in x over K)
static PFrac coefficient(const PFrac* p, int k) {
    PFrac c;
    pq_make(mv_coeff(&p->num, 'x', k), mv_copy(&p->den), &c);
    return c;
}

// p(x − σ) by Horner's rule
static PFrac at_shift(const PFrac* p, const PFrac* sigma) {
    PFrac x = pq_from_mp(mv_var('x')), minus = pq_add(&x, sigma, -1), out = pq_const_si(0);
    for (int k = mv_degree(&p->num, 'x'); k >= 0; k--) {
        PFrac times = pq_mul(&out, &minus), c = coefficient(p, k);
        pq_free(&out);
        out = pq_add(&times, &c, 1);
        pq_free(&times); pq_free(&c);
    }
    pq_free(&x); pq_free(&minus);
    return out;
}

// σ = c_(n−1)/(n·c_n), so that P(v − σ) has no v^(n−1) term
static PFrac tschirnhaus_shift(const PFrac* p, int n) {
    PFrac top = coefficient(p, n), next = coefficient(p, n - 1), nn = pq_const_si(n), down = pq_mul(&top, &nn), out;
    if (!pq_div(&next, &down, &out)) out = pq_const_si(0);
    pq_free(&top); pq_free(&next); pq_free(&nn); pq_free(&down);
    return out;
}

// a monomial whose exponents are all multiples of m, divided down: a⁴ → a for m = 4; false otherwise
static bool monomial_root(const MPoly* p, int m, MPoly* out) {
    Rational unit;
    rat_init(&unit);
    MPoly prim = mv_primitive(p, &unit);
    rat_clear(&unit);
    bool ok = prim.n == 1;
    for (int k = 0; k < MP_VARS && ok; k++) ok = prim.t[0].e[k] % m == 0;
    if (ok) {
        *out = mv_copy(&prim);
        for (int k = 0; k < MP_VARS; k++) out->t[0].e[k] /= m;
    }
    mv_free(&prim);
    return ok;
}

// the shifted problem: P(v − σ) of degree n with leading coefficient c, s(v − σ), and the ratios q_k = p_k/c
typedef struct {
    PFrac shift, part, numerator, top;
    int n;
} Shifted;

// q_k = p_k/c
static PFrac ratio(const Shifted* sh, int k) {
    PFrac p = coefficient(&sh->part, k), q;
    pq_div(&p, &sh->top, &q);
    pq_free(&p);
    return q;
}

// ρ in K from the highest lower term q_k (k < n): a monomial (n − k)-th root of it, up to a rational factor
static bool root_in_k(const Shifted* sh, PFrac* rho) {
    for (int k = sh->n - 1; k >= 0; k--) {
        PFrac q = ratio(sh, k);
        bool zero = pq_is_zero(&q);
        MPoly top, bottom;
        bool ok = !zero && monomial_root(&q.num, sh->n - k, &top);
        if (ok && !monomial_root(&q.den, sh->n - k, &bottom)) { mv_free(&top); ok = false; }
        pq_free(&q);
        if (zero) continue;
        if (ok) pq_make(top, bottom, rho);
        return ok;
    }
    return false;
}

// Q(w) = P(ρ·w − σ)/(c·ρ^n) when every q_k/ρ^(n−k) is a number, into *out; false otherwise
static bool parameter_free(const Shifted* sh, const PFrac* rho, Polynomial** out) {
    MPoly q = mv_zero();
    bool ok = true;
    for (int k = 0; k <= sh->n && ok; k++) {
        PFrac r = ratio(sh, k), power, c;
        pq_pow(rho, sh->n - k, &power);
        ok = pq_div(&r, &power, &c) && !pq_has_params(&c) && mv_is_const(&c.den);
        if (ok && !pq_is_zero(&c)) {
            Rational v;
            rat_init(&v);
            rat_div(&v, &c.num.t[0].c, &c.den.t[0].c);
            MPoly one = mv_const(&v), term = mv_times_power(&one, 'x', k), sum = mv_add(&q, &term, 1);
            mv_free(&q); mv_free(&one); mv_free(&term);
            q = sum;
            rat_clear(&v);
        }
        pq_free(&r); pq_free(&power); pq_free(&c);
    }
    if (ok) *out = mv_to_poly(&q);
    mv_free(&q);
    return ok;
}

// ∫ w^k/Q(w) dw by the univariate integrator (w written x), NULL when it fails
static Expr* univariate(int k, const Polynomial* q) {
    Polynomial* num = create_polynomial();
    Rational one;
    rat_init(&one);
    rat_set_si(&one, 1, 1);
    add_term(num, &one, k);
    rat_clear(&one);
    Expr* f = create_rational_fn(num, poly_copy(q)), *g = canonicalize(f), *F = g ? integrate(g, "x") : NULL;
    free_expr(f);
    if (g) free_expr(g);
    return F;
}

// one scaling: ρ in K (base NULL) or ρ = base^(1/n) (rho unused), and Q(w)
typedef struct {
    const PFrac* rho;
    const Expr* base;
    const Polynomial* q;
} Scaling;

// base^(k/n) as an expression
static Expr* base_power(const Expr* base, int k, int n) {
    Rational e;
    rat_init(&e);
    rat_set_si(&e, k, n);
    Expr* out = create_pow(expr_copy(base), create_const_rat(&e));
    rat_clear(&e);
    return out;
}

// w = (x + σ)/ρ
static Expr* w_of_x(const Shifted* sh, const Scaling* sc) {
    Expr* rho = sc->base ? base_power(sc->base, 1, sh->n) : param_expr(pq_copy(sc->rho));
    Expr* v = pq_is_zero(&sh->shift) ? create_var("x") : create_add(create_var("x"), param_expr(pq_copy(&sh->shift)));
    return create_div(v, rho);
}

// (s_k/c)·ρ^(k+1−n)·F(w) as a term of b; false when F is not found
static bool add_power(ParamAnswer* b, const Shifted* sh, const Scaling* sc, int k) {
    PFrac sk = coefficient(&sh->numerator, k), c;
    pq_div(&sk, &sh->top, &c);
    pq_free(&sk);
    Expr* F = univariate(k, sc->q);
    if (!F) { pq_free(&c); return false; }
    Expr* w = w_of_x(sh, sc), *in_x = param_subst_x(F, w);
    free_expr(F); free_expr(w);
    int e = k + 1 - sh->n;
    if (sc->base && e) in_x = create_mul(in_x, base_power(sc->base, e, sh->n));
    if (!sc->base) {                                  // ρ^e folded into the coefficient
        PFrac power, times;
        pq_pow(sc->rho, e, &power);
        times = pq_mul(&c, &power);
        pq_free(&c); pq_free(&power);
        c = times;
    }
    Expr* term = param_scaled(b, c, in_x);
    if (term) answer_add(b, term);
    return true;
}

// every power of s(v − σ) integrated into b; false when one fails
static bool add_powers(ParamAnswer* b, const Shifted* sh, const Scaling* sc) {
    for (int k = 0; k <= mv_degree(&sh->numerator.num, 'x'); k++) {
        PFrac sk = coefficient(&sh->numerator, k);
        bool zero = pq_is_zero(&sk);
        pq_free(&sk);
        if (!zero && !add_power(b, sh, sc, k)) return false;
    }
    return true;
}

// the terms of one scaling into *b (a fresh answer); false when an integral fails (b freed)
static bool scaled_answer(const ParamAnswer* a, const Shifted* sh, const Scaling* sc, ParamAnswer* b) {
    *b = (ParamAnswer){ .assume = a->assume };
    if (add_powers(b, sh, sc)) return true;
    answer_free(b);
    return false;
}

// ρ in K: one answer
static bool in_k(ParamAnswer* a, const Shifted* sh) {
    PFrac rho;
    Polynomial* q = NULL;
    if (!root_in_k(sh, &rho)) return false;
    bool ok = parameter_free(sh, &rho, &q);
    ParamAnswer b;
    if (ok) ok = scaled_answer(a, sh, &(Scaling){ &rho, NULL, q }, &b);
    if (ok) { answer_nonzero(a, &rho.num); answer_merge(a, &b); }
    if (q) free_polynomial(q);
    pq_free(&rho);
    return ok;
}

// whether every q_k with 0 < k < n is zero
static bool is_binomial(const Shifted* sh) {
    for (int k = 1; k < sh->n; k++) {
        PFrac c = coefficient(&sh->part, k);
        bool zero = pq_is_zero(&c);
        pq_free(&c);
        if (!zero) return false;
    }
    return true;
}

// the sign key of a fraction q = N/D: N·D without even powers of letters, primitive; *unit its sign (q ~ unit·key)
static MPoly sign_key(const PFrac* q, int* unit) {
    MPoly nd = mv_mul(&q->num, &q->den);
    for (char l = 'a'; l <= 'z'; l++) {                 // a letter dividing every term: its even part dropped
        if (l == 'x' || mv_degree(&nd, l) < 2) continue;
        int low = nd.t[0].e[l - 'a'];
        for (int i = 1; i < nd.n; i++) if (nd.t[i].e[l - 'a'] < low) low = nd.t[i].e[l - 'a'];
        for (int i = 0; i < nd.n; i++) nd.t[i].e[l - 'a'] -= low - low % 2;
    }
    Rational u;
    rat_init(&u);
    MPoly key = mv_primitive(&nd, &u);
    *unit = rat_is_negative(&u) ? -1 : 1;
    rat_clear(&u); mv_free(&nd);
    return key;
}

// v^n ± 1 with the sign
static Polynomial* binomial(int n, int sign) {
    Polynomial* q = create_polynomial();
    Rational one;
    rat_init(&one);
    rat_set_si(&one, 1, 1);
    add_term(q, &one, n);
    rat_set_si(&one, sign, 1);
    add_term(q, &one, 0);
    rat_clear(&one);
    return q;
}

// the answer for q0 = c0/c of the sign: ρ = (sign·q0)^(1/n), Q = w^n + sign; false when an integral fails
static bool by_sign(const ParamAnswer* a, const Shifted* sh, int sign, ParamAnswer* b) {
    PFrac q0 = ratio(sh, 0), zero = pq_const_si(0), base = sign > 0 ? pq_copy(&q0) : pq_add(&zero, &q0, -1);
    Expr* base_expr = param_expr(base);
    Polynomial* q = binomial(sh->n, sign);
    bool ok = scaled_answer(a, sh, &(Scaling){ NULL, base_expr, q }, b);
    free_expr(base_expr); free_polynomial(q); pq_free(&q0); pq_free(&zero);
    return ok;
}

// the binomial c·v^n + c0 by the sign of q0 = c0/c: decided, or two cases on its key
static bool binomial_root(ParamAnswer* a, const Shifted* sh) {
    PFrac q0 = ratio(sh, 0);
    int unit = 1;
    MPoly key = sign_key(&q0, &unit);
    pq_free(&q0);
    bool strict = false;
    int sign = param_sign(&key, a->assume, &strict) * unit;
    ParamAnswer pos, neg;
    bool ok = sign >= 0 ? by_sign(a, sh, 1, &pos) : true;
    if (ok && sign <= 0 && !by_sign(a, sh, -1, &neg)) { if (sign == 0) answer_free(&pos); ok = false; }
    if (!ok) { mv_free(&key); return false; }
    answer_nonzero(a, &key);
    if (sign > 0) answer_merge(a, &pos);
    else if (sign < 0) answer_merge(a, &neg);
    else {                                             // each alternative's conditions kept, its terms split on key
        Expr* when_pos = pos.common ? pos.common : create_const(0), *when_neg = neg.common ? neg.common : create_const(0);
        pos.common = neg.common = NULL;
        answer_merge(a, &pos); answer_merge(a, &neg);
        answer_split(a, unit > 0 ? (SplitTerm){ key, when_pos, when_neg } : (SplitTerm){ key, when_neg, when_pos });
        return true;
    }
    mv_free(&key);
    return true;
}

// one try with the shift σ (taken): P(v − σ) scaled by ρ in K, or as a binomial
static bool with_shift(ParamAnswer* a, const MPoly* part, const PFrac* s, PFrac shift) {
    int n = mv_degree(part, 'x');
    PFrac p = pq_from_mp(mv_copy(part));
    Shifted sh = { shift, at_shift(&p, &shift), at_shift(s, &shift), { 0 }, n };
    sh.top = coefficient(&sh.part, n);
    pq_free(&p);
    bool ok = in_k(a, &sh) || (is_binomial(&sh) && binomial_root(a, &sh));
    pq_free(&sh.shift); pq_free(&sh.part); pq_free(&sh.numerator); pq_free(&sh.top);
    return ok;
}

bool param_scaled_part(ParamAnswer* a, const MPoly* part, const PFrac* s) {
    int n = mv_degree(part, 'x');
    if (n < 3) return false;
    PFrac p = pq_from_mp(mv_copy(part)), sigma = tschirnhaus_shift(&p, n);
    pq_free(&p);
    if (with_shift(a, part, s, pq_const_si(0))) { pq_free(&sigma); return true; }    // x³ − 6a·x² + ...: ρ = a as written
    return !pq_is_zero(&sigma) ? with_shift(a, part, s, sigma) : (pq_free(&sigma), false);
}
