// ∫ f dx with parameters for f = b·y, y = sqrt(Q), Q = α·x² + γ even, when b·Q's denominator has a factor besides x
// and Q (such as d + f·x² or 1 + x²: Euler's substitution makes it a quartic in t, which is not split):
//   odd part x·O(x²)·y:  s = y, x² = (s² − γ)/α, x dx = s ds/α:  ∫ O((s² − γ)/α)·s²/α ds, then s = sqrt(Q)
//   even part E(x²)·y:   w = x/y, x² = γ·w²/(1 − α·w²), Q = γ/(1 − α·w²), dx/y = dw/(1 − α·w²):
//                        ∫ E(x²(w))·Q(w)/(1 − α·w²) dw, then w = x/sqrt(Q)
// Both are rational, with even quadratics where Euler had quartics (1/((1 + x²)·sqrt(a + b·x²)) is
// ∫ dw/(1 + (a − b)·w²)); each identity holds wherever f is defined. One of the two parts (or both, when one of them
// has a single case) is taken; a rational part beside them is left to the other paths.
#include "paramquad.h"
#include "paramexpr.h"
#include <stdlib.h>

// --- even and odd parts in x ---

// p(−x)
static MPoly reflected(const MPoly* p) {
    MPoly minus_x = mv_var('x'), zero = mv_zero(), neg = mv_add(&zero, &minus_x, -1), out = mv_substitute(p, 'x', &neg);
    mv_free(&minus_x); mv_free(&zero); mv_free(&neg);
    return out;
}

// (b(x) + sign·b(−x))/2
static PFrac half_part(const PFrac* b, int sign) {
    PFrac mirror, half = pq_const_si(2), sum, out;
    pq_make(reflected(&b->num), reflected(&b->den), &mirror);
    sum = pq_add(b, &mirror, sign);
    pq_div(&sum, &half, &out);
    pq_free(&mirror); pq_free(&half); pq_free(&sum);
    return out;
}

// whether every exponent of x in p has the parity
static bool x_parity(const MPoly* p, int parity) {
    for (int i = 0; i < p->n; i++) if (p->t[i].e['x' - 'a'] % 2 != parity) return false;
    return true;
}

// p with x^(2k) written x^k (every exponent even)
static MPoly halved(const MPoly* p) {
    MPoly out = mv_copy(p);
    for (int i = 0; i < out.n; i++) out.t[i].e['x' - 'a'] /= 2;
    return out;
}

// an even fraction as a fraction in u = x² (written x); false when it is not even term by term
static bool in_squares(const PFrac* even, PFrac* out) {
    PFrac e = pq_copy(even);
    if (x_parity(&e.num, 1) && x_parity(&e.den, 1)) {   // odd over odd: both times x
        PFrac x = pq_from_mp(mv_var('x'));
        MPoly n = mv_mul(&e.num, &x.num), d = mv_mul(&e.den, &x.num);
        pq_free(&x); pq_free(&e);
        e = (PFrac){ n, d };
    }
    bool ok = x_parity(&e.num, 0) && x_parity(&e.den, 0);
    if (ok) pq_make(halved(&e.num), halved(&e.den), out);
    pq_free(&e);
    return ok;
}

// p(v) for p a polynomial in x over K and v in K(x), by Horner
static PFrac poly_at(const MPoly* p, const PFrac* v) {
    PFrac acc = pq_const_si(0);
    for (int k = mv_degree(p, 'x'); k >= 0; k--) {
        PFrac m = pq_mul(&acc, v), c = pq_from_mp(mv_coeff(p, 'x', k));
        pq_free(&acc);
        acc = pq_add(&m, &c, 1);
        pq_free(&m); pq_free(&c);
    }
    return acc;
}

// r(v) for r in K(x)
static bool fraction_at(const PFrac* r, const PFrac* v, PFrac* out) {
    PFrac n = poly_at(&r->num, v), d = poly_at(&r->den, v);
    bool ok = pq_div(&n, &d, out);
    pq_free(&n); pq_free(&d);
    return ok;
}

// --- the radicand ---

typedef struct {
    const PFrac* q;
    PFrac alpha, gamma;
} Even;

// Q = α·x² + γ (no x term), into r
static bool even_radicand(const PFrac* q, Even* r) {
    if (mv_degree(&q->num, 'x') != 2) return false;
    MPoly mid = mv_coeff(&q->num, 'x', 1);
    bool even = mv_is_zero(&mid);
    mv_free(&mid);
    if (!even) return false;
    r->q = q;
    pq_make(mv_coeff(&q->num, 'x', 2), mv_copy(&q->den), &r->alpha);
    pq_make(mv_coeff(&q->num, 'x', 0), mv_copy(&q->den), &r->gamma);
    if (!pq_is_zero(&r->gamma)) return true;
    pq_free(&r->alpha); pq_free(&r->gamma);
    return false;
}

// d with x's and Q's factors divided out: the other factors
static MPoly other_part(const MPoly* d, const MPoly* q_num) {
    MPoly rest = mv_copy(d), x = mv_var('x');
    for (int round = 0; round < 64 && mv_degree(&rest, 'x') > 0; round++) {
        MPoly g = mv_gcd(&rest, q_num), next;
        if (mv_degree(&g, 'x') <= 0) { mv_free(&g); g = mv_gcd(&rest, &x); }
        bool peeled = mv_degree(&g, 'x') > 0 && mv_divexact(&rest, &g, &next);
        mv_free(&g);
        if (!peeled) break;
        mv_free(&rest);
        rest = next;
    }
    mv_free(&x);
    return rest;
}

// the image of the other factors under x² = u (a polynomial in u), as a hint: its numerator
static PFrac other_image(const MPoly* other, const PFrac* u) {
    PFrac o = pq_from_mp(mv_copy(other)), o_u, at;
    bool ok = in_squares(&o, &o_u) && fraction_at(&o_u, u, &at);
    pq_free(&o);
    if (!ok) return pq_const_si(1);
    pq_free(&o_u);
    PFrac hint = pq_from_mp(mv_copy(&at.num));
    pq_free(&at);
    return hint;
}

// --- the two substitutions ---

// x² = (s² − γ)/α
static PFrac square_of_s(const Even* r) {
    MPoly s = mv_var('x'), sq = mv_mul(&s, &s);
    PFrac s2 = pq_from_mp(sq), diff = pq_add(&s2, &r->gamma, -1), out;
    pq_div(&diff, &r->alpha, &out);
    mv_free(&s); pq_free(&s2); pq_free(&diff);
    return out;
}

// the odd part x·O(x²)·y in s: O((s² − γ)/α)·s²/α
static bool odd_in_s(const PFrac* odd, const Even* r, PFrac* out) {
    PFrac x = pq_from_mp(mv_var('x')), o, o_u;
    pq_div(odd, &x, &o);
    bool ok = in_squares(&o, &o_u);
    if (ok) {
        PFrac u = square_of_s(r), at, s2 = pq_mul(&x, &x);
        ok = fraction_at(&o_u, &u, &at);
        if (ok) { PFrac scaled = pq_mul(&at, &s2); pq_div(&scaled, &r->alpha, out); pq_free(&scaled); pq_free(&at); }
        pq_free(&u); pq_free(&s2); pq_free(&o_u);
    }
    pq_free(&o); pq_free(&x);
    return ok;
}

// 1 − α·w²
static PFrac one_minus_alpha_w2(const Even* r) {
    MPoly w = mv_var('x'), w2 = mv_mul(&w, &w);
    PFrac w2f = pq_from_mp(w2), aw2 = pq_mul(&r->alpha, &w2f), one = pq_const_si(1), out = pq_add(&one, &aw2, -1);
    mv_free(&w); pq_free(&w2f); pq_free(&aw2); pq_free(&one);
    return out;
}

// the even part E(x²)·y in w: E(γ·w²/(1 − α·w²))·γ/(1 − α·w²)²
static bool even_in_w(const PFrac* even, const Even* r, PFrac* out) {
    PFrac e_u;
    if (!in_squares(even, &e_u)) return false;
    PFrac m = one_minus_alpha_w2(r), w = pq_from_mp(mv_var('x')), w2 = pq_mul(&w, &w), gw2 = pq_mul(&r->gamma, &w2), u, at, m2 = pq_mul(&m, &m);
    pq_div(&gw2, &m, &u);
    bool ok = fraction_at(&e_u, &u, &at);
    if (ok) { PFrac top = pq_mul(&at, &r->gamma); pq_div(&top, &m2, out); pq_free(&top); pq_free(&at); }
    PFrac* all[] = { &e_u, &m, &w, &w2, &gw2, &u, &m2 };
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) pq_free(all[i]);
    return ok;
}

// ∫ g (rational in the new variable, its denominator split along the hints), then the variable put back as back
static bool integrated_back(PFrac g, const Expr* back, const PFrac hints[2], const ParamAssumptions* assume, ParamIntegral* out) {
    Expr* ge = param_expr(g);
    for (int i = 0; i < 2; i++) ge = param_with_hint(ge, &hints[i]);   // the integrator splits along these
    bool ok = integrate_params_generic(ge, assume, out);
    free_expr(ge);
    for (int i = 0; ok && i < out->n_cases; i++) {
        Expr* x_answer = param_subst_x(out->cases[i].answer, back);
        free_expr(out->cases[i].answer);
        out->cases[i].answer = x_answer;
    }
    return ok;
}

// a single case without signs
static bool single(const ParamIntegral* r) { return r->n_cases == 1 && r->cases[0].n_signs == 0; }

// into ← into + from when one of them is a single case; false otherwise
static bool joined(ParamIntegral* into, ParamIntegral* from) {
    if (!single(into) && !single(from)) return false;
    ParamIntegral* one = single(into) ? into : from, *many = one == into ? from : into;
    for (int i = 0; i < many->n_cases; i++) many->cases[i].answer = create_add(expr_copy(one->cases[0].answer), many->cases[i].answer);
    for (int i = 0; i < one->n_nonzero; i++) {
        bool known = false;
        for (int k = 0; k < many->n_nonzero && !known; k++) known = mv_eq(&many->nonzero[k], &one->nonzero[i]);
        if (known) continue;
        many->nonzero = realloc(many->nonzero, (size_t)(many->n_nonzero + 1) * sizeof(MPoly));
        many->nonzero[many->n_nonzero++] = mv_copy(&one->nonzero[i]);
    }
    if (many != into) { ParamIntegral t = *into; *into = *many; *many = t; }
    free_param_integral(from);
    return true;
}

typedef struct {
    PFrac even, odd;
    MPoly other;                // the denominator's factors besides x and Q
} Parts;

// x² in w: γ·w²/(1 − α·w²)
static PFrac square_of_w(const Even* r) {
    PFrac m = one_minus_alpha_w2(r), w = pq_from_mp(mv_var('x')), w2 = pq_mul(&w, &w), gw2 = pq_mul(&r->gamma, &w2), u;
    pq_div(&gw2, &m, &u);
    pq_free(&m); pq_free(&w); pq_free(&w2); pq_free(&gw2);
    return u;
}

// ∫ of the odd part by s = sqrt(Q), of the even part by w = x/sqrt(Q), joined
static bool both_parts(const Parts* p, const Even* r, const ParamAssumptions* assume, ParamIntegral* out) {
    Expr* root = create_sqrt(param_expr(pq_copy(r->q))), *w_back = create_div(create_var("x"), expr_copy(root));
    bool has_odd = !pq_is_zero(&p->odd), has_even = !pq_is_zero(&p->even), ok = true;
    PFrac g;
    PFrac us = square_of_s(r), uw = square_of_w(r);
    PFrac s_hints[2] = { other_image(&p->other, &us), pq_const_si(1) }, w_hints[2] = { other_image(&p->other, &uw), one_minus_alpha_w2(r) };
    if (has_odd) ok = odd_in_s(&p->odd, r, &g) && integrated_back(g, root, s_hints, assume, out);
    if (ok && has_even) {
        ParamIntegral second = { 0 };
        bool filled = even_in_w(&p->even, r, &g) && integrated_back(g, w_back, w_hints, assume, has_odd ? &second : out);
        ok = filled && (!has_odd || joined(out, &second));           // joined frees second
        if (filled && has_odd && !ok) free_param_integral(&second);
        if (!ok && has_odd) free_param_integral(out);
    }
    for (int i = 0; i < 2; i++) { pq_free(&s_hints[i]); pq_free(&w_hints[i]); }
    pq_free(&us); pq_free(&uw);
    free_expr(root); free_expr(w_back);
    return ok;
}

bool integrate_even_root(const Expr* e, const PFrac* q, const ParamAssumptions* assume, ParamIntegral* out) {
    Even r;
    SqrtPair f;
    if (!even_radicand(q, &r)) return false;
    bool have = sqrt_pair_of(e, q, &f), ok = have && pq_is_zero(&f.a);   // purely algebraic: b·y
    MPoly other = mv_zero();
    if (ok) {
        PFrac bq = pq_mul(&f.b, q);
        other = other_part(&bq.den, &q->num);
        ok = mv_degree(&other, 'x') > 0 && (x_parity(&other, 0) || !mv_has_params(&other));   // even (d + f·x²), or numbers only:
                                                                // a linear factor with parameters is the reduction's
        pq_free(&bq);
    }
    if (ok) {
        Parts p = { half_part(&f.b, 1), half_part(&f.b, -1), other };
        ok = both_parts(&p, &r, assume, out);
        pq_free(&p.even); pq_free(&p.odd);
    }
    mv_free(&other);
    if (have) sqrt_pair_free(&f);
    pq_free(&r.alpha); pq_free(&r.gamma);
    return ok;
}
