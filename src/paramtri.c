// ∫ s/P dx for a part that is an even quartic in v = x + σ (σ = 0, else Tschirnhaus's shift): P(v − σ)/c = v⁴ + p·v² + q.
// s(v − σ)/c = E(v²) + v·O(v²) with E(u) = e2·u + e0 and O(u) = o3·u + o1:
//   odd part:  ∫ v·O(v²)/(v⁴ + p·v² + q) dv = (1/2)·∫ O(u)/(u² + p·u + q) du, u = v² (the quadratic route),
//   even part by Δ = p² − 4q, d = sqrt(Δ):
//     Δ > 0: v⁴ + p·v² + q = (v² − r1)(v² − r2), r1,2 = (−p ± d)/2: (E(r1)·I(r1) − E(r2)·I(r2))/d with
//            I(r) = ∫ dv/(v² − r) = ln|(v − √r)/(v + √r)|/(2√r) for r > 0, atan(v/√(−r))/√(−r) for r < 0;
//            the signs of r1 > r2 come from q and p: q < 0 gives r1 > 0 > r2, else both have the sign of −p;
//     Δ < 0 (then q > 0): m = sqrt(q), t = sqrt(2m − p), k = sqrt(2m + p), v⁴ + p·v² + q = (v² + t·v + m)(v² − t·v + m):
//            E = A·(v² + m) + B·(v² − m), A, B = (e2 ± e0/m)/2,
//            ∫ (v² + m)/P = (atan((2v + t)/k) + atan((2v − t)/k))/k,  ∫ (v² − m)/P = ln|(v² − t·v + m)/(v² + t·v + m)|/(2t).
// q = r² and 2m − p = w² in K for m = r or −r: two real quadratic factors v² ± w·v + m, each piece by the quadratic route.
// Otherwise the even part depends on the signs of Δ, q and p together: one joint term over those not decided (Δ < 0 with
// q < 0 is impossible), every square root's radicand positive in its case.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include "answersimp.h"
#include <stdlib.h>

// the quartic: v⁴ + p·v² + q after the shift σ, and the numerator's parts over c
typedef struct {
    PFrac shift, p, q, e2, e0, o3, o1;
    PFrac r;                       // r with r² = q in K when has_r: the key in q's place, m = m_sign·r for Δ < 0
    bool has_r;
    int m_sign;
    bool letters_out;              // sqrt(Δ) may lose its letters' squares: both roots take one form (±s alike)
} Trinomial;

// whether r = sqrt(q) in K may be a key (off for the retry when its extra key left too many), and the uses of it
static bool roots_of_q = true;
static int r_keys = 0;

static void trinomial_free(Trinomial* t) {
    PFrac* all[] = { &t->shift, &t->p, &t->q, &t->e2, &t->e0, &t->o3, &t->o1 };
    for (int i = 0; i < 7; i++) pq_free(all[i]);
    if (t->has_r) pq_free(&t->r);
}

// the coefficient of v^k of f over c
static PFrac over_top(const PFrac* f, int k, const PFrac* c) {
    PFrac x = param_coefficient(f, k), out;
    pq_div(&x, c, &out);
    pq_free(&x);
    return out;
}

// P(v − σ) and s(v − σ) read as a trinomial (σ taken); false when P(v − σ) has a v³ or v term
static bool read_trinomial(const MPoly* part, const PFrac* s, PFrac shift, Trinomial* t) {
    PFrac p = pq_from_mp(mv_copy(part)), moved = param_at_shift(&p, &shift), num = param_at_shift(s, &shift);
    PFrac c = param_coefficient(&moved, 4), odd3 = param_coefficient(&moved, 3), odd1 = param_coefficient(&moved, 1);
    bool even = pq_is_zero(&odd3) && pq_is_zero(&odd1);
    if (even) *t = (Trinomial){ shift, over_top(&moved, 2, &c), over_top(&moved, 0, &c), over_top(&num, 2, &c),
                                over_top(&num, 0, &c), over_top(&num, 3, &c), over_top(&num, 1, &c), .m_sign = 1 };
    else pq_free(&shift);
    pq_free(&p); pq_free(&moved); pq_free(&num); pq_free(&c); pq_free(&odd3); pq_free(&odd1);
    return even;
}

// --- expressions ---

static Expr* k_expr(const PFrac* f) { return param_expr(pq_copy(f)); }
static Expr* root(Expr* e) { return create_function(EXPR_SQRT, e); }
static Expr* half(Expr* e) { return create_div(e, create_const(2)); }

// whether f is 1
static bool is_one(const PFrac* f) {
    PFrac one = pq_const_si(1);
    bool same = pq_eq(f, &one);
    pq_free(&one);
    return same;
}

// k·e, e alone for k = 1 (e taken)
static Expr* k_times(const PFrac* k, Expr* e) { return is_one(k) ? e : create_mul(k_expr(k), e); }

// sqrt(f) for f > 0 (f taken): a number when f is the square of a rational (sqrt(1) = 1)
static Expr* positive_root(PFrac f) {
    bool number = !pq_has_params(&f) && mv_is_const(&f.num) && mv_is_const(&f.den) && !pq_is_zero(&f);
    if (number) {
        Rational q;
        rat_init(&q);
        rat_div(&q, &f.num.t[0].c, &f.den.t[0].c);
        number = !rat_is_negative(&q) && mpz_perfect_square_p(mpq_numref(q.val)) && mpz_perfect_square_p(mpq_denref(q.val));
        if (number) { mpz_sqrt(mpq_numref(q.val), mpq_numref(q.val)); mpz_sqrt(mpq_denref(q.val), mpq_denref(q.val)); }
        Expr* out = number ? create_const_rat(&q) : NULL;
        rat_clear(&q);
        if (out) { pq_free(&f); return out; }
    }
    return root(param_expr(f));
}

// v = x + σ
static Expr* v_expr(const Trinomial* t) {
    return pq_is_zero(&t->shift) ? create_var("x") : create_add(create_var("x"), k_expr(&t->shift));
}

// the largest k with k² dividing z (trial squares up to 1000, then z itself when a square)
static void integer_square(const mpz_t z, mpz_t k) {
    mpz_t m, d2;
    mpz_inits(m, d2, NULL);
    mpz_abs(m, z);
    mpz_set_ui(k, 1);
    for (unsigned long d = 2; d <= 1000 && mpz_cmp_ui(m, d * d) >= 0; d++) {
        mpz_set_ui(d2, d * d);
        while (mpz_divisible_p(m, d2)) { mpz_divexact(m, m, d2); mpz_mul_ui(k, k, d); }
    }
    if (mpz_perfect_square_p(m)) { mpz_sqrt(d2, m); mpz_mul(k, k, d2); }
    mpz_clears(m, d2, NULL);
}

static PFrac delta_of(const Trinomial* t);

// w with w² = f in K (numerator and denominator squares, f taken), into *w; false otherwise
static bool square_root_of(PFrac f, PFrac* w) {
    MPoly top, bottom;
    bool square = !pq_is_zero(&f) && mv_sqrt(&f.num, &top);
    if (square && !mv_sqrt(&f.den, &bottom)) { mv_free(&top); square = false; }
    if (square) {
        PFrac n = pq_from_mp(top), d = pq_from_mp(bottom);
        pq_div(&n, &d, w);
        pq_free(&n); pq_free(&d);
    }
    pq_free(&f);
    return square;
}


// the polynomials in the letters of a, each with its degree > 0, into out (at most 26); their count
static int letters_of(const MPoly* a, char out[26]) {
    int n = 0;
    for (char l = 'a'; l <= 'z'; l++) if (l != 'x' && mv_degree(a, l) > 0) out[n++] = l;
    return n;
}

// gcd(a, ∂a/∂l for every letter l) = Π fᵢ^(i − 1) for a = Π fᵢ^i
static MPoly gcd_with_partials(const MPoly* a) {
    char letters[26];
    int n = letters_of(a, letters);
    MPoly g = mv_copy(a);
    for (int i = 0; i < n && !mv_is_const(&g); i++) {
        MPoly d = mv_derivative(a, letters[i]), next = mv_gcd(&g, &d);
        mv_free(&d); mv_free(&g);
        g = next;
    }
    return g;
}

// s with s² the largest square dividing a in the letters (Yun: A_k = G_(k−1)/G_k = Π_(i>=k) fᵢ, s = Π A_k for even k);
// 1 when none, or for more than 30 terms
static MPoly square_part(const MPoly* a) {
    MPoly s = mv_const_si(1), before = mv_copy(a);
    if (!mv_has_params(a) || a->n > 30) { mv_free(&before); return s; }
    for (int k = 1; !mv_is_const(&before); k++) {
        MPoly g = gcd_with_partials(&before), cofactor;
        bool exact = mv_divexact(&before, &g, &cofactor);
        if (exact && k % 2 == 0) { MPoly more = mv_mul(&s, &cofactor); mv_free(&s); s = more; }
        if (exact) mv_free(&cofactor);
        mv_free(&before);
        before = g;
        if (!exact) break;
    }
    mv_free(&before);
    Rational unit;
    rat_init(&unit);
    MPoly prim = mv_primitive(&s, &unit);
    rat_clear(&unit); mv_free(&s);
    return prim;
}

// Δ/s² and k·s for s the letters' square part of Δ (both taken), into *rest and *k
static void letters_out(PFrac* rest, PFrac* k) {
    PFrac s, s2, less, more;
    MPoly top = square_part(&rest->num), bottom = square_part(&rest->den);
    if (mv_is_const(&top) && mv_is_const(&bottom)) { mv_free(&top); mv_free(&bottom); return; }
    PFrac n = pq_from_mp(top), d = pq_from_mp(bottom);
    pq_div(&n, &d, &s);
    s2 = pq_mul(&s, &s);
    pq_div(rest, &s2, &less);
    more = pq_mul(k, &s);
    pq_free(rest); pq_free(k);
    *rest = less; *k = more;
    pq_free(&n); pq_free(&d); pq_free(&s); pq_free(&s2);
}

// sqrt(Δ') for Δ = k²·Δ', k > 0 the squares of Δ's number (sqrt(36·a/b) = 6·sqrt(a/b)), k into *k; with
// letters_out also the letters' squares (sqrt(4·b²·c) = 2·b·sqrt(c): ±b only swaps the roots)
static Expr* reduced_root(const Trinomial* t, PFrac* k) {
    PFrac delta = delta_of(t), rest;
    Rational unit, square;
    rat_init(&unit); rat_init(&square);
    MPoly prim = mv_primitive(&delta.num, &unit);
    mv_free(&prim);
    integer_square(mpq_numref(unit.val), mpq_numref(square.val));
    integer_square(mpq_denref(unit.val), mpq_denref(square.val));
    mpq_canonicalize(square.val);
    *k = pq_from_mp(mv_const(&square));
    PFrac k2 = pq_mul(k, k);
    pq_div(&delta, &k2, &rest);
    rat_clear(&unit); rat_clear(&square); pq_free(&delta); pq_free(&k2);
    if (t->letters_out) letters_out(&rest, k);
    return positive_root(rest);
}

// first ± second, either NULL for 0 (both taken)
static Expr* signed_sum(Expr* first, Expr* second, int sign) {
    if (!second) return first;
    if (!first) return sign > 0 ? second : create_neg(second);
    return sign > 0 ? create_add(first, second) : create_sub(first, second);
}

// ±r_which = ∓p/2 ± which·(k/2)·sqrt(Δ'): r1 = −p/2 + (k/2)·sqrt(Δ'), r2 = −p/2 − (k/2)·sqrt(Δ')
static Expr* signed_root(const Trinomial* t, int which, int sign) {
    PFrac k, two = pq_const_si(2), zero = pq_const_si(0), hk, hp, p = sign > 0 ? pq_add(&zero, &t->p, -1) : pq_copy(&t->p);
    Expr* s = reduced_root(t, &k);
    pq_div(&k, &two, &hk);
    pq_div(&p, &two, &hp);
    Expr* out = signed_sum((pq_is_zero(&hp) ? NULL : k_expr(&hp)), k_times(&hk, s), which * sign);
    pq_free(&k); pq_free(&two); pq_free(&zero); pq_free(&hk); pq_free(&hp); pq_free(&p);
    return out;
}

// I(r) = ∫ dv/(v² − r) for r = r_which of the sign
static Expr* inverse_difference(const Trinomial* t, int which, int sign) {
    if (sign > 0) {
        Expr* w = root(signed_root(t, which, 1)), *ratio = create_div(create_sub(v_expr(t), expr_copy(w)), create_add(v_expr(t), expr_copy(w)));
        return create_div(create_ln(ratio), create_mul(create_const(2), w));
    }
    Expr* w = root(signed_root(t, which, -1));
    return create_div(create_atan(create_div(v_expr(t), expr_copy(w))), w);
}

// which·E(r_which)/d = e2/2 + which·α/sqrt(Δ'), α = (e0 − e2·p/2)/k (NULL when 0)
static Expr* split_coefficient(const Trinomial* t, int which) {
    PFrac k, two = pq_const_si(2), he2, e2p, he2p, top, alpha;
    Expr* s = reduced_root(t, &k);
    pq_div(&t->e2, &two, &he2);
    e2p = pq_mul(&he2, &t->p);
    he2p = pq_add(&t->e0, &e2p, -1);
    pq_div(&he2p, &k, &top);
    alpha = top;
    Expr* over = pq_is_zero(&alpha) ? (free_expr(s), NULL) : create_div(k_expr(&alpha), s);
    Expr* out = signed_sum((pq_is_zero(&he2) ? NULL : k_expr(&he2)), over, which);
    pq_free(&k); pq_free(&two); pq_free(&he2); pq_free(&e2p); pq_free(&he2p); pq_free(&alpha);
    return out;
}

// which·E(r_which)/d as written: which·(e2·r + e0)/(k·sqrt(Δ')) (both e2 and e0 nonzero)
static Expr* whole_coefficient(const Trinomial* t, int which) {
    PFrac k;
    Expr* s = reduced_root(t, &k), *d = k_times(&k, s);
    Expr* e = create_add(k_times(&t->e2, signed_root(t, which, 1)), k_expr(&t->e0)), *out = create_div(e, d);
    pq_free(&k);
    return which > 0 ? out : create_neg(out);
}

// which·E(r_which)/d, the shorter of its two forms (NULL when 0)
static Expr* root_coefficient(const Trinomial* t, int which) {
    Expr* split = split_coefficient(t, which);
    if (!split || pq_is_zero(&t->e2) || pq_is_zero(&t->e0)) return split;
    Expr* whole = whole_coefficient(t, which);
    if (answer_cost(whole) < answer_cost(split)) { free_expr(split); return whole; }
    free_expr(whole);
    return split;
}

// the coefficient times I(r_which) (NULL when the coefficient is 0)
static Expr* weighted(const Trinomial* t, int which, int sign) {
    Expr* c = root_coefficient(t, which);
    return c ? create_mul(c, inverse_difference(t, which, sign)) : NULL;
}

// the even part for Δ > 0 with r1, r2 of the signs: (E(r1)·I(r1) − E(r2)·I(r2))/d
static Expr* real_roots(const Trinomial* t, int sign1, int sign2) {
    if (sign1 == sign2 && !t->letters_out) {           // E(r1)·I(r1) − E(r2)·I(r2) is symmetric: d's sign is free
        Trinomial either = *t;
        either.letters_out = true;
        return real_roots(&either, sign1, sign2);
    }
    Expr* out = signed_sum(weighted(t, 1, sign1), weighted(t, -1, sign2), 1);
    return out ? out : create_const(0);
}

// m = sqrt(q) in K when q is the square of a positive number, into *m
static bool rational_m(const Trinomial* t, PFrac* m) {
    if (t->has_r) {
        PFrac zero = pq_const_si(0);
        *m = pq_add(&zero, &t->r, t->m_sign);
        pq_free(&zero);
        return true;
    }
    if (pq_has_params(&t->q)) return false;
    Expr* e = positive_root(pq_copy(&t->q));
    bool number = e->type == EXPR_CONST;
    if (number) *m = pq_from_mp(mv_const(&e->constant));
    free_expr(e);
    return number;
}

// m = sqrt(q), t = sqrt(2m − p) or k = sqrt(2m + p)
static Expr* m_expr(const Trinomial* t) {
    PFrac m;
    return rational_m(t, &m) ? param_expr(m) : positive_root(pq_copy(&t->q));
}
static Expr* tk_expr(const Trinomial* t, int sign) {
    PFrac m;
    if (rational_m(t, &m)) {                           // 2m ± p in K
        PFrac two = pq_const_si(2), twice = pq_mul(&two, &m), sum = pq_add(&twice, &t->p, sign);
        pq_free(&m); pq_free(&two); pq_free(&twice);
        return positive_root(sum);
    }
    Expr* twice = create_mul(create_const(2), m_expr(t));
    return root(sign < 0 ? create_sub(twice, k_expr(&t->p)) : create_add(twice, k_expr(&t->p)));
}

// (e2 ± e0/m)/2, NULL when it is 0 (known only for m in K)
static Expr* a_or_b(const Trinomial* t, int sign) {
    PFrac m;
    if (rational_m(t, &m)) {                           // (e2 ± e0/m)/2 in K
        PFrac ratio, two = pq_const_si(2), sum, out;
        pq_div(&t->e0, &m, &ratio);
        sum = pq_add(&t->e2, &ratio, sign);
        pq_div(&sum, &two, &out);
        pq_free(&m); pq_free(&ratio); pq_free(&two); pq_free(&sum);
        if (pq_is_zero(&out)) { pq_free(&out); return NULL; }     // no such term
        return param_expr(out);
    }
    if (pq_is_zero(&t->e0)) return half(k_expr(&t->e2));
    Expr* ratio = create_div(k_expr(&t->e0), m_expr(t));
    if (pq_is_zero(&t->e2)) return half(sign > 0 ? ratio : create_neg(ratio));
    Expr* e2 = k_expr(&t->e2);
    return half(sign > 0 ? create_add(e2, ratio) : create_sub(e2, ratio));
}

// v² ± t·v + m
static Expr* conjugate_factor(const Trinomial* t, int sign) {
    Expr* sq = create_pow(v_expr(t), create_const(2)), *tv = create_mul(tk_expr(t, -1), v_expr(t));
    return create_add(sign > 0 ? create_add(sq, tv) : create_sub(sq, tv), m_expr(t));
}

// atan((2v ± t)/k)
static Expr* atan_piece(const Trinomial* t, int sign) {
    Expr* twice = create_mul(create_const(2), v_expr(t)), *shifted = sign > 0 ? create_add(twice, tk_expr(t, -1)) : create_sub(twice, tk_expr(t, -1));
    return create_atan(create_div(shifted, tk_expr(t, 1)));
}

// the even part for Δ < 0: A·(atan((2v + t)/k) + atan((2v − t)/k))/k + B·ln|(v² − t·v + m)/(v² + t·v + m)|/(2t)
static Expr* complex_roots(const Trinomial* t) {
    Expr* atans = create_div(create_add(atan_piece(t, 1), atan_piece(t, -1)), tk_expr(t, 1));
    Expr* logs = create_div(create_ln(create_div(conjugate_factor(t, -1), conjugate_factor(t, 1))), create_mul(create_const(2), tk_expr(t, -1)));
    Expr* a = a_or_b(t, 1), *b = a_or_b(t, -1);
    Expr* first = a ? create_mul(a, atans) : (free_expr(atans), NULL), *second = b ? create_mul(b, logs) : (free_expr(logs), NULL);
    return first && second ? create_add(first, second) : first ? first : second;
}

// the even part for the signs of Δ, q and p; NULL when they are impossible together (Δ < 0 needs q > 0)
static Expr* even_form(const Trinomial* t, const int signs[3]) {
    if (signs[0] < 0 && t->has_r) {                    // m = ±r, the sign of r's case
        Trinomial signed_m = *t;
        signed_m.m_sign = signs[1];
        return complex_roots(&signed_m);
    }
    if (signs[0] < 0) return signs[1] > 0 ? complex_roots(t) : NULL;
    if (signs[1] < 0 && !t->has_r) return real_roots(t, 1, -1);
    return real_roots(t, -signs[2], -signs[2]);
}

// --- the keys Δ, q, p ---

typedef struct {
    MPoly key[3];
    int unit[3], decided[3];       // decided: the sign when known, else 0
} Keys;

// Δ = p² − 4q
static PFrac delta_of(const Trinomial* t) {
    PFrac sq = pq_mul(&t->p, &t->p), four = pq_const_si(4), fq = pq_mul(&four, &t->q), delta = pq_add(&sq, &fq, -1);
    pq_free(&sq); pq_free(&four); pq_free(&fq);
    return delta;
}

// each key, its unit and its decided sign (a zero p decided positive: it never matters then, Δ > 0 needs q < 0)
static Keys keys_of(const ParamAnswer* a, const Trinomial* t) {
    Keys k;
    PFrac delta = delta_of(t);
    const PFrac* values[3] = { &delta, t->has_r ? &t->r : &t->q, &t->p };
    for (int i = 0; i < 3; i++) {
        bool strict = false;
        k.unit[i] = 1;
        k.key[i] = pq_is_zero(values[i]) ? mv_const_si(1) : param_sign_key(values[i], &k.unit[i]);
        k.decided[i] = param_sign(&k.key[i], a->assume, &strict) * k.unit[i];
    }
    if (t->has_r && !k.decided[1]) r_keys++;          // a key that sqrt(q) did not need
    pq_free(&delta);
    return k;
}

static void keys_free(Keys* k) { for (int i = 0; i < 3; i++) mv_free(&k->key[i]); }

// the joint term over the undecided keys (taken from k), or the one form when every key is decided (NULL: none)
static bool add_even(ParamAnswer* a, const Trinomial* t, Keys* k) {
    JointTerm j = { .n_keys = 0 };
    int which[3];
    for (int i = 0; i < 3; i++) if (!k->decided[i]) { which[j.n_keys] = i; j.keys[j.n_keys++] = mv_copy(&k->key[i]); }
    bool any = false;
    for (unsigned mask = 0; mask < (1u << j.n_keys); mask++) {
        int signs[3] = { k->decided[0], k->decided[1], k->decided[2] };
        for (int b = 0; b < j.n_keys; b++) signs[which[b]] = ((mask >> b) & 1u ? -1 : 1) * k->unit[which[b]];
        j.forms[mask] = even_form(t, signs);
        any = any || j.forms[mask];
    }
    if (!any) { for (int b = 0; b < j.n_keys; b++) mv_free(&j.keys[b]); return false; }
    if (j.n_keys) answer_joint(a, j);
    else answer_add(a, j.forms[0]);
    return true;
}

// --- the odd part ---

// e with x replaced by v² in every term of b (common and split)
static void in_v_squared(ParamAnswer* b, const Trinomial* t) {
    Expr* u = create_pow(v_expr(t), create_const(2));
    Expr** all[64];
    int n = 0;
    if (b->common) all[n++] = &b->common;
    for (int i = 0; i < b->n_splits && n < 62; i++) { all[n++] = &b->splits[i].when_positive; all[n++] = &b->splits[i].when_negative; }
    for (int i = 0; i < n; i++) {
        Expr* moved = param_subst_x(*all[i], u), *tidy = param_folded(moved);   // (x²)² → x⁴
        free_expr(*all[i]); free_expr(moved);
        *all[i] = tidy;
    }
    free_expr(u);
}

// (1/2)·∫ O(u)/(u² + p·u + q) du into a with u = v²; false when it fails
static bool add_odd(ParamAnswer* a, const Trinomial* t) {
    if (pq_is_zero(&t->o3) && pq_is_zero(&t->o1)) return true;
    PFrac x = pq_from_mp(mv_var('x')), x2 = pq_mul(&x, &x), px = pq_mul(&t->p, &x), two = pq_const_si(2);
    PFrac s1 = pq_add(&x2, &px, 1), quad = pq_add(&s1, &t->q, 1), twice = pq_mul(&two, &quad);
    PFrac o3x = pq_mul(&t->o3, &x), top = pq_add(&o3x, &t->o1, 1), g;
    pq_div(&top, &twice, &g);
    Expr* e = param_expr(pq_copy(&g));
    ParamAnswer b = { .assume = a->assume };
    bool ok = !add_rational_integral(&b, &g, e) && b.n_joints == 0;
    if (ok) { in_v_squared(&b, t); answer_merge(a, &b); }
    else answer_free(&b);
    free_expr(e);
    PFrac* all[] = { &x, &x2, &px, &two, &s1, &quad, &twice, &o3x, &top, &g };
    for (int i = 0; i < 10; i++) pq_free(all[i]);
    return ok;
}

// --- Δ a square in K: two quadratics ---

// w with w² = Δ in K, into *w; false otherwise
static bool delta_root(const Trinomial* t, PFrac* w) { return square_root_of(delta_of(t), w); }

// v² − r as a polynomial in x
static PFrac shifted_square_minus(const Trinomial* t, const PFrac* r) {
    PFrac x = pq_from_mp(mv_var('x')), v = pq_add(&x, &t->shift, 1), sq = pq_mul(&v, &v), out = pq_add(&sq, r, -1);
    pq_free(&x); pq_free(&v); pq_free(&sq);
    return out;
}

// ∫ (sign·E(r)/w)/(v² − r) dv for r = (−p + sign·w)/2, by the quadratic route; false when it fails
static bool add_split_piece(ParamAnswer* a, const Trinomial* t, const PFrac* w, int sign) {
    PFrac zero = pq_const_si(0), two = pq_const_si(2), minus_p = pq_add(&zero, &t->p, -1), sum = pq_add(&minus_p, w, sign), r;
    pq_div(&sum, &two, &r);
    PFrac e2r = pq_mul(&t->e2, &r), er = pq_add(&e2r, &t->e0, 1), coef, g, quad = shifted_square_minus(t, &r);
    pq_div(&er, w, &coef);
    if (sign < 0) { PFrac neg = pq_add(&zero, &coef, -1); pq_free(&coef); coef = neg; }
    pq_div(&coef, &quad, &g);
    bool ok = true;
    if (!pq_is_zero(&g)) {
        Expr* e = param_expr(pq_copy(&g));
        ok = !add_rational_integral(a, &g, e);
        free_expr(e);
    }
    PFrac* all[] = { &zero, &two, &minus_p, &sum, &r, &e2r, &er, &coef, &g, &quad };
    for (int i = 0; i < 10; i++) pq_free(all[i]);
    return ok;
}

// the even part when Δ = w² in K: E(u)/((u − r1)(u − r2)) = (E(r1)/(u − r1) − E(r2)/(u − r2))/w, Δ ≠ 0 recorded
static bool add_even_split(ParamAnswer* a, const Trinomial* t, const PFrac* w) {
    if (!mv_is_const(&w->num)) answer_nonzero(a, &w->num);
    return add_split_piece(a, t, w, 1) && add_split_piece(a, t, w, -1);
}

// --- q = r² and 2m − p = w² in K for m = ±r: v⁴ + p·v² + q = (v² − w·v + m)(v² + w·v + m) ---

// m and w as above, into *m and *w; false when q or both 2m − p are not squares
static bool real_factors(const Trinomial* t, PFrac* m, PFrac* w) {
    PFrac r, zero = pq_const_si(0);
    bool found = false;
    if (square_root_of(pq_copy(&t->q), &r)) {
        for (int sign = 1; sign >= -1 && !found; sign -= 2) {
            PFrac signed_r = pq_add(&zero, &r, sign), twice = pq_add(&signed_r, &signed_r, 1);
            found = square_root_of(pq_add(&twice, &t->p, -1), w);
            if (found) *m = signed_r;
            else pq_free(&signed_r);
            pq_free(&twice);
        }
        pq_free(&r);
    }
    pq_free(&zero);
    return found;
}

// v² + sign·w·v + m as a polynomial in x
static PFrac conjugate_quadratic(const Trinomial* t, const PFrac* m, const PFrac* w, int sign) {
    PFrac x = pq_from_mp(mv_var('x')), v = pq_add(&x, &t->shift, 1), sq = pq_mul(&v, &v), wv = pq_mul(w, &v);
    PFrac with_w = pq_add(&sq, &wv, sign), out = pq_add(&with_w, m, 1);
    pq_free(&x); pq_free(&v); pq_free(&sq); pq_free(&wv); pq_free(&with_w);
    return out;
}

// ∫ (−sign·(e2 − e0/m)·v/(2w) + e0/(2m))/(v² + sign·w·v + m), the piece over one factor; false when it fails
static bool add_factor_piece(ParamAnswer* a, const Trinomial* t, const PFrac mw[2], int sign) {
    PFrac x = pq_from_mp(mv_var('x')), v = pq_add(&x, &t->shift, 1), two = pq_const_si(2), ratio, slope, half_ratio;
    pq_div(&t->e0, &mw[0], &ratio);
    PFrac diff = pq_add(&t->e2, &ratio, -1), twice_w = pq_mul(&two, &mw[1]), dv;
    pq_div(&diff, &twice_w, &slope);
    pq_div(&ratio, &two, &half_ratio);
    dv = pq_mul(&slope, &v);
    PFrac top = pq_add(&half_ratio, &dv, -sign), quad = conjugate_quadratic(t, &mw[0], &mw[1], sign), g;
    pq_div(&top, &quad, &g);
    bool ok = true;
    if (!pq_is_zero(&g)) {
        Expr* e = param_expr(pq_copy(&g));
        ok = !add_rational_integral(a, &g, e);
        free_expr(e);
    }
    PFrac* all[] = { &x, &v, &two, &ratio, &slope, &half_ratio, &diff, &twice_w, &dv, &top, &quad, &g };
    for (int i = 0; i < 12; i++) pq_free(all[i]);
    return ok;
}

// the even part over the two real factors, m and w recorded nonzero
static bool add_even_factors(ParamAnswer* a, const Trinomial* t, const PFrac mw[2]) {
    for (int i = 0; i < 2; i++) if (!mv_is_const(&mw[i].num)) answer_nonzero(a, &mw[i].num);
    return add_factor_piece(a, t, mw, -1) && add_factor_piece(a, t, mw, 1);
}

// the even part: split into two quadratics when Δ is a square in K, else by the keys (recorded nonzero)
static bool add_even_part(ParamAnswer* a, const Trinomial* t, Keys* k) {
    PFrac w;
    if (delta_root(t, &w)) {
        bool ok = add_even_split(a, t, &w);
        pq_free(&w);
        return ok;
    }
    PFrac mw[2];
    if (real_factors(t, &mw[0], &mw[1])) {             // the factors, else the forms by the keys below
        ParamAnswer b = { .assume = a->assume };
        bool ok = add_even_factors(&b, t, mw);
        pq_free(&mw[0]); pq_free(&mw[1]);
        if (ok) { answer_merge(a, &b); return true; }
        answer_free(&b);
    }
    if (!add_even(a, t, k)) return false;
    for (int i = 0; i < 3; i++) if (!mv_is_const(&k->key[i])) answer_nonzero(a, &k->key[i]);
    return true;
}

// the odd and even parts into a fresh answer, merged into a when both succeed
static bool with_trinomial(ParamAnswer* a, const Trinomial* t) {
    ParamAnswer b = { .assume = a->assume };
    Keys k = keys_of(a, t);
    bool ok = add_odd(&b, t) && add_even_part(&b, t, &k);
    if (ok) {
        const PFrac* over_c[] = { &t->p, &t->q, &t->e2, &t->e0 };    // c and the numerator's denominators
        for (int i = 0; i < 4; i++) if (!mv_is_const(&over_c[i]->den)) answer_nonzero(&b, &over_c[i]->den);
        answer_merge(a, &b);
    } else answer_free(&b);
    keys_free(&k);
    return ok;
}

int param_trinomial_r_keys(void) { return r_keys; }
void param_trinomial_roots_of_q(bool on) { roots_of_q = on; }

bool param_trinomial_part(ParamAnswer* a, const MPoly* part, const PFrac* s) {
    if (mv_degree(part, 'x') != 4) return false;
    PFrac p = pq_from_mp(mv_copy(part)), sigma = param_shift_of(&p, 4);
    pq_free(&p);
    Trinomial t;
    bool read = read_trinomial(part, s, pq_const_si(0), &t) || (!pq_is_zero(&sigma) && read_trinomial(part, s, pq_copy(&sigma), &t));
    pq_free(&sigma);
    if (!read) return false;
    t.has_r = roots_of_q && square_root_of(pq_copy(&t.q), &t.r);
    bool ok = with_trinomial(a, &t);
    trinomial_free(&t);
    return ok;
}
