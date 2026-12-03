// Q(x)(y_1, ..., y_n), y_i = sqrt(U_i): conversion from expressions, arithmetic, derivative, output.
#include "sqrtfield.h"
#include "factor.h"
#include "kpoly.h"
#include <stdlib.h>

// --- elements ---

static Sqf sqf_zero(int size) {
    Sqf f = { .size = size };
    for (int S = 0; S < size; S++) f.c[S] = qfn_zero();
    return f;
}

static Sqf sqf_rat(QFn a) { Sqf f = { .size = 1 }; f.c[0] = a; return f; }   // takes a

void sqf_free(Sqf* f) {
    for (int S = 0; S < f->size; S++) qfn_free(&f->c[S]);
    f->size = 0;
}

static Sqf sqf_copy(const Sqf* f) {
    Sqf g = { .size = f->size };
    for (int S = 0; S < f->size; S++) g.c[S] = qfn_copy(&f->c[S]);
    return g;
}

static bool sqf_is_zero(const Sqf* f) {
    for (int S = 0; S < f->size; S++) if (!qfn_is_zero(&f->c[S])) return false;
    return true;
}

QFn sqf_take(Sqf* f, int S) {
    if (S >= f->size) return qfn_zero();
    QFn a = f->c[S];
    f->c[S] = qfn_zero();
    return a;
}

// c[S] += a (takes a)
static void sqf_accumulate(Sqf* f, int S, QFn a) {
    QFn s = qfn_add(&f->c[S], &a, 1);
    qfn_free(&f->c[S]); qfn_free(&a);
    f->c[S] = s;
}

static Sqf sqf_add(const Sqf* f, const Sqf* g, int sign) {
    Sqf r = sqf_zero(f->size > g->size ? f->size : g->size);
    for (int S = 0; S < f->size; S++) sqf_accumulate(&r, S, qfn_copy(&f->c[S]));
    for (int S = 0; S < g->size; S++) {
        QFn z = qfn_zero();
        sqf_accumulate(&r, S, qfn_add(&z, &g->c[S], sign));
        qfn_free(&z);
    }
    return r;
}

Polynomial* sqf_root_product(const SqfCtx* c, int S) {
    Rational r = rat_one_val();
    Polynomial* one = poly_constant(&r);
    rat_clear(&r);
    for (int i = 0; i < c->n; i++) {
        if (!(S >> i & 1)) continue;
        Polynomial* q = poly_multiply(one, c->U[i]);
        free_polynomial(one);
        one = q;
    }
    return one;
}

// y_S·y_T = y_(S xor T) times the U_i shared by S and T
static Sqf sqf_mul(const SqfCtx* c, const Sqf* f, const Sqf* g) {
    Sqf r = sqf_zero(f->size > g->size ? f->size : g->size);
    for (int S = 0; S < f->size; S++) {
        if (qfn_is_zero(&f->c[S])) continue;
        for (int T = 0; T < g->size; T++) {
            if (qfn_is_zero(&g->c[T])) continue;
            QFn ab = qfn_mul(&f->c[S], &g->c[T]);
            if (S & T) {
                Polynomial* u = sqf_root_product(c, S & T);
                QFn uq = qfn_poly(u), t = qfn_mul(&ab, &uq);
                qfn_free(&ab); qfn_free(&uq); free_polynomial(u);
                ab = t;
            }
            sqf_accumulate(&r, S ^ T, ab);
        }
    }
    return r;
}

// f with y_k -> -y_k
static Sqf sqf_conj(const Sqf* f, int k) {
    Sqf g = sqf_copy(f);
    for (int S = 0; S < g.size; S++) {
        if (!(S >> k & 1)) continue;
        QFn z = qfn_zero(), n = qfn_add(&z, &g.c[S], -1);
        qfn_free(&z); qfn_free(&g.c[S]);
        g.c[S] = n;
    }
    return g;
}

// 1/f for f ≠ 0: times the conjugate in each root in turn, so the norm sinks to Q(x), where it is
// not 0 because the roots are independent, unless f vanishes where a sign root has one sign (|x| - x):
// then 0
static Sqf sqf_inv(const SqfCtx* c, const Sqf* f) {
    Sqf h = sqf_copy(f), g = sqf_rat(qfn_const(1, 1));
    for (int k = 0; (1 << k) < f->size; k++) {
        Sqf cj = sqf_conj(&h, k), h2 = sqf_mul(c, &h, &cj), g2 = sqf_mul(c, &g, &cj);
        sqf_free(&h); sqf_free(&g); sqf_free(&cj);
        h = h2; g = g2;
    }
    if (qfn_is_zero(&h.c[0])) { sqf_free(&h); sqf_free(&g); return sqf_rat(qfn_zero()); }   // |p| - p: no inverse
    QFn in = qfn_inv(&h.c[0]);
    for (int S = 0; S < g.size; S++) {
        QFn t = qfn_mul(&g.c[S], &in);
        qfn_free(&g.c[S]);
        g.c[S] = t;
    }
    qfn_free(&in); sqf_free(&h);
    return g;
}

// f^k for any integer k (f ≠ 0 when k < 0), by squaring
static Sqf sqf_pow(const SqfCtx* c, const Sqf* f, long k) {
    Sqf r = sqf_rat(qfn_const(1, 1)), base = k < 0 ? sqf_inv(c, f) : sqf_copy(f);
    for (unsigned long e = (unsigned long)(k < 0 ? -k : k); e; e >>= 1) {
        if (e & 1) { Sqf t = sqf_mul(c, &r, &base); sqf_free(&r); r = t; }
        if (e > 1) { Sqf t = sqf_mul(c, &base, &base); sqf_free(&base); base = t; }
    }
    sqf_free(&base);
    return r;
}

// y_S'/y_S = Σ_(i in S) U_i'/(2·U_i)
static QFn half_log_deriv(const SqfCtx* c, int S) {
    QFn s = qfn_zero();
    Rational two = rat_from_int(2);
    for (int i = 0; i < c->n; i++) {
        if (!(S >> i & 1)) continue;
        QFn t = qfn_from(poly_derivative(c->U[i]), poly_scale(c->U[i], &two)), u = qfn_add(&s, &t, 1);
        qfn_free(&s); qfn_free(&t);
        s = u;
    }
    rat_clear(&two);
    return s;
}

// D(c_S·y_S) = (c_S' + c_S·y_S'/y_S)·y_S
Sqf sqf_deriv(const SqfCtx* c, const Sqf* f) {
    Sqf r = { .size = f->size };
    for (int S = 0; S < f->size; S++) {
        r.c[S] = qfn_derivative(&f->c[S]);
        if (S == 0 || qfn_is_zero(&f->c[S])) continue;
        QFn L = half_log_deriv(c, S), cl = qfn_mul(&f->c[S], &L);
        sqf_accumulate(&r, S, cl);
        qfn_free(&L);
    }
    return r;
}

// --- radicands: sqrt(g) = r·sqrt(U), U = ±m·w unique up to positive squares ---

bool sqf_rational_square(const Rational* q) {
    return mpq_sgn(q->val) >= 0 && mpz_perfect_square_p(mpq_numref(q->val)) && mpz_perfect_square_p(mpq_denref(q->val));
}

bool sqf_is_square(const Polynomial* p) {
    Factorization* f = factorize(p);
    bool sq = sqf_rational_square(&f->content);
    for (int i = 0; sq && i < f->count; i++) sq = f->multiplicities[i] % 2 == 0;
    free_factorization(f);
    return sq;
}

bool sqf_same_poly(const Polynomial* p, const Polynomial* q) {
    Polynomial* d = poly_subtract(p, q);
    bool z = poly_is_zero(d);
    free_polynomial(d);
    return z;
}

// ±m·w for g = c·w (w primitive with lc(w) > 0, |c| = r²·m), the sign that of lc(g), and r
Polynomial* sqf_normal_radicand(const Polynomial* g, Rational* r) {
    Rational cont = poly_content(g), lc, lw;
    rat_init(&lc); rat_init(&lw);
    poly_coeff(&lc, g, polynomial_degree(g));
    Polynomial* w = poly_primitive_part(g);
    poly_coeff(&lw, w, polynomial_degree(w));
    if (rat_is_negative(&lw)) { Rational m1 = rat_from_int(-1); Polynomial* n = poly_scale(w, &m1); free_polynomial(w); w = n; rat_clear(&m1); }
    rat_abs(&cont, &cont);
    mpz_t m;
    mpz_init(m);
    rat_sqrt_split(&cont, r, m);
    Rational k;
    rat_init(&k);
    mpq_set_z(k.val, m);
    if (rat_is_negative(&lc)) rat_neg(&k, &k);
    Polynomial* U = poly_scale(w, &k);
    free_polynomial(w);
    rat_clear(&cont); rat_clear(&lc); rat_clear(&lw); rat_clear(&k);
    mpz_clear(m);
    return U;
}

// why U cannot join the roots: U times a product of them is ± a square (U = U_i is matched before)
static const char* dependent(const SqfCtx* c, const Polynomial* U) {
    Rational m1 = rat_from_int(-1);
    const char* why = NULL;
    int signs = sqf_sign_mask(c);
    for (int S = 1; S < (1 << c->n) && !why; S++) {
        if (S & signs) continue;                                     // a square p² changes no squareness
        Polynomial *u = sqf_root_product(c, S), *p = poly_multiply(u, U), *q = poly_scale(p, &m1);
        if (sqf_is_square(p)) why = "a square root that is a product of the others up to a square (such as sqrt(x^2+x) beside sqrt(x) and sqrt(x+1)) is not supported";
        else if (sqf_is_square(q)) why = "square roots that are never real together (such as sqrt(x) and sqrt(-x)) are not supported";
        free_polynomial(u); free_polynomial(p); free_polynomial(q);
    }
    rat_clear(&m1);
    return why;
}

// U's index among the roots, added when new; -1 for U = 1 (no root); -2 with c->why when U is refused
static int root_index(SqfCtx* c, const Polynomial* U) {
    Rational u0;
    rat_init(&u0);
    poly_coeff(&u0, U, 0);
    bool constant = polynomial_degree(U) == 0, one = constant && rat_is_one(&u0), negative = constant && rat_is_negative(&u0);
    rat_clear(&u0);
    if (one) return -1;                                               // sqrt(4/9) = 2/3
    if (negative) { c->why = "the square root of a negative number is not real"; return -2; }
    for (int i = 0; i < c->n; i++) {
        if (!sqf_same_poly(c->U[i], U)) continue;
        if (i < c->reserved) { c->why = "a square root that is |cos| or |sin| up to a factor (such as sqrt(1-sin(x)^2)) is not supported"; return -2; }
        return i;
    }
    if ((c->why = dependent(c, U))) return -2;
    if (c->n == SQF_ROOTS) { c->why = "more than four different square roots in one expression are not supported"; return -2; }
    c->U[c->n] = poly_copy(U);
    return c->n++;
}

bool sqf_in_domain(SqfDomain d, double x) { return d == SQF_LINE || (d == SQF_POSITIVE ? x > 0 : x > -1 && x < 1); }

// x inside the domain (open), exactly
static bool in_domain_exact(SqfDomain d, const Rational* x) {
    if (d == SQF_POSITIVE) return mpq_sgn(x->val) > 0;
    if (d == SQF_LINE) return true;
    Rational one = rat_one_val(), m1 = rat_from_int(-1);
    bool in = rat_cmp(x, &m1) > 0 && rat_cmp(x, &one) < 0;
    rat_clear(&one); rat_clear(&m1);
    return in;
}

// r refined until no domain end e lies strictly inside it
static void refine_off(RootInterval* r, const Polynomial* f, SqfDomain d) {
    static const long ends[] = { -1, 0, 1 };
    Rational w, half, e;
    rat_init(&w); rat_init(&half); rat_init(&e);
    mpq_set_ui(half.val, 1, 2);
    for (int j = 0; j < 3; j++) {
        if ((d == SQF_POSITIVE) != (ends[j] == 0)) continue;   // 0 for x > 0, ±1 for the unit interval
        rat_set_si(&e, ends[j], 1);
        for (int it = 0; it < 256 && rat_cmp(&r->lo, &e) < 0 && rat_cmp(&r->hi, &e) > 0; it++) {
            rat_sub(&w, &r->hi, &r->lo); rat_mul(&w, &w, &half); refine_root(r, f, &w);
        }
    }
    rat_clear(&w); rat_clear(&half); rat_clear(&e);
}

// f (square-free) has a real root inside the domain: its isolating intervals refined off the ends
static bool domain_root(const Polynomial* f, SqfDomain d) {
    RootIntervalList L = isolate_real_roots(f);
    bool in = false;
    for (int i = 0; i < L.count && !in; i++) {
        RootInterval* r = &L.items[i];
        refine_off(r, f, d);
        Rational mid, half;                                    // an exact root, or any point of the open interval
        rat_init(&mid); rat_init(&half);
        mpq_set_ui(half.val, 1, 2);
        rat_add(&mid, &r->lo, &r->hi); rat_mul(&mid, &mid, &half);
        in = in_domain_exact(d, &mid);
        rat_clear(&mid); rat_clear(&half);
    }
    root_interval_list_free(&L);
    return in;
}

// g = h²·w on the domain, h the product of the square parts of g's factors with no root inside, made
// positive there; h = 1 when there are none
static Polynomial* domain_square(const Polynomial* g, SqfDomain d, Polynomial** w) {
    Factorization* F = factorize(g);
    Rational one = rat_one_val(), at1;
    rat_init(&at1);
    Polynomial *h = poly_constant(&one), *rest = poly_constant(&F->content);
    for (int i = 0; i < F->count; i++) {
        bool out = !domain_root(F->factors[i], d);
        Polynomial *ph = poly_pow(F->factors[i], out ? (unsigned)F->multiplicities[i] / 2 : 0),
                   *pr = poly_pow(F->factors[i], out ? (unsigned)F->multiplicities[i] % 2 : (unsigned)F->multiplicities[i]);
        Polynomial *nh = poly_multiply(h, ph), *nr = poly_multiply(rest, pr);
        free_polynomial(h); free_polynomial(rest); free_polynomial(ph); free_polynomial(pr);
        h = nh; rest = nr;
    }
    Rational inside = rat_from_int(d == SQF_POSITIVE ? 1 : 0);   // h ≠ 0 inside, so its sign there is its sign
    poly_eval_rat(&at1, h, &inside);
    rat_clear(&inside);
    if (rat_is_negative(&at1)) { Rational m1 = rat_from_int(-1); Polynomial* n = poly_scale(h, &m1); free_polynomial(h); h = n; rat_clear(&m1); }
    rat_clear(&one); rat_clear(&at1);
    free_factorization(F);
    *w = rest;
    return h;
}

// g has a repeated factor
static bool has_square(const Polynomial* g) {
    Polynomial *d = poly_derivative(g), *q = poly_gcd(g, d);
    bool sq = polynomial_degree(q) > 0;
    free_polynomial(d); free_polynomial(q);
    return sq;
}

static bool radical_poly(SqfCtx* c, const Polynomial* g, Sqf* out);

// sqrt(g) = h·sqrt(w) on the domain (domain_square); false when no h comes out
static bool domain_radical(SqfCtx* c, const Polynomial* g, Sqf* out, bool* ok) {
    Polynomial* w;
    Polynomial* h = domain_square(g, c->domain, &w);
    bool taken = polynomial_degree(h) > 0;
    if (taken) {
        Sqf sw;
        if ((*ok = radical_poly(c, w, &sw))) {
            Sqf sh = sqf_rat(qfn_poly(h));
            *out = sqf_mul(c, &sh, &sw);
            sqf_free(&sh); sqf_free(&sw);
        }
    }
    free_polynomial(h); free_polynomial(w);
    return taken;
}

int sqf_sign_mask(const SqfCtx* c) {
    int m = 0;
    for (int i = 0; i < c->n; i++) if (c->sign[i]) m |= 1 << i;
    return m;
}

Polynomial* sqf_sign_product(const SqfCtx* c, int T) {
    Rational one = rat_one_val();
    Polynomial* P = poly_constant(&one);
    for (int i = 0; i < c->n; i++) {
        if (!(T >> i & 1)) continue;
        Factorization* F = factorize(c->U[i]);                       // p², p irreducible
        Polynomial* t = poly_multiply(P, F->factors[0]);
        free_polynomial(P);
        P = t;
        free_factorization(F);
    }
    rat_clear(&one);
    return P;
}

Sqf sqf_fix_signs(const SqfCtx* c, const Sqf* f, const int* sgn) {
    int signs = sqf_sign_mask(c);
    Sqf r = sqf_zero(f->size);
    for (int S = 0; S < f->size; S++) {
        if (qfn_is_zero(&f->c[S])) continue;
        int T = S & signs;
        Polynomial* P = sqf_sign_product(c, T);
        Rational s = rat_from_int(1);
        for (int i = 0; i < c->n; i++) if (T >> i & 1 && sgn[i] < 0) rat_neg(&s, &s);
        Polynomial* sP = poly_scale(P, &s);
        QFn k = qfn_poly(sP);
        sqf_accumulate(&r, S & ~T, qfn_mul(&f->c[S], &k));
        qfn_free(&k);
        free_polynomial(P); free_polynomial(sP);
        rat_clear(&s);
    }
    return r;
}

// the index of the sign root |p| (p irreducible, primitive, lc > 0), added when new; -1 with c->why when full
static int sign_index(SqfCtx* c, const Polynomial* p) {
    Polynomial* U = poly_multiply(p, p);
    int i = 0;
    while (i < c->n && !(c->sign[i] && sqf_same_poly(c->U[i], U))) i++;
    if (i == c->n && c->n == SQF_ROOTS) { c->why = "more than four different square roots in one expression are not supported"; i = -1; }
    else if (i == c->n) { c->U[i] = U; U = NULL; c->sign[c->n++] = true; }
    free_polynomial(U);
    return i;
}

// |h| for h² = w (w primitive, lc > 0, a square) as Π |p|^e = Π p^(e - e mod 2)·|p|^(e mod 2) over h = Π p^e
static bool abs_value(SqfCtx* c, const Polynomial* w, Sqf* out) {
    Factorization* F = factorize(w);
    *out = sqf_rat(qfn_const(1, 1));
    bool ok = true;
    for (int i = 0; i < F->count && ok; i++) {
        int e = F->multiplicities[i] / 2, k = e % 2 ? sign_index(c, F->factors[i]) : 0;
        if (k < 0) { ok = false; break; }
        Polynomial* pe = poly_pow(F->factors[i], (unsigned)(e - e % 2));
        Sqf t = sqf_rat(qfn_poly(pe));
        if (e % 2) { Sqf y = sqf_zero(1 << c->n); qfn_free(&y.c[1 << k]); y.c[1 << k] = qfn_poly(pe); sqf_free(&t); t = y; }
        Sqf r = sqf_mul(c, out, &t);
        sqf_free(out); sqf_free(&t);
        *out = r;
        free_polynomial(pe);
    }
    free_factorization(F);
    if (!ok) sqf_free(out);
    return ok;
}

// sqrt(g) for a polynomial g: r·y_i, or a rational r when g = r² (off the line, squares without a root inside out;
// a perfect square r²·h² as r·|h|, through sign roots)
static bool radical_poly(SqfCtx* c, const Polynomial* g, Sqf* out) {
    if (poly_is_zero(g)) { *out = sqf_rat(qfn_zero()); return true; }
    bool ok = true;
    if (c->domain != SQF_LINE && polynomial_degree(g) > 1 && has_square(g) && domain_radical(c, g, out, &ok)) return ok;
    Rational r;
    rat_init(&r);
    Polynomial* U = sqf_normal_radicand(g, &r);
    if (polynomial_degree(U) > 0 && sqf_is_square(U)) {          // |h|, h² = U
        Sqf a;
        bool done = abs_value(c, U, &a);
        if (done) { Sqf k = sqf_rat(qfn_rat(&r)); *out = sqf_mul(c, &k, &a); sqf_free(&k); sqf_free(&a); }
        free_polynomial(U); rat_clear(&r);
        return done;
    }
    int i = root_index(c, U);
    if (i == -1) *out = sqf_rat(qfn_rat(&r));
    else if (i >= 0) {
        *out = sqf_zero(1 << c->n);
        qfn_free(&out->c[1 << i]);
        out->c[1 << i] = qfn_rat(&r);
    }
    free_polynomial(U);
    rat_clear(&r);
    return i != -2;
}

// --- the real line cut at the real roots of a polynomial ---

// mid strictly between intervals k - 1 and k with P(mid) ≠ 0, refining both as needed
static void between(SqfCuts* C, int k, Rational* mid) {
    RootInterval *a = &C->L.items[k - 1], *b = &C->L.items[k];
    Rational v, w, half;
    rat_init(&v); rat_init(&w); rat_init(&half);
    mpq_set_ui(half.val, 1, 2);
    for (int it = 0; it < 256; it++) {
        rat_add(mid, &a->hi, &b->lo);
        rat_mul(mid, mid, &half);
        poly_eval_rat(&v, C->P, mid);
        if (rat_cmp(&a->hi, &b->lo) <= 0 && !rat_is_zero(&v)) break;
        rat_sub(&w, &a->hi, &a->lo); rat_mul(&w, &w, &half); refine_root(a, C->P, &w);
        rat_sub(&w, &b->hi, &b->lo); rat_mul(&w, &w, &half); refine_root(b, C->P, &w);
    }
    rat_clear(&v); rat_clear(&w); rat_clear(&half);
}

void sqf_cut_point(SqfCuts* C, int k, Rational* pt) {
    Rational one = rat_one_val();
    if (C->L.count == 0) mpq_set_ui(pt->val, 0, 1);
    else if (k == 0) rat_sub(pt, &C->L.items[0].lo, &one);
    else if (k == C->L.count) rat_add(pt, &C->L.items[k - 1].hi, &one);
    else between(C, k, pt);
    rat_clear(&one);
}

SqfCuts sqf_cuts(const Polynomial* W) {
    Polynomial* P = polynomial_degree(W) > 0 ? poly_square_free_part(W) : NULL;
    return (SqfCuts){ P, P ? isolate_real_roots(P) : (RootIntervalList){ NULL, 0 } };
}

void sqf_cuts_free(SqfCuts* C) {
    if (C->P) root_interval_list_free(&C->L);
    free_polynomial(C->P);
}

// P < 0 at the rightmost sample point (between the real roots of P·Q) where P/Q > 0, so that sqrt(-P)/sqrt(-Q)
// has real roots there: sqrt(x/(1-x)) = sqrt(x)/sqrt(1-x), not sqrt(-x)/sqrt(x-1); none: P a negative constant
static bool flip_signs(const QFn* q) {
    Polynomial* W = poly_multiply(q->num, q->den);
    SqfCuts C = sqf_cuts(W);
    Rational t, p, d;
    rat_init(&t); rat_init(&p); rat_init(&d);
    int sign = 0;
    for (int k = C.L.count; k >= 0 && !sign; k--) {            // from the right: x -> +∞ first
        sqf_cut_point(&C, k, &t);
        poly_eval_rat(&p, q->num, &t);
        poly_eval_rat(&d, q->den, &t);
        if (mpq_sgn(p.val) * mpq_sgn(d.val) > 0) sign = mpq_sgn(p.val);
    }
    if (!sign) { poly_coeff(&p, q->num, 0); sign = polynomial_degree(q->num) == 0 && rat_is_negative(&p) ? -1 : 1; }
    rat_clear(&t); rat_clear(&p); rat_clear(&d);
    sqf_cuts_free(&C);
    free_polynomial(W);
    return sign < 0;
}

// sqrt(P/Q) as sqrt(P)/sqrt(Q), principal roots: equal wherever P/Q > 0 (for P, Q < 0 both roots are
// imaginary and the i's cancel), and the other side is not real; so is sqrt(-P)/sqrt(-Q), the one taken
// when flip_signs says so (sqrt(-1/x) = 1/sqrt(-x))
// Q > 0 everywhere: monic with no real root
static bool positive_everywhere(const Polynomial* Q) {
    Polynomial* f = poly_square_free_part(Q);
    RootIntervalList L = isolate_real_roots(f);
    bool none = L.count == 0;
    root_interval_list_free(&L);
    free_polynomial(f);
    return none;
}

// sqrt(P/Q) = sqrt(P·Q)/Q for Q > 0, which keeps a reserved 1 + x² (tan) out of a written root's split
static bool radical_over_positive(SqfCtx* c, const QFn* q, Sqf* out) {
    Polynomial* PQ = poly_multiply(q->num, q->den);
    Sqf r;
    bool ok = radical_poly(c, PQ, &r);
    if (ok) {
        Rational one = rat_one_val();
        Sqf iq = sqf_rat(qfn_from(poly_constant(&one), poly_copy(q->den)));
        *out = sqf_mul(c, &r, &iq);
        sqf_free(&r); sqf_free(&iq);
        rat_clear(&one);
    }
    free_polynomial(PQ);
    return ok;
}

// sqrt(P/Q) = sqrt(P·Q)/|Q| wherever Q ≠ 0 (P/Q < 0: both sides i·sqrt(|P/Q|)), |Q| = sqrt(Q²) through sign roots
static bool radical_exact_quotient(SqfCtx* c, const QFn* q, Sqf* out) {
    Polynomial *product = poly_multiply(q->num, q->den), *square = poly_multiply(q->den, q->den);
    Sqf root, absolute;
    bool ok = radical_poly(c, product, &root);
    if (ok && !(ok = radical_poly(c, square, &absolute))) sqf_free(&root);
    if (ok) {
        Sqf inverse = sqf_inv(c, &absolute);
        *out = sqf_mul(c, &root, &inverse);
        sqf_free(&root); sqf_free(&absolute); sqf_free(&inverse);
    }
    free_polynomial(product); free_polynomial(square);
    return ok;
}

static bool radical(SqfCtx* c, const QFn* q, Sqf* out) {
    if (polynomial_degree(q->den) == 0) return radical_poly(c, q->num, out);   // the denominator is monic: 1
    if (c->reserved && positive_everywhere(q->den)) return radical_over_positive(c, q, out);
    if (c->exact_quotients) return radical_exact_quotient(c, q, out);
    Rational m1 = rat_from_int(-1);
    bool flip = flip_signs(q);
    Polynomial *P = flip ? poly_scale(q->num, &m1) : poly_copy(q->num), *Q = flip ? poly_scale(q->den, &m1) : poly_copy(q->den);
    Sqf sp, sq;
    bool ok = radical_poly(c, P, &sp);
    if (ok && !(ok = radical_poly(c, Q, &sq))) sqf_free(&sp);
    if (ok) {
        Sqf iq = sqf_inv(c, &sq);
        *out = sqf_mul(c, &sp, &iq);
        sqf_free(&sp); sqf_free(&sq); sqf_free(&iq);
    }
    free_polynomial(P); free_polynomial(Q);
    rat_clear(&m1);
    return ok;
}

// --- expressions -> Q(x)(y_1, ..., y_n) ---

// e as a rational constant (an exponent); false when it depends on x or is not a rational function
bool sqf_constant_of(const Expr* e, Rational* k) {
    Expr* c = canonicalize((Expr*)e);
    bool ok = c && c->type == EXPR_POLY && polynomial_degree(c->poly) <= 0;
    if (ok) poly_coeff(k, c->poly, 0);
    free_expr(c);
    return ok;
}

static bool conv(const Expr* e, SqfCtx* c, Sqf* out);

// a rational operand (the argument of a square root)
static bool conv_rational(const Expr* e, SqfCtx* c, QFn* q) {
    Sqf f;
    if (!conv(e, c, &f)) return false;
    bool ok = true;
    for (int S = 1; ok && S < f.size; S++) ok = qfn_is_zero(&f.c[S]);
    if (ok) *q = qfn_copy(&f.c[0]);
    else c->why = "a square root of another square root is not supported yet";
    sqf_free(&f);
    return ok;
}

// sqrt(e) for the argument e of a square root
static bool conv_radical(const Expr* e, SqfCtx* c, Sqf* out) {
    QFn q;
    if (!conv_rational(e, c, &q)) return false;
    bool ok = radical(c, &q, out);
    qfn_free(&q);
    return ok;
}

// base^k for k an integer or a half-integer n/2 (= sqrt(base)^n)
static bool conv_pow(const Expr* e, SqfCtx* c, Sqf* out) {
    Rational k;
    rat_init(&k);
    bool ok = sqf_constant_of(e->binop.right, &k);
    long num = ok ? mpz_get_si(mpq_numref(k.val)) : 0, den = ok ? mpz_get_si(mpq_denref(k.val)) : 0;
    ok = ok && (den == 1 || den == 2) && mpz_fits_slong_p(mpq_numref(k.val)) && labs(num) <= 256;
    if (!ok) c->why = den <= 2 ? "exponents must be integers or halves of integers (up to 256)"
                                     : "cube roots and other fractional powers beyond square roots are supported only by indefinite integration";
    Sqf base;
    if (ok && den == 2) ok = conv_radical(e->binop.left, c, &base);
    else if (ok) ok = conv(e->binop.left, c, &base);
    if (ok && num < 0 && sqf_is_zero(&base)) { ok = false; c->why = "division by zero"; sqf_free(&base); }
    if (ok) { *out = sqf_pow(c, &base, num); sqf_free(&base); }
    if (ok && num < 0 && sqf_is_zero(out)) { ok = false; c->why = "division by a function that is zero on an interval (such as sqrt(x^2) - x)"; sqf_free(out); }
    rat_clear(&k);
    return ok;
}

static bool conv_binop(const Expr* e, SqfCtx* c, Sqf* out) {
    if (e->binop.op == OP_POW) return conv_pow(e, c, out);
    Sqf l, r;
    if (!conv(e->binop.left, c, &l)) return false;
    if (!conv(e->binop.right, c, &r)) { sqf_free(&l); return false; }
    bool ok = true;
    switch (e->binop.op) {
        case OP_ADD: *out = sqf_add(&l, &r, 1); break;
        case OP_SUB: *out = sqf_add(&l, &r, -1); break;
        case OP_MUL: *out = sqf_mul(c, &l, &r); break;
        default:                                          // OP_DIV
            if (sqf_is_zero(&r)) { ok = false; c->why = "division by zero"; break; }
            Sqf ir = sqf_inv(c, &r);
            if (sqf_is_zero(&ir)) { ok = false; c->why = "division by a function that is zero on an interval (such as sqrt(x^2) - x)"; sqf_free(&ir); break; }
            *out = sqf_mul(c, &l, &ir);
            sqf_free(&ir);
    }
    sqf_free(&l); sqf_free(&r);
    return ok;
}

bool sqf_linear(const Expr* arg, long* k) {
    Expr* c = canonicalize((Expr*)arg);
    bool ok = c && c->type == EXPR_POLY && polynomial_degree(c->poly) == 1;
    if (ok) {
        Rational a, b;
        rat_init(&a); rat_init(&b);
        poly_coeff(&a, c->poly, 1);
        poly_coeff(&b, c->poly, 0);
        ok = rat_is_zero(&b) && mpz_cmp_ui(mpq_denref(a.val), 1) == 0 && mpz_fits_slong_p(mpq_numref(a.val));
        if (ok) *k = mpz_get_si(mpq_numref(a.val));
        rat_clear(&a); rat_clear(&b);
    }
    free_expr(c);
    return ok;
}

// y0·k for k ∈ Q(x)
static Sqf y0_times(QFn k) {
    Sqf f = sqf_zero(2);
    qfn_free(&f.c[1]);
    f.c[1] = k;
    return f;
}

// cos and sin of g·t: (y0/(1 + x²), x·y0/(1 + x²)) for tan, (y0, x) for sin, (x, y0) for cos
static void trig_base(const SqfTrig* t, Sqf* C, Sqf* S) {
    Polynomial* x = create_polynomial();
    Rational one = rat_one_val();
    add_term(x, &one, 1);
    if (t->kind == SQF_TAN) {
        Polynomial* q = create_polynomial();
        add_term(q, &one, 2); add_term(q, &one, 0);
        *C = y0_times(qfn_from(poly_constant(&one), poly_copy(q)));
        *S = y0_times(qfn_from(poly_copy(x), q));
    } else {
        Sqf u = sqf_rat(qfn_poly(x)), y = y0_times(qfn_const(1, 1));
        *C = t->kind == SQF_SIN ? y : u;
        *S = t->kind == SQF_SIN ? u : y;
    }
    free_polynomial(x);
    rat_clear(&one);
}

// sin or cos of k·x (written in t) as cos/sin(m·g·t), m = k/g, by m rotations of (cos, sin)
static bool trig_value(const Expr* e, SqfCtx* c, Sqf* out) {
    long k;
    if (!sqf_linear(e->fn_arg, &k) || k % c->trig->g || labs(k / c->trig->g) > 64) {
        c->why = "sin and cos of different or non-linear arguments together with a square root are not supported";
        return false;
    }
    long m = k / c->trig->g;
    Sqf C1, S1, Cm = sqf_rat(qfn_const(1, 1)), Sm = sqf_rat(qfn_zero());
    trig_base(c->trig, &C1, &S1);
    for (long i = 0; i < labs(m); i++) {                       // (C, S)·(C1, S1): the angle grows by g·t
        Sqf a = sqf_mul(c, &Cm, &C1), b = sqf_mul(c, &Sm, &S1), d = sqf_mul(c, &Sm, &C1), f = sqf_mul(c, &Cm, &S1);
        sqf_free(&Cm); sqf_free(&Sm);
        Cm = sqf_add(&a, &b, -1);
        Sm = sqf_add(&d, &f, 1);
        sqf_free(&a); sqf_free(&b); sqf_free(&d); sqf_free(&f);
    }
    bool is_sin = e->type == EXPR_SIN;
    Sqf z = sqf_rat(qfn_zero());
    *out = is_sin ? sqf_add(&z, &Sm, m < 0 ? -1 : 1) : sqf_add(&z, &Cm, 1);   // sin(-a) = -sin(a)
    sqf_free(&z); sqf_free(&C1); sqf_free(&S1); sqf_free(&Cm); sqf_free(&Sm);
    return true;
}

static bool conv(const Expr* e, SqfCtx* c, Sqf* out) {
    switch (e->type) {
        case EXPR_CONST: *out = sqf_rat(qfn_rat(&e->constant)); return true;
        case EXPR_VAR: {
            Rational one = rat_one_val();
            Polynomial* x = create_polynomial();
            add_term(x, &one, 1);
            *out = sqf_rat(qfn_poly(x));
            free_polynomial(x); rat_clear(&one);
            return true;
        }
        case EXPR_POLY: *out = sqf_rat(qfn_poly(e->poly)); return true;
        case EXPR_RATIONAL_FN: *out = sqf_rat(qfn_from(poly_copy(e->ratfn.num), poly_copy(e->ratfn.den))); return true;
        case EXPR_NEG: {
            Sqf f;
            if (!conv(e->operand, c, &f)) return false;
            Sqf z = sqf_rat(qfn_zero());
            *out = sqf_add(&z, &f, -1);
            sqf_free(&z); sqf_free(&f);
            return true;
        }
        case EXPR_BINOP: return conv_binop(e, c, out);
        case EXPR_SQRT: return conv_radical(e->fn_arg, c, out);
        case EXPR_SIN: case EXPR_COS: if (c->trig) return trig_value(e, c, out);   // fall through
        default:
            c->why = "a square root together with exp, ln, sin or cos is not supported yet";
            return false;
    }
}

bool sqf_form(const Expr* e, SqfCtx* c, Sqf* f) {
    c->why = NULL;
    return conv(e, c, f);
}

SqfCtx sqf_trig_ctx(const SqfTrig* t) {
    Polynomial* p = create_polynomial();
    Rational one = rat_one_val(), s = rat_from_int(t->kind == SQF_TAN ? 1 : -1), r;
    rat_init(&r);
    add_term(p, &s, 2); add_term(p, &one, 0);                  // 1 + x² or 1 - x²
    SqfCtx c = { .n = 1, .U = { sqf_normal_radicand(p, &r) }, .domain = t->kind == SQF_TAN ? SQF_LINE : SQF_UNIT,
                 .trig = t, .reserved = 1 };
    free_polynomial(p);
    rat_clear(&one); rat_clear(&s); rat_clear(&r);
    return c;
}

// dt/dx: 1/(g·(1 + x²)) for x = tan(g·t), 1/(g·y0) for sin, -1/(g·y0) for cos (1/y0 = y0/(1 - x²))
static Sqf trig_dt(const SqfCtx* c) {
    const SqfTrig* t = c->trig;
    Polynomial* q = create_polynomial();
    Rational one = rat_one_val(), s = rat_from_int(t->kind == SQF_TAN ? 1 : -1), g = rat_from_int(t->kind == SQF_COS ? -t->g : t->g);
    add_term(q, &s, 2); add_term(q, &one, 0);
    Polynomial* gq = poly_scale(q, &g);
    QFn k = qfn_from(poly_constant(&one), gq);
    Sqf d = t->kind == SQF_TAN ? sqf_rat(k) : y0_times(k);
    free_polynomial(q);
    rat_clear(&one); rat_clear(&s); rat_clear(&g);
    return d;
}

bool sqf_form_dx(const Expr* e, SqfCtx* c, Sqf* f) {
    Sqf g;
    if (!sqf_form(e, c, &g)) return false;
    Sqf d = trig_dt(c);
    *f = sqf_mul(c, &g, &d);
    sqf_free(&g); sqf_free(&d);
    return true;
}

SqfCtx sqf_ctx_copy(const SqfCtx* c) {
    SqfCtx d = { .n = c->n, .domain = c->domain, .trig = c->trig, .reserved = c->reserved,
                 .exact_quotients = c->exact_quotients };
    for (int i = 0; i < c->n; i++) { d.U[i] = poly_copy(c->U[i]); d.sign[i] = c->sign[i]; }
    return d;
}

void sqf_ctx_free(SqfCtx* c) {
    for (int i = 0; i < c->n; i++) { free_polynomial(c->U[i]); c->sign[i] = false; }
    c->n = 0;
}

// --- Q(x)(y_1, ..., y_n) -> expressions ---

// sqrt(U), sqrt(2) as a constant
static Expr* root_node(const Polynomial* U) {
    if (polynomial_degree(U) > 0) return create_sqrt(create_poly_expr(poly_copy(U)));
    Rational u;
    rat_init(&u);
    poly_coeff(&u, U, 0);
    Expr* s = create_sqrt(create_const_rat(&u));
    rat_clear(&u);
    return s;
}

Expr* sqf_root_expr(const SqfCtx* c, int S) {
    Expr* y = NULL;
    for (int i = 0; i < c->n; i++) if (S >> i & 1) y = y ? create_mul(y, root_node(c->U[i])) : root_node(c->U[i]);
    return y;
}

// p·y for a polynomial p ≠ 0: a constant folds in front
static Expr* poly_times(const Polynomial* p, Expr* y) {
    if (polynomial_degree(p) > 0) return create_mul(create_poly_expr(poly_copy(p)), y);
    Rational k;
    rat_init(&k);
    poly_coeff(&k, p, 0);
    Expr* e = rat_is_one(&k) ? y : create_mul(create_const_rat(&k), y);
    rat_clear(&k);
    return e;
}

// Σ c_S·y_S as (Σ A_S·y_S)/D, D the lcm of the denominators (monic, so 1 when they are constant)
Expr* sqf_expr(const SqfCtx* c, const Sqf* f) {
    Polynomial* D = poly_copy(f->c[0].den);
    for (int S = 1; S < f->size; S++) { Polynomial* l = poly_lcm(D, f->c[S].den); free_polynomial(D); D = l; }
    QFn d = qfn_poly(D);
    Expr* sum = NULL;
    for (int S = 0; S < f->size; S++) {
        if (qfn_is_zero(&f->c[S])) continue;
        QFn A = qfn_mul(&f->c[S], &d);
        sum = expr_append_sum(sum, S == 0 ? create_poly_expr(poly_copy(A.num)) : poly_times(A.num, sqf_root_expr(c, S)));
        qfn_free(&A);
    }
    qfn_free(&d);
    if (!sum) { free_polynomial(D); return create_const(0); }
    if (polynomial_degree(D) == 0) { free_polynomial(D); return sum; }
    return create_div(sum, create_poly_expr(D));
}
