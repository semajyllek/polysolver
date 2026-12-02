// Fractional powers B^(p/q) of one rational base B (sqrt(B) is p/q = 1/2). With N the lcm of the q and
// B = x^e·V(x^k), V(w) = (α·w + β)/(γ·w + δ) a Möbius map, y = B^(1/N)·x^(-e/N) (principal values) has
// y^N = V(x^k) for every x, so w = x^k = W(y) = (δ·y^N - β)/(α - γ·y^N) is rational in y. Each radical is
// B^(p/q) = x^(e·p/q)·y^(N·p/q); if f = x^J·G(x^k, y) with (J + 1)/k = m an integer, then
// f dx = W^m·G·W'/(k·W) dy, a rational integral. Its answer is put back (y^r for r < N as
// B^(r/N)·x^(-e·r/N), y^N as V(x^k)) and checked numerically. e = 0, the lowest or the highest exponent of
// B covers both elementary cases of Chebyshev's theorem; c·x^m·(a + b·x^n)^p that fits neither is the
// one proof here.
#include "fracpow.h"
#include "algsqrt.h"
#include "expfield.h"
#include "kpoly.h"
#include "factor.h"
#include "roots.h"
#include "matrix.h"
#include "partial_frac.h"
#include <math.h>
#include "integrate.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_N = 36, MAX_DEGREE = 240, MAX_BASES = 6 };                      // caps on the root order and the integral's size

static long gcd_long(long a, long b) { return b ? gcd_long(b, a % b) : labs(a); }

// the exponent of a radical node: 1/2 for sqrt, p/q for B^(p/q) with q > 1; false otherwise
static bool radical_exponent(const Expr* e, Rational* r) {
    if (e->type == EXPR_SQRT) { rat_set_si(r, 1, 2); return true; }
    return e->type == EXPR_BINOP && e->binop.op == OP_POW && sqf_constant_of(e->binop.right, r) &&
           mpz_cmp_ui(mpq_denref(r->val), 1) != 0;
}

static bool rat_integral(const Rational* r) { return mpz_cmp_ui(mpq_denref(r->val), 1) == 0; }

static const Expr* radical_base(const Expr* e) { return e->type == EXPR_SQRT ? e->fn_arg : e->binop.left; }

bool expr_has_fracpow(const Expr* e) {
    Rational r;
    rat_init(&r);
    bool frac = radical_exponent(e, &r) && mpz_cmp_ui(mpq_denref(r.val), 2) > 0;
    rat_clear(&r);
    if (frac) return true;
    switch (e->type) {
        case EXPR_NEG: return expr_has_fracpow(e->operand);
        case EXPR_LN: return expr_has_fracpow(e->ln_arg);
        case EXPR_ATAN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_SQRT: return expr_has_fracpow(e->fn_arg);
        case EXPR_BINOP: return expr_has_fracpow(e->binop.left) || expr_has_fracpow(e->binop.right);
        default: return false;
    }
}

// e as a rational function, when it is one
static bool as_qfn(const Expr* e, QFn* out) {
    Expr* c = canonicalize((Expr*)e);
    bool ok = c && (c->type == EXPR_POLY || c->type == EXPR_RATIONAL_FN);
    if (ok) *out = c->type == EXPR_POLY ? qfn_poly(c->poly) : qfn_from(poly_copy(c->ratfn.num), poly_copy(c->ratfn.den));
    free_expr(c);
    return ok;
}

static bool qfn_same(const QFn* a, const QFn* b) {
    QFn d = qfn_add(a, b, -1);
    bool same = qfn_is_zero(&d);
    qfn_free(&d);
    return same;
}

// a^n for any integer n (a ≠ 0 when n < 0)
static QFn qfn_ipow(const QFn* a, long n) {
    QFn r = qfn_const(1, 1), b = n < 0 ? qfn_inv(a) : qfn_copy(a);
    for (unsigned long k = (unsigned long)labs(n); k; k >>= 1) {
        if (k & 1) { QFn t = qfn_mul(&r, &b); qfn_free(&r); r = t; }
        if (k > 1) { QFn t = qfn_mul(&b, &b); qfn_free(&b); b = t; }
    }
    qfn_free(&b);
    return r;
}

// x^n as a rational function
static QFn x_pow(long n) {
    Polynomial* x = create_polynomial();
    Rational one = rat_one_val();
    add_term(x, &one, 1);
    rat_clear(&one);
    QFn X = qfn_poly(x), r = qfn_ipow(&X, n);
    free_polynomial(x);
    qfn_free(&X);
    return r;
}

// --- the radicals: one base B, N the lcm of the denominators ---

typedef struct {
    QFn B;
    bool have;
    long N;
    const char* why;
} Radicals;

static bool scan(const Expr* e, Radicals* R) {
    Rational r;
    rat_init(&r);
    bool rad = radical_exponent(e, &r), ok = true;
    if (rad) {
        QFn b;
        long q = mpz_fits_slong_p(mpq_denref(r.val)) ? mpz_get_si(mpq_denref(r.val)) : MAX_N + 1;
        if (!as_qfn(radical_base(e), &b)) { R->why = "a fractional power of something other than a rational function is not supported yet"; ok = false; }
        else if (polynomial_degree(b.num) <= 0 && polynomial_degree(b.den) <= 0) { R->why = "fractional powers of constants are not supported yet"; ok = false; qfn_free(&b); }
        else if (R->have && !qfn_same(&b, &R->B)) { R->why = "fractional powers of different bases are not supported yet"; ok = false; qfn_free(&b); }
        else {
            if (R->have) qfn_free(&b);
            else { R->B = b; R->have = true; }
            R->N = R->N / gcd_long(R->N, q) * q;
            if (R->N > MAX_N || !mpz_fits_slong_p(mpq_numref(r.val))) { R->why = "the root order is too high"; ok = false; }
        }
    }
    rat_clear(&r);
    if (rad || !ok) return ok;
    switch (e->type) {
        case EXPR_NEG: return scan(e->operand, R);
        case EXPR_BINOP: return scan(e->binop.left, R) && scan(e->binop.right, R);
        case EXPR_CONST: case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: case EXPR_TRIG: return true;
        default: R->why = "fractional powers together with exp, ln, sin or cos are not supported yet"; return false;
    }
}

// --- the substitution ---

// V(w) = λ·L1(w)^a1·L2(w)^a2 with L1 = w + c1, L2 = w + c2 (two = false: L2 = 1, a2 = 0)
typedef struct {
    Rational lam, c1, c2;
    long a1, a2;
    bool two;
} Shape;

static void shape_free(Shape* h) { rat_clear(&h->lam); rat_clear(&h->c1); rat_clear(&h->c2); }

// the linear factors of p (sign 1) or of a denominator (sign -1) into h; false for a factor of degree 2 or more
// or a third distinct factor
static bool add_factors(const Polynomial* p, int sign, Shape* h) {
    Factorization* F = factorize(p);
    bool ok = F != NULL;
    Rational t;
    rat_init(&t);
    if (ok) { rat_pow_int(&t, &F->content, sign); rat_mul(&h->lam, &h->lam, &t); }
    for (int i = 0; ok && i < F->count; i++) {
        const Polynomial* f = F->factors[i];
        if (!(ok = polynomial_degree(f) == 1)) break;
        Rational a, b;
        rat_init(&a); rat_init(&b);
        poly_coeff(&a, f, 1); poly_coeff(&b, f, 0);
        rat_pow_int(&t, &a, sign * F->multiplicities[i]);
        rat_mul(&h->lam, &h->lam, &t);                         // a·w + b = a·(w + b/a)
        rat_div(&b, &b, &a);
        long mult = sign * F->multiplicities[i];
        if (h->a1 == 0 || rat_eq(&b, &h->c1)) { rat_set(&h->c1, &b); h->a1 += mult; }
        else if (!h->two || rat_eq(&b, &h->c2)) { rat_set(&h->c2, &b); h->a2 += mult; h->two = true; }
        else ok = false;
        rat_clear(&a); rat_clear(&b);
    }
    rat_clear(&t);
    if (F) free_factorization(F);
    return ok;
}

// V(w) = num(w)/den(w) as λ·L1^a1·L2^a2 with gcd(a1, N) = 1 and N | a1 + a2 when there is an L2 (L1 and L2
// swapped if need be)
static bool shape_of(const QFn* V, long N, Shape* h) {
    *h = (Shape){ rat_one_val(), rat_zero_val(), rat_zero_val(), 0, 0, false };
    bool ok = add_factors(V->num, 1, h) && add_factors(V->den, -1, h) && h->a1 != 0;
    if (ok && gcd_long(h->a1, N) != 1 && h->two && gcd_long(h->a2, N) == 1) {
        long t = h->a1; h->a1 = h->a2; h->a2 = t;
        mpq_swap(h->c1.val, h->c2.val);
    }
    ok = ok && gcd_long(h->a1, N) == 1 && (!h->two || (h->a1 + h->a2) % N == 0);
    if (!ok) shape_free(h);
    return ok;
}

// α, β with α·a + β·N = 1 (gcd(a, N) = 1)
typedef struct {
    long al, be;
} Bezout;

static Bezout bezout(long a, long N) {
    long r0 = a, r1 = N, s0 = 1, s1 = 0, t0 = 0, t1 = 1;
    while (r1) {
        long q = r0 / r1, t;
        t = r0 - q * r1; r0 = r1; r1 = t;
        t = s0 - q * s1; s0 = s1; s1 = t;
        t = t0 - q * t1; t0 = t1; t1 = t;
    }
    return (Bezout){ r0 < 0 ? -s0 : s0, r0 < 0 ? -t0 : t0 };
}

// B = x^e·V(x^k), V = λ·L1^a1·L2^a2. y = B^(1/N)·x^(-e/N)·L2(x^k)^(-m), m = (a1 + a2)/N, has y^N = λ·M^a1,
// M = L1/L2; s = y^α·M^β (α·a1 + β·N = 1) has s^N = μ·M, μ = λ^α, a Möbius map, and y = λ^β·s^a1. So
// w = x^k = W(s) is rational, and each radical B^(p/q) = x^(e·j/N)·L2^(m·j)·λ^(β·j)·s^(a1·j), j = N·p/q.
typedef struct {
    const QFn* B;
    long N, k, e, a1, m, al, be;
    Rational lam;
    QFn SN;           // s^N = μ·M(x^k), in x
    QFn R;            // s = B^(α/N)·x^(-e·α/N)·R, R = L2(x^k)^(-m·α)·M(x^k)^β, in x
    QFn W;            // x^k = W(s), in s (written as x)
    QFn L2s;          // L2(W(s))
} Sub;

static void sub_free(Sub* s) { rat_clear(&s->lam); qfn_free(&s->SN); qfn_free(&s->R); qfn_free(&s->W); qfn_free(&s->L2s); }

// gcd of the exponents of p (0 when p is a constant)
static long exponent_gcd(const Polynomial* p, long g) {
    for (const Term* t = p->head; t; t = t->next) g = gcd_long(g, t->exponent);
    return g;
}

// p(x) = q(x^k): q
static Polynomial* in_w(const Polynomial* p, long k) {
    Polynomial* q = create_polynomial();
    for (const Term* t = p->head; t; t = t->next) add_term(q, &t->coeff, (int)(t->exponent / k));
    return q;
}

// w + c at w = X: the rational function X + c
static QFn shifted(const QFn* X, const Rational* c) {
    QFn cc = qfn_rat(c), r = qfn_add(X, &cc, 1);
    qfn_free(&cc);
    return r;
}
// x^k = W(s): (μ·c1 - c2·s^N)/(s^N - μ), or s^N/μ - c1 without L2
static QFn w_of_s(const Shape* h, long N, const Rational* mu) {
    QFn S = x_pow(N), m = qfn_rat(mu), c1 = qfn_rat(&h->c1), W;
    if (h->two) {
        QFn c2 = qfn_rat(&h->c2), mc1 = qfn_mul(&m, &c1), c2S = qfn_mul(&c2, &S), num = qfn_add(&mc1, &c2S, -1), den = qfn_add(&S, &m, -1), inv = qfn_inv(&den);
        W = qfn_mul(&num, &inv);
        qfn_free(&c2); qfn_free(&mc1); qfn_free(&c2S); qfn_free(&num); qfn_free(&den); qfn_free(&inv);
    } else {
        QFn im = qfn_inv(&m), Sm = qfn_mul(&S, &im);
        W = qfn_add(&Sm, &c1, -1);
        qfn_free(&im); qfn_free(&Sm);
    }
    qfn_free(&S); qfn_free(&m); qfn_free(&c1);
    return W;
}

// the substitution from the shape of V in w = x^k
static void sub_build(Sub* s, const Shape* h) {
    Bezout z = bezout(h->a1, s->N);
    s->al = z.al;
    s->be = z.be;
    s->a1 = h->a1;
    s->m = h->two ? (h->a1 + h->a2) / s->N : 0;
    rat_init_set(&s->lam, &h->lam);
    Rational mu;
    rat_init(&mu);
    rat_pow_int(&mu, &h->lam, (int)s->al);
    QFn Xk = x_pow(s->k), L1 = shifted(&Xk, &h->c1), L2 = h->two ? shifted(&Xk, &h->c2) : qfn_const(1, 1);
    QFn iL2 = qfn_inv(&L2), M = qfn_mul(&L1, &iL2), muq = qfn_rat(&mu);
    s->SN = qfn_mul(&muq, &M);
    QFn Lp = qfn_ipow(&L2, -s->m * s->al), Mp = qfn_ipow(&M, s->be);
    s->R = qfn_mul(&Lp, &Mp);
    s->W = w_of_s(h, s->N, &mu);
    s->L2s = h->two ? shifted(&s->W, &h->c2) : qfn_const(1, 1);
    qfn_free(&Xk); qfn_free(&L1); qfn_free(&L2); qfn_free(&iL2); qfn_free(&M); qfn_free(&muq); qfn_free(&Lp); qfn_free(&Mp);
    rat_clear(&mu);
}

// the substitution for B = x^e·V(x^k), B and N from R; false when V has no such shape
static bool sub_for(const Radicals* R, long e, Sub* s) {
    const QFn* B = &R->B;
    long N = R->N;
    QFn xe = x_pow(-e), V = qfn_mul(B, &xe);
    qfn_free(&xe);
    long k = exponent_gcd(V.den, exponent_gcd(V.num, 0));
    Shape h;
    bool ok = k > 0;
    if (ok) {
        QFn Vw = { in_w(V.num, k), in_w(V.den, k) };         // V as a function of w
        ok = shape_of(&Vw, N, &h);
        qfn_free(&Vw);
    }
    qfn_free(&V);
    if (!ok) return false;
    *s = (Sub){ .B = B, .N = N, .k = k, .e = e };
    sub_build(s, &h);
    shape_free(&h);
    return true;
}

static int lowest_exponent(const Polynomial* p) {
    int lo = 0;
    for (const Term* t = p->head; t; t = t->next) lo = t->exponent;
    return lo;
}

// --- f as x^J·G(y), J = JN/N, G rational in y ---

typedef struct {
    long JN;
    QFn G;
} Part;

static bool to_y(const Expr* e, const Sub* s, Part* out);

// p = x^j·A(x^k): (j, A(W(y))); false when the exponents of p differ other than by multiples of k
static bool poly_part(const Polynomial* p, const Sub* s, Part* out) {
    int j = lowest_exponent(p);
    QFn G = qfn_zero();
    bool ok = true;
    for (const Term* t = p->head; t && ok; t = t->next) {
        ok = (t->exponent - j) % s->k == 0;
        if (!ok) break;
        QFn w = qfn_ipow(&s->W, (t->exponent - j) / s->k), c = qfn_rat(&t->coeff), cw = qfn_mul(&c, &w), sum = qfn_add(&G, &cw, 1);
        qfn_free(&w); qfn_free(&c); qfn_free(&cw); qfn_free(&G);
        G = sum;
    }
    if (!ok) { qfn_free(&G); return false; }
    *out = (Part){ (long)j * s->N, G };
    return true;
}

// a·b (sign 1) or a/b (sign -1); takes both
static Part part_mul(Part a, Part b, int sign) {
    QFn g = sign > 0 ? qfn_mul(&a.G, &b.G) : (qfn_is_zero(&b.G) ? qfn_zero() : qfn_inv(&b.G));
    QFn G = sign > 0 ? g : qfn_mul(&a.G, &g);
    if (sign < 0) qfn_free(&g);
    Part r = { a.JN + sign * b.JN, G };
    qfn_free(&a.G); qfn_free(&b.G);
    return r;
}

// *a += b: x^Ja·Ga + x^Jb·Gb = x^Ja·(Ga + W^((Jb - Ja)/k)·Gb); takes b; false (a freed) when Jb - Ja is no
// multiple of k
static bool part_add(Part* a, Part b, const Sub* s) {
    long d = b.JN - a->JN;
    bool ok = d % (s->N * s->k) == 0;
    if (ok) {
        QFn w = qfn_ipow(&s->W, d / (s->N * s->k)), bw = qfn_mul(&b.G, &w), sum = qfn_add(&a->G, &bw, 1);
        qfn_free(&w); qfn_free(&bw); qfn_free(&a->G);
        a->G = sum;
    } else qfn_free(&a->G);
    qfn_free(&b.G);
    return ok;
}

// -b
static Part part_neg(Part b) {
    QFn m = qfn_const(-1, 1), g = qfn_mul(&m, &b.G);
    qfn_free(&m); qfn_free(&b.G);
    return (Part){ b.JN, g };
}

// a radical B^(p/q), j = N·p/q: x^(e·j/N)·L2(W)^(m·j)·λ^(β·j)·s^(a1·j)
static Part radical_part(const Rational* r, const Sub* s) {
    long j = mpz_get_si(mpq_numref(r->val)) * (s->N / mpz_get_si(mpq_denref(r->val)));
    Rational lj;
    rat_init(&lj);
    rat_pow_int(&lj, &s->lam, (int)(s->be * j));
    QFn L = qfn_ipow(&s->L2s, s->m * j), c = qfn_rat(&lj), S = x_pow(s->a1 * j), cS = qfn_mul(&c, &S);
    Part out = { s->e * j, qfn_mul(&L, &cS) };
    qfn_free(&L); qfn_free(&c); qfn_free(&S); qfn_free(&cS);
    rat_clear(&lj);
    return out;
}

static bool binop_to_y(const Expr* e, const Sub* s, Part* out) {
    Part a, b;
    Rational n;
    if (e->binop.op == OP_POW) {                               // integer powers (radicals are handled before)
        rat_init(&n);
        bool ok = sqf_constant_of(e->binop.right, &n) && mpz_cmp_ui(mpq_denref(n.val), 1) == 0 &&
                  mpz_fits_slong_p(mpq_numref(n.val)) && labs(mpz_get_si(mpq_numref(n.val))) <= 64 && to_y(e->binop.left, s, &a);
        long k = ok ? mpz_get_si(mpq_numref(n.val)) : 0;
        rat_clear(&n);
        if (!ok) return false;
        if (k < 0 && qfn_is_zero(&a.G)) { qfn_free(&a.G); return false; }
        *out = (Part){ a.JN * k, qfn_ipow(&a.G, k) };
        qfn_free(&a.G);
        return true;
    }
    if (!to_y(e->binop.left, s, &a)) return false;
    if (!to_y(e->binop.right, s, &b)) { qfn_free(&a.G); return false; }
    switch (e->binop.op) {
        case OP_ADD: *out = a; return part_add(out, b, s);
        case OP_SUB: *out = a; return part_add(out, part_neg(b), s);
        case OP_MUL: *out = part_mul(a, b, 1); return true;
        default:
            if (qfn_is_zero(&b.G)) { qfn_free(&a.G); qfn_free(&b.G); return false; }
            *out = part_mul(a, b, -1);
            return true;
    }
}

static bool to_y(const Expr* e, const Sub* s, Part* out) {
    Rational r;
    rat_init(&r);
    bool rad = radical_exponent(e, &r);
    if (rad) *out = radical_part(&r, s);
    rat_clear(&r);
    if (rad) return true;
    switch (e->type) {
        case EXPR_CONST: { Rational c; rat_init(&c); bool ok = sqf_constant_of(e, &c); if (ok) *out = (Part){ 0, qfn_rat(&c) }; rat_clear(&c); return ok; }
        case EXPR_VAR: *out = (Part){ s->N, qfn_const(1, 1) }; return true;
        case EXPR_POLY: return poly_part(e->poly, s, out);
        case EXPR_RATIONAL_FN: {
            Part n, d;
            if (!poly_part(e->ratfn.num, s, &n)) return false;
            if (!poly_part(e->ratfn.den, s, &d)) { qfn_free(&n.G); return false; }
            *out = part_mul(n, d, -1);
            return true;
        }
        case EXPR_NEG: {
            if (!to_y(e->operand, s, out)) return false;
            QFn m = qfn_const(-1, 1), g = qfn_mul(&m, &out->G);
            qfn_free(&m); qfn_free(&out->G);
            out->G = g;
            return true;
        }
        case EXPR_BINOP: return binop_to_y(e, s, out);
        default: return false;                                 // pi, cos(pi/7), ...: not here
    }
}

// f dx = H(y) dy: H = W^m·G·W'/(k·W), m = (J + 1)/k; false when m is no integer or H is too large
static bool integrand_in_y(const Part* f, const Sub* s, QFn* H) {
    long d = f->JN + s->N;
    if (d % (s->N * s->k)) return false;
    QFn wm = qfn_ipow(&s->W, d / (s->N * s->k) - 1), dW = qfn_derivative(&s->W), k = qfn_const(1, s->k);
    QFn a = qfn_mul(&wm, &f->G), b = qfn_mul(&a, &dW);
    *H = qfn_mul(&b, &k);
    qfn_free(&wm); qfn_free(&dW); qfn_free(&k); qfn_free(&a); qfn_free(&b);
    if (polynomial_degree(H->num) <= MAX_DEGREE && polynomial_degree(H->den) <= MAX_DEGREE) return true;
    qfn_free(H);
    return false;
}

// --- back in x ---

// c·x^(n/d) for a rational n/d in lowest terms with d > 1, or the integer power folded into c
static Expr* times_x_power(Expr* c, long n, long d) {
    long g = gcd_long(n, d);
    n /= g; d /= g;
    if (n == 0) return c;
    Rational one = rat_one_val(), ex = rat_from_si(labs(n), d);
    Polynomial* x = create_polynomial();
    add_term(x, &one, 1);
    Expr* xp = create_pow(create_poly_expr(x), create_const_rat(&ex));
    rat_clear(&one); rat_clear(&ex);
    return n > 0 ? create_mul(c, xp) : create_div(c, xp);
}

// B for printing: a fraction with a negative leading numerator coefficient has both signs flipped
static Expr* base_expr(const QFn* B) {
    if (polynomial_degree(B->den) == 0 || !rat_is_negative(&B->num->head->coeff)) return qfn_expr(B);
    Rational m = rat_from_int(-1);
    Expr* e = create_rational_fn(poly_scale(B->num, &m), poly_scale(B->den, &m));
    rat_clear(&m);
    return e;
}

// floor(a/N)
static long floor_div(long a, long N) { return a >= 0 ? a / N : -((-a + N - 1) / N); }

// s^r for 0 < r < N: B^(α·r/N)·x^(-e·α·r/N)·R^r, whole powers of B and x and R^r folded into c
static Expr* s_power(const Sub* s, long r, QFn* c) {
    long b = s->al * r, xn = -s->e * s->al * r, bw = floor_div(b, s->N), xw = floor_div(xn, s->N), g = gcd_long(b - bw * s->N, s->N);
    QFn Bw = qfn_ipow(s->B, bw), Xw = x_pow(xw), Rr = qfn_ipow(&s->R, r), t1 = qfn_mul(&Bw, &Xw), t2 = qfn_mul(&t1, &Rr), cw = qfn_mul(c, &t2);
    qfn_free(&Bw); qfn_free(&Xw); qfn_free(&Rr); qfn_free(&t1); qfn_free(&t2); qfn_free(c);
    *c = cw;
    Rational ex = rat_from_si((b - bw * s->N) / g, s->N / g);
    Expr* Bx = base_expr(s->B);
    Expr* root = s->N / g == 2 ? create_sqrt(Bx) : create_pow(Bx, create_const_rat(&ex));   // b - bw·N > 0: gcd(α, N) = 1
    rat_clear(&ex);
    return times_x_power(root, xn - xw * s->N, s->N);
}

// A·Y as an expression; A = ±1 left out
static Expr* coefficient_times(const QFn* A, Expr* Y) {
    Rational v, m;
    rat_init(&v); rat_init(&m);
    bool c = qfn_constant(A, &v);
    rat_neg(&m, &v);
    bool one = c && rat_is_one(&v), minus = c && rat_is_one(&m);
    rat_clear(&v); rat_clear(&m);
    return one ? Y : minus ? create_neg(Y) : create_mul(qfn_expr(A), Y);
}

// p(y) = Σ_r A_r(x)·y^r in x, A_r = Σ_{i ≡ r} c_i·V^((i - r)/N), into A[0 .. N-1]
static void components(const Polynomial* p, const Sub* s, QFn* A) {
    for (long r = 0; r < s->N; r++) A[r] = qfn_zero();
    for (const Term* t = p->head; t; t = t->next) {
        long r = t->exponent % s->N;
        QFn v = qfn_ipow(&s->SN, t->exponent / s->N), c = qfn_rat(&t->coeff), cv = qfn_mul(&c, &v), a = qfn_add(&A[r], &cv, 1);
        qfn_free(&v); qfn_free(&c); qfn_free(&cv); qfn_free(&A[r]);
        A[r] = a;
    }
}

// Σ_r A_r·y^r as an expression; frees the A_r
static Expr* assemble(QFn* A, const Sub* s) {
    Expr* sum = NULL;
    for (long r = 0; r < s->N; r++) {
        if (!qfn_is_zero(&A[r])) {
            Expr* term = r == 0 ? qfn_expr(&A[0]) : NULL;
            if (r) { Expr* Y = s_power(s, r, &A[r]); term = coefficient_times(&A[r], Y); }
            sum = expr_append_sum(sum, term);
        }
        qfn_free(&A[r]);
    }
    return sum ? sum : create_const(0);
}

// the one power r of s in D (D_r ≠ 0, the others 0), or -1
static long single_power(const QFn* D, long N) {
    long r = -1;
    for (long i = 0; i < N; i++) {
        if (qfn_is_zero(&D[i])) continue;
        if (r >= 0) return -1;
        r = i;
    }
    return r;
}

// num(s)/den(s) in x; when den(s) = D_r·s^r, Σ A_i·s^(i - r)/D_r with s^(i - r) = s^(i - r + N)/SN for i < r
static Expr* frac_back(const Polynomial* num, const Polynomial* den, const void* sv) {
    const Sub* s = sv;
    QFn A[MAX_N], D[MAX_N], T[MAX_N];
    components(num, s, A);
    if (!den) return assemble(A, s);
    components(den, s, D);
    long r = single_power(D, s->N);
    if (r < 0) return create_div(assemble(A, s), assemble(D, s));
    QFn below = qfn_mul(&D[r], &s->SN), inv = qfn_inv(&D[r]), inv_below = qfn_inv(&below);
    for (long i = 0; i < s->N; i++) {
        T[(i - r + s->N) % s->N] = qfn_mul(&A[i], i >= r ? &inv : &inv_below);
        qfn_free(&A[i]); qfn_free(&D[i]);
    }
    qfn_free(&below); qfn_free(&inv); qfn_free(&inv_below);
    return assemble(T, s);
}

// the rational summands added up, and the others
typedef struct {
    QFn q;
    Expr* rest;
} Gathered;

// the summands of F with sign into G
static void gather(const Expr* F, int sign, Gathered* G) {
    if (F->type == EXPR_BINOP && (F->binop.op == OP_ADD || F->binop.op == OP_SUB)) {
        gather(F->binop.left, sign, G);
        gather(F->binop.right, F->binop.op == OP_ADD ? sign : -sign, G);
        return;
    }
    if (F->type == EXPR_NEG) { gather(F->operand, -sign, G); return; }
    QFn g;
    if (as_qfn(F, &g)) { QFn t = qfn_add(&G->q, &g, sign); qfn_free(&G->q); qfn_free(&g); G->q = t; return; }
    Expr* c = expr_copy(F);
    G->rest = expr_append_sum(G->rest, sign > 0 ? c : create_neg(c));
}

// F with its rational summands as one fraction first (3·y + 3·y/(y³ + 1) -> one quotient)
static Expr* rational_first(const Expr* F) {
    Gathered G = { qfn_zero(), NULL };
    gather(F, 1, &G);
    QFn q = G.q;
    Expr* rest = G.rest;
    Expr* out = NULL;                                          // a polynomial, or one fraction node
    if (qfn_is_zero(&q)) qfn_free(&q);
    else if (polynomial_degree(q.den) == 0) { out = create_poly_expr(q.num); free_polynomial(q.den); }
    else out = create_rational_fn(q.num, q.den);
    if (!rest) return out ? out : create_const(0);
    return out ? create_add(out, rest) : rest;
}

// --- the numeric check, at points placed by the real roots of f's polynomials ---

enum { MAX_ROOTS = 24, MAX_POINTS = 96 };

typedef struct {
    double x[MAX_POINTS];
    int n;
} Points;

static void add_point(Points* P, double x) { if (P->n < MAX_POINTS && isfinite(x)) P->x[P->n++] = x; }

// the real roots of p (degree 1 .. 20) appended to R
static void poly_roots(const Polynomial* p, Points* R) {
    int d = polynomial_degree(p);
    if (d < 1 || d > 20) return;
    Polynomial* q = poly_square_free_part(p);
    RootIntervalList L = isolate_real_roots(q);
    Rational w = rat_from_si(1, 1000000);
    for (int i = 0; i < L.count && R->n < MAX_ROOTS; i++) {
        refine_root(&L.items[i], q, &w);                       // isolating intervals can be wide
        add_point(R, (rat_to_double(&L.items[i].lo) + rat_to_double(&L.items[i].hi)) / 2);
    }
    rat_clear(&w);
    root_interval_list_free(&L);
    free_polynomial(q);
}

// the real roots of the polynomials of e, radical bases included
static void expr_roots(const Expr* e, Points* R) {
    QFn q;
    if (as_qfn(e, &q)) { poly_roots(q.num, R); poly_roots(q.den, R); qfn_free(&q); return; }
    switch (e->type) {
        case EXPR_NEG: expr_roots(e->operand, R); break;
        case EXPR_SQRT: expr_roots(e->fn_arg, R); break;
        case EXPR_BINOP: expr_roots(e->binop.left, R); expr_roots(e->binop.right, R); break;
        default: break;
    }
}

static int cmp_double(const void* a, const void* b) { double u = *(const double*)a, v = *(const double*)b; return (u > v) - (u < v); }

// points inside each gap between the roots and beyond both ends
static Points sample_points(const Expr* f) {
    Points R = { .n = 0 }, P = { .n = 0 };
    expr_roots(f, &R);
    qsort(R.x, (size_t)R.n, sizeof R.x[0], cmp_double);
    if (R.n == 0) return P;
    double lo = R.x[0], hi = R.x[R.n - 1];
    add_point(&P, lo - 0.31 - 0.2 * fabs(lo)); add_point(&P, lo - 1.37 - fabs(lo));
    add_point(&P, hi + 0.29 + 0.2 * fabs(hi)); add_point(&P, hi + 1.43 + fabs(hi)); add_point(&P, hi + 0.71 + 0.5 * fabs(hi));
    for (double k = 2.7; k < 100; k *= 3.37) { add_point(&P, hi + k * (1 + fabs(hi))); add_point(&P, lo - k * (1 + fabs(lo))); }   // far out
    for (int i = 0; i + 1 < R.n; i++) {
        double g = R.x[i + 1] - R.x[i];
        if (g < 1e-6) continue;
        add_point(&P, R.x[i] + 0.382 * g); add_point(&P, R.x[i] + 0.618 * g); add_point(&P, R.x[i] + 0.13 * g);
        add_point(&P, R.x[i] + 0.5 * g); add_point(&P, R.x[i] + 0.81 * g);
    }
    return P;
}

// F' = f numerically at 3 points or more where f is real (f's own points and extra ones); *why otherwise
static bool verified_with(const Expr* F, const Expr* f, const Points* extra, const char** why) {
    Points P = sample_points(f);
    for (int i = 0; i < extra->n; i++) add_point(&P, extra->x[i]);
    int n = sqrt_agree_points(F, f, P.x, P.n);
    if (n >= 3) return true;
    *why = n < 0 ? "internal check failed: the integral with fractional powers does not differentiate back"
                 : "the answer could not be checked numerically (too few points where the integrand is real and the answer evaluates)";
    return false;
}

static bool verified(const Expr* F, const Expr* f, const char** why) { return verified_with(F, f, &(Points){ .n = 0 }, why); }

// --- the integral ---

// ∫ f through one substitution: the answer, or NULL with *why
static Expr* through(const Expr* f, const Sub* s, const char** why) {
    Part g;
    QFn H;
    if (!to_y(f, s, &g)) return NULL;
    bool ok = integrand_in_y(&g, s, &H);
    qfn_free(&g.G);
    if (!ok) return NULL;
    Expr* h = qfn_expr(&H);
    Expr* Fy = integrate(h, "x");
    free_expr(h); qfn_free(&H);
    if (!Fy) { *why = integrate_error(); return NULL; }
    Expr* G = rational_first(Fy);
    Expr* F = expr_map_fractions(G, frac_back, s);
    free_expr(Fy); free_expr(G);
    if (verified(F, f, why)) return F;
    free_expr(F);
    return NULL;
}

// the candidate exponents e of B = x^e·V: 0, the lowest and the highest
static int candidates(const QFn* B, long e[3]) {
    long lo = lowest_exponent(B->num) - lowest_exponent(B->den), hi = polynomial_degree(B->num) - polynomial_degree(B->den);
    int n = 0;
    e[n++] = 0;
    if (lo != 0) e[n++] = lo;
    if (hi != 0 && hi != lo) e[n++] = hi;
    return n;
}

// --- products R(x)·B^p: Chebyshev's proof, and u = B when R/B' is rational in B ---

typedef struct {
    QFn R;            // the rational cofactor
    Rational p;       // the power of B
    const QFn* B;
} Mono;

static bool mono_of(const Expr* e, Mono* M, long sign);

// R times q^sign
static void mono_times(Mono* M, const QFn* q, long sign) {
    QFn t = qfn_ipow(q, sign), u = qfn_mul(&M->R, &t);
    qfn_free(&t); qfn_free(&M->R);
    M->R = u;
}

// adds sign·r to the power of B
static void mono_radical(Mono* M, const Rational* r, long sign) {
    Rational t = rat_from_int(sign);
    rat_mul(&t, &t, r);
    rat_add(&M->p, &M->p, &t);
    rat_clear(&t);
}

// multiplies in e^sign: rational factors into R, radicals of B into p; false for a sum with a radical
static bool mono_of(const Expr* e, Mono* M, long sign) {
    Rational r;
    rat_init(&r);
    QFn q;
    bool ok = true;
    if (radical_exponent(e, &r)) mono_radical(M, &r, sign);
    else if (as_qfn(e, &q)) { ok = !qfn_is_zero(&q) || sign > 0; if (ok) mono_times(M, &q, sign); qfn_free(&q); }
    else if (e->type == EXPR_NEG) {                            // (-g)^sign = (-1)^sign·g^sign
        ok = mono_of(e->operand, M, sign);
        if (ok && sign % 2) { QFn m = qfn_const(-1, 1); mono_times(M, &m, 1); qfn_free(&m); }
    }
    else if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV))
        ok = mono_of(e->binop.left, M, sign) && mono_of(e->binop.right, M, e->binop.op == OP_MUL ? sign : -sign);
    else if (e->type == EXPR_BINOP && e->binop.op == OP_POW && sqf_constant_of(e->binop.right, &r) && rat_integral(&r) &&
             mpz_fits_slong_p(mpq_numref(r.val)) && labs(mpz_get_si(mpq_numref(r.val))) <= 64)
        ok = mono_of(e->binop.left, M, sign * mpz_get_si(mpq_numref(r.val)));
    else ok = false;
    rat_clear(&r);
    return ok;
}

// f = R·B^p; false when f is no such product
static bool mono_split(const Expr* f, const QFn* B, Mono* M) {
    *M = (Mono){ qfn_const(1, 1), rat_zero_val(), B };
    if (mono_of(f, M, 1)) return true;
    qfn_free(&M->R); rat_clear(&M->p);
    return false;
}

static void mono_free(Mono* M) { qfn_free(&M->R); rat_clear(&M->p); }

// the power m of R = c·x^m; false when R is no monomial
static bool monomial_power(const QFn* R, Rational* m) {
    const Polynomial *n = R->num, *d = R->den;
    if (!n->head || n->head->next || d->head->next) return false;
    Rational t = rat_from_int(n->head->exponent - d->head->exponent);
    rat_set(m, &t);
    rat_clear(&t);
    return true;
}

// f = c·x^m·B^p, B = x^j·(a + b·x^n) two terms, and none of p, (m' + 1)/n, (m' + 1)/n + p an integer
// (m' = m + j·p): not elementary
static bool chebyshev_refutes(const Expr* f, const QFn* B) {
    const Polynomial* P = B->num;
    if (polynomial_degree(B->den) != 0 || !P->head || !P->head->next || P->head->next->next) return false;
    Mono M;
    if (!mono_split(f, B, &M)) return false;
    Rational m, q;
    rat_init(&m); rat_init(&q);
    bool proof = !rat_integral(&M.p) && monomial_power(&M.R, &m);
    if (proof) {
        int j = P->head->next->exponent;
        Rational t = rat_from_int(j), n = rat_from_int(P->head->exponent - j), one = rat_one_val();
        rat_mul(&t, &t, &M.p);
        rat_add(&t, &t, &m);                                   // m' = m + j·p
        rat_add(&t, &t, &one);
        rat_div(&q, &t, &n);                                   // (m' + 1)/n
        proof = !rat_integral(&q);
        rat_add(&q, &q, &M.p);
        proof = proof && !rat_integral(&q);
        rat_clear(&t); rat_clear(&n); rat_clear(&one);
    }
    rat_clear(&m); rat_clear(&q);
    mono_free(&M);
    return proof;
}

// p = Σ d_i·Q^i with constant d_i: Σ d_i·w^i; NULL otherwise
static Polynomial* in_powers_of(const Polynomial* p, const Polynomial* Q) {
    Polynomial *rest = poly_copy(p), *out = create_polynomial();
    for (int i = 0; !poly_is_zero(rest); i++) {
        PolyDivResult d = poly_divmod(rest, Q);
        bool constant = polynomial_degree(d.remainder) <= 0;
        if (constant && !poly_is_zero(d.remainder)) add_term(out, &d.remainder->head->coeff, i);
        free_polynomial(rest); free_polynomial(d.remainder);
        rest = d.quotient;
        if (!constant) { free_polynomial(rest); free_polynomial(out); return NULL; }
    }
    free_polynomial(rest);
    return out;
}

// --- the entry point ---

// ∫ f by the substitutions for its base, else Chebyshev's proof
static RischResult by_substitution(const Expr* f) {
    Radicals R = { .N = 1 };
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    if (!scan(f, &R)) { if (R.have) qfn_free(&R.B); r.reason = R.why; return r; }
    if (!R.have) { r.reason = "no fractional power"; return r; }
    long e[3];
    int n = candidates(&R.B, e);
    const char* why = NULL;
    for (int i = 0; i < n && r.status == RISCH_UNSUPPORTED; i++) {
        Sub s;
        if (!sub_for(&R, e[i], &s)) continue;
        Expr* F = through(f, &s, &why);
        if (F) r = (RischResult){ RISCH_OK, F, NULL };
        sub_free(&s);
    }
    if (r.status == RISCH_UNSUPPORTED && chebyshev_refutes(f, &R.B)) r = (RischResult){ RISCH_NONELEMENTARY, expr_copy(f), CHEBYSHEV_PROOF };
    else if (r.status == RISCH_UNSUPPORTED) r.reason = why;
    qfn_free(&R.B);
    return r;
}

// p(T) for a polynomial T, by Horner
static Polynomial* compose(const Polynomial* p, const Polynomial* T) {
    Polynomial* r = create_polynomial();
    int d = polynomial_degree(p);
    for (int i = d; i >= 0 && !poly_is_zero(p); i--) {
        Polynomial* m = poly_multiply(r, T);
        Rational c;
        rat_init(&c);
        poly_coeff(&c, p, i);
        Polynomial* cp = poly_constant(&c);
        free_polynomial(r);
        r = poly_add(m, cp);
        free_polynomial(m); free_polynomial(cp);
        rat_clear(&c);
    }
    return r;
}

// num(T)/den(T) as one reduced fraction
static Expr* frac_at(const Polynomial* num, const Polynomial* den, const void* T) {
    Rational one = rat_one_val();
    QFn q = qfn_from(compose(num, T), den ? compose(den, T) : poly_constant(&one));
    rat_clear(&one);
    Expr* e = polynomial_degree(q.den) == 0 ? qfn_expr(&q) : create_rational_fn(poly_copy(q.num), poly_copy(q.den));
    qfn_free(&q);
    return e;
}

// ∫ g, g = f(X(t)) written in x, then t = T(x) put back and checked against f; a proof stays one for f
static RischResult through_change(const Expr* f, Expr* g, const Polynomial* T) {
    RischResult r = by_substitution(g);
    free_expr(g);
    if (r.status == RISCH_NONELEMENTARY) { free_expr(r.result); r.result = expr_copy(f); }
    if (r.status != RISCH_OK) return r;
    Expr* F = expr_map_fractions(r.result, frac_at, T);
    free_expr(r.result);
    const char* why = NULL;
    if (verified(F, f, &why)) return (RischResult){ RISCH_OK, F, NULL };
    free_expr(F);
    return (RischResult){ RISCH_UNSUPPORTED, NULL, why };
}

// x = t + c for a polynomial base, c = -b_(n-1)/(n·b_n), which makes it b_n·t^n + (no t^(n-1) term)
static RischResult by_shift(const Expr* f, const QFn* B) {
    const Polynomial* P = B->num;
    int n = polynomial_degree(P);
    Rational c, t;
    rat_init(&c); rat_init(&t);
    poly_coeff(&c, P, n - 1);
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    if (polynomial_degree(B->den) == 0 && n >= 2 && !rat_is_zero(&c)) {
        Rational nb = rat_from_int(n), one = rat_one_val();
        rat_mul(&nb, &nb, &P->head->coeff);
        rat_div(&c, &c, &nb);
        rat_neg(&c, &c);                                       // x = t + c
        Polynomial *X = create_polynomial(), *T = create_polynomial();
        add_term(X, &one, 1); add_term(X, &c, 0);
        rat_neg(&t, &c);
        add_term(T, &one, 1); add_term(T, &t, 0);
        Expr* Xe = create_poly_expr(X);
        r = through_change(f, expr_subst_x(f, Xe), T);
        free_expr(Xe); free_polynomial(T);
        rat_clear(&nb); rat_clear(&one);
    }
    rat_clear(&c); rat_clear(&t);
    return r;
}

// f = R·B^p with R/B' = S(B) rational: ∫ S(u)·u^p du at u = B
static RischResult by_inner(const Expr* f, const QFn* B) {
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    Mono M;
    if (polynomial_degree(B->den) != 0 || polynomial_degree(B->num) < 2 || !mono_split(f, B, &M)) return r;
    Polynomial* dB = poly_derivative(B->num);
    QFn d = qfn_poly(dB), id = qfn_inv(&d), S = qfn_mul(&M.R, &id);
    Polynomial *Sn = in_powers_of(S.num, B->num), *Sd = Sn ? in_powers_of(S.den, B->num) : NULL;
    if (Sd) {
        Polynomial* u = create_polynomial();
        Rational one = rat_one_val();
        add_term(u, &one, 1);
        rat_clear(&one);
        Expr* g = create_mul(create_rational_fn(Sn, Sd), create_pow(create_poly_expr(u), create_const_rat(&M.p)));
        Sn = Sd = NULL;
        r = through_change(f, g, B->num);
    }
    if (Sn) free_polynomial(Sn);
    free_polynomial(dB); qfn_free(&d); qfn_free(&id); qfn_free(&S);
    mono_free(&M);
    return r;
}

// --- pullbacks: u = R(x)/y, y = B^(1/N), when f·dx = u^s·T(u^N) du (pseudo-elliptic integrands) ---

enum { MAX_PULL_DEGREE = 12 };

// the degree of a rational function: the larger of its numerator's and denominator's
static int qfn_degree(const QFn* q) {
    int n = polynomial_degree(q->num), d = polynomial_degree(q->den);
    return n > d ? n : d;
}

// p(w) for a rational w, by Horner
static QFn poly_at_qfn(const Polynomial* p, const QFn* w) {
    QFn r = qfn_zero();
    for (int i = polynomial_degree(p); i >= 0 && !poly_is_zero(p); i--) {
        Rational c;
        rat_init(&c);
        poly_coeff(&c, p, i);
        QFn m = qfn_mul(&r, w), cc = qfn_rat(&c), t = qfn_add(&m, &cc, 1);
        qfn_free(&m); qfn_free(&cc); qfn_free(&r);
        r = t;
        rat_clear(&c);
    }
    return r;
}

// the columns of the linear system for T = P/D of degree k with T(w) = H: Hn·wn^j·wd^(k-j) (for D) and
// -Hd·wn^i·wd^(k-i) (for P), as polynomials
static Polynomial** system_columns(const QFn* H, const QFn* w, int k) {
    Polynomial** col = calloc((size_t)(2 * k + 2), sizeof(Polynomial*));
    Rational m = rat_from_int(-1);
    for (int j = 0; j <= k; j++) {
        Polynomial *a = poly_pow(w->num, (unsigned)j), *b = poly_pow(w->den, (unsigned)(k - j)), *ab = poly_multiply(a, b);
        col[j] = poly_multiply(H->num, ab);
        Polynomial* hd = poly_multiply(H->den, ab);
        col[k + 1 + j] = poly_scale(hd, &m);
        free_polynomial(a); free_polynomial(b); free_polynomial(ab); free_polynomial(hd);
    }
    rat_clear(&m);
    return col;
}

// a nonzero null vector of the columns with some D coefficient (the first k + 1) nonzero, into v; false if none
static bool null_vector(Polynomial** col, int n, int k, Rational* v) {
    int rows = 0;
    for (int c = 0; c < n; c++) { int d = polynomial_degree(col[c]); if (d + 1 > rows) rows = d + 1; }
    Matrix* A = matrix_create(rows, n);
    for (int c = 0; c < n; c++) for (int r = 0; r < rows; r++) poly_coeff(&MAT_AT(A, r, c), col[c], r);
    Matrix* E = matrix_rref(A);
    int pivot_of[64];
    for (int c = 0; c < n; c++) pivot_of[c] = -1;
    for (int r = 0, c = 0; r < rows && c < n; c++) if (!rat_is_zero(&MAT_AT(E, r, c))) pivot_of[c] = r++;
    bool found = false;
    for (int fcol = 0; fcol < n && !found; fcol++) {
        if (pivot_of[fcol] >= 0) continue;
        for (int c = 0; c < n; c++) rat_set_si(&v[c], c == fcol ? 1 : 0, 1);
        for (int c = 0; c < n; c++) if (pivot_of[c] >= 0) rat_neg(&v[c], &MAT_AT(E, pivot_of[c], fcol));
        for (int j = 0; j <= k && !found; j++) found = !rat_is_zero(&v[j]);
    }
    matrix_free(A); matrix_free(E);
    return found;
}

// T with T(w) = H exactly (checked by composing); false when H is no rational function of w
static bool as_function_of(const QFn* H, const QFn* w, QFn* T) {
    int dH = qfn_degree(H), dw = qfn_degree(w);
    if (dw == 0 || dH % dw || dH / dw > MAX_PULL_DEGREE) return false;
    int k = dH / dw, n = 2 * k + 2;
    Polynomial** col = system_columns(H, w, k);
    Rational v[2 * MAX_PULL_DEGREE + 2];
    for (int c = 0; c < n; c++) rat_init(&v[c]);
    bool ok = null_vector(col, n, k, v);
    if (ok) {
        Polynomial *P = create_polynomial(), *D = create_polynomial();
        for (int i = k; i >= 0; i--) { add_term(D, &v[i], i); add_term(P, &v[k + 1 + i], i); }
        *T = qfn_from(P, D);
        QFn Pw = poly_at_qfn(T->num, w), Dw = poly_at_qfn(T->den, w), iD = qfn_inv(&Dw), Tw = qfn_mul(&Pw, &iD);
        ok = !qfn_is_zero(&Dw) && qfn_same(&Tw, H);
        qfn_free(&Pw); qfn_free(&Dw); qfn_free(&iD); qfn_free(&Tw);
        if (!ok) qfn_free(T);
    }
    for (int c = 0; c < n; c++) { rat_clear(&v[c]); free_polynomial(col[c]); }
    free(col);
    return ok;
}

// the pullback: f = S·B^(q/N) and u = R·B^(-1/N)
typedef struct {
    const QFn *S, *B;
    long q, N;
    const Polynomial* R;
} Pull;

// p(x^N)
static Polynomial* stretch(const Polynomial* p, long N) {
    Polynomial* r = create_polynomial();
    for (const Term* t = p->head; t; t = t->next) add_term(r, &t->coeff, (int)(t->exponent * N));
    return r;
}

// the integrand in u, u^s·T(u^N), when f·dx = that du; false otherwise
static bool pulled_integrand(const Pull* P, QFn* g) {
    long s = ((-(P->q + 1)) % P->N + P->N) % P->N, m = (P->q + 1 + s) / P->N;
    QFn R = qfn_poly(P->R), dR = qfn_derivative(&R), dB = qfn_derivative(P->B), Nq = qfn_const(P->N, 1);
    QFn a = qfn_mul(&Nq, P->B), aR = qfn_mul(&a, &dR), bR = qfn_mul(&R, &dB), num = qfn_add(&aR, &bR, -1);   // N·B·R' - R·B'
    bool ok = !qfn_is_zero(&num);
    if (ok) {
        QFn ia = qfn_inv(&a), K = qfn_mul(&num, &ia), Bm = qfn_ipow(P->B, m), Rs = qfn_ipow(&R, s), KR = qfn_mul(&K, &Rs), iKR = qfn_inv(&KR);
        QFn SB = qfn_mul(P->S, &Bm), H = qfn_mul(&SB, &iKR), RN = qfn_ipow(&R, P->N), iB = qfn_inv(P->B), w = qfn_mul(&RN, &iB), T;
        ok = as_function_of(&H, &w, &T);
        if (ok) {
            QFn us = x_pow(s), Tn = { stretch(T.num, P->N), stretch(T.den, P->N) }, Ts = qfn_from(Tn.num, Tn.den);
            *g = qfn_mul(&us, &Ts);
            qfn_free(&us); qfn_free(&Ts); qfn_free(&T);
        }
        qfn_free(&ia); qfn_free(&K); qfn_free(&Bm); qfn_free(&Rs); qfn_free(&KR); qfn_free(&iKR);
        qfn_free(&SB); qfn_free(&H); qfn_free(&RN); qfn_free(&iB); qfn_free(&w);
    }
    qfn_free(&R); qfn_free(&dR); qfn_free(&dB); qfn_free(&Nq); qfn_free(&a); qfn_free(&aR); qfn_free(&bR); qfn_free(&num);
    return ok;
}

// u^i = R^i·B^(-i/N): p(u) = Σ_r A_r·B^(-r/N), A_r = Σ_{i = k·N + r} c_i·R^i·B^(-k), into A
static void pull_components(const Polynomial* p, const Pull* P, QFn* A) {
    QFn R = qfn_poly(P->R);
    for (long r = 0; r < P->N; r++) A[r] = qfn_zero();
    for (const Term* t = p->head; t; t = t->next) {
        long r = t->exponent % P->N;
        QFn Ri = qfn_ipow(&R, t->exponent), Bk = qfn_ipow(P->B, -(t->exponent / P->N)), c = qfn_rat(&t->coeff);
        QFn RB = qfn_mul(&Ri, &Bk), cRB = qfn_mul(&c, &RB), sum = qfn_add(&A[r], &cRB, 1);
        qfn_free(&Ri); qfn_free(&Bk); qfn_free(&c); qfn_free(&RB); qfn_free(&cRB); qfn_free(&A[r]);
        A[r] = sum;
    }
    qfn_free(&R);
}

// Σ_r A_r / B^(r/N) as an expression; frees the A_r
static Expr* pull_assemble(QFn* A, const Pull* P) {
    Expr* sum = NULL;
    for (long r = 0; r < P->N; r++) {
        if (!qfn_is_zero(&A[r])) {
            long g = gcd_long(r, P->N);
            Rational ex = rat_from_si(r / g, P->N / g);
            Expr* root = r == 0 ? NULL : P->N / g == 2 ? create_sqrt(base_expr(P->B)) : create_pow(base_expr(P->B), create_const_rat(&ex));
            rat_clear(&ex);
            sum = expr_append_sum(sum, root ? create_div(qfn_expr(&A[r]), root) : qfn_expr(&A[r]));
        }
        qfn_free(&A[r]);
    }
    return sum ? sum : create_const(0);
}

// num(u)/den(u) in x; when den(u) = D_r·B^(-r/N) alone, Σ A_i/D_r·B^(-(i - r)/N) with B^(N/N) = B for i < r
static Expr* frac_pull(const Polynomial* num, const Polynomial* den, const void* pv) {
    const Pull* P = pv;
    QFn A[MAX_N], D[MAX_N], T[MAX_N];
    pull_components(num, P, A);
    if (!den) return pull_assemble(A, P);
    pull_components(den, P, D);
    long r = single_power(D, P->N);
    if (r < 0) return create_div(pull_assemble(A, P), pull_assemble(D, P));
    QFn inv = qfn_inv(&D[r]), Binv = qfn_mul(&inv, P->B);
    for (long i = 0; i < P->N; i++) {
        T[(i - r + P->N) % P->N] = qfn_mul(&A[i], i >= r ? &inv : &Binv);
        qfn_free(&A[i]); qfn_free(&D[i]);
    }
    qfn_free(&inv); qfn_free(&Binv);
    return pull_assemble(T, P);
}

// ∫ f through one pullback: the answer, or NULL
static Expr* through_pullback(const Expr* f, const Pull* P) {
    QFn g;
    if (!pulled_integrand(P, &g)) return NULL;
    Expr* ge = qfn_expr(&g);
    Expr* Fu = integrate(ge, "x");
    free_expr(ge); qfn_free(&g);
    if (!Fu) return NULL;
    Expr* G = rational_first(Fu);
    Expr* F = expr_map_fractions(G, frac_pull, P);
    free_expr(Fu); free_expr(G);
    const char* why = NULL;
    if (verified(F, f, &why)) return F;
    free_expr(F);
    return NULL;
}

// candidate numerators R: x, the linear factors of B and S, and the tangent lines N·B(x0) + B'(x0)·(x - x0) at
// the rational poles x0 of S
typedef struct {
    Polynomial* R[24];
    int n;
} Candidates;

static void add_candidate(Candidates* C, Polynomial* R) {
    for (int i = 0; i < C->n; i++) if (sqf_same_poly(C->R[i], R)) { free_polynomial(R); return; }
    if (C->n < 24) C->R[C->n++] = R; else free_polynomial(R);
}

// the linear factors of p, and (tangent) the tangent lines at their roots
static void linear_factors(const Polynomial* p, Candidates* C, const Pull* tangent) {
    if (polynomial_degree(p) < 1) return;
    Factorization* F = factorize(p);
    for (int i = 0; F && i < F->count; i++) {
        const Polynomial* fac = F->factors[i];
        if (polynomial_degree(fac) != 1) continue;
        add_candidate(C, poly_copy(fac));
        if (!tangent) continue;
        Rational a, b, x0, t, n;
        rat_init(&a); rat_init(&b); rat_init(&x0); rat_init(&t); rat_init(&n);
        poly_coeff(&a, fac, 1); poly_coeff(&b, fac, 0);
        rat_div(&x0, &b, &a); rat_neg(&x0, &x0);
        QFn dB = qfn_derivative(tangent->B);
        Rational bn, bd, dn, dd;
        rat_init(&bn); rat_init(&bd); rat_init(&dn); rat_init(&dd);
        poly_eval_rat(&bn, tangent->B->num, &x0); poly_eval_rat(&bd, tangent->B->den, &x0);
        poly_eval_rat(&dn, dB.num, &x0); poly_eval_rat(&dd, dB.den, &x0);
        if (!rat_is_zero(&bd) && !rat_is_zero(&dd)) {
            Rational Bx, Dx, one = rat_one_val();
            rat_init(&Bx); rat_init(&Dx);
            rat_div(&Bx, &bn, &bd); rat_div(&Dx, &dn, &dd);
            rat_set_si(&n, tangent->N, 1);
            rat_mul(&t, &n, &Bx);                              // N·B(x0) - B'(x0)·x0 + B'(x0)·x
            Rational c;
            rat_init(&c);
            rat_mul(&c, &Dx, &x0);
            rat_sub(&t, &t, &c);
            Polynomial* L = create_polynomial();
            add_term(L, &Dx, 1); add_term(L, &t, 0);
            if (polynomial_degree(L) == 1) add_candidate(C, L); else free_polynomial(L);
            rat_clear(&Bx); rat_clear(&Dx); rat_clear(&one); rat_clear(&c);
        }
        qfn_free(&dB);
        rat_clear(&a); rat_clear(&b); rat_clear(&x0); rat_clear(&t); rat_clear(&n);
        rat_clear(&bn); rat_clear(&bd); rat_clear(&dn); rat_clear(&dd);
    }
    if (F) free_factorization(F);
}

// ∫ f = S·B^(q/N) through u = R/B^(1/N) for the candidate R
static RischResult by_pullback(const Expr* f, const QFn* B) {
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    Mono M;
    if (!mono_split(f, B, &M)) return r;
    if (rat_integral(&M.p) || !mpz_fits_slong_p(mpq_denref(M.p.val)) || mpz_cmp_ui(mpq_denref(M.p.val), MAX_N) > 0) { mono_free(&M); return r; }
    Pull P = { &M.R, B, mpz_get_si(mpq_numref(M.p.val)), mpz_get_si(mpq_denref(M.p.val)), NULL };
    Candidates C = { .n = 0 };
    Rational one = rat_one_val();
    Polynomial* X = create_polynomial();
    add_term(X, &one, 1);
    rat_clear(&one);
    add_candidate(&C, X);
    linear_factors(M.R.den, &C, &P);                           // tangents at the poles first
    linear_factors(B->num, &C, NULL);
    linear_factors(B->den, &C, NULL);
    linear_factors(M.R.num, &C, NULL);
    for (int i = 0; i < C.n && r.status == RISCH_UNSUPPORTED; i++) {
        P.R = C.R[i];
        Expr* F = through_pullback(f, &P);
        if (F) r = (RischResult){ RISCH_OK, F, NULL };
    }
    for (int i = 0; i < C.n; i++) free_polynomial(C.R[i]);
    mono_free(&M);
    return r;
}

// --- cube roots of even quadratics (genus 1, poles at irrational points): closed forms ---
// ∫ k/((x² + c')·(a + b·x²)^(1/3)) with a > 0 and b·c' = 9a (family A) or b·c' = -3a (family B) is elementary.
// With q = sqrt(|b/a|), s = q·x and Y = (a + b·x²)^(1/3)/a^(1/3), it is K·F0(s, Y) for one of four canonical
// antiderivatives (Rubi's, each checked to 30 digits), K = ±k·b/(a^(4/3)·q); atanh(z) is written
// 1/2·ln|(1 + z)/(1 - z)|. The answer is checked like any other.

// an exact constant r·2^(e/3)·sqrt(n)·(a^(-1/3) when ia), n squarefree
typedef struct {
    Rational r;
    long n;
    int e;
    bool ia;
} Coef;

static Coef coef(long num, long den) { return (Coef){ rat_from_si(num, den), 1, 0, false }; }
static void coef_free(Coef* c) { rat_clear(&c->r); }

// a·b (takes neither)
static Coef coef_mul(const Coef* a, const Coef* b) {
    Coef c = { rat_zero_val(), a->n * b->n, a->e + b->e, a->ia || b->ia };
    rat_mul(&c.r, &a->r, &b->r);
    long g = gcd_long(a->n, b->n);                             // sqrt(n1)·sqrt(n2) = g·sqrt(n1·n2/g²)
    c.n /= g * g;
    Rational gr = rat_from_int(g), two = rat_from_int(2);
    rat_mul(&c.r, &c.r, &gr);
    if (c.e >= 3) { c.e -= 3; rat_mul(&c.r, &c.r, &two); }
    rat_clear(&gr); rat_clear(&two);
    return c;
}

// 1/sqrt(n)·r = r·sqrt(n)/n, and 1/2^(e/3) = 2^((3-e)/3)/2: the inverse of a coefficient without a^(-1/3)
static Coef coef_inv(const Coef* a) {
    Coef c = { rat_one_val(), a->n, a->e ? 3 - a->e : 0, false };
    Rational d = rat_from_int(a->n * (a->e ? 2 : 1));
    rat_mul(&d, &d, &a->r);
    rat_div(&c.r, &c.r, &d);
    rat_clear(&d);
    return c;
}

// |c| without a^(-1/3) as a factor expression, NULL for 1; *minus when c < 0
static Expr* coef_factor(const Coef* c, bool* minus) {
    Rational m, a;
    rat_init(&m); rat_init(&a);
    rat_neg(&m, &c->r);
    *minus = rat_is_negative(&c->r);
    rat_abs(&a, &c->r);
    Expr* k = rat_is_one(&a) ? NULL : create_const_rat(&a);
    rat_clear(&m); rat_clear(&a);
    if (c->e) { Rational ex = rat_from_si(c->e, 3); Expr* t = create_pow(create_const(2), create_const_rat(&ex)); rat_clear(&ex); k = k ? create_mul(k, t) : t; }
    if (c->n > 1) { Expr* t = create_sqrt(create_const(c->n)); k = k ? create_mul(k, t) : t; }
    return k;
}

// c·E as an expression; takes E. a3 is a^(1/3) (only used when c.ia)
static Expr* coef_times(const Coef* c, Expr* E, const Expr* a3) {
    bool minus;
    Expr* k = coef_factor(c, &minus);
    Expr* out = k ? create_mul(k, E) : E;
    if (c->ia) out = create_div(out, expr_copy(a3));
    return minus ? create_neg(out) : out;
}

// the data of one closed form: q = sqrt(|b/a|) as a coefficient, Y, x and a^(1/3)
typedef struct {
    Coef q;
    const Expr *Y, *a3;
} Closed;

static Expr* var_x_e(void) { Polynomial* X = create_polynomial(); Rational one = rat_one_val(); add_term(X, &one, 1); rat_clear(&one); return create_poly_expr(X); }

// 1 - t·Y with t = 2^(e/3)
static Expr* one_minus_tY(const Closed* C, int e) {
    Coef t = { rat_one_val(), 1, e, false };
    Expr* d = create_sub(create_const(1), coef_times(&t, expr_copy(C->Y), NULL));
    coef_free(&t);
    return d;
}

// z = num/den
typedef struct {
    Expr *num, *den;
} Frac;

// c·ln|(den + num)/(den - num)| = 2c·atanh(num/den); takes z
static Expr* ln_ratio(const Coef* c, Frac z, const Expr* a3) {
    Expr* q = create_div(create_add(expr_copy(z.den), expr_copy(z.num)), create_sub(z.den, z.num));
    return coef_times(c, create_ln(q), a3);
}

// z as one expression; takes z
static Expr* frac_expr(Frac z) {
    if (z.den->type == EXPR_CONST && rat_is_one(&z.den->constant)) { free_expr(z.den); return z.num; }
    return create_div(z.num, z.den);
}

// c alone as an expression (no a^(-1/3))
static Expr* coef_value(const Coef* c) {
    bool minus;
    Expr* k = coef_factor(c, &minus);
    if (!k) k = create_const(1);
    return minus ? create_neg(k) : k;
}

// c·u/x (u NULL: c/x), as a fraction; takes u
static Frac c_over_x(const Coef* c, Expr* u) { return (Frac){ u ? coef_times(c, u, NULL) : coef_value(c), var_x_e() }; }

// c·x as a fraction
static Frac c_times_x(const Coef* c) { return (Frac){ coef_times(c, var_x_e(), NULL), create_const(1) }; }

// K·c (takes neither)
static Expr* term(const Coef* K, Coef c, Expr* f, const Closed* C) {
    Coef kc = coef_mul(K, &c);
    Expr* e = coef_times(&kc, f, C->a3);
    coef_free(&kc); coef_free(&c);
    return e;
}

// K·atanh-term: c·atanh(z) = (c/2)·ln|(1 + z)/(1 - z)|
static Expr* term_atanh(const Coef* K, Coef c, Frac z, const Closed* C) {
    Coef half = coef(1, 2), ch = coef_mul(&c, &half), kc = coef_mul(K, &ch);
    Expr* e = ln_ratio(&kc, z, C->a3);
    coef_free(&half); coef_free(&ch); coef_free(&kc); coef_free(&c);
    return e;
}

// family A (√3/12 = 1/(4√3)):
//  +: atan(s/3)/12 + atan((1-Y)²/(3s))/12 - atanh(√3(1-Y)/s)·√3/12
//  -: atan(√3(1-Y)/s)·√3/12 + atanh(s/3)/12 - atanh((1-Y)²/(3s))/12
static Expr* canon_a(const Closed* C, const Coef* K, bool plus) {
    Coef q3 = coef(1, 3), r3 = { rat_one_val(), 3, 0, false }, iq = coef_inv(&C->q);
    Coef s3 = coef_mul(&C->q, &q3), i3q = coef_mul(&q3, &iq), r3q = coef_mul(&r3, &iq);   // q/3, 1/(3q), √3/q
    Frac t1 = c_times_x(&s3);                                  // (q/3)·x
    Frac t2 = c_over_x(&i3q, create_pow(create_sub(create_const(1), expr_copy(C->Y)), create_const(2)));
    Frac t3 = c_over_x(&r3q, create_sub(create_const(1), expr_copy(C->Y)));
    Coef c43 = { rat_from_si(1, 12), 3, 0, false };
    Expr* out;
    if (plus) out = create_sub(create_add(term(K, coef(1, 12), create_atan(frac_expr(t1)), C), term(K, coef(1, 12), create_atan(frac_expr(t2)), C)), term_atanh(K, c43, t3, C));
    else out = create_sub(create_add(term(K, c43, create_atan(frac_expr(t3)), C), term_atanh(K, coef(1, 12), t1, C)), term_atanh(K, coef(1, 12), t2, C));
    coef_free(&q3); coef_free(&r3); coef_free(&iq); coef_free(&s3); coef_free(&i3q); coef_free(&r3q);
    return out;
}

// family B (1/(6·2^(2/3)) = 2^(1/3)/12, 1/(2·2^(2/3)) = 2^(1/3)/4, 1/(2·2^(2/3)·√3) = 2^(1/3)·√3/12, t = 2^(1/3)):
//  +: -atan(s)·2^(1/3)/12 + atan(s/(1 + tY))·2^(1/3)/4 - atanh(√3/s)·c - atanh(√3(1 - tY)/s)·c
//  -: atan(√3/s)·c + atan(√3(1 - tY)/s)·c - atanh(s)·2^(1/3)/12 + atanh(s/(1 + tY))·2^(1/3)/4, c = 2^(1/3)·√3/12
static Expr* canon_b(const Closed* C, const Coef* K, bool plus) {
    Coef iq = coef_inv(&C->q), r3 = { rat_one_val(), 3, 0, false }, r3q = coef_mul(&r3, &iq), one = coef(1, 1);
    Coef t = { rat_one_val(), 1, 1, false };
    Frac u1 = c_times_x(&C->q);
    Frac u2 = { coef_times(&C->q, var_x_e(), NULL), create_add(create_const(1), coef_times(&t, expr_copy(C->Y), NULL)) };
    Frac u3 = c_over_x(&r3q, NULL);
    Frac u4 = c_over_x(&r3q, one_minus_tY(C, 1));
    Coef c12 = { rat_from_si(1, 12), 1, 1, false }, c4 = { rat_from_si(1, 4), 1, 1, false }, c3 = { rat_from_si(1, 12), 3, 1, false };
    Coef c3b = { rat_from_si(1, 12), 3, 1, false }, c12b = { rat_from_si(1, 12), 1, 1, false };
    Expr* out;
    if (plus) out = create_sub(create_sub(create_add(create_neg(term(K, c12, create_atan(frac_expr(u1)), C)), term(K, c4, create_atan(frac_expr(u2)), C)), term_atanh(K, c3, u3, C)), term_atanh(K, c3b, u4, C));
    else out = create_add(create_sub(create_add(term(K, c3, create_atan(frac_expr(u3)), C), term(K, c3b, create_atan(frac_expr(u4)), C)), term_atanh(K, c12, u1, C)), term_atanh(K, c4, u2, C));
    coef_free(&c12b); coef_free(&iq); coef_free(&r3); coef_free(&r3q); coef_free(&one); coef_free(&t);
    return out;
}

// sqrt(r) = c·sqrt(n) as a coefficient
static Coef sqrt_coef(const Rational* r) {
    Coef c = { rat_zero_val(), 1, 0, false };
    mpz_t m;
    mpz_init(m);
    rat_sqrt_split(r, &c.r, m);
    c.n = mpz_get_si(m);
    mpz_clear(m);
    return c;
}

// r^(1/q) exactly when r is a q-th power (into *c); false otherwise
static bool exact_root(const Rational* r, unsigned long q, Rational* c) {
    mpz_t n, d;
    mpz_init(n); mpz_init(d);
    bool exact = mpz_root(n, mpq_numref(r->val), q) && mpz_root(d, mpq_denref(r->val), q);
    if (exact) { mpq_set_num(c->val, n); mpq_set_den(c->val, d); mpq_canonicalize(c->val); }
    mpz_clear(n); mpz_clear(d);
    return exact;
}

// the family of k/((x² + c')·(a + b·x²)^(1/3)): 'A', 'B' or 0, with a, b, c', k read off
typedef struct {
    Rational a, b, cp, k;
} Quad;

static char quad_family(const Mono* M, const QFn* B, Quad* Q) {
    Rational t, mthird = rat_from_si(-1, 3), bc, x;
    rat_init(&t); rat_init(&bc); rat_init(&x);
    const Polynomial *P = B->num, *D = M->R.den;
    char fam = 0;
    bool ok = rat_eq(&M->p, &mthird) && polynomial_degree(B->den) == 0 && polynomial_degree(P) == 2 && polynomial_degree(D) == 2 &&
              polynomial_degree(M->R.num) == 0;
    if (ok) {
        poly_coeff(&Q->a, P, 0); poly_coeff(&Q->b, P, 2); poly_coeff(&Q->k, M->R.num, 0); poly_coeff(&Q->cp, D, 0);
        poly_coeff(&t, P, 1); poly_coeff(&x, D, 1);
        ok = rat_is_zero(&t) && rat_is_zero(&x) && !rat_is_zero(&Q->b) && !rat_is_negative(&Q->a) && !rat_is_zero(&Q->a);
    }
    if (ok) {
        rat_mul(&bc, &Q->b, &Q->cp);                           // b·c' against 9a and -3a
        Rational nine = rat_from_int(9), m3 = rat_from_int(-3);
        rat_mul(&t, &Q->a, &nine);
        if (rat_eq(&bc, &t)) fam = 'A';
        rat_mul(&t, &Q->a, &m3);
        if (rat_eq(&bc, &t)) fam = 'B';
        rat_clear(&nine); rat_clear(&m3);
    }
    rat_clear(&t); rat_clear(&mthird); rat_clear(&bc); rat_clear(&x);
    return fam;
}

// f = k/((x² + c')·(a + b·x²)^(1/3)) in families A or B: the closed form, checked; NULL otherwise
static Expr* cube_even_quadratic(const Expr* f, const QFn* B) {
    Mono M;
    if (!mono_split(f, B, &M)) return NULL;
    Quad Q;
    rat_init(&Q.a); rat_init(&Q.b); rat_init(&Q.cp); rat_init(&Q.k);
    char fam = quad_family(&M, B, &Q);
    Expr* F = NULL;
    if (fam) {
        Rational ba, cr;
        rat_init(&ba); rat_init(&cr);
        rat_div(&ba, &Q.b, &Q.a);
        bool plus = !rat_is_negative(&ba), cube = exact_root(&Q.a, 3, &cr);
        rat_abs(&ba, &ba);
        Rational third = rat_from_si(1, 3);
        Expr* a3 = cube ? create_const_rat(&cr) : create_pow(create_const_rat(&Q.a), create_const_rat(&third));
        Expr* y = create_pow(qfn_expr(B), create_const_rat(&third));
        Rational icr;
        rat_init(&icr);
        if (cube) { Rational one = rat_one_val(); rat_div(&icr, &one, &cr); rat_clear(&one); }
        Expr* Y = cube ? (rat_is_one(&icr) ? y : create_mul(create_const_rat(&icr), y)) : create_div(y, expr_copy(a3));
        Closed C = { sqrt_coef(&ba), Y, a3 };
        Coef iq = coef_inv(&C.q), kb = { rat_zero_val(), 1, 0, !cube };   // K = ±k·b/(a·a^(1/3)·q)
        rat_mul(&kb.r, &Q.k, &Q.b);
        rat_div(&kb.r, &kb.r, &Q.a);
        if (cube) rat_div(&kb.r, &kb.r, &cr);
        if (fam == 'B') rat_neg(&kb.r, &kb.r);
        Coef K = coef_mul(&kb, &iq);
        F = fam == 'A' ? canon_a(&C, &K, plus) : canon_b(&C, &K, plus);
        coef_free(&C.q); coef_free(&iq); coef_free(&kb); coef_free(&K);
        free_expr(Y); free_expr(a3);
        rat_clear(&ba); rat_clear(&cr); rat_clear(&third); rat_clear(&icr);
        const char* why = NULL;
        if (!verified(F, f, &why)) { free_expr(F); F = NULL; }
    }
    rat_clear(&Q.a); rat_clear(&Q.b); rat_clear(&Q.cp); rat_clear(&Q.k);
    mono_free(&M);
    return F;
}

static RischResult by_closed_form(const Expr* f, const QFn* B) {
    Expr* F = cube_even_quadratic(f, B);
    return F ? (RischResult){ RISCH_OK, F, NULL } : (RischResult){ RISCH_UNSUPPORTED, NULL, NULL };
}

// ∫ f when its radicals have one base: substitution, else a shift, else u = base
static RischResult single_base(const Expr* f) {
    Radicals R = { .N = 1 };
    if (!scan(f, &R)) { if (R.have) qfn_free(&R.B); return (RischResult){ RISCH_UNSUPPORTED, NULL, R.why }; }
    if (!R.have) return (RischResult){ RISCH_UNSUPPORTED, NULL, "no fractional power" };
    RischResult r = by_substitution(f), t;                    // the first reason is kept
    if (r.status == RISCH_UNSUPPORTED && ((t = by_shift(f, &R.B)).status != RISCH_UNSUPPORTED || (!r.reason && t.reason))) r = t;
    if (r.status == RISCH_UNSUPPORTED && ((t = by_inner(f, &R.B)).status != RISCH_UNSUPPORTED || (!r.reason && t.reason))) r = t;
    if (r.status == RISCH_UNSUPPORTED && (t = by_pullback(f, &R.B)).status != RISCH_UNSUPPORTED) { free_expr(r.result); r = t; }
    if (r.status == RISCH_UNSUPPORTED && (t = by_closed_form(f, &R.B)).status != RISCH_UNSUPPORTED) { free_expr(r.result); r = t; }
    qfn_free(&R.B);
    return r;
}

// --- several bases in one product: R·Π B_i^(p_i) = R·(Π B_i^(N·p_i))^(1/N) where f is real ---

typedef struct {
    QFn R, B[MAX_BASES];
    Rational p[MAX_BASES];
    int n;
} Product;

static void product_free(Product* P) {
    qfn_free(&P->R);
    for (int i = 0; i < P->n; i++) { qfn_free(&P->B[i]); rat_clear(&P->p[i]); }
}

static bool product_of(const Expr* e, Product* P, long sign);

// adds r to the power of the radical's base
static bool product_radical(const Expr* e, const Rational* r, Product* P) {
    QFn b;
    if (!as_qfn(radical_base(e), &b)) return false;
    int i = 0;
    while (i < P->n && !qfn_same(&b, &P->B[i])) i++;
    if (i == MAX_BASES) { qfn_free(&b); return false; }
    if (i == P->n) { P->B[P->n] = b; rat_init(&P->p[P->n++]); } else qfn_free(&b);
    rat_add(&P->p[i], &P->p[i], r);
    return true;
}

static bool product_of(const Expr* e, Product* P, long sign) {
    Rational r;
    rat_init(&r);
    QFn q;
    bool ok = true;
    if (radical_exponent(e, &r)) { Rational t = rat_from_int(sign); rat_mul(&r, &r, &t); rat_clear(&t); ok = product_radical(e, &r, P); }
    else if (as_qfn(e, &q)) {
        ok = !qfn_is_zero(&q);
        if (ok) { QFn t = qfn_ipow(&q, sign), u = qfn_mul(&P->R, &t); qfn_free(&t); qfn_free(&P->R); P->R = u; }
        qfn_free(&q);
    }
    else if (e->type == EXPR_NEG) {                            // (-g)^sign = (-1)^sign·g^sign
        ok = product_of(e->operand, P, sign);
        if (ok && sign % 2) { QFn m = qfn_const(-1, 1), u = qfn_mul(&P->R, &m); qfn_free(&m); qfn_free(&P->R); P->R = u; }
    }
    else if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV))
        ok = product_of(e->binop.left, P, sign) && product_of(e->binop.right, P, e->binop.op == OP_MUL ? sign : -sign);
    else if (e->type == EXPR_BINOP && e->binop.op == OP_POW && sqf_constant_of(e->binop.right, &r) && rat_integral(&r) &&
             mpz_fits_slong_p(mpq_numref(r.val)) && labs(mpz_get_si(mpq_numref(r.val))) <= 64)
        ok = product_of(e->binop.left, P, sign * mpz_get_si(mpq_numref(r.val)));
    else ok = false;
    rat_clear(&r);
    return ok;
}

// R·(Π B_i^(N·p_i))^(1/N) as an expression; NULL when the root order is too high
static Expr* combined(const Product* P) {
    long N = 1;
    for (int i = 0; i < P->n; i++) { long q = mpz_get_si(mpq_denref(P->p[i].val)); N = N / gcd_long(N, q) * q; }
    if (N > MAX_N) return NULL;
    QFn B = qfn_const(1, 1);
    for (int i = 0; i < P->n; i++) {
        long k = mpz_get_si(mpq_numref(P->p[i].val)) * (N / mpz_get_si(mpq_denref(P->p[i].val)));
        QFn t = qfn_ipow(&P->B[i], k), u = qfn_mul(&B, &t);
        qfn_free(&t); qfn_free(&B);
        B = u;
    }
    bool flip = polynomial_degree(B.num) == 0;                // 1/P: P^(-1/N)
    if (flip) { QFn t = qfn_inv(&B); qfn_free(&B); B = t; }
    Rational ex = rat_from_si(flip ? -1 : 1, N);
    Expr* g = create_mul(qfn_expr(&P->R), create_pow(qfn_expr(&B), create_const_rat(&ex)));
    rat_clear(&ex); qfn_free(&B);
    return g;
}

static bool numerator_fits(const Rational* r) { return mpz_fits_slong_p(mpq_numref(r->val)) && mpz_fits_slong_p(mpq_denref(r->val)); }

// ∫ f for a product of radicals of several bases, through one combined radical, checked against f
static RischResult by_combining(const Expr* f) {
    Product P = { .R = qfn_const(1, 1) };
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    bool ok = product_of(f, &P, 1) && P.n >= 2;
    for (int i = 0; ok && i < P.n; i++) ok = numerator_fits(&P.p[i]) && mpz_cmp_ui(mpq_denref(P.p[i].val), MAX_N) <= 0;
    Expr* g = ok ? combined(&P) : NULL;
    product_free(&P);
    if (!g) return r;
    r = single_base(g);
    free_expr(g);
    if (r.status == RISCH_NONELEMENTARY) { free_expr(r.result); r.result = expr_copy(f); }   // R·B^(1/N) = f where f is real
    const char* why = NULL;
    if (r.status == RISCH_OK && !verified(r.result, f, &why)) { free_expr(r.result); r = (RischResult){ RISCH_UNSUPPORTED, NULL, why }; }
    return r;
}

// --- roots of a Möbius V = (α·x + β)/(γ·x + δ) inside other radicals: t = V^(1/M), x = X(t) rational ---

typedef struct Inner {
    QFn V;
    long M;
    bool found, other;    // a root of V; a radical of another base
    Polynomial* Q;        // conic: sqrt(Q), deg Q = 2, with x = X(t), sqrt(Q) = Y(t), t = Ta + Tb·sqrt(Q)
    ConicParam P;
    const QFn* X;         // x = X(t)
    Expr* (*back)(const Polynomial*, const Polynomial*, const void*);   // num(t)/den(t) in x
    Expr* (*shorten)(const Expr* Ft, const struct Inner* S, const Expr* f);   // a shorter answer in x, or NULL
} Inner;

// q is a Möbius function of x: numerator and denominator of degree <= 1, not a constant
static bool is_mobius(const QFn* q) {
    int n = polynomial_degree(q->num), d = polynomial_degree(q->den);
    return n <= 1 && d <= 1 && (n == 1 || d == 1);
}

// the Möbius base of a radical node; false otherwise
static bool mobius_base(const Expr* e, QFn* q) {
    if (!as_qfn(radical_base(e), q)) return false;
    if (is_mobius(q)) return true;
    qfn_free(q);
    return false;
}

// the radicals of e: roots of one Möbius V (their lcm M), and whether there are others
static bool scan_inner(const Expr* e, Inner* S) {
    Rational r;
    rat_init(&r);
    bool rad = radical_exponent(e, &r), ok = true;
    QFn q;
    if (rad && mobius_base(e, &q)) {
        if (S->found && !qfn_same(&q, &S->V)) ok = false;
        long den = mpz_get_si(mpq_denref(r.val));
        if (!S->found) { S->V = q; S->found = true; } else qfn_free(&q);
        S->M = S->M / gcd_long(S->M, den) * den;
        ok = ok && S->M <= MAX_N;
    } else if (rad) { S->other = true; ok = scan_inner(radical_base(e), S); }
    rat_clear(&r);
    if (rad) return ok;
    switch (e->type) {
        case EXPR_NEG: return scan_inner(e->operand, S);
        case EXPR_BINOP: return scan_inner(e->binop.left, S) && scan_inner(e->binop.right, S);
        case EXPR_CONST: case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: case EXPR_TRIG: return true;
        default: return false;
    }
}

static Expr* binop_of(BinOp op, Expr* l, Expr* r) {
    switch (op) {
        case OP_ADD: return create_add(l, r);
        case OP_SUB: return create_sub(l, r);
        case OP_MUL: return create_mul(l, r);
        case OP_DIV: return create_div(l, r);
        default: return create_pow(l, r);
    }
}

// sqrt(Q)^k exactly: Q^(k/2) with base Q
static bool conic_radical(const Expr* e, const Rational* r, const Inner* S) {
    Expr* c = S->Q && mpz_cmp_ui(mpq_denref(r->val), 2) == 0 ? canonicalize((Expr*)radical_base(e)) : NULL;
    bool own = c && c->type == EXPR_POLY && sqf_same_poly(c->poly, S->Q);
    free_expr(c);
    return own;
}

// the image in t of a radical the change owns: V^(p/q) = t^(M·p/q), or Q^(k/2) = Y(t)^k; NULL otherwise
static Expr* own_image(const Expr* e, const Rational* r, const Inner* S) {
    long k = mpz_get_si(mpq_numref(r->val));
    QFn q, t;
    if (S->Q) {
        if (!conic_radical(e, r, S)) return NULL;
        t = qfn_ipow(&S->P.Y, k);
    } else {
        if (!mobius_base(e, &q)) return NULL;
        qfn_free(&q);
        t = x_pow(k * (S->M / mpz_get_si(mpq_denref(r->val))));
    }
    Expr* out = qfn_expr(&t);
    qfn_free(&t);
    return out;
}

// e in t: roots V^(p/q) as t^(M·p/q), x elsewhere as X(t)
static Expr* in_t(const Expr* e, const Inner* S, const Expr* X) {
    Rational r;
    rat_init(&r);
    if (radical_exponent(e, &r)) {
        Expr* out = own_image(e, &r, S);
        if (!out) out = create_pow(in_t(radical_base(e), S, X), create_const_rat(&r));
        rat_clear(&r);
        return out;
    }
    rat_clear(&r);
    switch (e->type) {
        case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: return expr_subst_x(e, X);
        case EXPR_NEG: return create_neg(in_t(e->operand, S, X));
        case EXPR_BINOP: return binop_of(e->binop.op, in_t(e->binop.left, S, X), in_t(e->binop.right, S, X));
        default: return expr_copy(e);
    }
}

// p(t) at t = V^(1/M) as Σ_r A_r(x)·t^r, A_r = Σ_{i ≡ r} c_i·V^((i - r)/M), into A[0 .. M-1]
static void root_components(const Polynomial* p, const Inner* S, QFn* A) {
    for (long r = 0; r < S->M; r++) A[r] = qfn_zero();
    for (const Term* t = p->head; t; t = t->next) {
        long r = t->exponent % S->M;
        QFn v = qfn_ipow(&S->V, t->exponent / S->M), c = qfn_rat(&t->coeff), cv = qfn_mul(&c, &v), a = qfn_add(&A[r], &cv, 1);
        qfn_free(&v); qfn_free(&c); qfn_free(&cv); qfn_free(&A[r]);
        A[r] = a;
    }
}

// Σ_r A_r·V^(r/M) as an expression; frees the A_r
static Expr* root_assemble(QFn* A, const Inner* S) {
    Expr* sum = NULL;
    for (long r = 0; r < S->M; r++) {
        if (!qfn_is_zero(&A[r]) && r == 0) sum = expr_append_sum(sum, qfn_expr(&A[0]));
        else if (!qfn_is_zero(&A[r])) {
            long g = gcd_long(r, S->M);
            Rational ex = rat_from_si(r / g, S->M / g);
            Expr* root = S->M / g == 2 ? create_sqrt(base_expr(&S->V)) : create_pow(base_expr(&S->V), create_const_rat(&ex));
            rat_clear(&ex);
            sum = expr_append_sum(sum, coefficient_times(&A[r], root));
        }
        qfn_free(&A[r]);
    }
    return sum ? sum : create_const(0);
}

// num(t)/den(t) at t = V^(1/M); one quotient per power when den(t) is rational in x
static Expr* frac_at_root(const Polynomial* num, const Polynomial* den, const void* sv) {
    const Inner* S = sv;
    QFn A[MAX_N], D[MAX_N];
    root_components(num, S, A);
    if (!den) return root_assemble(A, S);
    root_components(den, S, D);
    bool rational = true;
    for (long r = 1; r < S->M; r++) rational = rational && qfn_is_zero(&D[r]);
    if (!rational) return create_div(root_assemble(A, S), root_assemble(D, S));
    QFn inv = qfn_inv(&D[0]);
    for (long r = 0; r < S->M; r++) { QFn q = qfn_mul(&A[r], &inv); qfn_free(&A[r]); A[r] = q; qfn_free(&D[r]); }
    qfn_free(&inv);
    return root_assemble(A, S);
}

// e with each division a / p by a rational function p written as (1/p)·a, so that 1/p maps back as one
// fraction (a / (t² - 1) at t² = 1 + 1/x is x·a, not a / (1/x))
static Expr* divisions_as_products(const Expr* e) {
    QFn q;
    if (e->type == EXPR_NEG) return create_neg(divisions_as_products(e->operand));
    if (e->type != EXPR_BINOP || e->binop.op == OP_POW) return expr_copy(e);
    Expr* l = divisions_as_products(e->binop.left);
    if (e->binop.op == OP_DIV && as_qfn(e->binop.right, &q) && !qfn_is_zero(&q)) {
        Expr* inv = create_rational_fn(poly_copy(q.den), poly_copy(q.num));
        qfn_free(&q);
        if (l->type != EXPR_NEG) return create_mul(inv, l);
        Expr* m = create_neg(create_mul(inv, expr_copy(l->operand)));   // -(1/p)·a, not (1/p)·-a
        free_expr(l);
        return m;
    }
    return binop_of(e->binop.op, l, divisions_as_products(e->binop.right));
}

// x = X(t) = (δ·t^M - β)/(α - γ·t^M) for V = (α·x + β)/(γ·x + δ)
static QFn x_of_t(const Inner* S) {
    Rational al, be, ga, de, t;
    rat_init(&al); rat_init(&be); rat_init(&ga); rat_init(&de); rat_init(&t);
    poly_coeff(&al, S->V.num, 1); poly_coeff(&be, S->V.num, 0); poly_coeff(&ga, S->V.den, 1); poly_coeff(&de, S->V.den, 0);
    Polynomial *n = create_polynomial(), *d = create_polynomial();
    add_term(n, &de, (int)S->M); rat_neg(&t, &be); add_term(n, &t, 0);
    rat_neg(&t, &ga); add_term(d, &t, (int)S->M); add_term(d, &al, 0);
    rat_clear(&al); rat_clear(&be); rat_clear(&ga); rat_clear(&de); rat_clear(&t);
    return qfn_from(n, d);
}

static double qfn_at(const QFn* q, double x) { return poly_evaluate(q->num, x) / poly_evaluate(q->den, x); }

// t as one tidy expression (x + sqrt(x^2 + 1), not x + 1 * sqrt(x^2 + 1))
static Expr* canonicalize_sqrt_sum(const Expr* T) {
    const char* why = NULL;
    Expr* c = simplify_sqrt(T, &why);
    return c ? c : expr_copy(T);
}

// num(t)/den(t) at t = Ta + Tb·sqrt(Q), t kept whole: expanded into a + b·sqrt(Q) the answer would cancel badly
// (x + sqrt(x^2 + 1) and its powers against sqrt(x^2 + 1) - x for large x)
static Expr* frac_at_conic(const Polynomial* num, const Polynomial* den, const void* sv) {
    const Inner* S = sv;
    Expr* T = create_add(qfn_expr(&S->P.Ta), create_mul(qfn_expr(&S->P.Tb), create_sqrt(create_poly_expr(poly_copy(S->Q)))));
    Expr* tidy = canonicalize_sqrt_sum(T);
    Expr* n = expr_subst_x(&(Expr){ .type = EXPR_POLY, .poly = (Polynomial*)num }, tidy);
    Expr* e = den ? create_div(n, expr_subst_x(&(Expr){ .type = EXPR_POLY, .poly = (Polynomial*)den }, tidy)) : n;
    free_expr(T); free_expr(tidy);
    return e;
}

// F (in t) put back fraction by fraction
static Expr* back_whole(const Expr* F, const Inner* S) {
    Expr* G = divisions_as_products(F);
    Expr* out = expr_map_fractions(G, S->back, S);
    free_expr(G);
    return out;
}

// ∫ f under x = X(t): the integral in t (one nesting level less) goes to the root integrators and is put back,
// shortened when S->shorten finds a form that checks; checked at f's points and at X(t_i) for the points t_i of
// the integrand in t (narrow domains such as sqrt(1 - sqrt(x) - x))
static RischResult through_inner(const Expr* f, const Inner* S) {
    QFn dX = qfn_derivative(S->X);
    Expr* Xe = qfn_expr(S->X);
    Expr* g = create_mul(in_t(f, S, Xe), qfn_expr(&dX));
    RischResult r = integrate_sqrt(g);
    if (r.status == RISCH_NONELEMENTARY) { free_expr(r.result); r.result = expr_copy(f); }
    if (r.status == RISCH_OK) {
        Points T = sample_points(g), P = { .n = 0 };
        for (int i = 0; i < T.n; i++) add_point(&P, qfn_at(S->X, T.x[i]));
        const char* why = NULL;
        Expr* F = S->shorten ? S->shorten(r.result, S, f) : NULL;
        if (F && !verified_with(F, f, &P, &why)) { free_expr(F); F = NULL; }
        if (!F) {
            F = back_whole(r.result, S);
            if (!verified_with(F, f, &P, &why)) { free_expr(F); F = NULL; }
        }
        free_expr(r.result);
        r = F ? (RischResult){ RISCH_OK, F, NULL } : (RischResult){ RISCH_UNSUPPORTED, NULL, why };
    }
    free_expr(g); free_expr(Xe);
    qfn_free(&dX);
    return r;
}

// ∫ f with roots of a Möbius V inside other radicals, in t = V^(1/M)
static RischResult by_inner_root(const Expr* f) {
    Inner S = { .M = 1 };
    if (!scan_inner(f, &S) || !S.found || !S.other) {
        if (S.found) qfn_free(&S.V);
        return (RischResult){ RISCH_UNSUPPORTED, NULL, NULL };
    }
    QFn X = x_of_t(&S);
    S.X = &X;
    S.back = frac_at_root;
    RischResult r = through_inner(f, &S);
    qfn_free(&X); qfn_free(&S.V);
    return r;
}

// the quadratic Q of a square root found inside another radical's base (inside = depth > 0); NULL if none
static Polynomial* inner_quadratic(const Expr* e, int depth) {
    Rational r;
    rat_init(&r);
    bool rad = radical_exponent(e, &r);
    Polynomial* Q = NULL;
    if (rad && depth > 0 && mpz_cmp_ui(mpq_denref(r.val), 2) == 0) {
        Expr* c = canonicalize((Expr*)radical_base(e));
        if (c && c->type == EXPR_POLY && polynomial_degree(c->poly) == 2) Q = poly_copy(c->poly);
        free_expr(c);
    }
    rat_clear(&r);
    if (Q) return Q;
    switch (e->type) {
        case EXPR_NEG: return inner_quadratic(e->operand, depth);
        case EXPR_SQRT: return inner_quadratic(e->fn_arg, depth + 1);
        case EXPR_BINOP:
            if (rad) return inner_quadratic(e->binop.left, depth + 1);
            return (Q = inner_quadratic(e->binop.left, depth)) ? Q : inner_quadratic(e->binop.right, depth);
        default: return NULL;
    }
}

// --- shorter answers over an inner sqrt(Q): the algebraic part in powers of the outer root W = sqrt(ρ) ---

// a + b·sqrt(Q)
typedef struct {
    QFn a, b;
} Pair;

static void pair_free(Pair* p) { qfn_free(&p->a); qfn_free(&p->b); }

// e as a + b·sqrt(Q); false when e is not of that form
static bool pair_of(const Expr* e, const Polynomial* Q, Pair* p) {
    SqrtShape sh;
    const char* why = NULL;
    if (!sqrt_shape(e, &sh, &why)) return false;
    bool ok = !sh.U || sqf_same_poly(sh.U, Q);
    if (ok) *p = (Pair){ qfn_from(poly_copy(sh.num_a), poly_copy(sh.den_a)), sh.U ? qfn_from(poly_copy(sh.num_b), poly_copy(sh.den_b)) : qfn_zero() };
    sqrt_shape_free(&sh);
    return ok;
}

// the one base ρ of the radicals of f that S does not own (all square roots), or NULL
static const Expr* outer_base(const Expr* e, const Inner* S, const Expr* found) {
    Rational r;
    rat_init(&r);
    bool rad = radical_exponent(e, &r);
    bool half = rad && mpz_cmp_ui(mpq_denref(r.val), 2) == 0, own = rad && conic_radical(e, &r, S);
    rat_clear(&r);
    if (own) return found;
    if (rad) {
        if (!half) return NULL;
        if (!found) return radical_base(e);
        char *a = expr_to_string(found), *b = expr_to_string(radical_base(e));
        bool same = strcmp(a, b) == 0;
        free(a); free(b);
        return same ? found : NULL;
    }
    switch (e->type) {
        case EXPR_NEG: return outer_base(e->operand, S, found);
        case EXPR_BINOP: { const Expr* l = outer_base(e->binop.left, S, found); return l ? outer_base(e->binop.right, S, l) : (found ? NULL : outer_base(e->binop.right, S, NULL)); }
        default: return found;
    }
}

// e has ln, atan or a RootSum
static bool transcendental(const Expr* e) {
    switch (e->type) {
        case EXPR_LN: case EXPR_ATAN: case EXPR_ROOTSUM: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return true;
        case EXPR_NEG: return transcendental(e->operand);
        case EXPR_SQRT: return transcendental(e->fn_arg);
        case EXPR_BINOP: return transcendental(e->binop.left) || transcendental(e->binop.right);
        default: return false;
    }
}

// the summands of F: algebraic ones into alg, the others into rest
typedef struct {
    Expr *alg, *rest;
} Split;

static void split_summands(const Expr* F, int sign, Split* P) {
    if (F->type == EXPR_BINOP && (F->binop.op == OP_ADD || F->binop.op == OP_SUB)) {
        split_summands(F->binop.left, sign, P);
        split_summands(F->binop.right, F->binop.op == OP_ADD ? sign : -sign, P);
        return;
    }
    if (F->type == EXPR_NEG) { split_summands(F->operand, -sign, P); return; }
    Expr* c = expr_copy(F);
    if (sign < 0) c = create_neg(c);
    Expr** to = transcendental(F) ? &P->rest : &P->alg;
    *to = expr_append_sum(*to, c);
}

// c·W^k, W = sqrt(ρ), k = ±1 or ±3; NULL for c = 0
static Expr* w_term(const QFn* c, int k, const Expr* rho) {
    if (qfn_is_zero(c)) return NULL;
    Rational h = rat_from_si(abs(k), 2);
    Expr* W = abs(k) == 1 ? create_sqrt(expr_copy(rho)) : create_pow(expr_copy(rho), create_const_rat(&h));
    rat_clear(&h);
    return k > 0 ? coefficient_times(c, W) : create_div(qfn_expr(c), W);
}

// c1·W^k1 + c2·W^k2 as an expression
static Expr* w_window(const QFn* c, const int* k, const Expr* rho) {
    Expr* sum = NULL;
    for (int i = 0; i < 2; i++) { Expr* t = w_term(&c[i], k[i], rho); if (t) sum = expr_append_sum(sum, t); }
    return sum ? sum : create_const(0);
}

// α·W + β·W³ rewritten by W⁴ = 2c·W² + e (α = a - b·c/d, β = b/d, e = d²·Q - c²) in three windows:
// (W, W³), (W⁻¹, W) and (W⁻³, W⁻¹)
typedef struct {
    QFn w[3][2];
} Windows;

static Windows windows_of(const QFn* al, const QFn* be, const QFn* c, const QFn* e) {
    Windows W;
    QFn two = qfn_const(2, 1), c2 = qfn_mul(&two, c), t = qfn_mul(&c2, be), mid = qfn_add(al, &t, 1);   // α + 2c·β
    W.w[0][0] = qfn_copy(al); W.w[0][1] = qfn_copy(be);
    W.w[1][0] = qfn_mul(be, e); W.w[1][1] = qfn_copy(&mid);                                           // W⁻¹, W
    QFn u = qfn_mul(&c2, &mid);
    W.w[2][0] = qfn_mul(e, &mid); W.w[2][1] = qfn_add(&W.w[1][0], &u, 1);                             // W⁻³, W⁻¹
    qfn_free(&two); qfn_free(&c2); qfn_free(&t); qfn_free(&mid); qfn_free(&u);
    return W;
}

// the algebraic part A·W (A = a + b·sqrt(Q)) in the shortest window, ρ = c + d·sqrt(Q), d ≠ 0
static Expr* algebraic_in_w(const Pair* A, const Pair* rho, const Polynomial* Q, const Expr* rho_e) {
    QFn id = qfn_inv(&rho->b), be = qfn_mul(&A->b, &id), bc = qfn_mul(&be, &rho->a), al = qfn_add(&A->a, &bc, -1);
    QFn qq = qfn_poly(Q), d2 = qfn_mul(&rho->b, &rho->b), d2q = qfn_mul(&d2, &qq), cc = qfn_mul(&rho->a, &rho->a), e = qfn_add(&d2q, &cc, -1);
    Windows W = windows_of(&al, &be, &rho->a, &e);
    static const int ks[3][2] = { { 1, 3 }, { -1, 1 }, { -3, -1 } };
    Expr* best = NULL;
    size_t best_len = 0;
    for (int i = 0; i < 3; i++) {
        Expr* x = w_window(W.w[i], ks[i], rho_e);
        char* str = expr_to_string(x);
        size_t len = strlen(str);
        free(str);
        if (!best || len < best_len) { free_expr(best); best = x; best_len = len; } else free_expr(x);
        qfn_free(&W.w[i][0]); qfn_free(&W.w[i][1]);
    }
    qfn_free(&id); qfn_free(&be); qfn_free(&bc); qfn_free(&al);
    qfn_free(&qq); qfn_free(&d2); qfn_free(&d2q); qfn_free(&cc); qfn_free(&e);
    return best;
}

// alg = A0(t) + A1(t)·W in t: *A0 (the part without roots, from sqrt_shape when alg has one root) and
// A1 = (alg - A0)/W rational;
// false otherwise
static bool cofactor_in_t(const Expr* alg, const QFn* Rt, QFn* A0, QFn* At) {
    const char* why = NULL;
    SqrtShape sh;
    if (sqrt_shape(alg, &sh, &why)) { *A0 = qfn_from(poly_copy(sh.num_a), poly_copy(sh.den_a)); sqrt_shape_free(&sh); }
    else *A0 = qfn_zero();                                     // several roots in t: no root-free part found
    Expr* q = create_div(create_sub(expr_copy(alg), qfn_expr(A0)), create_sqrt(qfn_expr(Rt)));
    Expr* c = simplify_sqrt(q, &why);
    free_expr(q);
    bool ok = c && as_qfn(c, At);
    free_expr(c);
    if (!ok) qfn_free(A0);
    return ok;
}

// p(T) for a rational function of t, as a + b·sqrt(Q) written out; NULL when that fails
static Expr* rational_part(const QFn* p, const Inner* S) {
    if (qfn_is_zero(p)) return NULL;
    Expr* PT = S->back(p->num, p->den, S);
    Pair A;
    bool ok = pair_of(PT, S->Q, &A);
    free_expr(PT);
    if (!ok) return create_const(0);
    Expr* e = qfn_is_zero(&A.b) ? qfn_expr(&A.a) : coefficient_times(&A.b, create_sqrt(create_poly_expr(poly_copy(S->Q))));
    if (!qfn_is_zero(&A.b) && !qfn_is_zero(&A.a)) e = create_add(qfn_expr(&A.a), e);
    pair_free(&A);
    return e;
}

// the answer with its algebraic part over the outer root W = sqrt(ρ) of f; NULL when that does not apply
static Expr* shorter_conic(const Expr* Ft, const Inner* S, const Expr* f) {
    const Expr* rho_e = outer_base(f, S, NULL);
    Split P = { NULL, NULL };
    QFn Rt, At, A0;
    Pair A, rho;
    Expr* out = NULL;
    if (!rho_e) return NULL;
    Expr* Xe = qfn_expr(S->X);
    Expr* rt = in_t(rho_e, S, Xe);
    bool ok = as_qfn(rt, &Rt);
    free_expr(rt); free_expr(Xe);
    if (!ok) return NULL;
    split_summands(Ft, 1, &P);
    if (P.alg && cofactor_in_t(P.alg, &Rt, &A0, &At)) {
        Expr* AT = S->back(At.num, At.den, S);
        if (pair_of(AT, S->Q, &A)) {
            if (pair_of(rho_e, S->Q, &rho)) {
                if (!qfn_is_zero(&rho.b)) {
                    out = algebraic_in_w(&A, &rho, S->Q, rho_e);
                    Expr* r0 = rational_part(&A0, S);
                    if (r0) out = expr_append_sum(r0, out);
                    if (P.rest) out = create_add(out, back_whole(P.rest, S));
                }
                pair_free(&rho);
            }
            pair_free(&A);
        }
        free_expr(AT); qfn_free(&At); qfn_free(&A0);
    }
    qfn_free(&Rt); free_expr(P.alg); free_expr(P.rest);
    return out;
}

// ∫ f with sqrt(Q), Q quadratic, inside other radicals: x = X(t), sqrt(Q) = Y(t) from the conic's rational
// parametrization makes it one level less nested
static RischResult by_conic(const Expr* f) {
    Inner S = { .M = 2 };
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    S.Q = inner_quadratic(f, 0);
    if (!S.Q) return r;
    if (conic_param(S.Q, &S.P)) {
        S.X = &S.P.X;
        S.back = frac_at_conic;
        S.shorten = shorter_conic;
        r = through_inner(f, &S);
        conic_param_free(&S.P);
    }
    free_polynomial(S.Q);
    return r;
}

// the first informative outcome: an answer or proof, else the first reason given
static RischResult or_else(RischResult r, RischResult (*next)(const Expr*), const Expr* f) {
    if (r.status != RISCH_UNSUPPORTED) return r;
    RischResult s = next(f);
    if (s.status != RISCH_UNSUPPORTED) return s;
    return r.reason ? r : s;
}

// f = S·B^p also when f is a sum of such terms whose powers of B differ by integers (S summed over B^(p_i - p))
static bool cofactor_form(const Expr* f, const QFn* B, Mono* M) {
    if (mono_split(f, B, M)) return true;
    if (f->type != EXPR_BINOP || (f->binop.op != OP_ADD && f->binop.op != OP_SUB)) return false;
    Mono L, R;
    if (!cofactor_form(f->binop.left, B, &L)) return false;
    if (!cofactor_form(f->binop.right, B, &R)) { mono_free(&L); return false; }
    Rational d;
    rat_init(&d);
    rat_sub(&d, &R.p, &L.p);
    bool ok = rat_integral(&d) && mpz_fits_slong_p(mpq_numref(d.val)) && labs(mpz_get_si(mpq_numref(d.val))) <= 64;
    if (ok) {
        QFn Bd = qfn_ipow(B, mpz_get_si(mpq_numref(d.val))), RB = qfn_mul(&R.R, &Bd);
        *M = (Mono){ qfn_add(&L.R, &RB, f->binop.op == OP_ADD ? 1 : -1), L.p, B };
        rat_init_set(&M->p, &L.p);
        qfn_free(&Bd); qfn_free(&RB);
    }
    rat_clear(&d);
    mono_free(&L); mono_free(&R);
    return ok;
}

// S·B^p as an expression
static Expr* cofactor_expr(const QFn* S, const QFn* B, const Rational* p) {
    return create_mul(qfn_expr(S), create_pow(qfn_expr(B), create_const_rat(p)));
}

// every strategy but the split
static RischResult fracpow_core(const Expr* f) {
    RischResult r = single_base(f);
    r = or_else(r, by_combining, f);
    r = or_else(r, by_inner_root, f);
    return or_else(r, by_conic, f);
}

// the pieces of S: its polynomial part and one sum of partial fractions per irreducible denominator factor
static int split_cofactor(const QFn* S, QFn* piece, int max) {
    PartialFractionDecomp* pf = partial_fractions(S->num, S->den);
    if (!pf) return 0;
    int n = 0;
    if (pf->poly_part && !poly_is_zero(pf->poly_part) && n < max) piece[n++] = qfn_poly(pf->poly_part);
    for (int j = 0; j < pf->num_terms && n < max; j++) {
        const PFTerm* t = &pf->terms[j];
        QFn sum = qfn_zero();
        for (int k = 0; k < t->power; k++) {
            QFn a = qfn_from(poly_copy(t->numerators[k]), poly_pow(t->factor, (unsigned)(k + 1))), b = qfn_add(&sum, &a, 1);
            qfn_free(&a); qfn_free(&sum);
            sum = b;
        }
        piece[n++] = sum;
    }
    free_pf_decomp(pf);
    return n;
}

// q(-x)
static QFn qfn_reflect(const QFn* q) {
    Rational m = rat_from_int(-1);
    Polynomial* mx = create_polynomial();
    add_term(mx, &m, 1);
    rat_clear(&m);
    QFn X = qfn_poly(mx), n = poly_at_qfn(q->num, &X), d = poly_at_qfn(q->den, &X), id = qfn_inv(&d), r = qfn_mul(&n, &id);
    free_polynomial(mx); qfn_free(&X); qfn_free(&n); qfn_free(&d); qfn_free(&id);
    return r;
}

// the even and odd parts of S, when B is even (then each part times B^p is integrated on its own); 0 otherwise
static int even_odd(const QFn* S, const QFn* B, QFn* piece) {
    QFn Bm = qfn_reflect(B);
    bool even = qfn_same(&Bm, B);
    qfn_free(&Bm);
    if (!even) return 0;
    QFn Sm = qfn_reflect(S), half = qfn_const(1, 2), e = qfn_add(S, &Sm, 1), o = qfn_add(S, &Sm, -1);
    piece[0] = qfn_mul(&e, &half); piece[1] = qfn_mul(&o, &half);
    qfn_free(&Sm); qfn_free(&half); qfn_free(&e); qfn_free(&o);
    if (qfn_is_zero(&piece[0]) || qfn_is_zero(&piece[1])) { qfn_free(&piece[0]); qfn_free(&piece[1]); return 0; }
    return 2;
}

// Σ ∫ piece_i·B^p, every piece by the strategies other than the split; NULL when one is not integrated (a
// piece's proof proves nothing about the sum: two non-elementary pieces can add up to an elementary one)
static Expr* sum_of_pieces(const QFn* piece, int n, const Mono* M) {
    Expr* F = NULL;
    for (int i = 0; i < n; i++) {
        Expr* g = cofactor_expr(&piece[i], M->B, &M->p);
        RischResult ri = fracpow_core(g);
        free_expr(g);
        if (ri.status != RISCH_OK) { free_expr(ri.result); free_expr(F); return NULL; }
        F = F ? create_add(F, ri.result) : ri.result;
    }
    return F;
}

// ∫ f = S·B^p split: f written as one product S·B^p when it was a sum, else the even and odd parts of S
// (B even), else the partial fractions of S; checked against f
static RischResult by_split(const Expr* f) {
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    Radicals R = { .N = 1 };
    Mono M;
    if (!scan(f, &R) || !R.have) { if (R.have) qfn_free(&R.B); return r; }
    if (cofactor_form(f, &R.B, &M) && !rat_integral(&M.p)) {
        enum { MAX_PIECES = 8 };
        QFn piece[MAX_PIECES];
        Expr* F = NULL;
        if (f->type == EXPR_BINOP && (f->binop.op == OP_ADD || f->binop.op == OP_SUB)) F = sum_of_pieces(&M.R, 1, &M);
        int n = F ? 0 : even_odd(&M.R, &R.B, piece);
        if (!F && n) F = sum_of_pieces(piece, n, &M);
        for (int i = 0; i < n; i++) qfn_free(&piece[i]);
        n = F ? 0 : split_cofactor(&M.R, piece, MAX_PIECES);
        if (!F && n >= 2) F = sum_of_pieces(piece, n, &M);
        for (int i = 0; i < n; i++) qfn_free(&piece[i]);
        const char* why = NULL;
        if (F && verified(F, f, &why)) r = (RischResult){ RISCH_OK, F, NULL };
        else free_expr(F);
        mono_free(&M);
    }
    qfn_free(&R.B);
    return r;
}

// --- powers of monomials: (c·x^m)^(p/q) ---

// (c·x^m)^(p/q) as c^(p/q)·x^(m·p/q) where that is exact wherever the power is real: m odd (real for x > 0
// only, unless m·p/q is an integer), or m even with m·p/q an even integer (|x|^(m·p/q) = x^(m·p/q)); NULL otherwise
static Expr* power_of_monomial(const Expr* e) {
    Rational r, c, k;
    rat_init(&r); rat_init(&c); rat_init(&k);
    Expr* out = NULL;
    Expr* b = radical_exponent(e, &r) && e->type == EXPR_BINOP ? canonicalize(e->binop.left) : NULL;
    const Term* t = b && b->type == EXPR_POLY ? b->poly->head : NULL;
    bool bare = t && t->exponent == 1 && rat_is_one(&t->coeff);               // x^(p/q) itself: nothing to fold
    bool mono = t && !bare && !t->next && t->exponent > 0 && !rat_is_negative(&t->coeff) && mpz_fits_ulong_p(mpq_denref(r.val));
    if (mono && exact_root(&t->coeff, mpz_get_ui(mpq_denref(r.val)), &c)) {
        rat_set_si(&k, t->exponent, 1);
        rat_mul(&k, &k, &r);                                     // the power of x: m·p/q
        bool whole = rat_integral(&k), even = whole && mpz_even_p(mpq_numref(k.val));
        if (t->exponent % 2 ? true : even) {
            Rational p = rat_from_si(1, 1);
            mpq_set_z(p.val, mpq_numref(r.val));
            Expr* cp = create_pow(create_const_rat(&c), create_const_rat(&p));   // (c^(1/q))^p, an exact constant
            out = create_mul(cp, create_pow(create_var("x"), create_const_rat(&k)));
            rat_clear(&p);
        }
    }
    if (b) free_expr(b);
    rat_clear(&r); rat_clear(&c); rat_clear(&k);
    return out;
}

// f with every power of a monomial rewritten by power_of_monomial; *changed when any was
static Expr* fold_monomials(const Expr* f, bool* changed) {
    Expr* m = power_of_monomial(f);
    if (m) { *changed = true; return m; }
    switch (f->type) {
        case EXPR_NEG: return create_neg(fold_monomials(f->operand, changed));
        case EXPR_BINOP: {
            Expr *l = fold_monomials(f->binop.left, changed), *r = fold_monomials(f->binop.right, changed);
            Expr* (*make[])(Expr*, Expr*) = { [OP_ADD] = create_add, [OP_SUB] = create_sub, [OP_MUL] = create_mul,
                                               [OP_DIV] = create_div, [OP_POW] = create_pow };
            return make[f->binop.op](l, r);
        }
        default: return expr_copy(f);                             // powers inside ln, exp, sqrt, ...: left alone
    }
}

// g (f with its monomial powers folded) integrated: by the root paths while a root is left, else as a
// rational function; the answer checked against f itself, so only where f is real
static RischResult through_monomials(const Expr* f, const Expr* g) {
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    if (expr_has_sqrt(g)) r = integrate_sqrt(g);
    else if ((r.result = integrate((Expr*)g, "x"))) r.status = RISCH_OK;
    else r.reason = "a power of x^m was folded, but the rest is not a rational function";
    if (r.status == RISCH_NONELEMENTARY) { free_expr(r.result); return (RischResult){ RISCH_UNSUPPORTED, NULL, "a power of x^m led to a proof only for x > 0" }; }
    if (r.status == RISCH_OK && !verified(r.result, f, &r.reason)) { free_expr(r.result); r.result = NULL; r.status = RISCH_UNSUPPORTED; }
    return r;
}

RischResult integrate_fracpow(const Expr* f) {
    bool changed = false;
    Expr* g = fold_monomials(f, &changed);
    if (changed) { RischResult m = through_monomials(f, g); free_expr(g); return m; }
    free_expr(g);
    RischResult r = fracpow_core(f);
    if (r.status == RISCH_UNSUPPORTED) { RischResult s = by_split(f); if (s.status == RISCH_OK) { r = s; } }
    if (r.status == RISCH_UNSUPPORTED && (!r.reason || strstr(r.reason, "different bases") || strstr(r.reason, "other than a rational")))
        r.reason = r.reason ? r.reason : "fractional powers are supported when the integrand is rational in x^k and one root of a "
                                         "product of two linear powers in x^k (times a power of x), or c·x^m·(a + b·x^n)^p, after a "
                                         "shift or u = base";
    return r;
}

