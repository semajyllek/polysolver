// Polynomials over Q in several letters (x and the parameters): sorted sparse terms, exact arithmetic, exact
// division, and the gcd by primitive pseudo-remainder sequences, recursive over the letters (x first, then a, b, ...).
// In these comments v is the main letter of a step, cont_v the gcd of the coefficients of the powers of v, pp_v the
// primitive part a/cont_v(a), and prem_v the pseudo-remainder in v.
#include "mpoly.h"
#include <stdlib.h>
#include <string.h>

// the letters in lex order: x first, then the alphabet
static const char ORDER[] = "xabcdfghjklmnopqrstuvwyz";
#define ORDER_LEN ((int)sizeof ORDER - 1)

bool mv_is_letter(char letter) { return letter >= 'a' && letter <= 'z' && letter != 'e' && letter != 'i'; }

static int slot(char letter) { return letter - 'a'; }

// lex comparison: > 0 when s is the larger monomial
static int mono_cmp(const MTerm* s, const MTerm* t) {
    for (int i = 0; i < ORDER_LEN; i++) {
        int k = slot(ORDER[i]);
        if (s->e[k] != t->e[k]) return s->e[k] > t->e[k] ? 1 : -1;
    }
    return 0;
}

static int term_order(const void* a, const void* b) { return mono_cmp((const MTerm*)b, (const MTerm*)a); }

// a term c·(monomial of like), c copied
static MTerm term_like(const MTerm* like, const Rational* c) {
    MTerm t;
    memcpy(t.e, like->e, sizeof t.e);
    rat_init_set(&t.c, c);
    return t;
}

// n terms sorted, equal monomials merged and zeros dropped, in place (the array is taken)
static MPoly normalized(MTerm* t, int n) {
    qsort(t, (size_t)n, sizeof(MTerm), term_order);
    int m = 0;
    for (int i = 0; i < n; i++) {
        if (m > 0 && mono_cmp(&t[m - 1], &t[i]) == 0) { rat_add(&t[m - 1].c, &t[m - 1].c, &t[i].c); rat_clear(&t[i].c); }
        else t[m++] = t[i];
    }
    int k = 0;
    for (int i = 0; i < m; i++) {
        if (rat_is_zero(&t[i].c)) rat_clear(&t[i].c);
        else t[k++] = t[i];
    }
    if (k == 0) { free(t); return mv_zero(); }
    return (MPoly){ t, k };
}

static MTerm* terms(int n) { return malloc((size_t)(n > 0 ? n : 1) * sizeof(MTerm)); }

MPoly mv_zero(void) { return (MPoly){ NULL, 0 }; }

MPoly mv_const(const Rational* c) {
    if (rat_is_zero(c)) return mv_zero();
    MTerm* t = terms(1);
    memset(t[0].e, 0, sizeof t[0].e);
    rat_init_set(&t[0].c, c);
    return (MPoly){ t, 1 };
}

MPoly mv_const_si(long c) {
    Rational r = rat_from_int(c);
    MPoly p = mv_const(&r);
    rat_clear(&r);
    return p;
}

MPoly mv_var(char letter) {
    MPoly p = mv_const_si(1);
    p.t[0].e[slot(letter)] = 1;
    return p;
}

MPoly mv_copy(const MPoly* a) {
    MTerm* t = terms(a->n);
    if (a->n == 0) { free(t); return mv_zero(); }
    for (int i = 0; i < a->n; i++) t[i] = term_like(&a->t[i], &a->t[i].c);
    return (MPoly){ t, a->n };
}

void mv_free(MPoly* a) {
    for (int i = 0; i < a->n; i++) rat_clear(&a->t[i].c);
    free(a->t);
    *a = mv_zero();
}

bool mv_is_zero(const MPoly* a) { return a->n == 0; }

static bool term_is_const(const MTerm* t) {
    for (int k = 0; k < MP_VARS; k++) if (t->e[k]) return false;
    return true;
}

bool mv_is_const(const MPoly* a) { return a->n == 0 || (a->n == 1 && term_is_const(&a->t[0])); }

bool mv_has_params(const MPoly* a) {
    for (int i = 0; i < a->n; i++)
        for (int k = 0; k < MP_VARS; k++) if (k != slot('x') && a->t[i].e[k]) return true;
    return false;
}

bool mv_eq(const MPoly* a, const MPoly* b) {
    if (a->n != b->n) return false;
    for (int i = 0; i < a->n; i++)
        if (mono_cmp(&a->t[i], &b->t[i]) != 0 || !rat_eq(&a->t[i].c, &b->t[i].c)) return false;
    return true;
}

int mv_degree(const MPoly* a, char letter) {
    int d = -1;
    for (int i = 0; i < a->n; i++) if (a->t[i].e[slot(letter)] > d) d = a->t[i].e[slot(letter)];
    return d;
}

// --- arithmetic ---

MPoly mv_add(const MPoly* a, const MPoly* b, int sign) {
    MTerm* t = terms(a->n + b->n);
    for (int i = 0; i < a->n; i++) t[i] = term_like(&a->t[i], &a->t[i].c);
    for (int j = 0; j < b->n; j++) {
        t[a->n + j] = term_like(&b->t[j], &b->t[j].c);
        if (sign < 0) rat_neg(&t[a->n + j].c, &t[a->n + j].c);
    }
    return normalized(t, a->n + b->n);
}

// s·t, exponents added
static MTerm term_product(const MTerm* s, const MTerm* t) {
    MTerm r;
    for (int k = 0; k < MP_VARS; k++) r.e[k] = s->e[k] + t->e[k];
    rat_init(&r.c);
    rat_mul(&r.c, &s->c, &t->c);
    return r;
}

MPoly mv_mul(const MPoly* a, const MPoly* b) {
    MTerm* t = terms(a->n * b->n);
    for (int i = 0; i < a->n; i++)
        for (int j = 0; j < b->n; j++) t[i * b->n + j] = term_product(&a->t[i], &b->t[j]);
    return normalized(t, a->n * b->n);
}

MPoly mv_scale(const MPoly* a, const Rational* c) {
    MPoly k = mv_const(c), r = mv_mul(a, &k);
    mv_free(&k);
    return r;
}

MPoly mv_pow(const MPoly* a, unsigned k) {
    MPoly r = mv_const_si(1), base = mv_copy(a);
    for (; k; k >>= 1) {                                // binary powering
        if (k & 1) { MPoly s = mv_mul(&r, &base); mv_free(&r); r = s; }
        if (k > 1) { MPoly s = mv_mul(&base, &base); mv_free(&base); base = s; }
    }
    mv_free(&base);
    return r;
}

MPoly mv_derivative(const MPoly* a, char letter) {
    MTerm* t = terms(a->n);
    int n = 0, k = slot(letter);
    for (int i = 0; i < a->n; i++) {
        if (a->t[i].e[k] == 0) continue;
        Rational power = rat_from_int(a->t[i].e[k]);
        t[n] = term_like(&a->t[i], &a->t[i].c);
        rat_mul(&t[n].c, &t[n].c, &power);
        t[n++].e[k]--;
        rat_clear(&power);
    }
    return normalized(t, n);
}

// s/t when every exponent of t is at most that of s
static bool term_quotient(const MTerm* s, const MTerm* t, MTerm* q) {
    for (int k = 0; k < MP_VARS; k++) {
        if (s->e[k] < t->e[k]) return false;
        q->e[k] = s->e[k] - t->e[k];
    }
    rat_init(&q->c);
    rat_div(&q->c, &s->c, &t->c);
    return true;
}

bool mv_divexact(const MPoly* a, const MPoly* b, MPoly* quotient) {
    MPoly rest = mv_copy(a), q = mv_zero();
    bool ok = !mv_is_zero(b);
    while (ok && !mv_is_zero(&rest)) {                 // clear the leading term of the rest with b's
        MTerm step;
        ok = term_quotient(&rest.t[0], &b->t[0], &step);
        if (!ok) break;
        MPoly s = { terms(1), 1 };
        s.t[0] = step;
        MPoly sb = mv_mul(&s, b), r2 = mv_add(&rest, &sb, -1), q2 = mv_add(&q, &s, 1);
        mv_free(&s); mv_free(&sb); mv_free(&rest); mv_free(&q);
        rest = r2; q = q2;
    }
    mv_free(&rest);
    if (ok) *quotient = q;
    else mv_free(&q);
    return ok;
}

// --- normal form and gcd ---

MPoly mv_primitive(const MPoly* a, Rational* unit) {
    mpz_t num, den;
    mpz_init(num); mpz_init_set_ui(den, 1);
    for (int i = 0; i < a->n; i++) {                   // gcd of the numerators, lcm of the denominators
        mpz_gcd(num, num, mpq_numref(a->t[i].c.val));
        mpz_lcm(den, den, mpq_denref(a->t[i].c.val));
    }
    if (a->n == 0) mpz_set_ui(num, 1);
    mpq_set_num(unit->val, num); mpq_set_den(unit->val, den);
    mpq_canonicalize(unit->val);
    if (a->n && rat_is_negative(&a->t[0].c)) rat_neg(unit, unit);
    Rational inverse;
    rat_init(&inverse);
    mpq_inv(inverse.val, unit->val);
    MPoly p = mv_scale(a, &inverse);
    rat_clear(&inverse);
    mpz_clear(num); mpz_clear(den);
    return p;
}

// the first letter in ORDER that occurs in a or b, 0 when both are constants
static char main_letter(const MPoly* a, const MPoly* b) {
    for (int i = 0; i < ORDER_LEN; i++)
        if (mv_degree(a, ORDER[i]) > 0 || mv_degree(b, ORDER[i]) > 0) return ORDER[i];
    return 0;
}

// the coefficient of v^k (v removed)
static MPoly coeff_of(const MPoly* a, char v, int k) {
    MTerm* t = terms(a->n);
    int n = 0;
    for (int i = 0; i < a->n; i++) {
        if (a->t[i].e[slot(v)] != k) continue;
        t[n] = term_like(&a->t[i], &a->t[i].c);
        t[n++].e[slot(v)] = 0;
    }
    return normalized(t, n);
}

// a·v^k
static MPoly times_power(const MPoly* a, char v, int k) {
    MPoly r = mv_copy(a);
    for (int i = 0; i < r.n; i++) r.t[i].e[slot(v)] += k;
    return r;
}

// cont_v(a): the gcd of the coefficients of the powers of v
static MPoly content_in(const MPoly* a, char v) {
    MPoly g = mv_zero();
    for (int k = mv_degree(a, v); k >= 0; k--) {
        MPoly c = coeff_of(a, v, k), h = mv_gcd(&g, &c);
        mv_free(&c); mv_free(&g);
        g = h;
    }
    return g;
}

// a/c, c a factor of a
static MPoly divided(const MPoly* a, const MPoly* c) {
    MPoly q = mv_zero();
    mv_divexact(a, c, &q);
    return q;
}

// pp_v(a)
static MPoly primitive_in(const MPoly* a, char v) {
    MPoly c = content_in(a, v), p = divided(a, &c);
    mv_free(&c);
    return p;
}

// prem_v(a, b): lc_v(b)^j·a reduced by b until its degree in v is below b's
static MPoly prem_in(const MPoly* a, const MPoly* b, char v) {
    int db = mv_degree(b, v);
    MPoly r = mv_copy(a), lb = coeff_of(b, v, db);
    for (int dr = mv_degree(&r, v); !mv_is_zero(&r) && dr >= db; dr = mv_degree(&r, v)) {
        MPoly lr = coeff_of(&r, v, dr), scaled = mv_mul(&lb, &r), step = mv_mul(&lr, b), shifted = times_power(&step, v, dr - db);
        mv_free(&r);
        r = mv_add(&scaled, &shifted, -1);
        mv_free(&lr); mv_free(&scaled); mv_free(&step); mv_free(&shifted);
    }
    mv_free(&lb);
    return r;
}

// the gcd of two primitive polynomials in v, both of positive degree in v, by the primitive PRS
static MPoly prs_gcd(const MPoly* a, const MPoly* b, char v) {
    bool swap = mv_degree(a, v) < mv_degree(b, v);
    MPoly p = mv_copy(swap ? b : a), q = mv_copy(swap ? a : b);
    while (true) {
        MPoly r = prem_in(&p, &q, v);
        if (mv_is_zero(&r)) { mv_free(&p); mv_free(&r); return q; }
        mv_free(&p);
        p = q;
        if (mv_degree(&r, v) <= 0) { mv_free(&r); mv_free(&p); return mv_const_si(1); }
        q = primitive_in(&r, v);
        mv_free(&r);
    }
}

// the normalized form of g (mv_primitive), g taken
static MPoly normal(MPoly g) {
    Rational unit;
    rat_init(&unit);
    MPoly p = mv_primitive(&g, &unit);
    rat_clear(&unit);
    mv_free(&g);
    return p;
}

// a with every letter but v replaced by the integer values[letter - 'a']: a polynomial in v
static Polynomial* image_in(const MPoly* a, char v, const long* values) {
    Polynomial* out = create_polynomial();
    Rational c, p;
    rat_init(&c); rat_init(&p);
    for (int i = 0; i < a->n; i++) {
        rat_set(&c, &a->t[i].c);
        for (int k = 0; k < MP_VARS; k++) {
            if (k == slot(v) || !a->t[i].e[k]) continue;
            Rational value = rat_from_int(values[k]);
            rat_pow_int(&p, &value, a->t[i].e[k]);
            rat_mul(&c, &c, &p);
            rat_clear(&value);
        }
        Polynomial* term = create_polynomial();
        add_term(term, &c, a->t[i].e[slot(v)]);
        Polynomial* sum = poly_add(out, term);
        free_polynomial(out); free_polynomial(term);
        out = sum;
    }
    rat_clear(&c); rat_clear(&p);
    return out;
}

// an upper bound on deg_v gcd(a, b): the degree of the gcd of the images at a point where neither leading
// coefficient in v vanishes (the images' gcd is a multiple of the image of the gcd there); -1 when no point is found
static int gcd_degree_bound(const MPoly* a, const MPoly* b, char v) {
    long values[MP_VARS];
    for (int attempt = 0; attempt < 6; attempt++) {
        for (int k = 0; k < MP_VARS; k++) values[k] = 3 + 7 * k + 11 * attempt * (k + 1);   // distinct, varied points
        Polynomial *ia = image_in(a, v, values), *ib = image_in(b, v, values);
        bool good = polynomial_degree(ia) == mv_degree(a, v) && polynomial_degree(ib) == mv_degree(b, v);
        Polynomial* g = good ? poly_gcd(ia, ib) : NULL;
        int bound = g ? polynomial_degree(g) : -1;
        free_polynomial(ia); free_polynomial(ib);
        if (g) { free_polynomial(g); return bound; }
    }
    return -1;
}

// the gcd of a and b, primitive in v and of positive degree there: 1 when the degree bound is 0, the smaller one
// when the bound is its degree and it divides the other (cancelling a known factor), otherwise the PRS
static MPoly primitive_gcd(const MPoly* a, const MPoly* b, char v) {
    int bound = gcd_degree_bound(a, b, v);
    if (bound == 0) return mv_const_si(1);
    MPoly q = mv_zero();
    for (int side = 0; side < 2 && bound > 0; side++) {
        const MPoly *small = side ? a : b, *large = side ? b : a;
        if (mv_degree(small, v) != bound || !mv_divexact(large, small, &q)) continue;
        mv_free(&q);
        return mv_copy(small);
    }
    return prs_gcd(a, b, v);
}

MPoly mv_gcd(const MPoly* a, const MPoly* b) {
    if (mv_is_zero(a)) return normal(mv_copy(b));
    if (mv_is_zero(b)) return normal(mv_copy(a));
    char v = main_letter(a, b);
    if (!v) return mv_const_si(1);
    if (mv_degree(a, v) <= 0 || mv_degree(b, v) <= 0) {           // one is constant in v: only contents meet
        MPoly ca = mv_degree(a, v) > 0 ? content_in(a, v) : mv_copy(a), cb = mv_degree(b, v) > 0 ? content_in(b, v) : mv_copy(b);
        MPoly g = mv_gcd(&ca, &cb);
        mv_free(&ca); mv_free(&cb);
        return g;
    }
    MPoly ca = content_in(a, v), cb = content_in(b, v), c = mv_gcd(&ca, &cb);
    MPoly pa = divided(a, &ca), pb = divided(b, &cb), g = primitive_gcd(&pa, &pb, v), gp = primitive_in(&g, v), out = mv_mul(&c, &gp);
    mv_free(&ca); mv_free(&cb); mv_free(&c); mv_free(&pa); mv_free(&pb); mv_free(&g); mv_free(&gp);
    return normal(out);
}

// --- conversions ---

// the value of the parameters of t at values (x's power kept): the coefficient, into *c
static void term_value(const MTerm* t, const Rational* values, Rational* c) {
    rat_set(c, &t->c);
    Rational p;
    rat_init(&p);
    for (int k = 0; k < MP_VARS; k++) {
        if (k == slot('x') || t->e[k] == 0) continue;
        rat_pow_int(&p, &values[k], t->e[k]);
        rat_mul(c, c, &p);
    }
    rat_clear(&p);
}

Polynomial* mv_specialize(const MPoly* a, const Rational* values) {
    Polynomial* out = create_polynomial();
    Rational c;
    rat_init(&c);
    for (int i = 0; i < a->n; i++) {
        term_value(&a->t[i], values, &c);
        Polynomial* term = create_polynomial();
        add_term(term, &c, a->t[i].e[slot('x')]);
        Polynomial* sum = poly_add(out, term);
        free_polynomial(out); free_polynomial(term);
        out = sum;
    }
    rat_clear(&c);
    return out;
}

MPoly mv_from_poly(const Polynomial* p) {
    int n = 0;
    for (const Term* s = p->head; s; s = s->next) n++;
    MTerm* t = terms(n);
    n = 0;
    for (const Term* s = p->head; s; s = s->next) {
        memset(t[n].e, 0, sizeof t[n].e);
        t[n].e[slot('x')] = s->exponent;
        rat_init_set(&t[n++].c, &s->coeff);
    }
    return normalized(t, n);
}

Polynomial* mv_to_poly(const MPoly* a) {
    Polynomial* p = create_polynomial();
    for (int i = 0; i < a->n; i++) add_term(p, &a->t[i].c, a->t[i].e[slot('x')]);
    return p;
}
