// Polynomials over Q in several letters (x and the parameters): sorted sparse terms, exact arithmetic, exact
// division, and the gcd by primitive pseudo-remainder sequences, recursive over the letters (x first, then a, b, ...).
// In these comments v is the main letter of a step, cont_v the gcd of the coefficients of the powers of v, pp_v the
// primitive part a/cont_v(a), and prem_v the pseudo-remainder in v.
#include "mpoly.h"
#include "modgcd.h"
#include <stdlib.h>
#include <string.h>

// the letters in lex order: x first, then the alphabet
static const char ORDER[] = "xabcdfghjklmnopqrstuvwyz";
#define ORDER_LEN ((int)sizeof ORDER - 1)

bool mv_is_letter(char letter) { return letter >= 'a' && letter <= 'z' && letter != 'e' && letter != 'i'; }

static int slot(char letter) { return letter - 'a'; }

enum { MODULAR_DEGREE = 10, CHEAP_MODULAR_DEGREE = 6 };                           // the main letter's degree from which the modular gcd runs

static _Thread_local bool prs_only;                     // the modular gcd skipped (the differential test's reference)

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

// a ± b by merging the two sorted term lists (no sort)
MPoly mv_add(const MPoly* a, const MPoly* b, int sign) {
    MTerm* t = terms(a->n + b->n);
    int i = 0, j = 0, n = 0;
    while (i < a->n || j < b->n) {
        int c = i == a->n ? -1 : j == b->n ? 1 : mono_cmp(&a->t[i], &b->t[j]);
        if (c > 0) { t[n++] = term_like(&a->t[i], &a->t[i].c); i++; continue; }
        MTerm r = term_like(&b->t[j], &b->t[j].c);
        if (sign < 0) rat_neg(&r.c, &r.c);
        if (c == 0) rat_add(&r.c, &r.c, &a->t[i++].c);
        j++;
        if (rat_is_zero(&r.c)) rat_clear(&r.c);
        else t[n++] = r;
    }
    if (n == 0) { free(t); return mv_zero(); }
    return (MPoly){ t, n };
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
    if (a->n == 1 || b->n == 1) {                      // one term: the order is kept (lex is a monomial order)
        const MPoly *one = a->n == 1 ? a : b, *many = a->n == 1 ? b : a;
        for (int i = 0; i < many->n; i++) t[i] = term_product(&one->t[0], &many->t[i]);
        if (many->n == 0 || rat_is_zero(&one->t[0].c)) { free(t); return mv_zero(); }
        return (MPoly){ t, many->n };
    }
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

// rest − step·b, where step·lt(b) cancels rest's leading term: one merge that moves rest's terms (rest taken) and
// computes only b's products
static MPoly minus_multiple(MPoly rest, const MTerm* step, const MPoly* b) {
    MTerm* t = terms(rest.n + b->n);
    int i = 1, j = 1, n = 0;
    rat_clear(&rest.t[0].c);
    while (i < rest.n || j < b->n) {
        MTerm p;
        if (j < b->n) { p = term_product(step, &b->t[j]); rat_neg(&p.c, &p.c); }
        int c = i == rest.n ? -1 : j == b->n ? 1 : mono_cmp(&rest.t[i], &p);
        if (c > 0) { t[n++] = rest.t[i++]; if (j < b->n) rat_clear(&p.c); continue; }
        if (c == 0) { rat_add(&p.c, &p.c, &rest.t[i].c); rat_clear(&rest.t[i].c); i++; }
        j++;
        if (rat_is_zero(&p.c)) rat_clear(&p.c);
        else t[n++] = p;
    }
    free(rest.t);
    if (n == 0) { free(t); return mv_zero(); }
    return (MPoly){ t, n };
}

bool mv_divexact(const MPoly* a, const MPoly* b, MPoly* quotient) {
    if (mv_is_zero(b)) return false;
    if (mv_is_zero(a)) { *quotient = mv_zero(); return true; }
    for (char l = 'a'; l <= 'z'; l++) if (mv_degree(a, l) < mv_degree(b, l)) return false;   // b too high in a letter
    MPoly rest = mv_copy(a);
    MTerm* q = terms(1);
    int n = 0, cap = 1;
    bool ok = true;
    while (ok && !mv_is_zero(&rest)) {                 // clear the leading term of the rest with b's
        MTerm step;
        ok = term_quotient(&rest.t[0], &b->t[0], &step);
        if (!ok) break;
        rest = minus_multiple(rest, &step, b);
        if (n == cap) { cap *= 2; q = realloc(q, (size_t)cap * sizeof(MTerm)); }
        q[n++] = step;                                 // the quotient's terms come in descending order
    }
    mv_free(&rest);
    MPoly qp = n ? (MPoly){ q, n } : (free(q), mv_zero());
    if (ok) *quotient = qp;
    else mv_free(&qp);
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

MPoly mv_coeff(const MPoly* a, char v, int k) {
    MTerm* t = terms(a->n);
    int n = 0;
    for (int i = 0; i < a->n; i++) {
        if (a->t[i].e[slot(v)] != k) continue;
        t[n] = term_like(&a->t[i], &a->t[i].c);
        t[n++].e[slot(v)] = 0;
    }
    return normalized(t, n);
}

MPoly mv_times_power(const MPoly* a, char v, int k) {
    MPoly r = mv_copy(a);
    for (int i = 0; i < r.n; i++) r.t[i].e[slot(v)] += k;
    return r;
}

// the gcd of g and every polynomial of cs (taken), in order: a division test before each gcd (the gcd so far
// usually divides the next one, and the fold over every coefficient was the cost); stops at a constant
static MPoly gcd_of_all(MPoly g, MPoly* cs, int n) {
    for (int i = 0; i < n; i++) {
        MPoly q;
        bool constant = !mv_is_zero(&g) && mv_is_const(&g), divides = !constant && !mv_is_zero(&g) && mv_divexact(&cs[i], &g, &q);
        if (divides) mv_free(&q);
        if (!constant && !divides) { MPoly h = mv_gcd(&g, &cs[i]); mv_free(&g); g = h; }
        mv_free(&cs[i]);
    }
    free(cs);
    return g;
}

MPoly mv_content(const MPoly* a, char v) {
    int n = 0, top = mv_degree(a, v);
    MPoly* cs = malloc((size_t)(top + 1 > 0 ? top + 1 : 1) * sizeof(MPoly));
    for (int k = top; k >= 0; k--) {                   // the nonzero coefficients in v
        MPoly c = mv_coeff(a, v, k);
        if (mv_is_zero(&c)) mv_free(&c); else cs[n++] = c;
    }
    return gcd_of_all(mv_zero(), cs, n);
}

// a/c, c a factor of a
static MPoly divided(const MPoly* a, const MPoly* c) {
    MPoly q = mv_zero();
    mv_divexact(a, c, &q);
    return q;
}

// pp_v(a)
static MPoly primitive_in(const MPoly* a, char v) {
    MPoly c = mv_content(a, v), p = divided(a, &c);
    mv_free(&c);
    return p;
}

// prem_v(a, b): lc_v(b)^j·a reduced by b until its degree in v is below b's
static MPoly prem_in(const MPoly* a, const MPoly* b, char v) {
    int db = mv_degree(b, v);
    MPoly r = mv_copy(a), lb = mv_coeff(b, v, db);
    for (int dr = mv_degree(&r, v); !mv_is_zero(&r) && dr >= db; dr = mv_degree(&r, v)) {
        MPoly lr = mv_coeff(&r, v, dr), scaled = mv_mul(&lb, &r), step = mv_mul(&lr, b), shifted = mv_times_power(&step, v, dr - db);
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
// when the bound is its degree and it divides the other (cancelling a known factor), otherwise Brown's modular gcd
// when it is cheap enough, else the PRS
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
    MPoly modular;                                      // Brown's modular gcd (mpolymod.c) where the PRS swells:
    int low = mv_degree(a, v) < mv_degree(b, v) ? mv_degree(a, v) : mv_degree(b, v);   // every PRS over 0.1 s in
    bool worth = low >= MODULAR_DEGREE || (low >= CHEAP_MODULAR_DEGREE && mv_modular_cheap(a, b));   // Rubi's timeouts had
    if (!prs_only && worth && mv_modular_gcd(a, b, &modular)) return modular;   // degree >= 10, or few dense points
    bool before = prs_only;                             // the PRS's own contents stay on the PRS: modular gcds there,
    prs_only = true;                                    // thousands of them, cost 1.8 s → 10 s on one integrand
    MPoly g = prs_gcd(a, b, v);
    prs_only = before;
    return g;
}

// the letters occurring in a, as a bit mask over the slots
static unsigned letters_of(const MPoly* a) {
    unsigned mask = 0;
    for (int i = 0; i < a->n; i++)
        for (int k = 0; k < MP_VARS; k++) if (a->t[i].e[k]) mask |= 1u << k;
    return mask;
}

// whether s and t have the same exponents on the letters of mask
static bool same_on(const MTerm* s, const MTerm* t, unsigned mask) {
    for (int k = 0; k < MP_VARS; k++) if ((mask >> k & 1u) && s->e[k] != t->e[k]) return false;
    return true;
}

// the gcd of b and every coefficient of a viewed as a polynomial in the letters of mask (b free of them): the gcd of
// a and b, since it divides b; stops early at 1
static MPoly gcd_with_coefficients(const MPoly* a, const MPoly* b, unsigned mask) {
    MPoly* cs = malloc((size_t)(a->n + 1) * sizeof(MPoly));
    bool* used = calloc((size_t)(a->n > 0 ? a->n : 1), sizeof(bool));
    int count = 0;
    for (int i = 0; i < a->n; i++) {
        if (used[i]) continue;
        MTerm* t = terms(a->n);
        int n = 0;
        for (int j = i; j < a->n; j++) {               // the terms with a's i-th exponents on mask, those letters removed
            if (used[j] || !same_on(&a->t[i], &a->t[j], mask)) continue;
            used[j] = true;
            t[n] = term_like(&a->t[j], &a->t[j].c);
            for (int k = 0; k < MP_VARS; k++) if (mask >> k & 1u) t[n].e[k] = 0;
            n++;
        }
        cs[count++] = normalized(t, n);
    }
    free(used);
    if (b->n * count > a->n) {                         // b larger than a coefficient on average (a determinant): last,
        cs[count++] = mv_copy(b);                      // met by the small gcd of the coefficients
        return gcd_of_all(mv_zero(), cs, count);
    }
    return gcd_of_all(mv_copy(b), cs, count);          // b small: first, the coefficients mostly divisible by it
}

// a polynomial in the one letter at slot k as a Polynomial, and back
static Polynomial* univariate(const MPoly* a, int k) {
    Polynomial* p = create_polynomial();
    for (int i = 0; i < a->n; i++) add_term(p, &a->t[i].c, a->t[i].e[k]);
    return p;
}

static MPoly from_univariate(const Polynomial* p, int k) {
    MPoly m = mv_from_poly(p);
    for (int i = 0; i < m.n; i++) { int e = m.t[i].e[slot('x')]; m.t[i].e[slot('x')] = 0; m.t[i].e[k] = e; }
    return m;
}

// the slot of the only letter of mask, -1 unless there is exactly one
static int only_letter(unsigned mask) {
    if (!mask || (mask & (mask - 1))) return -1;
    int k = 0;
    while (!(mask >> k & 1u)) k++;
    return k;
}

// a shortcut for mv_gcd: one letter in both (the modular univariate gcd), or the letters of one inside the other's
// (gcd_with_coefficients); false when neither applies
static bool gcd_shortcut(const MPoly* a, const MPoly* b, MPoly* out) {
    unsigned la = letters_of(a), lb = letters_of(b);
    int k = only_letter(la | lb);
    if (k >= 0 && la == lb) {
        Polynomial *pa = univariate(a, k), *pb = univariate(b, k), *g = poly_gcd_fast(pa, pb);
        *out = normal(from_univariate(g, k));
        free_polynomial(pa); free_polynomial(pb); free_polynomial(g);
        return true;
    }
    if (la != lb && (lb & ~la) == 0) { *out = normal(gcd_with_coefficients(a, b, la & ~lb)); return true; }
    if (la != lb && (la & ~lb) == 0) { *out = normal(gcd_with_coefficients(b, a, lb & ~la)); return true; }
    return false;
}

// --- heuristic gcd (Char, Geddes, Gonnet): letters evaluated at large integers ξ, the gcd of the images read back
// from its ξ-adic digits, kept only when it divides both (then it is the gcd); the PRS otherwise ---

enum { HEU_TRIES = 6, HEU_MAX_BITS = 200000, HEU_MAX_LETTERS = 3 };   // tries per level, the largest ξ^deg attempted, and
                                                                      // the most letters (ξ grows with each level)

// the largest |coefficient| of a polynomial with integer coefficients, into *norm
static void max_norm(const MPoly* a, mpz_t norm) {
    mpz_set_ui(norm, 0);
    for (int i = 0; i < a->n; i++) if (mpz_cmpabs(mpq_numref(a->t[i].c.val), norm) > 0) mpz_abs(norm, mpq_numref(a->t[i].c.val));
}

// a at letter v = ξ (v removed)
static MPoly evaluated(const MPoly* a, char v, const mpz_t xi) {
    MTerm* t = terms(a->n);
    mpz_t p;
    mpz_init(p);
    for (int i = 0; i < a->n; i++) {
        t[i] = term_like(&a->t[i], &a->t[i].c);
        mpz_pow_ui(p, xi, (unsigned long)t[i].e[slot(v)]);
        mpz_mul(mpq_numref(t[i].c.val), mpq_numref(t[i].c.val), p);
        t[i].e[slot(v)] = 0;
    }
    mpz_clear(p);
    return normalized(t, a->n);
}

// Σ digit_k·v^k from the ξ-adic expansion of γ (taken); false past max_degree
// one evaluation point of the heuristic: letter v = ξ, and the most digits a gcd can have (its degree bound + 1)
typedef struct {
    char v;
    mpz_srcptr xi;
    int max_degree;
} HeuPoint;

static bool from_digits(MPoly gamma, const HeuPoint* at, MPoly* out) {
    char v = at->v;
    mpz_srcptr xi = at->xi;
    MPoly g = mv_zero();
    for (int k = 0; !mv_is_zero(&gamma); k++) {
        if (k > at->max_degree) { mv_free(&gamma); mv_free(&g); return false; }
        int n = gamma.n;
        MTerm* t = terms(n);
        mpz_t half;
        mpz_init(half);
        mpz_fdiv_q_2exp(half, xi, 1);
        for (int i = 0; i < n; i++) {                    // the digit: symmetric residues; γ ← (γ − digit)/ξ
            t[i] = term_like(&gamma.t[i], &gamma.t[i].c);
            mpz_fdiv_r(mpq_numref(t[i].c.val), mpq_numref(gamma.t[i].c.val), xi);
            if (mpz_cmp(mpq_numref(t[i].c.val), half) > 0) mpz_sub(mpq_numref(t[i].c.val), mpq_numref(t[i].c.val), xi);
            mpz_sub(mpq_numref(gamma.t[i].c.val), mpq_numref(gamma.t[i].c.val), mpq_numref(t[i].c.val));
            mpz_divexact(mpq_numref(gamma.t[i].c.val), mpq_numref(gamma.t[i].c.val), xi);
            t[i].e[slot(v)] = k;
        }
        mpz_clear(half);
        gamma = normalized(gamma.t, n);
        MPoly digit = normalized(t, n), sum = mv_add(&g, &digit, 1);
        mv_free(&digit); mv_free(&g);
        g = sum;
    }
    *out = g;
    return true;
}

static bool heu_gcd(const MPoly* a, const MPoly* b, MPoly* out);

// the integer gcd of the coefficients of a and b (no letters left in one of them)
static MPoly integer_gcd(const MPoly* a, const MPoly* b) {
    mpz_t g;
    mpz_init(g);
    for (int i = 0; i < a->n; i++) mpz_gcd(g, g, mpq_numref(a->t[i].c.val));
    for (int i = 0; i < b->n; i++) mpz_gcd(g, g, mpq_numref(b->t[i].c.val));
    Rational c;
    rat_init(&c);
    mpq_set_z(c.val, g);
    MPoly m = mv_const(&c);
    rat_clear(&c); mpz_clear(g);
    return m;
}

// one try at ξ for the pair ab[0], ab[1]: the gcd of the images at v = ξ, read back and checked by division
static bool heu_try(const MPoly ab[2], mpz_srcptr xi, MPoly* out) {
    const MPoly *a = &ab[0], *b = &ab[1];
    char v = main_letter(a, b);
    MPoly ea = evaluated(a, v, xi), eb = evaluated(b, v, xi), gamma, g, q = mv_zero();
    bool ok = heu_gcd(&ea, &eb, &gamma);
    mv_free(&ea); mv_free(&eb);
    HeuPoint at = { v, xi, mv_degree(a, v) < mv_degree(b, v) ? mv_degree(a, v) : mv_degree(b, v) };
    if (!ok || !from_digits(gamma, &at, &g)) return false;
    Rational unit;
    rat_init(&unit);
    MPoly p = mv_primitive(&g, &unit);
    rat_clear(&unit);
    mv_free(&g);
    ok = mv_divexact(a, &p, &q);
    mv_free(&q);
    ok = ok && mv_divexact(b, &p, &q);
    mv_free(&q);
    if (ok) {                                          // the gcd over Z: times the gcd of the integer contents
        MPoly c = integer_gcd(a, b);
        *out = mv_mul(&p, &c);
        mv_free(&c);
    }
    mv_free(&p);
    return ok;
}

// the gcd over Z of a and b with integer coefficients, up to sign; false when the heuristic gives up
static bool heu_gcd(const MPoly* a, const MPoly* b, MPoly* out) {
    if (mv_is_const(a) || mv_is_const(b)) { *out = integer_gcd(a, b); return true; }
    char v = main_letter(a, b);
    if (mv_degree(a, v) <= 0 || mv_degree(b, v) <= 0) return false;   // left to the content route
    mpz_t xi, na, nb;
    mpz_inits(xi, na, nb, NULL);
    max_norm(a, na); max_norm(b, nb);
    mpz_set(xi, mpz_cmp(na, nb) < 0 ? na : nb);
    mpz_mul_ui(xi, xi, 2);
    mpz_add_ui(xi, xi, 29);
    bool ok = false;
    int degree = mv_degree(a, v) > mv_degree(b, v) ? mv_degree(a, v) : mv_degree(b, v);
    for (int k = 0; k < HEU_TRIES && !ok; k++) {
        if (mpz_sizeinbase(xi, 2) * (size_t)degree > HEU_MAX_BITS) break;
        ok = heu_try((const MPoly[2]){ *a, *b }, xi, out);
        mpz_mul_ui(xi, xi, 73794);                     // the next ξ: about 2.73 times larger, not a simple ratio
        mpz_fdiv_q_ui(xi, xi, 27011);
    }
    mpz_clears(xi, na, nb, NULL);
    return ok;
}

// the normalized gcd by the heuristic, with integer forms of a and b; false when it gives up
static bool heuristic_gcd(const MPoly* a, const MPoly* b, MPoly* out) {
    if (__builtin_popcount(letters_of(a) | letters_of(b)) > HEU_MAX_LETTERS) return false;
    Rational ua, ub;
    rat_init(&ua); rat_init(&ub);
    MPoly pa = mv_primitive(a, &ua), pb = mv_primitive(b, &ub), g;
    bool ok = heu_gcd(&pa, &pb, &g);
    if (ok) *out = normal(g);
    rat_clear(&ua); rat_clear(&ub);
    mv_free(&pa); mv_free(&pb);
    return ok;
}

MPoly mv_gcd_prs(const MPoly* a, const MPoly* b) {
    bool before = prs_only;
    prs_only = true;
    MPoly g = mv_gcd(a, b);
    prs_only = before;
    return g;
}

static MPoly single(MTerm t);

// the gcd when a or b is one term: the lowest power of each letter in both (a monomial's divisors are monomials)
static bool monomial_gcd(const MPoly* a, const MPoly* b, MPoly* out) {
    if (a->n != 1 && b->n != 1) return false;
    const MPoly* mono = a->n == 1 ? a : b, *other = a->n == 1 ? b : a;
    MTerm t = { .c = { { { 0 } } } };
    rat_init(&t.c);
    rat_set_si(&t.c, 1, 1);
    for (int k = 0; k < MP_VARS; k++) {
        t.e[k] = mono->t[0].e[k];
        for (int i = 0; i < other->n && t.e[k]; i++) if (other->t[i].e[k] < t.e[k]) t.e[k] = other->t[i].e[k];
    }
    *out = single(t);
    return true;
}

MPoly mv_gcd(const MPoly* a, const MPoly* b) {
    if (mv_is_zero(a)) return normal(mv_copy(b));
    if (mv_is_zero(b)) return normal(mv_copy(a));
    MPoly mono;
    if (monomial_gcd(a, b, &mono)) return mono;
    char v = main_letter(a, b);
    if (!v) return mv_const_si(1);
    MPoly quick;
    if (gcd_shortcut(a, b, &quick) || heuristic_gcd(a, b, &quick)) return quick;
    if (mv_degree(a, v) <= 0 || mv_degree(b, v) <= 0) {           // one is constant in v: only contents meet
        MPoly ca = mv_degree(a, v) > 0 ? mv_content(a, v) : mv_copy(a), cb = mv_degree(b, v) > 0 ? mv_content(b, v) : mv_copy(b);
        MPoly g = mv_gcd(&ca, &cb);
        mv_free(&ca); mv_free(&cb);
        return g;
    }
    MPoly ca = mv_content(a, v), cb = mv_content(b, v), c = mv_gcd(&ca, &cb);
    MPoly pa = divided(a, &ca), pb = divided(b, &cb), g = primitive_gcd(&pa, &pb, v), gp = primitive_in(&g, v), out = mv_mul(&c, &gp);
    mv_free(&ca); mv_free(&cb); mv_free(&c); mv_free(&pa); mv_free(&pb); mv_free(&g); mv_free(&gp);
    return normal(out);
}

// --- square roots ---

// the square root of the term t when its coefficient is a square of Q and its exponents are even
static bool term_sqrt(const MTerm* t, MTerm* root) {
    if (rat_is_negative(&t->c) || !mpz_perfect_square_p(mpq_numref(t->c.val)) || !mpz_perfect_square_p(mpq_denref(t->c.val))) return false;
    for (int k = 0; k < MP_VARS; k++) {
        if (t->e[k] % 2) return false;
        root->e[k] = t->e[k] / 2;
    }
    rat_init(&root->c);
    mpz_sqrt(mpq_numref(root->c.val), mpq_numref(t->c.val));
    mpz_sqrt(mpq_denref(root->c.val), mpq_denref(t->c.val));
    return true;
}

// the one-term polynomial t, taken
static MPoly single(MTerm t) {
    MPoly p = { terms(1), 1 };
    p.t[0] = t;
    return p;
}

// whether q·q is at least the monomial of t in lex order (a root's terms square to no less than a's last term)
static bool square_reaches(const MTerm* q, const MTerm* t) {
    MTerm sq;
    for (int k = 0; k < MP_VARS; k++) sq.e[k] = 2 * q->e[k];
    return mono_cmp(&sq, t) >= 0;
}

// r's next term: lt(a - r²)/(2·lt(r)), smaller than r's last and squaring to at least a's last term (ROOT_TERM);
// ROOT_DONE when a - r² = 0, ROOT_NONE when no such term exists
typedef enum { ROOT_TERM, ROOT_DONE, ROOT_NONE } RootStep;

static RootStep next_root_term(const MPoly* a, const MPoly* r, MTerm* q) {
    MPoly sq = mv_mul(r, r), rest = mv_add(a, &sq, -1);
    mv_free(&sq);
    bool done = mv_is_zero(&rest), ok = false;
    if (!done) {
        MTerm twice = term_like(&r->t[0], &r->t[0].c);
        rat_add(&twice.c, &twice.c, &twice.c);
        ok = term_quotient(&rest.t[0], &twice, q);
        rat_clear(&twice.c);
        if (ok && (mono_cmp(q, &r->t[r->n - 1]) >= 0 || !square_reaches(q, &a->t[a->n - 1]))) { rat_clear(&q->c); ok = false; }
    }
    mv_free(&rest);
    return done ? ROOT_DONE : ok ? ROOT_TERM : ROOT_NONE;
}

bool mv_sqrt(const MPoly* a, MPoly* root) {
    MTerm top;
    if (mv_is_zero(a)) { *root = mv_zero(); return true; }
    if (!term_sqrt(&a->t[0], &top)) return false;
    MPoly r = single(top);
    MTerm q;
    RootStep step;
    while ((step = next_root_term(a, &r, &q)) == ROOT_TERM) {   // r grows term by term from the top, like a long division
        MPoly t = single(q), sum = mv_add(&r, &t, 1);
        mv_free(&t); mv_free(&r);
        r = sum;
    }
    if (step == ROOT_DONE) *root = r;
    else mv_free(&r);
    return step == ROOT_DONE;
}

// --- substitution ---

MPoly mv_substitute(const MPoly* a, char letter, const MPoly* value) {
    MPoly out = mv_zero();
    for (int i = 0; i < a->n; i++) {                   // c·(the other letters)·value^k for each term
        MTerm t = term_like(&a->t[i], &a->t[i].c);
        int k = t.e[slot(letter)];
        t.e[slot(letter)] = 0;
        MPoly rest = single(t), power = mv_pow(value, (unsigned)k), product = mv_mul(&rest, &power), sum = mv_add(&out, &product, 1);
        mv_free(&rest); mv_free(&power); mv_free(&product); mv_free(&out);
        out = sum;
    }
    return out;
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

// the letters of a (degree > 0), into out (at most 26); their count
static int letter_list(const MPoly* a, char out[26]) {
    int n = 0;
    for (char l = 'a'; l <= 'z'; l++) if (l != 'x' && mv_degree(a, l) > 0) out[n++] = l;
    return n;
}

// gcd(a, ∂a/∂l for every letter l) = Π fᵢ^(i − 1) for a = Π fᵢ^i
static MPoly gcd_with_partials(const MPoly* a) {
    char letters[26];
    int n = letter_list(a, letters);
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
MPoly mv_square_part(const MPoly* a) {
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
