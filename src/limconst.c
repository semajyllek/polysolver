// The exact constant field of series and limits: fractions in letters for exp(g), π, ln p and tan(θ/2) (limconst.h).
#include "limconst.h"
#include <stdlib.h>
#include <string.h>

static const char LETTERS[] = "abcdfghjklmnopqrstuvwyz";   // e, i and x are not letters of the parser

const char* const CF_NOT_REAL = "a fractional power of a negative number (not real on this side)";

void cf_init(ConstField* f) {
    rat_init(&f->exp_base);
    rat_init(&f->angle_base);
    f->n = 0;
    f->restart = false;
    f->why = NULL;
    f->lower = NULL;
}

// the atoms' arguments freed
static void free_atoms(ConstField* f) {
    for (int k = 0; k < f->n; k++) if (f->sym[k].kind == CF_ATOM) { pq_free(f->sym[k].arg); free(f->sym[k].arg); }
}

void cf_clear_symbols(ConstField* f) { free_atoms(f); f->n = 0; f->restart = false; f->why = NULL; }

void cf_free(ConstField* f) { free_atoms(f); f->n = 0; rat_clear(&f->exp_base); rat_clear(&f->angle_base); }

// the letter of a constant, allocated on first use; 0 when the letters run out
static char letter_of(ConstField* f, ConstKind kind, long prime) {
    for (int k = 0; k < f->n; k++) if (f->sym[k].kind == kind && f->sym[k].prime == prime) return f->sym[k].letter;
    if (f->n == CF_MAX_SYMBOLS) { f->why = "too many different constants"; return 0; }
    f->sym[f->n] = (ConstSymbol){ kind, prime, LETTERS[f->n], ATOM_EXP, NULL };
    return f->sym[f->n++].letter;
}

PFrac cf_atom(ConstField* f, AtomKind kind, const PFrac* arg, long q) {
    for (int k = 0; k < f->n; k++) {
        const ConstSymbol* s = &f->sym[k];
        if (s->kind == CF_ATOM && s->atom == kind && s->prime == q && pq_eq(s->arg, arg)) return cf_letter_power(s->letter, 1);
    }
    if (f->n == CF_MAX_SYMBOLS) { f->why = "too many different functions in a coefficient"; return pq_const_si(0); }
    PFrac* copy = malloc(sizeof(PFrac));
    *copy = pq_copy(arg);
    f->sym[f->n] = (ConstSymbol){ CF_ATOM, q, LETTERS[f->n], kind, copy };
    return cf_letter_power(f->sym[f->n++].letter, 1);
}

static const ConstSymbol* symbol_of(const ConstField* f, char letter) {
    for (int k = 0; k < f->n; k++) if (f->sym[k].letter == letter) return &f->sym[k];
    return NULL;
}

const ConstSymbol* cf_symbol(const ConstField* f, char letter) { return symbol_of(f, letter); }

// c as a rational number; false when it has letters
static bool rational_value(const PFrac* c, Rational* r) {
    if (!mv_is_const(&c->num) || !mv_is_const(&c->den)) return false;
    if (mv_is_zero(&c->num)) rat_set_si(r, 0, 1);
    else rat_div(r, &c->num.t[0].c, &c->den.t[0].c);
    return true;
}

static PFrac from_rational(const Rational* r) { return pq_from_mp(mv_const(r)); }

// letter^k as a fraction (k may be negative)
PFrac cf_letter_power(char letter, long k) {
    MPoly one = mv_const_si(1), l = mv_times_power(&one, letter, (int)labs(k));
    PFrac out;
    if (k >= 0) out = pq_from_mp(l);
    else pq_make(mv_copy(&one), l, &out);
    mv_free(&one);
    return out;
}

// gcd of two rationals (a = 0: |b|)
static void rat_gcd(Rational* out, const Rational* a, const Rational* b) {
    if (rat_is_zero(a)) { rat_abs(out, b); return; }
    mpz_t n1, n2, d;
    mpz_inits(n1, n2, d, NULL);
    mpz_mul(n1, mpq_numref(a->val), mpq_denref(b->val));
    mpz_mul(n2, mpq_numref(b->val), mpq_denref(a->val));
    mpz_gcd(n1, n1, n2);
    mpz_mul(d, mpq_denref(a->val), mpq_denref(b->val));
    mpq_set_num(out->val, n1);
    mpq_set_den(out->val, d);
    mpq_canonicalize(out->val);
    mpz_clears(n1, n2, d, NULL);
}

// q / base as an integer; false (asking for a restart with gcd(base, q)) when it is not one
static bool multiple_of(ConstField* f, Rational* base, const Rational* q, long* k) {
    if (rat_is_zero(q)) { *k = 0; return true; }
    if (rat_is_zero(base)) rat_abs(base, q);            // the first constant of its kind sets the base (positive)
    Rational m;
    rat_init(&m);
    rat_div(&m, q, base);
    bool whole = mpz_cmp_ui(mpq_denref(m.val), 1) == 0 && mpz_fits_slong_p(mpq_numref(m.val));
    if (whole) *k = mpz_get_si(mpq_numref(m.val));
    else { rat_gcd(base, base, q); f->restart = true; }
    rat_clear(&m);
    return whole;
}

// --- exp ---

// c = q + Σ k_p·L_p (the den a number, the num of degree <= 1 in ln letters only): q and the k_p
typedef struct {
    Rational q;
    Rational k[CF_MAX_SYMBOLS];
} LinearLogs;

static void clear_logs(LinearLogs* L) {
    rat_clear(&L->q);
    for (int s = 0; s < CF_MAX_SYMBOLS; s++) rat_clear(&L->k[s]);
}

static bool linear_in_logs(const ConstField* f, const PFrac* c, LinearLogs* L) {
    if (!mv_is_const(&c->den)) return false;
    rat_init(&L->q);
    for (int s = 0; s < CF_MAX_SYMBOLS; s++) rat_init(&L->k[s]);
    for (int t = 0; t < c->num.n; t++) {
        const MTerm* m = &c->num.t[t];
        int which = -1, degree = 0;
        for (int v = 0; v < MP_VARS; v++) if (m->e[v]) { degree += m->e[v]; which = v; }
        Rational value;
        rat_init(&value);
        rat_div(&value, &m->c, &c->den.t[0].c);
        if (degree == 0) rat_add(&L->q, &L->q, &value);
        int s = -1;
        for (int k = 0; k < f->n && degree == 1; k++) if (f->sym[k].letter == 'a' + which && f->sym[k].kind == CF_LN) s = k;
        if (degree == 1 && s >= 0) rat_add(&L->k[s], &L->k[s], &value);
        rat_clear(&value);
        if (degree > 1 || (degree == 1 && s < 0)) { clear_logs(L); return false; }
    }
    return true;
}


bool cf_exp(ConstField* f, const PFrac* c, PFrac* out) {
    if (f->lower && cf_has_lower(f, c)) return lower_exp(f, c, out);
    LinearLogs L;
    if (!linear_in_logs(f, c, &L)) {
        if (f->lower) { *out = cf_atom(f, ATOM_EXP, c, 0); return !f->why; }   // Gruntz: exp(e) a letter, positive
        f->why = "exp of a constant outside the field";
        return false;
    }
    long k;
    bool ok = multiple_of(f, &f->exp_base, &L.q, &k);
    Rational product = rat_from_si(1, 1);
    for (int s = 0; s < f->n && ok; s++) {             // exp(Σ k_p·ln p) = Π p^k_p, k_p integers
        if (rat_is_zero(&L.k[s])) continue;
        ok = mpz_cmp_ui(mpq_denref(L.k[s].val), 1) == 0;
        if (!ok) { f->why = "a fractional power of a prime"; break; }
        Rational p = rat_from_si(f->sym[s].prime, 1), pk;
        rat_init(&pk);
        rat_pow_int(&pk, &p, (int)mpz_get_si(mpq_numref(L.k[s].val)));
        rat_mul(&product, &product, &pk);
        rat_clear(&p); rat_clear(&pk);
    }
    if (ok) {
        char e = k ? letter_of(f, CF_EXP, 0) : 0;
        PFrac r = from_rational(&product), ek = k ? cf_letter_power(e, k) : pq_const_si(1);
        *out = pq_mul(&r, &ek);
        pq_free(&r); pq_free(&ek);
        ok = !f->why;
    }
    rat_clear(&product);
    clear_logs(&L);
    return ok;
}

// --- ln ---

// ln|r| for a nonzero rational: Σ v_p·L_p (trial division; refused past 10^6)
static bool ln_rational(ConstField* f, const Rational* r, PFrac* out) {
    *out = pq_const_si(0);
    mpz_t n;
    mpz_init(n);
    bool ok = true;
    for (int part = 0; part < 2 && ok; part++) {
        mpz_abs(n, part ? mpq_denref(r->val) : mpq_numref(r->val));
        for (long p = 2; mpz_cmp_ui(n, 1) > 0 && ok; p++) {
            if (p > 1000000) { ok = false; f->why = "a prime factor past 10^6 in a logarithm"; break; }
            long v = 0;
            while (mpz_divisible_ui_p(n, (unsigned long)p)) { mpz_divexact_ui(n, n, (unsigned long)p); v++; }
            if (!v) continue;
            char l = letter_of(f, CF_LN, p);
            if (!l) { ok = false; break; }
            PFrac lp = cf_letter_power(l, 1), c = pq_const_si(part ? -v : v), t = pq_mul(&lp, &c), s = pq_add(out, &t, 1);
            pq_free(&lp); pq_free(&c); pq_free(&t); pq_free(out);
            *out = s;
        }
    }
    mpz_clear(n);
    if (!ok) pq_free(out);
    return ok;
}

bool cf_ln(ConstField* f, const PFrac* c, PFrac* out) {
    if (f->lower && cf_has_lower(f, c)) return lower_ln(f, c, out);
    // c = r·E^m: one term above and below, only the exp letter in them
    if (c->num.n != 1 || c->den.n != 1) { f->why = "ln of a constant outside the field"; return false; }
    char e = 0;
    for (int k = 0; k < f->n; k++) if (f->sym[k].kind == CF_EXP) e = f->sym[k].letter;
    long m = 0;
    for (int v = 0; v < MP_VARS; v++) {
        int up = c->num.t[0].e[v], down = c->den.t[0].e[v];
        if (!up && !down) continue;
        if ('a' + v != e) { f->why = "ln of a constant outside the field"; return false; }
        m = up - down;
    }
    Rational r;
    rat_init(&r);
    rat_div(&r, &c->num.t[0].c, &c->den.t[0].c);
    bool ok = !rat_is_zero(&r) && ln_rational(f, &r, out);
    if (ok && m) {                                     // + m·g
        Rational mg = rat_from_si(m, 1);
        rat_mul(&mg, &mg, &f->exp_base);
        PFrac add = from_rational(&mg), s = pq_add(out, &add, 1);
        pq_free(&add); pq_free(out);
        *out = s;
        rat_clear(&mg);
    }
    rat_clear(&r);
    return ok;
}

// --- sin, cos ---

// cos(kθ) and sin(kθ) in T = tan(θ/2): (1 + iT)^(2|k|)/(1 + T²)^|k|, real and imaginary parts
static void multiple_angle(char t, long k, PFrac* s, PFrac* co) {
    long n = 2 * labs(k);
    MPoly re = mv_const_si(1), im = mv_zero(), one = mv_const_si(1), tt = mv_times_power(&one, t, 1);
    for (long j = 0; j < n; j++) {                     // (re + i·im)·(1 + i·T)
        MPoly a = mv_mul(&im, &tt), b = mv_mul(&re, &tt), nre = mv_add(&re, &a, -1), nim = mv_add(&im, &b, 1);
        mv_free(&re); mv_free(&im); mv_free(&a); mv_free(&b);
        re = nre; im = nim;
    }
    MPoly t2 = mv_mul(&tt, &tt), base = mv_add(&one, &t2, 1), den = mv_pow(&base, (unsigned)labs(k));
    pq_make(re, mv_copy(&den), co);
    if (k < 0) { Rational m = rat_from_si(-1, 1); MPoly neg = mv_scale(&im, &m); mv_free(&im); im = neg; rat_clear(&m); }
    pq_make(im, den, s);
    mv_free(&one); mv_free(&tt); mv_free(&t2); mv_free(&base);
}

bool cf_sin_cos(ConstField* f, const PFrac* c, PFrac* s, PFrac* co) {
    if (f->lower && cf_has_lower(f, c)) return lower_sin_cos(f, c, s, co);
    // c = q + r·π, the den a number
    char pi = 0;
    for (int k = 0; k < f->n; k++) if (f->sym[k].kind == CF_PI) pi = f->sym[k].letter;
    if (!mv_is_const(&c->den) || (c->num.n && mv_degree(&c->num, pi ? pi : 'a') > 1)) { f->why = "sin or cos of a constant outside the field"; return false; }
    Rational q, r;
    rat_init(&q); rat_init(&r);
    for (int t = 0; t < c->num.n; t++) {
        int degree = 0;
        for (int v = 0; v < MP_VARS; v++) degree += c->num.t[t].e[v];
        bool is_pi = degree == 1 && pi && c->num.t[t].e[pi - 'a'] == 1;
        if (degree && !is_pi) { f->why = "sin or cos of a constant outside the field"; rat_clear(&q); rat_clear(&r); return false; }
        Rational v;
        rat_init(&v);
        rat_div(&v, &c->num.t[t].c, &c->den.t[0].c);
        rat_add(is_pi ? &r : &q, is_pi ? &r : &q, &v);
        rat_clear(&v);
    }
    Rational two = rat_from_si(2, 1), twice;
    rat_init(&twice);
    rat_mul(&twice, &r, &two);                          // r·π with 2r whole: sin, cos in {0, ±1}
    bool table = mpz_cmp_ui(mpq_denref(twice.val), 1) == 0;
    long k = 0;
    bool ok = table && multiple_of(f, &f->angle_base, &q, &k);
    if (!table) f->why = "sin or cos of a multiple of pi other than a half-integer";
    if (ok) {
        long h = mpz_fdiv_ui(mpq_numref(twice.val), 4);  // r·π = h·π/2 (mod 2π)
        int sr = h == 1 ? 1 : h == 3 ? -1 : 0, cr = h == 0 ? 1 : h == 2 ? -1 : 0;
        PFrac sq, cq;
        if (k) multiple_angle(letter_of(f, CF_TAN, 0), k, &sq, &cq);
        else { sq = pq_const_si(0); cq = pq_const_si(1); }
        PFrac srp = pq_const_si(sr), crp = pq_const_si(cr);   // sin(q + rπ) = sin q·cos rπ + cos q·sin rπ
        PFrac a = pq_mul(&sq, &crp), b = pq_mul(&cq, &srp), c1 = pq_mul(&cq, &crp), d = pq_mul(&sq, &srp);
        *s = pq_add(&a, &b, 1);
        *co = pq_add(&c1, &d, -1);
        pq_free(&sq); pq_free(&cq); pq_free(&srp); pq_free(&crp); pq_free(&a); pq_free(&b); pq_free(&c1); pq_free(&d);
        ok = !f->why;
    }
    rat_clear(&q); rat_clear(&r); rat_clear(&two); rat_clear(&twice);
    return ok;
}

bool cf_atan(ConstField* f, const PFrac* c, PFrac* out) {
    if (f->lower && cf_has_lower(f, c)) return lower_atan(f, c, out);
    Rational r;
    rat_init(&r);
    bool ok = rational_value(c, &r) && (rat_is_zero(&r) || rat_is_one(&r) || mpq_cmp_si(r.val, -1, 1) == 0);
    if (ok) {                                           // 0, ±π/4
        PFrac pi = cf_pi(f), quarter = pq_const_si(mpq_sgn(r.val));
        PFrac four = pq_const_si(4), q;
        pq_div(&quarter, &four, &q);
        *out = pq_mul(&pi, &q);
        pq_free(&pi); pq_free(&quarter); pq_free(&four); pq_free(&q);
    } else f->why = "atan of a constant other than 0, 1 or -1";
    rat_clear(&r);
    return ok;
}

PFrac cf_pi(ConstField* f) {
    char p = letter_of(f, CF_PI, 0);
    return p ? cf_letter_power(p, 1) : pq_const_si(0);
}

// --- powers ---

// r^(1/q) for a positive rational when it is one; false otherwise
static bool rational_root(const Rational* r, long q, Rational* out) {
    mpz_t a, b;
    mpz_inits(a, b, NULL);
    bool ok = mpz_root(a, mpq_numref(r->val), (unsigned long)q) && mpz_root(b, mpq_denref(r->val), (unsigned long)q);
    if (ok) { mpq_set_num(out->val, a); mpq_set_den(out->val, b); mpq_canonicalize(out->val); }
    mpz_clears(a, b, NULL);
    return ok;
}

bool cf_power(ConstField* f, const PFrac* c, const Rational* r, PFrac* out) {
    long p = mpz_get_si(mpq_numref(r->val)), q = mpz_get_si(mpq_denref(r->val));
    if (q == 1) {
        if (p >= 0) return pq_pow(c, p, out);
        if (f->lower && cf_has_lower(f, c)) {          // Gruntz: 1/c only for c proved nonzero
            int sign = lower_sign(f, c);
            if (sign != 1 && sign != -1) { f->why = "a coefficient that could not be proved nonzero"; return false; }
        }
        PFrac pos, one = pq_const_si(1);
        bool ok = pq_pow(c, -p, &pos);
        if (ok) { ok = pq_div(&one, &pos, out); pq_free(&pos); }
        pq_free(&one);
        if (!ok) f->why = "a negative power of zero";
        return ok;
    }
    if (f->lower && cf_has_lower(f, c)) return lower_power(f, c, r, out);
    // c = r0·E^m: r0 a positive rational with an exact q-th root, E^(m·p/q) a whole power of E (else a finer base)
    if (c->num.n != 1 || c->den.n != 1) { f->why = "a fractional power of a constant outside the field"; return false; }
    Rational r0, root;
    rat_init(&r0); rat_init(&root);
    rat_div(&r0, &c->num.t[0].c, &c->den.t[0].c);
    bool ok = mpq_sgn(r0.val) > 0 && rational_root(&r0, q, &root);
    if (!ok) f->why = mpq_sgn(r0.val) < 0 ? CF_NOT_REAL : "a fractional power of a constant that is not a perfect power";
    long m = 0;
    char e = 0;
    for (int k = 0; k < f->n; k++) if (f->sym[k].kind == CF_EXP) e = f->sym[k].letter;
    for (int v = 0; v < MP_VARS && ok; v++) {
        int up = c->num.t[0].e[v], down = c->den.t[0].e[v];
        if (!up && !down) continue;
        if ('a' + v != e) { ok = false; f->why = "a fractional power of a constant outside the field"; }
        m = up - down;
    }
    if (ok && m) {                                      // E^(m·p/q) = exp(g·m·p/q): a multiple of the base?
        Rational x = rat_from_si(m * p, q);
        rat_mul(&x, &x, &f->exp_base);
        long k;
        ok = multiple_of(f, &f->exp_base, &x, &k);
        if (ok) {
            Rational rp;
            rat_init(&rp);
            rat_pow_int(&rp, &root, (int)p);
            PFrac a = from_rational(&rp), b = cf_letter_power(e, k);
            *out = pq_mul(&a, &b);
            pq_free(&a); pq_free(&b);
            rat_clear(&rp);
        }
        rat_clear(&x);
    } else if (ok) {
        Rational rp;
        rat_init(&rp);
        rat_pow_int(&rp, &root, (int)p);
        *out = from_rational(&rp);
        rat_clear(&rp);
    }
    rat_clear(&r0); rat_clear(&root);
    return ok;
}

// --- bounds and signs ---

typedef struct { Rational lo, hi; } Interval;

static void iv_init(Interval* x) { rat_init(&x->lo); rat_init(&x->hi); }
static void iv_clear(Interval* x) { rat_clear(&x->lo); rat_clear(&x->hi); }

// the sums Σ term_k of a series whose terms past some k shrink below 2^-bits: the partial sum and the last term's
// size as the error (alternating series, or positive ones whose rest is at most the next term times 2)
static Rational pow2_neg(long bits) {
    Rational r = rat_from_si(1, 1);
    mpz_mul_2exp(mpq_denref(r.val), mpq_denref(r.val), (mp_bitcnt_t)bits);
    return r;
}

// exp(y) for a rational y: Taylor at |y| (terms past k > 2|y| at most half the one before: the rest <= 2·term)
static void exp_bounds(const Rational* y, long bits, Interval* out) {
    Rational a, term, sum, eps = pow2_neg(bits), k;
    rat_init(&a); rat_init(&k);
    rat_abs(&a, y);
    term = rat_from_si(1, 1); sum = rat_from_si(1, 1);
    for (long n = 1; ; n++) {
        rat_mul(&term, &term, &a);
        Rational nn = rat_from_si(n, 1);
        rat_div(&term, &term, &nn);
        rat_clear(&nn);
        rat_add(&sum, &sum, &term);
        Rational limit = rat_from_si(2 * n, 1);
        bool past = rat_cmp(&limit, &a) > 0 && rat_cmp(&term, &eps) < 0;
        rat_clear(&limit);
        if (past) break;
    }
    Rational err;
    rat_init(&err);
    rat_add(&err, &term, &term);
    rat_sub(&out->lo, &sum, &err);
    rat_add(&out->hi, &sum, &err);
    if (rat_is_negative(y)) {                           // exp(−a) = 1/exp(a), the ends swapped
        Rational one = rat_from_si(1, 1), lo, hi;
        rat_init(&lo); rat_init(&hi);
        rat_div(&lo, &one, &out->hi);
        rat_div(&hi, &one, &out->lo);
        rat_set(&out->lo, &lo); rat_set(&out->hi, &hi);
        rat_clear(&one); rat_clear(&lo); rat_clear(&hi);
    }
    rat_clear(&a); rat_clear(&term); rat_clear(&sum); rat_clear(&eps); rat_clear(&k); rat_clear(&err);
}

// atan(z) for 0 < z <= 1/2 (alternating series) or atanh(z) (positive terms, rest <= term·4/3 for z <= 1/2)
static void arc_bounds(const Rational* z, bool hyperbolic, long bits, Interval* out) {
    Rational z2, power, term, sum, eps = pow2_neg(bits);
    rat_init(&z2); rat_init(&term);
    rat_mul(&z2, z, z);
    rat_init(&power); rat_set(&power, z);
    rat_init(&sum); rat_set(&sum, z);
    for (long n = 1; ; n++) {
        rat_mul(&power, &power, &z2);
        Rational d = rat_from_si(2 * n + 1, 1);
        rat_div(&term, &power, &d);
        rat_clear(&d);
        if (!hyperbolic && (n % 2)) rat_sub(&sum, &sum, &term); else rat_add(&sum, &sum, &term);
        if (rat_cmp(&term, &eps) < 0) break;
    }
    Rational err;
    rat_init(&err);
    rat_add(&err, &term, &term);
    rat_sub(&out->lo, &sum, &err);
    rat_add(&out->hi, &sum, &err);
    rat_clear(&z2); rat_clear(&power); rat_clear(&term); rat_clear(&sum); rat_clear(&eps); rat_clear(&err);
}

// k·[a, b] for a positive or negative rational k
static void iv_scale(Interval* x, const Rational* k) {
    rat_mul(&x->lo, &x->lo, k);
    rat_mul(&x->hi, &x->hi, k);
    if (rat_is_negative(k)) { Rational t; rat_init(&t); rat_set(&t, &x->lo); rat_set(&x->lo, &x->hi); rat_set(&x->hi, &t); rat_clear(&t); }
}

static void iv_add(Interval* x, const Interval* y) { rat_add(&x->lo, &x->lo, &y->lo); rat_add(&x->hi, &x->hi, &y->hi); }

// π = 16·atan(1/5) − 4·atan(1/239) (Machin)
static void pi_bounds(long bits, Interval* out) {
    Rational a = rat_from_si(1, 5), b = rat_from_si(1, 239), k16 = rat_from_si(16, 1), km4 = rat_from_si(-4, 1);
    Interval x, y;
    iv_init(&x); iv_init(&y);
    arc_bounds(&a, false, bits + 8, &x);
    arc_bounds(&b, false, bits + 8, &y);
    iv_scale(&x, &k16); iv_scale(&y, &km4);
    iv_add(&x, &y);
    rat_set(&out->lo, &x.lo); rat_set(&out->hi, &x.hi);
    iv_clear(&x); iv_clear(&y);
    rat_clear(&a); rat_clear(&b); rat_clear(&k16); rat_clear(&km4);
}

// ln p = k·ln 2 + ln(p/2^k), p/2^k in [1, 2); ln m = 2·atanh((m − 1)/(m + 1)), ln 2 = 2·atanh(1/3)
static void ln_bounds(long p, long bits, Interval* out) {
    long k = 0;
    while ((1L << (k + 1)) <= p) k++;
    Rational third = rat_from_si(1, 3), two = rat_from_si(2, 1), kk = rat_from_si(k, 1);
    Interval l2, rest;
    iv_init(&l2); iv_init(&rest);
    arc_bounds(&third, true, bits + 8, &l2);
    iv_scale(&l2, &two);
    Rational z = rat_from_si(p - (1L << k), p + (1L << k));
    if (rat_is_zero(&z)) { rat_set_si(&rest.lo, 0, 1); rat_set_si(&rest.hi, 0, 1); }
    else { arc_bounds(&z, true, bits + 8, &rest); iv_scale(&rest, &two); }
    iv_scale(&l2, &kk);
    iv_add(&l2, &rest);
    rat_set(&out->lo, &l2.lo); rat_set(&out->hi, &l2.hi);
    iv_clear(&l2); iv_clear(&rest);
    rat_clear(&third); rat_clear(&two); rat_clear(&kk); rat_clear(&z);
}

// sin y and cos y by Taylor (alternating once the terms shrink: the error the next term past |y|)
static void sin_cos_bounds(const Rational* y, long bits, Interval* s, Interval* c) {
    Rational term = rat_from_si(1, 1), sum_s, sum_c, eps = pow2_neg(bits), last_s, last_c;
    rat_init(&sum_s); rat_init(&last_s); rat_init(&last_c);
    sum_c = rat_from_si(1, 1);
    rat_set_si(&last_c, 1, 1);
    for (long n = 1; ; n++) {
        rat_mul(&term, &term, y);
        Rational nn = rat_from_si(n, 1);
        rat_div(&term, &term, &nn);
        rat_clear(&nn);
        Rational a;
        rat_init(&a);
        rat_abs(&a, &term);
        bool plus = (n / 2) % 2 == 0;                   // y, −y²/2, −y³/6, y⁴/24, ...
        if (n % 2) { if (plus) rat_add(&sum_s, &sum_s, &term); else rat_sub(&sum_s, &sum_s, &term); rat_set(&last_s, &a); }
        else { if (plus) rat_add(&sum_c, &sum_c, &term); else rat_sub(&sum_c, &sum_c, &term); rat_set(&last_c, &a); }
        Rational ny = rat_from_si(n, 1), ay;
        rat_init(&ay);
        rat_abs(&ay, y);
        bool done = rat_cmp(&ny, &ay) > 0 && rat_cmp(&a, &eps) < 0 && n > 3;
        rat_clear(&ny); rat_clear(&ay); rat_clear(&a);
        if (done) break;
    }
    Rational es, ec;
    rat_init(&es); rat_init(&ec);
    rat_add(&es, &last_s, &eps); rat_add(&ec, &last_c, &eps);
    rat_sub(&s->lo, &sum_s, &es); rat_add(&s->hi, &sum_s, &es);
    rat_sub(&c->lo, &sum_c, &ec); rat_add(&c->hi, &sum_c, &ec);
    rat_clear(&term); rat_clear(&sum_s); rat_clear(&sum_c); rat_clear(&eps); rat_clear(&last_s); rat_clear(&last_c);
    rat_clear(&es); rat_clear(&ec);
}

// [a, b]·[c, d]
static void iv_mul(Interval* out, const Interval* x, const Interval* y) {
    Rational p[4];
    for (int k = 0; k < 4; k++) rat_init(&p[k]);
    rat_mul(&p[0], &x->lo, &y->lo); rat_mul(&p[1], &x->lo, &y->hi); rat_mul(&p[2], &x->hi, &y->lo); rat_mul(&p[3], &x->hi, &y->hi);
    int lo = 0, hi = 0;
    for (int k = 1; k < 4; k++) { if (rat_cmp(&p[k], &p[lo]) < 0) lo = k; if (rat_cmp(&p[k], &p[hi]) > 0) hi = k; }
    rat_set(&out->lo, &p[lo]); rat_set(&out->hi, &p[hi]);
    for (int k = 0; k < 4; k++) rat_clear(&p[k]);
}

// the bounds of a letter's constant; false when they cannot be found (tan with cos(θ/2) not away from 0)
static bool letter_bounds(const ConstField* f, const ConstSymbol* s, long bits, Interval* out) {
    switch (s->kind) {
        case CF_EXP: exp_bounds(&f->exp_base, bits, out); return true;
        case CF_PI: pi_bounds(bits, out); return true;
        case CF_LN: ln_bounds(s->prime, bits, out); return true;
        case CF_ATOM: return false;
        case CF_TAN: {
            Rational half = rat_from_si(1, 2), y;
            rat_init(&y);
            rat_mul(&y, &f->angle_base, &half);
            Interval si, co;
            iv_init(&si); iv_init(&co);
            sin_cos_bounds(&y, bits + 8, &si, &co);
            bool ok = rat_is_negative(&co.hi) || mpq_sgn(co.lo.val) > 0;
            if (ok) {                                   // sin/cos with cos of one sign
                Interval inv;
                iv_init(&inv);
                Rational one = rat_from_si(1, 1);
                rat_div(&inv.lo, &one, &co.hi); rat_div(&inv.hi, &one, &co.lo);
                iv_mul(out, &si, &inv);
                rat_clear(&one); iv_clear(&inv);
            }
            iv_clear(&si); iv_clear(&co);
            rat_clear(&half); rat_clear(&y);
            return ok;
        }
    }
    return false;
}

// a polynomial's values over the letters' boxes
static void poly_interval(const MPoly* p, const Interval* box, Interval* out) {
    rat_set_si(&out->lo, 0, 1); rat_set_si(&out->hi, 0, 1);
    Interval t, next;
    iv_init(&t); iv_init(&next);
    for (int k = 0; k < p->n; k++) {
        rat_set(&t.lo, &p->t[k].c); rat_set(&t.hi, &p->t[k].c);
        for (int v = 0; v < MP_VARS; v++)
            for (int j = 0; j < p->t[k].e[v]; j++) { iv_mul(&next, &t, &box[v]); rat_set(&t.lo, &next.lo); rat_set(&t.hi, &next.hi); }
        iv_add(out, &t);
    }
    iv_clear(&t); iv_clear(&next);
}

// the sign of an interval: ±1, or 0 when it holds 0
static int iv_sign(const Interval* x) {
    if (mpq_sgn(x->lo.val) > 0) return 1;
    if (mpq_sgn(x->hi.val) < 0) return -1;
    return 0;
}

int cf_sign(const ConstField* f, const PFrac* c) {
    if (pq_is_zero(c)) return 0;
    if (f->lower && cf_has_lower(f, c)) return lower_sign(f, c);
    for (long bits = 64; bits <= 4096; bits *= 2) {
        Interval box[MP_VARS], num, den;
        bool ok = true;
        for (int v = 0; v < MP_VARS; v++) { iv_init(&box[v]); }
        for (int k = 0; k < f->n && ok; k++)            // atoms are not in c (cf_has_lower)
            if (f->sym[k].kind != CF_ATOM) ok = letter_bounds(f, &f->sym[k], bits, &box[f->sym[k].letter - 'a']);
        iv_init(&num); iv_init(&den);
        int s = 2;
        if (ok) {
            poly_interval(&c->num, box, &num);
            poly_interval(&c->den, box, &den);
            int a = iv_sign(&num), b = iv_sign(&den);
            if (a && b) s = a * b;
        }
        for (int v = 0; v < MP_VARS; v++) iv_clear(&box[v]);
        iv_clear(&num); iv_clear(&den);
        if (s != 2) return s;
    }
    return 2;
}

// --- back to expressions ---

static Expr* letter_expr(const ConstField* f, const ConstSymbol* s) {
    switch (s->kind) {
        case CF_EXP: return create_exp(create_const_rat(&f->exp_base));
        case CF_PI: return create_pi();
        case CF_LN: return create_ln(create_const(s->prime));
        case CF_ATOM: return lower_atom_expr(f, s);
        case CF_TAN: {
            Rational half = rat_from_si(1, 2), y;
            rat_init(&y);
            rat_mul(&y, &f->angle_base, &half);
            Expr* out = create_div(create_sin(create_const_rat(&y)), create_cos(create_const_rat(&y)));
            rat_clear(&half); rat_clear(&y);
            return out;
        }
    }
    return create_const(0);
}

// Σ c·Π letter^k with each letter's constant
static Expr* poly_expr(const ConstField* f, const MPoly* p) {
    Expr* sum = NULL;
    for (int k = 0; k < p->n; k++) {
        Rational a;
        rat_init(&a);
        rat_abs(&a, &p->t[k].c);
        Expr* term = rat_is_one(&a) ? NULL : create_const_rat(&a);
        for (int v = 0; v < MP_VARS; v++) {
            int e = p->t[k].e[v];
            const ConstSymbol* s = e ? symbol_of(f, (char)('a' + v)) : NULL;
            if (!s && !(e && 'a' + v == 'x')) continue;
            Expr* l = s ? letter_expr(f, s) : create_var("x");
            if (e > 1) l = create_pow(l, create_const(e));
            term = term ? create_mul(term, l) : l;
        }
        bool negative = rat_is_negative(&p->t[k].c);
        if (!term && negative && !sum) { rat_clear(&a); sum = create_const_rat(&p->t[k].c); continue; }   // −1/6, not −(1/6)
        if (!term) term = create_const(1);
        if (!sum) sum = negative ? create_neg(term) : term;
        else sum = negative ? create_sub(sum, term) : create_add(sum, term);
        rat_clear(&a);
    }
    return sum ? sum : create_const(0);
}

Expr* cf_expr(const ConstField* f, const PFrac* c) {
    Expr* num = poly_expr(f, &c->num);
    if (mv_is_const(&c->den) && rat_is_one(&c->den.t[0].c)) return num;
    return create_div(num, poly_expr(f, &c->den));
}
