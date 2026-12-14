// Rational functions in x and the parameters (see pfrac.h): arithmetic on reduced fractions with Henrici's smaller
// gcds (products: gcd(p, s) and gcd(r, q); sums: only gcd(b, d) and the numerator's gcd with it; powers: none), and
// printing grouped by powers of x.
#include "pfrac.h"
#include "strbuf.h"
#include <stdlib.h>

PFrac pq_from_mp(MPoly num) { return (PFrac){ num, mv_const_si(1) }; }

// num/den for coprime num and den ≠ 0, normalized: den primitive with a positive leading coefficient (both taken)
static PFrac normalized(MPoly num, MPoly den) {
    if (mv_is_zero(&num)) { mv_free(&den); return pq_from_mp(num); }
    Rational unit;
    rat_init(&unit);
    MPoly dp = mv_primitive(&den, &unit);              // den = unit·dp: num/unit over dp
    mpq_inv(unit.val, unit.val);
    MPoly np = mv_scale(&num, &unit);
    rat_clear(&unit);
    mv_free(&num); mv_free(&den);
    return (PFrac){ np, dp };
}

// a/g for a factor g of a
static MPoly divided(const MPoly* a, const MPoly* g) {
    MPoly q = mv_zero();
    mv_divexact(a, g, &q);
    return q;
}

bool pq_make(MPoly num, MPoly den, PFrac* out) {
    if (mv_is_zero(&den)) { mv_free(&num); mv_free(&den); return false; }
    if (mv_is_zero(&num)) { mv_free(&den); *out = pq_from_mp(num); return true; }
    MPoly g = mv_gcd(&num, &den), n = divided(&num, &g), d = divided(&den, &g);
    mv_free(&g); mv_free(&num); mv_free(&den);
    *out = normalized(n, d);
    return true;
}

PFrac pq_coprime(MPoly num, MPoly den) { return normalized(num, den); }

PFrac pq_const_si(long c) { return pq_from_mp(mv_const_si(c)); }
PFrac pq_copy(const PFrac* a) { return (PFrac){ mv_copy(&a->num), mv_copy(&a->den) }; }
void pq_free(PFrac* a) { mv_free(&a->num); mv_free(&a->den); }

bool pq_is_zero(const PFrac* a) { return mv_is_zero(&a->num); }
bool pq_has_params(const PFrac* a) { return mv_has_params(&a->num) || mv_has_params(&a->den); }
bool pq_has_x(const PFrac* a) { return mv_degree(&a->num, 'x') > 0 || mv_degree(&a->den, 'x') > 0; }
bool pq_eq(const PFrac* a, const PFrac* b) { return mv_eq(&a->num, &b->num) && mv_eq(&a->den, &b->den); }

// num/den with den ≠ 0 known (a product of denominators)
static PFrac made(MPoly num, MPoly den) {
    PFrac out;
    pq_make(num, den, &out);
    return out;
}

// Henrici's sum: with g = gcd(b, d), a/b ± c/d = (a·(d/g) ± c·(b/g)) / (b·(d/g)), whose only common factors lie in g
PFrac pq_add(const PFrac* a, const PFrac* b, int sign) {
    MPoly g = mv_gcd(&a->den, &b->den), bd = divided(&b->den, &g), ad = divided(&a->den, &g);
    MPoly l = mv_mul(&a->num, &bd), r = mv_mul(&b->num, &ad), num = mv_add(&l, &r, sign), den = mv_mul(&a->den, &bd);
    MPoly h = mv_gcd(&num, &g), n = divided(&num, &h), d = divided(&den, &h);
    mv_free(&g); mv_free(&bd); mv_free(&ad); mv_free(&l); mv_free(&r); mv_free(&num); mv_free(&den); mv_free(&h);
    return normalized(n, d);
}

// (p/q)·(r/s) for reduced factors: only p with s and r with q can share factors (the smaller gcds of Henrici)
static PFrac product(const MPoly* parts[4]) {
    const MPoly *p = parts[0], *q = parts[1], *r = parts[2], *s = parts[3];
    MPoly g1 = mv_gcd(p, s), g2 = mv_gcd(r, q);
    MPoly p1 = divided(p, &g1), s1 = divided(s, &g1), r1 = divided(r, &g2), q1 = divided(q, &g2);
    MPoly num = mv_mul(&p1, &r1), den = mv_mul(&q1, &s1);
    mv_free(&g1); mv_free(&g2); mv_free(&p1); mv_free(&s1); mv_free(&r1); mv_free(&q1);
    return normalized(num, den);
}

PFrac pq_mul(const PFrac* a, const PFrac* b) {
    return product((const MPoly*[4]){ &a->num, &a->den, &b->num, &b->den });
}

bool pq_div(const PFrac* a, const PFrac* b, PFrac* out) {
    if (pq_is_zero(b)) return false;
    *out = product((const MPoly*[4]){ &a->num, &a->den, &b->den, &b->num });
    return true;
}

// a power of a reduced fraction is reduced: no gcd
bool pq_pow(const PFrac* a, long k, PFrac* out) {
    if (k < 0 && pq_is_zero(a)) return false;
    unsigned long m = (unsigned long)(k < 0 ? -k : k);
    MPoly n = mv_pow(&a->num, (unsigned)m), d = mv_pow(&a->den, (unsigned)m);
    *out = k < 0 ? normalized(d, n) : normalized(n, d);
    return true;
}

// (n'·(d/g) − n·(d'/g)) / (d·(d/g)) with g = gcd(d, d'): reduced already (each factor p^k of d becomes p^(k+1), and
// the numerator is −n·(d'/g) ≠ 0 mod p), so only the small gcd(d, d') is computed
PFrac pq_derivative(const PFrac* a, char letter) {
    MPoly dn = mv_derivative(&a->num, letter), dd = mv_derivative(&a->den, letter), g = mv_gcd(&a->den, &dd);
    MPoly d_g = mv_zero(), dd_g = mv_zero();
    mv_divexact(&a->den, &g, &d_g);
    mv_divexact(&dd, &g, &dd_g);
    MPoly l = mv_mul(&dn, &d_g), r = mv_mul(&a->num, &dd_g), num = mv_add(&l, &r, -1), den = mv_mul(&a->den, &d_g);
    mv_free(&dn); mv_free(&dd); mv_free(&g); mv_free(&d_g); mv_free(&dd_g); mv_free(&l); mv_free(&r);
    return made(num, den);
}

// --- printing ---

static const char LETTERS[] = "abcdfghjklmnopqrstuvwyz";

// "a^2*b" for the parameters of t, then x^k when with_x; "" for none
static void emit_monomial(StrBuf* sb, const MTerm* t, bool with_x) {
    bool first = true;
    for (const char* p = LETTERS; *p; p++) {
        int k = t->e[*p - 'a'];
        if (!k) continue;
        sb_appendf(sb, first ? "%c" : "*%c", *p);
        if (k > 1) sb_appendf(sb, "^%d", k);
        first = false;
    }
    int k = t->e['x' - 'a'];
    if (!with_x || !k) return;
    sb_append(sb, first ? "x" : "*x");
    if (k > 1) sb_appendf(sb, "^%d", k);
}

static bool has_letters(const MTerm* t, bool with_x) {
    for (int k = 0; k < MP_VARS; k++) if (t->e[k] && (with_x || k != 'x' - 'a')) return true;
    return false;
}

// |c|·monomial, the sign left to the caller
static void emit_term(StrBuf* sb, const MTerm* t, bool with_x) {
    Rational m;
    rat_init(&m);
    rat_abs(&m, &t->c);
    bool letters = has_letters(t, with_x);
    if (!letters || !rat_is_one(&m)) sb_append_owned(sb, rat_to_string(&m));
    if (letters && !rat_is_one(&m)) sb_append(sb, "*");
    emit_monomial(sb, t, with_x);
    rat_clear(&m);
}

// " + " or " - " (or "-" first) before a term with coefficient c
static void emit_sign(StrBuf* sb, const Rational* c, bool first) {
    if (first) { if (rat_is_negative(c)) sb_append(sb, "-"); }
    else sb_append(sb, rat_is_negative(c) ? " - " : " + ");
}

// the terms a.t[lo .. hi): one power of x
typedef struct {
    const MPoly* a;
    int lo, hi;
} Group;

// g's terms without x, as a sum (its first sign as the first of a sum when opening); a sum starting with a negative
// term starts with its first positive one instead (b^2 - 4*a*c, not -4*a*c + b^2)
static void emit_sum(StrBuf* sb, const Group* g, bool opening) {
    const MTerm* t = g->a->t;
    int first = g->lo;
    while (first < g->hi && rat_is_negative(&t[first].c)) first++;
    if (first == g->hi) first = g->lo;
    emit_sign(sb, &t[first].c, opening);
    emit_term(sb, &t[first], false);
    for (int i = g->lo; i < g->hi; i++) {
        if (i == first) continue;
        emit_sign(sb, &t[i].c, false);
        emit_term(sb, &t[i], false);
    }
}

// one power of x: a single term or the constant terms as they are, several as (sum)*x^k
static void emit_group(StrBuf* sb, const Group* g) {
    const MTerm* first = &g->a->t[g->lo];
    int k = first->e['x' - 'a'];
    if (g->hi - g->lo == 1) { emit_sign(sb, &first->c, g->lo == 0); emit_term(sb, first, true); return; }
    if (k == 0) { emit_sum(sb, g, g->lo == 0); return; }
    if (g->lo > 0) sb_append(sb, " + ");
    sb_append(sb, "(");
    emit_sum(sb, g, true);
    sb_append(sb, k == 1 ? ")*x" : ")*x^");
    if (k > 1) sb_appendf(sb, "%d", k);
}

static void emit_mpoly(StrBuf* sb, const MPoly* a) {
    if (mv_is_zero(a)) { sb_append(sb, "0"); return; }
    for (int lo = 0, hi; lo < a->n; lo = hi) {
        for (hi = lo + 1; hi < a->n && a->t[hi].e['x' - 'a'] == a->t[lo].e['x' - 'a']; hi++) {}
        emit_group(sb, &(Group){ a, lo, hi });
    }
}

// a single letter or integer, which needs no parentheses as a divisor (x / 1/2 would read as x/1/2)
static bool atomic(const MPoly* a) {
    bool integer = a->n == 1 && mpz_cmp_ui(mpq_denref(a->t[0].c.val), 1) == 0;
    if (a->n != 1 || !rat_is_one(&a->t[0].c)) return integer && !has_letters(&a->t[0], true);
    int letters = 0;
    for (int k = 0; k < MP_VARS; k++) letters += a->t[0].e[k] > 0 ? (a->t[0].e[k] > 1 ? 2 : 1) : 0;
    return letters <= 1;
}

bool pq_is_atomic(const PFrac* a) { return mv_is_const(&a->den) && rat_is_one(&a->den.t[0].c) && atomic(&a->num); }

// one letter to a power, coefficient 1
static bool one_power(const MPoly* m) {
    if (m->n != 1 || !rat_is_one(&m->t[0].c)) return false;
    int letters = 0;
    for (int k = 0; k < MP_VARS; k++) letters += m->t[0].e[k] > 0;
    return letters == 1;
}

bool pq_is_power(const PFrac* a) { return mv_is_const(&a->den) && rat_is_one(&a->den.t[0].c) && one_power(&a->num); }

char* pq_to_string(const PFrac* a) {
    StrBuf sb = sb_new();
    bool over = !mv_is_const(&a->den), wrap_num = over && a->num.n > 1, wrap_den = !atomic(&a->den) && !one_power(&a->den);
    if (wrap_num) sb_append(&sb, "(");
    emit_mpoly(&sb, &a->num);
    if (wrap_num) sb_append(&sb, ")");
    if (!over) return sb_finish(&sb);
    sb_append(&sb, wrap_den ? " / (" : " / ");
    emit_mpoly(&sb, &a->den);
    if (wrap_den) sb_append(&sb, ")");
    return sb_finish(&sb);
}

PFrac pq_square_part(const PFrac* a) {
    PFrac s;
    pq_make(mv_square_part(&a->num), mv_square_part(&a->den), &s);
    return s;
}
