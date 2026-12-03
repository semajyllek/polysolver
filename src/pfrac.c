// Rational functions in x and the parameters (see pfrac.h): arithmetic with the reduction by the gcd after each
// step, and printing grouped by powers of x.
#include "pfrac.h"
#include "strbuf.h"
#include <stdlib.h>

PFrac pq_from_mp(MPoly num) { return (PFrac){ num, mv_const_si(1) }; }

bool pq_make(MPoly num, MPoly den, PFrac* out) {
    if (mv_is_zero(&den)) { mv_free(&num); mv_free(&den); return false; }
    if (mv_is_zero(&num)) { mv_free(&den); *out = pq_from_mp(num); return true; }
    MPoly g = mv_gcd(&num, &den), n = mv_zero(), d = mv_zero();
    mv_divexact(&num, &g, &n);
    mv_divexact(&den, &g, &d);
    Rational unit;
    rat_init(&unit);
    MPoly dp = mv_primitive(&d, &unit);                // den = unit·dp: num/unit over dp
    mpq_inv(unit.val, unit.val);
    MPoly np = mv_scale(&n, &unit);
    rat_clear(&unit);
    mv_free(&g); mv_free(&n); mv_free(&d); mv_free(&num); mv_free(&den);
    *out = (PFrac){ np, dp };
    return true;
}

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

PFrac pq_add(const PFrac* a, const PFrac* b, int sign) {
    MPoly l = mv_mul(&a->num, &b->den), r = mv_mul(&b->num, &a->den);
    MPoly num = mv_add(&l, &r, sign);
    mv_free(&l); mv_free(&r);
    return made(num, mv_mul(&a->den, &b->den));
}

PFrac pq_mul(const PFrac* a, const PFrac* b) {
    return made(mv_mul(&a->num, &b->num), mv_mul(&a->den, &b->den));
}

bool pq_div(const PFrac* a, const PFrac* b, PFrac* out) {
    if (pq_is_zero(b)) return false;
    *out = made(mv_mul(&a->num, &b->den), mv_mul(&a->den, &b->num));
    return true;
}

bool pq_pow(const PFrac* a, long k, PFrac* out) {
    if (k < 0 && pq_is_zero(a)) return false;
    unsigned long m = (unsigned long)(k < 0 ? -k : k);
    MPoly n = mv_pow(&a->num, (unsigned)m), d = mv_pow(&a->den, (unsigned)m);
    *out = k < 0 ? made(d, n) : made(n, d);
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

// a single letter or number, which needs no parentheses as a divisor
static bool atomic(const MPoly* a) {
    if (a->n != 1 || !rat_is_one(&a->t[0].c)) return a->n == 1 && !has_letters(&a->t[0], true);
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
