// The cases and conditions of an integral with parameters (paramint.h): signs decided from the assumptions where
// every term agrees, conditions p ≠ 0 made readable (letters split off, repeated factors dropped), and the cases
// enumerated over the undecided signs.
#include "paramint.h"
#include "pfrac.h"
#include "strbuf.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_KEYS = 3 };                                  // at most 2^3 cases

static const ParamAssumptions NOTHING_ASSUMED = { { 0 } };

// --- signs ---

// the sign of one term under the assumptions: ±1, or 0 when a letter of odd power has no assumed sign; *strict
// cleared when a letter of even power has none (the term can then be 0)
static int term_sign(const MTerm* t, const ParamAssumptions* assume, bool* strict) {
    int s = rat_is_negative(&t->c) ? -1 : 1;
    *strict = true;
    for (int k = 0; k < MP_VARS; k++) {
        if (!t->e[k]) continue;
        int known = assume->sign[k];
        if (!known && t->e[k] % 2) return 0;
        if (!known) *strict = false;
        else if (t->e[k] % 2) s *= known;
    }
    return s;
}

int param_sign(const MPoly* p, const ParamAssumptions* assume, bool* strict) {
    const ParamAssumptions* a = assume ? assume : &NOTHING_ASSUMED;
    int s = 0;
    *strict = false;
    for (int i = 0; i < p->n; i++) {                   // every term must have the same sign
        bool term_strict = false;
        int ts = term_sign(&p->t[i], a, &term_strict);
        if (!ts || (s && ts != s)) { *strict = false; return 0; }
        s = ts;
        if (term_strict) *strict = true;               // one term that cannot vanish keeps the sum away from 0
    }
    return s;
}

// --- conditions ---

// p without repeated factors: p / gcd(p, ∂p/∂l for every letter l), normalized (mv_primitive)
static MPoly radical(const MPoly* p) {
    MPoly g = mv_copy(p);
    for (char l = 'a'; l <= 'z'; l++) {
        if (mv_degree(p, l) < 1) continue;
        MPoly d = mv_derivative(p, l), h = mv_gcd(&g, &d);
        mv_free(&d); mv_free(&g);
        g = h;
    }
    MPoly q = mv_zero(), out;
    mv_divexact(p, &g, &q);
    Rational unit;
    rat_init(&unit);
    out = mv_primitive(&q, &unit);
    rat_clear(&unit);
    mv_free(&g); mv_free(&q);
    return out;
}

// p ≠ 0 recorded once, unless the assumptions already make it nonzero (p taken)
static void add_condition(ParamAnswer* a, MPoly p) {
    bool strict = false;
    param_sign(&p, a->assume, &strict);
    bool known = mv_is_const(&p) || strict;
    for (int i = 0; i < a->n_nonzero && !known; i++) known = mv_eq(&a->nonzero[i], &p);
    if (known) { mv_free(&p); return; }
    a->nonzero = realloc(a->nonzero, (size_t)(a->n_nonzero + 1) * sizeof(MPoly));
    a->nonzero[a->n_nonzero++] = p;
}

// the lowest power of letter l in every term of p
static int common_power(const MPoly* p, char l) {
    int k = p->n ? p->t[0].e[l - 'a'] : 0;
    for (int i = 1; i < p->n; i++) if (p->t[i].e[l - 'a'] < k) k = p->t[i].e[l - 'a'];
    return k;
}

void answer_nonzero(ParamAnswer* a, const MPoly* p) {
    MPoly rest = mv_copy(p);
    for (char l = 'a'; l <= 'z'; l++) {                // a letter dividing every term is a condition of its own
        if (l == 'x' || !mv_is_letter(l) || common_power(&rest, l) == 0) continue;
        MPoly v = mv_var(l), power = mv_pow(&v, (unsigned)common_power(&rest, l)), q = mv_zero();
        mv_divexact(&rest, &power, &q);
        mv_free(&rest); mv_free(&power);
        rest = q;
        add_condition(a, v);
    }
    if (!mv_is_const(&rest)) add_condition(a, radical(&rest));
    mv_free(&rest);
}

// --- the answer under construction ---

void answer_add(ParamAnswer* a, Expr* term) { a->common = expr_append_sum(a->common, term); }

void answer_split(ParamAnswer* a, SplitTerm term) {
    a->splits = realloc(a->splits, (size_t)(a->n_splits + 1) * sizeof(SplitTerm));
    a->splits[a->n_splits++] = term;
}

void answer_free(ParamAnswer* a) {
    if (a->common) free_expr(a->common);
    for (int i = 0; i < a->n_splits; i++) {
        mv_free(&a->splits[i].key);
        free_expr(a->splits[i].when_positive); free_expr(a->splits[i].when_negative);
    }
    for (int i = 0; i < a->n_nonzero; i++) mv_free(&a->nonzero[i]);
    free(a->splits); free(a->nonzero);
    *a = (ParamAnswer){ 0 };
}

// the index of key among the first n distinct keys, or -1
static int key_index(const MPoly* keys, int n, const MPoly* key) {
    for (int i = 0; i < n; i++) if (mv_eq(&keys[i], key)) return i;
    return -1;
}

// the distinct keys of an answer
typedef struct {
    MPoly keys[MAX_KEYS];
    int n;
} Keys;

// the answer when the keys have the signs of mask (bit i set: keys[i] < 0)
static Expr* case_answer(const ParamAnswer* a, const Keys* k, unsigned mask) {
    const MPoly* keys = k->keys;
    int n_keys = k->n;
    Expr* sum = a->common ? expr_copy(a->common) : NULL;
    for (int i = 0; i < a->n_splits; i++) {
        int k = key_index(keys, n_keys, &a->splits[i].key);
        const Expr* chosen = (mask >> k) & 1u ? a->splits[i].when_negative : a->splits[i].when_positive;
        sum = expr_append_sum(sum, expr_copy(chosen));
    }
    return sum ? sum : create_const(0);
}

// the case for mask: its signs and answer
static ParamCase make_case(const ParamAnswer* a, const Keys* k, unsigned mask) {
    const MPoly* keys = k->keys;
    int n_keys = k->n;
    ParamCase c = { malloc((size_t)(n_keys > 0 ? n_keys : 1) * sizeof(ParamSign)), n_keys, NULL };
    for (int i = 0; i < n_keys; i++) c.signs[i] = (ParamSign){ mv_copy(&keys[i]), (mask >> i) & 1u ? -1 : 1 };
    c.answer = case_answer(a, k, mask);
    return c;
}

bool answer_cases(ParamAnswer* a, ParamIntegral* out) {
    Keys k = { .n = 0 };
    for (int i = 0; i < a->n_splits; i++) {            // the distinct keys, in order of appearance
        if (key_index(k.keys, k.n, &a->splits[i].key) >= 0) continue;
        if (k.n == MAX_KEYS) { out->reason = "the answer depends on the signs of more than 3 expressions in the parameters (use --assume)"; return false; }
        k.keys[k.n++] = a->splits[i].key;
    }
    out->n_cases = 1 << k.n;
    out->cases = malloc((size_t)out->n_cases * sizeof(ParamCase));
    for (unsigned mask = 0; mask < (unsigned)out->n_cases; mask++) out->cases[mask] = make_case(a, &k, mask);
    out->nonzero = a->nonzero;
    out->n_nonzero = a->n_nonzero;
    a->nonzero = NULL;
    a->n_nonzero = 0;
    return true;
}

void free_param_integral(ParamIntegral* r) {
    for (int i = 0; i < r->n_cases; i++) {
        for (int k = 0; k < r->cases[i].n_signs; k++) mv_free(&r->cases[i].signs[k].poly);
        free(r->cases[i].signs);
        free_expr(r->cases[i].answer);
    }
    for (int i = 0; i < r->n_nonzero; i++) mv_free(&r->nonzero[i]);
    free(r->cases); free(r->nonzero);
    *r = (ParamIntegral){ 0 };
}

// --- text ---

static void append_poly(StrBuf* sb, const MPoly* p) {
    PFrac f = pq_from_mp(mv_copy(p));
    sb_append_owned(sb, pq_to_string(&f));
    pq_free(&f);
}

// "if a > 0 and b < 0: "
static void append_signs(StrBuf* sb, const ParamCase* c) {
    sb_append(sb, "if ");
    for (int k = 0; k < c->n_signs; k++) {
        if (k) sb_append(sb, " and ");
        append_poly(sb, &c->signs[k].poly);
        sb_append(sb, c->signs[k].sign > 0 ? " > 0" : " < 0");
    }
    sb_append(sb, ": ");
}

char* param_integral_to_string(const ParamIntegral* r) {
    StrBuf sb = sb_new();
    for (int i = 0; i < r->n_cases; i++) {
        if (i) sb_append(&sb, "\n");
        if (r->cases[i].n_signs) append_signs(&sb, &r->cases[i]);
        sb_append_owned(&sb, expr_to_string(r->cases[i].answer));
    }
    for (int i = 0; i < r->n_nonzero; i++) {
        sb_append(&sb, i ? ", " : "\nprovided ");
        append_poly(&sb, &r->nonzero[i]);
        sb_append(&sb, " != 0");
    }
    return sb_finish(&sb);
}

// --- assumptions ---

static bool skippable(char c) { return c == ' ' || c == ',' || c == '\t'; }

bool parse_assumptions(const char* text, ParamAssumptions* out, const char** why) {
    *out = NOTHING_ASSUMED;
    const char* s = text;
    for (;;) {
        while (skippable(*s)) s++;
        if (!*s) return true;
        if (strncmp(s, "and ", 4) == 0) { s += 4; continue; }
        char letter = *s++;
        while (skippable(*s)) s++;                       // "a > 0" reads like "a>0"
        char op = *s;
        const char* zero = op ? s + 1 : s;
        while (skippable(*zero)) zero++;
        bool ok = mv_is_letter(letter) && letter != 'x' && (op == '>' || op == '<') && zero[0] == '0' && (!zero[1] || skippable(zero[1]));
        if (!ok) { *why = "assumptions are written like \"a > 0, b < 0\" (one letter other than x, e, i, compared with 0)"; return false; }
        out->sign[letter - 'a'] = op == '>' ? 1 : -1;
        s = zero + 1;
    }
}
