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

void answer_joint(ParamAnswer* a, JointTerm term) {
    a->joints = realloc(a->joints, (size_t)(a->n_joints + 1) * sizeof(JointTerm));
    a->joints[a->n_joints++] = term;
}

// a joint term's keys and forms freed
static void joint_free(JointTerm* j) {
    for (int k = 0; k < j->n_keys; k++) mv_free(&j->keys[k]);
    for (int m = 0; m < (1 << j->n_keys); m++) if (j->forms[m]) free_expr(j->forms[m]);
}

void answer_free(ParamAnswer* a) {
    for (int i = 0; i < a->n_joints; i++) joint_free(&a->joints[i]);
    free(a->joints);
    if (a->common) free_expr(a->common);
    for (int i = 0; i < a->n_splits; i++) {
        mv_free(&a->splits[i].key);
        free_expr(a->splits[i].when_positive); free_expr(a->splits[i].when_negative);
    }
    for (int i = 0; i < a->n_nonzero; i++) mv_free(&a->nonzero[i]);
    free(a->splits); free(a->nonzero);
    *a = (ParamAnswer){ 0 };
}

// e times factor, e taken
static Expr* times_factor(Expr* e, const Expr* factor) { return create_mul(e, expr_copy(factor)); }

void answer_times(ParamAnswer* a, const Expr* factor) {
    if (a->common) a->common = times_factor(a->common, factor);
    for (int i = 0; i < a->n_splits; i++) {
        a->splits[i].when_positive = times_factor(a->splits[i].when_positive, factor);
        a->splits[i].when_negative = times_factor(a->splits[i].when_negative, factor);
    }
    for (int i = 0; i < a->n_joints; i++)
        for (int m = 0; m < (1 << a->joints[i].n_keys); m++)
            if (a->joints[i].forms[m]) a->joints[i].forms[m] = times_factor(a->joints[i].forms[m], factor);
}

void answer_merge(ParamAnswer* a, ParamAnswer* from) {
    if (from->common) answer_add(a, from->common);
    for (int i = 0; i < from->n_splits; i++) answer_split(a, from->splits[i]);
    for (int i = 0; i < from->n_joints; i++) answer_joint(a, from->joints[i]);
    for (int i = 0; i < from->n_nonzero; i++) answer_nonzero(a, &from->nonzero[i]);
    for (int i = 0; i < from->n_nonzero; i++) mv_free(&from->nonzero[i]);
    free(from->splits); free(from->joints); free(from->nonzero);
    *from = (ParamAnswer){ .assume = from->assume };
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

// a joint term's form when the keys have the signs of mask (NULL when that combination is impossible)
static const Expr* joint_form(const JointTerm* j, const Keys* k, unsigned mask) {
    unsigned local = 0;
    for (int i = 0; i < j->n_keys; i++) local |= ((mask >> key_index(k->keys, k->n, &j->keys[i])) & 1u) << i;
    return j->forms[local];
}

// whether every joint term has a form for mask
static bool possible(const ParamAnswer* a, const Keys* k, unsigned mask) {
    for (int i = 0; i < a->n_joints; i++) if (!joint_form(&a->joints[i], k, mask)) return false;
    return true;
}

// the answer when the keys have the signs of mask (bit i set: keys[i] < 0)
static Expr* case_answer(const ParamAnswer* a, const Keys* k, unsigned mask) {
    const MPoly* keys = k->keys;
    int n_keys = k->n;
    Expr* sum = a->common ? expr_copy(a->common) : NULL;
    for (int i = 0; i < a->n_joints; i++) sum = expr_append_sum(sum, expr_copy(joint_form(&a->joints[i], k, mask)));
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

// key added to k unless there; false when k is full
static bool key_added(Keys* k, const MPoly* key) {
    if (key_index(k->keys, k->n, key) >= 0) return true;
    if (k->n == MAX_KEYS) return false;
    k->keys[k->n++] = *key;
    return true;
}

// the conditions p ≠ 0 recorded
typedef struct {
    const MPoly* p;
    int n;
} Recorded;

// whether p ≠ 0 follows from the recorded conditions: every factor of p shared with one (p's gcd with each divided out)
static bool recorded_nonzero(Recorded known, const MPoly* p) {
    MPoly rest = mv_copy(p);
    for (int i = 0; i < known.n && !mv_is_const(&rest); i++) {
        MPoly g = mv_gcd(&rest, &known.p[i]), less;
        while (!mv_is_const(&g) && mv_divexact(&rest, &g, &less)) {   // repeated factors: until none is left
            mv_free(&rest); mv_free(&g);
            rest = less;
            g = mv_gcd(&rest, &known.p[i]);
        }
        mv_free(&g);
    }
    bool all = mv_is_const(&rest);
    mv_free(&rest);
    return all;
}

// key/s² for s² the letters' square part of key when s ≠ 0 is recorded: the same sign wherever the answer holds
static void key_without_squares(MPoly* key, Recorded known) {
    MPoly s = mv_square_part(key), s2 = mv_mul(&s, &s), less;
    if (!mv_is_const(&s) && recorded_nonzero(known, &s) && mv_divexact(key, &s2, &less)) { mv_free(key); *key = less; }
    mv_free(&s); mv_free(&s2);
}

// every split's and joint's key without its letters' squares (keys of one sign then counted once)
static void keys_without_squares(ParamAnswer* a) {
    Recorded known = { a->nonzero, a->n_nonzero };
    for (int i = 0; i < a->n_splits; i++) key_without_squares(&a->splits[i].key, known);
    for (int i = 0; i < a->n_joints; i++)
        for (int j = 0; j < a->joints[i].n_keys; j++) key_without_squares(&a->joints[i].keys[j], known);
}

bool answer_cases(ParamAnswer* a, ParamIntegral* out) {
    Keys k = { .n = 0 };
    bool ok = true;
    keys_without_squares(a);
    for (int i = 0; i < a->n_splits && ok; i++) ok = key_added(&k, &a->splits[i].key);   // in order of appearance
    for (int i = 0; i < a->n_joints && ok; i++)
        for (int j = 0; j < a->joints[i].n_keys && ok; j++) ok = key_added(&k, &a->joints[i].keys[j]);
    if (!ok) { out->reason = "the answer depends on the signs of more than 3 expressions in the parameters (use --assume)"; return false; }
    out->cases = malloc((size_t)(1 << k.n) * sizeof(ParamCase));
    out->n_cases = 0;
    for (unsigned mask = 0; mask < (1u << k.n); mask++)   // impossible sign combinations left out
        if (possible(a, &k, mask)) out->cases[out->n_cases++] = make_case(a, &k, mask);
    out->nonzero = a->nonzero;
    out->n_nonzero = a->n_nonzero;
    a->nonzero = NULL;
    a->n_nonzero = 0;
    return true;
}

// --- cases with equal answers merged ---

// the index in c's signs of p with the sign, −1 when absent
static int sign_index(const ParamCase* c, const MPoly* p, int sign) {
    for (int k = 0; k < c->n_signs; k++) if (c->signs[k].sign == sign && mv_eq(&c->signs[k].poly, p)) return k;
    return -1;
}

// the index in a of the one sign that b has opposite (every other sign shared); −1 otherwise
static int only_difference(const ParamCase* a, const ParamCase* b) {
    if (a->n_signs != b->n_signs) return -1;
    int differing = -1;
    for (int k = 0; k < a->n_signs; k++) {
        if (sign_index(b, &a->signs[k].poly, a->signs[k].sign) >= 0) continue;
        if (differing >= 0 || sign_index(b, &a->signs[k].poly, -a->signs[k].sign) < 0) return -1;
        differing = k;
    }
    return differing;
}

// whether p ≠ 0 follows from a condition of r (one of them a multiple of p)
static bool implied_condition(const ParamIntegral* r, const MPoly* p) {
    for (int i = 0; i < r->n_nonzero; i++) {
        MPoly q;
        if (mv_divexact(&r->nonzero[i], p, &q)) { mv_free(&q); return true; }
    }
    return false;
}

// case j removed from r
static void drop_case(ParamIntegral* r, int j) {
    for (int k = 0; k < r->cases[j].n_signs; k++) mv_free(&r->cases[j].signs[k].poly);
    free(r->cases[j].signs);
    free_expr(r->cases[j].answer);
    for (int i = j + 1; i < r->n_cases; i++) r->cases[i - 1] = r->cases[i];
    r->n_cases--;
}

// cases i and j merged when their answers print alike and their signs differ in one key only: that sign dropped
// from i, j removed, key ≠ 0 added to the conditions unless one implies it; false when they do not qualify
static bool merged_pair(ParamIntegral* r, int i, int j) {
    ParamCase* a = &r->cases[i];
    int k = only_difference(a, &r->cases[j]);
    if (k < 0) return false;
    char *sa = expr_to_string(a->answer), *sb = expr_to_string(r->cases[j].answer);
    bool same = strcmp(sa, sb) == 0;
    free(sa); free(sb);
    if (!same) return false;
    MPoly key = a->signs[k].poly;
    for (int m = k + 1; m < a->n_signs; m++) a->signs[m - 1] = a->signs[m];
    a->n_signs--;
    if (!implied_condition(r, &key) && !mv_is_const(&key)) {
        r->nonzero = realloc(r->nonzero, (size_t)(r->n_nonzero + 1) * sizeof(MPoly));
        r->nonzero[r->n_nonzero++] = key;
    } else mv_free(&key);
    drop_case(r, j);
    return true;
}

// +1 when p equals q, −1 when p equals −q, 0 otherwise
static int same_key(const MPoly* p, const MPoly* q) {
    if (mv_eq(p, q)) return 1;
    MPoly sum = mv_add(p, q, 1);
    bool opposite = mv_is_zero(&sum);
    mv_free(&sum);
    return opposite ? -1 : 0;
}

// a case's repeated signs dropped; false when it asks for one key both positive and negative (it never holds: the
// quadratic path, recursing on a product key such as b·d it cannot assume, splits on it again), also written as
// b > 0 and −b > 0 (keys substituted at a special value), or a number with the wrong sign
static bool consistent_signs(ParamCase* c) {
    int kept = 0;
    for (int k = 0; k < c->n_signs; k++) {
        bool repeat = false, clash = false;
        const MPoly* p = &c->signs[k].poly;
        if (mv_is_const(p)) {                           // a number: true (dropped) or false (the case is impossible)
            int s = mv_is_zero(p) ? 0 : rat_is_negative(&p->t[0].c) ? -1 : 1;
            if (s == c->signs[k].sign) repeat = true; else clash = true;
        }
        for (int m = 0; m < kept; m++) {
            int same = same_key(&c->signs[m].poly, p);
            if (!same) continue;
            if (c->signs[m].sign == same * c->signs[k].sign) repeat = true; else clash = true;
        }
        if (clash) {                                   // the rest freed, the kept ones left for drop_case
            for (int m = k; m < c->n_signs; m++) mv_free(&c->signs[m].poly);
            c->n_signs = kept;
            return false;
        }
        if (repeat) { mv_free(&c->signs[k].poly); continue; }
        c->signs[kept++] = c->signs[k];
    }
    c->n_signs = kept;
    return true;
}

void merge_equal_cases(ParamIntegral* r) {
    Recorded known = { r->nonzero, r->n_nonzero };
    for (int i = 0; i < r->n_cases; i++)                // a^4·c > 0 read c > 0 (a ≠ 0 recorded): repeats and clashes seen
        for (int k = 0; k < r->cases[i].n_signs; k++) key_without_squares(&r->cases[i].signs[k].poly, known);
    for (int i = 0; i < r->n_cases; i++)                // impossible cases dropped, repeated signs merged first
        if (!consistent_signs(&r->cases[i])) { drop_case(r, i); i--; }
    bool changed = true;
    while (changed) {
        changed = false;
        for (int i = 0; i < r->n_cases && !changed; i++)
            for (int j = i + 1; j < r->n_cases && !changed; j++) changed = merged_pair(r, i, j);
    }
}

void free_param_integral(ParamIntegral* r) {
    for (int i = 0; i < r->n_cases; i++) {
        for (int k = 0; k < r->cases[i].n_signs; k++) mv_free(&r->cases[i].signs[k].poly);
        free(r->cases[i].signs);
        free_expr(r->cases[i].answer);
    }
    for (int i = 0; i < r->n_nonzero; i++) mv_free(&r->nonzero[i]);
    for (int i = 0; i < r->n_specials; i++) { mv_free(&r->specials[i].value); free_param_integral(&r->specials[i].integral); }
    free(r->cases); free(r->nonzero); free(r->specials);
    *r = (ParamIntegral){ 0 };
}

// --- text ---

static void append_poly(StrBuf* sb, const MPoly* p) {
    PFrac f = pq_from_mp(mv_copy(p));
    sb_append_owned(sb, pq_to_string(&f));
    pq_free(&f);
}

// " and " between parts after the first
static void and_between(StrBuf* sb) { if (sb->len) sb_append(sb, " and "); }

// the signs of case i: "a > 0 and b < 0"
static void append_signs(StrBuf* sb, const ParamCase* c) {
    for (int k = 0; k < c->n_signs; k++) {
        and_between(sb);
        append_poly(sb, &c->signs[k].poly);
        sb_append(sb, c->signs[k].sign > 0 ? " > 0" : " < 0");
    }
}

// "letter = value"
static void append_equation(StrBuf* sb, const ParamSpecial* sp) {
    and_between(sb);
    sb_appendf(sb, "%c = ", sp->letter);
    append_poly(sb, &sp->value);
}

// the lines being collected
typedef struct {
    ParamLine* lines;
    int n;
} Lines;

// whether the part (len characters) is one of the "&"-separated parts of b, exactly
static bool has_part(const char* b, const char* part, size_t len) {
    for (const char* p = b; *p; ) {
        const char* end = strchr(p, '&');
        size_t n = end ? (size_t)(end - p) : strlen(p);
        if (n == len && strncmp(p, part, len) == 0) return true;
        if (!end) break;
        p = end + 1;
    }
    return false;
}

// whether every "&"-separated part of a is a part of b
static bool parts_within(const char* a, const char* b) {
    for (const char* p = a; *p; ) {
        const char* end = strchr(p, '&');
        size_t n = end ? (size_t)(end - p) : strlen(p);
        if (!has_part(b, p, n)) return false;
        if (!end) break;
        p = end + 1;
    }
    return true;
}

// the condition with " and " written "&"
static char* ampersands(const char* condition) {
    StrBuf sb = sb_new();
    for (const char* c = condition; *c; c++) {
        if (strncmp(c, " and ", 5) == 0) { sb_append(&sb, "&"); c += 4; continue; }
        char one[2] = { *c, 0 };
        sb_append(&sb, one);
    }
    return sb_finish(&sb);
}

// the same condition up to order ("b = 0 and d = 0" and "d = 0 and b = 0")
static bool same_condition(const char* a, const char* b) {
    char *x = ampersands(a), *y = ampersands(b);
    bool same = strlen(x) == strlen(y) && parts_within(x, y) && parts_within(y, x);
    free(x); free(y);
    return same;
}

// a line added (condition taken) unless an earlier one has the same answer under the same condition: special values
// reached in two orders (b = 0 then d = 0, d = 0 then b = 0) print once
static void push_line(Lines* acc, char* condition, const Expr* answer) {
    char* text = expr_to_string(answer);
    for (int i = 0; i < acc->n; i++) {
        char* other = expr_to_string(acc->lines[i].answer);
        bool repeat = strcmp(text, other) == 0 && same_condition(condition, acc->lines[i].condition);
        free(other);
        if (repeat) { free(text); free(condition); return; }
    }
    free(text);
    acc->lines = realloc(acc->lines, (size_t)(acc->n + 1) * sizeof(ParamLine));
    acc->lines[acc->n++] = (ParamLine){ condition, answer };
}

static void collect(const ParamIntegral* r, const char* prefix, Lines* acc);

// whether case c has a strict sign on p (which then is nonzero)
static bool signed_already(const ParamCase* c, const MPoly* p) {
    for (int k = 0; k < c->n_signs; k++) if (mv_eq(&c->signs[k].poly, p)) return true;
    return false;
}

// the cases of r with prefix, then the signs, then the conditions
static void collect_cases(const ParamIntegral* r, const char* prefix, Lines* acc) {
    for (int i = 0; i < r->n_cases; i++) {
        StrBuf sb = sb_new();
        sb_append(&sb, prefix);
        append_signs(&sb, &r->cases[i]);
        for (int k = 0; k < r->n_nonzero; k++) {
            if (signed_already(&r->cases[i], &r->nonzero[k])) continue;
            and_between(&sb);
            append_poly(&sb, &r->nonzero[k]);
            sb_append(&sb, " != 0");
        }
        push_line(acc, sb_finish(&sb), r->cases[i].answer);
    }
}

static void collect(const ParamIntegral* r, const char* prefix, Lines* acc) {
    collect_cases(r, prefix, acc);
    for (int i = 0; i < r->n_specials; i++) {
        StrBuf sb = sb_new();
        sb_append(&sb, prefix);
        append_equation(&sb, &r->specials[i]);
        char* sub = sb_finish(&sb);
        collect(&r->specials[i].integral, sub, acc);
        free(sub);
    }
}

int param_lines(const ParamIntegral* r, ParamLine** out) {
    Lines acc = { NULL, 0 };
    collect(r, "", &acc);
    *out = acc.lines;
    return acc.n;
}

void free_param_lines(ParamLine* lines, int n) {
    for (int i = 0; i < n; i++) free(lines[i].condition);
    free(lines);
}

// "if <condition>: <answer>", or the answer alone for no condition
static void append_line(StrBuf* sb, const char* condition, const Expr* answer) {
    if (sb->len) sb_append(sb, "\n");
    if (*condition) sb_appendf(sb, "if %s: ", condition);
    sb_append_owned(sb, expr_to_string(answer));
}

// the special values' lines, each with its full condition
static void append_specials(StrBuf* sb, const ParamIntegral* r) {
    Lines acc = { NULL, 0 };                            // one list, so repeats across special values are dropped
    for (int i = 0; i < r->n_specials; i++) {
        StrBuf pre = sb_new();
        append_equation(&pre, &r->specials[i]);
        char* prefix = sb_finish(&pre);
        collect(&r->specials[i].integral, prefix, &acc);
        free(prefix);
    }
    for (int k = 0; k < acc.n; k++) append_line(sb, acc.lines[k].condition, acc.lines[k].answer);
    free_param_lines(acc.lines, acc.n);
}

char* param_integral_to_string(const ParamIntegral* r) {
    StrBuf sb = sb_new();
    for (int i = 0; i < r->n_cases; i++) {
        StrBuf signs = sb_new();
        append_signs(&signs, &r->cases[i]);
        char* condition = sb_finish(&signs);
        append_line(&sb, condition, r->cases[i].answer);
        free(condition);
    }
    for (int i = 0; i < r->n_nonzero; i++) {
        sb_append(&sb, i ? ", " : "\nprovided ");
        append_poly(&sb, &r->nonzero[i]);
        sb_append(&sb, " != 0");
    }
    append_specials(&sb, r);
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
