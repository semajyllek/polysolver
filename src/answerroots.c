// The root-sign rule: two square roots of one product whose radicands A, B have A/B = R² (or A·B = R²), R rational
// in x, the letters and one trig atom W (tan(u), sin(u) or cos(u)). Then σ = sqrt(A)/(R·sqrt(B)) (or
// sqrt(A)·sqrt(B)/R) is ±1 and locally constant, and an answer odd in sqrt(B) (each term σ·T(sqrt(B)), T odd) equals
// itself with sqrt(B) written sqrt(A)/R (R/sqrt(A)): σ·T(σ·sqrt(A)/R) = σ²·T(sqrt(A)/R). Every part rational in
// W and s = sqrt(A) is then reduced by s² = A to P + s·Q, P and Q written in sin H, cos H (tan(H/2) atoms) or in W:
//   −(t² − 1)·sqrt(−2a/(t² − 1))/sqrt(2a − 2a·t²)·atan(2a·t/(sqrt(a)·sqrt(2a − 2a·t²)))  →  atan(t·sqrt(a + a/cos H)/sqrt(a))
// The identity needs T odd, which the rule does not prove: it is tried only toward the root that occurs more often, and
// the strict numeric check decides (fail closed). It runs by default only (root_signs_written), not among --simplify's rules.
#include "answerrules.h"
#include "answersimp.h"
#include "paramexpr.h"
#include "paramint.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_RADICANDS = 6 };

// the letters of one rewrite: W (the trig atom) as w, sqrt(A) kept as s, sqrt(B) replaced by `replacement`
typedef struct {
    const Expr* atom;           // tan(u) (sin/cos), sin(u) or cos(u); NULL when x appears bare
    char w;
    const Expr* keep;           // sqrt(A)
    char s;
    PFrac square;               // A in the letters
    const PFrac* other;         // B in the letters
    const Expr* replaced;       // sqrt(B)
    Expr* replacement;          // its lettered value, s/R or R/s
    char* text[3];              // the printed atom, sqrt(A) and sqrt(B), compared with nodes of their type only
    bool ok;
} Letters;

static bool same_text(const Expr* a, const Expr* b) {
    char *p = expr_to_string(a), *q = expr_to_string(b);
    bool same = strcmp(p, q) == 0;
    free(p); free(q);
    return same;
}

// whether e is a trig atom: tan(u) as sin/cos, or sin(u), cos(u), with x in u
static bool is_trig_atom(const Expr* e) {
    if (expr_is_tan_ratio(e)) return e->binop.left->type == EXPR_SIN && answer_has_x(e);
    return (e->type == EXPR_SIN || e->type == EXPR_COS) && answer_has_x(e->fn_arg);
}

// the first trig atom of e (a tangent before sin and cos: Rubi's half angles come as tan(H/2))
static const Expr* first_atom(const Expr* e, bool tangent) {
    if (tangent ? expr_is_tan_ratio(e) && is_trig_atom(e) : is_trig_atom(e)) return e;
    if (expr_is_tan_ratio(e)) return NULL;
    const Expr* found = NULL;
    switch (e->type) {
        case EXPR_BINOP: found = first_atom(e->binop.left, tangent); return found ? found : first_atom(e->binop.right, tangent);
        case EXPR_NEG: return first_atom(e->operand, tangent);
        case EXPR_LN: return first_atom(e->ln_arg, tangent);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return first_atom(e->fn_arg, tangent);
        default: return NULL;
    }
}

static Expr* letter_expr(char l) { char name[2] = { l, 0 }; return create_var(name); }

// whether e prints as text (NULL text: never)
static bool prints_as(const Expr* e, const char* text) {
    if (!text) return false;
    char* t = expr_to_string(e);
    bool same = strcmp(t, text) == 0;
    free(t);
    return same;
}

// the texts of L's atom and roots, once
static void set_texts(Letters* L) {
    const Expr* nodes[3] = { L->atom, L->keep, L->replaced };
    for (int i = 0; i < 3; i++) L->text[i] = nodes[i] ? expr_to_string(nodes[i]) : NULL;
}

static void free_texts(Letters* L) {
    for (int i = 0; i < 3; i++) { free(L->text[i]); L->text[i] = NULL; }
}

// e with W as w, sqrt(A) as s and sqrt(B) as its replacement; another trig atom or bare x beside W fails
static Expr* lettered(const Expr* e, Letters* L) {
    if (e->type == EXPR_SQRT && prints_as(e, L->text[2])) return expr_copy(L->replacement);
    if (e->type == EXPR_SQRT && prints_as(e, L->text[1])) return letter_expr(L->s);
    if ((is_trig_atom(e) || expr_is_tan_ratio(e)) && prints_as(e, L->text[0])) return letter_expr(L->w);
    if (is_trig_atom(e) || (e->type == EXPR_VAR && L->atom)) L->ok = false;
    if (expr_is_tan_ratio(e)) return expr_copy(e);
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, lettered(e->binop.left, L), lettered(e->binop.right, L));
        case EXPR_NEG: return create_neg(lettered(e->operand, L));
        case EXPR_LN: return create_ln(lettered(e->ln_arg, L));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return create_function(e->type, lettered(e->fn_arg, L));
        default: if (L->atom && answer_has_x(e)) L->ok = false;   // bare x beside W
                 return expr_copy(e);
    }
}

// a lettered tree as a fraction in the letters (no function or root left); false otherwise
static bool rational_of(const Expr* e, PFrac* out) {
    const char* why = NULL;
    return !param_has_root(e) && param_to_pfrac(e, out, &why);
}

// --- the radicands ---

typedef struct {
    const Expr* node[MAX_RADICANDS];   // sqrt(B) nodes with x, distinct by text
    int n;
} Radicands;

static void collect_radicands(const Expr* e, Radicands* r) {
    if (e->type == EXPR_SQRT && answer_has_x(e->fn_arg)) {
        for (int i = 0; i < r->n; i++) if (same_text(r->node[i], e)) return;
        if (r->n < MAX_RADICANDS) r->node[r->n++] = e;
    }
    switch (e->type) {
        case EXPR_BINOP: collect_radicands(e->binop.left, r); collect_radicands(e->binop.right, r); return;
        case EXPR_NEG: collect_radicands(e->operand, r); return;
        case EXPR_LN: collect_radicands(e->ln_arg, r); return;
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: collect_radicands(e->fn_arg, r); return;
        default: return;
    }
}

// the radicand of sqrt node e in the letters of L (W lettered, no other atom); false when it is not rational there
static bool radicand_of(const Expr* e, Letters* L, PFrac* out) {
    Letters plain = { .atom = L->atom, .w = L->w, .ok = true };
    set_texts(&plain);
    Expr* m = lettered(e->fn_arg, &plain);
    free_texts(&plain);
    bool ok = plain.ok && rational_of(m, out);
    free_expr(m);
    return ok;
}

// R with q = R² (q a reduced fraction), or false
static bool square_root_of(const PFrac* q, PFrac* root) {
    MPoly n, d;
    if (!mv_sqrt(&q->num, &n)) return false;
    if (!mv_sqrt(&q->den, &d)) { mv_free(&n); return false; }
    return pq_make(n, d, root);
}

// --- writing back ---

// c (in the letters, s absent) as an expression: W put back (a half angle's tan(u) parts in sin 2u, cos 2u)
// f expanded or as a product of squarefree powers, the shorter
static Expr* fraction_form(const PFrac* f) {
    Expr* expanded = param_expr(pq_copy(f)), *factored = answer_factored(f);
    if (!factored) return expanded;
    bool first = answer_cost(factored) < answer_cost(expanded);
    free_expr(first ? expanded : factored);
    return first ? factored : expanded;
}

static Expr* written_back(const PFrac* c, const Letters* L) {
    if (!L->atom || mv_degree(&c->num, L->w) + mv_degree(&c->den, L->w) <= 0) return fraction_form(c);
    if (expr_is_tan_ratio(L->atom) && has_half_tangent(L->atom)) return half_angle_rational(c, L->w, L->atom);
    MPoly x = mv_var('x');
    PFrac in_x = { mv_substitute(&c->num, L->w, &x), mv_substitute(&c->den, L->w, &x) };
    mv_free(&x);
    Expr* e = fraction_form(&in_x);
    pq_free(&in_x);
    Expr* out = param_subst_x(e, L->atom);
    free_expr(e);
    return out;
}

// Σ_k p_k·s^k with s² = A, the parts of even and odd k: p = even + s·odd
static void reduced_by_square(const MPoly* p, const Letters* L, PFrac* even, PFrac* odd) {
    *even = pq_const_si(0); *odd = pq_const_si(0);
    for (int k = 0; k <= mv_degree(p, L->s); k++) {
        PFrac term = pq_from_mp(mv_coeff(p, L->s, k)), power, next;
        if (!pq_pow(&L->square, k / 2, &power)) power = pq_const_si(1);
        PFrac product = pq_mul(&term, &power);
        PFrac* side = k % 2 ? odd : even;
        next = pq_add(side, &product, 1);
        pq_free(side); pq_free(&term); pq_free(&power); pq_free(&product);
        *side = next;
    }
}

// r = N/D in the letters as P + s·Q (the denominator rationalized by its conjugate); false when D vanishes
static bool split_in_root(const PFrac* r, const Letters* L, PFrac* p, PFrac* q) {
    PFrac n0, n1, d0, d1;
    reduced_by_square(&r->num, L, &n0, &n1);
    reduced_by_square(&r->den, L, &d0, &d1);
    PFrac a = pq_mul(&n0, &d0), b = pq_mul(&n1, &d1), c = pq_mul(&n1, &d0), d = pq_mul(&n0, &d1);
    PFrac ab = pq_mul(&b, &L->square), d00 = pq_mul(&d0, &d0), d11 = pq_mul(&d1, &d1), d11a = pq_mul(&d11, &L->square);
    PFrac top = pq_add(&a, &ab, -1), side = pq_add(&c, &d, -1), bottom = pq_add(&d00, &d11a, -1);
    bool ok = pq_div(&top, &bottom, p);
    if (ok && !pq_div(&side, &bottom, q)) { pq_free(p); ok = false; }
    PFrac* all[] = { &n0, &n1, &d0, &d1, &a, &b, &c, &d, &ab, &d00, &d11, &d11a, &top, &side, &bottom };
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) pq_free(all[i]);
    return ok;
}

// 1 or −1 when c is that number, else 0
static int unit_sign(const PFrac* c) {
    PFrac one = pq_const_si(1), minus = pq_const_si(-1);
    int sign = pq_eq(c, &one) ? 1 : pq_eq(c, &minus) ? -1 : 0;
    pq_free(&one); pq_free(&minus);
    return sign;
}

// c·factor (factor taken; NULL factor for 1), ±1 written as a sign; NULL when c does not write
static Expr* times_written(const PFrac* c, Expr* factor, const Letters* L) {
    int unit = unit_sign(c);
    if (unit && factor) return unit > 0 ? factor : create_neg(factor);
    if (factor && mv_is_const(&c->num) && !mv_is_const(&c->den)) {        // k·factor / D, not (k) / (D) * factor
        PFrac k = { mv_copy(&c->num), mv_const_si(1) }, d = { mv_copy(&c->den), mv_const_si(1) };
        Expr* top = times_written(&k, factor, L), *bottom = written_back(&d, L);
        pq_free(&k); pq_free(&d);
        if (top && bottom) return create_div(top, bottom);
        if (top) free_expr(top);
        if (bottom) free_expr(bottom);
        return NULL;
    }
    Expr* w = unit ? create_const(unit) : written_back(c, L);
    if (!w) { if (factor) free_expr(factor); return NULL; }
    return factor ? create_mul(w, factor) : w;
}

// r (in the letters) as P + Q·sqrt(A) written back; NULL when it does not write
static Expr* root_form(const PFrac* r, const Letters* L) {
    PFrac p, q;
    if (!split_in_root(r, L, &p, &q)) return NULL;
    bool has_p = !pq_is_zero(&p), has_q = !pq_is_zero(&q);
    Expr* out = has_p ? times_written(&p, NULL, L) : NULL;
    Expr* rest = has_q ? times_written(&q, expr_copy(L->keep), L) : NULL;
    bool failed = (has_p && !out) || (has_q && !rest);
    pq_free(&p); pq_free(&q);
    if (failed) { if (out) free_expr(out); if (rest) free_expr(rest); return NULL; }
    if (!out) return rest ? rest : create_const(0);
    return rest ? create_add(out, rest) : out;
}

// whether e is the number v
static bool is_number(const Expr* e, long v) {
    if (e->type != EXPR_CONST) return false;
    Rational r = rat_from_si(v, 1);
    bool same = rat_eq(&e->constant, &r);
    rat_clear(&r);
    return same;
}

// l·r or l/r with factors ±1 dropped (both taken)
static Expr* tidy_product(int op, Expr* l, Expr* r) {
    for (int v = 1; v >= -1; v -= 2) {
        if (is_number(r, v)) { free_expr(r); return v > 0 ? l : create_neg(l); }
        if (op == OP_MUL && is_number(l, v)) { free_expr(l); return v > 0 ? r : create_neg(r); }
    }
    return create_binop_expr(op, l, r);
}

// whether e has no function, root or fractional power (a fraction in the letters, unless it divides by zero)
static bool is_plain(const Expr* e) {
    switch (e->type) {
        case EXPR_CONST: case EXPR_VAR: case EXPR_PARAM: case EXPR_PFRAC: case EXPR_POLY: case EXPR_RATIONAL_FN: return true;
        case EXPR_NEG: return is_plain(e->operand);
        case EXPR_BINOP:
            if (e->binop.op == OP_POW && (e->binop.right->type != EXPR_CONST || mpz_cmp_ui(mpq_denref(e->binop.right->constant.val), 1) != 0)) return false;
            return is_plain(e->binop.left) && (e->binop.op == OP_POW || is_plain(e->binop.right));
        default: return false;
    }
}

// the lettered tree back in x: its maximal plain parts by root_form, other nodes rebuilt around them
static Expr* reduced(const Expr* e, const Letters* L, bool* ok) {
    PFrac r;
    if (is_plain(e) && rational_of(e, &r)) {
        Expr* out = root_form(&r, L);
        pq_free(&r);
        if (!out) { *ok = false; return create_const(0); }
        return out;
    }
    switch (e->type) {
        case EXPR_BINOP: {
            Expr* l = reduced(e->binop.left, L, ok), *r = reduced(e->binop.right, L, ok);
            int op = e->binop.op;
            return op == OP_MUL || op == OP_DIV ? tidy_product(op, l, r) : create_binop_expr(op, l, r);
        }
        case EXPR_NEG: {
            Expr* inner = reduced(e->operand, L, ok);
            if (inner->type != EXPR_NEG) return create_neg(inner);
            Expr* plain = expr_copy(inner->operand);
            free_expr(inner);
            return plain;
        }
        case EXPR_LN: return create_ln(reduced(e->ln_arg, L, ok));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return create_function(e->type, reduced(e->fn_arg, L, ok));
        default: return expr_copy(e);
    }
}

// --- the rewrites ---

// F with sqrt(B) = keep·... replaced by `value` (lettered, in s and w) and every rational part reduced; NULL on failure
static Expr* rewritten(const Expr* F, Letters* L) {
    L->ok = true;
    set_texts(L);
    Expr* m = lettered(F, L);
    free_texts(L);
    bool ok = L->ok;
    Expr* out = ok ? reduced(m, L, &ok) : NULL;
    free_expr(m);
    if (!ok && out) { free_expr(out); out = NULL; }
    return out;
}

// --- by default: each candidate judged (shorter and checked) until one is kept ---

typedef struct { const Expr* F; const SimplifyDomain* d; Expr* kept; } Judged;

// whether G, as printed, is the same antiderivative as F on the domain
static bool checked(const Expr* F, const Expr* G, const SimplifyDomain* d) {
    Expr* printed = answer_read_back(G);
    bool same = printed && same_antiderivative_strict(F, printed, d);
    if (printed) free_expr(printed);
    return same;
}

// a candidate with its half angles in sin and cos when that is shorter (true half angles only: tan(H) itself would
// come back in sin 2H, cos 2H); the form taken, *half set when it was rewritten
static Expr* with_half_angles(Expr* candidate, bool* half) {
    *half = false;
    if (!has_half_tangent(candidate)) return candidate;
    RuleContext none = { .n_bases = 0 };
    Expr* h = rule_half_angles(candidate, &none);
    if (!h || answer_cost(h) >= answer_cost(candidate)) { if (h) free_expr(h); return candidate; }
    *half = true;
    free_expr(candidate);
    return h;
}

// a candidate (taken) kept when it is shorter than every candidate kept before and checks against F; half angles
// come once, on the one kept
static void keep_checked(Expr* candidate, Judged* j) {
    if ((j->kept && answer_cost(candidate) >= answer_cost(j->kept)) || !checked(j->F, candidate, j->d)) { free_expr(candidate); return; }
    if (j->kept) free_expr(j->kept);
    j->kept = candidate;
}

// the candidates of one pair (keep sqrt(A), replace sqrt(B)): sqrt(B) = sqrt(A)/R when A/B = R², R/sqrt(A) when
// A·B = R²; F is even in sqrt(B) (checked before), so either sign of R gives F up to a locally constant term
static void pair_candidates(const Expr* F, Letters* L, Judged* j) {
    for (int kind = 0; kind < 2; kind++) {
        PFrac q, root;
        if (kind == 1) q = pq_mul(&L->square, L->other);
        else if (!pq_div(&L->square, L->other, &q)) continue;
        bool square = square_root_of(&q, &root);
        pq_free(&q);
        if (!square) continue;
        Expr* r = param_expr(pq_copy(&root)), *s = letter_expr(L->s);
        L->replacement = kind == 0 ? create_div(s, r) : create_div(r, s);
        Expr* candidate = rewritten(F, L);
        free_expr(L->replacement); L->replacement = NULL;
        if (candidate) keep_checked(candidate, j);
        pq_free(&root);
    }
}

// e with every sqrt node printing as text negated
static Expr* root_negated(const Expr* e, const char* text) {
    if (e->type == EXPR_SQRT && prints_as(e, text)) return create_neg(expr_copy(e));
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, root_negated(e->binop.left, text), root_negated(e->binop.right, text));
        case EXPR_NEG: return create_neg(root_negated(e->operand, text));
        case EXPR_LN: return create_ln(root_negated(e->ln_arg, text));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return create_function(e->type, root_negated(e->fn_arg, text));
        default: return expr_copy(e);
    }
}

// whether F is even in the root (F with it negated the same antiderivative): then sqrt(B) = ±sqrt(A)/R, whichever
// sign holds at a point, leaves F unchanged up to a locally constant term, for every value of the letters
static bool even_in_root(const Expr* F, const Expr* root, const SimplifyDomain* d) {
    char* text = expr_to_string(root);
    Expr* negated = root_negated(F, text);
    free(text);
    bool even = checked(F, negated, d);
    free_expr(negated);
    return even;
}

// how often a sqrt node printing as text occurs in e
static int occurrences(const Expr* e, const char* text) {
    int here = e->type == EXPR_SQRT && prints_as(e, text);
    switch (e->type) {
        case EXPR_BINOP: return here + occurrences(e->binop.left, text) + occurrences(e->binop.right, text);
        case EXPR_NEG: return occurrences(e->operand, text);
        case EXPR_LN: return occurrences(e->ln_arg, text);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return here + occurrences(e->fn_arg, text);
        default: return here;
    }
}

// every ordered pair of radicands whose replaced root F is even in, each candidate judged into j
static void root_sign_candidates(const Expr* F, Judged* j) {
    Radicands r = { .n = 0 };
    collect_radicands(F, &r);
    if (r.n < 2) return;
    const Expr* atom = first_atom(F, true);
    if (!atom) atom = first_atom(F, false);
    bool used[MP_VARS] = { false };
    param_letters_in(F, used);
    char w = 0, s = 0;
    for (const char* l = "wvutsrqponmlkjhgfdcbazy"; *l && !(w && s); l++) if (!used[*l - 'a']) { if (!w) w = *l; else s = *l; }
    if (!w || !s) return;
    Letters L = { .atom = atom, .w = w, .s = s, .ok = true };
    PFrac rad[MAX_RADICANDS];
    bool have[MAX_RADICANDS];
    int count[MAX_RADICANDS];
    for (int i = 0; i < r.n; i++) {
        have[i] = radicand_of(r.node[i], &L, &rad[i]);
        char* text = expr_to_string(r.node[i]);
        count[i] = occurrences(F, text);
        free(text);
    }
    int even[MAX_RADICANDS];                            // F even in root k: 1, 0, or −1 not yet known
    for (int k = 0; k < r.n; k++) even[k] = -1;
    for (int i = 0; i < r.n; i++)
        for (int k = 0; k < r.n; k++) {
            // σ·T(sqrt(B)) holds one of each root in σ: T, odd in the replaced sqrt(B), holds more of it
            if (i == k || !have[i] || !have[k] || count[k] <= count[i]) continue;
            if (even[k] < 0) even[k] = even_in_root(F, r.node[k], j->d);
            if (!even[k]) continue;
            L.keep = r.node[i]; L.replaced = r.node[k]; L.square = rad[i]; L.other = &rad[k];
            pair_candidates(F, &L, j);
        }
    for (int i = 0; i < r.n; i++) if (have[i]) pq_free(&rad[i]);
}

Expr* root_signs_written(const Expr* F, const SimplifyDomain* d) {
    Judged j = { F, d, NULL };
    root_sign_candidates(F, &j);
    if (!j.kept) return NULL;
    bool half;
    Expr* form = with_half_angles(expr_copy(j.kept), &half);
    if (half && !checked(j.kept, form, d)) { free_expr(form); form = expr_copy(j.kept); }
    free_expr(j.kept);
    if (answer_cost(form) <= answer_cost(F)) return form;   // on a tie, the form with one root fewer
    free_expr(form);
    return NULL;
}
