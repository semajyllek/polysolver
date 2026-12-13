// Conditions bought for shorter answers. Rubi's forms divide by a base's slope (powers of b·x + a, answerrules.c) and
// by Δ (one product of two bases' powers, answerpower.c) freely; ours may only where they are known nonzero. A case is
// simplified once with every such divisor taken as nonzero; the ones its answer then divides by (zero there makes it
// undefined) are needed. With none needed that answer holds as it is; otherwise it is kept only when shorter than the
// case simplified without them, and the conditions are added with their special values, as integrate_params states
// its own (the integrand at the solved letter integrated; a condition solving for no letter stated alone).
#include "answersimp.h"
#include "answerrules.h"
#include "paramexpr.h"
#include "paramint.h"
#include <stdlib.h>

enum { MAX_CONDITIONS = 12 };

typedef struct {
    MPoly p[MAX_CONDITIONS];
    int n;
} Conditions;

// p's primitive part, printed like the other conditions
static MPoly condition_form(const MPoly* p) {
    Rational unit;
    rat_init(&unit);
    MPoly q = mv_primitive(p, &unit);
    rat_clear(&unit);
    return q;
}

// p added (taken) unless it is a number, known nonzero, already there, or there is no room
static void add_condition(Conditions* cs, MPoly p, const RuleContext* c) {
    bool skip = mv_is_const(&p) || cs->n == MAX_CONDITIONS || answer_known_nonzero(&p, c->nonzero, c->n_nonzero);
    for (int j = 0; j < cs->n && !skip; j++) skip = mv_eq(&cs->p[j], &p);
    if (skip) { mv_free(&p); return; }
    cs->p[cs->n++] = p;
}

// a slope's conditions: each letter of a monomial (b·d ≠ 0 is b ≠ 0 and d ≠ 0), else the slope itself
static void add_slope(Conditions* cs, const MPoly* slope, const RuleContext* c) {
    if (slope->n != 1) { add_condition(cs, condition_form(slope), c); return; }
    for (const char* l = "abcdfghjklmnopqrstuvwyz"; *l; l++)
        if (mv_degree(slope, *l) > 0) {
            MPoly one = mv_const_si(1);
            add_condition(cs, mv_times_power(&one, *l, 1), c);
            mv_free(&one);
        }
}

// the divisors the rules could use for F: Δ when one product of two bases' powers is shorter, every unknown slope
static Conditions candidates(const Expr* F, const SimplifyDomain* d, const Expr* integrand) {
    Conditions cs = { .n = 0 };
    RuleContext c = rule_context(integrand);
    MPoly* known = answer_known_conditions(d, &c.n_nonzero);
    c.nonzero = known;
    MPoly det;
    if (answer_two_bases_condition(F, &c, &det)) add_condition(&cs, condition_form(&det), &c);
    mv_free(&det);
    for (int i = 0; i < c.n_bases; i++) {
        MPoly slope = mv_coeff(&c.bases[i].num, 'x', 1);
        add_slope(&cs, &slope, &c);
        mv_free(&slope);
    }
    free(known);
    free_rule_context(&c);
    return cs;
}

static void free_conditions(Conditions* cs) {
    for (int j = 0; j < cs->n; j++) mv_free(&cs->p[j]);
    cs->n = 0;
}

// F simplified on d with the conditions added
static Expr* simplified_with(const Expr* F, const SimplifyDomain* d, const Conditions* cs, const Expr* integrand) {
    MPoly* nonzero = malloc((size_t)(d->n_nonzero + cs->n + 1) * sizeof(MPoly));
    for (int i = 0; i < d->n_nonzero; i++) nonzero[i] = d->nonzero[i];   // shallow: read only
    for (int j = 0; j < cs->n; j++) nonzero[d->n_nonzero + j] = cs->p[j];
    SimplifyDomain with = { d->signs, d->n_signs, nonzero, d->n_nonzero + cs->n };
    Expr* s = simplify_antiderivative(F, &with, integrand);
    free(nonzero);
    return s;
}

// p's one letter with a constant coefficient solved: letter = value (false when there is none)
static bool solved_for_letter(const MPoly* p, char* letter, MPoly* value) {
    for (const char* l = "abcdfghjklmnopqrstuvwyz"; *l; l++) {
        MPoly k = mv_coeff(p, *l, 1);
        bool constant = mv_degree(p, *l) == 1 && mv_is_const(&k);
        if (constant) {
            MPoly rest = mv_coeff(p, *l, 0);
            Rational minus;
            rat_init(&minus);
            rat_neg(&minus, &k.t[0].c);
            mpq_inv(minus.val, minus.val);
            *value = mv_scale(&rest, &minus);
            *letter = *l;
            rat_clear(&minus); mv_free(&rest);
        }
        mv_free(&k);
        if (constant) return true;
    }
    return false;
}

// whether F needs p ≠ 0: undefined where p = 0 (kept when p solves for no letter: it cannot be told)
static bool needed(const Expr* F, const MPoly* p) {
    char letter;
    MPoly value;
    if (!solved_for_letter(p, &letter, &value)) return true;
    Expr* at = param_substitute(F, letter, &value);    // NULL: a fraction's denominator became 0
    bool undefined = !at || param_surely_undefined(at);
    if (at) free_expr(at);
    mv_free(&value);
    return undefined;
}

// only the conditions F needs kept
static void keep_needed(Conditions* cs, const Expr* F) {
    int kept = 0;
    for (int j = 0; j < cs->n; j++) {
        if (needed(F, &cs->p[j])) cs->p[kept++] = cs->p[j];
        else mv_free(&cs->p[j]);
    }
    cs->n = kept;
}

// whether letter = value is excluded by the assumptions (a > 0 excludes a = 0 and a = −1)
static bool assumed_away(const ParamAssumptions* assume, char letter, const MPoly* value) {
    int s = assume ? assume->sign[letter - 'a'] : 0;
    if (!s || !mv_is_const(value)) return false;
    return mv_is_zero(value) || (rat_is_negative(&value->t[0].c) ? -1 : 1) != s;
}

// the condition p ≠ 0 added to r with its special value: the integral where p = 0 when p solves for one letter and it
// is found, none otherwise (as integrate_params states its own); nothing when the assumptions already exclude p = 0
static void condition_added(ParamIntegral* r, const MPoly* p, const CaseInputs* in) {
    ParamSpecial at = { 0, mv_zero(), { 0 } };
    mv_free(&at.value);
    bool solved = solved_for_letter(p, &at.letter, &at.value);
    if (solved && assumed_away(in->assume, at.letter, &at.value)) { mv_free(&at.value); return; }
    r->nonzero = realloc(r->nonzero, (size_t)(r->n_nonzero + 1) * sizeof(MPoly));
    r->nonzero[r->n_nonzero++] = mv_copy(p);
    if (!solved) return;
    Expr* f = param_substitute(in->integrand, at.letter, &at.value);
    ParamAssumptions none = { { 0 } };
    bool found = f && !param_surely_undefined(f) && integrate_params_top(f, in->assume ? in->assume : &none, &at.integral);
    bool tried = f && !param_surely_undefined(f);
    if (f) free_expr(f);
    if (!found) { if (tried) free_param_integral(&at.integral); mv_free(&at.value); return; }
    half_angle_param_integral(&at.integral);           // as integrate_params writes it
    r->specials = realloc(r->specials, (size_t)(r->n_specials + 1) * sizeof(ParamSpecial));
    r->specials[r->n_specials++] = at;
}

Expr* answer_case_simplified(ParamIntegral* r, int i, const CaseInputs* in) {
    ParamCase* k = &r->cases[i];
    SimplifyDomain d = { k->signs, k->n_signs, r->nonzero, r->n_nonzero };
    Conditions cs = in->integrand ? candidates(k->answer, &d, in->integrand) : (Conditions){ .n = 0 };
    if (cs.n == 0) return simplify_antiderivative(k->answer, &d, in->integrand);
    Expr* with = simplified_with(k->answer, &d, &cs, in->integrand);
    keep_needed(&cs, with);
    if (cs.n == 0) return with;                         // it divides by none of them: it holds as it is
    bool shorter = answer_cost(with) < answer_cost(k->answer);   // not simplified again without them: rarely shorter
    for (int j = 0; j < cs.n && shorter; j++) condition_added(r, &cs.p[j], in);
    free_conditions(&cs);
    answer_cost_forget();
    if (shorter) return with;
    free_expr(with);
    return simplify_antiderivative(k->answer, &d, in->integrand);
}
