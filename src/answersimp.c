// Shorter answers (the CLI's default; --no-simplify turns it off): an answer rewritten by rules, each giving an
// equivalent antiderivative, kept when it is shorter by the benchmark's count (answercost.c) and agrees numerically
// (answercheck.c). The rules follow the forms of Rubi's
// answers:
//   constants: additive terms free of x dropped, ln|c·u| written ln|u|
//   products: rational factors joined, their powers of a root's base folded into the root, (a + b·x²)^5·sqrt(a + b·x²)
//     → (a + b·x²)^(11/2) (B^k·B^q = B^(k+q) for principal powers)
//   linear bases: a polynomial in x written in powers of a linear factor of the integrand, (c + d·x)^5 as Rubi does
// Every case and special value of a parameter integral is simplified, then equal cases merged again.
#include "answersimp.h"
#include "answerrules.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <time.h>

enum { MAX_ROUNDS = 6, BUDGET = 1 };                  // rounds, and CPU seconds per answer before no new rule starts

// --- the driver ---

typedef Expr* (*Rule)(const Expr* e, const RuleContext* c);

// the half-angle rule when the first tangent is a half angle, as by default (a full one gains little for its time)
static Expr* half_tangent_rule(const Expr* e, const RuleContext* c) { return has_half_tangent(e) ? rule_half_angles(e, c) : NULL; }

static const Rule RULES[] = { rule_constants, rule_products, rule_join_rational, rule_linear_bases, half_tangent_rule, rule_factored,
                              rule_log_roots, rule_join_nodes };
enum { N_RULES = sizeof RULES / sizeof RULES[0] };

// whether the default output already applied the rule to the answer as given (half angles, like ln/atan terms joined)
static bool applied_by_default(Rule r) { return r == half_tangent_rule || r == rule_join_nodes; }

// one rule's rewrite of F when it is shorter and, as printed, the same antiderivative on the domain; else NULL
static Expr* rule_applied(Rule rule, const Expr* F, const SimplifyDomain* d, const RuleContext* c) {
    Expr* candidate = rule(F, c);
    if (!candidate) return NULL;
    Expr* printed = answer_cost(candidate) < answer_cost(F) ? answer_read_back(candidate) : NULL;   // no printer ambiguity
    bool same = printed && same_antiderivative(F, printed, d);
    if (printed) free_expr(printed);
    if (!same) { free_expr(candidate); return NULL; }
    return candidate;
}

Expr* simplify_antiderivative(const Expr* F, const SimplifyDomain* d, const Expr* integrand) {
    RuleContext c = rule_context(integrand);
    Expr* best = expr_copy(F);
    clock_t start = clock();
    int version = 0, failed_at[N_RULES];                // the answer's version each rule last gave nothing on
    for (size_t i = 0; i < N_RULES; i++) failed_at[i] = applied_by_default(RULES[i]) ? 0 : -1;
    for (int round = 0; round < MAX_ROUNDS; round++) {
        bool changed = false;
        for (size_t i = 0; i < N_RULES && clock() - start < BUDGET * CLOCKS_PER_SEC; i++) {
            if (failed_at[i] == version) continue;      // nothing changed since it last gave nothing
            Expr* candidate = rule_applied(RULES[i], best, d, &c);
            if (!candidate) { failed_at[i] = version; continue; }
            free_expr(best);
            best = candidate;
            version++;
            changed = true;
        }
        if (!changed) break;
    }
    free_rule_context(&c);
    answer_cost_forget();
    return best;
}

// --- a parameter integral ---

static void simplify_cases(ParamIntegral* r, const Expr* integrand) {
    for (int i = 0; i < r->n_cases; i++) {
        ParamCase* k = &r->cases[i];
        SimplifyDomain d = { k->signs, k->n_signs, r->nonzero, r->n_nonzero };
        Expr* s = simplify_antiderivative(k->answer, &d, integrand);
        free_expr(k->answer);
        k->answer = s;
    }
}

void simplify_param_integral(ParamIntegral* r, const Expr* integrand) {
    simplify_cases(r, integrand);
    for (int i = 0; i < r->n_specials; i++) simplify_param_integral(&r->specials[i].integral, NULL);
    merge_equal_cases(r);
}

// --- the half-angle rule by default ---

// F with two roots' sign written into one (answerroots.c), its quarter angles in H (answerquarter.c), like ln/atan
// terms joined (answeratoms.c), then its tan(H/2) parts in sin H and cos H, each when
// shorter and checked; NULL when unchanged
static Expr* half_angles_written(const Expr* F, const SimplifyDomain* d) {
    Expr* signed_roots = root_signs_written(F, d);
    Expr* quarter = quarter_angles_written(signed_roots ? signed_roots : F, d);
    if (quarter) { if (signed_roots) free_expr(signed_roots); signed_roots = quarter; }   // the same slot: the best so far
    RuleContext none = rule_context(NULL);
    Expr* nodes = rule_applied(rule_join_nodes, signed_roots ? signed_roots : F, d, &none);   // like ln/atan terms joined
    free_rule_context(&none);
    if (nodes) { if (signed_roots) free_expr(signed_roots); signed_roots = nodes; }
    const Expr* G = signed_roots ? signed_roots : F;
    if (!has_half_tangent(G)) { answer_cost_forget(); return signed_roots; }
    RuleContext c = rule_context(NULL);
    Expr* out = rule_applied(rule_half_angles, G, d, &c);
    free_rule_context(&c);
    answer_cost_forget();
    if (!out) return signed_roots;
    if (signed_roots) free_expr(signed_roots);
    return out;
}

// the half-angle rule over r's cases and special values; whether any answer changed
static bool half_angle_cases(ParamIntegral* r) {
    bool changed = false;
    for (int i = 0; i < r->n_cases; i++) {
        ParamCase* k = &r->cases[i];
        SimplifyDomain d = { k->signs, k->n_signs, r->nonzero, r->n_nonzero };
        Expr* s = half_angles_written(k->answer, &d);
        if (!s) continue;
        free_expr(k->answer);
        k->answer = s;
        changed = true;
    }
    for (int i = 0; i < r->n_specials; i++) changed = half_angle_cases(&r->specials[i].integral) || changed;
    return changed;
}

void half_angle_param_integral(ParamIntegral* r) {
    if (half_angle_cases(r)) merge_equal_cases(r);
}

Expr* half_angle_answer(const Expr* F) {
    SimplifyDomain d = { NULL, 0, NULL, 0 };
    Expr* s = half_angles_written(F, &d);
    return s ? s : expr_copy(F);
}
