// --simplify: an answer rewritten by rules, each giving an equivalent antiderivative, kept when it is shorter by the
// benchmark's count (answercost.c) and agrees numerically (answercheck.c). The rules follow the forms of Rubi's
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

static const Rule RULES[] = { rule_constants, rule_products, rule_join_rational, rule_linear_bases, rule_half_angles, rule_factored,
                              rule_log_roots };

Expr* simplify_antiderivative(const Expr* F, const SimplifyDomain* d, const Expr* integrand) {
    RuleContext c = rule_context(integrand);
    Expr* best = expr_copy(F);
    int cost = answer_cost(best);
    clock_t start = clock();
    for (int round = 0; round < MAX_ROUNDS; round++) {
        bool changed = false;
        for (size_t i = 0; i < sizeof RULES / sizeof RULES[0] && clock() - start < BUDGET * CLOCKS_PER_SEC; i++) {
            Expr* candidate = RULES[i](best, &c);
            if (!candidate) continue;
            int n = answer_cost(candidate);
            Expr* printed = n < cost ? answer_read_back(candidate) : NULL;   // checked as printed: no printer ambiguity
            bool same = printed && same_antiderivative(best, printed, d);
            if (printed) free_expr(printed);
            if (same) { free_expr(best); best = candidate; cost = n; changed = true; }
            else free_expr(candidate);
        }
        if (!changed) break;
    }
    free_rule_context(&c);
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
