// Integrals with parameters: each answer with the condition it holds under.
#include "polysolver.h"
#include <stdio.h>
#include <stdlib.h>

static void cases(const char* text, const char* assumptions) {
    const char* reason = NULL;
    ps_expr* f = ps_parse(text);
    ps_cases* c = ps_integrate_cases(f, assumptions, &reason);
    printf("∫ %s%s%s:\n", text, assumptions ? " assuming " : "", assumptions ? assumptions : "");
    if (!c) printf("  not integrated: %s\n", reason);
    for (int i = 0; c && i < ps_cases_count(c); i++) {
        char* s = ps_expr_to_string(ps_cases_answer(c, i));
        const char* when = ps_cases_condition(c, i);
        printf("  %s%s%s\n", s, *when ? "   when " : "", when);
        free(s);
    }
    ps_cases_free(c);
    ps_expr_free(f);
}

int main(void) {
    cases("1/(a*x+b)", NULL);
    cases("1/(x^2+a)", NULL);
    cases("1/(x^2+a)", "a > 0");
    cases("1/(x^3+a)", NULL);                       // a cubic with a parameter: not split without factoring
    return 0;
}
