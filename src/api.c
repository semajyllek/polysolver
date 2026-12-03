// Public functions with no internal counterpart: the version and accessors for the opaque types.
#include "expression.h"
#include "paramint.h"
#include <stdlib.h>

// PS_VERSION of the built library (to compare with the header's at run time)
const char* ps_version(void) { return PS_VERSION; }

// e as a polynomial (borrowed, valid while e lives), or NULL when e is not a polynomial
const ps_poly* ps_expr_poly(const ps_expr* e) { return e && e->type == EXPR_POLY ? e->poly : NULL; }

// --- integrals with parameters ---

struct ps_cases {
    ParamIntegral integral;
    ParamLine* lines;               // every answer with its full condition
    int n;
};

ps_cases* ps_integrate_cases(const ps_expr* f, const char* assumptions, const char** reason) {
    ParamAssumptions assume;
    const char* why = NULL;
    ps_cases* c = calloc(1, sizeof(ps_cases));
    bool ok = parse_assumptions(assumptions ? assumptions : "", &assume, &why);
    if (ok && !(ok = integrate_params(f, &assume, &c->integral))) why = c->integral.reason;
    if (!ok) { if (reason) *reason = why; free(c); return NULL; }
    c->n = param_lines(&c->integral, &c->lines);
    return c;
}

int ps_cases_count(const ps_cases* c) { return c->n; }

const char* ps_cases_condition(const ps_cases* c, int i) { return i >= 0 && i < c->n ? c->lines[i].condition : NULL; }

const ps_expr* ps_cases_answer(const ps_cases* c, int i) { return i >= 0 && i < c->n ? c->lines[i].answer : NULL; }

char* ps_cases_to_string(const ps_cases* c) { return param_integral_to_string(&c->integral); }

void ps_cases_free(ps_cases* c) {
    if (!c) return;
    free_param_lines(c->lines, c->n);
    free_param_integral(&c->integral);
    free(c);
}
