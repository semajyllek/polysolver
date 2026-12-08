// ∫ f dx for an integrand without parameters by the CLI's routes, for callers that reduce an integral with letters to
// letter-free ones: rational functions, Risch for exp/ln/sin/cos (and inverse functions, powers of numbers), one or
// more roots, then elliptic integrals after a refusal or a proof (roots without exp and ln).
#include "elliptic.h"
#include "algsqrt.h"
#include "risch.h"
#include "numbase.h"
#include <stdlib.h>

// elliptic integrals of f: of sin and cos by t = tan(A/2), else algebraic; NULL with *why
Expr* integrate_elliptic_any(const Expr* f, const char** why) {
    return expr_has_trig(f) ? integrate_trig_elliptic(f, why) : integrate_elliptic(f, why);
}

// whether f has a function besides roots (exp, ln, sin, cos, inverses, powers of numbers)
static bool has_functions(const Expr* f) {
    return expr_has_exp(f) || expr_has_ln(f) || expr_has_trig(f) || expr_has_numeric_power(f) ||
           expr_has_inverse(f) || expr_has_atan(f);
}

// ∫ f for a rational function f
static Expr* rational_integral(const Expr* f, const char** why) {
    Expr* copy = expr_copy(f), *canonical = simplify(copy);
    free_expr(copy);
    if (!canonical) { *why = "not a rational function"; return NULL; }
    Expr* out = integrate(canonical, "x");
    if (!out) *why = integrate_error();
    free_expr(canonical);
    return out;
}

Expr* integrate_letter_free(const Expr* f, const char** why) {
    bool root = expr_has_sqrt(f);
    if (!root && !has_functions(f)) return rational_integral(f, why);
    RischResult r = root ? integrate_sqrt(f) : integrate_exp(f);
    if (r.status == RISCH_OK) return r.result;
    if (r.result) free_expr(r.result);
    *why = r.reason;
    if (!root || expr_has_exp(f) || expr_has_ln(f)) return NULL;
    return integrate_elliptic_any(f, why);              // a refusal or a proof: an elliptic integral, maybe
}
