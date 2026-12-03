#ifndef PARAMEXPR_H
#define PARAMEXPR_H

// Expressions with parameters (letters other than x): rational functions in x and the parameters, made canonical in
// Q(a, b, ...)(x) (pfrac.h). Other functions together with parameters are not supported yet.
#include "expression.h"
#include "pfrac.h"

// the reason every other action gives for an expression with parameters
#define PARAMS_NOT_YET "parameters (letters other than x) are supported by simplify and differentiate of rational functions, and by indefinite integration with exp, ln, sin and cos (ps_integrate_cases, the CLI's integrate), for now"

// e as a reduced fraction (an EXPR_PFRAC, or the usual polynomial or rational function when no parameter is left);
// NULL with *why (when why is not NULL) otherwise
Expr* simplify_params(const Expr* e, const char** why);
Expr* differentiate_params(const Expr* e, const char** why);     // d/dx, in the same form

// e read into Q(a, b, ...)(x); false with *why for functions, bad exponents or division by zero
bool  param_to_pfrac(const Expr* e, PFrac* out, const char** why);
// p as an expression, taken: an EXPR_PFRAC, or the usual form when no parameter is left
Expr* param_expr(PFrac p);
// the polynomials of positive degree in x written in e (operands of products and quotients, bases of powers): factors
// the user already split, which the integrator splits a square-free denominator along; the count, the array in *out
int   param_hints(const Expr* e, MPoly** out);

// e with each parameter replaced by values[letter - 'a'] (answers: sums, products, ln, atan, sqrt of fractions);
// NULL where a denominator becomes 0
Expr* param_specialize(const Expr* e, const Rational* values);

// e with the parameter letter replaced by the polynomial value (no x); NULL where a denominator becomes 0
Expr* param_substitute(const Expr* e, char letter, const MPoly* value);
// e with x replaced by the expression X (parameter fractions as Σ c_k·X^k, polynomials and RootSums by expr_subst_x)
Expr* param_subst_x(const Expr* e, const Expr* X);

#endif
