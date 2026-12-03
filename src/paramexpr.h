#ifndef PARAMEXPR_H
#define PARAMEXPR_H

// Expressions with parameters (letters other than x): rational functions in x and the parameters, made canonical in
// Q(a, b, ...)(x) (pfrac.h). Other functions together with parameters are not supported yet.
#include "expression.h"

// the reason every other action gives for an expression with parameters
#define PARAMS_NOT_YET "parameters (letters other than x) are supported by simplify and differentiate only, for now"

// e as a reduced fraction (an EXPR_PFRAC, or the usual polynomial or rational function when no parameter is left);
// NULL with *why (when why is not NULL) otherwise
Expr* simplify_params(const Expr* e, const char** why);
Expr* differentiate_params(const Expr* e, const char** why);     // d/dx, in the same form

#endif
