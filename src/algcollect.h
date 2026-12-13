#ifndef ALGCOLLECT_H
#define ALGCOLLECT_H

// The terms of a letter answer without elliptic nodes as one fraction (algcollect.c): each root or function (an atom:
// sqrt, a fractional power, sin, cos, tan(u), ...) a spare letter, the sum one fraction in x and the letters, the
// numerator by monomials in the atoms; the groups of paramletters.c each bring their own algebraic part, so
//   a²z·tan(u)·(2/9·cos⁴ + ...)·√cos + a·b·z·(4/7·cos² + ...)·sin·√cos + ...  →  one fraction with √cos once.
#include "expression.h"

// e with its non-elliptic terms collected when that is shorter (leaf count), else NULL
Expr* algebraic_collected(const Expr* e);
// A (a sum) as one exact fraction over its atoms (roots and functions as letters, no identity between them used): 0 when
// it cancels, NULL when it does not read
Expr* algebraic_exact_sum(const Expr* A);

#endif
