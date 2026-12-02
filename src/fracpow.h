// Fractional powers B^(p/q) of one rational base: a substitution y = B^(1/N) that makes the integrand
// rational, or Chebyshev's proof for c·x^m·(a + b·x^n)^p (fracpow.c).
#ifndef FRACPOW_H
#define FRACPOW_H

#include "expression.h"
#include "risch.h"

bool expr_has_fracpow(const Expr* e);          // a power whose exponent has a denominator of 3 or more
RischResult integrate_fracpow(const Expr* f);  // RISCH_OK, a proof (Chebyshev), or UNSUPPORTED with a reason

#endif
