#ifndef RADICALBASE_H
#define RADICALBASE_H

#include "expression.h"

// ∫ f for f with roots L^(k/N) (N = 3, 4 or 6) of one linear L = a·x + b beside square roots and rational factors:
// w = L^(1/N) (x = (w^N − b)/a) makes it an integrand in square roots only, integrated by the elliptic routes, and the
// answer comes back with w^k = L^(k div N)·L^((k mod N)/N); a base in x² by u = x², a quadratic base shifted, two
// linear fourth-root bases by t⁴ = B2/B1; checked numerically; NULL with *why when f has no such root or it refuses
Expr* integrate_radical_base(const Expr* f, const char** why);

#endif
