#ifndef TPUTBACK_H
#define TPUTBACK_H

// t = x/ρ put back into a letter-free answer F(t) with ρ > 0 (tputback.c): each sign factor t/sqrt(t²) becomes
// x/sqrt(x²) (the same value for ρ > 0), not (x/ρ)/sqrt((x/ρ)²)
#include "expression.h"

// F with x (the answer's t) replaced by t_of_x, its sign factors written in x alone
Expr* scaled_put_back(const Expr* F, const Expr* t_of_x);

#endif
