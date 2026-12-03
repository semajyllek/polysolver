// Powers b^v of positive rational numbers with a polynomial exponent (numbase.c): 13^(2 + 3x^2), x·2^x, 4^x/2^x
#ifndef NUMBASE_H
#define NUMBASE_H

#include "expression.h"
#include "risch.h"

bool expr_has_numeric_power(const Expr* e);           // some c^v with c constant and v depending on x
bool numeric_power(const Expr* e);                    // e itself is such a c^v
// ∫ f for f a Laurent polynomial in θ = β^w over Q(x) (every base a rational power of one β): the answer over
// Q(ln β)(x), a proof, or unsupported (other functions too, independent bases, a sum of powers in a denominator)
RischResult integrate_numeric_base(const Expr* f);

#endif
