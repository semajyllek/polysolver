// Inverse trig and hyperbolic functions of a linear argument through u = asin(L), ..., atanh(L) (arcsubst.c)
#ifndef ARCSUBST_H
#define ARCSUBST_H

#include "expression.h"
#include "risch.h"

// ∫ f when every inverse function in f is the same one of the same linear argument L (asin(2x + 3)^2, x·atan(x)):
// false (out untouched) when f has none, or only atan that this does not take (the other paths may)
bool integrate_inverse_substituted(const Expr* f, RischResult* out);

#endif
