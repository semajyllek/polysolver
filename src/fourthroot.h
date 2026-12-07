#ifndef FOURTHROOT_H
#define FOURTHROOT_H

#include "expression.h"

// ∫ f for f with fourth roots L^(k/4) of one linear L = a·x + b beside square roots and rational factors: w = L^(1/4)
// (x = (w⁴ − b)/a) makes it an integrand in square roots only, integrated by the elliptic routes, and the answer comes
// back with w^k = L^(k div 4)·L^((k mod 4)/4), checked numerically; NULL with *why when f has no such root or it refuses
Expr* integrate_fourth_root(const Expr* f, const char** why);

#endif
