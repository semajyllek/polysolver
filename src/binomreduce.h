#ifndef BINOMREDUCE_H
#define BINOMREDUCE_H

// Chebyshev's reduction of a non-elementary binomial integral (binomreduce.c): ∫ c·x^m·(a + b·x^n)^p written as
// R(x)·B^e + c0·∫ x^m0·B^p0 with (m0, p0) in the same class (n | m − m0, p − p0 whole), the member whose answer is
// shortest; R and c0 from one linear system over Q (exact), the class one-dimensional modulo derivatives, so
//   ∫ x²·(1 + x⁴)^(3/4) = (x⁷/6 + 5x³/12)/(1 + x⁴)^(1/4) + (1/4)·∫ x²/(1 + x⁴)^(5/4)   (Rubi's form).
#include "expression.h"

// ∫ f by the reduction when f is c·x^m·(a + b·x^n)^p and some member integrates (integral: the elliptic route, not
// reduced again), checked; NULL otherwise
Expr* binomial_reduced(const Expr* f, Expr* (*integral)(const Expr*));

#endif
