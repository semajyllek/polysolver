#ifndef ELLIPTIC_H
#define ELLIPTIC_H

// Elliptic integrals of the first and second kind in Legendre's form (elliptic.c): ∫ (A + B·ρ) dx with ρ the product
// of the integrand's square roots and ρ² a cubic with three rational roots or a biquadratic (elliptic.c), as a rational integral, an algebraic part
// (Q·ρ) and R·(A·elliptic_f(φ, m) + B·elliptic_e(φ, m)), R locally constant. NULL with *why otherwise (the third
// kind, other radicands). For the integrand as given, after a proof that there is no elementary antiderivative.
#include "expression.h"

Expr* integrate_elliptic(const Expr* f, const char** why);

#endif
