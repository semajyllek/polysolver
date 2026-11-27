// Real forms of RootSums over an even quartic c4·t⁴ + c2·t² + c0: ln and atan terms with radical
// constants (rootreal.c).
#ifndef ROOTREAL_H
#define ROOTREAL_H

#include "expression.h"

Expr* rootsum_real_form(const Expr* R);   // NULL when R is no RootSum over an even quartic
Expr* real_rootsums(const Expr* F);       // F with each such RootSum among its summands rewritten

#endif
