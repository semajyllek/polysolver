#ifndef SURDFOLD_H
#define SURDFOLD_H

#include "expression.h"

// e with each product's constant factors multiplied into one exact constant (surd.c monomials, trig-free), the
// rational content of a polynomial factor c·x^k among them, the constant terms of each sum joined, and a
// one-monomial constant times a sum distributed over it; values unchanged; takes e
Expr* fold_surd_products(Expr* e);

#endif
