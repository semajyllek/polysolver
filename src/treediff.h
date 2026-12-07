#ifndef TREEDIFF_H
#define TREEDIFF_H

// d/dx of a tree as written, special functions included (treediff.c); NULL for a node it does not know (RootSum,
// inverse functions other than atan). Unsimplified: for numeric checks of answers.
#include "expression.h"

Expr* tree_derivative(const Expr* e);

#endif
