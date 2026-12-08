#ifndef TRIGROOTS_H
#define TRIGROOTS_H

// The algebraic part of a half-angle elliptic answer written back in the integrand's own roots (trigroots.c):
// Σ q_i(t)·ρ(t) with t = tan(A/2) becomes S(sin A, cos A)·Π sqrt(g_j), S = ±(Σ q_i)·ρ/Π sqrt(g_j(t)) rational in t.
#include "expression.h"

enum { MAX_WRITTEN = 6 };

// the integrand's square roots sqrt(g_j) (in x), their radicands in t (written as x), A and tan(A/2)
typedef struct {
    Expr* roots[MAX_WRITTEN];
    Expr* squares[MAX_WRITTEN];
    int n;
    const Expr* A;
    const Expr* tangent;
} WrittenRoots;

// G (an answer in t) with its root terms as S·Π sqrt(g_j) (sign ±1 picks the square root of S²) and the rest at
// t = tan(A/2); NULL when the terms do not share one product of roots or S is not rational in t
Expr* answer_in_written_roots(const Expr* G, const WrittenRoots* w, int sign);

#endif
