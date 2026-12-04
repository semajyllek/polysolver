#ifndef PARAMQUAD_H
#define PARAMQUAD_H

// One square root of a quadratic with parameters (paramquad.c: Euler's substitutions; paramquadred.c: the reduction
// to simple poles that runs first).
#include "paramint.h"
#include "pfrac.h"

// a + b·y with y = sqrt(Q), a and b in K(x)
typedef struct {
    PFrac a, b;
} SqrtPair;

void        sqrt_pair_free(SqrtPair* p);
SqrtPair    sqrt_pair_mul(const SqrtPair* u, const SqrtPair* v, const PFrac* q);   // with y² = q
SqrtPair    sqrt_pair_const(PFrac a);                   // a + 0·y, a taken
SqrtPair    sqrt_pair_add(const SqrtPair* u, const SqrtPair* v, int sign);
bool        sqrt_pair_div(const SqrtPair* u, const SqrtPair* v, const PFrac* q, SqrtPair* out);   // false: norm 0
bool        sqrt_pair_power(const SqrtPair* u, long n, const PFrac* q, SqrtPair* out);        // |n| ≤ 64
bool        sqrt_pair_of(const Expr* e, const PFrac* q, SqrtPair* out);     // e as a + b·sqrt(q); false otherwise
bool        quad_half_power(const Expr* e, long* k);   // e = B^(k/2), k odd (sqrt: k = 1); false otherwise
const Expr* quad_root_base(const Expr* e);             // B of such a node

// ∫ f = algebraic + ∫ rational + ∫ rest, with rest = V/(D*·y) having only simple poles in x
typedef struct {
    Expr* algebraic;            // (U/D⁻)·sqrt(Q); NULL when U = 0
    Expr* rational;             // a, NULL when 0 (integrated apart: Euler's substitution would swell a polynomial)
    Expr* rest;                 // V/(D*·sqrt(Q)), NULL when 0
    ParamAnswer conditions;     // the denominators of the solution, as conditions p ≠ 0
} QuadReduction;

// the reduction of ∫ e, e = a + b·sqrt(q); false when there is nothing to reduce (no repeated factor in the
// denominator of b·q and no polynomial part) or the linear system has no solution (a pole where q vanishes)
bool reduce_quadratic_root(const Expr* e, const PFrac* q, const ParamAssumptions* assume, QuadReduction* out);
void quad_reduction_free(QuadReduction* r);

// into ← into + from (from freed) when one of them is a single case without signs; false otherwise (paramquadeven.c)
bool param_join(ParamIntegral* into, ParamIntegral* from);

// ∫ b·sqrt(q) for q = α·x² + γ when b·q's denominator has a factor besides x and q: s = sqrt(q) for b's odd part,
// w = x/sqrt(q) for its even part, both rational (paramquadeven.c); false when it does not apply
bool integrate_even_root(const Expr* e, const PFrac* q, const ParamAssumptions* assume, ParamIntegral* out);

#endif
