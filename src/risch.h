#ifndef RISCH_H
#define RISCH_H

#include "expression.h"

// Integration over Q(x)(θ) by the Risch algorithm, θ = exp(v) (v a nonconstant polynomial),
// θ = ln(u) (u a nonconstant rational function) or θ = tan(H) (tanfield.h), for rational
// functions of θ with coefficients in Q(x) (expfield.h); sin/cos without a sum in a
// denominator, and several exponentials, as exponential sums over Q(i)(x) (expsum.h). The answer is exact, or a proof that no elementary
// antiderivative exists, or "unsupported" for input outside the setting.
typedef ps_risch_status RischStatus;
#define RISCH_OK PS_RISCH_OK
#define RISCH_NONELEMENTARY PS_RISCH_NONELEMENTARY
#define RISCH_UNSUPPORTED PS_RISCH_UNSUPPORTED

typedef ps_risch_result RischResult;

RischResult integrate_exp(const Expr* f);
RischResult integrate_ln_trig(const Expr* f);          // ln with sin/cos: u = ln(L) or by parts (sqrtparts.c)
RischResult integrate_ln_substituted(const Expr* f);   // lnsubst.c: x = (e^u - b)/a, u = ln(a·x + b)
// sqrtsubst.c: ∫ f through u = 1/(x - c) when every exp/sin/cos argument is a polynomial in it, at least one
// nonconstant; false (out untouched) when that does not apply
bool integrate_inverted(const Expr* f, RischResult* out);

// d/dx of f in the same setting; NULL (and *reason) when f is outside it
Expr* differentiate_exp(const Expr* f, const char** reason);

// f in canonical form (Σ a_k·exp(k·v), or a reduced fraction in θ); NULL (and *reason) outside the setting
Expr* simplify_exp(const Expr* f, const char** reason);

#endif
