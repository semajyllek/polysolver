#ifndef GSERIES_H
#define GSERIES_H

// Sparse series in ω → 0+ with exact constant exponents (gseries.c), for Gruntz's rewrites whose ratios are
// irrational (3^x = ω^(ln 3/ln 2)·... beside 2^x = ω^(−1)): Σ c_i·ω^(e_i) with e_i ascending, plus O(ω^order)
// unless exact. Exponents are constants of the field (limconst.h), ordered by their exact signs; coefficients may
// hold Gruntz's slower letters. Functions keep a relative precision rel (a positive rational) past the leading term.
#include "limconst.h"

typedef struct {
    PFrac e;                    // the exponent (a constant)
    PFrac c;                    // the coefficient
} GTerm;

typedef struct {
    GTerm* t;
    int n;
    bool exact;                 // no O-term
    PFrac order;                // the O-term's exponent (unused when exact)
} GSeries;

typedef struct {
    ConstField* f;
    PFrac rel;                  // terms kept past the leading one, as an exponent distance
} GCtx;

GSeries gs_constant(const PFrac* c);                        // exactly c
GSeries gs_monomial(const PFrac* c, const PFrac* e);        // exactly c·ω^e
GSeries gs_copy(const GSeries* a);
void    gs_free(GSeries* a);
void    gs_scale(GSeries* a, const PFrac* k);               // each coefficient times k

// false with ctx->f->why (an exponent order undecided, a function outside the field, a pole inside exp/sin/cos)
bool gs_add(GCtx* ctx, const GSeries* a, const GSeries* b, GSeries* out);
bool gs_mul(GCtx* ctx, const GSeries* a, const GSeries* b, GSeries* out);
bool gs_inverse(GCtx* ctx, const GSeries* a, GSeries* out);
bool gs_exp(GCtx* ctx, const GSeries* a, GSeries* out);
bool gs_ln(GCtx* ctx, const GSeries* a, const PFrac* log_omega, GSeries* out);   // ln|a|, ln ω = log_omega
bool gs_power(GCtx* ctx, const GSeries* a, const Rational* r, GSeries* out);
bool gs_sin_cos(GCtx* ctx, const GSeries* a, GSeries* s, GSeries* c);

#endif
