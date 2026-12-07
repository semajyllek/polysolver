#ifndef SERIES_H
#define SERIES_H

// Truncated generalized power series in t → 0+ (series.c): Σ c_k·t^((val + k)/n) for k < count, plus O(t^(order/n))
// with order = val + count, coefficients exact in the constant field of limconst.h. A series whose known
// coefficients are all zero has count 0 (only its order is known).
#include "limconst.h"

typedef struct {
    long n;                     // the exponent step 1/n
    long val;                   // the first exponent's numerator
    int count;
    PFrac* c;
} Series;

extern const char* const SER_MORE_TERMS;                   // the reason a computation needs more terms: retried

Series ser_constant(const PFrac* c, int count);             // c + O(t^count)
Series ser_monomial(long num, long den, int count);         // t^(num/den) with count terms of precision
Series ser_copy(const Series* a);
void   ser_free(Series* a);
long   ser_order_num(const Series* a, long n);              // the O-term's exponent in steps of 1/n (n a multiple)
void   ser_normalize(Series* a);                            // leading zero coefficients dropped (val moved up)

Series ser_add(const Series* a, const Series* b, int sign);
Series ser_mul(const Series* a, const Series* b);
bool   ser_inverse(const Series* a, Series* out);           // false when a has no known nonzero term
Series ser_derivative(const Series* a);                     // d/dt
Series ser_integral(const Series* a);                       // ∫ dt, constant 0 (no t^(−1) term: refused upstream)
bool   ser_has_reciprocal(const Series* a);                 // a term t^(−1) (its integral is a log)

// functions of a series; false with f->why (or f->restart) when they leave the field or need a log or an
// essential singularity
bool ser_exp(ConstField* f, const Series* a, Series* out);
bool ser_ln(ConstField* f, const Series* a, Series* out);   // ln|a|
bool ser_sin_cos(ConstField* f, const Series* a, Series* s, Series* c);
bool ser_power(ConstField* f, const Series* a, const Rational* r, Series* out);
bool ser_inverse_function(ConstField* f, const Series* a, int kind, Series* out);   // kind: an EXPR_ATAN .. EXPR_ATANH

#endif
