#ifndef PFRAC_H
#define PFRAC_H

// Rational functions in x and the parameters: num/den reduced by the gcd, den with integer coefficients of gcd 1 and
// a positive leading coefficient (x first, then a, b, ...), so equal functions have equal forms and zero is num = 0.
// Value semantics like the coefficient types of kpoly_tmpl.h (the field K = Q(a, b, ...) of stage 2 is the case
// with no x).
#include "mpoly.h"

typedef struct PFrac {
    MPoly num, den;
} PFrac;

PFrac pq_from_mp(MPoly num);                            // num/1, num taken
bool  pq_make(MPoly num, MPoly den, PFrac* out);        // num/den reduced, both taken; false when den = 0
PFrac pq_square_part(const PFrac* a);                   // s with s² the letters' square part of a (mv_square_part of each side)
PFrac pq_coprime(MPoly num, MPoly den);               // num/den known coprime, den ≠ 0: normalized, no gcd
PFrac pq_const_si(long c);
PFrac pq_copy(const PFrac* a);
void  pq_free(PFrac* a);

bool pq_is_zero(const PFrac* a);
bool pq_has_params(const PFrac* a);
bool pq_has_x(const PFrac* a);
bool pq_eq(const PFrac* a, const PFrac* b);

PFrac pq_add(const PFrac* a, const PFrac* b, int sign);   // a ± b
PFrac pq_mul(const PFrac* a, const PFrac* b);
bool  pq_div(const PFrac* a, const PFrac* b, PFrac* out); // false when b = 0
bool  pq_pow(const PFrac* a, long k, PFrac* out);         // false for 0^k, k < 0
PFrac pq_derivative(const PFrac* a, char letter);

bool  pq_is_atomic(const PFrac* a);                     // one letter or number: no parentheses as a divisor
bool  pq_is_power(const PFrac* a);                      // one letter to a power: none either (x / b^2)
char* pq_to_string(const PFrac* a);                     // re-parseable: "(a + 2*b)*x^2 - c", "x / (a*x + b)"

#endif
