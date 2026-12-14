#ifndef MPOLY_H
#define MPOLY_H

// Polynomials over Q in x and the parameters (single letters other than x, e and i): sparse, with the terms sorted
// in lex order with x first, then a, b, c, ... (so a polynomial reads as Σ c_k(a, b, ...)·x^k from the top). Values
// are owned by the caller and passed by value, like the coefficient types of kpoly_tmpl.h.
#include <stdbool.h>
#include "rational_num.h"
#include "polynomial.h"

#define MP_VARS 26                                      // one slot per letter, 'a' + i

typedef struct {
    Rational c;
    int e[MP_VARS];                                     // the exponent of each letter
} MTerm;

typedef struct {
    MTerm* t;                                           // in descending order (mp_cmp), no zero coefficients
    int n;
} MPoly;

bool mv_is_letter(char letter);                         // a letter that can be a variable: a .. z but e and i
MPoly mv_zero(void);
MPoly mv_const(const Rational* c);
MPoly mv_const_si(long c);
MPoly mv_var(char letter);                              // x or a parameter
MPoly mv_copy(const MPoly* a);
void  mv_free(MPoly* a);

bool mv_is_zero(const MPoly* a);
bool mv_is_const(const MPoly* a);                       // no variable (zero included)
bool mv_has_params(const MPoly* a);                     // a letter other than x
bool mv_eq(const MPoly* a, const MPoly* b);
int  mv_degree(const MPoly* a, char letter);            // -1 for 0

MPoly mv_add(const MPoly* a, const MPoly* b, int sign); // a ± b
MPoly mv_mul(const MPoly* a, const MPoly* b);
MPoly mv_scale(const MPoly* a, const Rational* c);
MPoly mv_pow(const MPoly* a, unsigned k);
MPoly mv_derivative(const MPoly* a, char letter);
MPoly mv_coeff(const MPoly* a, char letter, int k);    // the coefficient of letter^k (letter removed)
MPoly mv_times_power(const MPoly* a, char letter, int k); // a·letter^k
bool  mv_divexact(const MPoly* a, const MPoly* b, MPoly* quotient);   // a = quotient·b exactly; false otherwise

// gcd over Q, normalized by mv_primitive (1 when a and b have no common factor)
MPoly mv_gcd(const MPoly* a, const MPoly* b);
MPoly mv_gcd_prs(const MPoly* a, const MPoly* b);       // the same without the modular gcd (a test's reference)
// the gcd by Brown's dense modular algorithm, certified by exact division (mpolymod.c); false when it gives up
bool  mv_modular_gcd(const MPoly* a, const MPoly* b, MPoly* out);
bool  mv_modular_cheap(const MPoly* a, const MPoly* b);   // whether the dense images are few (<= 1,000 points)
// the gcd of the coefficients of the powers of letter, normalized like mv_gcd
MPoly mv_content(const MPoly* a, char letter);
// r with r² = a (r's leading coefficient positive); false when a is not a square over Q
bool  mv_sqrt(const MPoly* a, MPoly* root);
// a = unit·p, p with integer coefficients of gcd 1 and a positive leading coefficient; p returned, unit in *unit
MPoly mv_primitive(const MPoly* a, Rational* unit);
// s with s² the largest square dividing a in its letters, primitive (1 when none, or a has more than 30 terms)
MPoly mv_square_part(const MPoly* a);

// a with letter replaced by the polynomial value
MPoly mv_substitute(const MPoly* a, char letter, const MPoly* value);
// a with each parameter replaced by values[letter - 'a'] (x kept): a polynomial in x
Polynomial* mv_specialize(const MPoly* a, const Rational* values);
MPoly mv_from_poly(const Polynomial* p);                // a polynomial in x
Polynomial* mv_to_poly(const MPoly* a);                 // a with no parameters, as a polynomial in x

#endif
