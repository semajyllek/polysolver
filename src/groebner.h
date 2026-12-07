#ifndef GROEBNER_H
#define GROEBNER_H

// Gröbner bases over Q (gpoly.c, groebner.c, gbio.c): Buchberger's algorithm over Q with monic polynomials (a
// fraction-free version let coefficients swell to 1,000 times the basis's size in lex), sugar selection and
// Gebauer–Möller's criteria, in lex, grlex or grevlex order. Every letter is a variable, ordered x first, then
// a .. z alphabetically (e and i are reserved by the parser). Bases print primitive over Z, leading coefficient > 0.
#include <gmp.h>
#include <stdbool.h>

enum { GB_MAX_VARS = 24 };

typedef enum { ORDER_LEX, ORDER_GRLEX, ORDER_GREVLEX } MonoOrder;

typedef struct {
    mpq_t c;
    int e[GB_MAX_VARS];
    int deg;                    // Σ e
} GTerm;

// a polynomial with rational coefficients, its terms in descending order
typedef struct {
    GTerm* t;
    int n, cap;
    long sugar;
} GPoly;

// the variables in use and the order
typedef struct {
    int nvars;
    char letters[GB_MAX_VARS];  // variable i's letter (index 0 the largest)
    MonoOrder order;
} GRing;

// --- polynomials (gpoly.c) ---
int   gp_mono_cmp(const GRing* r, const int* a, const int* b);          // > 0 when a > b in the order
GPoly gp_zero(void);
GPoly gp_copy(const GPoly* f);
void  gp_free(GPoly* f);
void  gp_append(GPoly* f, const mpq_t c, const int* e, int nvars);    // a term below the others (copied)
void  gp_sort(const GRing* r, GPoly* f);                                // terms sorted, like ones combined, zeros dropped
void  gp_monic(GPoly* f);                                               // divided by its leading coefficient
void  gp_primitive_integers(GPoly* f);                                  // denominators cleared, content out, lc > 0 (output)
GPoly gp_combine(const GRing* r, const GPoly* f, const GPoly* g, const mpq_t b, const int* m);   // f − b·m·g
bool  gp_divides(const GRing* r, const int* a, const int* b);          // monomial a | b
long  gp_coefficient_bits(const GPoly* f);                              // the largest coefficient's size

// --- bases (groebner.c) ---
typedef struct {
    GPoly* polys;
    int n;
    const char* reason;         // why there is no basis (over the budget)
} GBasis;

// the reduced Gröbner basis of the inputs (monic, sorted by leading monomial);
// false with out->reason when it is past the budget
bool  groebner_basis(const GRing* r, const GPoly* inputs, int n, GBasis* out);
GPoly gp_reduce(const GRing* r, const GPoly* f, const GPoly* basis, int n);   // f's normal form (monic)
GPoly gp_normal_form(const GRing* r, const GPoly* f, const GPoly* basis, int n);   // the same, not rescaled (linear)
bool  groebner_certified(const GRing* r, const GPoly* inputs, int n, const GBasis* g);   // every input and S-pair → 0, reduced
void  free_basis(GBasis* g);

// --- text (gbio.c) ---
// "x^2 + y^2 - 1, x - y" (or with [ ]): the polynomials and the ring of their letters; false with *why
bool  gb_parse(const char* text, MonoOrder order, GRing* r, GPoly** polys, int* n, const char** why);
char* gb_poly_to_string(const GRing* r, const GPoly* f);
char* gb_basis_to_string(const GRing* r, const GBasis* g);             // "[g1, g2, ...]"

#endif
