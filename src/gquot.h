#ifndef GQUOT_H
#define GQUOT_H

// Linear algebra in the quotient by a zero-dimensional ideal (gquot.c): its standard monomials, normal forms as
// coordinate vectors, products, and an incremental elimination that finds minimal polynomials.
#include "groebner.h"

typedef struct {
    const GRing* r;
    const GBasis* g;
    int dim;                    // D, the number of standard monomials (−1: past the budget)
    int* mono;                  // D exponent vectors of GB_MAX_VARS ints, ascending in the order
} Quotient;

// the standard monomials; false when the ideal is not zero-dimensional or there are more than max_dim of them
bool   quotient_make(Quotient* q, const GRing* r, const GBasis* g, int max_dim);
void   quotient_free(Quotient* q);
mpq_t* quotient_vector(const Quotient* q, const GPoly* nf);                    // a normal form's coordinates (new)
GPoly  quotient_multiply(const Quotient* q, const GPoly* a, const GPoly* b);    // NF(a·b)
void   free_vector(mpq_t* v, int n);

// multiplication by x_v in the quotient: column j holds NF(x_v·b_j)'s coordinates (dim × dim, row-major [i·dim + j])
mpq_t* quotient_matrix(const Quotient* q, int v);
void   free_matrix(mpq_t* m, int dim);
mpq_t* matrix_times(const mpq_t* m, const mpq_t* v, int dim);                  // m·v (new)
int    quotient_one(const Quotient* q);                                         // the index of the monomial 1

// rows of vectors in echelon form, each with its combination of the powers added so far
typedef struct {
    int dim, rows;
    mpq_t** row;
    mpq_t** combo;              // dim + 1 coefficients of the powers u^0 .. u^dim
    int* pivot;
} Elimination;

void   elimination_init(Elimination* e, int dim);
void   elimination_free(Elimination* e);
// u^power's vector v (taken): true with *relation = Σ c_i·u^i = 0 (c_power = 1) when it depends on the rows,
// false when it was added as a new row
bool   elimination_add(Elimination* e, mpq_t* v, int power, mpq_t** relation);
// v as Σ c_i·u^i over the rows' powers (dim + 1 coefficients, new); NULL when v is not in their span
mpq_t* elimination_express(const Elimination* e, const mpq_t* v);

#endif
