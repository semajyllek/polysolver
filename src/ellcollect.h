#ifndef ELLCOLLECT_H
#define ELLCOLLECT_H

// Sums of elliptic answers with their elliptic terms collected (ellcollect.c): Σ c_k·(A_k + Σ n_kj·N_j) with numbers
// n_kj and elliptic terms N_j becomes Σ c_k·A_k + Σ_j (Σ_k n_kj·c_k)·N_j, each node once, as Rubi writes them.
#include "expression.h"

enum { MAX_SUM_TERMS = 64 };

bool expr_has_elliptic(const Expr* e);                      // an elliptic_f, _e or _pi node anywhere in e

// a sum's terms (+ and −, negations) with their signs; ok false past MAX_SUM_TERMS
typedef struct {
    const Expr* term[MAX_SUM_TERMS];
    int sign[MAX_SUM_TERMS];
    int n;
    bool ok;
} SumTerms;

void sum_terms_of(const Expr* e, int sign, SumTerms* t);

// answer_cost with each elliptic node counted as exp(φ + m) (within one node of SymPy's count; the reader has no commas)
int elliptic_answer_cost(const Expr* e);
// x as the caller will put it back (t = ρ·x + σ of the letters route), so the forms chosen in the letter-free variable
// are measured as they will read (a repeated x costs ρ each time); NULL for none; returns the setting it replaces
const Expr* elliptic_cost_put_back(const Expr* x_as);

// Σ coefs[k]·answers[k] (a coefficient NULL for 1) with the elliptic terms collected; NULL when there are none to join
Expr* elliptic_collected(Expr* const* coefs, Expr* const* answers, int n);

#endif
