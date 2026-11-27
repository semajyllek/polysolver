// Q(x)(y_1, ..., y_n), y_i = sqrt(U_i) for independent radicands (no product of them is a square
// in Q(x), n <= 4): elements Σ_S c_S·y_S over subsets S of the roots (bit masks), y_S the product
// of the y_i for i in S. Conversion from expressions, arithmetic, derivative and output; the
// one-root field and integration (which splits f by S) are in algsqrt.c.
#ifndef SQRTFIELD_H
#define SQRTFIELD_H

#include "expression.h"
#include "expfield.h"
#include "roots.h"

#define SQF_ROOTS 4
#define SQF_SLOTS (1 << SQF_ROOTS)

// the radicands, each ±m·w (w primitive, lc(w) > 0, m a square-free integer), and why a conversion failed;
// positive: x > 0 only (x = e^(g·t)), where a square h² with no root x > 0 comes out of a root as ±h
typedef struct {
    int n;
    Polynomial* U[SQF_ROOTS];
    const char* why;
    bool positive;
} SqfCtx;

// Σ c[S]·y_S for S < size (a power of 2, at most 2^n); the coefficients beyond are 0
typedef struct {
    int size;
    QFn c[SQF_SLOTS];
} Sqf;

bool sqf_form(const Expr* e, SqfCtx* c, Sqf* f);   // e's roots join c's (it may hold some); false with c->why
void sqf_ctx_free(SqfCtx* c);
SqfCtx sqf_ctx_copy(const SqfCtx* c);
void sqf_free(Sqf* f);
QFn sqf_take(Sqf* f, int S);                       // c[S] (0 beyond size), moved out: f keeps 0 there
Sqf sqf_deriv(const SqfCtx* c, const Sqf* f);
Expr* sqf_expr(const SqfCtx* c, const Sqf* f);     // Σ c_S·y_S over one denominator
Expr* sqf_root_expr(const SqfCtx* c, int S);       // y_S as sqrt(U_i)·sqrt(U_j)·...
Polynomial* sqf_root_product(const SqfCtx* c, int S); // the product of the U_i for i in S

Polynomial* sqf_normal_radicand(const Polynomial* g, Rational* r); // U with sqrt(g) = r·sqrt(U)
bool sqf_is_square(const Polynomial* p);           // a square in Q[x] (content and factors)
bool sqf_rational_square(const Rational* q);       // q = r² for a rational r
bool sqf_same_poly(const Polynomial* p, const Polynomial* q);
bool sqf_constant_of(const Expr* e, Rational* k);  // e a rational constant (an exponent): its value

// the real line cut at the real roots of P, the square-free part of W (NULL for a constant W), isolated in L;
// sample points k = 0 .. L.count: left of every root, strictly between two (refined as needed), right of all
typedef struct {
    Polynomial* P;
    RootIntervalList L;
} SqfCuts;
SqfCuts sqf_cuts(const Polynomial* W);
void sqf_cut_point(SqfCuts* C, int k, Rational* pt);
void sqf_cuts_free(SqfCuts* C);

#endif
