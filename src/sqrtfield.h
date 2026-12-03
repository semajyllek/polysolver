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

// where x ranges: the line, x > 0 (x = e^(g·t)), or -1 < x < 1 (x = sin or cos of g·t)
typedef enum { SQF_LINE, SQF_POSITIVE, SQF_UNIT } SqfDomain;

// sin(k·g·t) and cos(k·g·t) in x and the reserved root y0 = U[0]: x = tan(g·t) (cos = 1/y0, sin = x/y0,
// y0² = 1 + x²), x = sin(g·t) (cos = y0, y0² = 1 - x²), or x = cos(g·t) (sin = y0)
typedef enum { SQF_TAN, SQF_SIN, SQF_COS } SqfTrigKind;
typedef struct {
    SqfTrigKind kind;
    long g;
} SqfTrig;

// the radicands, each ±m·w (w primitive, lc(w) > 0, m a square-free integer), and why a conversion failed;
// on a domain other than the line, a square h² with no root inside comes out of a root as ±h; with trig,
// sin/cos convert through U[0], which no written root may reuse (the first `reserved` roots). A sign root
// (sign[i]) is |p| = sqrt(p²) for an irreducible p: y_i² = p² and y_i' = (p'/p)·y_i like any root, and
// y_i/p = ±1 is constant where p ≠ 0. exact_quotients writes sqrt(P/Q) as sqrt(P·Q)/|Q|, equal to it wherever
// Q ≠ 0, instead of sqrt(P)/sqrt(Q), equal only where P/Q > 0 (shorter, but wrong where two imaginary roots
// make the integrand real: x^(7/2)/sqrt(2 + 3/x) on (-3/2, 0))
typedef struct {
    int n;
    Polynomial* U[SQF_ROOTS];
    bool sign[SQF_ROOTS];
    const char* why;
    SqfDomain domain;
    const SqfTrig* trig;
    int reserved;
    bool exact_quotients;
} SqfCtx;

// Σ c[S]·y_S for S < size (a power of 2, at most 2^n); the coefficients beyond are 0
typedef struct {
    int size;
    QFn c[SQF_SLOTS];
} Sqf;

bool sqf_form(const Expr* e, SqfCtx* c, Sqf* f);   // e's roots join c's (it may hold some); false with c->why
SqfCtx sqf_trig_ctx(const SqfTrig* t);             // the context with y0 reserved
bool sqf_form_dx(const Expr* e, SqfCtx* c, Sqf* f); // e·dt/dx for e in t (c->trig), as an integrand in x
bool sqf_linear(const Expr* arg, long* k);         // arg = k·x, k a nonzero integer
bool sqf_in_domain(SqfDomain d, double x);
void sqf_ctx_free(SqfCtx* c);
SqfCtx sqf_ctx_copy(const SqfCtx* c);
void sqf_free(Sqf* f);
QFn sqf_take(Sqf* f, int S);                       // c[S] (0 beyond size), moved out: f keeps 0 there
Sqf sqf_deriv(const SqfCtx* c, const Sqf* f);
Expr* sqf_expr(const SqfCtx* c, const Sqf* f);     // Σ c_S·y_S over one denominator
Expr* sqf_root_expr(const SqfCtx* c, int S);       // y_S as sqrt(U_i)·sqrt(U_j)·...
Polynomial* sqf_root_product(const SqfCtx* c, int S); // the product of the U_i for i in S
int sqf_sign_mask(const SqfCtx* c);                // the sign roots as a bit mask
Polynomial* sqf_sign_product(const SqfCtx* c, int T); // Π p_i over the sign roots |p_i| in T
Sqf sqf_fix_signs(const SqfCtx* c, const Sqf* f, const int* sgn); // each sign root |p_i| as sgn[i]·p_i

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
