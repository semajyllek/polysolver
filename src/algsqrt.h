// One square root: expressions in x and y = sqrt(U), U a polynomial, as elements a + b·y of
// Q(x)(y) (a, b ∈ Q(x)). simplify and differentiate work for any U; integrate needs deg U <= 2:
// the conic y² = U is parametrized rationally (Euler's substitutions, or a line through a
// rational point), the integral becomes a rational one in t, and t = T(x, y) is substituted
// back. Without a rational point, partial fractions and Hermite steps reduce b·y to λ/y and
// simple poles r/(d·y), whose ln/atan or RootSum terms come from sqrtlog.c. deg U >= 3 (elliptic
// and beyond), and poles whose residues generate only part of Q(ρ), are unsupported,
// except binomials U = x^j·(a + b·x^n): Chebyshev's theorem gives a substitution or a proof. Several
// independent radicands (sqrtfield.c) integrate piece by piece: c_S·y_S as one root of the product
// of the U_i in S, the roots put back unmerged; definite integrals need one root.
#ifndef ALGSQRT_H
#define ALGSQRT_H

#include "expression.h"
#include "risch.h"
#include "definite.h"
#include "sqrtfield.h"

bool expr_has_sqrt(const Expr* e);                          // sqrt(...) or a non-integer power
RischResult integrate_sqrt(const Expr* f);                  // RISCH_OK, a proof only by Chebyshev (binomials), or UNSUPPORTED; also B^(p/q) (fracpow.c)
Expr* differentiate_sqrt(const Expr* f, const char** why);  // NULL with *why on failure
Expr* simplify_sqrt(const Expr* f, const char** why);

// ∫_a^b f for rational or infinite bounds (sqrtdef.c): exact when the antiderivative's values (or its
// limit at ∞) are found, always with tanh-sinh quadrature; an error for a range where sqrt(U) is not
// real, f has a pole, or f decays no faster than 1/x at an infinite end
DefiniteResult integrate_definite_sqrt(const Expr* f, const Bounds* ab);

// for definite integrals (sqrtdef.c): f = a + b·sqrt(U), U NULL when f has no root, with
// a = num_a/den_a and b = num_b/den_b (denominators monic)
typedef struct {
    Polynomial *U, *num_a, *den_a, *num_b, *den_b;
} SqrtShape;
bool sqrt_shape(const Expr* f, SqrtShape* s, const char** why);
void sqrt_shape_free(SqrtShape* s);
// the value at x0 of g, an expression in x and sqrt(U), as a constant r1 + r2·sqrt(m); a limit
// through the conjugate where a denominator vanishes (((y - 1)/x at 0); NULL when g is infinite
// there or not of that form
Expr* sqrt_value_at(const Expr* g, const Polynomial* U, const Rational* x0);

// --- internal, shared with sqrttrig.c ---

// where the variable ranges, and trig: the integrand is in t, converted with sin/cos through the reserved root
typedef struct {
    SqfDomain domain;
    const SqfTrig* trig;
    bool exact_quotients;                                            // SqfCtx.exact_quotients
} SqrtSetup;
RischResult integrate_algebraic(const Expr* f, const SqrtSetup* s);   // ∫ f (times dt/dx with trig) in x
bool sqrt_agrees(const Expr* F, const Expr* f);                        // F' ≈ f where f is real (a loose check)
// F' ≈ f to about 1e-6 at fixed points and pts[0 .. n-1] where f is real: how many agree, -1 at a disagreement
int sqrt_agree_points(const Expr* F, const Expr* f, const double* pts, int n);
bool sqrt_real_at(const Expr* f, double x0);                            // f finite and real at x0 (evaluated over C)
// F' ≈ f at pts[0 .. n-1] only (no fixed points), to the given tolerance, a real argument above 1 on the cut of asin,
// acos, atanh taken from below (-0·i, mpmath's side) or above (+0·i, C's): how many agree, -1 at a disagreement
typedef struct {
    const double* pts;
    int n;
    bool below;
    double cap;                                                 // skip points where |f| is above it
    double rel;                                                 // the relative tolerance (1e-4: gross errors only)
    double scale;                                               // the size of f it is relative to; 0: 1e-3 of the largest |f|
} PointSet;
int sqrt_agree_only(const Expr* F, const Expr* f, const PointSet* points);
extern const char CHEBYSHEV_PROOF[];
// a rational parametrization of y² = U, deg U = 1 or 2: x = X(t), y = Y(t), and t = Ta(x) + Tb(x)·y; false for a
// conic without a rational point
typedef struct {
    QFn X, Y, Ta, Tb;
} ConicParam;
bool conic_param(const Polynomial* U, ConicParam* out);
void conic_param_free(ConicParam* C);                                   // the reason of Chebyshev's proofs (algsqrt.c, fracpow.c)
RischResult integrate_trig_root(const Expr* f, bool exact_quotients);  // sqrttrig.c: x = tan, sin or cos of g·t
// elliptic integrals of roots of sin and cos of one linear A (multiples m·A only): t = tan(A/2) makes them algebraic
// for integrate_elliptic, t put back as sin(A/2)/cos(A/2) and checked; NULL with *why (sqrttrig.c)
Expr* integrate_trig_elliptic(const Expr* f, const char** why);
RischResult integrate_sqrt_plain(const Expr* f);                       // integrate_sqrt without substitutions
// In these comments U is the radicand, b the cofactor of y = sqrt(U), Q the algebraic part, P/D the log part.
// Q with ∫ b·sqrt(U) = Q·sqrt(U) exactly, for any deg U (algpart.c); false when there is none
bool algebraic_antiderivative(const Polynomial* radicand, const QFn* cofactor, QFn* answer);
// b·y = (Q·y)' + P/(D·y), y = sqrt(U), D the distinct factors of b's denominator off U (monic), deg P bounded by
// deg D + genus (algpart.c); false when D = 1 or there is no such split
typedef struct {
    QFn algebraic;                                                      // Q
    Polynomial *log_numerator, *log_denominator;                        // P, D
} HermiteLog;
bool hermite_log_split(const Polynomial* radicand, const QFn* cofactor, HermiteLog* out);
void hermite_log_free(HermiteLog* split);
// b·y = (Q·y)' + P/y with no poles off U and P ≠ 0 with no residues (deg P <= 2g - 1, or <= 2g with no x^g for even
// deg U; U squarefree): then ∫ b·y is not elementary. The x^j·dx/y in that range are independent modulo exact
// differentials, an elementary integral of a differential without residues is algebraic (Liouville), and one
// regular off ∞ would make P·dx/y exact (algpart.c)
bool first_kind_remains(const Polynomial* radicand, const QFn* cofactor);
bool squarefree_root(const Polynomial* radicand);                       // no repeated factor (algpart.c)
bool no_residue_rest(const Polynomial* radicand, const Polynomial* rest);   // rest ≠ 0 in that range: rest·dx/y is not exact
extern const char ELLIPTIC_PROOF[];
// genus 1 (a squarefree cubic radicand, or a quartic with a rational root): the residues of cofactor·sqrt(radicand), all
// at rational points, split by square class, give a rational point of a twist of order above 12, so not torsion (Mazur)
// and the integral is not elementary (mazur.c)
bool torsion_refutes(const Polynomial* radicand, const QFn* cofactor);
// a quartic radicand U with a rational root r as the cubic V(t) = t^4·U(r + 1/t), with b·sqrt(U) dx = B·sqrt(V) dt for
// t = 1/(x - r) (b the cofactor, B the new one); false without a rational root (mazur.c)
typedef struct {
    Polynomial* radicand;                                               // V
    QFn cofactor;                                                       // B
} Cubic;
bool quartic_as_cubic(const Polynomial* radicand, const QFn* cofactor, Cubic* out);
extern const char MAZUR_PROOF[];
bool sqrt_is_proof(const char* why);                                    // why is the reason of a proof
// ∫ b·y as Q·y plus logarithms (trager.c): residues ±sqrt(s), s rational, at the simple poles off U; NULL otherwise,
// with *first_kind set when the logs leave R·dx/y with no_residue_rest(U, R) (then ∫ b·y is not elementary)
Expr* algebraic_with_logs(const Polynomial* radicand, const QFn* cofactor, bool* first_kind);
// λ·ln|A + B·y| with ∫ P/y = it, deg U even, residues at the places at infinity only (pell.c); NULL otherwise,
// *first_kind as for algebraic_with_logs
Expr* pell_log_part(const Polynomial* radicand, const Polynomial* numerator, bool* first_kind);
RischResult integrate_sqrt_parts(const Expr* integrand);              // sqrtparts.c: by parts, ln of algebraic functions
RischResult integrate_ln_parts(const Expr* integrand);                // sqrtparts.c: ln terms only (the exp/trig path)
RischResult integrate_arc_parts(const Expr* integrand);               // sqrtparts.c: B·arc(g) by parts (arcsubst.c's fallback)
RischResult integrate_sqrt_substituted(const Expr* f);                 // sqrtsubst.c: u = sqrt(a·x + b) or ln(x)
Expr* sqrt_poly_in_root(const Polynomial* p, const void* L);           // p(u) for u = sqrt(L): A(x) + B(x)·sqrt(L)
// sqrtsubst.c: ∫ f through u = c + d·x (c ≠ 0) when every exp/sin/cos argument is a multiple of it; false (out
// untouched) when that does not apply
bool integrate_sqrt_shifted(const Expr* f, RischResult* out);

#endif
