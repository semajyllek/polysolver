#ifndef EXPRESSION_H
#define EXPRESSION_H

#include "polynomial.h"

typedef enum {
    EXPR_CONST,
    EXPR_VAR,
    EXPR_BINOP,
    EXPR_NEG,
    EXPR_POLY,
    EXPR_RATIONAL_FN,
    EXPR_LN,
    EXPR_ATAN,
    EXPR_SQRT,
    EXPR_ROOTSUM,
    EXPR_TRIG,
    EXPR_EXP,
    EXPR_SIN,
    EXPR_COS,
    EXPR_ASIN,                     // inverse functions (input; asinsubst.c), fn_arg like EXPR_ATAN
    EXPR_ACOS,
    EXPR_ASINH,
    EXPR_ACOSH,
    EXPR_ATANH,
    EXPR_PARAM,                    // a parameter: a letter other than x (var_name), only simplify and differentiate take it
    EXPR_PFRAC,                    // a rational function in x and parameters (pfrac.h), the canonical form with parameters
    EXPR_ERF,                      // special functions (output only; fn_arg), printed with SymPy's names: erf, erfi,
    EXPR_ERFI,                     // Ei, li, Si, Ci, fresnels, fresnelc
    EXPR_EI,
    EXPR_LI,
    EXPR_SI,
    EXPR_CI,
    EXPR_FRESNEL_S,
    EXPR_FRESNEL_C,
    EXPR_ELLIPTIC_F,               // elliptic_f(phi, m), elliptic_e(phi, m): Legendre's integrals with the parameter m = k²
    EXPR_ELLIPTIC_E,               // (output only; two arguments: elliptic.phi, elliptic.m)
    EXPR_ELLIPTIC_PI               // elliptic_pi(n, phi, m): the third kind (SymPy's order), elliptic.n as well
} ExprType;

struct PFrac;

// exact trig constants at rational multiples of π (EXPR_TRIG); TRIG_NONE is angle·π itself
typedef enum { TRIG_NONE, TRIG_COS, TRIG_SIN, TRIG_COT, TRIG_CSC } TrigKind;

typedef enum {
    OP_ADD,
    OP_SUB,
    OP_MUL,
    OP_DIV,
    OP_POW
} BinOp;

typedef struct ps_expr {
    ExprType type;
    union {
        Rational constant;         // EXPR_CONST
        char* var_name;            // EXPR_VAR (always x), EXPR_PARAM (one letter)
        struct PFrac* pfrac;       // EXPR_PFRAC
        struct {                   // EXPR_BINOP
            BinOp op;
            struct ps_expr* left;
            struct ps_expr* right;
        } binop;
        struct ps_expr* operand;      // EXPR_NEG
        Polynomial* poly;          // EXPR_POLY
        struct {                   // EXPR_RATIONAL_FN
            Polynomial* num;
            Polynomial* den;
        } ratfn;
        struct ps_expr* ln_arg;       // EXPR_LN: ln(abs(arg))
        struct ps_expr* fn_arg;       // EXPR_ATAN: atan(arg), EXPR_SQRT: sqrt(arg), EXPR_EXP: exp(arg), EXPR_SIN/COS: sin/cos(arg)
        struct {                   // EXPR_ROOTSUM: Σ over roots t of q of t·ln(S(t, x))
            Polynomial* q;         //   univariate in t, irreducible over Q
            Polynomial** s;        //   S = Σ s[k](t)·x^k, each s[k] of degree < deg q (NULL with c)
            int s_deg;
            struct ps_expr** c;       //   or S = Σ t^i·c[i], c[i] an expression in x (NULL for 0), i < deg q:
        } rootsum;                 //   over exp/ln/tan towers, where S is a polynomial in θ
        struct {                   // EXPR_ELLIPTIC_F, EXPR_ELLIPTIC_E, EXPR_ELLIPTIC_PI
            struct ps_expr* phi;
            struct ps_expr* m;
            struct ps_expr* n;     //   Π's characteristic (NULL for F and E)
        } elliptic;
        struct {                   // EXPR_TRIG: cos/sin/cot/csc(angle·π), or angle·π (TRIG_NONE)
            TrigKind kind;
            Rational angle;
        } trig;
    };
} Expr;

// constructors
Expr* create_const_rat(const Rational* value);
Expr* create_const(long value);              // exact integer constant
Expr* create_const_str(const char* literal); // exact decimal literal ("1.25", "2e30")
Expr* create_var(const char* name);          // x, or a parameter (EXPR_PARAM) for any other name
Expr* create_pfrac(struct PFrac* value);     // takes value (a heap PFrac)
bool  expr_has_param(const Expr* e);         // a parameter anywhere in e
Expr* create_add(Expr* left, Expr* right);
Expr* create_sub(Expr* left, Expr* right);
Expr* create_mul(Expr* left, Expr* right);
Expr* create_div(Expr* numerator, Expr* denominator);
Expr* create_pow(Expr* base, Expr* exponent);
Expr* create_neg(Expr* operand);
Expr* create_poly_expr(Polynomial* poly);
Expr* create_rational_fn(Polynomial* num, Polynomial* den);
Expr* create_ln(Expr* arg);
Expr* expr_append_sum(Expr* acc, Expr* e);          // acc + e, e's terms spliced in; takes both, acc may be NULL
// e with ln(exp(u)) and atan(tan(u)) written u (terms of an antiderivative: d/dx atan(tan u) = u' wherever defined)
Expr* expr_inverses_folded(const Expr* e);
Expr* create_atan(Expr* arg);
Expr* create_exp(Expr* arg);
Expr* create_sin(Expr* arg);
Expr* create_cos(Expr* arg);
Expr* create_binop_expr(BinOp op, Expr* left, Expr* right);  // left op right; takes both
Expr* create_function(ExprType type, Expr* arg);
bool  is_special_function(ExprType type);           // erf .. fresnelc
Expr* create_elliptic(ExprType type, Expr* phi, Expr* m);   // elliptic_f or elliptic_e; takes both
Expr* create_elliptic_pi(Expr* n, Expr* phi, Expr* m);      // elliptic_pi(n, phi, m) = ∫_0^φ dθ/((1 − n·sin²θ)·√(1 − m·sin²θ)); takes all
// the special functions as switch cases, for walkers that treat every one-argument function alike
#define EXPR_SPECIAL_CASES case EXPR_ERF: case EXPR_ERFI: case EXPR_EI: case EXPR_LI: case EXPR_SI: case EXPR_CI: \
                           case EXPR_FRESNEL_S: case EXPR_FRESNEL_C    // a one-argument function node: atan, exp, sin, cos, sqrt, asin .. atanh
bool  is_inverse_function(ExprType type);           // asin, acos, asinh, acosh, atanh (not atan)
Expr* create_sqrt(Expr* arg);
Expr* create_rootsum(Polynomial* q, Polynomial** s, int s_deg); // takes ownership
Expr* create_rootsum_terms(Polynomial* q, Expr** c);             // S = Σ t^i·c[i]; takes ownership
// a RootSum's S = Σ t^i·c_i with each c_i(x) replaced by map(c_i, ctx) (the s form first written as terms);
// NULL when map returns NULL for one
Expr* rootsum_map_terms(const Expr* F, Expr* (*map)(const Expr*, const void*), const void* ctx);
Expr* expr_subst_x(const Expr* e, const Expr* X);   // e with x replaced by X everywhere (RootSum terms too)
// e with every polynomial p in x (x itself included) replaced by poly(p, ctx), rational functions as quotients
Expr* expr_map_polys(const Expr* e, Expr* (*poly)(const Polynomial*, const void*), const void* ctx);
// the same with each polynomial (den NULL) or rational function num/den mapped as a whole
Expr* expr_map_fractions(const Expr* e, Expr* (*frac)(const Polynomial* num, const Polynomial* den, const void*), const void* ctx);
Expr* create_trig(TrigKind kind, const Rational* angle);        // trig(angle·π)
Expr* create_pi(void);                                          // π
Expr* expr_copy(const Expr* e);                                 // deep copy
bool  expr_has_rootsum(const Expr* e);                          // a RootSum among the terms
bool  expr_has_exp(const Expr* e);                              // an exp(...) anywhere in e
bool  expr_has_ln(const Expr* e);                               // an ln(...) anywhere in e
bool  expr_has_trig(const Expr* e);                             // a sin(...) or cos(...) anywhere in e
bool  expr_has_atan(const Expr* e);                             // an atan(...) anywhere in e
bool  expr_has_inverse(const Expr* e);                          // an asin, acos, asinh, acosh or atanh anywhere in e

// operations
Expr* canonicalize(Expr* expr);
Expr* simplify(Expr* expr);
Expr* factor(Expr* expr);
Expr* differentiate(Expr* expr, const char* variable);
Expr* integrate(Expr* expr, const char* variable); // integrate.c
Expr* integrate_rootsum(Expr* expr, const char* variable); // same, but RootSum is never expanded
const char* integrate_error(void);                  // reason for the last NULL from integrate

// numeric value at x (for verification); *ok becomes false on a pole or domain error
double expr_eval(const Expr* expr, double x, bool* ok);
// F(φ|m), E(φ|m) (any real φ, m < 1) or Π(n; φ|m) (|φ| <= π/2) by Carlson's forms; *ok false outside
typedef struct {
    double n, phi, m;
} EllipticArgs;
double elliptic_numeric(ExprType type, const EllipticArgs* a, bool* ok);

// output and memory
char* expr_to_string(const Expr* expr);
bool expr_is_tan_ratio(const Expr* e);     // sin(u)/cos(u) or cos(u)/sin(u) with one u (printed tan(u), 1 / tan(u))
void print_expr(const Expr* expr);
void free_expr(Expr* expr);

#endif
