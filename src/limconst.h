#ifndef LIMCONST_H
#define LIMCONST_H

// Exact constants for series and limits (limconst.c): a coefficient is a fraction in letters, each letter one
// transcendental constant: E = exp(g) for the gcd g of the exp constants met, P = π, L_p = ln p for a prime p, and
// T = tan(θ/2) for the gcd angle θ of the trig constants met (sin kθ, cos kθ rational in T). So ln 4 is 2·L_2,
// exp(1)·exp(−1) is 1 and sin² + cos² is 1 exactly; the letters are assumed algebraically independent (as CAS do).
// A base that a new constant does not divide asks for a restart with the gcd. Signs come from exact rational
// interval bounds on the letters, refined until they decide (never doubles).
#include "pfrac.h"
#include "expression.h"

enum { CF_MAX_SYMBOLS = 20 };

extern const char* const CF_NOT_REAL;           // a fractional power of a negative constant: not real there

typedef enum { CF_EXP, CF_PI, CF_LN, CF_TAN, CF_ATOM } ConstKind;

// Gruntz's coefficients (limlower.c): functions of x of a slower class than the series variable ω. x is the
// fraction's own x and each other function a letter (an atom) for exp, ln, tan(·/2), atan or a q-th root of a
// coefficient; signs are eventual ones as x → +∞, found by the hook (a recursive limit)
typedef enum { ATOM_EXP, ATOM_LN, ATOM_TAN_HALF, ATOM_ATAN, ATOM_ROOT } AtomKind;

typedef struct {
    int (*sign)(void* ctx, const Expr* e);      // −1, 1, or 2 when it could not be decided
    void* ctx;
} LowerSign;

typedef struct {
    ConstKind kind;
    long prime;                 // CF_LN; q for ATOM_ROOT
    char letter;
    AtomKind atom;              // CF_ATOM
    PFrac* arg;                 // CF_ATOM: the argument (owned)
} ConstSymbol;

typedef struct {
    Rational exp_base;          // g (0: none yet)
    Rational angle_base;        // θ (0: none yet)
    ConstSymbol sym[CF_MAX_SYMBOLS];
    int n;
    bool restart;               // a new base is wanted: exp_base / angle_base hold it; compute again
    const char* why;            // a constant outside the field (refused)
    const LowerSign* lower;     // Gruntz's slower functions allowed (NULL: constants only)
} ConstField;

void cf_init(ConstField* f);                     // no bases, no symbols
void cf_clear_symbols(ConstField* f);            // for a restart: the symbols dropped, the bases kept
void cf_free(ConstField* f);

// exact values; false (with f->why, or f->restart) when the constant is not in the field
bool  cf_exp(ConstField* f, const PFrac* c, PFrac* out);
bool  cf_ln(ConstField* f, const PFrac* c, PFrac* out);          // ln|c|
bool  cf_sin_cos(ConstField* f, const PFrac* c, PFrac* s, PFrac* co);
bool  cf_atan(ConstField* f, const PFrac* c, PFrac* out);
bool  cf_power(ConstField* f, const PFrac* c, const Rational* r, PFrac* out);   // c^r, c > 0 for a fractional r
PFrac cf_pi(ConstField* f);

// the sign of c: −1, 0 or 1; 2 when the bounds could not decide
int   cf_sign(const ConstField* f, const PFrac* c);
// c as an expression: E as exp(g), P as pi, L_p as ln(p), T as tan(θ/2)
Expr* cf_expr(const ConstField* f, const PFrac* c);

// --- Gruntz's slower functions (limlower.c; used by the cf_ functions when f->lower is set) ---
bool  cf_has_lower(const ConstField* f, const PFrac* c);                    // x or an atom in c
PFrac cf_atom(ConstField* f, AtomKind kind, const PFrac* arg, long q);      // the atom's letter (0 when they run out)
PFrac cf_letter_power(char letter, long k);
const ConstSymbol* cf_symbol(const ConstField* f, char letter);
bool  lower_exp(ConstField* f, const PFrac* c, PFrac* out);
bool  lower_ln(ConstField* f, const PFrac* c, PFrac* out);
bool  lower_sin_cos(ConstField* f, const PFrac* c, PFrac* s, PFrac* co);
bool  lower_atan(ConstField* f, const PFrac* c, PFrac* out);
bool  lower_power(ConstField* f, const PFrac* c, const Rational* r, PFrac* out);
int   lower_sign(const ConstField* f, const PFrac* c);
Expr* lower_atom_expr(const ConstField* f, const ConstSymbol* s);

#endif
