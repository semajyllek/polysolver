#ifndef PARAMINT_H
#define PARAMINT_H

// Indefinite integrals of rational functions in x over K = Q(a, b, ...) (paramint.c), as cases by the signs of
// expressions in the parameters, with the conditions under which every answer holds (paramcase.c).
#include "expression.h"
#include "mpoly.h"

// what the user assumes about each letter: +1 (positive), -1 (negative) or 0 (nothing)
typedef struct {
    signed char sign[MP_VARS];
} ParamAssumptions;

typedef struct {
    MPoly poly;                 // poly > 0 when sign is +1, poly < 0 when it is -1
    int sign;
} ParamSign;

typedef struct {
    ParamSign* signs;           // all of them hold in this case (none: the only case)
    int n_signs;
    Expr* answer;
} ParamCase;

struct ParamSpecial;

typedef struct ParamIntegral {
    ParamCase* cases;
    int n_cases;
    MPoly* nonzero;             // every answer holds where each of these is nonzero (and the integrand is defined)
    int n_nonzero;
    struct ParamSpecial* specials;  // the integral where one of those conditions fails (solved for one letter)
    int n_specials;
    const char* reason;         // why there is no answer (integrate_params false)
} ParamIntegral;

// letter = value (no x): a condition p ≠ 0 linear in letter with a constant coefficient, solved; the integral there
typedef struct ParamSpecial {
    char letter;
    MPoly value;
    ParamIntegral integral;
} ParamSpecial;

// one answer with everything it needs: "a > 0 and b != 0", "a = 0 and b != 0", "" for always
typedef struct {
    char* condition;
    const Expr* answer;         // borrowed from the ParamIntegral
} ParamLine;

// ∫ e dx with parameters; false with out->reason when it cannot (functions, a factor of degree 3 or more in x of the
// denominator that the input does not split, too many sign cases)
bool  integrate_params(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// "a > 0, b < 0" (or "a>0 b<0"): letters other than x, e, i; false with *why otherwise
bool  parse_assumptions(const char* text, ParamAssumptions* out, const char** why);
// the answer, or one line "if <signs>: <answer>" per case, then "provided <p> != 0, ..." when there are conditions,
// then one line "if a = 0 and ...: <answer>" per answer at a special value
char* param_integral_to_string(const ParamIntegral* r);
// every answer with its full condition (the cases, then the special values): the count, the array in *out
int   param_lines(const ParamIntegral* r, ParamLine** out);
void  free_param_lines(ParamLine* lines, int n);
void  free_param_integral(ParamIntegral* r);

// --- for paramint.c: the cases and conditions of an answer under construction (paramcase.c) ---

// the sign of p for all parameters allowed by the assumptions: +1 or -1 when every term has it (*strict when p cannot
// be 0 either), 0 when it is not decided
int   param_sign(const MPoly* p, const ParamAssumptions* assume, bool* strict);

typedef struct {
    MPoly key;                  // the sign the term depends on
    Expr* when_positive;        // the term for key > 0
    Expr* when_negative;        // and for key < 0
} SplitTerm;

typedef struct {
    Expr* common;               // the terms of every case (NULL for none)
    SplitTerm* splits;
    int n_splits;
    MPoly* nonzero;
    int n_nonzero;
    const ParamAssumptions* assume;
} ParamAnswer;

void  answer_add(ParamAnswer* a, Expr* term);                                  // a term of every case, taken
void  answer_nonzero(ParamAnswer* a, const MPoly* p);                          // the condition p ≠ 0 (p copied)
void  answer_split(ParamAnswer* a, SplitTerm term);                             // taken
// the cases of a into out (a's conditions moved); false with out->reason when there are too many distinct keys
bool  answer_cases(ParamAnswer* a, ParamIntegral* out);
void  answer_free(ParamAnswer* a);

#endif
