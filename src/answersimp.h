#ifndef ANSWERSIMP_H
#define ANSWERSIMP_H

// --simplify: answers rewritten to shorter equivalent forms, guided by Rubi's (answersimp.c and its rule files).
// Every rewrite is an identity on its stated domain, and each accepted one is also checked numerically (fail closed).
#include "expression.h"
#include "paramint.h"

// where an answer holds: its case's signs and the conditions p ≠ 0
typedef struct {
    const ParamSign* signs;
    int n_signs;
    const MPoly* nonzero;
    int n_nonzero;
} SimplifyDomain;

// the size of an answer as the benchmark counts it (SymPy's nodes of the printed answer read back), scaled with tie-breaks
// for answers of equal count (answer_leaves gives the count)
int answer_cost(const Expr* e);
void answer_cost_forget(void);   // the costs remembered by printed text dropped (at the end of a simplification)
int answer_cost_text(const char* text);
int answer_leaves(int cost);                    // SymPy's node count of a cost (the cost adds tie-breaks below it)
// where a candidate form goes: in place of the node hole (by address) inside root, with rest added beside it; a form
// that ties on its own can merge with its neighbours there (a factor with a root of it, numbers with numbers)
typedef struct {
    const Expr* root;                           // NULL: the candidate (+ rest) alone
    const Expr* hole;
    const Expr* rest;                           // NULL for none
    int* root_leaves;                           // root's size (answer_leaves): −1 until a comparison needs it, then kept
} CostFrame;
int answer_cost_framed(const CostFrame* f, const Expr* candidate);   // f NULL: answer_cost
// cost(a) − cost(b), measured in the frame when they are within a couple of nodes alone (and the answer is not large)
int answer_cost_difference(const CostFrame* f, const Expr* a, const Expr* b);
// the answer as printed, read back by the parser (NULL when it does not read): what the user sees, for the check
Expr* answer_read_back(const Expr* e);

// whether new and old differ by a constant on the domain, by d/dx(new − old) at sample points (answercheck.c)
bool same_antiderivative(const Expr* old, const Expr* new, const SimplifyDomain* d);
// the same, a disagreement excused only when both neighbours agree (a sign change can hide behind one)
bool same_antiderivative_strict(const Expr* old, const Expr* new, const SimplifyDomain* d);
// F' = f on the domain at sample points where f is real: 1 when they agree, 0 when no parameter values satisfy the
// domain (an impossible case), −1 at a disagreement or too few points (answercheck.c)
int  integral_agrees(const Expr* F, const Expr* f, const SimplifyDomain* d);

// the shortest equivalent antiderivative the rules find (a new expression; a copy of F when none is shorter); the
// integrand (NULL for none) suggests bases, such as the linear factors Rubi expands in. F has had the default rewrites
// (half_angle_answer, half_angle_param_integral): the rules they apply are tried again only after another one changes F
Expr* simplify_antiderivative(const Expr* F, const SimplifyDomain* d, const Expr* integrand);
// the domain's conditions and sign keys, each nonzero there (shallow copies, read only; free the array), the count in *n
MPoly* answer_known_conditions(const SimplifyDomain* d, int* n);
// what a case is simplified for: the integrand (bases, special values) and the assumptions (NULL for none)
typedef struct {
    const Expr* integrand;
    const ParamAssumptions* assume;
} CaseInputs;
// case i of r simplified; when conditions (a base's slope, Δ ≠ 0) make it shorter, they are added to r with their
// special values and the shorter answer returned (answercond.c)
Expr* answer_case_simplified(ParamIntegral* r, int i, const CaseInputs* in);
// r's conditions p ≠ 0 that no case's answer needs (continuous where p = 0) dropped, with their special values
void  answer_conditions_dropped(ParamIntegral* r);
// every case and special value of r simplified in place (each special value with its own integrand), then equal cases
// merged; a condition Δ ≠ 0 is added, with its special value, where it makes a case one product of powers
void  simplify_param_integral(ParamIntegral* r, const Expr* integrand, const ParamAssumptions* assume);
// by default, without --simplify: tan(H/2) parts of every case written in sin H and cos H when shorter (checked),
// then equal cases merged; a parameter-free answer the same way (a new expression)
void  half_angle_param_integral(ParamIntegral* r);
Expr* half_angle_answer(const Expr* F);
// sqrt(B) written sqrt(A)/R (A/B = R²) or R/sqrt(A) (A·B = R²) in F when that is shorter and checked, NULL otherwise
// (answerroots.c)
Expr* root_signs_written(const Expr* F, const SimplifyDomain* d);
// F's quarter-angle parts ((sqrt(B)/w)^k·G(tan(H/4)), w = sin(H/2) ± cos(H/2)) in sin H, cos H and sqrt(B) when shorter and
// checked, NULL otherwise (answerquarter.c)
Expr* quarter_angles_written(const Expr* F, const SimplifyDomain* d);

#endif
