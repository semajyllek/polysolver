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
// cases whose answers print alike and whose signs differ in one key only merged into one (key ≠ 0 kept as a condition)
void  merge_equal_cases(ParamIntegral* r);

// --- for paramint.c: the cases and conditions of an answer under construction (paramcase.c) ---

// the sign of p for all parameters allowed by the assumptions: +1 or -1 when every term has it (*strict when p cannot
// be 0 either), 0 when it is not decided
int   param_sign(const MPoly* p, const ParamAssumptions* assume, bool* strict);

typedef struct {
    MPoly key;                  // the sign the term depends on
    Expr* when_positive;        // the term for key > 0
    Expr* when_negative;        // and for key < 0
} SplitTerm;

enum { JOINT_KEYS = 3 };

// a term depending on the signs of several keys at once (a trinomial's roots by Δ, a·c and b·c)
typedef struct {
    MPoly keys[JOINT_KEYS];
    int n_keys;
    Expr* forms[1 << JOINT_KEYS];   // the term when bit i of the index is set exactly when keys[i] < 0; NULL: impossible
} JointTerm;

typedef struct {
    Expr* common;               // the terms of every case (NULL for none)
    SplitTerm* splits;
    int n_splits;
    JointTerm* joints;
    int n_joints;
    MPoly* nonzero;
    int n_nonzero;
    const ParamAssumptions* assume;
} ParamAnswer;

void  answer_add(ParamAnswer* a, Expr* term);                                  // a term of every case, taken
void  answer_nonzero(ParamAnswer* a, const MPoly* p);                          // the condition p ≠ 0 (p copied)
void  answer_split(ParamAnswer* a, SplitTerm term);                             // taken
void  answer_joint(ParamAnswer* a, JointTerm term);                             // taken
// the cases of a into out (a's conditions moved); false with out->reason when there are too many distinct keys
bool  answer_cases(ParamAnswer* a, ParamIntegral* out);
void  answer_free(ParamAnswer* a);
void  answer_times(ParamAnswer* a, const Expr* factor);                         // every term times factor (copied)
void  answer_merge(ParamAnswer* a, ParamAnswer* from);                         // from's terms and conditions moved in

// --- shared by paramint.c and paramexp.c ---

bool param_special_allowed(void);
// the next integral's variable is positive (paramroot's u for an even N): begin before integrate_params_generic, end
// with what begin returned; param_variable_positive holds only at that level (a deeper substitution has another variable)
int  param_positive_variable_begin(void);
void param_positive_variable_end(int saved);
bool param_variable_positive(void);
// whether e surely divides by zero somewhere: a zero divisor, zero to a negative power, ln(0)
bool param_surely_undefined(const Expr* e);                // special functions in answers: only for the integrand as given

struct PFrac;
// ∫ f dx for f in K(x) added to a (e: the integrand as written, for the factors it shows); NULL, or why not
const char* add_rational_integral(ParamAnswer* a, const struct PFrac* f, const Expr* e);
// g = R' + d·η with R in K(x) and d in K: limited integration for a logarithm with η = u'/u
typedef struct {
    const struct PFrac* g;
    const struct PFrac* eta;
    const Expr* e;                  // the integrand as written (for the factors it shows)
} LimitedProblem;
// R and d into *rational and *d; NULL, or why not (then nothing is returned)
const char* limited_integral(const LimitedProblem* in, struct PFrac* rational, struct PFrac* d);
// ∫ f dx with no special values computed (the caller does that on its own integrand)
bool  integrate_params_generic(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// the same with special values (as integrate_params, without its rewrites)
bool  integrate_params_top(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// whether e has a power B^V with B in the parameters (no x) and x in V (paramexpbase.c)
bool  param_has_symbolic_bases(const Expr* e);
// such an e integrated as exp(V·L), L a spare letter for ln B, and put back; false with out->reason otherwise
bool  integrate_symbolic_bases(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// ∫ f dx by t = exp(H), tan(H) or tan(H/2) when every exp, sin and cos argument is a multiple of one linear H and x is
// nowhere else (paramsubst.c); false with out->reason
bool  integrate_substituted(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// ∫ e for e without letters or roots, odd in sin H or cos H, by u = cos H or sin H alone (the CLI's trig path compares
// it with its tan(H/2) answer); false when that route does not apply
bool  integrate_trig_odd_in_u(const Expr* e, Expr** answer);
// e·(h/h), h (copied) a factor the rational integrator splits denominators along; e when h is free of x (paramsubst.c)
Expr* param_with_hint(Expr* e, const struct PFrac* h);
// whether e has a square root or a power with a fractional exponent
bool  param_has_root(const Expr* e);
// ∫ f dx by u = L^(1/N) when every root in f is a power of one linear L (paramroot.c); false with out->reason
bool  integrate_roots(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
bool  integrate_chebyshev(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);   // x^m·(a + b·x^n)^p, (m + 1)/n + p an integer
// ∫ f dx by Euler's substitutions when f is rational in x and sqrt(Q), Q quadratic (paramquad.c); false with
// out->reason
bool  integrate_quadratic_root(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// a letter that occurs nowhere in e (z, y, w, ... first), 0 when all are taken (paramquad.c)
char  param_spare_letter(const Expr* e);
void  param_letters_in(const Expr* e, bool* used);   // the parameters of e marked in used (index letter − 'a')
// ∫ A + B·F(g) dx for one inverse function F (asin .. atanh, atan) with parameters, by parts (paraminv.c); false with
// out->reason
// e with every atanh(tanh(H)) (tanh written with exp) replaced by H; *changed set when one was
Expr* param_inverse_compositions(const Expr* e, bool* changed);
bool  integrate_inverse_params(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// e with every inverse-function node printing as text replaced by the letter named (paraminv.c)
Expr* param_with_letter(const Expr* e, const char* text, const char* letter);
// the one inverse-function node of e (asin .. atanh, atan; copies alike), NULL for none or several (paraminv.c)
const Expr* param_single_inverse(const Expr* e);
// ∫ f dx by u = F(L) for asin, acos, asinh or acosh of a linear L, f rational in x, F(L) and the matching square root
// (paraminvsub.c); false with out->reason
bool  param_inverse_by_substitution(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// ∫ A + B·F(g) dx by parts with A and B algebraic (roots allowed), G = ∫ B one algebraic case (paraminvalg.c); false
// otherwise
// ∫ f = ∫ h(u) du at u = F(g) when f = F'(g)·h(F(g)), h rational in F^(1/q) (paraminvdiv.c); false otherwise
bool  param_inverse_divides(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
bool  param_inverse_algebraic_parts(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// ∫ f dx when every root is B^(k/2) with B a constant times a square (κ·(1 ± cos θ), κ·(1 ± sin θ), κ·(1 − sin² θ)):
// the roots written w^k, the integral times Π B^(k/2)/w^k (paramhalf.c); false with out->reason
bool  integrate_half_angle(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
bool  param_half_angle_roots(const Expr* e);   // whether every root of e is a half-angle square (paramhalf.c's route)
// ∫ s/P added to a for a part P of degree >= 3 with parameters that x = ρ·w − σ makes parameter-free (paramscale.c);
// false, a unchanged, otherwise
bool  param_scaled_part(ParamAnswer* a, const MPoly* part, const struct PFrac* s);
// shared by paramscale.c and paramtri.c: the coefficient of x^k of p (a polynomial in x over K), p(x − σ), Tschirnhaus's
// shift σ = c_(n−1)/(n·c_n) of a polynomial of degree n, and the sign key of a fraction q = N/D (N·D without even powers
// of letters, primitive; *unit its sign: q ~ unit·key)
struct PFrac param_coefficient(const struct PFrac* p, int k);
struct PFrac param_at_shift(const struct PFrac* p, const struct PFrac* sigma);
struct PFrac param_shift_of(const struct PFrac* p, int n);
MPoly param_sign_key(const struct PFrac* q, int* unit);
// ∫ s/P added to a for an even quartic part P(v − σ) = c·v⁴ + b·v² + a (paramtri.c); false, a unchanged, otherwise
bool  param_trinomial_part(ParamAnswer* a, const MPoly* part, const struct PFrac* s);
int   param_trinomial_r_keys(void);                     // the even quartics keyed by r = sqrt(q) in K so far
void  param_trinomial_roots_of_q(bool on);              // off: sqrt(q) as written (a retry with fewer keys)
// c·e with c's denominator recorded among a's conditions (both taken; NULL for c = 0)
Expr* param_scaled(ParamAnswer* a, struct PFrac c, Expr* e);
// ∫ a sum term by term (2 to 8 terms), the cases the cross product of the terms' (paramsum.c); false otherwise
// acc + next: the cross product of their cases, answers added, conditions joined (acc replaced, next kept)
void  param_cases_added(ParamIntegral* acc, const ParamIntegral* next);
// ∫ f by parts in x outside exp, sin and cos (paramxparts.c); false with out->reason otherwise
extern int param_parts_blocked;   // > 0 while integrating in u = F(L): those earlier routes answer instead
bool  integrate_x_by_parts(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
bool  integrate_moved_x(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);   // x = w − s or 1/w (paramxmove.c)
bool  integrate_sum_termwise(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// ∫ f dx by x = ρ·t + σ when that splits f into letter-free integrals (elliptic ones included), one sign case per key
// (paramletters.c), for the integrand as given; false with out->reason
bool  integrate_letters_scaled(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// ∫ f dx by u = x^n when x·f = H(x^n) for any f (roots and functions too), after every route refuses (parampow.c)
// e's top-level product with its monomial factors x^k replaced by 1, Σ k (divisors negative) in *m
Expr* param_without_monomials(const Expr* e, long* m);
// e with every u^0 written 1 (*changed set when there was one)
Expr* param_without_zero_powers(const Expr* e, bool* changed);
bool  integrate_any_power_substituted(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// e with (B^n)^k written B^(n·k) everywhere ((x^2)^3 → x^6 after u = x^2 is put back) (parampow.c)
Expr* param_folded(const Expr* e);
bool  integrate_power_substituted(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);   // u = (x + s)^n (parampow.c)
// roots of proportional radicands merged (paramratio.c): f = ratio · rewritten, ratio = Π (sqrt(κ·Q)/sqrt(Q))^e locally
// constant, rewritten with every such root written as a root of Q
typedef struct {
    Expr* rewritten;
    Expr* ratio;
} ParamMerge;
// onto the radicand q; false when no root is proportional to q, or one is not a factor of a product
bool  param_merge_onto(const Expr* e, const struct PFrac* q, ParamMerge* out);
// onto a radicand of e that another is proportional to (the one with the fewest letters)
bool  param_merge_roots(const Expr* e, ParamMerge* out);
void  param_merge_apply(const ParamMerge* m, ParamIntegral* r);     // every answer times the ratio
void  param_merge_free(ParamMerge* m);
// ∫ f dx with its square roots (factors of a product) normalized to one squarefree radicand of degree <= 2, times the
// locally constant ratio (paramsqfree.c); false with out->reason
bool  integrate_normalized_roots(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// ∫ Σ a_k·ln(u)^k dx, a_k in K(x), one u in K(x) (paramlog.c); false with out->reason
bool  integrate_log_params(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);
// r in K(x) as an expression, its denominator factored and the content recorded as a condition
Expr* param_fraction_expr(ParamAnswer* a, const struct PFrac* r);
// ∫ Σ r_j·exp(w_j) dx, r_j in K(x), w_j in K[x] (paramexp.c); false with out->reason
bool  integrate_exp_params(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);

#endif
