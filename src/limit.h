#ifndef LIMIT_H
#define LIMIT_H

// Series and limits (limit.c): an expression in x expanded at a point as a truncated series in t (x = a ± t, or
// x = ±1/t at ±∞), coefficients exact (limconst.h); a limit read off the leading term, from each side.
#include "expression.h"
#include "rational_num.h"
#include "series.h"

typedef struct {
    Rational a;                 // the point, a·π when pi
    bool pi;
    int inf;                    // ±1 for ±∞ (a unused)
} LimitPoint;

// "c0 + c1*(x - a) + ... + O((x - a)^order)" for x → a+ (or in 1/x at ∞); NULL with *why
char* series_text(const Expr* f, const LimitPoint* p, int order, const char** why);
// the limit from one side (side −1 left, +1 right) or both (0): a value, inf, -inf, or "no limit: ..." when the
// sides differ; NULL with *why when a side cannot be found
char* limit_text(const Expr* f, const LimitPoint* p, int side, const char** why);

// --- Gruntz's algorithm (gruntz.c) ---
// ω = exp(G) → 0+ with G = g_sign·g; each occurrence (node) of exp(a) of ω's class is exp(a − k·G)·ω^k
typedef struct {
    const Expr* node;
    Rational k;                 // when k is rational
    Expr* k_value;              // k as a constant expression (owned)
} OmegaTerm;

typedef struct {
    OmegaTerm* terms;
    int n;
    const Expr* g;              // holds no term of ω's class
    int g_sign;
    LowerSign lower;            // the signs of slower functions (a recursive limit)
    bool general;               // some k irrational: sparse series with constant exponents (gseries.h)
} Omega;

typedef struct {
    ConstField f;
    PFrac c0;                   // the leading term c0·ω^e0, its coefficient's letters in f
    int power_sign;             // the sign of e0
} Lead;

// f's expansion in ω up to its leading term (x a constant); false with *why
bool omega_lead(const Expr* f, const Omega* w, Lead* out, const char** why);
// one side of the limit at p by Gruntz's algorithm: kind ±1 (±∞) or 0 with the value's text; false with *why
bool gruntz_side(const Expr* f, const LimitPoint* p, int side, int* kind, char** value, const char** why);

// for tests: the series itself (x → a+), to the given order; *field receives the constants (cf_free it)
bool expand_at(const Expr* f, const LimitPoint* p, int order, Series* out, ConstField* field, const char** why);

#endif
