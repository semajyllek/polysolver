#ifndef LIMIT_H
#define LIMIT_H

// Series and limits (limit.c): an expression in x expanded at a point as a truncated series in t (x = a ± t, or
// x = ±1/t at ±∞), coefficients exact (limconst.h); a limit read off the leading term, from each side.
#include "expression.h"
#include "rational_num.h"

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

// for tests: the series itself (x → a+), to the given order; *field receives the constants (cf_free it)
#include "series.h"
bool expand_at(const Expr* f, const LimitPoint* p, int order, Series* out, ConstField* field, const char** why);

#endif
