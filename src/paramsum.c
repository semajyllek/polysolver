// ∫ (t1 + t2 + ...) dx term by term when the router refuses a sum as a whole (with parameters): each term through
// every route, the cases of the sum the cross product of the terms' cases (signs joined, contradictory ones dropped
// by merge_equal_cases), the answers added, the conditions joined. a/(d − c²·d·x²)^(3/2) − G·F'(c·x) from parts: the
// first a root of a quadratic, the second rational in u = x² after its roots merge.
#include "paramint.h"
#include <stdlib.h>

enum { MAX_TERMS = 8 };

// the number of terms of a top-level sum
static int count_terms(const Expr* e) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB)) return count_terms(e->binop.left) + count_terms(e->binop.right);
    return 1;
}

// the terms of a top-level sum (differences as negated terms), copies from out[n] on; the new count
static int terms_of(const Expr* e, Expr** out, int n, bool negated) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB)) {
        n = terms_of(e->binop.left, out, n, negated);
        return terms_of(e->binop.right, out, n, e->binop.op == OP_SUB ? !negated : negated);
    }
    out[n] = negated ? create_neg(expr_copy(e)) : expr_copy(e);
    return n + 1;
}

// p ≠ 0 added to r's conditions unless there (copied)
static void condition_added(ParamIntegral* r, const MPoly* p) {
    for (int i = 0; i < r->n_nonzero; i++) if (mv_eq(&r->nonzero[i], p)) return;
    r->nonzero = realloc(r->nonzero, (size_t)(r->n_nonzero + 1) * sizeof(MPoly));
    r->nonzero[r->n_nonzero++] = mv_copy(p);
}

// case a joined with case b: both signs, the answers added
static ParamCase joined(const ParamCase* a, const ParamCase* b) {
    int n = a->n_signs + b->n_signs;
    ParamCase c = { malloc((size_t)(n > 0 ? n : 1) * sizeof(ParamSign)), n, create_add(expr_copy(a->answer), expr_copy(b->answer)) };
    for (int i = 0; i < a->n_signs; i++) c.signs[i] = (ParamSign){ mv_copy(&a->signs[i].poly), a->signs[i].sign };
    for (int i = 0; i < b->n_signs; i++) c.signs[a->n_signs + i] = (ParamSign){ mv_copy(&b->signs[i].poly), b->signs[i].sign };
    return c;
}

// acc + next as cases (acc replaced; next left to the caller)
void param_cases_added(ParamIntegral* acc, const ParamIntegral* next) {
    ParamIntegral sum = { 0 };
    sum.cases = malloc((size_t)(acc->n_cases * next->n_cases) * sizeof(ParamCase));
    for (int i = 0; i < acc->n_cases; i++)
        for (int j = 0; j < next->n_cases; j++) sum.cases[sum.n_cases++] = joined(&acc->cases[i], &next->cases[j]);
    for (int i = 0; i < acc->n_nonzero; i++) condition_added(&sum, &acc->nonzero[i]);
    for (int i = 0; i < next->n_nonzero; i++) condition_added(&sum, &next->nonzero[i]);
    free_param_integral(acc);
    *acc = sum;
    merge_equal_cases(acc);                            // a key both positive and negative: no such case
}

bool integrate_sum_termwise(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    Expr* terms[MAX_TERMS];
    int count = count_terms(e);
    if (count < 2 || count > MAX_TERMS) return false;
    int n = terms_of(e, terms, 0, false);
    bool ok = true;
    *out = (ParamIntegral){ 0 };
    for (int i = 0; i < n && ok; i++) {
        ParamIntegral part = { 0 };
        ok = integrate_params_generic(terms[i], assume, &part);
        if (ok && i == 0) *out = part;
        else if (ok) { param_cases_added(out, &part); free_param_integral(&part); }
        else { out->reason = NULL; free_param_integral(&part); }
    }
    for (int i = 0; i < n; i++) free_expr(terms[i]);
    if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; }
    return ok;
}
