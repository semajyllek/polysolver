// Like log and arctangent terms joined: the t = tan(H) route's answers repeat the same ln|…| and atan(…) once per
// coefficient group (the quartic's four terms for sqrt(d·tan(H)) under each of a, b, …). The answer is expanded into
// terms (products distributed over sums, quotients over their numerators); a term that is one ln or atan node times a
// coefficient free of x joins the others with the same node, their coefficients summed exactly over their atoms
// (algcollect.c: sqrt(2), (d²)^(1/4) as letters), so terms that cancel go:
//   a·(−1/8·√2·ln|P| + 1/4·√2·atan(Q) + …) + a·(…)  →  one coefficient per node
// Every other term stays as it was. Exact, no identity between the nodes used; the driver checks it anyway.
#include "answerrules.h"
#include "answersimp.h"
#include "algcollect.h"
#include "paramint.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_ATOM_TERMS = 160, MAX_NODES = 24, MAX_SUM_LEAVES = 200, MAX_SUM_LETTERS = 5 };

typedef struct {
    Expr* term[MAX_ATOM_TERMS];
    int n;
    bool full;
} Expanded;

static void push(Expanded* T, Expr* e) {
    if (T->n == MAX_ATOM_TERMS) { T->full = true; free_expr(e); return; }
    T->term[T->n++] = e;
}

static void free_expanded(Expanded* T) { for (int i = 0; i < T->n; i++) free_expr(T->term[i]); T->n = 0; }

static bool is_sum(const Expr* e) { return e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB); }

// e's terms (new expressions): sums split, negations and products distributed, quotients over their numerators
static void expand(const Expr* e, Expanded* T) {
    if (T->full) return;
    if (is_sum(e) || e->type == EXPR_NEG) {
        bool minus = e->type == EXPR_NEG || e->binop.op == OP_SUB;
        if (e->type != EXPR_NEG) expand(e->binop.left, T);
        Expanded R = { .n = 0 };
        expand(e->type == EXPR_NEG ? e->operand : e->binop.right, &R);
        for (int i = 0; i < R.n; i++) push(T, minus ? create_neg(R.term[i]) : R.term[i]);
        T->full = T->full || R.full;
        return;
    }
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) {
        Expanded L = { .n = 0 }, R = { .n = 0 };
        expand(e->binop.left, &L);
        if (e->binop.op == OP_MUL) expand(e->binop.right, &R);
        else push(&R, expr_copy(e->binop.right));
        if (L.full || R.full || L.n * R.n > MAX_ATOM_TERMS) { push(T, expr_copy(e)); free_expanded(&L); free_expanded(&R); return; }
        for (int i = 0; i < L.n; i++)
            for (int j = 0; j < R.n; j++) push(T, create_binop_expr(e->binop.op, expr_copy(L.term[i]), expr_copy(R.term[j])));
        free_expanded(&L); free_expanded(&R);
        return;
    }
    push(T, expr_copy(e));
}

// whether e is an ln or atan node with x
static bool is_node(const Expr* e) {
    return ((e->type == EXPR_LN && answer_has_x(e->ln_arg)) || (e->type == EXPR_ATAN && answer_has_x(e->fn_arg)));
}

// the term as coefficient·node: the node (not copied) when the term's factors hold exactly one, in a numerator, and
// the rest is free of x; *coef the rest (a new expression)
static const Expr* node_of(const Expr* t, Expr** coef) {
    if (is_node(t)) { *coef = create_const(1); return t; }
    if (t->type == EXPR_NEG) {
        const Expr* n = node_of(t->operand, coef);
        if (n) *coef = create_neg(*coef);
        return n;
    }
    if (t->type != EXPR_BINOP || (t->binop.op != OP_MUL && t->binop.op != OP_DIV)) return NULL;
    const Expr *l = t->binop.left, *r = t->binop.right;
    Expr* c;
    if (!answer_has_x(r)) {                             // the node in the left factor
        const Expr* n = node_of(l, &c);
        if (n) *coef = create_binop_expr(t->binop.op, c, expr_copy(r));
        return n;
    }
    if (t->binop.op == OP_MUL && !answer_has_x(l)) {
        const Expr* n = node_of(r, &c);
        if (n) *coef = create_mul(expr_copy(l), c);
        return n;
    }
    return NULL;
}

// the nodes met and the sum of each one's coefficients
typedef struct {
    const Expr* node[MAX_NODES];
    char* text[MAX_NODES];
    Expr* sum[MAX_NODES];
    int count[MAX_NODES];
    int n;
} Nodes;

// c·node into its slot; false when the slots run out
static bool add_node(Nodes* N, const Expr* node, Expr* c) {
    char* text = expr_to_string(node);
    for (int i = 0; i < N->n; i++)
        if (strcmp(N->text[i], text) == 0) { N->sum[i] = create_add(N->sum[i], c); N->count[i]++; free(text); return true; }
    if (N->n == MAX_NODES) { free(text); free_expr(c); return false; }
    N->node[N->n] = node; N->text[N->n] = text; N->sum[N->n] = c; N->count[N->n++] = 1;
    return true;
}

// whether an exact sum over e's atoms is cheap: few leaves and letters (gcds in many letters take seconds)
static bool small_sum(const Expr* e) {
    bool used[MP_VARS] = { false };
    param_letters_in(e, used);
    int letters = 0;
    for (int i = 0; i < MP_VARS; i++) letters += used[i];
    return letters <= MAX_SUM_LETTERS && answer_leaves(answer_cost(e)) <= MAX_SUM_LEAVES;
}

// the exact sum of e when it is cheap, else e itself (a copy)
static Expr* exact_or_plain(const Expr* e) {
    Expr* sum = small_sum(e) ? algebraic_exact_sum(e) : NULL;
    return sum ? sum : expr_copy(e);
}

// the shorter of the other terms as expanded and as one exact fraction over their atoms (taken)
static Expr* rest_form(Expr* rest) {
    if (!rest || !small_sum(rest)) return rest;
    Expr* one = algebraic_exact_sum(rest);
    if (!one || answer_cost(one) >= answer_cost(rest)) { if (one) free_expr(one); return rest; }
    free_expr(rest);
    return one;
}

// the joined answer: the other terms (as one fraction when shorter), then each node once with its coefficients summed;
// NULL when no node repeats or a sum does not read
static Expr* joined(const Expanded* T, Nodes* N) {
    Expr* out = NULL;
    bool repeated = false, ok = true;
    for (int i = 0; i < T->n && ok; i++) {
        Expr* c = NULL;
        const Expr* n = node_of(T->term[i], &c);
        if (n) ok = add_node(N, n, c);
        else out = out ? create_add(out, expr_copy(T->term[i])) : expr_copy(T->term[i]);
    }
    out = ok ? rest_form(out) : out;
    for (int i = 0; i < N->n && ok; i++) {
        repeated = repeated || N->count[i] > 1;
        Expr* c = N->count[i] > 1 ? exact_or_plain(N->sum[i]) : expr_copy(N->sum[i]);
        if (!c) { ok = false; break; }
        bool zero = c->type == EXPR_CONST && rat_is_zero(&c->constant);
        Expr* term = zero ? NULL : create_mul(c, expr_copy(N->node[i]));
        if (zero) free_expr(c);
        if (term) out = out ? create_add(out, term) : term;
    }
    if (!ok || !repeated) { if (out) free_expr(out); return NULL; }
    return out ? out : create_const(0);
}

// whether some ln or atan node of e (with x) occurs twice, its text met before (a cheap gate before the expansion)
static bool repeats(const Expr* e, char** seen, int* n) {
    if (is_node(e)) {
        char* text = expr_to_string(e);
        for (int i = 0; i < *n; i++) if (strcmp(seen[i], text) == 0) { free(text); return true; }
        if (*n < MAX_NODES) seen[(*n)++] = text;
        else free(text);
        return false;
    }
    switch (e->type) {
        case EXPR_BINOP: return repeats(e->binop.left, seen, n) || repeats(e->binop.right, seen, n);
        case EXPR_NEG: return repeats(e->operand, seen, n);
        default: return false;                          // nodes inside functions are not terms
    }
}

static bool has_repeated_node(const Expr* e) {
    char* seen[MAX_NODES];
    int n = 0;
    bool found = repeats(e, seen, &n);
    for (int i = 0; i < n; i++) free(seen[i]);
    return found;
}

Expr* rule_join_nodes(const Expr* e, const RuleContext* c) {
    (void)c;
    if (!has_repeated_node(e)) return NULL;
    Expanded T = { .n = 0 };
    expand(e, &T);
    Nodes N = { .n = 0 };
    Expr* out = T.full ? NULL : joined(&T, &N);
    for (int i = 0; i < N.n; i++) { free(N.text[i]); free_expr(N.sum[i]); }
    free_expanded(&T);
    return out;
}
