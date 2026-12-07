// ∫ f dx after moving x, when every other route refuses: x = w − s with s = c_(n−1)/(n·c_n) from a function's
// polynomial argument of degree n >= 2 (Tschirnhaus's shift, so the argument is a polynomial in w^n alone), or x = 1/w
// when every function's argument is N/x^k with deg N <= k (a polynomial in w). The moved integrand f(T(w))·T'(w) has
// its rational parts joined and its like terms collected, goes back through the router (u = w^n there), and w = T⁻¹(x)
// is put back with the arguments written as fractions in x again:
//   (2c·x + b)·tan(a + b·x + c·x²) → 2c·w·tan(c·w² + a − b²/(4c)) → −ln|cos(a + b·x + c·x²)|
//   sin(a + b/x²)/x³ → −w·sin(a + b·w²) → cos(a + b/x²)/(2b)
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <string.h>

static int moving;   // > 0 while integrating a moved integrand: no second move inside

// whether e is a function node whose argument is read here (not sqrt: roots move with x anyway)
static bool is_function(const Expr* e) {
    switch (e->type) {
        case EXPR_ATAN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return true;
        default: return false;
    }
}

// the child of a one-child node (NULL for leaves and binary nodes)
static const Expr* only_child(const Expr* e) {
    if (e->type == EXPR_NEG) return e->operand;
    if (e->type == EXPR_LN) return e->ln_arg;
    if (e->type == EXPR_SQRT || is_function(e)) return e->fn_arg;
    return NULL;
}

// a fraction as a node: N / D written apart when it has no parameters (a rational-function node prints (-1/2) / (x))
static Expr* fraction_node(PFrac f) {
    if (pq_has_params(&f) || mv_degree(&f.den, 'x') <= 0) return param_expr(f);
    Expr* out = create_div(param_expr(pq_from_mp(mv_copy(&f.num))), param_expr(pq_from_mp(mv_copy(&f.den))));
    pq_free(&f);
    return out;
}

// e with every rational subtree (no functions, no roots) written as one fraction node
static Expr* fractions_joined(const Expr* e) {
    PFrac f;
    const char* why = NULL;
    if (e->type != EXPR_CONST && e->type != EXPR_PARAM && param_to_pfrac(e, &f, &why)) return fraction_node(f);
    if (e->type == EXPR_BINOP)
        return create_binop_expr(e->binop.op, fractions_joined(e->binop.left), fractions_joined(e->binop.right));
    const Expr* child = only_child(e);
    if (!child) return expr_copy(e);
    if (e->type == EXPR_NEG) return create_neg(fractions_joined(child));
    return e->type == EXPR_LN ? create_ln(fractions_joined(child)) : create_function(e->type, fractions_joined(child));
}

// --- like terms: Σ r_i·F_i with equal F_i (printed alike) joined as (Σ r_i)·F ---

typedef struct {
    PFrac coefficient;
    Expr* rest;      // NULL for 1
    char* key;       // rest printed
} Group;

typedef struct {
    Group* groups;
    int n;
    const PFrac* slope;   // every coefficient times it
    bool failed;          // a factor that is zero divides a term
} Groups;

// one term while it is split: the rational coefficient and the rest
typedef struct {
    PFrac coefficient;
    Expr* rest;           // NULL for 1
    bool failed;          // divided by zero (d + z·x at d = z = 0)
} SplitProduct;

// rest ← rest·e (or rest/e when inverse)
static Expr* rest_times(Expr* rest, const Expr* e, bool inverse) {
    if (inverse) return create_div(rest ? rest : create_const(1), expr_copy(e));
    return rest ? create_mul(rest, expr_copy(e)) : expr_copy(e);
}

// the coefficient times f (or over f when inverse); a zero divisor marks the term failed
static void coefficient_times(SplitProduct* t, const PFrac* f, bool inverse) {
    PFrac next;
    if (!inverse) next = pq_mul(&t->coefficient, f);
    else if (!pq_div(&t->coefficient, f, &next)) { t->failed = true; return; }
    pq_free(&t->coefficient);
    t->coefficient = next;
}

// one product's factors split into the term's rational coefficient and its rest
static void split_factors(const Expr* e, bool inverse, SplitProduct* t) {
    PFrac f;
    const char* why = NULL;
    if (param_to_pfrac(e, &f, &why)) { coefficient_times(t, &f, inverse); pq_free(&f); return; }
    if (e->type == EXPR_NEG) {
        PFrac minus = pq_const_si(-1);
        coefficient_times(t, &minus, false);
        pq_free(&minus);
        split_factors(e->operand, inverse, t);
        return;
    }
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) {
        split_factors(e->binop.left, inverse, t);
        split_factors(e->binop.right, e->binop.op == OP_DIV ? !inverse : inverse, t);
        return;
    }
    t->rest = rest_times(t->rest, e, inverse);
}

// the term (times sign) added to its group
static void group_term(Groups* g, const Expr* term, int sign) {
    PFrac signed_one = pq_const_si(sign);
    SplitProduct t = { pq_mul(&signed_one, g->slope), NULL, false };
    pq_free(&signed_one);
    split_factors(term, false, &t);
    PFrac coefficient = t.coefficient;
    Expr* rest = t.rest;
    g->failed |= t.failed;
    char* key = rest ? expr_to_string(rest) : strdup("1");
    for (int i = 0; i < g->n; i++)
        if (!strcmp(g->groups[i].key, key)) {   // a like term: coefficients added
            PFrac sum = pq_add(&g->groups[i].coefficient, &coefficient, 1);
            pq_free(&g->groups[i].coefficient); pq_free(&coefficient);
            g->groups[i].coefficient = sum;
            if (rest) free_expr(rest);
            free(key);
            return;
        }
    g->groups = realloc(g->groups, (size_t)(g->n + 1) * sizeof(Group));
    g->groups[g->n++] = (Group){ coefficient, rest, key };
}

// every term of a sum (signs carried) into the groups
static void group_terms(Groups* g, const Expr* e, int sign) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB)) {
        group_terms(g, e->binop.left, sign);
        group_terms(g, e->binop.right, e->binop.op == OP_SUB ? -sign : sign);
    } else if (e->type == EXPR_NEG) group_terms(g, e->operand, -sign);
    else group_term(g, e, sign);
}

// the groups as Σ r·F (zero groups dropped)
static Expr* groups_sum(const Groups* g) {
    Expr* sum = NULL;
    for (int i = 0; i < g->n; i++) {
        if (pq_is_zero(&g->groups[i].coefficient)) continue;
        Expr* r = param_expr(pq_copy(&g->groups[i].coefficient));
        Expr* term = g->groups[i].rest ? create_mul(r, expr_copy(g->groups[i].rest)) : r;
        sum = sum ? create_add(sum, term) : term;
    }
    return sum ? sum : create_const(0);
}

// slope·e with its like terms joined, the slope in every term; NULL when a term divides by zero
static Expr* like_terms_joined(const Expr* e, const PFrac* slope) {
    Groups g = { NULL, 0, slope, false };
    group_terms(&g, e, 1);
    Expr* out = g.failed ? NULL : groups_sum(&g);
    for (int i = 0; i < g.n; i++) {
        pq_free(&g.groups[i].coefficient);
        if (g.groups[i].rest) free_expr(g.groups[i].rest);
        free(g.groups[i].key);
    }
    free(g.groups);
    return out;
}

// --- the moves ---

// x = T(w) with dx = T'(w)·dw, and x put back as w = T⁻¹(x)
typedef struct {
    Expr* to;        // T(x)
    PFrac slope;     // T'(x)
    Expr* back;      // T⁻¹(x)
} Move;

static void move_free(Move* m) { free_expr(m->to); pq_free(&m->slope); free_expr(m->back); }

// the first function argument of e that is a fraction in x, into *out
static bool first_argument(const Expr* e, PFrac* out) {
    const char* why = NULL;
    if (is_function(e) && param_to_pfrac(e->fn_arg, out, &why)) {
        if (mv_degree(&out->num, 'x') > 0 || mv_degree(&out->den, 'x') > 0) return true;
        pq_free(out);
    }
    if (e->type == EXPR_BINOP) return first_argument(e->binop.left, out) || first_argument(e->binop.right, out);
    const Expr* child = only_child(e);
    return child && first_argument(child, out);
}

// Tschirnhaus's shift x = w − s from the first function argument, a polynomial of degree >= 2 with s ≠ 0
static bool shift_move(const Expr* e, Move* m) {
    PFrac arg;
    if (!first_argument(e, &arg)) return false;
    int n = mv_degree(&arg.num, 'x');
    bool ok = mv_degree(&arg.den, 'x') <= 0 && n >= 2;
    PFrac s = ok ? param_shift_of(&arg, n) : pq_const_si(0);
    pq_free(&arg);
    ok = ok && !pq_is_zero(&s);
    if (ok) {
        m->to = create_sub(create_var("x"), param_expr(pq_copy(&s)));
        m->slope = pq_const_si(1);
        m->back = create_add(create_var("x"), param_expr(pq_copy(&s)));
    }
    pq_free(&s);
    return ok;
}

// whether p is a monomial in x (times parameters) of degree >= 1
static bool x_monomial(const MPoly* p) {
    return p->n == 1 && p->t[0].e['x' - 'a'] >= 1;
}

// whether every function argument of e (at least one with x in a denominator) is N/x^k with deg N <= k; *seen marks one
static bool inverted_arguments(const Expr* e, bool* seen) {
    const char* why = NULL;
    PFrac arg;
    if (is_function(e) && param_to_pfrac(e->fn_arg, &arg, &why)) {
        int k = mv_degree(&arg.den, 'x');
        bool ok = k <= 0 ? mv_degree(&arg.num, 'x') <= 0 : x_monomial(&arg.den) && mv_degree(&arg.num, 'x') <= k;
        if (k > 0) *seen = true;
        pq_free(&arg);
        return ok;
    }
    if (is_function(e)) return false;
    if (e->type == EXPR_BINOP) return inverted_arguments(e->binop.left, seen) && inverted_arguments(e->binop.right, seen);
    const Expr* child = only_child(e);
    return !child || inverted_arguments(child, seen);
}

// x = 1/w, dx = −dw/w²
static bool inversion_move(const Expr* e, Move* m) {
    bool seen = false;
    if (!inverted_arguments(e, &seen) || !seen) return false;
    m->to = create_div(create_const(1), create_var("x"));
    PFrac minus = pq_const_si(-1);
    MPoly w2 = mv_var('x'), square = mv_mul(&w2, &w2);
    PFrac over = pq_from_mp(square);
    if (!pq_div(&minus, &over, &m->slope)) m->slope = pq_const_si(-1);
    mv_free(&w2); pq_free(&minus); pq_free(&over);
    m->back = create_pow(create_var("x"), create_const(-1));
    return true;
}

// f(T(w))·T'(w), its rational parts joined and like terms collected
static Expr* moved_integrand(const Expr* e, const Move* m) {
    Expr* at = param_subst_x(e, m->to), *joined = fractions_joined(at), *collected = like_terms_joined(joined, &m->slope);
    free_expr(at); free_expr(joined);
    return collected;
}

// every answer with w = T⁻¹(x) put back, its fractions written in x
static void moved_back(ParamIntegral* out, const Move* m) {
    for (int i = 0; i < out->n_cases; i++) {
        Expr* back = param_subst_x(out->cases[i].answer, m->back), *joined = fractions_joined(back);
        free_expr(out->cases[i].answer); free_expr(back);
        out->cases[i].answer = joined;
    }
}

// ∫ f through one move (taken), false with out cleared when it fails
static bool through(const Expr* e, Move m, const ParamAssumptions* assume, ParamIntegral* out) {
    Expr* integrand = moved_integrand(e, &m);
    if (!integrand) { move_free(&m); return false; }   // a term divides by zero: nothing to integrate
    moving++;
    bool ok = integrate_params_generic(integrand, assume, out);
    moving--;
    if (ok) moved_back(out, &m);
    else { free_param_integral(out); *out = (ParamIntegral){ 0 }; }
    free_expr(integrand);
    move_free(&m);
    return ok;
}

bool integrate_moved_x(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    *out = (ParamIntegral){ 0 };
    if (moving) return false;
    Move m;
    if (shift_move(e, &m) && through(e, m, assume, out)) return true;
    return inversion_move(e, &m) && through(e, m, assume, out);
}
