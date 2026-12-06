// ∫ f dx by parts in the x outside exp, sin and cos (Rubi's (c + d·x)^m·F(sinh, cosh, sec, ...)), with parameters:
// x outside the functions is written as a spare letter X, so f = h(x, x) with h a polynomial in X. Then
//   G = ∫ h(X, x) dx (X a parameter),   ∫ f = G(x, x) − ∫ ∂G/∂X (x, x) dx,
// as d/dx G(x, x) = h(x, x) + G_X(x, x). The rest is one degree lower in X and goes back to the router, which comes
// here again while x is outside; summands of f free of functions go to the rational route instead (else a bare x in
// G would come back every round). X may not reach a function argument, a key or a condition of G; G's cases are
// joined with the rest's case by case.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_DEGREE = 4, MAX_DEPTH = 6 };

static int depth;                                        // nested by-parts rounds, bounded
int param_parts_blocked;                                 // > 0: refused (inside u = F(L), where u is outside)

// --- f split into its function-free summands and the rest ---

static bool is_plain(const Expr* e) {
    PFrac f;
    const char* why = NULL;
    if (!param_to_pfrac(e, &f, &why)) return false;
    pq_free(&f);
    return true;
}

// sum + term (either may be NULL)
static Expr* plus(Expr* sum, Expr* term) { return sum ? create_add(sum, term) : term; }

// e's top-level summands (negated under a minus) added into *plain or *rest
static void split(const Expr* e, bool negated, Expr** plain, Expr** rest) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB)) {
        split(e->binop.left, negated, plain, rest);
        split(e->binop.right, e->binop.op == OP_SUB ? !negated : negated, plain, rest);
        return;
    }
    Expr* term = negated ? create_neg(expr_copy(e)) : expr_copy(e);
    if (is_plain(e)) *plain = plus(*plain, term);
    else *rest = plus(*rest, term);
}

// --- x outside the functions as the letter X ---

static Expr* letter_expr(char letter) {
    char name[2] = { letter, 0 };
    return create_var(name);
}

// a fraction with x written X
static Expr* fraction_lettered(const PFrac* f, char letter) {
    MPoly X = mv_var(letter);
    PFrac out;
    pq_make(mv_substitute(&f->num, 'x', &X), mv_substitute(&f->den, 'x', &X), &out);
    mv_free(&X);
    return param_expr(out);
}

// e with x outside every function written X (function nodes copied whole)
static Expr* lettered(const Expr* e, char letter) {
    PFrac f;
    const char* why = NULL;
    switch (e->type) {
        case EXPR_VAR: return letter_expr(letter);
        case EXPR_PFRAC: return fraction_lettered(e->pfrac, letter);
        case EXPR_POLY: case EXPR_RATIONAL_FN: {
            if (!param_to_pfrac(e, &f, &why)) return expr_copy(e);
            Expr* out = fraction_lettered(&f, letter);
            pq_free(&f);
            return out;
        }
        case EXPR_BINOP: return create_binop_expr(e->binop.op, lettered(e->binop.left, letter), lettered(e->binop.right, letter));
        case EXPR_NEG: return create_neg(lettered(e->operand, letter));
        default: return expr_copy(e);
    }
}

static bool has_letter(const Expr* e, char letter) {
    bool used[MP_VARS] = { false };
    param_letters_in(e, used);
    return used[letter - 'a'];
}

// a constant integer exponent k >= 0 of e, or -1
static long natural_exponent(const Expr* e) {
    PFrac q;
    const char* why = NULL;
    if (!param_to_pfrac(e, &q, &why)) return -1;
    long k = -1;
    bool constant = mv_is_const(&q.num) && mv_is_const(&q.den);
    const Rational* c = q.num.n ? &q.num.t[0].c : NULL;
    if (constant && !c) k = 0;
    else if (constant && mpz_cmp_ui(mpq_denref(c->val), 1) == 0 && mpz_sgn(mpq_numref(c->val)) > 0 && mpz_cmp_ui(mpq_numref(c->val), MAX_DEGREE) <= 0)
        k = mpz_get_si(mpq_numref(c->val));
    pq_free(&q);
    return k;
}

// the degree of e as a polynomial in X (function nodes constants); -1 when it is not one
static int degree_in(const Expr* e, char letter) {
    if (!has_letter(e, letter)) return 0;
    switch (e->type) {
        case EXPR_PARAM: return 1;
        case EXPR_PFRAC: return mv_degree(&e->pfrac->den, letter) > 0 ? -1 : mv_degree(&e->pfrac->num, letter);
        case EXPR_NEG: return degree_in(e->operand, letter);
        case EXPR_BINOP: {
            int l = degree_in(e->binop.left, letter), r = degree_in(e->binop.right, letter);
            if (l < 0 || r < 0) return -1;
            switch (e->binop.op) {
                case OP_ADD: case OP_SUB: return l > r ? l : r;
                case OP_MUL: return l + r;
                case OP_DIV: return r == 0 ? l : -1;
                case OP_POW: { long k = r == 0 ? natural_exponent(e->binop.right) : -1; return k < 0 ? -1 : (int)(k * l); }
            }
            return -1;
        }
        default: return -1;                             // X inside a function: not lettered here
    }
}

// --- ∂/∂X of an answer ---

static Expr* derivative(const Expr* e, char letter);

// (l·r)' with only the factors holding X differentiated
static Expr* product_derivative(const Expr* e, char letter) {
    const Expr *l = e->binop.left, *r = e->binop.right;
    bool in_l = has_letter(l, letter), in_r = has_letter(r, letter);
    Expr* dl = in_l ? derivative(l, letter) : NULL, *dr = in_r && (!in_l || dl) ? derivative(r, letter) : NULL;
    if ((in_l && !dl) || (in_r && !dr)) { if (dl) free_expr(dl); return NULL; }
    Expr* left = dl ? create_mul(dl, expr_copy(r)) : NULL, *right = dr ? create_mul(expr_copy(l), dr) : NULL;
    return left && right ? create_add(left, right) : left ? left : right;
}

// (l/r)' for r free of X
static Expr* quotient_derivative(const Expr* e, char letter) {
    if (has_letter(e->binop.right, letter)) return NULL;
    Expr* dl = derivative(e->binop.left, letter);
    return dl ? create_div(dl, expr_copy(e->binop.right)) : NULL;
}

// (b^k)' = k·b^(k−1)·b' for a constant k
static Expr* power_derivative(const Expr* e, char letter) {
    PFrac k;
    const char* why = NULL;
    if (has_letter(e->binop.right, letter) || !param_to_pfrac(e->binop.right, &k, &why)) return NULL;
    bool constant = mv_is_const(&k.num) && mv_is_const(&k.den);
    pq_free(&k);
    Expr* db = constant ? derivative(e->binop.left, letter) : NULL;
    if (!db) return NULL;
    Expr* lower = create_pow(expr_copy(e->binop.left), create_sub(expr_copy(e->binop.right), create_const(1)));
    return create_mul(create_mul(expr_copy(e->binop.right), lower), db);
}

// ∂e/∂X; NULL when X is inside a function
static Expr* derivative(const Expr* e, char letter) {
    if (!has_letter(e, letter)) return create_const(0);
    switch (e->type) {
        case EXPR_PARAM: return create_const(1);
        case EXPR_PFRAC: return param_expr(pq_derivative(e->pfrac, letter));
        case EXPR_NEG: { Expr* d = derivative(e->operand, letter); return d ? create_neg(d) : NULL; }
        case EXPR_BINOP:
            switch (e->binop.op) {
                case OP_ADD: case OP_SUB: {
                    Expr* l = derivative(e->binop.left, letter), *r = l ? derivative(e->binop.right, letter) : NULL;
                    if (!r) { if (l) free_expr(l); return NULL; }
                    return create_binop_expr(e->binop.op, l, r);
                }
                case OP_MUL: return product_derivative(e, letter);
                case OP_DIV: return quotient_derivative(e, letter);
                case OP_POW: return power_derivative(e, letter);
            }
            return NULL;
        default: return NULL;
    }
}

// --- the cases ---

// e with constant polynomial nodes written as numbers (a constant from a derivative reads as x outside the functions)
static Expr* constants_plain(const Expr* e) {
    switch (e->type) {
        case EXPR_POLY: {
            if (polynomial_degree(e->poly) > 0) return expr_copy(e);
            Rational c;
            rat_init(&c);
            poly_coeff(&c, e->poly, 0);
            Expr* out = create_const_rat(&c);
            rat_clear(&c);
            return out;
        }
        case EXPR_BINOP: return create_binop_expr(e->binop.op, constants_plain(e->binop.left), constants_plain(e->binop.right));
        case EXPR_NEG: return create_neg(constants_plain(e->operand));
        default: return expr_copy(e);
    }
}

static Expr* at_x(const Expr* e, char letter) {
    MPoly x = mv_var('x');
    Expr* out = param_substitute(e, letter, &x);
    mv_free(&x);
    return out;
}

// whether a key or condition of r holds X
static bool letter_in_keys(const ParamIntegral* r, char letter) {
    for (int i = 0; i < r->n_nonzero; i++) if (mv_degree(&r->nonzero[i], letter) > 0) return true;
    for (int i = 0; i < r->n_cases; i++)
        for (int k = 0; k < r->cases[i].n_signs; k++) if (mv_degree(&r->cases[i].signs[k].poly, letter) > 0) return true;
    return false;
}

// one case alone: its signs copied, answer taken
static ParamIntegral single_case(const ParamCase* c, Expr* answer) {
    ParamIntegral r = { 0 };
    r.cases = malloc(sizeof(ParamCase));
    r.n_cases = 1;
    r.cases[0] = (ParamCase){ malloc((size_t)(c->n_signs > 0 ? c->n_signs : 1) * sizeof(ParamSign)), c->n_signs, answer };
    for (int k = 0; k < c->n_signs; k++) r.cases[0].signs[k] = (ParamSign){ mv_copy(&c->signs[k].poly), c->signs[k].sign };
    return r;
}

static void negate_answers(ParamIntegral* r) {
    for (int i = 0; i < r->n_cases; i++) r->cases[i].answer = create_neg(r->cases[i].answer);
}

typedef struct {
    char letter;
    const ParamAssumptions* assume;
} Parts;

// G(x, x) − ∫ G_X(x, x) for one case of G; false with *out's reason when the rest does not integrate
static bool case_parts(const ParamCase* c, const Parts* p, ParamIntegral* out) {
    Expr* dg = derivative(c->answer, p->letter);
    if (!dg) { out->reason = "x outside exp, sin and cos"; return false; }
    *out = single_case(c, at_x(c->answer, p->letter));
    bool ok = true;
    if (has_letter(c->answer, p->letter)) {
        Expr* substituted = at_x(dg, p->letter), *rest = constants_plain(substituted);
        free_expr(substituted);
        ParamIntegral r = { 0 };
        depth++;
        ok = integrate_params_generic(rest, p->assume, &r);
        depth--;
        if (ok) { negate_answers(&r); param_cases_added(out, &r); }
        free_param_integral(&r);
        free_expr(rest);
    }
    free_expr(dg);
    if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; out->reason = "x outside exp, sin and cos"; }
    return ok;
}

// p ≠ 0 added to r's conditions unless there (copied)
static void condition_added(ParamIntegral* r, const MPoly* p) {
    for (int i = 0; i < r->n_nonzero; i++) if (mv_eq(&r->nonzero[i], p)) return;
    r->nonzero = realloc(r->nonzero, (size_t)(r->n_nonzero + 1) * sizeof(MPoly));
    r->nonzero[r->n_nonzero++] = mv_copy(p);
}

// from's cases and conditions moved to the end of acc's (from freed)
static void appended(ParamIntegral* acc, ParamIntegral* from) {
    acc->cases = realloc(acc->cases, (size_t)(acc->n_cases + from->n_cases) * sizeof(ParamCase));
    for (int i = 0; i < from->n_cases; i++) acc->cases[acc->n_cases++] = from->cases[i];
    for (int i = 0; i < from->n_nonzero; i++) condition_added(acc, &from->nonzero[i]);
    for (int i = 0; i < from->n_nonzero; i++) mv_free(&from->nonzero[i]);
    free(from->cases); free(from->nonzero);
    *from = (ParamIntegral){ 0 };
}

// whether lettering changed anything: x outside the functions was there to remove (else the same refusal again)
static bool has_x_outside_removed(const Expr* before, const Expr* after) {
    char* a = expr_to_string(before), *b = expr_to_string(after);
    bool changed = strcmp(a, b) != 0;
    free(a); free(b);
    return changed;
}

// ∫ of the summands with functions, by parts case by case
static bool functions_by_parts(const Expr* rest, const Parts* p, ParamIntegral* out) {
    long m = 0;                                         // x^m·g: x/x left by a substitution cancels here
    Expr* cancelled = param_without_monomials(rest, &m);
    Expr* raw = lettered(cancelled, p->letter), *h = constants_plain(raw);
    free_expr(cancelled); free_expr(raw);
    if (m > 0) h = create_mul(create_pow(letter_expr(p->letter), create_const(m)), h);
    int degree = m < 0 ? -1 : degree_in(h, p->letter);
    bool fresh = degree >= 1 || has_x_outside_removed(rest, h);
    ParamIntegral g = { 0 };
    bool ok = degree >= 0 && degree <= MAX_DEGREE && fresh && integrate_params_generic(h, p->assume, &g) && !letter_in_keys(&g, p->letter);
    free_expr(h);
    *out = (ParamIntegral){ 0 };
    for (int i = 0; ok && i < g.n_cases; i++) {
        ParamIntegral one = { 0 };
        ok = case_parts(&g.cases[i], p, &one);
        if (ok) appended(out, &one);
    }
    for (int i = 0; ok && i < g.n_nonzero; i++) condition_added(out, &g.nonzero[i]);   // G's conditions too
    free_param_integral(&g);
    if (!ok) free_param_integral(out);
    return ok;
}

bool integrate_x_by_parts(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    *out = (ParamIntegral){ 0 };
    char letter = param_spare_letter(e);
    Expr *plain = NULL, *rest = NULL;
    if (letter && depth < MAX_DEPTH && !param_parts_blocked) split(e, false, &plain, &rest);
    bool ok = rest != NULL;
    if (ok) ok = functions_by_parts(rest, &(Parts){ letter, assume }, out);
    if (ok && plain) {                                  // the function-free summands by the rational route
        ParamIntegral r = { 0 };
        ok = integrate_params_generic(plain, assume, &r);
        if (ok) param_cases_added(out, &r);
        free_param_integral(&r);
    }
    if (plain) free_expr(plain);
    if (rest) free_expr(rest);
    if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; out->reason = "x outside exp, sin and cos"; }
    return ok;
}
