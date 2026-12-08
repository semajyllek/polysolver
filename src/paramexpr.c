// Expressions with parameters: the parse tree read into Q(a, b, ...)(x) (pfrac.h), simplified and differentiated
// there, and given back as an EXPR_PFRAC (or as the usual polynomial or rational function in x when every parameter
// has cancelled, so that "a*x/a" prints like "x").
#include "paramexpr.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_POWER = 10000 };                             // the largest integer exponent taken

#define NO_FUNCTIONS "functions together with parameters are not supported yet (only rational functions in x and the parameters)"

static bool to_pfrac(const Expr* e, PFrac* out, const char** why);
bool param_to_pfrac(const Expr* e, PFrac* out, const char** why) { return to_pfrac(e, out, why); }

// the canonical form of a parameter name: one letter other than x, e and i
static bool param_of(const Expr* e, PFrac* out, const char** why) {
    const char* name = e->var_name;
    bool ok = strlen(name) == 1 && mv_is_letter(name[0]) && name[0] != 'x';
    if (ok) *out = pq_from_mp(mv_var(name[0]));
    else *why = "a parameter is one letter other than x, e and i";
    return ok;
}

// k from a constant integer exponent with |k| <= MAX_POWER
static bool integer_exponent(const PFrac* p, long* k, const char** why) {
    bool constant = mv_is_const(&p->num) && mv_is_const(&p->den);
    const Rational* c = p->num.n ? &p->num.t[0].c : NULL;
    bool ok = constant && (!c || mpz_cmp_ui(mpq_denref(c->val), 1) == 0) && (!c || mpz_cmpabs_ui(mpq_numref(c->val), MAX_POWER) <= 0);
    if (!ok) { *why = "exponents must be integers (at most 10000 in size) when there are parameters"; return false; }
    *k = c ? mpz_get_si(mpq_numref(c->val)) : 0;
    return true;
}

// operands[0] op operands[1] into *out; NULL, or why not (division by zero, a bad exponent)
static const char* combine(BinOp op, const PFrac operands[2], PFrac* out) {
    const PFrac *l = &operands[0], *r = &operands[1];
    const char* why = NULL;
    long k = 0;
    switch (op) {
        case OP_ADD: *out = pq_add(l, r, 1); return NULL;
        case OP_SUB: *out = pq_add(l, r, -1); return NULL;
        case OP_MUL: *out = pq_mul(l, r); return NULL;
        case OP_DIV: return pq_div(l, r, out) ? NULL : "division by zero";
        case OP_POW:
            if (!integer_exponent(r, &k, &why)) return why;
            return pq_pow(l, k, out) ? NULL : "division by zero";
    }
    return "unknown operator";
}

static bool binop_pfrac(const Expr* e, PFrac* out, const char** why) {
    PFrac operands[2];
    if (!to_pfrac(e->binop.left, &operands[0], why)) return false;
    if (!to_pfrac(e->binop.right, &operands[1], why)) { pq_free(&operands[0]); return false; }
    const char* reason = combine(e->binop.op, operands, out);
    if (reason) *why = reason;
    pq_free(&operands[0]); pq_free(&operands[1]);
    return !reason;
}

static bool to_pfrac(const Expr* e, PFrac* out, const char** why) {
    switch (e->type) {
        case EXPR_CONST: *out = pq_from_mp(mv_const(&e->constant)); return true;
        case EXPR_VAR: *out = pq_from_mp(mv_var('x')); return true;
        case EXPR_PARAM: return param_of(e, out, why);
        case EXPR_PFRAC: *out = pq_copy(e->pfrac); return true;
        case EXPR_POLY: *out = pq_from_mp(mv_from_poly(e->poly)); return true;
        case EXPR_RATIONAL_FN:
            if (pq_make(mv_from_poly(e->ratfn.num), mv_from_poly(e->ratfn.den), out)) return true;
            *why = "division by zero";
            return false;
        case EXPR_NEG: {
            PFrac inner, zero = pq_const_si(0);
            bool ok = to_pfrac(e->operand, &inner, why);
            if (ok) { *out = pq_add(&zero, &inner, -1); pq_free(&inner); }
            pq_free(&zero);
            return ok;
        }
        case EXPR_BINOP: return binop_pfrac(e, out, why);
        default: *why = NO_FUNCTIONS; return false;
    }
}

Expr* param_expr(PFrac p) {
    if (pq_has_params(&p)) {
        PFrac* heap = malloc(sizeof(PFrac));
        *heap = p;
        return create_pfrac(heap);
    }
    Expr* plain = create_rational_fn(mv_to_poly(&p.num), mv_to_poly(&p.den));
    Expr* out = canonicalize(plain);
    free_expr(plain);
    pq_free(&p);
    return out;
}

Expr* simplify_params(const Expr* e, const char** why) {
    const char* reason = NULL;
    PFrac p;
    if (!to_pfrac(e, &p, &reason)) { if (why) *why = reason; return NULL; }
    return param_expr(p);
}

Expr* differentiate_params(const Expr* e, const char** why) {
    const char* reason = NULL;
    PFrac p;
    if (!to_pfrac(e, &p, &reason)) { if (why) *why = reason; return NULL; }
    PFrac d = pq_derivative(&p, 'x');
    pq_free(&p);
    return param_expr(d);
}

// --- factor hints ---

typedef struct {
    MPoly* polys;
    int n;
} Hints;

// the numerator and denominator of e when of positive degree in x
static void add_hint(Hints* h, const Expr* e) {
    PFrac p;
    const char* why = NULL;
    if (!to_pfrac(e, &p, &why)) return;
    MPoly* parts[2] = { &p.num, &p.den };
    for (int k = 0; k < 2; k++) {
        if (mv_degree(parts[k], 'x') < 1) continue;
        h->polys = realloc(h->polys, (size_t)(h->n + 1) * sizeof(MPoly));
        h->polys[h->n++] = mv_copy(parts[k]);
    }
    pq_free(&p);
}

static void collect_hints(Hints* h, const Expr* e) {
    if (e->type == EXPR_NEG) { collect_hints(h, e->operand); return; }
    if (e->type != EXPR_BINOP) return;
    BinOp op = e->binop.op;
    if (op == OP_MUL || op == OP_DIV || op == OP_POW) add_hint(h, e->binop.left);
    if (op == OP_MUL || op == OP_DIV) add_hint(h, e->binop.right);
    collect_hints(h, e->binop.left);
    if (op != OP_POW) collect_hints(h, e->binop.right);
}

int param_hints(const Expr* e, MPoly** out) {
    Hints h = { NULL, 0 };
    collect_hints(&h, e);
    *out = h.polys;
    return h.n;
}

// --- specialization and substitution ---

// what replaces the leaves: the values of all parameters, one letter's polynomial, or x's expression
typedef struct {
    const Rational* values;         // NULL for a substitution
    char letter;
    const MPoly* value;
    const Expr* x;                  // x ← this (values and value unused)
} Replacement;

static Expr* replaced(const Expr* e, const Replacement* r);

// Σ_k (c_k/den)·X^k for the powers of x in num, den free of x (X^0 = 1)
static Expr* powers_of(const MPoly* num, const MPoly* den, const Expr* X) {
    Expr* sum = NULL;
    for (int k = mv_degree(num, 'x'); k >= 0; k--) {
        PFrac c;
        if (!pq_make(mv_coeff(num, 'x', k), mv_copy(den), &c)) continue;
        if (pq_is_zero(&c)) { pq_free(&c); continue; }
        PFrac unit = pq_const_si(1);
        bool one = k > 0 && pq_eq(&c, &unit);           // X^k, not 1·X^k
        pq_free(&unit);
        Expr* t = param_expr(c), *power = k == 1 ? expr_copy(X) : create_pow(expr_copy(X), create_const(k));
        if (k == 0) { free_expr(power); power = NULL; }
        if (power) t = one ? (free_expr(t), power) : create_mul(t, power);
        sum = expr_append_sum(sum, t);
    }
    return sum ? sum : create_const(0);
}

// a fraction with x replaced by X: Σ c_k·X^k over Σ d_k·X^k
static Expr* pfrac_at(const PFrac* p, const Expr* X) {
    if (mv_degree(&p->den, 'x') <= 0) return powers_of(&p->num, &p->den, X);
    MPoly one = mv_const_si(1);
    Expr* out = create_div(powers_of(&p->num, &one, X), powers_of(&p->den, &one, X));
    mv_free(&one);
    return out;
}

// a fraction with the replacement made, NULL when its denominator becomes 0
static Expr* replaced_pfrac(const PFrac* p, const Replacement* r) {
    if (r->x) return pfrac_at(p, r->x);
    if (r->values) {
        Polynomial* num = mv_specialize(&p->num, r->values), *den = mv_specialize(&p->den, r->values);
        if (poly_is_zero(den)) { free_polynomial(num); free_polynomial(den); return NULL; }
        return create_rational_fn(num, den);
    }
    PFrac q;
    if (!pq_make(mv_substitute(&p->num, r->letter, r->value), mv_substitute(&p->den, r->letter, r->value), &q)) return NULL;
    return param_expr(q);
}

// a parameter's replacement (itself when another letter is substituted)
static Expr* replaced_param(const Expr* e, const Replacement* r) {
    char l = e->var_name[0];
    if (r->values) return create_const_rat(&r->values[l - 'a']);
    return l == r->letter ? param_expr(pq_from_mp(mv_copy(r->value))) : expr_copy(e);
}

// a node with its children replaced; NULL when one of them is
static Expr* replaced_node(const Expr* e, const Replacement* r) {
    if (e->type == EXPR_BINOP) {
        Expr* l = replaced(e->binop.left, r), *rt = l ? replaced(e->binop.right, r) : NULL;
        if (!rt) { if (l) free_expr(l); return NULL; }
        return create_binop_expr(e->binop.op, l, rt);
    }
    const Expr* child = e->type == EXPR_NEG ? e->operand : e->type == EXPR_LN ? e->ln_arg : e->fn_arg;
    Expr* c = replaced(child, r);
    if (!c) return NULL;
    if (e->type == EXPR_NEG) return create_neg(c);
    return e->type == EXPR_LN ? create_ln(c) : create_function(e->type, c);
}

// an elliptic integral with its amplitude, parameter and characteristic replaced; NULL when one of them is
static Expr* replaced_elliptic(const Expr* e, const Replacement* r) {
    Expr *n = e->elliptic.n ? replaced(e->elliptic.n, r) : NULL, *phi = replaced(e->elliptic.phi, r), *m = replaced(e->elliptic.m, r);
    if (phi && m && (n || !e->elliptic.n))
        return e->type == EXPR_ELLIPTIC_PI ? create_elliptic_pi(n, phi, m) : create_elliptic(e->type, phi, m);
    if (n) free_expr(n);
    if (phi) free_expr(phi);
    if (m) free_expr(m);
    return NULL;
}

static Expr* replaced(const Expr* e, const Replacement* r) {
    if (r->x && (e->type == EXPR_VAR || e->type == EXPR_POLY || e->type == EXPR_RATIONAL_FN || e->type == EXPR_ROOTSUM))
        return expr_subst_x(e, r->x);                     // x itself, polynomials, rational functions and RootSums
    switch (e->type) {
        case EXPR_PARAM: return replaced_param(e, r);
        case EXPR_PFRAC: return replaced_pfrac(e->pfrac, r);
        case EXPR_BINOP: case EXPR_NEG: case EXPR_LN: case EXPR_ATAN: case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN:
        case EXPR_COS: case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH:
        case EXPR_ERF: case EXPR_ERFI: case EXPR_EI: case EXPR_LI: case EXPR_SI: case EXPR_CI: case EXPR_FRESNEL_S: case EXPR_FRESNEL_C:
            return replaced_node(e, r);
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI: return replaced_elliptic(e, r);
        default: return expr_copy(e);
    }
}

Expr* param_specialize(const Expr* e, const Rational* values) { return replaced(e, &(Replacement){ values, 0, NULL, NULL }); }

Expr* param_substitute(const Expr* e, char letter, const MPoly* value) { return replaced(e, &(Replacement){ NULL, letter, value, NULL }); }

Expr* param_subst_x(const Expr* e, const Expr* X) { return replaced(e, &(Replacement){ NULL, 0, NULL, X }); }
