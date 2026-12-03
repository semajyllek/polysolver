// Expressions with parameters: the parse tree read into Q(a, b, ...)(x) (pfrac.h), simplified and differentiated
// there, and given back as an EXPR_PFRAC (or as the usual polynomial or rational function in x when every parameter
// has cancelled, so that "a*x/a" prints like "x").
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_POWER = 10000 };                             // the largest integer exponent taken

#define NO_FUNCTIONS "functions together with parameters are not supported yet (only rational functions in x and the parameters)"

static bool to_pfrac(const Expr* e, PFrac* out, const char** why);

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

// l op r into *out; false with *why on division by zero or a bad exponent
static bool combine(BinOp op, const PFrac* l, const PFrac* r, PFrac* out, const char** why) {
    long k = 0;
    switch (op) {
        case OP_ADD: *out = pq_add(l, r, 1); return true;
        case OP_SUB: *out = pq_add(l, r, -1); return true;
        case OP_MUL: *out = pq_mul(l, r); return true;
        case OP_DIV: if (pq_div(l, r, out)) return true; *why = "division by zero"; return false;
        case OP_POW:
            if (!integer_exponent(r, &k, why)) return false;
            if (pq_pow(l, k, out)) return true;
            *why = "division by zero";
            return false;
    }
    return false;
}

static bool binop_pfrac(const Expr* e, PFrac* out, const char** why) {
    PFrac l, r;
    if (!to_pfrac(e->binop.left, &l, why)) return false;
    if (!to_pfrac(e->binop.right, &r, why)) { pq_free(&l); return false; }
    bool ok = combine(e->binop.op, &l, &r, out, why);
    pq_free(&l); pq_free(&r);
    return ok;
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

// p as an expression, taken: EXPR_PFRAC, or the usual form when no parameter is left
static Expr* as_expr(PFrac p) {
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
    return as_expr(p);
}

Expr* differentiate_params(const Expr* e, const char** why) {
    const char* reason = NULL;
    PFrac p;
    if (!to_pfrac(e, &p, &reason)) { if (why) *why = reason; return NULL; }
    PFrac d = pq_derivative(&p, 'x');
    pq_free(&p);
    return as_expr(d);
}
