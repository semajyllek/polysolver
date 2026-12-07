// Square roots of proportional radicands merged: B = κ·Q with κ in K (`(c - a^2*c*x^2)^(3/2)` beside
// `sqrt(1 - a^2*x^2)`, or beside the radicand 1 − L² of asin(L)). sqrt(B)/sqrt(Q) is locally constant (its square is
// κ), so when f is a product in which sqrt(B) has the effective exponent e (k for B^(k/2), times the integer powers
// and quotient signs above it), f = (sqrt(B)/sqrt(Q))^e · f|_(sqrt(B) = sqrt(Q)), and ∫ f is that factor times the
// integral with one radicand fewer. A proportional root inside a sum or a function is declined (no factor comes out).
#include "paramquad.h"
#include "paramexpr.h"
#include <stdlib.h>

enum { MAX_MERGED = 16 };

typedef struct {
    const Expr* node;           // B^(k/2) as written
    long k;
    long exponent;              // sqrt(B)'s effective exponent in f
    PFrac base;
} Merged;

typedef struct {
    const PFrac* q;             // the radicand kept
    Merged m[MAX_MERGED];
    int n;
    bool failed;
} Merging;

// an integer exponent of a power node, into *n
static bool integer_power(const Expr* e, long* n) {
    PFrac p;
    const char* why = NULL;
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW || !param_to_pfrac(e->binop.right, &p, &why)) return false;
    bool ok = mv_is_const(&p.num) && mv_is_const(&p.den) && p.num.n == 1 && rat_is_one(&p.den.t[0].c)
           && mpz_cmp_ui(mpq_denref(p.num.t[0].c.val), 1) == 0 && mpz_fits_slong_p(mpq_numref(p.num.t[0].c.val));
    if (ok) *n = mpz_get_si(mpq_numref(p.num.t[0].c.val));
    pq_free(&p);
    return ok;
}

// whether b = κ·q with κ in K other than 1
static bool proportional(const PFrac* b, const PFrac* q) {
    PFrac ratio;
    if (!pq_div(b, q, &ratio)) return false;
    PFrac one = pq_const_si(1);
    bool ok = !pq_has_x(&ratio) && !pq_eq(&ratio, &one) && !pq_is_zero(&ratio);
    pq_free(&ratio); pq_free(&one);
    return ok;
}

// the base of a half-power root as a fraction; false when it does not convert
static bool base_of(const Expr* e, PFrac* b) {
    const char* why = NULL;
    return param_to_pfrac(quad_root_base(e), b, &why);
}

// the roots proportional to q collected with their effective exponents (power: the powers and quotient signs above)
static void collect(const Expr* e, long power, bool in_product, Merging* M) {
    long k, n;
    if (M->failed || !param_has_root(e)) return;
    if (quad_half_power(e, &k)) {
        PFrac b;
        if (!base_of(e, &b)) return;
        if (!proportional(&b, M->q)) { pq_free(&b); return; }
        if (!in_product || M->n == MAX_MERGED) { pq_free(&b); M->failed = true; return; }
        M->m[M->n++] = (Merged){ e, k, k * power, b };
        return;
    }
    if (integer_power(e, &n)) { collect(e->binop.left, power * n, in_product, M); return; }
    if (e->type == EXPR_NEG) { collect(e->operand, power, in_product, M); return; }
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) {
        collect(e->binop.left, power, in_product, M);
        collect(e->binop.right, e->binop.op == OP_DIV ? -power : power, in_product, M);
        return;
    }
    if (e->type == EXPR_BINOP) { collect(e->binop.left, power, false, M); collect(e->binop.right, power, false, M); return; }
    if (e->type == EXPR_SQRT || e->type == EXPR_EXP || e->type == EXPR_LN || e->type == EXPR_SIN || e->type == EXPR_COS
        || e->type == EXPR_ATAN || is_inverse_function(e->type))
        collect(e->type == EXPR_LN ? e->ln_arg : e->fn_arg, power, false, M);
}

static void merging_free(Merging* M) { for (int i = 0; i < M->n; i++) pq_free(&M->m[i].base); M->n = 0; }

// q^(k/2) as an expression
static Expr* q_root(const PFrac* q, long k) {
    Expr* root = create_sqrt(param_expr(pq_copy(q)));
    return k == 1 ? root : create_binop_expr(OP_POW, root, create_const(k));
}

// e with every merged root written as a root of q
static Expr* rewritten(const Expr* e, const Merging* M) {
    for (int i = 0; i < M->n; i++) if (M->m[i].node == e) return q_root(M->q, M->m[i].k);
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, rewritten(e->binop.left, M), rewritten(e->binop.right, M));
        case EXPR_NEG: return create_neg(rewritten(e->operand, M));
        case EXPR_LN: return create_ln(rewritten(e->ln_arg, M));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: return create_function(e->type, rewritten(e->fn_arg, M));
        default:
            if ((is_inverse_function(e->type) || is_special_function(e->type))) return create_function(e->type, rewritten(e->fn_arg, M));
            return expr_copy(e);
    }
}

// Π (sqrt(B)/sqrt(q))^e
static Expr* ratio_of(const Merging* M) {
    Expr* out = NULL;
    for (int i = 0; i < M->n; i++) {
        Expr* r = create_div(create_sqrt(param_expr(pq_copy(&M->m[i].base))), create_sqrt(param_expr(pq_copy(M->q))));
        if (M->m[i].exponent != 1) r = create_binop_expr(OP_POW, r, create_const(M->m[i].exponent));
        out = out ? create_mul(out, r) : r;
    }
    return out;
}

bool param_merge_onto(const Expr* e, const PFrac* q, ParamMerge* out) {
    Merging M = { q, { { 0 } }, 0, false };
    collect(e, 1, true, &M);
    bool ok = !M.failed && M.n > 0;
    if (ok) { out->rewritten = rewritten(e, &M); out->ratio = ratio_of(&M); }
    merging_free(&M);
    return ok;
}

// the letters of p, as a count
static int letter_count(const PFrac* p) {
    int count = 0;
    for (char l = 'a'; l <= 'z'; l++) if (l != 'x' && (mv_degree(&p->num, l) > 0 || mv_degree(&p->den, l) > 0)) count++;
    return count;
}

// the half-power roots' bases of e, into bases (at most max)
static void bases_in(const Expr* e, PFrac* bases, int* n, int max) {
    long k;
    if (*n == max || !param_has_root(e)) return;
    if (quad_half_power(e, &k)) { if (base_of(e, &bases[*n])) (*n)++; return; }
    switch (e->type) {
        case EXPR_BINOP: bases_in(e->binop.left, bases, n, max); bases_in(e->binop.right, bases, n, max); return;
        case EXPR_NEG: bases_in(e->operand, bases, n, max); return;
        case EXPR_LN: bases_in(e->ln_arg, bases, n, max); return;
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: bases_in(e->fn_arg, bases, n, max); return;
        default: if ((is_inverse_function(e->type) || is_special_function(e->type))) bases_in(e->fn_arg, bases, n, max); return;
    }
}

bool param_merge_roots(const Expr* e, ParamMerge* out) {
    PFrac bases[MAX_MERGED];
    int n = 0;
    bases_in(e, bases, &n, MAX_MERGED);
    int best = -1;                                      // a base with another proportional to it, fewest letters first
    for (int i = 0; i < n; i++) {
        bool partner = false;
        for (int j = 0; j < n && !partner; j++) partner = j != i && proportional(&bases[j], &bases[i]);
        if (partner && (best < 0 || letter_count(&bases[i]) < letter_count(&bases[best]))) best = i;
    }
    bool ok = best >= 0 && param_merge_onto(e, &bases[best], out);
    for (int i = 0; i < n; i++) pq_free(&bases[i]);
    return ok;
}

void param_merge_apply(const ParamMerge* m, ParamIntegral* r) {
    for (int i = 0; i < r->n_cases; i++) r->cases[i].answer = create_mul(expr_copy(m->ratio), r->cases[i].answer);
}

void param_merge_free(ParamMerge* m) {
    if (m->rewritten) free_expr(m->rewritten);
    if (m->ratio) free_expr(m->ratio);
    *m = (ParamMerge){ NULL, NULL };
}
