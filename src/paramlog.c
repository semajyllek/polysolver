// ∫ f dx for f = Σ a_k·θ^k, θ = ln(u), a_k in K(x), one u in K(x), K = Q(a, b, ...): logarithms with parameters.
//
// Liouville's theorem gives ∫ f = Σ_{k=1}^{n+1} b_k·θ^k + ∫ (a_0 − b_1·η) with b_{n+1} a constant, b_k in K(x) and
// η = u'/u; matching θ^k in the derivative, a_k = b_k' + (k+1)·b_(k+1)·η. From the top, each level is a limited
// integration: ∫ (a_k − (k+1)·R_(k+1)·η) = R_k + d·θ (paramint.c's limited_integral), where d fixes the constant of the
// level above (b_(k+1) = R_(k+1) + d/(k+1)); when the log part is not a multiple of η there is no elementary integral
// for generic parameters (∫ ln(x)/(a + b*x) is a dilogarithm). The last level, ∫ (a_0 − R_1·η), is a rational integral
// with its cases. Every level is checked exactly. A log of an expression free of x is a constant: θ^k times ∫ a_k.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>

enum { MAX_POWER = 20 };                                // the largest power of θ

#define ONE_LOG "only one logarithm argument is supported with parameters for now (ln(u), its powers and products with rational functions)"
#define NOT_LOG "only ln is supported together with parameters here (not mixed with exp, sin, cos, inverse functions or roots)"

// --- polynomials in θ over K(x) ---

typedef struct {
    PFrac* a;                       // a[k]: the coefficient of θ^k
    int n;
} LogPoly;

static void lp_free(LogPoly* p) {
    for (int k = 0; k < p->n; k++) pq_free(&p->a[k]);
    free(p->a);
    *p = (LogPoly){ NULL, 0 };
}

// n zero coefficients
static LogPoly lp_zeros(int n) {
    LogPoly p = { malloc((size_t)(n > 0 ? n : 1) * sizeof(PFrac)), n };
    for (int k = 0; k < n; k++) p.a[k] = pq_const_si(0);
    return p;
}

// c·θ^k, c taken
static LogPoly lp_term(PFrac c, int k) {
    LogPoly p = lp_zeros(k + 1);
    pq_free(&p.a[k]);
    p.a[k] = c;
    return p;
}

static LogPoly lp_plus(const LogPoly* x, const LogPoly* y, int sign) {
    LogPoly p = lp_zeros(x->n > y->n ? x->n : y->n);
    PFrac zero = pq_const_si(0);
    for (int k = 0; k < p.n; k++) {
        const PFrac* l = k < x->n ? &x->a[k] : &zero, *r = k < y->n ? &y->a[k] : &zero;
        pq_free(&p.a[k]);
        p.a[k] = pq_add(l, r, sign);
    }
    pq_free(&zero);
    return p;
}

static LogPoly lp_times(const LogPoly* x, const LogPoly* y) {
    LogPoly p = lp_zeros(x->n + y->n - 1);
    for (int i = 0; i < x->n; i++)
        for (int j = 0; j < y->n; j++) {
            PFrac t = pq_mul(&x->a[i], &y->a[j]), s = pq_add(&p.a[i + j], &t, 1);
            pq_free(&t); pq_free(&p.a[i + j]);
            p.a[i + j] = s;
        }
    return p;
}

// the degree in θ (-1 for 0)
static int lp_degree(const LogPoly* p) {
    int d = p->n - 1;
    while (d >= 0 && pq_is_zero(&p->a[d])) d--;
    return d;
}

// --- reading the tree ---

// the one logarithm seen so far: its argument and its node (printed as written)
typedef struct {
    PFrac u;
    const Expr* node;
} LogReader;

static const char* poly_of(const Expr* e, LogReader* rd, LogPoly* out);

// ln(arg): θ, with arg the same as every other logarithm's
static const char* log_term(const Expr* e, LogReader* rd, LogPoly* out) {
    PFrac u;
    const char* why = NULL;
    if (!param_to_pfrac(e->ln_arg, &u, &why)) return why;
    if (rd->node && !pq_eq(&u, &rd->u)) { pq_free(&u); return ONE_LOG; }
    if (rd->node) pq_free(&u);
    else { rd->u = u; rd->node = e; }
    *out = lp_term(pq_const_si(1), 1);
    return NULL;
}

// base^k for an integer 0 <= k <= MAX_POWER, or k < 0 for a base free of θ
static const char* power_of(const LogPoly* base, const Expr* exponent, LogPoly* out) {
    PFrac k;
    const char* why = NULL;
    if (!param_to_pfrac(exponent, &k, &why)) return why;
    bool integer = mv_is_const(&k.num) && mv_is_const(&k.den) && (k.num.n == 0 || mpz_cmp_ui(mpq_denref(k.num.t[0].c.val), 1) == 0);
    long n = integer && k.num.n ? mpz_get_si(mpq_numref(k.num.t[0].c.val)) : 0;
    pq_free(&k);
    if (!integer || labs(n) > MAX_POWER) return "exponents must be integers (at most 20 in size) with ln and parameters";
    if (n < 0) {
        PFrac b;
        if (lp_degree(base) > 0) return "ln in a denominator is not supported with parameters";
        if (!pq_pow(&base->a[0], n, &b)) return "division by zero";
        *out = lp_term(b, 0);
        return NULL;
    }
    LogPoly acc = lp_term(pq_const_si(1), 0);
    for (long i = 0; i < n; i++) { LogPoly next = lp_times(&acc, base); lp_free(&acc); acc = next; }
    *out = acc;
    return NULL;
}

// operands[0] op operands[1]; a quotient needs a divisor free of θ
static const char* combined(BinOp op, const LogPoly operands[2], LogPoly* out) {
    const LogPoly *l = &operands[0], *r = &operands[1];
    PFrac inverse, one = pq_const_si(1);
    LogPoly inv;
    switch (op) {
        case OP_ADD: *out = lp_plus(l, r, 1); break;
        case OP_SUB: *out = lp_plus(l, r, -1); break;
        case OP_MUL: *out = lp_times(l, r); break;
        case OP_DIV:
            if (lp_degree(r) > 0) { pq_free(&one); return "ln in a denominator is not supported with parameters"; }
            if (lp_degree(r) < 0 || !pq_div(&one, &r->a[0], &inverse)) { pq_free(&one); return "division by zero"; }
            inv = lp_term(inverse, 0);
            *out = lp_times(l, &inv);
            lp_free(&inv);
            break;
        case OP_POW: break;
    }
    pq_free(&one);
    return NULL;
}

static const char* binop_poly(const Expr* e, LogReader* rd, LogPoly* out) {
    LogPoly operands[2] = { { NULL, 0 }, { NULL, 0 } };
    const char* why = poly_of(e->binop.left, rd, &operands[0]);
    if (why) return why;
    if (e->binop.op == OP_POW) why = power_of(&operands[0], e->binop.right, out);
    else if (!(why = poly_of(e->binop.right, rd, &operands[1]))) why = combined(e->binop.op, operands, out);
    lp_free(&operands[0]); lp_free(&operands[1]);
    return why;
}

static const char* poly_of(const Expr* e, LogReader* rd, LogPoly* out) {
    PFrac r;
    const char* why = NULL;
    switch (e->type) {
        case EXPR_LN: return log_term(e, rd, out);
        case EXPR_BINOP: return binop_poly(e, rd, out);
        case EXPR_NEG: {
            LogPoly inner, zero = lp_zeros(1);
            if ((why = poly_of(e->operand, rd, &inner))) { lp_free(&zero); return why; }
            *out = lp_plus(&zero, &inner, -1);
            lp_free(&inner); lp_free(&zero);
            return NULL;
        }
        case EXPR_CONST: case EXPR_VAR: case EXPR_PARAM: case EXPR_PFRAC: case EXPR_POLY: case EXPR_RATIONAL_FN:
            if (!param_to_pfrac(e, &r, &why)) return why;
            *out = lp_term(r, 0);
            return NULL;
        default: return NOT_LOG;
    }
}

// --- the levels ---

// θ^k as an expression: ln of the argument in canonical form
static Expr* theta_power(const LogReader* rd, int k) {
    Expr* t = create_ln(param_expr(pq_copy(&rd->u)));
    return k == 1 ? t : create_pow(t, create_const(k));
}

// the levels' results: b_k for k = 1 .. n + 1 (b[0] unused), and the last level's integrand a_0 − b_1·η
typedef struct {
    PFrac* b;
    int top;                        // n + 1
    PFrac rest;
} Levels;

static void levels_free(Levels* L) {
    for (int k = 0; k <= L->top; k++) pq_free(&L->b[k]);
    free(L->b);
    pq_free(&L->rest);
}

// c·x for an integer c
static PFrac times_int(const PFrac* x, long c) {
    PFrac k = pq_const_si(c), r = pq_mul(x, &k);
    pq_free(&k);
    return r;
}

// the integrand's coefficients and the level being solved
typedef struct {
    const LogPoly* f;
    int k;
} LevelInput;

// one level k >= 1: R_k and the constant d/(k+1) of b_(k+1) from ∫ (a_k − (k+1)·R_(k+1)·η); NULL, or why not
static const char* level(Levels* L, const LimitedProblem* shape, LevelInput in) {
    const LogPoly* f = in.f;
    int k = in.k;
    PFrac reta = pq_mul(&L->b[k + 1], shape->eta), scaled = times_int(&reta, k + 1), g = pq_add(&f->a[k], &scaled, -1);
    PFrac rational, d;
    const char* why = limited_integral(&(LimitedProblem){ &g, shape->eta, shape->e }, &rational, &d);
    if (!why) {
        PFrac c = pq_const_si(k + 1), share, sum;
        pq_div(&d, &c, &share);
        sum = pq_add(&L->b[k + 1], &share, 1);
        pq_free(&L->b[k + 1]);
        L->b[k + 1] = sum;                               // b_(k+1) = R_(k+1) + d/(k+1)
        pq_free(&L->b[k]);
        L->b[k] = rational;
        pq_free(&d); pq_free(&c); pq_free(&share);
    }
    pq_free(&reta); pq_free(&scaled); pq_free(&g);
    return why;
}

// whether b_k' + (k+1)·b_(k+1)·η = a_k for every k >= 1 and b_(n+1)' = 0
static bool levels_hold(const Levels* L, const LogPoly* f, const PFrac* eta) {
    bool ok = !pq_has_x(&L->b[L->top]);
    for (int k = 1; k < L->top && ok; k++) {
        PFrac db = pq_derivative(&L->b[k], 'x'), be = pq_mul(&L->b[k + 1], eta), s = times_int(&be, k + 1), lhs = pq_add(&db, &s, 1);
        ok = pq_eq(&lhs, &f->a[k]);
        pq_free(&db); pq_free(&be); pq_free(&s); pq_free(&lhs);
    }
    return ok;
}

// every level from the top; then the rest a_0 − b_1·η
static const char* solve_levels(const LogPoly* f, const LimitedProblem* shape, Levels* L) {
    int n = lp_degree(f);
    *L = (Levels){ malloc((size_t)(n + 2) * sizeof(PFrac)), n + 1, pq_const_si(0) };
    for (int k = 0; k <= n + 1; k++) L->b[k] = pq_const_si(0);
    const char* why = NULL;
    for (int k = n; k >= 1 && !why; k--) why = level(L, shape, (LevelInput){ f, k });
    if (!why && !levels_hold(L, f, shape->eta)) why = "internal error: the logarithm's levels do not check";
    if (!why) {
        PFrac be = pq_mul(&L->b[1], shape->eta);
        pq_free(&L->rest);
        L->rest = pq_add(&f->a[0], &be, -1);
        pq_free(&be);
    }
    return why;
}

// --- integration ---

// the integrand: its polynomial in θ, the logarithm, and the tree as written
typedef struct {
    const LogPoly* f;
    const LogReader* rd;
    const Expr* e;
} LogProblem;

// Σ b_k·θ^k into the answer, then ∫ rest
static const char* add_levels(ParamAnswer* a, const Levels* L, const LogProblem* pr) {
    const LogReader* rd = pr->rd;
    const Expr* e = pr->e;
    for (int k = L->top; k >= 1; k--)
        if (!pq_is_zero(&L->b[k])) answer_add(a, create_mul(param_fraction_expr(a, &L->b[k]), theta_power(rd, k)));
    return add_rational_integral(a, &L->rest, e);
}

// θ free of x: Σ θ^k·∫ a_k, each rational integral with its cases
static const char* constant_log(ParamAnswer* a, const LogProblem* pr) {
    const LogPoly* f = pr->f;
    const LogReader* rd = pr->rd;
    const Expr* e = pr->e;
    const char* why = NULL;
    for (int k = 0; k < f->n && !why; k++) {
        if (pq_is_zero(&f->a[k])) continue;
        ParamAnswer part = { .assume = a->assume };
        if (!(why = add_rational_integral(&part, &f->a[k], e))) {
            if (k > 0) { Expr* t = theta_power(rd, k); answer_times(&part, t); free_expr(t); }
            answer_merge(a, &part);
        }
        answer_free(&part);
    }
    return why;
}

// the integral of f into the answer
static const char* log_integral(ParamAnswer* a, const LogProblem* pr) {
    const LogPoly* f = pr->f;
    const LogReader* rd = pr->rd;
    const Expr* e = pr->e;
    if (!rd->node || !pq_has_x(&rd->u)) return constant_log(a, pr);
    PFrac du = pq_derivative(&rd->u, 'x'), eta;
    pq_div(&du, &rd->u, &eta);
    Levels L;
    const char* why = solve_levels(f, &(LimitedProblem){ NULL, &eta, e }, &L);
    if (!why) why = add_levels(a, &L, pr);
    levels_free(&L);
    pq_free(&du); pq_free(&eta);
    return why;
}

bool integrate_log_params(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    LogReader rd = { { { NULL, 0 }, { NULL, 0 } }, NULL };
    LogPoly f;
    if ((out->reason = poly_of(e, &rd, &f))) { if (rd.node) pq_free(&rd.u); return false; }
    ParamAnswer a = { .assume = assume };
    out->reason = log_integral(&a, &(LogProblem){ &f, &rd, e });
    bool ok = !out->reason && answer_cases(&a, out);
    answer_free(&a);
    lp_free(&f);
    if (rd.node) pq_free(&rd.u);
    return ok;
}
