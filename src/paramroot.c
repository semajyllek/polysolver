// ∫ f dx with parameters when every root in f is a power of one linear L = p + q·x: sqrt(L), L^(k/N). With
// u = L^(1/N) (N the lcm of the roots' denominators), x = (u^N − p)/q and dx = (N/q)·u^(N−1) du, so f becomes free of
// roots in u: a rational function, or exp/ln/sin/cos of polynomials in u (sin(a + b·sqrt(x)) = sin(a + b·u)), which
// the rest of the parameter integrator takes with its cases. Then u = L^(1/N) is put back, u^k written as
// L^⌊k/N⌋·(L^(1/N))^(k mod N). Where L >= 0 (or any L for odd N) the substitution is a bijection, so the answer holds
// there.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_ROOT = 12 };                                 // the largest N

// the roots seen: their common radicand and the lcm of their exponents' denominators
typedef struct {
    PFrac line;
    bool has_line;
    long n;
    const char* why;
} Roots;

// a rational exponent that is not an integer, from a constant expression; false otherwise
static bool fractional(const Expr* e, Rational* k) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e, &p, &why)) return false;
    bool ok = mv_is_const(&p.num) && mv_is_const(&p.den) && p.num.n == 1;
    if (ok) {
        rat_div(k, &p.num.t[0].c, &p.den.t[0].c);
        ok = mpz_cmp_ui(mpq_denref(k->val), 1) != 0;
    }
    pq_free(&p);
    return ok;
}

// base^k: a root of a linear radicand, the same as every other one
static void add_root(Roots* R, const Expr* base, const Rational* k) {
    PFrac b;
    const char* why = NULL;
    if (!param_to_pfrac(base, &b, &why)) { R->why = "a root of an expression with functions"; return; }
    bool linear = mv_degree(&b.num, 'x') == 1 && mv_degree(&b.den, 'x') <= 0;
    bool mobius = mv_degree(&b.num, 'x') <= 1 && mv_degree(&b.den, 'x') == 1;   // (p + q·x)/(r + s·x)
    if (!linear && !mobius) { pq_free(&b); R->why = "a root of an expression that is not linear in x (with parameters)"; return; }
    if (R->has_line && !pq_eq(&b, &R->line)) { pq_free(&b); R->why = "roots of different expressions (with parameters)"; return; }
    if (R->has_line) pq_free(&b);
    else { R->line = b; R->has_line = true; }
    long d = mpz_get_si(mpq_denref(k->val));
    mpz_t l;
    mpz_init_set_si(l, R->n);
    mpz_lcm_ui(l, l, (unsigned long)d);
    R->n = mpz_get_si(l);
    mpz_clear(l);
    if (R->n > MAX_ROOT) R->why = "a root of order above 12";
}

// whether e is a root node (sqrt, or a power with a fractional exponent), its exponent in *k
static bool root_node(const Expr* e, Rational* k) {
    if (e->type == EXPR_SQRT) { rat_set_si(k, 1, 2); return true; }
    return e->type == EXPR_BINOP && e->binop.op == OP_POW && fractional(e->binop.right, k);
}

static const Expr* root_base(const Expr* e) { return e->type == EXPR_SQRT ? e->fn_arg : e->binop.left; }

// every root collected: a root whose base has roots in it (sqrt(a + b·x^(1/3))) is an outer root, kept in u, its base
// searched instead
static void collect(Roots* R, const Expr* e) {
    if (R->why) return;
    Rational k;
    rat_init(&k);
    bool root = root_node(e, &k), outer = root && param_has_root(root_base(e));
    if (root && !outer) add_root(R, root_base(e), &k);
    rat_clear(&k);
    if (outer) { collect(R, root_base(e)); return; }
    if (R->why) return;
    switch (e->type) {
        case EXPR_BINOP: collect(R, e->binop.left); collect(R, e->binop.right); return;
        case EXPR_NEG: collect(R, e->operand); return;
        case EXPR_LN: collect(R, e->ln_arg); return;
        case EXPR_SQRT: return;
        case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH:
        case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: collect(R, e->fn_arg); return;
        default: return;
    }
}

// --- the integrand in u ---

// what x and the roots become: x = X(u); a root L^k → u^(k·N)
typedef struct {
    const Roots* R;
    Expr* x;
} InU;

static Expr* in_u(const InU* s, const Expr* e);

static Expr* u_power(long m) {
    Expr* u = create_var("x");
    return m == 1 ? u : create_pow(u, create_const(m));
}

static Expr* node_in_u(const InU* s, const Expr* e) {
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, in_u(s, e->binop.left), in_u(s, e->binop.right));
    if (e->type == EXPR_NEG) return create_neg(in_u(s, e->operand));
    if (e->type == EXPR_LN) return create_ln(in_u(s, e->ln_arg));
    return create_function(e->type, in_u(s, e->fn_arg));
}

// a root's power of u: k·N for L^k
static long u_exponent(const InU* s, const Rational* k) {
    Rational m, n;
    rat_init(&m); rat_init(&n);
    mpq_set_si(n.val, s->R->n, 1);
    rat_mul(&m, k, &n);
    long out = mpz_get_si(mpq_numref(m.val));             // an integer: N is a multiple of k's denominator
    rat_clear(&m); rat_clear(&n);
    return out;
}

// an outer root rebuilt over its base in u
static Expr* outer_in_u(const InU* s, const Expr* e) {
    if (e->type == EXPR_SQRT) return create_sqrt(in_u(s, e->fn_arg));
    return create_pow(in_u(s, e->binop.left), expr_copy(e->binop.right));
}

static Expr* in_u(const InU* s, const Expr* e) {
    Rational k;
    rat_init(&k);
    bool root = root_node(e, &k), outer = root && param_has_root(root_base(e));
    long m = root && !outer ? u_exponent(s, &k) : 0;
    rat_clear(&k);
    if (outer) return outer_in_u(s, e);
    if (root) return u_power(m);
    switch (e->type) {
        case EXPR_VAR: return expr_copy(s->x);
        case EXPR_PFRAC: case EXPR_POLY: case EXPR_RATIONAL_FN: return param_subst_x(e, s->x);
        case EXPR_BINOP: case EXPR_NEG: case EXPR_LN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN:
        case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES:
            return node_in_u(s, e);
        default: return expr_copy(e);
    }
}

// whether the radicand is a Möbius fraction (p + q·x)/(r + s·x), s ≠ 0
static bool is_mobius(const Roots* R) { return mv_degree(&R->line.den, 'x') == 1; }

// for L = (p + q·x)/(r + s·x): x = (p − r·U)/(s·U − q) and dx/du = N·u^(N−1)·(r·q − s·p)/(s·U − q)², U = u^N
static void mobius_change(const Roots* R, PFrac* x, PFrac* dx) {
    MPoly p = mv_coeff(&R->line.num, 'x', 0), q = mv_coeff(&R->line.num, 'x', 1);
    MPoly r = mv_coeff(&R->line.den, 'x', 0), s = mv_coeff(&R->line.den, 'x', 1), one = mv_const_si(1);
    MPoly U = mv_times_power(&one, 'x', (int)R->n), rU = mv_mul(&r, &U), sU = mv_mul(&s, &U);
    MPoly top = mv_add(&p, &rU, -1), bottom = mv_add(&sU, &q, -1), square = mv_mul(&bottom, &bottom);
    MPoly rq = mv_mul(&r, &q), sp = mv_mul(&s, &p), det = mv_add(&rq, &sp, -1), nn = mv_const_si(R->n);
    MPoly lower = mv_times_power(&det, 'x', (int)R->n - 1), slope = mv_mul(&lower, &nn);
    pq_make(top, mv_copy(&bottom), x);
    pq_make(slope, square, dx);
    mv_free(&p); mv_free(&q); mv_free(&r); mv_free(&s); mv_free(&one); mv_free(&U); mv_free(&rU); mv_free(&sU);
    mv_free(&bottom); mv_free(&rq); mv_free(&sp); mv_free(&det); mv_free(&nn); mv_free(&lower);
}

// x = (u^N − p)/q and dx/du = (N/q)·u^(N−1), as fractions in u (the x slot)
static void change_of_variable(const Roots* R, PFrac* x, PFrac* dx) {
    if (is_mobius(R)) { mobius_change(R, x, dx); return; }
    MPoly p = mv_coeff(&R->line.num, 'x', 0), q = mv_coeff(&R->line.num, 'x', 1), one = mv_const_si(1);
    MPoly un = mv_times_power(&one, 'x', (int)R->n), un_den = mv_mul(&un, &R->line.den), diff = mv_add(&un_den, &p, -1);
    MPoly scaled_un = mv_times_power(&one, 'x', (int)R->n - 1), nn = mv_const_si(R->n), top = mv_mul(&scaled_un, &nn);
    pq_make(diff, mv_copy(&q), x);                                 // L = (p + q·x)/den: x = (u^N·den − p)/q
    pq_make(mv_mul(&top, &R->line.den), mv_copy(&q), dx);
    mv_free(&p); mv_free(&q); mv_free(&one); mv_free(&un); mv_free(&un_den); mv_free(&scaled_un); mv_free(&nn); mv_free(&top);
}

// --- putting u back ---

// the functions whose argument u is put back inside (atanh: paramtri's complex-root logs)
static bool walked_function(ExprType type) {
    return type == EXPR_ATAN || type == EXPR_ATANH || type == EXPR_EXP || type == EXPR_SIN || type == EXPR_COS || type == EXPR_SQRT;
}

// L^(1/N): sqrt(L) for N = 2
static Expr* root_expr(const Roots* R) {
    Expr* l = param_expr(pq_copy(&R->line));
    if (R->n == 2) return create_sqrt(l);
    Rational inv = rat_from_si(1, R->n);
    Expr* out = create_pow(l, create_const_rat(&inv));
    rat_clear(&inv);
    return out;
}

// u^k as L^⌊k/N⌋·u^(k mod N) for k >= 0 (u = L^(1/N))
static Expr* power_back(const Roots* R, long k) {
    long whole = k / R->n, rest = k % R->n;
    Expr* w = whole ? param_expr(pq_copy(&R->line)) : NULL, *r = rest ? root_expr(R) : NULL;
    if (w && whole > 1) w = create_pow(w, create_const(whole));
    if (r && rest > 1) r = create_pow(r, create_const(rest));
    if (!w) return r ? r : create_const(1);
    return r ? create_mul(w, r) : w;
}

// e with the powers of u = L^(1/N) folded: (L^(1/N))^k → L^⌊k/N⌋·(L^(1/N))^(k mod N)
static Expr* folded(const Roots* R, const Expr* e, const Expr* u) {
    if (e->type == EXPR_BINOP && e->binop.op == OP_POW && e->binop.right->type == EXPR_CONST) {
        char *a = expr_to_string(e->binop.left), *b = expr_to_string(u);
        bool same = strcmp(a, b) == 0;
        free(a); free(b);
        const Rational* k = &e->binop.right->constant;
        if (same && mpz_cmp_ui(mpq_denref(k->val), 1) == 0 && mpz_sgn(mpq_numref(k->val)) > 0) return power_back(R, mpz_get_si(mpq_numref(k->val)));
    }
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, folded(R, e->binop.left, u), folded(R, e->binop.right, u));
    if (e->type == EXPR_NEG) return create_neg(folded(R, e->operand, u));
    if (e->type == EXPR_LN) return create_ln(folded(R, e->ln_arg, u));
    if (walked_function(e->type)) return create_function(e->type, folded(R, e->fn_arg, u));
    return expr_copy(e);
}

// --- square roots: a fraction in u as A + B·u, A and B rational in x ---

// p(−u)
static MPoly reflected(const MPoly* p) {
    MPoly out = mv_copy(p);
    for (int i = 0; i < out.n; i++) if (out.t[i].e['x' - 'a'] % 2) rat_neg(&out.t[i].c, &out.t[i].c);
    return out;
}

// the powers u^(2k + parity) of p as Σ c·L^k, a fraction in x
static PFrac even_part(const MPoly* p, int parity, const PFrac* line) {
    PFrac sum = pq_const_si(0);
    for (int k = parity; k <= mv_degree(p, 'x'); k += 2) {
        PFrac c, lk, t, s;
        pq_make(mv_coeff(p, 'x', k), mv_const_si(1), &c);
        pq_pow(line, k / 2, &lk);
        t = pq_mul(&c, &lk); s = pq_add(&sum, &t, 1);
        pq_free(&c); pq_free(&lk); pq_free(&t); pq_free(&sum);
        sum = s;
    }
    return sum;
}

// n(u)/d(u) = (E + u·O)/D with n·d(−u) = E(u²) + u·O(u²), d·d(−u) = D(u²): A + B·sqrt(L)
static Expr* split_by_root(const Roots* R, const PFrac* r, const Expr* u) {
    MPoly dr = reflected(&r->den), num = mv_mul(&r->num, &dr), den = mv_mul(&r->den, &dr);
    PFrac e = even_part(&num, 0, &R->line), o = even_part(&num, 1, &R->line), d = even_part(&den, 0, &R->line), a, b;
    pq_div(&e, &d, &a); pq_div(&o, &d, &b);
    Expr* out = pq_is_zero(&b) ? NULL : create_mul(param_expr(pq_copy(&b)), expr_copy(u));
    if (!pq_is_zero(&a)) out = out ? create_add(param_expr(pq_copy(&a)), out) : param_expr(pq_copy(&a));
    mv_free(&dr); mv_free(&num); mv_free(&den);
    pq_free(&e); pq_free(&o); pq_free(&d); pq_free(&a); pq_free(&b);
    return out ? out : create_const(0);
}

// --- Möbius radicands: a fraction in u reduced mod u^N − L to Σ A_e(x)·u^e ---

// a polynomial in u as N residues Σ_q c_(qN+r)·L^q, fractions in x
static PFrac* mobius_residues(const Roots* R, const MPoly* poly) {
    PFrac* r = malloc((size_t)R->n * sizeof(PFrac));
    for (long i = 0; i < R->n; i++) r[i] = pq_const_si(0);
    for (int j = 0; j <= mv_degree(poly, 'x'); j++) {
        PFrac c = pq_from_mp(mv_coeff(poly, 'x', j)), lq, term, sum;
        pq_pow(&R->line, j / R->n, &lq);
        term = pq_mul(&c, &lq);
        sum = pq_add(&r[j % R->n], &term, 1);
        pq_free(&r[j % R->n]); pq_free(&c); pq_free(&lq); pq_free(&term);
        r[j % R->n] = sum;
    }
    return r;
}

static void free_mobius_residues(PFrac* r, long n) {
    for (long i = 0; i < n; i++) pq_free(&r[i]);
    free(r);
}

// A·u^e as an expression, u^e a power of the root
static Expr* mobius_term(PFrac A, long e, const Expr* u) {
    Expr* a = param_expr(A);
    if (e == 0) return a;
    Expr* power = e == 1 ? expr_copy(u) : create_pow(expr_copy(u), create_const(e));
    return create_mul(a, power);
}

// n(u)/d(u) as Σ A_e·u^e when d reduces to one power u^s; NULL otherwise
static Expr* mobius_grouped(const Roots* R, const PFrac* g, const Expr* u) {
    PFrac* nr = mobius_residues(R, &g->num), *dr = mobius_residues(R, &g->den);
    long s = -1;
    for (long i = 0; i < R->n; i++) if (!pq_is_zero(&dr[i])) s = s < 0 ? i : -2;
    Expr* out = NULL;
    for (long r = 0; s >= 0 && r < R->n; r++) {
        if (pq_is_zero(&nr[r])) continue;
        PFrac A, B;
        pq_div(&nr[r], &dr[s], &A);
        long e = r - s;
        if (e < 0) { pq_div(&A, &R->line, &B); pq_free(&A); A = B; e += R->n; }   // u^−j = u^(N−j)/L
        Expr* term = mobius_term(A, e, u);
        out = out ? create_add(out, term) : term;
    }
    if (s >= 0 && !out) out = create_const(0);
    free_mobius_residues(nr, R->n); free_mobius_residues(dr, R->n);
    return out;
}

// e with every fraction in u grouped by powers of the root (Möbius L), the rest by param_subst_x
static Expr* mobius_back(const Roots* R, const Expr* e, const Expr* u) {
    PFrac whole;
    const char* why = NULL;
    if (e->type == EXPR_BINOP && param_to_pfrac(e, &whole, &why)) {   // a function-free quotient of parts: one fraction
        Expr* g = mobius_grouped(R, &whole, u);
        pq_free(&whole);
        if (g) return g;
    }
    if (e->type == EXPR_PFRAC) {
        Expr* g = mobius_grouped(R, e->pfrac, u);
        return g ? g : param_subst_x(e, u);
    }
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, mobius_back(R, e->binop.left, u), mobius_back(R, e->binop.right, u));
    if (e->type == EXPR_NEG) return create_neg(mobius_back(R, e->operand, u));
    if (e->type == EXPR_LN) return create_ln(mobius_back(R, e->ln_arg, u));
    if (e->type == EXPR_ATAN || e->type == EXPR_ATANH || e->type == EXPR_SQRT) return create_function(e->type, mobius_back(R, e->fn_arg, u));
    return param_subst_x(e, u);
}

// e with every fraction in u written A + B·sqrt(L) (N = 2), the rest by param_subst_x
static Expr* back_in_x(const Roots* R, const Expr* e, const Expr* u) {
    if (is_mobius(R)) return mobius_back(R, e, u);
    if (R->n == 2 && e->type == EXPR_PFRAC) return split_by_root(R, e->pfrac, u);
    if (R->n == 2 && e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, back_in_x(R, e->binop.left, u), back_in_x(R, e->binop.right, u));
    if (R->n == 2 && e->type == EXPR_NEG) return create_neg(back_in_x(R, e->operand, u));
    if (R->n == 2 && e->type == EXPR_LN) return create_ln(back_in_x(R, e->ln_arg, u));
    if (R->n == 2 && walked_function(e->type))
        return create_function(e->type, back_in_x(R, e->fn_arg, u));
    return param_subst_x(e, u);
}

// every answer with u put back
static void put_back(const Roots* R, ParamIntegral* r) {
    Expr* u = root_expr(R);
    for (int i = 0; i < r->n_cases; i++) {
        Expr* back = back_in_x(R, r->cases[i].answer, u), *f = folded(R, back, u);
        free_expr(r->cases[i].answer); free_expr(back);
        r->cases[i].answer = f;
    }
    free_expr(u);
}

// --- the substitution ---

bool param_has_root(const Expr* e) {
    Rational k;
    rat_init(&k);
    bool root = root_node(e, &k);
    rat_clear(&k);
    if (root) return true;
    switch (e->type) {
        case EXPR_BINOP: return param_has_root(e->binop.left) || param_has_root(e->binop.right);
        case EXPR_NEG: return param_has_root(e->operand);
        case EXPR_LN: return param_has_root(e->ln_arg);
        case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH:
        case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return param_has_root(e->fn_arg);
        default: return false;
    }
}

// q ≠ 0 among out's conditions, q the line's x-coefficient: x = (u^N − p)/q needs it (at q = 0 the root is a constant
// and 1/(x·sqrt(a + b·x)) at b = 0 is ln|x|/sqrt(a), which the formula in u does not give)
static void slope_condition(const PFrac* line, ParamIntegral* out) {
    MPoly q = mv_coeff(&line->num, 'x', 1), key;
    if (mv_degree(&line->den, 'x') == 1) {              // Möbius: r·q − s·p ≠ 0
        MPoly p = mv_coeff(&line->num, 'x', 0), r = mv_coeff(&line->den, 'x', 0), s = mv_coeff(&line->den, 'x', 1);
        MPoly rq = mv_mul(&r, &q), sp = mv_mul(&s, &p);
        mv_free(&q);
        q = mv_add(&rq, &sp, -1);
        mv_free(&p); mv_free(&r); mv_free(&s); mv_free(&rq); mv_free(&sp);
    }
    Rational unit;
    rat_init(&unit);
    key = mv_primitive(&q, &unit);
    rat_clear(&unit); mv_free(&q);
    bool known = mv_is_const(&key);
    for (int i = 0; i < out->n_nonzero && !known; i++) known = mv_eq(&out->nonzero[i], &key);
    if (known) { mv_free(&key); return; }
    out->nonzero = realloc(out->nonzero, (size_t)(out->n_nonzero + 1) * sizeof(MPoly));
    out->nonzero[out->n_nonzero++] = key;
}

// --- two linear bases: A^α·B^β = B^(α+β)·(A/B)^α when α + β is an integer ---

// the integrand as rest·A^α·B^β: root-free factors kept as they are written, roots of at most two linear bases
enum { MAX_PENDING = 4 };                               // products of the bases read before them

typedef struct {
    Expr* rest;                                         // the product of the root-free factors (NULL for 1)
    PFrac base[2];
    Rational power[2];
    int bases;
    PFrac pending[MAX_PENDING];                         // non-linear bases, A^i·B^j once both are known
    Rational pending_power[MAX_PENDING];
    int n_pending;
    bool failed;
} TwoBases;

static void read_two(TwoBases* T, const Expr* e, long sign);

// base^k into the slot of its base (a new one when there is room)
static void add_base(TwoBases* T, const Expr* base, const Rational* k) {
    PFrac b;
    const char* why = NULL;
    if (param_has_root(base) || !param_to_pfrac(base, &b, &why)) { T->failed = true; return; }
    bool linear = mv_degree(&b.num, 'x') == 1 && mv_degree(&b.den, 'x') <= 0;
    if (!linear && mv_degree(&b.den, 'x') <= 0 && T->n_pending < MAX_PENDING) {   // 1 − a²x²: split at the end
        T->pending[T->n_pending] = b;
        rat_init(&T->pending_power[T->n_pending]);
        rat_set(&T->pending_power[T->n_pending++], k);
        return;
    }
    int at = -1;
    for (int i = 0; i < T->bases && at < 0; i++) if (pq_eq(&T->base[i], &b)) at = i;
    if (!linear || (at < 0 && T->bases == 2)) { pq_free(&b); T->failed = true; return; }
    if (at < 0) { at = T->bases++; T->base[at] = b; rat_init(&T->power[at]); }
    else pq_free(&b);
    rat_add(&T->power[at], &T->power[at], k);
}

// a root-free factor to the power ±1, into the rest
static void add_rest(TwoBases* T, const Expr* e, long sign) {
    Expr* f = sign > 0 ? expr_copy(e) : create_div(create_const(1), expr_copy(e));
    T->rest = T->rest ? create_mul(T->rest, f) : f;
}

// a root node base^k, k·sign into its base
static void read_root(TwoBases* T, const Expr* e, long sign) {
    Rational k, s;
    rat_init(&k);
    root_node(e, &k);
    s = rat_from_si(sign, 1);
    rat_mul(&k, &k, &s);
    add_base(T, root_base(e), &k);
    rat_clear(&k); rat_clear(&s);
}

static void read_two(TwoBases* T, const Expr* e, long sign) {
    if (T->failed) return;
    Rational k;
    rat_init(&k);
    bool root = root_node(e, &k);
    rat_clear(&k);
    if (!param_has_root(e)) add_rest(T, e, sign);
    else if (root) read_root(T, e, sign);
    else if (e->type == EXPR_BINOP && e->binop.op == OP_MUL) { read_two(T, e->binop.left, sign); read_two(T, e->binop.right, sign); }
    else if (e->type == EXPR_BINOP && e->binop.op == OP_DIV) { read_two(T, e->binop.left, sign); read_two(T, e->binop.right, -sign); }
    else if (e->type == EXPR_NEG) { Expr* minus = create_const(-1); add_rest(T, minus, 1); free_expr(minus); read_two(T, e->operand, sign); }
    else T->failed = true;
}

static void free_two(TwoBases* T) {
    if (T->rest) free_expr(T->rest);
    for (int i = 0; i < T->bases; i++) { pq_free(&T->base[i]); rat_clear(&T->power[i]); }
    for (int i = 0; i < T->n_pending; i++) { pq_free(&T->pending[i]); rat_clear(&T->pending_power[i]); }
}

// how often the polynomial *p divides by the base's numerator, *p divided by it as often
static long divisions(MPoly* p, const PFrac* base) {
    long times = 0;
    MPoly q;
    while (mv_degree(p, 'x') > 0 && mv_divexact(p, &base->num, &q)) { mv_free(p); *p = q; times++; }
    return times;
}

// *power += k·times
static void add_times(Rational* power, const Rational* k, long times) {
    Rational t = rat_from_si(times, 1);
    rat_mul(&t, &t, k);
    rat_add(power, power, &t);
    rat_clear(&t);
}

// every pending base Q^k as A^(i·k)·B^(j·k), Q = A^i·B^j exactly (over constant denominators 1); false otherwise
static bool pending_split(TwoBases* T) {
    bool ok = T->bases == 2;
    for (int i = 0; i < T->n_pending && ok; i++) {
        bool unit = mv_is_const(&T->base[0].den) && mv_is_const(&T->base[1].den) && mv_is_const(&T->pending[i].den);
        unit = unit && rat_is_one(&T->base[0].den.t[0].c) && rat_is_one(&T->base[1].den.t[0].c) && rat_is_one(&T->pending[i].den.t[0].c);
        MPoly p = mv_copy(&T->pending[i].num);
        long a = unit ? divisions(&p, &T->base[0]) : 0, b = unit ? divisions(&p, &T->base[1]) : 0;
        ok = unit && mv_is_const(&p) && !mv_is_zero(&p) && rat_is_one(&p.t[0].c);
        mv_free(&p);
        if (ok) { add_times(&T->power[0], &T->pending_power[i], a); add_times(&T->power[1], &T->pending_power[i], b); }
    }
    return ok;
}

// rest·B^(α+β)·(A/B)^α as an expression; NULL unless there are two bases with α + β whole and α not
static Expr* joined_bases(TwoBases* T) {
    if (T->failed || T->bases != 2 || !pending_split(T)) return NULL;
    Rational sum;
    rat_init(&sum);
    rat_add(&sum, &T->power[0], &T->power[1]);
    bool whole = mpz_cmp_ui(mpq_denref(sum.val), 1) == 0 && mpz_fits_slong_p(mpq_numref(sum.val));
    long total = whole ? mpz_get_si(mpq_numref(sum.val)) : 0;
    rat_clear(&sum);
    if (!whole) return NULL;
    PFrac ratio, power;
    if (!pq_div(&T->base[0], &T->base[1], &ratio)) return NULL;
    Expr* root = create_pow(param_expr(ratio), create_const_rat(&T->power[0]));
    Expr* out = root;
    if (total && pq_pow(&T->base[1], labs(total), &power)) {
        Expr* b = param_expr(power);
        out = total > 0 ? create_mul(b, out) : create_div(out, b);
    }
    return T->rest ? create_mul(expr_copy(T->rest), out) : out;
}

// ∫ rest·A^α·B^β as ∫ rest·B^(α+β)·(A/B)^α: one root of a Möbius fraction (order >= 3)
static bool two_bases(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    TwoBases T = { .rest = NULL, .bases = 0, .n_pending = 0, .failed = false };
    read_two(&T, e, 1);
    Expr* joined = joined_bases(&T);
    free_two(&T);
    if (!joined) { out->reason = "roots of different expressions (with parameters)"; return false; }
    bool ok = integrate_roots(joined, assume, out);
    free_expr(joined);
    if (!ok) out->reason = "roots of different expressions (with parameters)";
    return ok;
}

bool integrate_roots(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    Roots R = { .has_line = false, .n = 1, .why = NULL };
    collect(&R, e);
    if (!R.why && R.has_line && is_mobius(&R) && R.n == 2) R.why = "a root of an expression that is not linear in x (with parameters)";
    if (R.why && strstr(R.why, "different expressions")) {   // A^α·B^β with α + β whole: B^(α+β)·(A/B)^α
        if (R.has_line) pq_free(&R.line);
        return two_bases(e, assume, out);
    }
    if (R.why || !R.has_line) {
        out->reason = R.why ? R.why : "no root";
        if (R.has_line) pq_free(&R.line);
        return false;
    }
    PFrac x, dx;
    change_of_variable(&R, &x, &dx);
    InU s = { &R, param_expr(pq_copy(&x)) };
    PFrac* jac = malloc(sizeof(PFrac));
    *jac = dx;
    Expr* f = create_mul(in_u(&s, e), create_pfrac(jac));
    int saved = R.n % 2 == 0 ? param_positive_variable_begin() : -1;   // u = L^(1/N) >= 0 for even N
    bool ok = integrate_params_generic(f, assume, out);
    if (saved >= 0) param_positive_variable_end(saved);
    if (ok) { put_back(&R, out); slope_condition(&R.line, out); }
    free_expr(f); free_expr(s.x);
    pq_free(&x); pq_free(&R.line);
    return ok;
}
