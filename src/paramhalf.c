// ∫ f dx with parameters when every root of f is B^(k/2) (k odd) of a base that is a constant times a square:
//   κ·(1 + cos θ) = 2κ·cos²(θ/2),  κ·(1 − cos θ) = 2κ·sin²(θ/2),
//   κ·(1 + sin θ) = κ·(sin(θ/2) + cos(θ/2))²,  κ·(1 − sin θ) = κ·(cos(θ/2) − sin(θ/2))²,
//   κ·(1 − sin² θ) = κ·cos² θ,  κ·(1 − cos² θ) = κ·sin² θ      (θ linear in x, κ in K)
// With w the square's root, sqrt(B)/w is locally constant (its square is). When f is a product in which sqrt(B) has
// the effective exponent e (k times the powers and quotients above it), g = f with every B^(k/2) written w^k and
// G = ∫ g give F = Π (sqrt(B)/w)^e·G with F' = f on every interval where it is defined: no |cos(θ/2)| and no sign
// cases on κ. A root inside a sum is declined. g has sin and cos of multiples of θ/2 only and goes to the router (paramexp.c or paramsubst.c).
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_ROOTS = 8 };

typedef enum { W_COS_HALF, W_SIN_HALF, W_SUM_HALF, W_DIFF_HALF, W_COS, W_SIN } Square;

typedef struct {
    const Expr* node;           // B^(k/2) as written
    long k;                     // odd
    long exponent;              // the effective power of sqrt(B) in f: k times the powers and quotients above it
    Square square;
    PFrac theta;                // the trig argument
} HalfRoot;

typedef struct {
    HalfRoot r[MAX_ROOTS];
    int n;
    bool failed;
} HalfRoots;

// k/2 with k odd for sqrt or a power, into *k
static bool odd_half(const Expr* e, long* k) {
    if (e->type == EXPR_SQRT) { *k = 1; return true; }
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW) return false;
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e->binop.right, &p, &why)) return false;
    bool ok = mv_is_const(&p.num) && mv_is_const(&p.den) && p.num.n == 1 && rat_is_one(&p.den.t[0].c);
    if (ok) {
        const Rational* r = &p.num.t[0].c;
        ok = mpz_cmp_ui(mpq_denref(r->val), 2) == 0 && mpz_fits_slong_p(mpq_numref(r->val));
        if (ok) *k = mpz_get_si(mpq_numref(r->val));
    }
    pq_free(&p);
    return ok;
}

// --- the base: one trig function T of one argument, as p + q·τ + r·τ² over K ---

typedef struct {
    ExprType type;              // EXPR_SIN or EXPR_COS; 0 before the first
    char* arg;                  // its argument, printed
    const Expr* arg_node;
    bool mixed;
} Trig;

static void find_trig(const Expr* e, Trig* t) {
    if (t->mixed) return;
    if (e->type == EXPR_SIN || e->type == EXPR_COS) {
        char* a = expr_to_string(e->fn_arg);
        if (!t->type) { t->type = e->type; t->arg = a; t->arg_node = e->fn_arg; return; }
        if (t->type != e->type || strcmp(a, t->arg) != 0) t->mixed = true;
        free(a);
        return;
    }
    if (e->type == EXPR_BINOP) { find_trig(e->binop.left, t); find_trig(e->binop.right, t); }
    else if (e->type == EXPR_NEG) find_trig(e->operand, t);
    else if (e->type != EXPR_CONST && e->type != EXPR_PARAM && e->type != EXPR_PFRAC) t->mixed = true;
}

// e with the trig nodes written as the letter
static Expr* with_tau(const Expr* e, const char* tau) {
    if (e->type == EXPR_SIN || e->type == EXPR_COS) return create_var(tau);
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, with_tau(e->binop.left, tau), with_tau(e->binop.right, tau));
    if (e->type == EXPR_NEG) return create_neg(with_tau(e->operand, tau));
    return expr_copy(e);
}

// the coefficient of τ^j as a fraction over K
static PFrac tau_coeff(const PFrac* f, char tau, int j) {
    PFrac c;
    pq_make(mv_coeff(&f->num, tau, j), mv_copy(&f->den), &c);
    return c;
}

// which square the base is, from its coefficients in τ = T: false when none
static bool square_of(const PFrac* f, char tau, ExprType type, Square* out) {
    int d = mv_degree(&f->num, tau);
    if (mv_degree(&f->den, tau) > 0 || pq_has_x(f) || d < 1 || d > 2) return false;
    PFrac p = tau_coeff(f, tau, 0), q = tau_coeff(f, tau, 1), r = tau_coeff(f, tau, 2), zero = pq_const_si(0), mp = pq_add(&zero, &p, -1);
    bool found = false, cosine = type == EXPR_COS;
    if (d == 1 && !pq_is_zero(&p)) {                    // p·(1 ± T)
        if (pq_eq(&q, &p)) { *out = cosine ? W_COS_HALF : W_SUM_HALF; found = true; }
        else if (pq_eq(&q, &mp)) { *out = cosine ? W_SIN_HALF : W_DIFF_HALF; found = true; }
    }
    if (d == 2 && pq_is_zero(&q) && !pq_is_zero(&p) && pq_eq(&r, &mp)) { *out = cosine ? W_SIN : W_COS; found = true; }   // p·(1 − T²)
    PFrac* all[] = { &p, &q, &r, &zero, &mp };
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) pq_free(all[i]);
    return found;
}

// the root node e as a half-angle root, into h; false when its base is not one of the squares
static bool half_root(const Expr* e, long k, char tau, HalfRoot* h) {
    const Expr* base = e->type == EXPR_SQRT ? e->fn_arg : e->binop.left;
    Trig t = { 0, NULL, NULL, false };
    find_trig(base, &t);
    bool ok = t.type && !t.mixed;
    char name[2] = { tau, 0 };
    PFrac f;
    const char* why = NULL;
    if (ok) {
        Expr* lettered = with_tau(base, name);
        ok = param_to_pfrac(lettered, &f, &why);
        free_expr(lettered);
    }
    if (ok) { ok = square_of(&f, tau, t.type, &h->square); pq_free(&f); }
    if (ok) ok = param_to_pfrac(t.arg_node, &h->theta, &why);
    free(t.arg);
    if (ok) { h->node = e; h->k = k; }
    return ok;
}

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

// every root of e collected with its effective exponent (power: the product of the powers and quotient signs above
// it). A root must be a factor of f: under a sum or a function, sqrt(B) = (sqrt(B)/w)·w would not factor out
static void collect_roots(const Expr* e, long power, char tau, HalfRoots* R) {
    long k, n;
    if (R->failed || !param_has_root(e)) return;
    if (odd_half(e, &k)) {
        if (R->n == MAX_ROOTS || !half_root(e, k, tau, &R->r[R->n])) { R->failed = true; return; }
        R->r[R->n++].exponent = k * power;
        return;
    }
    if (integer_power(e, &n)) { collect_roots(e->binop.left, power * n, tau, R); return; }
    if (e->type == EXPR_NEG) { collect_roots(e->operand, power, tau, R); return; }
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) {
        collect_roots(e->binop.left, power, tau, R);
        collect_roots(e->binop.right, e->binop.op == OP_DIV ? -power : power, tau, R);
        return;
    }
    R->failed = true;                                   // a root inside a sum or a function
}

static void roots_free(HalfRoots* R) { for (int i = 0; i < R->n; i++) pq_free(&R->r[i].theta); }

// --- w and the integrand g ---

// θ·m/2 as an expression (m = 1 for half angles, 2 for θ itself)
static Expr* angle(const PFrac* theta, int m) {
    PFrac two = pq_const_si(2), mm = pq_const_si(m), t = pq_mul(theta, &mm), out;
    pq_div(&t, &two, &out);
    pq_free(&two); pq_free(&mm); pq_free(&t);
    return param_expr(out);
}

// the square's root w as an expression
static Expr* w_expr(const HalfRoot* h) {
    switch (h->square) {
        case W_COS_HALF: return create_cos(angle(&h->theta, 1));
        case W_SIN_HALF: return create_sin(angle(&h->theta, 1));
        case W_SUM_HALF: return create_add(create_sin(angle(&h->theta, 1)), create_cos(angle(&h->theta, 1)));
        case W_DIFF_HALF: return create_sub(create_cos(angle(&h->theta, 1)), create_sin(angle(&h->theta, 1)));
        case W_COS: return create_cos(angle(&h->theta, 2));
        default: return create_sin(angle(&h->theta, 2));
    }
}

// w^k
static Expr* w_power(const HalfRoot* h) {
    return h->k == 1 ? w_expr(h) : create_binop_expr(OP_POW, w_expr(h), create_const(h->k));
}

// e with every half-angle root replaced by its w^k
static Expr* without_roots(const Expr* e, const HalfRoots* R) {
    for (int i = 0; i < R->n; i++) if (R->r[i].node == e) return w_power(&R->r[i]);
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, without_roots(e->binop.left, R), without_roots(e->binop.right, R));
        case EXPR_NEG: return create_neg(without_roots(e->operand, R));
        case EXPR_SIN: case EXPR_COS: case EXPR_EXP: return create_function(e->type, without_roots(e->fn_arg, R));
        default: return expr_copy(e);
    }
}

// Π (sqrt(B)/w)^exponent, locally constant: f = Π (sqrt(B)/w)^exponent · g with g = f at sqrt(B) = w
static Expr* constant_ratio(const HalfRoots* R) {
    Expr* out = NULL;
    for (int i = 0; i < R->n; i++) {
        const Expr* base = R->r[i].node->type == EXPR_SQRT ? R->r[i].node->fn_arg : R->r[i].node->binop.left;
        Expr* r = create_div(create_sqrt(expr_copy(base)), w_expr(&R->r[i]));
        if (R->r[i].exponent != 1) r = create_binop_expr(OP_POW, r, create_const(R->r[i].exponent));
        out = out ? create_mul(out, r) : r;
    }
    return out;
}

bool param_half_angle_roots(const Expr* e) {
    char tau = param_spare_letter(e);
    HalfRoots R = { .n = 0, .failed = false };
    if (tau) collect_roots(e, 1, tau, &R);
    bool all = tau && !R.failed && R.n > 0;
    roots_free(&R);
    return all;
}

bool integrate_half_angle(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    char tau = param_spare_letter(e);
    HalfRoots R = { .n = 0, .failed = false };
    if (tau) collect_roots(e, 1, tau, &R);
    if (!tau || R.failed || R.n == 0) {
        roots_free(&R);
        out->reason = "roots of trig expressions that are not a constant times a square (with parameters)";
        return false;
    }
    Expr* g = without_roots(e, &R);
    bool ok = integrate_params_generic(g, assume, out);
    free_expr(g);
    if (ok) {
        Expr* ratio = constant_ratio(&R);
        for (int i = 0; i < out->n_cases; i++) out->cases[i].answer = create_mul(expr_copy(ratio), out->cases[i].answer);
        free_expr(ratio);
    }
    roots_free(&R);
    return ok;
}
