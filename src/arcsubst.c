// Inverse functions of one argument L = (α·x + β)/(γ·x + δ) (linear when γ = 0), all the same function: u = asin(L), acos(L), atan(L), asinh(L),
// acosh(L) or atanh(L). Then L = sin u, cos u, tan u, sinh u, cosh u or tanh u, x = (δ·L(u) - β)/(α - γ·L(u)) with
// dx = (αδ - βγ)·L'(u)/(α - γ·L(u))² du, and
// the root of the matching quadratic Q(L) is a function of u on the principal branch:
//   asin: sqrt(1 - L²) = cos u      acos: sqrt(1 - L²) = sin u      atan: sqrt(1 + L²) = 1/cos u
//   asinh: sqrt(1 + L²) = cosh u    acosh: sqrt(L² - 1) = sinh u    atanh: sqrt(1 - L²) = 1/cosh u
// (κ·Q for a constant κ > 0 gives sqrt(κ) times that). The integral in u (sin/cos or exp, by the Risch integrators)
// comes back through sin u, cos u (or e^u) as algebraic functions of L with r = sqrt(Q(L)):
//   asin: sin = L, cos = r;  acos: sin = r, cos = L;  atan: sin = L/r, cos = 1/r;
//   asinh, acosh: e^u = L + r;  atanh: e^u = (1 + L)/r,
// multiples k·u by de Moivre or (e^u)^k, tan(u/2) = sin u/(1 + cos u), and u = the inverse function itself.
// The answer is checked numerically at points inside the function's domain; a proof in u is one in x (the
// fields Q(x, r, u) and Q(u, sin u, cos u) or Q(u, e^u) correspond, and each side is elementary over the other).
// In these comments L is the argument, Q the quadratic, r = sqrt(Q(L)), u the inverse function.
#include "arcsubst.h"
#include "algsqrt.h"
#include "risch.h"
#include "polynomial.h"
#include "rischk1.h"
#include "factor.h"
#include "answersimp.h"
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define MAX_MULTIPLE 24                                         // sin(k·u) by de Moivre up to this k

typedef struct {
    ExprType kind;                                              // EXPR_ASIN .. EXPR_ATANH, or EXPR_ATAN
    Expr* line;                                                 // L, canonical: a polynomial or a rational function
    Rational alpha, beta, gamma, delta;                         // L = (α·x + β)/(γ·x + δ)
    bool found;
    const char* unsupported;
} Arc;

static bool is_arc(ExprType t) { return t == EXPR_ATAN || is_inverse_function(t); }

// e is u itself: the inverse function with the same argument (atan(sqrt(77)/35·L) in an answer is not u = atan(5x))
static bool is_u(const Expr* e, const Expr* arc) {
    if (e->type != arc->type) return false;
    Expr* difference = create_sub(expr_copy(e->fn_arg), expr_copy(arc->fn_arg));
    Expr* canonical = canonicalize(difference);
    free_expr(difference);
    Rational zero;
    rat_init(&zero);
    bool same = canonical && sqf_constant_of(canonical, &zero) && rat_is_zero(&zero);
    rat_clear(&zero);
    free_expr(canonical);
    return same;
}

// u anywhere in e
static bool has_u(const Expr* e, const Expr* arc) {
    if (is_u(e, arc)) return true;
    switch (e->type) {
        case EXPR_BINOP: return has_u(e->binop.left, arc) || has_u(e->binop.right, arc);
        case EXPR_NEG: return has_u(e->operand, arc);
        case EXPR_LN: return has_u(e->ln_arg, arc);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: return has_u(e->fn_arg, arc);
        default: return is_inverse_function(e->type) && has_u(e->fn_arg, arc);
    }
}
static bool hyperbolic(ExprType t) { return t == EXPR_ASINH || t == EXPR_ACOSH || t == EXPR_ATANH; }

static void note(Arc* A, const char* why) { if (!A->unsupported) A->unsupported = why; }

// L = (α·x + β)/(γ·x + δ) read from a canonical argument; false unless linear or Möbius (and not constant)
static bool mobius(const Expr* argument, Arc* A) {
    const Polynomial *num = NULL, *den = NULL;
    if (argument->type == EXPR_POLY) num = argument->poly;
    else if (argument->type == EXPR_RATIONAL_FN) { num = argument->ratfn.num; den = argument->ratfn.den; }
    if (!num || polynomial_degree(num) > 1 || (den && polynomial_degree(den) != 1) || (!den && polynomial_degree(num) != 1)) return false;
    poly_coeff(&A->alpha, num, 1); poly_coeff(&A->beta, num, 0);
    if (den) { poly_coeff(&A->gamma, den, 1); poly_coeff(&A->delta, den, 0); }
    else { mpq_set_ui(A->gamma.val, 0, 1); mpq_set_ui(A->delta.val, 1, 1); }
    return true;
}

// an inverse function node joined to *A: the same function of the same linear or Möbius argument
static void join_arc(const Expr* e, Arc* A) {
    Expr* argument = canonicalize(e->fn_arg);
    if (!A->found) {
        A->found = true;
        A->kind = e->type;
        if (argument && mobius(argument, A)) { A->line = argument; return; }
        note(A, "inverse trig and hyperbolic functions need an argument (a·x + b)/(c·x + d) (such as asin(2x + 3)) for now");
    } else if (!A->line || !argument || A->kind != e->type) {
        note(A, "different inverse functions, or different arguments, together are not supported yet");
    } else {
        Expr* difference = canonicalize(create_sub(expr_copy(argument), expr_copy(A->line)));
        Rational zero;
        rat_init(&zero);
        if (!difference || !sqf_constant_of(difference, &zero) || !rat_is_zero(&zero))
            note(A, "different inverse functions, or different arguments, together are not supported yet");
        rat_clear(&zero);
        free_expr(difference);
    }
    free_expr(argument);
}

static void find_arcs(const Expr* e, Arc* A) {
    switch (e->type) {
        case EXPR_BINOP: find_arcs(e->binop.left, A); find_arcs(e->binop.right, A); return;
        case EXPR_NEG: find_arcs(e->operand, A); return;
        case EXPR_LN: find_arcs(e->ln_arg, A); return;
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: find_arcs(e->fn_arg, A); return;
        default:
            if (is_arc(e->type)) { find_arcs(e->fn_arg, A); join_arc(e, A); }
    }
}

// --- expressions in u (written in the variable x) ---

static Expr* u_var(void) { return create_var("x"); }
static Expr* half(Expr* e) { return create_div(e, create_const(2)); }
static Expr* e_plus(void) { return create_exp(u_var()); }
static Expr* e_minus(void) { return create_exp(create_neg(u_var())); }
static Expr* cosh_u(void) { return half(create_add(e_plus(), e_minus())); }
static Expr* sinh_u(void) { return half(create_sub(e_plus(), e_minus())); }

// L as a function of u
static Expr* line_in_u(ExprType kind) {
    switch (kind) {
        case EXPR_ASIN: return create_sin(u_var());
        case EXPR_ACOS: return create_cos(u_var());
        case EXPR_ATAN: return create_div(create_sin(u_var()), create_cos(u_var()));
        case EXPR_ASINH: return sinh_u();
        case EXPR_ACOSH: return cosh_u();
        default: return create_div(sinh_u(), cosh_u());
    }
}

// dL/du
static Expr* line_slope_in_u(ExprType kind) {
    switch (kind) {
        case EXPR_ASIN: return create_cos(u_var());
        case EXPR_ACOS: return create_neg(create_sin(u_var()));
        case EXPR_ATAN: return create_div(create_const(1), create_pow(create_cos(u_var()), create_const(2)));
        case EXPR_ASINH: return cosh_u();
        case EXPR_ACOSH: return sinh_u();
        default: return create_div(create_const(1), create_pow(cosh_u(), create_const(2)));
    }
}

// sqrt(Q(L)) as a function of u
static Expr* root_in_u(ExprType kind) {
    switch (kind) {
        case EXPR_ASIN: return create_cos(u_var());
        case EXPR_ACOS: return create_sin(u_var());
        case EXPR_ATAN: return create_div(create_const(1), create_cos(u_var()));
        case EXPR_ASINH: return cosh_u();
        case EXPR_ACOSH: return sinh_u();
        default: return create_div(create_const(1), cosh_u());
    }
}

// Q(L) in x, canonical: 1 - L², 1 + L² or L² - 1
static Expr* quadratic(const Arc* A) {
    Expr* square = create_pow(expr_copy(A->line), create_const(2));
    Expr* q = A->kind == EXPR_ATAN || A->kind == EXPR_ASINH ? create_add(create_const(1), square)
            : A->kind == EXPR_ACOSH ? create_sub(square, create_const(1)) : create_sub(create_const(1), square);
    Expr* canonical = canonicalize(q);
    free_expr(q);
    return canonical;
}

typedef struct {
    const Arc* arc;
    const Expr* q;                                              // Q(L)
    Expr* x_in_u;                                               // (δ·L(u) - β)/(α - γ·L(u))
    Rational pulled;                                            // sqrt(pulled) taken out of the integral
} ToU;

// κ with radicand = κ·Q, κ > 0; false otherwise
static bool multiple_of_q(const Expr* radicand, ToU* T, Rational* kappa) {
    Expr* ratio = create_div(expr_copy(radicand), expr_copy(T->q));
    Expr* canonical = canonicalize(ratio);
    free_expr(ratio);
    bool ok = canonical && sqf_constant_of(canonical, kappa) && mpq_sgn(kappa->val) > 0;
    free_expr(canonical);
    return ok;
}

// where a node sits: a factor of the top-level product (above or below the line), or anywhere else
typedef enum { NESTED, ABOVE, BELOW } Place;

// κ^(p/2) = κ^q·sqrt(κ)^s (p = 2q + s, s = 0 or 1): κ^q as a constant, sqrt(κ) rational when κ is a square, pulled out
// of the integral into T->pulled (sqrt(pulled) multiplies the answer) for a top-level factor, else sqrt(κ) left in
static Expr* root_constant(const Rational* kappa, long p, Place place, ToU* T) {
    long q = p >= 0 ? p / 2 : -((-p + 1) / 2), odd = p - 2 * q;
    Rational value;
    rat_init(&value);
    rat_pow_int(&value, kappa, (int)q);
    bool square = mpz_perfect_square_p(mpq_numref(kappa->val)) && mpz_perfect_square_p(mpq_denref(kappa->val));
    Expr* constant = NULL;
    if (odd && square) {                                        // sqrt(κ) exactly
        Rational root;
        rat_init(&root);
        mpz_sqrt(mpq_numref(root.val), mpq_numref(kappa->val));
        mpz_sqrt(mpq_denref(root.val), mpq_denref(kappa->val));
        rat_mul(&value, &value, &root);
        rat_clear(&root);
    } else if (odd && place == ABOVE) rat_mul(&T->pulled, &T->pulled, kappa);
    else if (odd && place == BELOW) rat_div(&T->pulled, &T->pulled, kappa);
    else if (odd) constant = create_sqrt(create_const_rat(kappa));
    Expr* scale = create_const_rat(&value);
    rat_clear(&value);
    return constant ? create_mul(scale, constant) : scale;
}

static Expr* to_u(const Expr* e, ToU* T, Place place);

// sqrt(R) or R^(p/2) with R = κ·Q, as a constant times a power of the root in u; NULL otherwise
static Expr* root_power_in_u(const Expr* e, ToU* T, Place place) {
    const Expr* radicand = NULL;
    Rational power, kappa;
    rat_init(&power); rat_init(&kappa);
    long numerator = 1;
    if (e->type == EXPR_SQRT) radicand = e->fn_arg;
    else if (e->type == EXPR_BINOP && e->binop.op == OP_POW && sqf_constant_of(e->binop.right, &power) &&
             mpz_cmp_ui(mpq_denref(power.val), 2) == 0 && mpz_fits_slong_p(mpq_numref(power.val))) {
        radicand = e->binop.left;
        numerator = mpz_get_si(mpq_numref(power.val));
    }
    Expr* out = NULL;
    if (radicand && multiple_of_q(radicand, T, &kappa)) {
        Expr* root = root_in_u(T->arc->kind);
        out = create_mul(root_constant(&kappa, numerator, place, T), numerator == 1 ? root : create_pow(root, create_const(numerator)));
    }
    rat_clear(&power); rat_clear(&kappa);
    return out;
}

// e in u: the inverse function as u, its roots as functions of u, x as (L(u) - b)/a
static Expr* to_u(const Expr* e, ToU* T, Place place) {
    Expr* root = root_power_in_u(e, T, place);
    if (root) return root;
    if (is_arc(e->type)) return u_var();                       // the one inverse function (find_arcs)
    switch (e->type) {
        case EXPR_BINOP: {
            BinOp op = e->binop.op;
            bool factor = place != NESTED && (op == OP_MUL || op == OP_DIV);
            Place below = place == ABOVE ? BELOW : ABOVE;    // a quotient's denominator flips the side
            return create_binop_expr(op, to_u(e->binop.left, T, factor ? place : NESTED),
                                     to_u(e->binop.right, T, !factor ? NESTED : op == OP_DIV ? below : place));
        }
        case EXPR_NEG: return create_neg(to_u(e->operand, T, place));
        case EXPR_LN: return create_ln(to_u(e->ln_arg, T, NESTED));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return create_function(e->type, to_u(e->fn_arg, T, NESTED));
        default: return expr_subst_x(e, T->x_in_u);           // constants, x, polynomials, rational functions
    }
}

// a square root (or half-integer power) of a polynomial of odd degree, anywhere in e
static bool odd_root(const Expr* e) {
    Rational k;
    rat_init(&k);
    bool half = e->type == EXPR_BINOP && e->binop.op == OP_POW && sqf_constant_of(e->binop.right, &k) &&
                mpz_cmp_ui(mpq_denref(k.val), 2) == 0;
    rat_clear(&k);
    const Expr* radicand = e->type == EXPR_SQRT ? e->fn_arg : half ? e->binop.left : NULL;
    Expr* canonical = radicand ? canonicalize((Expr*)radicand) : NULL;
    bool odd = canonical && canonical->type == EXPR_POLY && polynomial_degree(canonical->poly) % 2 == 1;
    free_expr(canonical);
    if (odd) return true;
    switch (e->type) {
        case EXPR_BINOP: return odd_root(e->binop.left) || odd_root(e->binop.right);
        case EXPR_NEG: return odd_root(e->operand);
        case EXPR_LN: return odd_root(e->ln_arg);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: return odd_root(e->fn_arg);
        default: return is_inverse_function(e->type) && odd_root(e->fn_arg);
    }
}

// --- pairs of linear roots: sqrt(c1·(1 + L))·sqrt(c2·(1 - L)) = sqrt(c1·c2·Q) ---

// a top-level factor of a product, below the line or not
typedef struct {
    Expr* e;
    bool below;
} Factor;

typedef struct {
    Factor* items;
    int n, cap;
} Factors;

static void add_factor(Factors* F, Expr* e, bool below) {
    if (F->n == F->cap) { F->cap = F->cap ? 2 * F->cap : 8; F->items = realloc(F->items, (size_t)F->cap * sizeof(Factor)); }
    F->items[F->n++] = (Factor){ e, below };
}

static void flatten(const Expr* e, bool below, Factors* F) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) {
        flatten(e->binop.left, below, F);
        flatten(e->binop.right, e->binop.op == OP_DIV ? !below : below, F);
    } else add_factor(F, expr_copy(e), below);
}

// a factor R^(p/2), R a linear polynomial and p odd (negative below the line): R and p; false otherwise
static bool linear_root(const Factor* factor, Polynomial** radicand, long* p) {
    const Expr* e = factor->e;
    Rational k;
    rat_init(&k);
    const Expr* base = NULL;
    if (e->type == EXPR_SQRT) { base = e->fn_arg; *p = 1; }
    else if (e->type == EXPR_BINOP && e->binop.op == OP_POW && sqf_constant_of(e->binop.right, &k) &&
             mpz_cmp_ui(mpq_denref(k.val), 2) == 0 && mpz_fits_slong_p(mpq_numref(k.val))) {
        base = e->binop.left;
        *p = mpz_get_si(mpq_numref(k.val));
    }
    rat_clear(&k);
    Expr* canonical = base ? canonicalize((Expr*)base) : NULL;
    bool linear = canonical && canonical->type == EXPR_POLY && polynomial_degree(canonical->poly) == 1;
    if (linear) { *radicand = poly_copy(canonical->poly); if (factor->below) *p = -*p; }
    free_expr(canonical);
    return linear;
}

// R1·R2 = κ·Q with κ > 0, both positive where L = 0 (the middle of the domain, x = -β/α)
static bool pairs_to_q(const Polynomial* r1, const Polynomial* r2, const ToU* T) {
    Polynomial* product = poly_multiply(r1, r2);
    Rational kappa, middle, v1, v2;
    rat_init(&kappa); rat_init(&middle); rat_init(&v1); rat_init(&v2);
    bool ok = multiple_of_q(&(Expr){ .type = EXPR_POLY, .poly = product }, (ToU*)T, &kappa);
    if (ok) {
        rat_div(&middle, &T->arc->beta, &T->arc->alpha);
        rat_neg(&middle, &middle);
        poly_eval_rat(&v1, r1, &middle);
        poly_eval_rat(&v2, r2, &middle);
        ok = mpq_sgn(v1.val) > 0 && mpq_sgn(v2.val) > 0;
    }
    rat_clear(&kappa); rat_clear(&middle); rat_clear(&v1); rat_clear(&v2);
    free_polynomial(product);
    return ok;
}

static Expr* power_of(const Polynomial* base, long numerator, long denominator) {
    Rational k = rat_from_si(numerator, denominator);
    Expr* e = create_pow(create_poly_expr(poly_copy(base)), create_const_rat(&k));
    rat_clear(&k);
    return e;
}

// the first pair R1^(a/2)·R2^(b/2) among the factors written R1^((a - b)/2)·(R1·R2)^(b/2); false when there is none
static bool pair_once(Factors* F, const ToU* T) {
    for (int i = 0; i < F->n; i++) {
        Polynomial* r1 = NULL;
        long a = 0;
        if (!linear_root(&F->items[i], &r1, &a)) continue;
        for (int j = i + 1; j < F->n; j++) {
            Polynomial* r2 = NULL;
            long b = 0;
            if (!linear_root(&F->items[j], &r2, &b)) continue;
            bool pair = pairs_to_q(r1, r2, T);
            if (pair) {
                Polynomial* product = poly_multiply(r1, r2);
                free_expr(F->items[i].e); free_expr(F->items[j].e);
                F->items[i] = (Factor){ power_of(r1, (a - b) / 2, 1), false };     // a - b is even
                F->items[j] = (Factor){ power_of(product, b, 2), false };
                free_polynomial(product);
            }
            free_polynomial(r2);
            if (pair) { free_polynomial(r1); return true; }
        }
        free_polynomial(r1);
    }
    return false;
}

// f with its pairs of linear roots joined into roots of κ·Q (exact where both radicands are positive); NULL when none
static Expr* paired_roots(const Expr* f, const ToU* T) {
    if (T->arc->kind == EXPR_ATAN || T->arc->kind == EXPR_ASINH || !rat_is_zero(&T->arc->gamma)) return NULL;  // Q irreducible, or L Möbius
    Factors F = { NULL, 0, 0 };
    flatten(f, false, &F);
    bool any = false;
    while (pair_once(&F, T)) any = true;
    Expr *top = NULL, *bottom = NULL;
    for (int i = 0; i < F.n; i++) {
        Expr** side = F.items[i].below ? &bottom : &top;
        *side = *side ? create_mul(*side, F.items[i].e) : F.items[i].e;
    }
    free(F.items);
    Expr* out = top ? top : create_const(1);
    if (bottom) out = create_div(out, bottom);
    if (!any) { free_expr(out); return NULL; }
    return out;
}

// ∫ g du by the integrator its functions call for
static RischResult integrate_in_u(const Expr* g) {
    if (expr_has_sqrt(g)) return integrate_sqrt(g);
    if (expr_has_exp(g) || expr_has_ln(g) || expr_has_trig(g)) return integrate_exp(g);
    Expr* F = integrate((Expr*)g, "x");
    return F ? (RischResult){ RISCH_OK, F, NULL } : (RischResult){ RISCH_UNSUPPORTED, NULL, integrate_error() };
}

// --- back in x ---

typedef struct {
    const Arc* arc;
    Expr* arc_expr;                                             // u = asin(L), ...
    Expr* root;                                                 // r = sqrt(Q(L))
} ToX;

static Expr* line_expr(const Arc* A) { return expr_copy(A->line); }

// L for printing: num / den rather than the canonical (num) / (den)
static Expr* line_display(const Arc* A) {
    if (A->line->type != EXPR_RATIONAL_FN) return line_expr(A);
    return create_div(create_poly_expr(poly_copy(A->line->ratfn.num)), create_poly_expr(poly_copy(A->line->ratfn.den)));
}

// sin u (sine) or cos u in x
static Expr* trig_in_x(const ToX* X, bool sine) {
    switch (X->arc->kind) {
        case EXPR_ASIN: return sine ? line_expr(X->arc) : expr_copy(X->root);
        case EXPR_ACOS: return sine ? expr_copy(X->root) : line_expr(X->arc);
        default: return create_div(sine ? line_expr(X->arc) : create_const(1), expr_copy(X->root));   // atan
    }
}

// e^u in x
static Expr* exp_in_x(const ToX* X) {
    if (X->arc->kind == EXPR_ATANH) return create_div(create_add(create_const(1), line_expr(X->arc)), expr_copy(X->root));   // (1 + L)/r
    return create_add(line_expr(X->arc), expr_copy(X->root));
}

// the integer k with argument = k·u, false otherwise
static bool integer_multiple(const Expr* argument, long* k) {
    Expr* canonical = canonicalize((Expr*)argument);
    Rational c0, c1;
    rat_init(&c0); rat_init(&c1);
    bool ok = canonical && canonical->type == EXPR_POLY && polynomial_degree(canonical->poly) == 1;
    if (ok) {
        poly_coeff(&c0, canonical->poly, 0);
        poly_coeff(&c1, canonical->poly, 1);
        ok = rat_is_zero(&c0) && mpz_cmp_ui(mpq_denref(c1.val), 1) == 0 && mpz_cmpabs_ui(mpq_numref(c1.val), MAX_MULTIPLE) <= 0;
        if (ok) *k = mpz_get_si(mpq_numref(c1.val));
    }
    rat_clear(&c0); rat_clear(&c1);
    free_expr(canonical);
    return ok;
}

// cos(k·u) (sine false) or sin(k·u) from (cos u + i·sin u)^k: Σ C(k, j)·cos^(k-j)·(i·sin)^j over even or odd j
static Expr* de_moivre(const ToX* X, long k, bool sine) {
    long n = labs(k);
    Expr* sum = NULL;
    mpz_t binomial;
    mpz_init(binomial);
    for (long j = sine ? 1 : 0; j <= n; j += 2) {
        mpz_bin_uiui(binomial, (unsigned long)n, (unsigned long)j);
        if ((j / 2) % 2) mpz_neg(binomial, binomial);           // i^j: ±1 for even j, ±i for odd (i taken out)
        Rational coefficient;
        rat_init(&coefficient);
        mpq_set_z(coefficient.val, binomial);
        Expr* term = create_mul(create_const_rat(&coefficient),
                                create_mul(create_pow(trig_in_x(X, false), create_const(n - j)), create_pow(trig_in_x(X, true), create_const(j))));
        rat_clear(&coefficient);
        sum = sum ? create_add(sum, term) : term;
    }
    mpz_clear(binomial);
    if (!sum) sum = create_const(0);
    return sine && k < 0 ? create_neg(sum) : sum;
}

// e with no function but square roots (an element of Q(x)(r))
static bool algebraic(const Expr* e) {
    return !expr_has_exp(e) && !expr_has_ln(e) && !expr_has_trig(e) && !expr_has_atan(e) && !expr_has_inverse(e) &&
           !expr_has_rootsum(e);
}

// the algebraic expression e in its simplest form (a + b·r, or a canonical rational function), or e itself
static Expr* tidy(Expr* e) {
    const char* why = NULL;
    Expr* simple = expr_has_sqrt(e) ? simplify_sqrt(e, &why) : canonicalize(e);
    if (!simple) return e;
    free_expr(e);
    return simple;
}

static Expr* to_x(const Expr* F, const void* ctx);

// tidy(e) when its text is no longer than e's (with several roots a + b·r can be longer than the quotient it came from)
static Expr* tidy_if_shorter(Expr* e) {
    Expr* copy = expr_copy(e);
    Expr* simple = tidy(copy);
    char *before = expr_to_string(e), *after = expr_to_string(simple);
    bool shorter = strlen(after) <= strlen(before);
    free(before); free(after);
    if (shorter) { free_expr(e); return simple; }
    free_expr(simple);
    return e;
}

// sin(k·u), cos(k·u) and e^(k·u) as algebraic functions of L; NULL when not of that form
static Expr* function_in_x(const Expr* F, const ToX* X) {
    long k = 0;
    if (!integer_multiple(F->fn_arg, &k)) return NULL;
    bool trig = (F->type == EXPR_SIN || F->type == EXPR_COS) && !hyperbolic(X->arc->kind);
    if (trig) return tidy(de_moivre(X, k, F->type == EXPR_SIN));
    if (F->type == EXPR_EXP && hyperbolic(X->arc->kind)) return tidy(create_pow(exp_in_x(X), create_const(k)));
    return NULL;
}

// tan(u/2) = sin u/(1 + cos u); NULL unless F is sin(u/2)/cos(u/2) for a trig function
static Expr* half_tangent(const Expr* F, const ToX* X) {
    if (hyperbolic(X->arc->kind) || F->binop.op != OP_DIV) return NULL;
    const Expr *top = F->binop.left, *bottom = F->binop.right;
    if (top->type != EXPR_SIN || bottom->type != EXPR_COS) return NULL;
    Expr *a = canonicalize(top->fn_arg), *b = canonicalize(bottom->fn_arg);
    Rational c0, c1;
    rat_init(&c0); rat_init(&c1);
    bool halfway = a && b && a->type == EXPR_POLY && b->type == EXPR_POLY && polynomial_degree(a->poly) == 1;
    if (halfway) {
        Polynomial* difference = poly_subtract(a->poly, b->poly);
        poly_coeff(&c0, a->poly, 0);
        poly_coeff(&c1, a->poly, 1);
        Rational one_half = rat_from_si(1, 2);
        halfway = poly_is_zero(difference) && rat_is_zero(&c0) && rat_eq(&c1, &one_half);
        rat_clear(&one_half);
        free_polynomial(difference);
    }
    rat_clear(&c0); rat_clear(&c1);
    free_expr(a); free_expr(b);
    if (!halfway) return NULL;
    return tidy(create_div(trig_in_x(X, true), create_add(create_const(1), trig_in_x(X, false))));
}

static Expr* to_x(const Expr* F, const void* ctx) {
    const ToX* X = ctx;
    Expr* special = NULL;
    switch (F->type) {
        case EXPR_SIN: case EXPR_COS: case EXPR_EXP:
            if ((special = function_in_x(F, X))) return special;
            return create_function(F->type, to_x(F->fn_arg, X));
        case EXPR_BINOP:
            if ((special = half_tangent(F, X))) return special;
            return create_binop_expr(F->binop.op, to_x(F->binop.left, X), to_x(F->binop.right, X));
        case EXPR_NEG: return create_neg(to_x(F->operand, X));
        case EXPR_LN: { Expr* argument = to_x(F->ln_arg, X); return create_ln(algebraic(argument) ? tidy(argument) : argument); }
        case EXPR_ATAN: case EXPR_SQRT: {                                   // tan u = (L/r)/(1/r) simplified to L
            Expr* argument = to_x(F->fn_arg, X);
            return create_function(F->type, algebraic(argument) ? tidy_if_shorter(argument) : argument);
        }
        case EXPR_ROOTSUM: return rootsum_map_terms(F, to_x, X);
        default: return expr_subst_x(F, X->arc_expr);          // polynomials in u: u = asin(L), ...
    }
}

// --- the answer as Σ A_k·u^k ---

// c·u^power, c an expression in x (algebraic or not)
typedef struct {
    int power;
    Expr* coefficient;
} ArcTerm;

typedef struct {
    ArcTerm* terms;
    int n, cap;
} ArcSum;

static void push(ArcSum* S, int power, Expr* coefficient) {
    if (S->n == S->cap) { S->cap = S->cap ? 2 * S->cap : 8; S->terms = realloc(S->terms, (size_t)S->cap * sizeof(ArcTerm)); }
    S->terms[S->n++] = (ArcTerm){ power, coefficient };
}

static void sum_free(ArcSum* S) {
    for (int i = 0; i < S->n; i++) free_expr(S->terms[i].coefficient);
    free(S->terms);
}

static ArcSum expand(const Expr* e, const Expr* arc);

// every term of S scaled: coefficient·factor (over: divided by it)
static void scale_terms(ArcSum* S, const Expr* factor, bool over) {
    for (int i = 0; i < S->n; i++)
        S->terms[i].coefficient = over ? create_div(S->terms[i].coefficient, expr_copy(factor))
                                       : create_mul(S->terms[i].coefficient, expr_copy(factor));
}

static ArcSum product(const ArcSum* A, const ArcSum* B) {
    ArcSum P = { NULL, 0, 0 };
    for (int i = 0; i < A->n; i++)
        for (int j = 0; j < B->n; j++)
            push(&P, A->terms[i].power + B->terms[j].power, create_mul(expr_copy(A->terms[i].coefficient), expr_copy(B->terms[j].coefficient)));
    return P;
}

// the small integer n of a constant exponent, false otherwise
static bool small_power(const Expr* e, long* n) {
    Rational k;
    rat_init(&k);
    bool ok = sqf_constant_of(e, &k) && mpz_cmp_ui(mpq_denref(k.val), 1) == 0 && mpz_cmp_ui(mpq_numref(k.val), 8) <= 0 &&
              mpq_sgn(k.val) >= 0;
    if (ok) *n = mpz_get_si(mpq_numref(k.val));
    rat_clear(&k);
    return ok;
}

static ArcSum expand_binop(const Expr* e, const Expr* arc) {
    long n = 0;
    BinOp op = e->binop.op;
    if (op == OP_POW && is_u(e->binop.left, arc) && small_power(e->binop.right, &n)) {   // u^n
        ArcSum S = { NULL, 0, 0 };
        push(&S, (int)n, create_const(1));
        return S;
    }
    if (op == OP_ADD || op == OP_SUB) {
        ArcSum L = expand(e->binop.left, arc), R = expand(e->binop.right, arc);
        for (int i = 0; i < R.n; i++) push(&L, R.terms[i].power, op == OP_SUB ? create_neg(R.terms[i].coefficient) : R.terms[i].coefficient);
        free(R.terms);
        return L;
    }
    if (op == OP_MUL) {
        ArcSum L = expand(e->binop.left, arc), R = expand(e->binop.right, arc), P = product(&L, &R);
        sum_free(&L); sum_free(&R);
        return P;
    }
    if (op == OP_DIV && !has_u(e->binop.right, arc)) {
        ArcSum L = expand(e->binop.left, arc);
        scale_terms(&L, e->binop.right, true);
        return L;
    }
    ArcSum S = { NULL, 0, 0 };
    push(&S, 0, expr_copy(e));                                  // opaque
    return S;
}

static ArcSum expand(const Expr* e, const Expr* arc) {
    if (e->type == EXPR_BINOP) return expand_binop(e, arc);
    ArcSum S = { NULL, 0, 0 };
    if (e->type == EXPR_NEG) {
        S = expand(e->operand, arc);
        for (int i = 0; i < S.n; i++) S.terms[i].coefficient = create_neg(S.terms[i].coefficient);
        return S;
    }
    if (is_u(e, arc)) push(&S, 1, create_const(1));
    else push(&S, 0, expr_copy(e));
    return S;
}

// A·u^power, A = 1 and A = -1 written without the factor
static Expr* arc_term(Expr* coefficient, int power, const Expr* arc) {
    if (power == 0) return coefficient;
    Expr* u = power == 1 ? expr_copy(arc) : create_pow(expr_copy(arc), create_const(power));
    Rational k;
    rat_init(&k);
    bool constant = sqf_constant_of(coefficient, &k), unit = constant && rat_is_one(&k);
    rat_neg(&k, &k);
    bool negative = constant && rat_is_one(&k);
    rat_clear(&k);
    if (unit || negative) { free_expr(coefficient); return negative ? create_neg(u) : u; }
    return create_mul(coefficient, u);
}

// the rational function R with ln|arg| = weight·ln|R| (weight 1, or 1/2 for arg = B·r with B²·Q rational); NULL otherwise
static Expr* log_rational(const Expr* arg, long* weight_den) {
    Expr* R = canonicalize((Expr*)arg);
    *weight_den = 1;
    if (R) return R;
    Expr* square = create_mul(expr_copy(arg), expr_copy(arg));
    const char* why = NULL;
    Expr* simple = simplify_sqrt(square, &why);
    free_expr(square);
    R = simple ? canonicalize(simple) : NULL;
    free_expr(simple);
    *weight_den = 2;
    return R;
}

// Σ c·e·ln|p| over the irreducible factors p^e of a nonconstant poly, added to *out
static void add_log(Expr** out, const Polynomial* poly, const Rational* c) {
    if (polynomial_degree(poly) <= 0) return;
    Factorization* F = factorize(poly);
    for (int i = 0; i < F->count; i++) {
        Rational k = rat_from_int(F->multiplicities[i]);
        rat_mul(&k, &k, c);
        Expr* log = create_ln(create_poly_expr(poly_copy(F->factors[i])));
        *out = expr_append_sum(*out, rat_is_one(&k) ? log : create_mul(create_const_rat(&k), log));
        rat_clear(&k);
    }
    free_factorization(F);
}

// c·ln|arg| (an additive term, c constant) as Σ ±w·ln|P| over the primitive parts of R = N/D, constants dropped;
// NULL when the argument is not of that form
static Expr* split_log(const Expr* term) {
    Rational c;
    rat_init(&c);
    const Expr* log = term;
    bool negative = false;
    if (log->type == EXPR_NEG) { negative = true; log = log->operand; }
    bool scaled = log->type == EXPR_BINOP && log->binop.op == OP_MUL && sqf_constant_of(log->binop.left, &c);
    if (scaled) log = log->binop.right;
    if (!scaled) mpq_set_ui(c.val, 1, 1);
    if (negative) rat_neg(&c, &c);
    Expr* out = NULL;
    long weight_den = 1;
    Expr* R = log->type == EXPR_LN && algebraic(log->ln_arg) ? log_rational(log->ln_arg, &weight_den) : NULL;
    if (R) {
        Rational weight = rat_from_si(1, weight_den);
        rat_mul(&c, &c, &weight);                               // c·w for the numerator, -c·w for the denominator
        if (R->type == EXPR_POLY) add_log(&out, R->poly, &c);
        else {
            add_log(&out, R->ratfn.num, &c);
            rat_neg(&c, &c);
            add_log(&out, R->ratfn.den, &c);
        }
        if (!out) out = create_const(0);
        rat_clear(&weight);
    }
    free_expr(R);
    rat_clear(&c);
    return out;
}

// sqrt(S)·F, S = n/d written sqrt(n·d)/d (takes F)
static Expr* times_pulled(Expr* F, const Rational* S) {
    if (rat_is_one(S)) return F;
    Rational root, inverse;
    rat_init(&root); rat_init(&inverse);
    mpz_mul(mpq_numref(root.val), mpq_numref(S->val), mpq_denref(S->val));
    mpq_set_z(inverse.val, mpq_denref(S->val));
    mpq_inv(inverse.val, inverse.val);                          // 1/d
    Expr* constant = create_mul(create_const_rat(&inverse), create_sqrt(create_const_rat(&root)));
    rat_clear(&root); rat_clear(&inverse);
    return create_mul(constant, F);
}

// F as Σ A_k·u^k with each algebraic A_k simplified, the other terms after them
static Expr* collected(const Expr* F, const Expr* arc, const Rational* pulled) {
    ArcSum S = expand(F, arc);
    int top = 0;
    for (int i = 0; i < S.n; i++) if (S.terms[i].power > top) top = S.terms[i].power;
    Expr* out = NULL;
    for (int k = top; k >= 0; k--) {
        Expr* bucket = NULL;
        for (int i = 0; i < S.n; i++) {
            if (S.terms[i].power != k || !algebraic(S.terms[i].coefficient)) continue;
            bucket = bucket ? create_add(bucket, S.terms[i].coefficient) : S.terms[i].coefficient;
            S.terms[i].coefficient = NULL;
        }
        if (bucket) bucket = tidy(times_pulled(bucket, pulled));         // sqrt(S) merged into each A_k
        if (bucket && !is_zero_expr(bucket)) out = expr_append_sum(out, arc_term(bucket, k, arc));
        else free_expr(bucket);
    }
    for (int i = 0; i < S.n; i++) {
        if (!S.terms[i].coefficient) continue;
        Expr* logs = S.terms[i].power == 0 ? split_log(S.terms[i].coefficient) : NULL;     // ln|1/(x^2 + 1)| -> -ln|x^2 + 1|
        if (logs && rat_is_one(pulled)) { free_expr(S.terms[i].coefficient); out = expr_append_sum(out, logs); }
        else {
            free_expr(logs);
            out = expr_append_sum(out, times_pulled(arc_term(S.terms[i].coefficient, S.terms[i].power, arc), pulled));
        }
        S.terms[i].coefficient = NULL;
    }
    sum_free(&S);
    return out ? out : create_const(0);
}

// αδ - βγ
static void determinant(const Arc* A, Rational* d) {
    Rational t;
    rat_init(&t);
    rat_mul(d, &A->alpha, &A->delta);
    rat_mul(&t, &A->beta, &A->gamma);
    rat_sub(d, d, &t);
    rat_clear(&t);
}

// L'(x) = (αδ - βγ)/(γ·x + δ)²
static Expr* line_slope(const Arc* A) {
    Rational d;
    rat_init(&d);
    determinant(A, &d);
    Polynomial* den = create_polynomial();
    add_term(den, &A->gamma, 1); add_term(den, &A->delta, 0);
    Expr* slope = create_div(create_const_rat(&d), create_pow(create_poly_expr(den), create_const(2)));
    rat_clear(&d);
    return slope;
}

// du/dx: L'/r (asin, asinh, acosh), -L'/r (acos), L'/Q (atan, atanh)
static Expr* arc_slope(const ToX* X, const Expr* q) {
    Expr* a = line_slope(X->arc);
    if (X->arc->kind == EXPR_ATAN || X->arc->kind == EXPR_ATANH) return create_div(a, expr_copy(q));
    Expr* slope = create_div(a, expr_copy(X->root));
    return X->arc->kind == EXPR_ACOS ? create_neg(slope) : slope;
}

// F(u) in x, collected by powers of u
static Expr* back_in_x(const Expr* F, const ToX* X, const Rational* pulled) {
    Expr* raw = to_x(F, X);
    Expr* out = collected(raw, X->arc_expr, pulled);
    free_expr(raw);
    return out;
}

// --- checking ---

#define CHECK_CAP 1e15                                         // large values near a pole still count (atanh(5x)/x^5)
// gross errors only (a wrong branch or sign is off by O(1)); a finer tolerance trips on expanded (x + 5/7)^4 near its root
#define CHECK_TOLERANCE 1e-4

static const double PROBES[] = { -13.7, -5.3, -2.9, -1.63, -0.77, -0.31, -0.11, 0.13, 0.27, 0.42, 0.87, 1.37, 2.71, 6.1, 17.3 };
#define PROBE_COUNT (int)(sizeof PROBES / sizeof PROBES[0])

// points spread over the function's real domain; how many (at most 16). For atan and asinh that is every x (but the pole
// of a Möbius L): moderate fixed x, and x for moderate t = L (|t| <= 3.6; further out a Möbius L puts x next to its pole,
// where the answer's rational parts cancel in doubles), which also reaches a narrow interval where the rest is real.
// Otherwise x = (δ·t - β)/(α - γ·t) for t inside [-1, 1] or above 1.
static int domain_points(const Arc* A, double* out) {
    static const double INSIDE[] = { -0.97, -0.9, -0.75, -0.55, -0.3, -0.12, 0.09, 0.33, 0.58, 0.81, 0.95 },
                        ABOVE[] = { 1.05, 1.2, 1.5, 2.1, 3.3, 5.7, 9.1 },
                        MODERATE[] = { -3.1, -1.4, -0.7, -0.2, 0.4, 1.1, 1.9, 3.6 },
                        ANY_X[] = { -2.9, -1.63, -0.77, -0.31, 0.42, 0.87, 1.37, 2.71 };
    bool unbounded = A->kind == EXPR_ATAN || A->kind == EXPR_ASINH;
    const double* t = A->kind == EXPR_ACOSH ? ABOVE : unbounded ? MODERATE : INSIDE;
    int n = A->kind == EXPR_ACOSH ? 7 : unbounded ? 8 : 11;
    double al = rat_to_double(&A->alpha), be = rat_to_double(&A->beta), ga = rat_to_double(&A->gamma), de = rat_to_double(&A->delta);
    for (int i = 0; i < n; i++) out[i] = (de * t[i] - be) / (al - ga * t[i]);
    if (unbounded) for (int i = 0; i < 8; i++) out[n++] = ANY_X[i];
    return n;
}

// L(x0) outside the function's real domain: |L| > 1 (asin, acos), |L| >= 1 (atanh), L < 1 (acosh); never for atan, asinh
static bool off_branch(const Arc* A, double x0) {
    double den = rat_to_double(&A->gamma) * x0 + rat_to_double(&A->delta);
    if (den == 0) return false;
    double L = (rat_to_double(&A->alpha) * x0 + rat_to_double(&A->beta)) / den;
    switch (A->kind) {
        case EXPR_ASIN: case EXPR_ACOS: return fabs(L) > 1;
        case EXPR_ATANH: return fabs(L) >= 1;
        case EXPR_ACOSH: return L < 1;
        default: return false;
    }
}

// the probe points off the function's real domain where f is still real; how many
static int off_branch_points(const Expr* f, const Arc* A, double* out) {
    int n = 0;
    for (int i = 0; i < PROBE_COUNT; i++)
        if (off_branch(A, PROBES[i]) && sqrt_real_at(f, PROBES[i])) out[n++] = PROBES[i];
    return n;
}

// inside the real domain: at least two of the spread points agree and none disagrees (the far fixed points are left out:
// there a log of A + B·r can cancel to noise in doubles while the answer is right)
static bool holds_inside(const Expr* answer, const Expr* f, const Arc* A) {
    double spread[16];
    int n = domain_points(A, spread);
    return sqrt_agree_only(answer, f, &(PointSet){ spread, n, false, CHECK_CAP, CHECK_TOLERANCE, 0 }) >= 2;
}

// where f is real only through the branch cuts (x·acosh(x)² for |x| < 1, exp(3·atanh(L))·sqrt(...) for |L| > 1) its
// values depend on which side of a cut a real argument is taken. The answer must hold under the standard convention
// (Mathematica, SymPy, mpmath; counter-clockwise continuity): asin, acos and atanh of a real t > 1 from below, of t < -1
// from above, roots and acosh from above. C's signed zero (+0·i: t > 1 from above too) mixes sides, so that in
// x^4·acos(2x)², acos(2) and sqrt(-3) flip sign apart and a right answer fails there.
static bool holds_off_branch(const Expr* answer, const Expr* f, const Arc* A) {
    double points[PROBE_COUNT];
    int n = off_branch_points(f, A, points);
    return n == 0 || sqrt_agree_only(answer, f, &(PointSet){ points, n, true, CHECK_CAP, CHECK_TOLERANCE, 0 }) >= 1;
}

static RischResult checked(Expr* answer, const Expr* f, const Arc* A) {
    bool inside = holds_inside(answer, f, A), everywhere = inside && holds_off_branch(answer, f, A);
    bool rootsum = expr_has_rootsum(answer);
    if (everywhere) return (RischResult){ RISCH_OK, answer, NULL };
    free_expr(answer);
    if (inside) return (RischResult){ RISCH_UNSUPPORTED, NULL, "the integral found holds on the inverse function's real domain, but the integrand is also real through its branch cuts, where it was not confirmed" };
    if (rootsum) return (RischResult){ RISCH_UNSUPPORTED, NULL, "the integral through the inverse function has a RootSum, which the numeric check cannot evaluate" };
    return (RischResult){ RISCH_UNSUPPORTED, NULL, "internal check failed: the integral through the inverse function does not differentiate back" };
}

// --- the substitution ---

// x(u) = (δ·L(u) - β)/(α - γ·L(u)) and x'(u) = (αδ - βγ)·L'(u)/(α - γ·L(u))²
static Expr* x_of_u(const Arc* A) {
    Expr* top = create_sub(create_mul(create_const_rat(&A->delta), line_in_u(A->kind)), create_const_rat(&A->beta));
    return create_div(top, create_sub(create_const_rat(&A->alpha), create_mul(create_const_rat(&A->gamma), line_in_u(A->kind))));
}

static Expr* x_slope_in_u(const Arc* A) {
    Rational d;
    rat_init(&d);
    determinant(A, &d);
    Expr* bottom = create_sub(create_const_rat(&A->alpha), create_mul(create_const_rat(&A->gamma), line_in_u(A->kind)));
    Expr* slope = create_div(create_mul(create_const_rat(&d), line_slope_in_u(A->kind)), create_pow(bottom, create_const(2)));
    rat_clear(&d);
    return slope;
}

static RischResult through_arc(const Expr* f, const Arc* A) {
    Expr* q = quadratic(A);
    if (!q) return (RischResult){ RISCH_UNSUPPORTED, NULL, "internal error: Q(L) is not a rational function" };
    Expr* x_in_u = x_of_u(A);
    ToU T = { A, q, x_in_u, rat_one_val() };
    Expr* paired = paired_roots(f, &T);                                           // (1 + 5x)^(5/2)·(1 - 5x)^(1/2) with asin(5x)
    Expr* g = create_mul(to_u(paired ? paired : f, &T, ABOVE), x_slope_in_u(A));  // f(x(u))·x'(u)
    free_expr(paired);
    // asinh or acosh of a Möbius L (γ ≠ 0) with a root of an odd-degree polynomial: in w = e^u that root is of a cubic or
    // worse over a power of w, which the square-root path can take minutes to give up on (sqrt(7 + 11x)·asinh(1/(5x)))
    bool slow = (A->kind == EXPR_ASINH || A->kind == EXPR_ACOSH) && !rat_is_zero(&A->gamma) && odd_root(f);
    RischResult in_u = slow ? (RischResult){ RISCH_UNSUPPORTED, NULL, "a root of an odd-degree polynomial with asinh or acosh of a quotient is not supported yet" }
                                        : integrate_in_u(g);
    ToX X = { A, create_function(A->kind, line_display(A)), create_sqrt(expr_copy(q)) };
    RischResult r = in_u;
    if (in_u.status == RISCH_OK) r = checked(back_in_x(in_u.result, &X, &T.pulled), f, A);
    else if (in_u.status == RISCH_NONELEMENTARY) {
        Expr* part = create_mul(to_x(in_u.result, &X), arc_slope(&X, q));
        r.result = collected(part, X.arc_expr, &T.pulled);
        free_expr(part);
    }
    if (in_u.result) free_expr(in_u.result);
    free_expr(g); free_expr(x_in_u); free_expr(X.arc_expr); free_expr(X.root); free_expr(q);
    rat_clear(&T.pulled);
    return r;
}

// B·arc(g) by parts (sqrtparts.c) when the substitution does not apply or refuses: its answer or proof replaces the
// refusal; otherwise the refusal stands (or, for atan alone, the other paths still get it)
static void by_parts(const Expr* f, RischResult* out, bool* applies) {
    RischResult parts = integrate_arc_parts(f);
    if (parts.status == RISCH_UNSUPPORTED) return;
    *out = parts;
    *applies = true;
}

enum { LARGE_ANSWER = 60 };                       // leaves past which by parts is tried too

// whether an answer is large enough that by parts may be shorter (u's nested roots of e^u: thousands of leaves)
static bool large_answer(const Expr* F) { return answer_leaves(answer_cost(F)) > LARGE_ANSWER; }

// out's answer replaced by the answer by parts when that is shorter
static void shorter_by_parts(const Expr* f, RischResult* out) {
    RischResult parts = integrate_arc_parts(f);
    bool shorter = parts.status == RISCH_OK && answer_cost(parts.result) < answer_cost(out->result);
    if (shorter) { free_expr(out->result); *out = parts; }
    else if (parts.result) free_expr(parts.result);
}

bool integrate_inverse_substituted(const Expr* f, RischResult* out) {
    bool atan_only = !expr_has_inverse(f);
    Arc A = { .found = false, .unsupported = NULL, .line = NULL };
    rat_init(&A.alpha); rat_init(&A.beta); rat_init(&A.gamma); rat_init(&A.delta);
    find_arcs(f, &A);
    bool applies = A.found && (!A.unsupported || !atan_only);
    if (applies) *out = A.unsupported ? (RischResult){ RISCH_UNSUPPORTED, NULL, A.unsupported } : through_arc(f, &A);
    if (A.found && (!applies || out->status == RISCH_UNSUPPORTED)) by_parts(f, out, &applies);   // atan(x^2)·x: by parts
    else if (applies && out->status == RISCH_OK && large_answer(out->result)) shorter_by_parts(f, out);
    if (applies && atan_only && out->status == RISCH_UNSUPPORTED) applies = false;   // atan: the other paths may still take it
    free_expr(A.line);
    rat_clear(&A.alpha); rat_clear(&A.beta); rat_clear(&A.gamma); rat_clear(&A.delta);
    return applies;
}
