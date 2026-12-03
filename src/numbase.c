// Powers b^v of positive rational numbers b ≠ 1 with a nonconstant polynomial exponent v (13^(2 + 3x^2), x·2^x).
// Every base must be a rational power of one β > 1 (4 = 2^2, 1/8 = 2^-3, β not a perfect power); then b^v = β^(e·v)
// and the integrand is a Laurent polynomial in θ = β^w, w the generator of the exponents, just as for θ = exp(w)
// (exp_form reads b^v as exp(e·v)), except that θ' = L·w'·θ with L = ln β, a transcendental constant.
// Over Q(L)(x) Liouville's theorem gives ∫ Σ a_k·θ^k = ∫ a_0 + Σ_{k≠0} y_k·θ^k with y' + k·L·w'·y = a_k (a_k ∈ Q(x)).
// The solution is unique and, by the triangular solve of risch.c (y = q/h, deg q <= N, each step from the top
// dividing by L once), a polynomial in 1/L of degree at most N + 1. So y = Σ_{j=1}^{J} y_j·L^(-j) with
//   k·w'·y_1 = a_k,  y_{j+1} = -y_j'/(k·w'),
// which solves the equation exactly when y_J is constant: J <= N + 1 or there is no solution (a proof). A simple
// pole of a_k, or N < 0, has none either. In these comments β is the base, L = ln β, θ = β^w.
#include "numbase.h"
#include "expfield.h"
#include "modgcd.h"
#include "kpoly.h"
#include "algsqrt.h"
#include <stdlib.h>

#define NUMBASE_MAX_TERMS 256                                   // a guard on N + 1

static const char NONPOLYNOMIAL_EXPONENT[] = "powers of numbers need a polynomial exponent, or one in 1/(x - c) (such as 2^x or 2^(1/x), not 2^(x + 1/x))";

static const char NUMBASE_PROOF[] = "has no elementary antiderivative (Risch: y' + k·ln(b)·v'·y = a has no solution over Q(ln b)(x))";

// --- recognising b^v ---

// the constant value of e (a rational), false otherwise
static bool constant_value(const Expr* e, Rational* value) {
    Expr* canonical = canonicalize((Expr*)e);
    bool constant = canonical && canonical->type == EXPR_POLY && polynomial_degree(canonical->poly) <= 0;
    if (constant) poly_coeff(value, canonical->poly, 0);
    free_expr(canonical);
    return constant;
}

// e = base^exponent with a constant base and an exponent depending on x
bool numeric_power(const Expr* e) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW) return false;
    Rational value;
    rat_init(&value);
    bool constant_base = constant_value(e->binop.left, &value);
    bool constant_exponent = constant_value(e->binop.right, &value);
    rat_clear(&value);
    return constant_base && !constant_exponent;
}

bool expr_has_numeric_power(const Expr* e) {
    switch (e->type) {
        case EXPR_BINOP: return numeric_power(e) || expr_has_numeric_power(e->binop.left) || expr_has_numeric_power(e->binop.right);
        case EXPR_NEG: return expr_has_numeric_power(e->operand);
        case EXPR_LN: return expr_has_numeric_power(e->ln_arg);
        case EXPR_ATAN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_SQRT: return expr_has_numeric_power(e->fn_arg);
        default: return false;
    }
}

// --- one base β ---

// b = root^power with root > 1 not a perfect power, power a nonzero integer; false for b <= 0 or b = 1
static bool minimal_root(const Rational* b, Rational* root, long* power) {
    Rational one = rat_one_val();
    bool usable = mpq_sgn(b->val) > 0 && !rat_is_one(b);
    if (usable) {
        mpz_t r;
        mpz_init(r);
        unsigned long e = 0;                                    // the largest e with num and den both e-th powers
        for (e = mpz_sizeinbase(mpq_numref(b->val), 2) + mpz_sizeinbase(mpq_denref(b->val), 2); e >= 1; e--) {
            if (mpz_root(r, mpq_numref(b->val), e) && mpz_root(r, mpq_denref(b->val), e)) break;
        }
        mpz_root(mpq_numref(root->val), mpq_numref(b->val), e);
        mpz_root(mpq_denref(root->val), mpq_denref(b->val), e);
        mpq_canonicalize(root->val);
        *power = (long)e;
        if (rat_cmp(root, &one) < 0) { mpq_inv(root->val, root->val); *power = -*power; }
        mpz_clear(r);
    }
    rat_clear(&one);
    return usable;
}

typedef struct {
    Rational base;                                              // β
    bool found;
    const char* unsupported;
} Base;

static void note(Base* B, const char* why) { if (!B->unsupported) B->unsupported = why; }

// a power b^v joined to *B: b a rational power of the β met so far
static void join_base(const Expr* e, Base* B) {
    Rational b, root;
    rat_init(&b); rat_init(&root);
    long power = 0;
    constant_value(e->binop.left, &b);
    Expr* exponent = canonicalize(e->binop.right);
    if (!exponent || exponent->type != EXPR_POLY) note(B, NONPOLYNOMIAL_EXPONENT);
    else if (!minimal_root(&b, &root, &power)) note(B, "powers of numbers need a positive base other than 1");
    else if (B->found && !rat_eq(&root, &B->base)) note(B, "powers of independent numbers (such as 2^x·3^x) are not supported yet");
    else if (!B->found) { rat_set(&B->base, &root); B->found = true; }
    free_expr(exponent);
    rat_clear(&b); rat_clear(&root);
}

static void collect_bases(const Expr* e, Base* B) {
    switch (e->type) {
        case EXPR_BINOP:
            if (numeric_power(e)) { join_base(e, B); return; }
            collect_bases(e->binop.left, B); collect_bases(e->binop.right, B);
            return;
        case EXPR_NEG: collect_bases(e->operand, B); return;
        case EXPR_POLY: case EXPR_RATIONAL_FN: case EXPR_CONST: case EXPR_VAR: return;
        default: note(B, "powers of numbers together with exp, ln, sin, cos or roots are not supported yet");
    }
}

// e with each b^v (b = β^power) written exp(power·v): θ = β^w read as exp(w)
static Expr* as_exp(const Expr* e) {
    if (e->type == EXPR_NEG) return create_neg(as_exp(e->operand));
    if (e->type != EXPR_BINOP) return expr_copy(e);
    if (!numeric_power(e)) {
        Expr *left = as_exp(e->binop.left), *right = as_exp(e->binop.right);
        switch (e->binop.op) {
            case OP_ADD: return create_add(left, right);
            case OP_SUB: return create_sub(left, right);
            case OP_MUL: return create_mul(left, right);
            case OP_DIV: return create_div(left, right);
            default: return create_pow(left, right);
        }
    }
    Rational b, root;
    rat_init(&b); rat_init(&root);
    long power = 1;
    constant_value(e->binop.left, &b);
    minimal_root(&b, &root, &power);
    Expr* scaled = create_mul(create_const(power), expr_copy(e->binop.right));
    rat_clear(&b); rat_clear(&root);
    return create_exp(scaled);
}

// --- the Risch equation over Q(L)(x) ---

// the bound N on deg q for y = q/h (risch.c's solve_rde); -1 when a_k has a simple pole or N < 0 (no solution)
static int degree_bound(const QFn* a, const Polynomial* dw) {
    Polynomial *dden = poly_derivative(a->den), *h = poly_gcd_fast(a->den, dden), *h2 = poly_multiply(h, h);
    PolyDivResult q = poly_divmod(h2, a->den);
    int bound = -1;
    if (poly_is_zero(q.remainder))                              // D | h²: no simple pole
        bound = polynomial_degree(a->num) + polynomial_degree(q.quotient) - polynomial_degree(dw) - polynomial_degree(h);
    free_polynomial(dden); free_polynomial(h); free_polynomial(h2);
    free_polynomial(q.quotient); free_polynomial(q.remainder);
    return bound;
}

static bool is_constant(const QFn* y) { return polynomial_degree(y->num) <= 0 && polynomial_degree(y->den) == 0; }

// the y_j for y' + k·L·w'·y = a (count set), or false when there is no solution
typedef struct {
    QFn* terms;                                                 // y_1 .. y_count
    int count;
} LSeries;

static void series_free(LSeries* S) {
    for (int j = 0; j < S->count; j++) qfn_free(&S->terms[j]);
    free(S->terms);
    S->terms = NULL;
    S->count = 0;
}

typedef struct {
    const QFn* coefficient;                                    // a_k
    const Polynomial* derivative;                              // w'
    int k;
} Equation;

// c/(k·w') as a rational function
static QFn over_kdw(const Equation* eq, long c) {
    Rational k = rat_from_int(eq->k), numerator = rat_from_int(c);
    Polynomial *kdw = poly_scale(eq->derivative, &k), *constant = create_polynomial();
    add_term(constant, &numerator, 0);
    rat_clear(&k); rat_clear(&numerator);
    return qfn_from(constant, kdw);
}

static bool solve_series(const Equation* eq, LSeries* S, bool* too_long) {
    int bound = degree_bound(eq->coefficient, eq->derivative);
    *too_long = bound + 1 > NUMBASE_MAX_TERMS;
    S->terms = malloc((size_t)(bound + 2 > 1 ? bound + 2 : 1) * sizeof(QFn));
    S->count = 0;
    bool solved = false;
    if (bound >= 0 && !*too_long) {
        QFn inverse = over_kdw(eq, 1), step = over_kdw(eq, -1);
        S->terms[S->count++] = qfn_mul(eq->coefficient, &inverse);       // y_1 = a_k/(k·w')
        while (!(solved = is_constant(&S->terms[S->count - 1])) && S->count <= bound) {
            QFn derivative = qfn_derivative(&S->terms[S->count - 1]);
            S->terms[S->count++] = qfn_mul(&derivative, &step);           // y_{j+1} = -y_j'/(k·w')
            qfn_free(&derivative);
        }
        qfn_free(&inverse); qfn_free(&step);
    }
    if (!solved) series_free(S);
    return solved;
}

// --- the answer ---

// ln(β)^j
static Expr* log_power(const Rational* base, int j) {
    Expr* log = create_ln(create_const_rat(base));
    return j == 1 ? log : create_pow(log, create_const(j));
}

// β^(k·w)
static Expr* theta_power(const Rational* base, const Polynomial* w, int k) {
    Rational kk = rat_from_int(k);
    Expr* power = create_pow(create_const_rat(base), create_poly_expr(poly_scale(w, &kk)));
    rat_clear(&kk);
    return power;
}

// (Σ_j y_j/ln(β)^j)·β^(k·w)
static Expr* series_term(const LSeries* S, const Rational* base, const Polynomial* w, int k) {
    Expr* sum = NULL;
    for (int j = 0; j < S->count; j++) {
        if (qfn_is_zero(&S->terms[j])) continue;
        Expr* term = create_div(qfn_expr(&S->terms[j]), log_power(base, j + 1));
        sum = sum ? create_add(sum, term) : term;
    }
    return sum ? create_mul(sum, theta_power(base, w, k)) : NULL;
}

static Expr* sum_with(Expr* acc, Expr* e) { return !e ? acc : acc ? create_add(acc, e) : e; }

typedef struct {
    const ExpForm* form;
    const Rational* base;
} Tower1;

// a·β^(k·w), the factor 1 left out
static Expr* times_theta(const QFn* a, const Tower1* T, int k) {
    Expr* theta = theta_power(T->base, T->form->t.v, k);
    Rational lead;
    rat_init(&lead);
    poly_coeff(&lead, a->num, 0);
    bool one = polynomial_degree(a->den) == 0 && polynomial_degree(a->num) == 0 && rat_is_one(&lead);   // den monic
    rat_clear(&lead);
    return one ? theta : create_mul(qfn_expr(a), theta);
}

// ∫ a_0 rationally; NULL when that fails
static Expr* free_part(const LPoly* f, bool* failed) {
    int i = -f->lo;
    if (i < 0 || i >= f->n || qfn_is_zero(&f->a[i])) return NULL;
    Expr* a0 = qfn_expr(&f->a[i]);
    Expr* F = integrate(a0, "x");
    free_expr(a0);
    *failed = !F;
    return F;
}

// one θ^k term: its integral added to *answer, or the proof's part, or unsupported
static RischResult integrate_level(const Tower1* T, int i, Expr** answer) {
    const LPoly* f = &T->form->f;
    Polynomial* dw = poly_derivative(T->form->t.v);
    LSeries S;
    bool too_long = false;
    int k = f->lo + i;
    bool solved = solve_series(&(Equation){ &f->a[i], dw, k }, &S, &too_long);
    free_polynomial(dw);
    if (too_long) return (RischResult){ RISCH_UNSUPPORTED, NULL, "the Risch equation for a power of a number has too high a degree" };
    if (!solved) return (RischResult){ RISCH_NONELEMENTARY, times_theta(&f->a[i], T, k), NUMBASE_PROOF };
    *answer = sum_with(*answer, series_term(&S, T->base, T->form->t.v, k));
    series_free(&S);
    return (RischResult){ RISCH_OK, NULL, NULL };
}

static RischResult integrate_levels(const Tower1* T, const Expr* f) {
    bool failed = false;
    Expr* answer = free_part(&T->form->f, &failed);
    if (failed) return (RischResult){ RISCH_UNSUPPORTED, NULL, integrate_error() };
    for (int i = 0; i < T->form->f.n; i++) {
        if (T->form->f.lo + i == 0 || qfn_is_zero(&T->form->f.a[i])) continue;
        RischResult level = integrate_level(T, i, &answer);
        if (level.status != RISCH_OK) { free_expr(answer); return level; }
    }
    if (!answer) answer = create_const(0);
    if (!sqrt_agrees(answer, f)) {                              // exact by construction; a guard against slips
        free_expr(answer);
        return (RischResult){ RISCH_UNSUPPORTED, NULL, "internal check failed: the integral of a power of a number does not differentiate back" };
    }
    return (RischResult){ RISCH_OK, answer, NULL };
}

RischResult integrate_numeric_base(const Expr* f) {
    Base B = { .found = false, .unsupported = NULL };
    rat_init(&B.base);
    collect_bases(f, &B);
    RischResult r = { RISCH_UNSUPPORTED, NULL, B.unsupported };
    if (B.unsupported == NONPOLYNOMIAL_EXPONENT) integrate_inverted(f, &r);   // 13^(2 + 3/x): u = 1/(x - c) first
    else if (!B.unsupported) {
        Expr* g = as_exp(f);
        ExpForm F = exp_form(g);
        free_expr(g);
        if (F.unsupported) r.reason = F.unsupported;
        else if (!kp_is_one(&F.den)) r.reason = "a sum of powers of a number in a denominator is not supported yet";
        else r = integrate_levels(&(Tower1){ &F, &B.base }, f);
        exp_form_free(&F);
    }
    rat_clear(&B.base);
    return r;
}
