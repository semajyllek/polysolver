// The numeric guard of --simplify: two antiderivatives agree when d/dx(new − old) vanishes at sample points where the
// old answer is real, with parameter values that satisfy the case's signs and nonzero conditions. Values are complex
// doubles under principal branches (ln(abs(u)) as ln|u|), never used for an answer: a rewrite is an exact identity,
// and this check only keeps a wrong one out (fail closed: too few points, or one disagreement, rejects it).
#include "answersimp.h"
#include "pfrac.h"
#include <complex.h>
#include <math.h>
#include <stdlib.h>

enum { WANT_POINTS = 6, PARAM_SETS = 3, TRIES = 400, DENSE_POINTS = 41 };

typedef struct {
    double complex x;
    double letter[MP_VARS];     // parameter values, 'a' + i
} Point;

static double complex eval(const Expr* e, const Point* p, bool* ok);

// Σ c·x^i·a^j... of a polynomial in x and the parameters
static double complex mpoly_value(const MPoly* m, const Point* p) {
    double complex sum = 0;
    for (int i = 0; i < m->n; i++) {
        double complex term = rat_to_double(&m->t[i].c);
        for (int v = 0; v < MP_VARS; v++) {
            int k = m->t[i].e[v];
            if (!k) continue;
            double complex base = v == 'x' - 'a' ? p->x : p->letter[v];
            for (int j = 0; j < k; j++) term *= base;
        }
        sum += term;
    }
    return sum;
}

// a polynomial in x (the parameter-free kind)
static double complex poly_value(const Polynomial* poly, double complex x) {
    double complex sum = 0;
    for (const Term* t = poly->head; t; t = t->next) sum += rat_to_double(&t->coeff) * cpow(x, t->exponent);
    return sum;
}

// u with an imaginary part of rounding size (or a signed zero) made +0, so a function on its cut takes one side however
// u was reached: C's −(3 + 0i) = −3 − 0i, (−2)·(a + 0i) for a < 0, or tan(x/2)² through complex sin/cos (−1e-31i)
// would give csqrt and cpow −i·sqrt(3), the other branch
static double complex on_principal_side(double complex u) {
    return fabs(cimag(u)) <= 1e-12 * fabs(creal(u)) ? CMPLX(creal(u), 0.0) : u;   // rounding's imaginary part too
}

// b^k for an integer k by repeated products (cpow's logarithm would blur signs)
static double complex integer_power(double complex b, long k) {
    double complex r = 1, f = k < 0 ? 1 / b : b;
    for (long n = labs(k); n; n >>= 1, f *= f) if (n & 1) r *= f;
    return r;
}

static double complex quotient(double complex a, double complex b, bool* ok) {
    if (b == 0) { *ok = false; return 0; }
    return a / b;
}

static double complex power_value(const Expr* e, const Point* p, bool* ok) {
    double complex b = eval(e->binop.left, p, ok);
    const Expr* r = e->binop.right;
    if (r->type == EXPR_CONST && mpz_cmp_ui(mpq_denref(r->constant.val), 1) == 0 && mpz_fits_slong_p(mpq_numref(r->constant.val))) {
        long k = mpz_get_si(mpq_numref(r->constant.val));
        if (k < 0 && b == 0) { *ok = false; return 0; }
        return integer_power(b, k);
    }
    double complex k = eval(r, p, ok);
    if (b == 0) { if (creal(k) <= 0) *ok = false; return 0; }
    return cpow(on_principal_side(b), k);
}

static double complex binop_value(const Expr* e, const Point* p, bool* ok) {
    if (e->binop.op == OP_POW) return power_value(e, p, ok);
    double complex a = eval(e->binop.left, p, ok), b = eval(e->binop.right, p, ok);
    switch (e->binop.op) {
        case OP_ADD: return a + b;
        case OP_SUB: return a - b;
        case OP_MUL: return a * b;
        default: return quotient(a, b, ok);
    }
}

static double complex trig_value(const Expr* e) {
    double a = rat_to_double(&e->trig.angle) * M_PI;
    switch (e->trig.kind) {
        case TRIG_COS: return cos(a);
        case TRIG_SIN: return sin(a);
        case TRIG_COT: return cos(a) / sin(a);
        case TRIG_CSC: return 1 / sin(a);
        default: return a;
    }
}

static double complex function_value(const Expr* e, const Point* p, bool* ok) {
    double complex u = on_principal_side(eval(e->fn_arg, p, ok));   // one branch however the argument was reached
    switch (e->type) {
        case EXPR_SQRT: return csqrt(u);
        case EXPR_EXP: return cexp(u);
        case EXPR_SIN: return csin(u);
        case EXPR_COS: return ccos(u);
        case EXPR_ATAN: return catan(u);
        case EXPR_ASIN: return casin(u);
        case EXPR_ACOS: return cacos(u);
        case EXPR_ASINH: return casinh(u);
        case EXPR_ACOSH: return cacosh(u);
        default: return catanh(u);                       // EXPR_ATANH
    }
}

// a real value of a complex one; *ok false when it is not real
static double real_part(double complex v, bool* ok) {
    if (fabs(cimag(v)) > 1e-12 * (1 + cabs(v))) *ok = false;
    return creal(v);
}

// an elliptic integral at real arguments only
static double complex elliptic_at(const Expr* e, const Point* p, bool* ok) {
    EllipticArgs a = { e->elliptic.n ? real_part(eval(e->elliptic.n, p, ok), ok) : 0, real_part(eval(e->elliptic.phi, p, ok), ok),
                       real_part(eval(e->elliptic.m, p, ok), ok) };
    return *ok ? elliptic_numeric(e->type, &a, ok) : 0;
}

static double complex eval(const Expr* e, const Point* p, bool* ok) {
    if (!*ok) return 0;
    switch (e->type) {
        case EXPR_CONST: return rat_to_double(&e->constant);
        case EXPR_VAR: return p->x;
        case EXPR_PARAM: return p->letter[e->var_name[0] - 'a'];
        case EXPR_PFRAC: return quotient(mpoly_value(&e->pfrac->num, p), mpoly_value(&e->pfrac->den, p), ok);
        case EXPR_POLY: return poly_value(e->poly, p->x);
        case EXPR_RATIONAL_FN: return quotient(poly_value(e->ratfn.num, p->x), poly_value(e->ratfn.den, p->x), ok);
        case EXPR_BINOP: return binop_value(e, p, ok);
        case EXPR_NEG: return -eval(e->operand, p, ok);
        case EXPR_LN: { double complex u = eval(e->ln_arg, p, ok); if (u == 0) *ok = false; return *ok ? log(cabs(u)) : 0; }
        case EXPR_TRIG: return trig_value(e);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: return function_value(e, p, ok);
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI: return elliptic_at(e, p, ok);
        default: *ok = false; return 0;                  // RootSum: never checked, so never rewritten
    }
}

// --- sampling ---

// a deterministic sequence of values ±(0.3 .. 3.3), not near small rationals
static double next_value(unsigned* state) {
    *state = *state * 1103515245u + 12345u;
    double v = 0.3 + 3.0 * ((*state >> 8) & 0xffff) / 65536.0;
    return ((*state >> 24) & 1) ? -v : v;
}

// whether the parameter values satisfy the domain's signs and nonzero conditions
static bool admissible(const Point* p, const SimplifyDomain* d) {
    for (int i = 0; i < d->n_signs; i++) {
        double v = creal(mpoly_value(&d->signs[i].poly, p));
        if (!(d->signs[i].sign > 0 ? v > 1e-9 : v < -1e-9)) return false;
    }
    for (int i = 0; i < d->n_nonzero; i++) if (fabs(creal(mpoly_value(&d->nonzero[i], p))) < 1e-6) return false;
    return true;
}

// parameter values for the next set (false when none satisfies the domain)
static bool choose_parameters(Point* p, const SimplifyDomain* d, unsigned* state) {
    for (int t = 0; t < TRIES; t++) {
        for (int v = 0; v < MP_VARS; v++) p->letter[v] = next_value(state);
        if (admissible(p, d)) return true;
    }
    return false;
}

// F(x) at a real x, *real when it is real and finite there
static double complex value_at(const Expr* F, const Point* base, double x, bool* real) {
    Point p = *base;
    p.x = x;
    bool ok = true;
    double complex v = eval(F, &p, &ok);
    *real = ok && isfinite(creal(v)) && isfinite(cimag(v)) && fabs(cimag(v)) <= 1e-9 * (1 + cabs(v));
    return v;
}

// the five-point derivative of new − old at x (the difference is constant when they agree, so no truncation error
// is left, only rounding), and of old for the scale; *real when both are real at every stencil point
typedef struct {
    double difference, old, size, h;
    bool real, new_real;
} Slopes;

static Slopes slopes_at(const Expr* old, const Expr* new, const Point* p, double x) {
    static const double STEPS[] = { -2, -1, 1, 2 }, WEIGHTS[] = { 1, -8, 8, -1 };
    Slopes s = { 0, 0, 0, 1e-3 * (1 + fabs(x)), true, true };
    for (int k = 0; k < 4; k++) {
        bool ro, rn;
        double at = x + STEPS[k] * s.h;
        double complex vo = value_at(old, p, at, &ro), vn = value_at(new, p, at, &rn);
        s.real = s.real && ro;
        s.new_real = s.new_real && rn;
        s.difference += WEIGHTS[k] * creal(vn - vo);
        s.old += WEIGHTS[k] * creal(vo);
        if (cabs(vo) + cabs(vn) > s.size) s.size = cabs(vo) + cabs(vn);
    }
    s.difference /= 12 * s.h;
    s.old /= 12 * s.h;
    return s;
}

// at x alone: 1 when d/dx(new − old) vanishes where old is real, 0 when old is not real there, −1 otherwise
static int compare_once(const Expr* old, const Expr* new, const Point* p, double x) {
    Slopes s = slopes_at(old, new, p, x);
    if (!s.real) return 0;
    if (!s.new_real) return -1;                         // new is not real where old is: not the same answer
    double tolerance = 1e-6 * (1 + fabs(s.old)) + 1e-10 * s.size / s.h;   // rounding inside answers that cancel
    return fabs(s.difference) <= tolerance ? 1 : -1;
}

// two antiderivatives compared, and how a disagreement may be excused
typedef struct {
    const Expr* old;
    const Expr* new;
    bool strict;
} Comparison;

// at x, a disagreement retested at two neighbours: next to a high pole the answers' terms cancel from 1e20 down,
// and double rounding alone exceeds the tolerance (80-digit values agree there); the point is skipped (0) when a
// neighbour agrees, or under strict when both do, and a wrong rewrite disagrees at all three (−1). One agreeing
// neighbour lets through a rewrite wrong on a whole side of a sign change (x/sqrt(x²) at x = 0, the other neighbour
// wrong or not real): the root signs, which the check alone makes right, ask for both
static int compare_at(const Comparison* c, const Point* p, double x) {
    int here = compare_once(c->old, c->new, p, x);
    if (here >= 0) return here;
    bool right = compare_once(c->old, c->new, p, x + 0.37) > 0, left = compare_once(c->old, c->new, p, x - 0.37) > 0;
    return (c->strict ? right && left : right || left) ? 0 : -1;
}

static const double XS[] = { -2.71, -1.37, -0.61, -0.23, 0.17, 0.53, 1.19, 1.83, 2.47, 3.31 };

// whether the comparison agrees at enough points of the domain, none disagreeing
static bool agrees(const Comparison* c, const SimplifyDomain* d) {
    unsigned state = 12345u;
    int agreed = 0;
    for (int s = 0; s < PARAM_SETS; s++) {
        Point p = { 0 };
        if (!choose_parameters(&p, d, &state)) break;
        for (size_t i = 0; i < sizeof XS / sizeof XS[0]; i++) {
            int here = compare_at(c, &p, XS[i]);
            if (here < 0) return false;
            agreed += here;
        }
    }
    return agreed >= WANT_POINTS;
}

bool same_antiderivative(const Expr* old, const Expr* new, const SimplifyDomain* d) {
    Comparison c = { old, new, false };
    return agrees(&c, d);
}

bool same_antiderivative_strict(const Expr* old, const Expr* new, const SimplifyDomain* d) {
    Comparison c = { old, new, true };
    return agrees(&c, d);
}

// --- an antiderivative against its integrand ---

// at x: 1 when F' = f where f is real, 0 when f is not real there, −1 otherwise (F must be real where f is: an elliptic
// amplitude off the real line, which is not evaluated, refuses)
static int derivative_once(const Expr* F, const Expr* f, const Point* p, double x) {
    bool real;
    double complex v = value_at(f, p, x, &real);
    if (!real) return 0;
    Slopes s = slopes_at(F, F, p, x);                   // F against itself: the slope of F in .old
    if (!s.real) return -1;                             // not real where f is (an amplitude off the real line): refused
    double tolerance = 1e-6 * (1 + fabs(creal(v))) + 1e-10 * s.size / s.h;
    return fabs(s.old - creal(v)) <= tolerance ? 1 : -1;
}

// at x, a disagreement retested at two neighbours (cancellation next to a pole, as compare_at)
static int derivative_at(const Expr* F, const Expr* f, const Point* p, double x) {
    int c = derivative_once(F, f, p, x);
    if (c >= 0) return c;
    return derivative_once(F, f, p, x + 0.37) > 0 || derivative_once(F, f, p, x - 0.37) > 0 ? 0 : -1;
}

int integral_agrees(const Expr* F, const Expr* f, const SimplifyDomain* d) {
    unsigned state = 12345u;
    int agreed = 0;
    for (int s = 0; s < PARAM_SETS; s++) {
        Point p = { 0 };
        if (!choose_parameters(&p, d, &state)) { if (s == 0) return 0; break; }
        for (int i = 0; i < DENSE_POINTS; i++) {         // a denser grid: the integrand may be real on a short piece
            int c = derivative_at(F, f, &p, -5.93 + 0.2917 * i);
            if (c < 0) return -1;
            agreed += c;
        }
    }
    return agreed >= WANT_POINTS ? 1 : -1;
}
