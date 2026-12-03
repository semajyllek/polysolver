// Square roots together with sin and cos of k·x (integers k, x nowhere else): x = tan(g·t), sin(g·t) or
// cos(g·t) maps Q(sin, cos) onto Q(x)(y0) as differential fields (D_t = g·(1 + x²)·D_x, g·y0·D_x or
// -g·y0·D_x), so ∫ f dt is the algebraic ∫ f·dt/dx dx (algsqrt.c), exact, its proofs proofs in t;
// then x and y0 are put back as tan, sin or cos (y0 = 1/cos, cos or sin). All three are tried; the shortest
// answer is kept, or else a proof. When all refuse, the half angle u = tan(g·t/2): sin and cos of g·t are
// rational in u, so roots of sin and cos together (sqrt(cos)·sqrt(2 + 2·sin), sin^(3/2)/cos^(3/2)) become
// roots of rational functions of u rather than roots of an expression in y0.
#include "algsqrt.h"
#include <stdlib.h>
#include <string.h>

static long gcd_long(long a, long b) { return b ? gcd_long(b, a % b) : labs(a); }

// the gcd *g of the k in every sin/cos(k·x) of e; false when x appears elsewhere or e has exp or ln
static bool trig_scan(const Expr* e, long* g) {
    long k;
    switch (e->type) {
        case EXPR_CONST: case EXPR_TRIG: return true;
        case EXPR_POLY: return polynomial_degree(e->poly) <= 0;
        case EXPR_SIN: case EXPR_COS:
            if (!sqf_linear(e->fn_arg, &k)) return false;
            *g = gcd_long(*g, k);
            return true;
        case EXPR_NEG: return trig_scan(e->operand, g);
        case EXPR_SQRT: return trig_scan(e->fn_arg, g);
        case EXPR_BINOP: return trig_scan(e->binop.left, g) && trig_scan(e->binop.right, g);
        default: return false;                                 // x, rational functions, exp, ln, ...
    }
}

// sin(g·t) or cos(g·t), t written as x
static Expr* trig_of(bool sine, long g) {
    Rational gr = rat_from_int(g);
    Polynomial* arg = create_polynomial();
    add_term(arg, &gr, 1);
    rat_clear(&gr);
    Expr* a = create_poly_expr(arg);
    return sine ? create_sin(a) : create_cos(a);
}

// x itself: tan, sin or cos of g·t
static Expr* x_image(const SqfTrig* t) {
    if (t->kind == SQF_TAN) return create_div(trig_of(true, t->g), trig_of(false, t->g));
    return trig_of(t->kind == SQF_SIN, t->g);
}

// y0: 1/cos for tan, cos for sin, sin for cos
static Expr* y0_image(const SqfTrig* t) {
    if (t->kind == SQF_TAN) return create_div(create_const(1), trig_of(false, t->g));
    return trig_of(t->kind == SQF_COS, t->g);
}

// Σ c_k·X^k for p = Σ c_k·x^k
static Expr* poly_image(const Polynomial* p, const SqfTrig* t) {
    Expr* sum = NULL;
    for (const Term* m = p->head; m; m = m->next) {
        Expr* c = create_const_rat(&m->coeff);
        if (m->exponent == 0) { sum = expr_append_sum(sum, c); continue; }
        Expr* X = x_image(t);
        if (m->exponent > 1) X = create_pow(X, create_const(m->exponent));
        sum = expr_append_sum(sum, rat_is_one(&m->coeff) ? (free_expr(c), X) : create_mul(c, X));
    }
    return sum ? sum : create_const(0);
}

// sqrt(arg) is the reserved root y0 = sqrt(U0)
static bool is_y0(const Expr* arg, const Polynomial* U0) {
    Expr* c = canonicalize((Expr*)arg);
    bool same = c && c->type == EXPR_POLY && sqf_same_poly(c->poly, U0);
    free_expr(c);
    return same;
}

// the images of x and y0 under a map
typedef struct {
    const SqfTrig* t;
    const Polynomial* U0;
} Image;

static Expr* binop_image(BinOp op, Expr* l, Expr* r) {
    switch (op) {
        case OP_ADD: return create_add(l, r);
        case OP_SUB: return create_sub(l, r);
        case OP_MUL: return create_mul(l, r);
        case OP_DIV: return create_div(l, r);
        default: return create_pow(l, r);
    }
}

static Expr* image_map(const Expr* c, const void* I);

// F(x, y0) with x and y0 put back, RootSum terms too; NULL when a part cannot be
static Expr* image(const Expr* F, const Image* I) {
    Expr *l, *r;
    switch (F->type) {
        case EXPR_VAR: return x_image(I->t);
        case EXPR_POLY: return poly_image(F->poly, I->t);
        case EXPR_RATIONAL_FN: return create_div(poly_image(F->ratfn.num, I->t), poly_image(F->ratfn.den, I->t));
        case EXPR_SQRT:
            if (is_y0(F->fn_arg, I->U0)) return y0_image(I->t);
            return (l = image(F->fn_arg, I)) ? create_sqrt(l) : NULL;
        case EXPR_NEG: return (l = image(F->operand, I)) ? create_neg(l) : NULL;
        case EXPR_LN: return (l = image(F->ln_arg, I)) ? create_ln(l) : NULL;
        case EXPR_ATAN: return (l = image(F->fn_arg, I)) ? create_atan(l) : NULL;
        case EXPR_BINOP:
            if (!(l = image(F->binop.left, I))) return NULL;
            if (!(r = image(F->binop.right, I))) { free_expr(l); return NULL; }
            return binop_image(F->binop.op, l, r);
        case EXPR_ROOTSUM: return rootsum_map_terms(F, image_map, I);
        default: return expr_copy(F);                          // constants
    }
}

static Expr* image_map(const Expr* c, const void* I) { return image(c, I); }

// dx/dt in t: g/cos² for tan, g·cos for sin, -g·sin for cos (a proof's part p(x) is p(X(t))·X'(t))
static Expr* dx_dt(const SqfTrig* t) {
    Expr* g = create_const(t->kind == SQF_COS ? -t->g : t->g);
    if (t->kind == SQF_TAN) return create_div(g, create_pow(trig_of(false, t->g), create_const(2)));
    return create_mul(g, trig_of(t->kind != SQF_SIN, t->g));
}

// ∫ f through one map: the answer or proof in t, or unsupported
static RischResult through(const Expr* f, const SqrtSetup* setup) {
    const SqfTrig* t = setup->trig;
    SqfCtx c0 = sqf_trig_ctx(t);                               // for U0 alone
    RischResult r = integrate_algebraic(f, &(SqrtSetup){ c0.domain, t, setup->exact_quotients }), out = { RISCH_UNSUPPORTED, NULL, r.reason };
    if (r.status != RISCH_UNSUPPORTED) {
        Expr* back = image(r.result, &(Image){ t, c0.U[0] });
        if (back && r.status == RISCH_NONELEMENTARY) out = (RischResult){ r.status, create_mul(back, dx_dt(t)), r.reason };
        else if (!back) out.reason = "internal error: the answer in tan, sin or cos could not be substituted back";
        else if (!sqrt_agrees(back, f)) { free_expr(back); out.reason = "internal check failed: the square-root integral does not differentiate back"; }
        else out = (RischResult){ RISCH_OK, back, NULL };
    }
    free_expr(r.result);
    sqf_ctx_free(&c0);
    return out;
}

// --- the half angle u = tan(φ/2), φ = g·t: cos(m·φ) + i·sin(m·φ) = (1 + i·u)^(2m)/(1 + u²)^m ---

// 1 + x²
static Polynomial* one_plus_square(void) {
    Rational one = rat_one_val();
    Polynomial* p = create_polynomial();
    add_term(p, &one, 2); add_term(p, &one, 0);
    rat_clear(&one);
    return p;
}

// x
static Polynomial* polynomial_x(void) {
    Rational one = rat_one_val();
    Polynomial* p = create_polynomial();
    add_term(p, &one, 1);
    rat_clear(&one);
    return p;
}

// cos(m·φ) or sin(m·φ) as a rational function of u (written as x), m any integer
static Expr* half_angle_value(bool sine, long m) {
    Rational one = rat_one_val(), minus_one = rat_from_int(-1);
    Polynomial *real = poly_constant(&one), *imaginary = create_polynomial(), *x = polynomial_x();
    for (long i = 0; i < 2 * labs(m); i++) {                 // (real + i·imaginary)·(1 + i·u)
        Polynomial *x_real = poly_multiply(x, real), *x_imaginary = poly_multiply(x, imaginary);
        Polynomial *next_real = poly_subtract(real, x_imaginary), *next_imaginary = poly_add(imaginary, x_real);
        free_polynomial(real); free_polynomial(imaginary); free_polynomial(x_real); free_polynomial(x_imaginary);
        real = next_real; imaginary = next_imaginary;
    }
    Polynomial* base = one_plus_square();
    Polynomial* denominator = poly_pow(base, (unsigned)labs(m));
    Polynomial* numerator = !sine ? poly_copy(real) : m < 0 ? poly_scale(imaginary, &minus_one) : poly_copy(imaginary);
    free_polynomial(real); free_polynomial(imaginary); free_polynomial(x); free_polynomial(base);
    rat_clear(&one); rat_clear(&minus_one);
    return create_rational_fn(numerator, denominator);
}

// e with every sin/cos(k·t) as its rational function of u = tan(g·t/2) (k = m·g)
static Expr* half_angle_image(const Expr* e, long g) {
    long k;
    switch (e->type) {
        case EXPR_SIN: case EXPR_COS:
            sqf_linear(e->fn_arg, &k);
            return half_angle_value(e->type == EXPR_SIN, k / g);
        case EXPR_NEG: return create_neg(half_angle_image(e->operand, g));
        case EXPR_SQRT: return create_sqrt(half_angle_image(e->fn_arg, g));
        case EXPR_BINOP: return binop_image(e->binop.op, half_angle_image(e->binop.left, g), half_angle_image(e->binop.right, g));
        default: return expr_copy(e);                          // constants
    }
}

// sin(g·t/2) or cos(g·t/2), t written as x
static Expr* half_trig(bool sine, long g) {
    Rational half_g = rat_from_si(g, 2);
    Polynomial* argument = create_polynomial();
    add_term(argument, &half_g, 1);
    rat_clear(&half_g);
    Expr* a = create_poly_expr(argument);
    return sine ? create_sin(a) : create_cos(a);
}

// ∫ f through u = tan(g·t/2): dt = 2/(g·(1 + u²)) du, the integral in u by integrate_sqrt (no trig left), u put
// back and checked in t; a proof's part p(u) becomes p(T)·(g/2)·(1 + T²)
static RischResult through_half_angle(const Expr* f, long g) {
    Rational two_over_g = rat_from_si(2, g), half_g = rat_from_si(g, 2);
    Expr* dt_du = create_rational_fn(poly_constant(&two_over_g), one_plus_square());   // 2/(g·(1 + u²))
    Expr* h = create_mul(half_angle_image(f, g), dt_du);
    RischResult r = integrate_sqrt(h), out = { RISCH_UNSUPPORTED, NULL, r.reason };
    if (r.status != RISCH_UNSUPPORTED) {
        Expr* T = create_div(half_trig(true, g), half_trig(false, g));
        Expr* back = expr_subst_x(r.result, T);
        if (r.status == RISCH_NONELEMENTARY) {
            Expr* du_dt = create_mul(create_const_rat(&half_g), create_add(create_const(1), create_pow(expr_copy(T), create_const(2))));
            out = (RischResult){ r.status, create_mul(back, du_dt), r.reason };
        } else if (!sqrt_agrees(back, f)) { free_expr(back); out.reason = "internal check failed: the half-angle integral does not differentiate back"; }
        else out = (RischResult){ RISCH_OK, back, NULL };
        free_expr(T);
    }
    free_expr(r.result); free_expr(h);
    rat_clear(&two_over_g); rat_clear(&half_g);
    return out;
}

RischResult integrate_trig_root(const Expr* f, bool exact_quotients) {
    long g = 0;
    RischResult r = { RISCH_UNSUPPORTED, NULL, "a square root together with exp, ln, sin or cos is not supported yet" };
    if (!trig_scan(f, &g) || !g) return r;
    const char* why = NULL;
    RischResult best = { RISCH_UNSUPPORTED, NULL, NULL };
    size_t best_len = 0;
    for (int k = SQF_TAN; k <= SQF_COS; k++) {                // every map: the shortest answer, else a proof
        r = through(f, &(SqrtSetup){ SQF_LINE, &(SqfTrig){ (SqfTrigKind)k, g }, exact_quotients });   // domain unused
        if (r.status == RISCH_UNSUPPORTED) {
            if (!why || strstr(why, "another square root")) why = r.reason;   // the first informative reason
            continue;
        }
        char* t = expr_to_string(r.result);
        size_t len = strlen(t);
        free(t);
        bool better = best.status == RISCH_UNSUPPORTED || (r.status == RISCH_OK && (best.status != RISCH_OK || len < best_len));
        if (better) { free_expr(best.result); best = r; best_len = len; }
        else free_expr(r.result);
    }
    if (best.status != RISCH_UNSUPPORTED) return best;
    if (exact_quotients) { r.reason = why; return r; }         // the half angle runs once, not per retry
    RischResult half = through_half_angle(f, g);
    if (half.status != RISCH_UNSUPPORTED) return half;
    r.reason = why;
    return r;
}
