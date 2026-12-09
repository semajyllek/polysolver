// Square roots together with sin and cos of k·x (integers k, x nowhere else): x = tan(g·t), sin(g·t) or
// cos(g·t) maps Q(sin, cos) onto Q(x)(y0) as differential fields (D_t = g·(1 + x²)·D_x, g·y0·D_x or
// -g·y0·D_x), so ∫ f dt is the algebraic ∫ f·dt/dx dx (algsqrt.c), exact, its proofs proofs in t;
// then x and y0 are put back as tan, sin or cos (y0 = 1/cos, cos or sin). All three are tried; the shortest
// answer is kept, or else a proof. When all refuse, the half angle u = tan(g·t/2): sin and cos of g·t are
// rational in u, so roots of sin and cos together (sqrt(cos)·sqrt(2 + 2·sin), sin^(3/2)/cos^(3/2)) become
// roots of rational functions of u rather than roots of an expression in y0.
#include "algsqrt.h"
#include "elliptic.h"
#include "surdfold.h"
#include "trigroots.h"
#include "ellcollect.h"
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

// --- elliptic integrals of sin and cos of one linear A = c + d·x: t = tan(A/2) ---

// the trig arguments as integer multiples m·A of one linear A (c + d·x, d ≠ 0)
typedef struct {
    Polynomial* A;
    bool failed;
} TrigArgs;

// n with P = n·A for an integer n; false otherwise
static bool integer_multiple(const Polynomial* P, const Polynomial* A, long* n) {
    Rational pa, aa, r;
    rat_init(&pa); rat_init(&aa); rat_init(&r);
    poly_coeff(&pa, P, 1); poly_coeff(&aa, A, 1);
    bool ok = polynomial_degree(P) == 1 && !rat_is_zero(&aa);
    if (ok) rat_div(&r, &pa, &aa);
    Polynomial* rA = ok ? poly_scale(A, &r) : NULL;
    ok = ok && mpz_cmp_ui(mpq_denref(r.val), 1) == 0 && sqf_same_poly(rA, P);
    if (ok) *n = mpz_get_si(mpq_numref(r.val));
    if (rA) free_polynomial(rA);
    rat_clear(&pa); rat_clear(&aa); rat_clear(&r);
    return ok;
}

static void scan_trig_args(const Expr* e, TrigArgs* s) {
    if (e->type == EXPR_SIN || e->type == EXPR_COS) {
        Expr* c = canonicalize((Expr*)e->fn_arg);
        Polynomial* P = c && c->type == EXPR_POLY && polynomial_degree(c->poly) == 1 ? poly_copy(c->poly) : NULL;
        if (c) free_expr(c);
        long n;
        if (!P) s->failed = true;
        else if (!s->A) s->A = P;
        else if (integer_multiple(P, s->A, &n)) free_polynomial(P);
        else if (integer_multiple(s->A, P, &n)) { free_polynomial(s->A); s->A = P; }   // the finer argument
        else { s->failed = true; free_polynomial(P); }
        return;
    }
    if (e->type == EXPR_BINOP) { scan_trig_args(e->binop.left, s); scan_trig_args(e->binop.right, s); }
    else if (e->type == EXPR_NEG) scan_trig_args(e->operand, s);
    else if (e->type == EXPR_SQRT) scan_trig_args(e->fn_arg, s);
}

// e with sin/cos(m·A) rational in t = tan(A/2) (written as x); NULL where x stands outside sin and cos
static Expr* image_in_t(const Expr* e, const Polynomial* A) {
    Expr* c = NULL;
    switch (e->type) {
        case EXPR_SIN: case EXPR_COS: {
            Expr* arg = canonicalize((Expr*)e->fn_arg);
            long m = 0;
            bool ok = arg && arg->type == EXPR_POLY && integer_multiple(arg->poly, A, &m);
            if (arg) free_expr(arg);
            return ok ? half_angle_value(e->type == EXPR_SIN, m) : NULL;
        }
        case EXPR_CONST: return expr_copy(e);
        case EXPR_POLY: return polynomial_degree(e->poly) <= 0 ? expr_copy(e) : NULL;
        case EXPR_NEG: return (c = image_in_t(e->operand, A)) ? create_neg(c) : NULL;
        case EXPR_SQRT: return (c = image_in_t(e->fn_arg, A)) ? create_sqrt(c) : NULL;
        case EXPR_BINOP: {
            Expr* l = image_in_t(e->binop.left, A), *r = l ? image_in_t(e->binop.right, A) : NULL;
            if (l && r) return binop_image(e->binop.op, l, r);
            if (l) free_expr(l);
            return NULL;
        }
        default: return NULL;
    }
}

// sin(A/2)/cos(A/2)
static Expr* half_tangent(const Polynomial* A) {
    Rational half = rat_from_si(1, 2);
    Polynomial* h = poly_scale(A, &half);
    rat_clear(&half);
    Expr* s = create_sin(create_poly_expr(poly_copy(h))), *c = create_cos(create_poly_expr(h));
    return create_div(s, c);
}

// F' = f at every point where A = c + d·x is in each quadrant (two periods) and f is real: the fixed points may miss
// a quadrant, and a point where F cannot be evaluated (an amplitude off the real line) fails rather than passing
static bool agrees_in_every_quadrant(const Expr* F, const Expr* f, const Polynomial* A) {
    enum { POINTS = 16 };
    double pts[POINTS];
    Rational c, d;
    rat_init(&c); rat_init(&d);
    poly_coeff(&c, A, 0); poly_coeff(&d, A, 1);
    double c0 = mpq_get_d(c.val), d0 = mpq_get_d(d.val);
    for (int k = 0; k < POINTS; k++) pts[k] = ((2 * k + 1) * 3.14159265358979 / 8 + 0.0123 - c0) / d0;   // A = (2k + 1)·π/8
    rat_clear(&c); rat_clear(&d);
    int real = 0;
    for (int k = 0; k < POINTS; k++) real += sqrt_real_at(f, pts[k]);
    return sqrt_agree_only(F, f, &(PointSet){ pts, POINTS, false, 1e6, 1e-6, 1 }) == real;
}

// whether a constant exponent (q, −q or p/q of constants) has denominator 2
static bool half_integer(const Expr* e) {
    if (e->type == EXPR_NEG) return half_integer(e->operand);
    if (e->type == EXPR_CONST) return mpz_cmp_ui(mpq_denref(e->constant.val), 2) == 0;
    if (e->type != EXPR_BINOP || e->binop.op != OP_DIV || e->binop.left->type != EXPR_CONST || e->binop.right->type != EXPR_CONST) return false;
    Rational q;
    rat_init(&q);
    bool ok = !rat_is_zero(&e->binop.right->constant);
    if (ok) rat_div(&q, &e->binop.left->constant, &e->binop.right->constant);
    ok = ok && mpz_cmp_ui(mpq_denref(q.val), 2) == 0;
    rat_clear(&q);
    return ok;
}

// sqrt(B) for a written root of f: sqrt(B) itself, or B^(k/2) with k odd; NULL otherwise
static Expr* written_root(const Expr* e) {
    if (e->type == EXPR_SQRT) return expr_copy(e);
    bool half = e->type == EXPR_BINOP && e->binop.op == OP_POW && half_integer(e->binop.right);
    return half ? create_sqrt(expr_copy(e->binop.left)) : NULL;
}

// whether w has the root already (by text)
static bool has_written(const WrittenRoots* w, const Expr* root) {
    char* text = expr_to_string(root);
    bool seen = false;
    for (int j = 0; j < w->n && !seen; j++) { char* o = expr_to_string(w->roots[j]); seen = strcmp(o, text) == 0; free(o); }
    free(text);
    return seen;
}

// the distinct square roots of f, with their radicands in t; false past MAX_WRITTEN or for a radicand not rational in t
static bool collect_written(const Expr* e, const Polynomial* A, WrittenRoots* w) {
    Expr* root = written_root(e);
    if (root) {
        if (has_written(w, root)) { free_expr(root); return true; }
        Expr* square = w->n < MAX_WRITTEN ? image_in_t(root->fn_arg, A) : NULL;
        if (!square) { free_expr(root); return false; }
        w->roots[w->n] = root; w->squares[w->n++] = square;
        return true;
    }
    if (e->type == EXPR_BINOP) return collect_written(e->binop.left, A, w) && collect_written(e->binop.right, A, w);
    if (e->type == EXPR_NEG) return collect_written(e->operand, A, w);
    return true;
}

// G (in t) with its algebraic part in sin A, cos A and f's own roots when that is shorter and differentiates back;
// NULL otherwise
static Expr* in_written_roots(const Expr* G, const Expr* f, const Polynomial* A, const Expr* plain) {
    WrittenRoots w = { .n = 0 };
    Expr* angle = create_poly_expr(poly_copy(A)), *tangent = half_tangent(A), *best = NULL;
    w.A = angle; w.tangent = tangent;
    if (collect_written(f, A, &w))
        for (int sign = 1; sign >= -1 && !best; sign -= 2) {
            Expr* F = answer_in_written_roots(G, &w, sign);
            if (F && elliptic_answer_cost(F) < elliptic_answer_cost(plain) && sqrt_agrees(F, f) && agrees_in_every_quadrant(F, f, A)) best = F;
            else if (F) free_expr(F);
        }
    for (int j = 0; j < w.n; j++) { free_expr(w.squares[j]); free_expr(w.roots[j]); }
    free_expr(angle); free_expr(tangent);
    return best;
}

Expr* integrate_trig_elliptic(const Expr* f, const char** why) {
    TrigArgs s = { NULL, false };
    scan_trig_args(f, &s);
    if (s.failed || !s.A) { if (s.A) free_polynomial(s.A); *why = "sin and cos of arguments that are not integer multiples of one linear argument"; return NULL; }
    Expr* image = image_in_t(f, s.A), *out = NULL;
    if (!image) *why = "x outside sin and cos beside a square root (not yet)";
    else {
        Rational d, two_over_d;
        rat_init(&d); rat_init(&two_over_d);
        poly_coeff(&d, s.A, 1);
        rat_set_si(&two_over_d, 2, 1); rat_div(&two_over_d, &two_over_d, &d);
        Expr* h = create_mul(image, create_rational_fn(poly_constant(&two_over_d), one_plus_square()));   // dx = 2/(d·(1 + t²)) dt
        Expr* G = integrate_elliptic(h, why);
        if (G) {
            Expr* T = half_tangent(s.A);
            Expr* back = expr_subst_x(G, T);
            out = fold_surd_products(expr_inverses_folded(back));      // atan(tan(A/2)) as A/2
            free_expr(back);
            free_expr(T);
            if (!sqrt_agrees(out, f) || !agrees_in_every_quadrant(out, f, s.A)) { free_expr(out); out = NULL; *why = "internal check failed: the half-angle elliptic integral does not differentiate back"; }
            Expr* shorter = out ? in_written_roots(G, f, s.A, out) : NULL;
            if (shorter) { free_expr(out); out = shorter; }
            free_expr(G);
        }
        free_expr(h);
        rat_clear(&d); rat_clear(&two_over_d);
    }
    free_polynomial(s.A);
    return out;
}
