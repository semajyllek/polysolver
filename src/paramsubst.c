// ∫ f dx with parameters when every exp, sin and cos argument is an integer multiple of one H = g·(p + q·x), x nowhere
// else, and the integrand is not a sum of exponentials (exp, sin or cos in a denominator: 1/(a + b·cos(c + d·x)),
// tan, sec, 1/(a + b·exp(c + d·x))). A substitution makes it a rational function of t over K, integrated by paramint.c
// with its cases, and t is put back:
//   exp only:   t = exp(H), exp(n·H) = t^n, dx = dt/(t·g·q)
//   sin, cos:   t = tan(H) when f is unchanged by H → H + π (cos H carried as a spare letter z = 1/sqrt(1 + t²), f even
//               in z, z² = 1/(1 + t²); sin(nH) + i·cos... from (1 + i·t)^n·z^n), dx = dt/((1 + t²)·g·q);
//               otherwise t = tan(H/2): cos(nH) + i·sin(nH) = (1 + i·t)^(2n)/(1 + t²)^n, dx = 2·dt/((1 + t²)·g·q).
// The answer holds between the poles of tan, like the univariate tan(H) and tan(H/2) answers (tanfield.c).
// With roots, an integrand odd in sin H takes u = cos H and one odd in cos H takes u = sin H (z, the other function, with
// z² = 1 − u², eliminated from the product of the rational factors and dx: cos(x)^5/(a + b·sin(x))^(3/2)).
// Roots of expressions in the functions (sqrt(a + b·tan(H)), (a + b·tan(H)²)^(3/2), sqrt(a + b·exp(H))) are kept as
// roots of their images in t under t = tan(H), exp(H) or tan(H/2), and the algebraic integral in t goes to paramroot.c
// (a linear radicand), paramquad.c (a quadratic one) or paramsqfree.c (ratios of quadratics under tan(H/2):
// a + a·sec(H) = 2a/(1 − t²)); roots that are all half-angle squares are left to paramhalf.c.
#include "paramint.h"
#include "answersimp.h"
#include "ellcollect.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_MULTIPLE = 12, MAX_POWER = 20 };             // the largest n in sin(n·H), and power of a subexpression

typedef enum { SUB_EXP, SUB_TAN, SUB_HALF, SUB_COS, SUB_SIN, SUB_COSH, SUB_SINH } SubKind;   // SUB_COS: u = cos H (z = sin H), SUB_SIN: u = sin H;
// SUB_COSH: u = cosh H (z = sinh H), SUB_SINH: u = sinh H (z = cosh H), exp(±H) = cosh H ± sinh H

// the arguments: every one is k·line with k rational; H = step·line
typedef struct {
    PFrac line;
    Rational step;
    bool has_line, has_exp, has_trig;
    const char* why;
} Arguments;

// --- the arguments ---

static bool is_function(const Expr* e) { return e->type == EXPR_EXP || e->type == EXPR_SIN || e->type == EXPR_COS; }

// a rational number in K (no letters), into *k
static bool rational_constant(const PFrac* p, Rational* k) {
    if (!mv_is_const(&p->num) || !mv_is_const(&p->den)) return false;
    if (p->num.n == 0) rat_set_si(k, 0, 1);
    else rat_div(k, &p->num.t[0].c, &p->den.t[0].c);
    return true;
}

// step ← gcd(step, k) over Q: gcd of numerators over lcm of denominators
static void rational_gcd(Rational* step, const Rational* k) {
    mpz_t n, d;
    mpz_inits(n, d, NULL);
    mpz_gcd(n, mpq_numref(step->val), mpq_numref(k->val));
    mpz_lcm(d, mpq_denref(step->val), mpq_denref(k->val));
    mpq_set_num(step->val, n);
    mpq_set_den(step->val, d);
    mpq_canonicalize(step->val);
    mpz_clears(n, d, NULL);
}

// one function's argument: linear in x, a rational multiple of the first one
static void add_argument(Arguments* A, const Expr* arg) {
    PFrac a, ratio;
    const char* why = NULL;
    if (!param_to_pfrac(arg, &a, &why)) { A->why = why; return; }
    bool linear = mv_degree(&a.num, 'x') == 1 && mv_degree(&a.den, 'x') <= 0;
    if (!linear) { pq_free(&a); A->why = "an argument that is not linear in x"; return; }
    if (!A->has_line) { A->line = a; A->has_line = true; rat_set_si(&A->step, 1, 1); return; }
    Rational k;
    rat_init(&k);
    bool multiple = pq_div(&a, &A->line, &ratio) && rational_constant(&ratio, &k) && !rat_is_zero(&k);
    if (multiple) { rat_abs(&k, &k); rational_gcd(&A->step, &k); pq_free(&ratio); }
    else { if (!pq_is_zero(&ratio)) pq_free(&ratio); A->why = "arguments that are not rational multiples of one another"; }
    rat_clear(&k);
    pq_free(&a);
}

// every function argument collected; x outside them, or another function, ends it
static void collect(Arguments* A, const Expr* e) {
    if (A->why) return;
    if (is_function(e)) {
        if (e->type == EXPR_EXP) A->has_exp = true;
        else A->has_trig = true;
        add_argument(A, e->fn_arg);
        return;
    }
    switch (e->type) {
        case EXPR_VAR: A->why = "x outside exp, sin and cos"; return;
        case EXPR_POLY: case EXPR_RATIONAL_FN: A->why = "x outside exp, sin and cos"; return;
        case EXPR_PFRAC: if (pq_has_x(e->pfrac)) A->why = "x outside exp, sin and cos"; return;
        case EXPR_BINOP: collect(A, e->binop.left); collect(A, e->binop.right); return;
        case EXPR_NEG: collect(A, e->operand); return;
        case EXPR_SQRT: collect(A, e->fn_arg); return;
        case EXPR_CONST: case EXPR_PARAM: return;
        default: A->why = "a function other than exp, sin and cos"; return;
    }
}

// --- the rational function of t ---

typedef struct {
    const Arguments* A;
    SubKind kind;
    char z;                         // the spare letter for cos H (SUB_TAN)
} Substitution;

// (1 + i·t)^m as its real and imaginary parts, polynomials in t (the x slot)
static void powers_of_1_plus_it(int m, MPoly* re, MPoly* im) {
    *re = mv_zero(); *im = mv_zero();
    mpz_t binomial;
    mpz_init(binomial);
    for (int j = 0; j <= m; j++) {
        mpz_bin_uiui(binomial, (unsigned long)m, (unsigned long)j);
        Rational c;
        rat_init(&c);
        mpq_set_z(c.val, binomial);
        if ((j / 2) % 2) rat_neg(&c, &c);                // i^j: 1, i, −1, −i
        MPoly one = mv_const(&c), t = mv_times_power(&one, 'x', j), sum = mv_add(j % 2 ? im : re, &t, 1);
        mv_free(j % 2 ? im : re); *(j % 2 ? im : re) = sum;
        mv_free(&one); mv_free(&t); rat_clear(&c);
    }
    mpz_clear(binomial);
}

// 1 + t², to the power k
static MPoly one_plus_t2(int k) {
    MPoly one = mv_const_si(1), t2 = mv_times_power(&one, 'x', 2), base = mv_add(&one, &t2, 1), p = mv_pow(&base, (unsigned)k);
    mv_free(&one); mv_free(&t2); mv_free(&base);
    return p;
}

// cos(nH) (cosine) or sin(nH) in t, n >= 0
static PFrac trig_multiple(const Substitution* S, int n, bool cosine) {
    MPoly re, im;
    powers_of_1_plus_it(S->kind == SUB_HALF ? 2 * n : n, &re, &im);
    MPoly part = cosine ? re : im;
    if (cosine) mv_free(&im); else mv_free(&re);
    PFrac out;
    if (S->kind == SUB_HALF) pq_make(part, one_plus_t2(n), &out);
    else {                                                // times z^n, z = cos H
        MPoly zl = mv_var(S->z), zn = mv_pow(&zl, (unsigned)n);
        out = pq_from_mp(mv_mul(&part, &zn));
        mv_free(&zl); mv_free(&zn); mv_free(&part);
    }
    return out;
}

// cos(nH) (cosine) or sin(nH) for u = cos H or sin H: Re or Im of (c + i·s)^n, one of c, s being u and the other z
static PFrac turn_multiple(const Substitution* S, int n, bool cosine) {
    MPoly u = mv_var('x'), z = mv_var(S->z), c = S->kind == SUB_COS ? u : z, sn = S->kind == SUB_COS ? z : u;
    MPoly re = mv_const_si(1), im = mv_zero();
    for (int k = 0; k < n; k++) {                         // (re + i·im)(c + i·s)
        MPoly rc = mv_mul(&re, &c), is = mv_mul(&im, &sn), rs = mv_mul(&re, &sn), ic = mv_mul(&im, &c);
        mv_free(&re); mv_free(&im);
        re = mv_add(&rc, &is, -1); im = mv_add(&rs, &ic, 1);
        mv_free(&rc); mv_free(&is); mv_free(&rs); mv_free(&ic);
    }
    mv_free(&u); mv_free(&z);
    if (cosine) { mv_free(&im); return pq_from_mp(re); }
    mv_free(&re);
    return pq_from_mp(im);
}

// the integer n with argument = n·H
static bool multiple_of(const Substitution* S, const Expr* arg, long* n) {
    PFrac a, ratio;
    const char* why = NULL;
    Rational k;
    rat_init(&k);
    bool ok = param_to_pfrac(arg, &a, &why) && pq_div(&a, &S->A->line, &ratio);
    if (ok) {
        ok = rational_constant(&ratio, &k);
        rat_div(&k, &k, &S->A->step);
        ok = ok && mpz_cmp_ui(mpq_denref(k.val), 1) == 0 && mpz_cmpabs_ui(mpq_numref(k.val), MAX_MULTIPLE) <= 0;
        if (ok) *n = mpz_get_si(mpq_numref(k.val));
        pq_free(&ratio); pq_free(&a);
    }
    rat_clear(&k);
    return ok;
}

// whether the substitution is u = cosh H or sinh H
static bool is_hyperbolic(const Substitution* S) { return S->kind == SUB_COSH || S->kind == SUB_SINH; }

// exp(nH) = (cosh H + sinh H)^n, exp(−nH) = (cosh H − sinh H)^n, one of cosh, sinh being u and the other z
static PFrac hyperbolic_power(const Substitution* S, long n) {
    MPoly u = mv_var('x'), z = mv_var(S->z), c = S->kind == SUB_COSH ? u : z, s = S->kind == SUB_COSH ? z : u;
    MPoly base = mv_add(&c, &s, n >= 0 ? 1 : -1), power = mv_pow(&base, (unsigned)labs(n));
    mv_free(&u); mv_free(&z); mv_free(&base);
    return pq_from_mp(power);
}

// a function node in t: exp(nH) = t^n; sin and cos of nH (sin(−nH) = −sin(nH))
static bool function_in_t(const Substitution* S, const Expr* e, PFrac* out) {
    long n = 0;
    if (!multiple_of(S, e->fn_arg, &n)) return false;
    if (e->type == EXPR_EXP && is_hyperbolic(S)) { *out = hyperbolic_power(S, n); return true; }
    if (e->type == EXPR_EXP) {
        MPoly one = mv_const_si(1);
        PFrac tn = pq_from_mp(mv_times_power(&one, 'x', (int)labs(n)));
        mv_free(&one);
        if (n >= 0) { *out = tn; return true; }
        PFrac unit = pq_const_si(1);
        bool ok = pq_div(&unit, &tn, out);
        pq_free(&unit); pq_free(&tn);
        return ok;
    }
    *out = S->kind == SUB_COS || S->kind == SUB_SIN ? turn_multiple(S, (int)labs(n), e->type == EXPR_COS) : trig_multiple(S, (int)labs(n), e->type == EXPR_COS);
    if (n < 0 && e->type == EXPR_SIN) { PFrac zero = pq_const_si(0), neg = pq_add(&zero, out, -1); pq_free(&zero); pq_free(out); *out = neg; }
    return true;
}

static bool in_t(const Substitution* S, const Expr* e, PFrac* out);

// l op r in K(t)
static bool binop_in_t(const Substitution* S, const Expr* e, PFrac* out) {
    PFrac l, r;
    const char* why = NULL;
    if (!in_t(S, e->binop.left, &l)) return false;
    if (e->binop.op == OP_POW) {                          // an integer exponent free of x
        PFrac k;
        bool ok = param_to_pfrac(e->binop.right, &k, &why);
        bool integer = ok && mv_is_const(&k.num) && mv_is_const(&k.den) && (k.num.n == 0 || mpz_cmp_ui(mpq_denref(k.num.t[0].c.val), 1) == 0);
        long n = integer && k.num.n ? mpz_get_si(mpq_numref(k.num.t[0].c.val)) : 0;
        if (ok) pq_free(&k);
        ok = integer && labs(n) <= MAX_POWER && pq_pow(&l, n, out);
        pq_free(&l);
        return ok;
    }
    if (!in_t(S, e->binop.right, &r)) { pq_free(&l); return false; }
    bool ok = true;
    switch (e->binop.op) {
        case OP_ADD: *out = pq_add(&l, &r, 1); break;
        case OP_SUB: *out = pq_add(&l, &r, -1); break;
        case OP_MUL: *out = pq_mul(&l, &r); break;
        case OP_DIV: ok = pq_div(&l, &r, out); break;
        case OP_POW: break;
    }
    pq_free(&l); pq_free(&r);
    return ok;
}

static bool in_t(const Substitution* S, const Expr* e, PFrac* out) {
    const char* why = NULL;
    if (is_function(e)) return function_in_t(S, e, out);
    if (e->type == EXPR_BINOP) return binop_in_t(S, e, out);
    if (e->type == EXPR_NEG) {
        PFrac inner, zero = pq_const_si(0);
        bool ok = in_t(S, e->operand, &inner);
        if (ok) { *out = pq_add(&zero, &inner, -1); pq_free(&inner); }
        pq_free(&zero);
        return ok;
    }
    return param_to_pfrac(e, out, &why);                  // free of x and of functions
}

// f(t, z) with z² = 1/(1 + t²): false unless every power of z is even in both numerator and denominator
static bool without_z(const PFrac* f, char z, PFrac* out) {
    const MPoly* parts[2] = { &f->num, &f->den };
    MPoly made[2];
    int half[2];
    for (int p = 0; p < 2; p++) {
        int d = mv_degree(parts[p], z);
        half[p] = d / 2;
        made[p] = mv_zero();
        for (int k = 0; k <= d; k++) {
            MPoly c = mv_coeff(parts[p], z, k);
            if (k % 2 && !mv_is_zero(&c)) { mv_free(&c); for (int q = 0; q <= p; q++) mv_free(&made[q]); return false; }
            if (k % 2 == 0 && !mv_is_zero(&c)) {          // z^k → (1 + t²)^(half − k/2) over (1 + t²)^half
                MPoly w = one_plus_t2(half[p] - k / 2), t = mv_mul(&c, &w), s = mv_add(&made[p], &t, 1);
                mv_free(&made[p]); made[p] = s;
                mv_free(&w); mv_free(&t);
            }
            mv_free(&c);
        }
    }
    MPoly up = one_plus_t2(half[1] - half[0] > 0 ? half[1] - half[0] : 0), down = one_plus_t2(half[0] - half[1] > 0 ? half[0] - half[1] : 0);
    MPoly num = mv_mul(&made[0], &up), den = mv_mul(&made[1], &down);
    mv_free(&made[0]); mv_free(&made[1]); mv_free(&up); mv_free(&down);
    return pq_make(num, den, out);
}

// --- with roots: an expression in t whose roots are of fractions in t (for paramroot.c and paramquad.c) ---

// a root-free subtree as a fraction in t: even in z for tan(H)
static bool rational_in_t(const Substitution* S, const Expr* e, PFrac* out) {
    PFrac f;
    if (!in_t(S, e, &f)) return false;
    if (S->kind != SUB_TAN) { *out = f; return true; }
    bool even = without_z(&f, S->z, out);
    pq_free(&f);
    return even;
}

// a root node: sqrt(B), or B^r with r a constant that is not an integer
static bool is_root_node(const Expr* e) {
    if (e->type == EXPR_SQRT) return true;
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW) return false;
    PFrac r;
    const char* why = NULL;
    if (!param_to_pfrac(e->binop.right, &r, &why)) return false;
    bool fraction = mv_is_const(&r.num) && mv_is_const(&r.den) && r.num.n == 1 && mpz_cmp_ui(mpq_denref(r.num.t[0].c.val), 1) != 0;
    pq_free(&r);
    return fraction;
}

// e in t with its roots kept: the roots' bases and the root-free subtrees as fractions in t; NULL when a part does not
// convert
static Expr* expr_in_t(const Substitution* S, const Expr* e) {
    PFrac f;
    if (!param_has_root(e)) return rational_in_t(S, e, &f) ? param_expr(f) : NULL;
    if (is_root_node(e)) {
        const Expr* base = e->type == EXPR_SQRT ? e->fn_arg : e->binop.left;
        if (param_has_root(base) || !rational_in_t(S, base, &f)) return NULL;
        return e->type == EXPR_SQRT ? create_sqrt(param_expr(f)) : create_binop_expr(OP_POW, param_expr(f), expr_copy(e->binop.right));
    }
    if (e->type == EXPR_NEG) { Expr* inner = expr_in_t(S, e->operand); return inner ? create_neg(inner) : NULL; }
    if (e->type != EXPR_BINOP) return NULL;
    Expr* l = expr_in_t(S, e->binop.left);
    if (!l) return NULL;
    Expr* r = expr_in_t(S, e->binop.right);
    if (!r) { free_expr(l); return NULL; }
    return create_binop_expr(e->binop.op, l, r);
}

// dH/dx = g·q, an element of K
static PFrac slope(const Arguments* A) {
    PFrac q = pq_derivative(&A->line, 'x'), g = pq_from_mp(mv_const(&A->step)), out = pq_mul(&q, &g);
    pq_free(&q); pq_free(&g);
    return out;
}

// dx/dt: 1/(t·g·q) for t = exp(H), 1/((1 + t²)·g·q) for tan(H), 2/((1 + t²)·g·q) for tan(H/2)
static PFrac dx_dt(const Substitution* S) {
    if (S->kind == SUB_COS || S->kind == SUB_SIN || is_hyperbolic(S)) {   // du = ∓z·H' dx (du = z·H' dx for cosh, sinh)
        PFrac dh = slope(S->A), z = pq_from_mp(mv_var(S->z)), denom = pq_mul(&dh, &z), num = pq_const_si(S->kind == SUB_COS ? -1 : 1), out;
        pq_div(&num, &denom, &out);
        pq_free(&dh); pq_free(&z); pq_free(&denom); pq_free(&num);
        return out;
    }
    PFrac dh = slope(S->A), w, denom, out, num = pq_const_si(S->kind == SUB_HALF ? 2 : 1);
    MPoly one = mv_const_si(1);
    w = S->kind == SUB_EXP ? pq_from_mp(mv_times_power(&one, 'x', 1)) : pq_from_mp(one_plus_t2(1));
    denom = pq_mul(&dh, &w);
    pq_div(&num, &denom, &out);
    pq_free(&dh); pq_free(&w); pq_free(&denom); pq_free(&num); mv_free(&one);
    return out;
}

// --- putting t back ---

// H = g·line as an expression in x
static Expr* h_expr(const Arguments* A, int halves) {
    PFrac g = pq_from_mp(mv_const(&A->step)), h = pq_mul(&A->line, &g), two = pq_const_si(halves), out;
    pq_div(&h, &two, &out);
    pq_free(&g); pq_free(&h); pq_free(&two);
    return param_expr(out);
}

// t as an expression in x: exp(H), tan(H) or tan(H/2) (written sin/cos, printed as tan)
static Expr* t_expr(const Substitution* S) {
    if (S->kind == SUB_EXP) return create_exp(h_expr(S->A, 1));
    if (S->kind == SUB_COS) return create_cos(h_expr(S->A, 1));
    if (S->kind == SUB_SIN) return create_sin(h_expr(S->A, 1));
    if (is_hyperbolic(S)) {                               // (exp(H) ± exp(−H))/2
        Expr* plus = create_exp(h_expr(S->A, 1)), *minus = create_exp(create_neg(h_expr(S->A, 1)));
        Expr* both = S->kind == SUB_COSH ? create_add(plus, minus) : create_sub(plus, minus);
        return create_div(both, create_const(2));
    }
    int halves = S->kind == SUB_HALF ? 2 : 1;
    return create_div(create_sin(h_expr(S->A, halves)), create_cos(h_expr(S->A, halves)));
}

// every answer of r with t put back
static void put_back(ParamIntegral* r, const Expr* t) {
    for (int i = 0; i < r->n_cases; i++) {
        Expr* back = param_subst_x(r->cases[i].answer, t), *tidy = expr_inverses_folded(back);
        free_expr(r->cases[i].answer); free_expr(back);
        r->cases[i].answer = tidy;
    }
}

// u² − 1 for u = cos H, sin H, cosh H (−sin², −cos², sinh²), u² + 1 for sinh H (cosh²): w and its sign as a square
static MPoly square_of_other(const Substitution* S, int* sign) {
    MPoly u = mv_var('x'), one = mv_const_si(1), out;
    MPoly u2 = mv_mul(&u, &u);
    out = mv_add(&u2, &one, S->kind == SUB_SINH ? 1 : -1);
    *sign = S->kind == SUB_COS || S->kind == SUB_SIN ? -1 : 1;
    mv_free(&u); mv_free(&u2); mv_free(&one);
    return out;
}

// how often w divides p, p divided by it in place
static int divide_out(MPoly* p, const MPoly* w) {
    int k = 0;
    MPoly q;
    while (!mv_is_zero(p) && mv_divexact(p, w, &q)) { mv_free(p); *p = q; k++; }
    return k;
}

// whether u² ∓ 1 divides r's numerator or denominator
static bool has_other_square(const PFrac* r, const Substitution* S) {
    int sign;
    MPoly w = square_of_other(S, &sign), q;
    bool found = false;
    for (int side = 0; side < 2 && !found; side++) {
        const MPoly* p = side ? &r->den : &r->num;
        if (!mv_is_const(p) && mv_divexact(p, &w, &q)) { found = true; mv_free(&q); }
    }
    mv_free(&w);
    return found;
}

// the other function (sin H for u = cos H, ...)
static Expr* other_function(const Substitution* S) {
    Expr* h = h_expr(S->A, 1);
    switch (S->kind) {
        case SUB_COS: return create_sin(h);
        case SUB_SIN: return create_cos(h);
        default: {                                       // cosh, sinh as exponentials
            Expr* plus = create_exp(h), *minus = create_exp(create_neg(expr_copy(h)));
            return create_div(S->kind == SUB_COSH ? create_sub(plus, minus) : create_add(plus, minus), create_const(2));
        }
    }
}

// r with t put back
static Expr* back_in_x(const PFrac* r, const Expr* t) {
    PFrac* copy = malloc(sizeof(PFrac));
    *copy = pq_copy(r);
    Expr* body = create_pfrac(copy), *back = param_subst_x(body, t);
    free_expr(body);
    return back;
}

// one side (a numerator or denominator) with t put back
static Expr* side_back(const MPoly* p, const Expr* t) {
    PFrac r = pq_from_mp(mv_copy(p));
    Expr* out = back_in_x(&r, t);
    pq_free(&r);
    return out;
}

// r = N/D in u with t put back, the factors w = u² ∓ 1 of N and D written as powers of the other function z (w = ±z²)
static Expr* rational_back(const PFrac* r, const Substitution* S, const Expr* t) {
    int sign;
    MPoly w = square_of_other(S, &sign), num = mv_copy(&r->num), den = mv_copy(&r->den);
    int m = divide_out(&num, &w) - divide_out(&den, &w);
    mv_free(&w);
    PFrac rest;
    pq_make(num, den, &rest);
    if (m == 0) { Expr* out = back_in_x(&rest, t); pq_free(&rest); return out; }
    Expr* top = side_back(&rest.num, t), *bottom = mv_is_const(&rest.den) ? NULL : side_back(&rest.den, t);
    pq_free(&rest);
    Expr* z = create_pow(other_function(S), create_const(2 * (m < 0 ? -m : m)));
    if (m > 0) top = create_mul(top, z);
    else bottom = bottom ? create_mul(bottom, z) : z;   // N/(D·z^(2|m|)): -sin(f*x)/(f*cos(f*x)^2)
    Expr* out = bottom ? create_div(top, bottom) : top;
    return sign < 0 && (m % 2 != 0) ? create_neg(out) : out;
}

// ln|r| with t put back: the factors w = ±z² of r as 2·m·ln|z|, the rest ln|r'|
static Expr* log_back(const PFrac* r, const Substitution* S, const Expr* t) {
    int sign;
    MPoly w = square_of_other(S, &sign), num = mv_copy(&r->num), den = mv_copy(&r->den);
    int m = divide_out(&num, &w) - divide_out(&den, &w);
    mv_free(&w);
    PFrac* rest = malloc(sizeof(PFrac));
    pq_make(num, den, rest);
    bool unit = !pq_has_x(rest);                        // ln of a constant: dropped
    Expr* body = create_pfrac(rest), *out = NULL;
    if (!unit) { Expr* back = param_subst_x(body, t); out = create_ln(back); }
    free_expr(body);
    if (m == 0) return out ? out : create_const(0);
    Expr* z = create_mul(create_const(2 * m), create_ln(other_function(S)));
    return out ? create_add(out, z) : z;
}

// an answer in u with t put back, its rational nodes through rational_back
static Expr* answer_back(const Expr* e, const Substitution* S, const Expr* t) {
    PFrac r;
    const char* why = NULL;
    if (param_to_pfrac(e, &r, &why)) {                  // a rational subtree with a factor u² ∓ 1: one fraction
        Expr* out = has_other_square(&r, S) ? rational_back(&r, S, t) : NULL;
        pq_free(&r);
        if (out) return out;
        Expr* back = param_subst_x(e, t);               // else as the integrator wrote it (its factored denominators)
        return back;
    }
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, answer_back(e->binop.left, S, t), answer_back(e->binop.right, S, t));
    if (e->type == EXPR_NEG) return create_neg(answer_back(e->operand, S, t));
    if (e->type == EXPR_LN && param_to_pfrac(e->ln_arg, &r, &why)) {
        Expr* out = has_other_square(&r, S) ? log_back(&r, S, t) : NULL;
        pq_free(&r);
        if (out) return out;
    }
    Expr* back = param_subst_x(e, t), *tidy = expr_inverses_folded(back);
    free_expr(back);
    return tidy;
}

// every answer of r in u with t put back, u² ∓ 1 as the other function squared
static void put_back_in_u(ParamIntegral* r, const Substitution* S, const Expr* t) {
    if (is_hyperbolic(S)) { put_back(r, t); return; }  // cosh² as exponentials is no shorter
    for (int i = 0; i < r->n_cases; i++) {
        Expr* back = answer_back(r->cases[i].answer, S, t);
        free_expr(r->cases[i].answer);
        r->cases[i].answer = back;
    }
}

// --- the substitution ---

// f·dx/dt in t for the substitution, false when some part does not convert (or f is not even for tan(H))
static bool integrand_in_t(const Substitution* S, const Expr* e, PFrac* out) {
    PFrac f, g, d;
    if (!in_t(S, e, &f)) return false;
    if (S->kind == SUB_TAN) {
        bool even = without_z(&f, S->z, &g);
        pq_free(&f);
        if (!even) return false;
        f = g;
    }
    d = dx_dt(S);
    *out = pq_mul(&f, &d);
    pq_free(&f); pq_free(&d);
    return true;
}

// e·(h/h): h a factor the rational integrator splits denominators along (param_hints reads quotients' operands)
static Expr* with_hint(Expr* e, PFrac h) {
    if (!pq_has_x(&h)) { pq_free(&h); return e; }
    PFrac* top = malloc(sizeof(PFrac)), *bottom = malloc(sizeof(PFrac));
    *top = pq_copy(&h); *bottom = h;
    return create_mul(e, create_div(create_pfrac(top), create_pfrac(bottom)));
}

Expr* param_with_hint(Expr* e, const PFrac* h) { return with_hint(e, pq_copy(h)); }

// the images in t of the quotients' divisors and the powers' bases of e, as hints on f
static Expr* hinted(const Substitution* S, const Expr* e, Expr* f) {
    if (e->type == EXPR_NEG) return hinted(S, e->operand, f);
    if (e->type != EXPR_BINOP) return f;
    PFrac p;
    const Expr* divisor = e->binop.op == OP_DIV ? e->binop.right : e->binop.op == OP_POW ? e->binop.left : NULL;
    if (divisor && in_t(S, divisor, &p)) {
        f = with_hint(f, pq_from_mp(mv_copy(&p.num)));
        f = with_hint(f, pq_from_mp(mv_copy(&p.den)));
        pq_free(&p);
    }
    f = hinted(S, e->binop.left, f);
    return e->binop.op == OP_POW ? f : hinted(S, e->binop.right, f);
}

// the integrand and the assumptions
typedef struct {
    const Expr* e;
    const ParamAssumptions* assume;
} Problem;

// the rational integral in t, put back; false with out->reason
// e with every root replaced by 1
static Expr* roots_as_one(const Expr* e) {
    if (is_root_node(e)) return create_const(1);
    if (e->type == EXPR_NEG) return create_neg(roots_as_one(e->operand));
    if (e->type != EXPR_BINOP) return expr_copy(e);
    return create_binop_expr(e->binop.op, roots_as_one(e->binop.left), roots_as_one(e->binop.right));
}

// whether every root's base in t is an even quadratic (no t term) or free of parameters (the quartics then split over Q)
static bool even_radicands(const Substitution* S, const Expr* e) {
    if (is_root_node(e)) {
        PFrac b;
        if (!rational_in_t(S, e->type == EXPR_SQRT ? e->fn_arg : e->binop.left, &b)) return false;
        MPoly mid = mv_coeff(&b.num, 'x', 1);
        bool even = !pq_has_params(&b) || (mv_degree(&b.num, 'x') == 2 && mv_degree(&b.den, 'x') <= 0 && mv_is_zero(&mid));
        mv_free(&mid); pq_free(&b);
        return even;
    }
    if (e->type == EXPR_NEG) return even_radicands(S, e->operand);
    return e->type != EXPR_BINOP || (even_radicands(S, e->binop.left) && even_radicands(S, e->binop.right));
}

// whether p (in t) is a monomial c·t^k (a constant included)
static bool t_monomial(const MPoly* p) {
    int n = mv_degree(p, 'x');
    MPoly top = mv_coeff(p, 'x', n), power = mv_times_power(&top, 'x', n), lower = mv_add(p, &power, -1);
    bool monomial = mv_is_zero(&lower);
    mv_free(&top); mv_free(&power); mv_free(&lower);
    return monomial;
}

// whether p (in t) is linear, a monomial, or an even quadratic (no t term)
static bool light_numerator(const MPoly* p) {
    MPoly mid = mv_coeff(p, 'x', 1);
    bool light = mv_degree(p, 'x') <= 1 || t_monomial(p) || (mv_degree(p, 'x') == 2 && mv_is_zero(&mid));
    mv_free(&mid);
    return light;
}

// whether p is a monomial in t or an even quadratic that 1 + t² does not divide (κ/(1 + t²) is cos²: paramhalf.c's)
static bool light_denominator(const MPoly* p) {
    if (t_monomial(p)) return true;
    MPoly w = one_plus_t2(1), q;
    bool divides = mv_divexact(p, &w, &q);
    if (divides) mv_free(&q);
    mv_free(&w);
    return !divides && light_numerator(p);
}

// whether some radicand with parameters is outside the forms the root paths finish quickly: N/D with N linear, a
// monomial or an even quadratic, D a monomial or an even quadratic but 1 + t² (a + b·t, b·t³, a + b/t², c·t²/(1 − t²))
static bool general_radicands(const Substitution* S, const Expr* e) {
    if (is_root_node(e)) {
        PFrac b;
        if (!rational_in_t(S, e->type == EXPR_SQRT ? e->fn_arg : e->binop.left, &b)) return true;
        bool general = pq_has_params(&b) && !(light_numerator(&b.num) && light_denominator(&b.den));
        pq_free(&b);
        return general;
    }
    if (e->type == EXPR_NEG) return general_radicands(S, e->operand);
    return e->type == EXPR_BINOP && (general_radicands(S, e->binop.left) || general_radicands(S, e->binop.right));
}

// whether a root node's exponent is negative (B^(-1/2))
static bool negative_root(const Expr* e) {
    PFrac r;
    const char* why = NULL;
    if (e->type != EXPR_BINOP || !param_to_pfrac(e->binop.right, &r, &why)) return false;
    bool negative = r.num.n == 1 && mpq_sgn(r.num.t[0].c.val) < 0;
    pq_free(&r);
    return negative;
}

// whether a root of e stands in a denominator (under a division's right side or to a negative power)
static bool root_below(const Expr* e, bool below) {
    if (is_root_node(e)) return below != negative_root(e);
    if (e->type == EXPR_NEG) return root_below(e->operand, below);
    if (e->type != EXPR_BINOP) return false;
    return root_below(e->binop.left, below) || root_below(e->binop.right, e->binop.op == OP_DIV ? !below : below);
}

// the degree in t of den with every factor 1 + t² taken out; -1 when there is none
static int degree_beside_one_plus_t2(MPoly den) {
    MPoly w = one_plus_t2(1), q;
    int taken = 0;
    while (mv_divexact(&den, &w, &q)) { mv_free(&den); den = q; taken++; }
    int rest = taken ? mv_degree(&den, 'x') : -1;
    mv_free(&w); mv_free(&den);
    return rest;
}

// the number of parameters in e
static int letter_count(const Expr* e) {
    bool used[26] = { false };
    param_letters_in(e, used);
    int n = 0;
    for (int k = 0; k < 26; k++) n += used[k];
    return n;
}

// tan(H) with 1 + t² left in the denominator and a radicand with parameters that is not an even quadratic: the root paths
// meet a quartic over K(sqrt(a² + b²)) (sqrt(a + b·tan) needs sqrt(a ± i·b)). They finish in well under a second for a
// linear radicand (or a + b/t²); refused at once, as they run for minutes, are a general quadratic radicand, and a
// denominator of degree >= 3 beside 1 + t² (a root below counted as one more) with 8 parameters or more
static bool hopeless(const Substitution* S, const Expr* e) {
    if (S->kind != SUB_TAN || even_radicands(S, e)) return false;
    if (general_radicands(S, e)) return true;
    if (letter_count(e) < 8) return false;
    Expr* plain = roots_as_one(e);
    PFrac f, d = dx_dt(S);
    bool converted = rational_in_t(S, plain, &f);
    free_expr(plain);
    int rest = -1;
    if (converted) {
        PFrac g = pq_mul(&f, &d);
        rest = degree_beside_one_plus_t2(mv_copy(&g.den));
        pq_free(&g); pq_free(&f);
    }
    pq_free(&d);
    return rest >= 0 && rest + (root_below(e, false) ? 1 : 0) >= 3;
}

// --- u = cos H or sin H with roots: a product of rational factors and roots, z = the other function eliminated ---

// f(u, z) with z² = 1 − u²: false unless numerator and denominator are both even or both odd in z
static bool without_z_square(const Substitution* S, const PFrac* f, PFrac* out) {
    char z = S->z;
    PFrac g = pq_copy(f);
    if (mv_degree(&g.num, z) % 2 == 1 || mv_degree(&g.den, z) % 2 == 1) {   // odd over odd: both times z
        MPoly zl = mv_var(z), n = mv_mul(&g.num, &zl), d = mv_mul(&g.den, &zl);
        mv_free(&zl); pq_free(&g);
        g = (PFrac){ n, d };
    }
    MPoly u = mv_var('x'), u2 = mv_mul(&u, &u), one = mv_const_si(1), parts[2];
    MPoly w = S->kind == SUB_COSH ? mv_add(&u2, &one, -1) : mv_add(&one, &u2, S->kind == SUB_SINH ? 1 : -1);   // z²
    const MPoly* in[2] = { &g.num, &g.den };
    bool ok = true;
    for (int p = 0; p < 2; p++) {                         // z^(2j) → (1 − u²)^j
        parts[p] = mv_zero();
        for (int k = 0; k <= mv_degree(in[p], z); k++) {
            MPoly c = mv_coeff(in[p], z, k);
            if (k % 2 && !mv_is_zero(&c)) ok = false;
            if (k % 2 == 0 && !mv_is_zero(&c)) { MPoly wk = mv_pow(&w, (unsigned)(k / 2)), t = mv_mul(&c, &wk), s2 = mv_add(&parts[p], &t, 1); mv_free(&parts[p]); parts[p] = s2; mv_free(&wk); mv_free(&t); }
            mv_free(&c);
        }
    }
    if (ok) ok = pq_make(parts[0], parts[1], out);
    else { mv_free(&parts[0]); mv_free(&parts[1]); }
    mv_free(&u); mv_free(&u2); mv_free(&one); mv_free(&w); pq_free(&g);
    return ok;
}

// the product being built: rational factors with z, and the roots of bases in u
typedef struct {
    PFrac rational;
    Expr* roots;                // NULL for none
    bool failed;
} Product;

static void product_in_u(const Substitution* S, const Expr* e, long power, Product* p);

// a root node to the power: base(u)^(r·power), the base even in z
static void root_factor(const Substitution* S, const Expr* e, long power, Product* p) {
    const Expr* base = e->type == EXPR_SQRT ? e->fn_arg : e->binop.left;
    PFrac with_z, b;
    if (param_has_root(base) || !in_t(S, base, &with_z)) { p->failed = true; return; }
    bool even = without_z_square(S, &with_z, &b);
    pq_free(&with_z);
    if (!even) { p->failed = true; return; }
    Expr* exponent = e->type == EXPR_SQRT ? create_div(create_const(power), create_const(2)) : create_mul(expr_copy(e->binop.right), create_const(power));
    Expr* factor = create_binop_expr(OP_POW, param_expr(b), exponent);
    p->roots = p->roots ? create_mul(p->roots, factor) : factor;
}

// a root-free factor to the power, into the rational part
static void rational_factor(const Substitution* S, const Expr* e, long power, Product* p) {
    PFrac f, fp, next;
    if (!in_t(S, e, &f)) { p->failed = true; return; }
    bool ok = pq_pow(&f, power, &fp);
    pq_free(&f);
    if (!ok) { p->failed = true; return; }
    next = pq_mul(&p->rational, &fp);
    pq_free(&fp); pq_free(&p->rational);
    p->rational = next;
}

// an integer exponent of e (a power node), into *k
static bool integer_power(const Expr* e, long* k) {
    PFrac r;
    const char* why = NULL;
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW || !param_to_pfrac(e->binop.right, &r, &why)) return false;
    bool ok = mv_is_const(&r.num) && mv_is_const(&r.den) && r.num.n == 1 && mpz_cmp_ui(mpq_denref(r.num.t[0].c.val), 1) == 0 && rat_is_one(&r.den.t[0].c);
    if (ok) *k = mpz_get_si(mpq_numref(r.num.t[0].c.val));
    pq_free(&r);
    return ok && labs(*k) <= MAX_POWER;
}

// e to the power as factors of the product: products, quotients and integer powers taken apart
static void product_in_u(const Substitution* S, const Expr* e, long power, Product* p) {
    long k;
    if (p->failed) return;
    if (!param_has_root(e)) { rational_factor(S, e, power, p); return; }
    if (is_root_node(e)) { root_factor(S, e, power, p); return; }
    if (e->type == EXPR_NEG) { PFrac m = pq_const_si(-1); rational_factor(S, &(Expr){ .type = EXPR_PFRAC, .pfrac = &m }, power, p); pq_free(&m); product_in_u(S, e->operand, power, p); return; }
    if (integer_power(e, &k)) { product_in_u(S, e->binop.left, power * k, p); return; }
    if (e->type != EXPR_BINOP || (e->binop.op != OP_MUL && e->binop.op != OP_DIV)) { p->failed = true; return; }
    product_in_u(S, e->binop.left, power, p);
    product_in_u(S, e->binop.right, e->binop.op == OP_DIV ? -power : power, p);
}

// a divisor's image in u as hints on f: its factors one by one (products and integer powers split), those even in z
static Expr* divisor_hints(const Substitution* S, const Expr* d, Expr* f) {
    long k;
    if (d->type == EXPR_BINOP && (d->binop.op == OP_MUL || d->binop.op == OP_DIV))
        return divisor_hints(S, d->binop.right, divisor_hints(S, d->binop.left, f));
    if (integer_power(d, &k)) return divisor_hints(S, d->binop.left, f);
    PFrac with_z, p;
    if (param_has_root(d) || !in_t(S, d, &with_z)) return f;
    if (without_z_square(S, &with_z, &p)) {
        f = with_hint(f, pq_from_mp(mv_copy(&p.num)));
        f = with_hint(f, pq_from_mp(mv_copy(&p.den)));
        pq_free(&p);
    }
    pq_free(&with_z);
    return f;
}

// the images in u of the quotients' divisors and the powers' bases of e, as hints on f
// (csc/(a − b·sin⁴) splits along a − b·(1 − u²)²)
static Expr* hinted_in_u(const Substitution* S, const Expr* e, Expr* f) {
    if (e->type == EXPR_NEG) return hinted_in_u(S, e->operand, f);
    if (e->type != EXPR_BINOP) return f;
    const Expr* divisor = e->binop.op == OP_DIV ? e->binop.right : e->binop.op == OP_POW ? e->binop.left : NULL;
    if (divisor) f = divisor_hints(S, divisor, f);
    f = hinted_in_u(S, e->binop.left, f);
    return e->binop.op == OP_POW ? f : hinted_in_u(S, e->binop.right, f);
}

// f·dx/du for u = cos H or sin H as rational(u)·Π roots; NULL when f is not such a product
static Expr* integrand_in_u(const Substitution* S, const Expr* e) {
    Product p = { pq_const_si(1), NULL, false };
    product_in_u(S, e, 1, &p);
    PFrac d = dx_dt(S), times = pq_mul(&p.rational, &d), r;
    bool ok = !p.failed && without_z_square(S, &times, &r);    // the whole rational part even in z
    pq_free(&d); pq_free(&times); pq_free(&p.rational);
    if (!ok) { if (p.roots) free_expr(p.roots); return NULL; }
    Expr* rational = hinted_in_u(S, e, param_expr(r));
    return p.roots ? create_mul(rational, p.roots) : rational;
}

// whether the substitution is u = cos H, sin H, cosh H or sinh H
static bool u_kind(const Substitution* S) { return S->kind == SUB_COS || S->kind == SUB_SIN || is_hyperbolic(S); }

// u = cos H .. sinh H: the integrand built with dx, odd in the other function
static bool substituted_in_u(const Substitution* S, const Problem* pr, ParamIntegral* out) {
    Expr* g = integrand_in_u(S, pr->e);
    if (!g) { out->reason = "the integrand is not odd in sin or cos"; return false; }
    bool ok = integrate_params_generic(g, pr->assume, out);
    free_expr(g);
    if (ok) { Expr* t = t_expr(S); put_back_in_u(out, S, t); free_expr(t); }
    return ok;
}

// with roots: f(t)·dx/dt as an expression, integrated by the router (a root of a linear or quadratic fraction in t)
static bool substituted_roots(const Substitution* S, const Problem* pr, ParamIntegral* out) {
    if (hopeless(S, pr->e)) { out->reason = "a root of a general quadratic in tan, or over a denominator of degree 3 or more, with 1 + tan^2 left over (it needs sqrt(a + i*b))"; return false; }
    if (u_kind(S)) return substituted_in_u(S, pr, out);
    if (S->kind == SUB_HALF && param_half_angle_roots(pr->e)) { out->reason = "roots of half-angle squares (their own route)"; return false; }
    Expr* f = expr_in_t(S, pr->e);                      // tan(H/2): radicands ratios of quadratics, normalized by paramsqfree.c
    if (!f) { out->reason = "a root of an expression in exp, sin and cos that t = exp(H) or tan(H) does not make algebraic"; return false; }
    Expr* integrand = create_mul(f, param_expr(dx_dt(S)));
    bool ok = integrate_params_generic(integrand, pr->assume, out);
    free_expr(integrand);
    if (ok) { Expr* t = t_expr(S); put_back(out, t); free_expr(t); }
    return ok;
}

static bool substituted(const Substitution* S, const Problem* pr, ParamIntegral* out) {
    const Expr* e = pr->e;
    const ParamAssumptions* assume = pr->assume;
    if (u_kind(S) && !param_has_root(e)) return substituted_in_u(S, pr, out);
    if (param_has_root(e)) return substituted_roots(S, pr, out);
    PFrac* f = malloc(sizeof(PFrac));
    if (!integrand_in_t(S, e, f)) { free(f); out->reason = "the substitution does not apply"; return false; }
    Expr* rational = hinted(S, e, create_pfrac(f));
    if (S->kind != SUB_EXP) rational = with_hint(rational, pq_from_mp(one_plus_t2(1)));
    bool ok = integrate_params_generic(rational, assume, out);
    free_expr(rational);
    if (ok) { Expr* t = t_expr(S); put_back(out, t); free_expr(t); }
    return ok;
}

// without roots, after t = tan(H), tan(H/2) or exp(H) refuse: u = cos H, sin H (or cosh H, sinh H) for an integrand odd
// in the other function, where the denominator in t has degree >= 3 but one in u is a binomial or an even quartic
// (sin^5/(a − b·sin^4) is −(1 − u²)²/(a − b·(1 − u²)²) du); the first route's reason kept
static bool rational_in_u(Substitution* S, const Problem* pr, ParamIntegral* out) {
    const char* why = out->reason;
    bool ok = false;
    SubKind first = S->A->has_trig ? SUB_COS : SUB_COSH, last = S->A->has_trig ? SUB_SIN : SUB_SINH;
    for (SubKind k = first; !ok && k <= last; k++) {
        free_param_integral(out);
        *out = (ParamIntegral){ 0 };
        S->kind = k;
        ok = substituted(S, pr, out);
    }
    if (!ok) out->reason = why;
    return ok;
}

// the leaf count of r's largest case
static int largest_case_cost(const ParamIntegral* r) {
    int most = 0;
    for (int i = 0; i < r->n_cases; i++) { int c = elliptic_answer_cost(r->cases[i].answer); if (c > most) most = c; }
    return most;
}

// u = cos H, then sin H, for a trig integrand odd in the other function (R(u)·du, as Rubi's derivative-divides rule):
// a rational integral half the degree of tan(H/2)'s; false, out cleared, when neither applies
static bool odd_in_u(Substitution* S, const Problem* pr, ParamIntegral* out) {
    bool found = false;
    *out = (ParamIntegral){ 0 };
    for (SubKind k = SUB_COS; k <= SUB_SIN; k++) {
        S->kind = k;
        Expr* g = integrand_in_u(S, pr->e);
        if (!g) continue;
        free_expr(g);
        ParamIntegral r = { 0 };
        if (!substituted(S, pr, &r)) { free_param_integral(&r); continue; }
        if (found && largest_case_cost(&r) >= largest_case_cost(out)) { free_param_integral(&r); continue; }
        if (found) free_param_integral(out);
        *out = r;                                       // both odd (sin·cos): the shorter
        found = true;
    }
    return found;
}

// the t routes' answer (tan H, else tan(H/2)) in place of out when its largest case is shorter
static void shorter_t_route(const Substitution* S0, const Problem* pr, ParamIntegral* out) {
    Substitution S = *S0;
    ParamIntegral r = { 0 };
    S.kind = SUB_TAN;
    bool ok = substituted(&S, pr, &r);
    if (!ok) { free_param_integral(&r); r = (ParamIntegral){ 0 }; S.kind = SUB_HALF; ok = substituted(&S, pr, &r); }
    if (ok) half_angle_param_integral(&r);              // measured as printed: tan(H/2) parts in sin H, cos H
    if (ok && largest_case_cost(&r) < largest_case_cost(out)) { free_param_integral(out); *out = r; return; }
    free_param_integral(&r);
}

bool integrate_substituted(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    Arguments A = { .has_line = false, .why = NULL };
    rat_init(&A.step);
    collect(&A, e);
    bool ok = false;
    if (!A.why && A.has_line && !(A.has_exp && A.has_trig)) {
        Substitution S = { &A, A.has_exp ? SUB_EXP : SUB_TAN, param_spare_letter(e) };
        Problem pr = { e, assume };
        bool roots = param_has_root(e);
        if (S.kind == SUB_TAN && S.z && !roots && odd_in_u(&S, &pr, out)) { ok = true; shorter_t_route(&S, &pr, out); }   // the derivative divides
        if (!ok) S.kind = A.has_exp ? SUB_EXP : SUB_TAN;
        if (!ok && S.kind == SUB_TAN && S.z) ok = substituted(&S, &pr, out);
        // with roots: u = cos H, then u = sin H (odd integrands)
        for (SubKind k = SUB_COS; !ok && roots && S.z && k <= SUB_SIN && A.has_trig; k++) { *out = (ParamIntegral){ 0 }; S.kind = k; ok = substituted(&S, &pr, out); }
        if (!ok && A.has_trig) { *out = (ParamIntegral){ 0 }; S.kind = SUB_HALF; }
        if (!ok) ok = substituted(&S, &pr, out);
        for (SubKind k = SUB_COSH; !ok && roots && S.z && k <= SUB_SINH && A.has_exp; k++) {   // u = cosh H, sinh H
            const char* why = out->reason;
            free_param_integral(out);
            *out = (ParamIntegral){ 0 };
            S.kind = k;
            ok = substituted(&S, &pr, out);
            if (!ok) out->reason = why;                   // the exp route's reason kept
        }
        if (!ok && !roots && S.z) ok = rational_in_u(&S, &pr, out);   // last: odd rational integrands in u = cos H ..
    } else out->reason = A.why ? A.why : "exp mixed with sin or cos";
    if (A.has_line) pq_free(&A.line);
    rat_clear(&A.step);
    return ok;
}

bool integrate_trig_odd_in_u(const Expr* e, Expr** answer) {
    Arguments A = { .has_line = false, .why = NULL };
    rat_init(&A.step);
    collect(&A, e);
    bool ok = false;
    if (!A.why && A.has_line && A.has_trig && !A.has_exp && !param_has_root(e)) {
        Substitution S = { &A, SUB_TAN, param_spare_letter(e) };
        Problem pr = { e, NULL };
        ParamIntegral r = { 0 };
        ok = S.z && odd_in_u(&S, &pr, &r) && r.n_cases == 1 && r.n_specials == 0;
        if (ok) *answer = expr_copy(r.cases[0].answer);
        free_param_integral(&r);
    }
    if (A.has_line) pq_free(&A.line);
    rat_clear(&A.step);
    return ok;
}
