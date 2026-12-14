// ∫ f dx with parameters by u = F(L), F one of asin, acos, asinh, acosh, atan and L = a + b·x linear, when f is rational
// in x, F(L) (any integer power) and sqrt(R), R the matching quadratic (1 − L², 1 + L², L² − 1, 1 + L²), times
// exp(c·F(L)) factors (c in K: exp(n·atan(a·x))):
//   L = s(u) with s = sin, cos, sinh, cosh, tan; x = (s(u) − a)/b, dx = s'(u)/b du; sqrt(R) = cos u, sin u, cosh u,
//   sinh u, 1/cos u, each > 0 on F's range (asin's [−π/2, π/2], acos's [0, π], acosh's [0, ∞), atan's (−π/2, π/2));
//   sinh and cosh through exp(±u); for atan dx = R/b du, one more sqrt(R).
// The integral in u (x reused as u) goes to the router (paramexp.c), then back: u = F(L), sin(k·u) and cos(k·u) from
// (cos u + i·sin u)^k, exp(k·u) from (L + sqrt(R))^k, each as A + B·sqrt(R) with A, B in K(x).
#include "paramquad.h"
#include "paramexpr.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_MULTIPLE = 64 };                             // the largest |k| of sin(k·u), cos(k·u), exp(k·u) put back

typedef struct {
    ExprType type;              // asin, acos, asinh or acosh
    char* text;                 // F(L) as written
    PFrac l, a, b;              // L = a + b·x
    PFrac radicand;             // R
} Inverse;

static void inverse_free(Inverse* inv) {
    free(inv->text);
    pq_free(&inv->l); pq_free(&inv->a); pq_free(&inv->b); pq_free(&inv->radicand);
}

static bool circular(const Inverse* inv) { return inv->type == EXPR_ASIN || inv->type == EXPR_ACOS || inv->type == EXPR_ATAN; }

// c + sign·L²
static PFrac shifted_square(long c, const PFrac* l, int sign) {
    PFrac l2 = pq_mul(l, l), k = pq_const_si(c), out = pq_add(&k, &l2, sign);
    pq_free(&l2); pq_free(&k);
    return out;
}

// the node of e when it is asin .. acosh of a linear L; false otherwise
static bool inverse_of(const Expr* e, Inverse* inv) {
    const Expr* node = param_single_inverse(e);
    if (!node || (!is_inverse_function(node->type) && node->type != EXPR_ATAN) || node->type == EXPR_ATANH) return false;
    const char* why = NULL;
    if (!param_to_pfrac(node->fn_arg, &inv->l, &why)) return false;
    bool linear = mv_degree(&inv->l.num, 'x') == 1 && mv_degree(&inv->l.den, 'x') <= 0;
    if (!linear) { pq_free(&inv->l); return false; }
    pq_make(mv_coeff(&inv->l.num, 'x', 0), mv_copy(&inv->l.den), &inv->a);
    pq_make(mv_coeff(&inv->l.num, 'x', 1), mv_copy(&inv->l.den), &inv->b);
    inv->type = node->type;
    inv->text = expr_to_string(node);
    bool plus = inv->type == EXPR_ASINH || inv->type == EXPR_ATAN;   // 1 + L²
    inv->radicand = plus ? shifted_square(1, &inv->l, 1) : circular(inv) ? shifted_square(1, &inv->l, -1) : shifted_square(-1, &inv->l, 1);
    return true;
}

// --- f in u ---

static Expr* u_var(void) { return create_var("x"); }

// (exp(u) + sign·exp(−u))/2: cosh u (+1) or sinh u (−1)
static Expr* hyperbolic(int sign) {
    Expr* up = create_function(EXPR_EXP, u_var()), *down = create_function(EXPR_EXP, create_neg(u_var()));
    Expr* sum = sign > 0 ? create_add(up, down) : create_sub(up, down);
    return create_div(sum, create_const(2));
}

// s(u) with L = s(u)
static Expr* s_of_u(const Inverse* inv) {
    switch (inv->type) {
        case EXPR_ASIN: return create_function(EXPR_SIN, u_var());
        case EXPR_ACOS: return create_function(EXPR_COS, u_var());
        case EXPR_ASINH: return hyperbolic(-1);
        case EXPR_ATAN: return create_div(create_function(EXPR_SIN, u_var()), create_function(EXPR_COS, u_var()));
        default: return hyperbolic(1);
    }
}

// sqrt(R) in u: cos u, sin u, cosh u, sinh u or 1/cos u
static Expr* root_of_u(const Inverse* inv) {
    switch (inv->type) {
        case EXPR_ASIN: return create_function(EXPR_COS, u_var());
        case EXPR_ACOS: return create_function(EXPR_SIN, u_var());
        case EXPR_ASINH: return hyperbolic(1);
        case EXPR_ATAN: return create_div(create_const(1), create_function(EXPR_COS, u_var()));
        default: return hyperbolic(-1);
    }
}

// x = (s(u) − a)/b
static Expr* x_of_u(const Inverse* inv) {
    return create_div(create_sub(s_of_u(inv), param_expr(pq_copy(&inv->a))), param_expr(pq_copy(&inv->b)));
}

// e has no function and no root: a fraction in x and the parameters
static bool rational_piece(const Expr* e) {
    return !(param_has_root(e) || expr_has_inverse(e) || expr_has_atan(e) || expr_has_exp(e) || expr_has_ln(e) || expr_has_trig(e));
}

// a fraction in x and the letter p as an expression in u: x = X(u), then p = u
static Expr* fraction_in_u(const PFrac* f, const Expr* x_of, char p) {
    Expr* in_x = param_expr(pq_copy(f)), *substituted = param_subst_x(in_x, x_of);
    MPoly u = mv_var('x');
    Expr* out = param_substitute(substituted, p, &u);
    free_expr(in_x); free_expr(substituted); mv_free(&u);
    return out;
}

// c when e is exp(c·F(L)) with c in K (F(L) written as the letter p: c·p); false otherwise, and for acosh: under
// principal branches exp(acosh L) = L − sqrt(L² − 1) for L ≤ −1, where it is still real, not exp(u) of a real u
static bool exp_of_f(const Expr* e, const Inverse* inv, char p, PFrac* c) {
    if (e->type != EXPR_EXP || inv->type == EXPR_ACOSH) return false;
    char name[2] = { p, 0 };
    Expr* lettered = param_with_letter(e->fn_arg, inv->text, name);
    PFrac arg;
    const char* why = NULL;
    bool ok = param_to_pfrac(lettered, &arg, &why);
    free_expr(lettered);
    if (!ok) return false;
    MPoly rest = mv_coeff(&arg.num, p, 0);
    ok = mv_degree(&arg.num, p) == 1 && mv_is_zero(&rest) && mv_degree(&arg.den, p) <= 0 && !pq_has_x(&arg);
    if (ok) pq_make(mv_coeff(&arg.num, p, 1), mv_copy(&arg.den), c);
    mv_free(&rest); pq_free(&arg);
    return ok;
}

// e without its exp(c·F(L)) factors (products and quotients taken apart), their c summed into *c
static Expr* without_exps(const Expr* e, const Inverse* inv, char p, PFrac* c, int sign) {
    PFrac k;
    if (exp_of_f(e, inv, p, &k)) {
        PFrac t = pq_add(c, &k, sign);
        pq_free(c); pq_free(&k);
        *c = t;
        return create_const(1);
    }
    if (e->type == EXPR_NEG) return create_neg(without_exps(e->operand, inv, p, c, sign));
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV))
        return create_binop_expr(e->binop.op, without_exps(e->binop.left, inv, p, c, sign),
                                 without_exps(e->binop.right, inv, p, c, e->binop.op == OP_DIV ? -sign : sign));
    return expr_copy(e);
}

// --- atan: f·dx as polynomials in sin u and cos u ---

// F (a fraction in x and p) in L: x = (L − a)/b, L written x
static PFrac in_l(const PFrac* f, const Inverse* inv) {
    Expr* l = create_var("x"), *x_of_l = create_div(create_sub(l, param_expr(pq_copy(&inv->a))), param_expr(pq_copy(&inv->b)));
    Expr* in_x = param_expr(pq_copy(f)), *substituted = param_subst_x(in_x, x_of_l);
    PFrac out;
    const char* why = NULL;
    if (!param_to_pfrac(substituted, &out, &why)) out = pq_const_si(0);   // never: a fraction stays one
    free_expr(in_x); free_expr(substituted); free_expr(x_of_l);
    return out;
}

// sin(u)^k·cos(u)^j
static Expr* trig_monomial(int k, int j) {
    Expr* out = create_const(1);
    if (k > 0) out = create_mul(out, create_binop_expr(OP_POW, create_function(EXPR_SIN, u_var()), create_const(k)));
    if (j > 0) out = create_mul(out, create_binop_expr(OP_POW, create_function(EXPR_COS, u_var()), create_const(j)));
    return out;
}

// F = P(L)/(1 + L²)^m over K[p] divided by cos(u)^less, as Σ P_k(u)·sin^k·cos^(2m − k − less); NULL when the
// denominator is not a power of 1 + L² or a power of cos would be negative (atan(x)²: polylogarithms)
static Expr* atan_part(const PFrac* f, const Inverse* inv, char p, int less) {
    PFrac g = in_l(f, inv);
    if (pq_is_zero(&g)) { pq_free(&g); return create_const(0); }
    int m = mv_degree(&g.den, 'x') / 2;
    MPoly x = mv_var('x'), x2 = mv_mul(&x, &x), one = mv_const_si(1), r = mv_add(&x2, &one, 1), rm = mv_pow(&r, (unsigned)m), q;
    bool divided = mv_degree(&g.den, p) <= 0 && mv_divexact(&g.den, &rm, &q);
    bool ok = divided && mv_degree(&q, 'x') <= 0 && mv_degree(&g.num, 'x') + less <= 2 * m;
    mv_free(&x); mv_free(&x2); mv_free(&one); mv_free(&r); mv_free(&rm);
    Expr* out = NULL;
    for (int k = 0; ok && k <= mv_degree(&g.num, 'x'); k++) {
        PFrac c;
        pq_make(mv_coeff(&g.num, 'x', k), mv_copy(&q), &c);
        if (pq_is_zero(&c)) { pq_free(&c); continue; }
        Expr* no_x = create_const(0), *coefficient = fraction_in_u(&c, no_x, p);   // only p left: p = u
        free_expr(no_x); pq_free(&c);
        Expr* term = create_mul(coefficient, trig_monomial(k, 2 * m - k - less));
        out = out ? create_add(out, term) : term;
    }
    if (divided) mv_free(&q);                          // q freed whether or not the rest held
    pq_free(&g);
    return ok ? (out ? out : create_const(0)) : NULL;
}

// f·dx for atan with f·sqrt(R) = A + B·sqrt(R): f·dx = (A·sqrt(R) + B·R)/b du, sqrt(R) = 1/cos u, R = 1/cos² u
static Expr* atan_integrand(const SqrtPair* f, const Inverse* inv, char p) {
    PFrac r = pq_copy(&inv->radicand), br = pq_mul(&f->b, &r);
    Expr* with_root = atan_part(&f->a, inv, p, 1), *rational = with_root ? atan_part(&br, inv, p, 0) : NULL;
    pq_free(&r); pq_free(&br);
    if (!rational) { if (with_root) free_expr(with_root); return NULL; }
    return create_div(create_add(with_root, rational), param_expr(pq_copy(&inv->b)));
}

// f dx in u: F(L) written as a spare letter p and f·sqrt(R) as A + B·sqrt(R) over K(x, p) (negative powers of the
// root cancel there), then x = X(u), p = u and sqrt(R) its function of u; dx = ±sqrt(R)/b du (− for acos). NULL when f
// is not rational in x, F(L) and sqrt(R)
static Expr* integrand_in_u(const Expr* e, const Inverse* inv, char p) {
    char name[2] = { p, 0 };
    PFrac c = pq_const_si(0);
    Expr* rest = p ? without_exps(e, inv, p, &c, 1) : expr_copy(e), *lettered = param_with_letter(rest, inv->text, name);
    free_expr(rest);
    Expr* full = create_mul(lettered, create_sqrt(param_expr(pq_copy(&inv->radicand))));
    SqrtPair f;
    bool ok = p && sqrt_pair_of(full, &inv->radicand, &f);
    free_expr(full);
    if (!ok) { pq_free(&c); return NULL; }
    Expr* scaled;
    if (inv->type == EXPR_ATAN) scaled = atan_integrand(&f, inv, p);
    else {
        Expr* x_of = x_of_u(inv), *a = fraction_in_u(&f.a, x_of, p), *b = fraction_in_u(&f.b, x_of, p);
        Expr* sum = create_add(a, create_mul(b, root_of_u(inv)));
        scaled = create_div(sum, param_expr(pq_copy(&inv->b)));
        free_expr(x_of);
    }
    sqrt_pair_free(&f);
    if (!scaled) { pq_free(&c); return NULL; }
    if (inv->type == EXPR_ACOS) scaled = create_neg(scaled);
    if (!pq_is_zero(&c)) scaled = create_mul(create_function(EXPR_EXP, create_mul(param_expr(pq_copy(&c)), u_var())), scaled);
    pq_free(&c);
    return scaled;
}

// --- back to x ---

// cos(k·u) + i·sin(k·u) as pairs over sqrt(R)
typedef struct {
    SqrtPair re, im;
} Turn;

static void turn_free(Turn* t) { sqrt_pair_free(&t->re); sqrt_pair_free(&t->im); }

static Turn turn_mul(const Turn* u, const Turn* v, const PFrac* q) {
    SqrtPair ac = sqrt_pair_mul(&u->re, &v->re, q), bd = sqrt_pair_mul(&u->im, &v->im, q);
    SqrtPair ad = sqrt_pair_mul(&u->re, &v->im, q), bc = sqrt_pair_mul(&u->im, &v->re, q);
    Turn out = { sqrt_pair_add(&ac, &bd, -1), sqrt_pair_add(&ad, &bc, 1) };
    sqrt_pair_free(&ac); sqrt_pair_free(&bd); sqrt_pair_free(&ad); sqrt_pair_free(&bc);
    return out;
}

// 1/R as a fraction
static PFrac reciprocal(const PFrac* r) {
    PFrac one = pq_const_si(1), out;
    pq_div(&one, r, &out);
    pq_free(&one);
    return out;
}

// cos u + i·sin u: (sqrt(R), L) for asin, (L, sqrt(R)) for acos, (sqrt(R)/R, L·sqrt(R)/R) for atan; the conjugate for
// sign < 0
static Turn unit_turn(const Inverse* inv, int sign) {
    SqrtPair l = sqrt_pair_const(pq_copy(&inv->l)), y = { pq_const_si(0), pq_const_si(1) };
    Turn t = inv->type == EXPR_ASIN ? (Turn){ y, l } : (Turn){ l, y };
    if (inv->type == EXPR_ATAN) {
        sqrt_pair_free(&t.re); sqrt_pair_free(&t.im);
        PFrac over = reciprocal(&inv->radicand);
        t = (Turn){ { pq_const_si(0), pq_copy(&over) }, { pq_const_si(0), pq_mul(&inv->l, &over) } };
        pq_free(&over);
    }
    if (sign < 0) {
        SqrtPair zero = sqrt_pair_const(pq_const_si(0)), negated = sqrt_pair_add(&zero, &t.im, -1);
        sqrt_pair_free(&zero); sqrt_pair_free(&t.im);
        t.im = negated;
    }
    return t;
}

// (cos u + i·sin u)^k
static Turn turn_power(const Inverse* inv, long k) {
    Turn base = unit_turn(inv, k < 0 ? -1 : 1), acc = { sqrt_pair_const(pq_const_si(1)), sqrt_pair_const(pq_const_si(0)) };
    for (long i = 0; i < labs(k); i++) { Turn m = turn_mul(&acc, &base, &inv->radicand); turn_free(&acc); acc = m; }
    turn_free(&base);
    return acc;
}

// A + B·sqrt(R)
static Expr* pair_expr(const SqrtPair* p, const Inverse* inv) {
    Expr* out = pq_is_zero(&p->a) ? NULL : param_expr(pq_copy(&p->a));
    if (pq_is_zero(&p->b)) return out ? out : create_const(0);
    Expr* term = create_mul(param_expr(pq_copy(&p->b)), create_sqrt(param_expr(pq_copy(&inv->radicand))));
    return out ? create_add(out, term) : term;
}

// k for an argument k·u, k an integer with |k| ≤ MAX_MULTIPLE
static bool multiple_of_u(const Expr* arg, long* k) {
    PFrac p, u = pq_from_mp(mv_var('x')), ratio;
    const char* why = NULL;
    bool ok = param_to_pfrac(arg, &p, &why);
    if (!ok) { pq_free(&u); return false; }
    pq_div(&p, &u, &ratio);
    ok = mv_is_const(&ratio.num) && mv_is_const(&ratio.den) && !mv_is_zero(&ratio.num) && rat_is_one(&ratio.den.t[0].c)
      && mpz_cmp_ui(mpq_denref(ratio.num.t[0].c.val), 1) == 0 && mpz_fits_slong_p(mpq_numref(ratio.num.t[0].c.val));
    if (ok) { *k = mpz_get_si(mpq_numref(ratio.num.t[0].c.val)); ok = labs(*k) <= MAX_MULTIPLE; }
    pq_free(&p); pq_free(&u); pq_free(&ratio);
    return ok;
}

// sin(k·u) or cos(k·u) in x as a pair (circular F only)
static bool trig_pair(const Expr* e, const Inverse* inv, SqrtPair* out) {
    long k;
    if (!circular(inv) || !multiple_of_u(e->fn_arg, &k)) return false;
    Turn t = turn_power(inv, k);
    if (e->type == EXPR_COS) { *out = t.re; sqrt_pair_free(&t.im); }
    else { *out = t.im; sqrt_pair_free(&t.re); }
    return true;
}

// exp(k·u) = (L + sqrt(R))^k in x as a pair (hyperbolic F only)
static bool exp_pair(const Expr* e, const Inverse* inv, SqrtPair* out) {
    long k;
    if (circular(inv) || !multiple_of_u(e->fn_arg, &k)) return false;
    SqrtPair e_u = { pq_copy(&inv->l), pq_const_si(1) };
    bool ok = sqrt_pair_power(&e_u, k, &inv->radicand, out);
    sqrt_pair_free(&e_u);
    return ok;
}

// a function of u as an expression in x; NULL when it is not one of ours
static Expr* function_pair_expr(const Expr* e, const Inverse* inv) {
    SqrtPair p;
    bool ok = e->type == EXPR_EXP ? exp_pair(e, inv, &p) : trig_pair(e, inv, &p);
    if (!ok) return NULL;
    Expr* out = pair_expr(&p, inv);
    sqrt_pair_free(&p);
    return out;
}

// --- the answer collected as Σ_j (A_j + B_j·sqrt(R))·F^j: u stands as a spare letter w in pairs over K(x, w) ---

typedef struct {
    const Inverse* inv;
    char w;                     // the letter for u
} Collector;

static bool collected(const Expr* e, const Collector* c, SqrtPair* out);

// a binary node over the pairs: + − · / and integer powers
static bool collected_binop(const Expr* e, const Collector* c, SqrtPair* out) {
    SqrtPair l, r;
    long n;
    const PFrac* q = &c->inv->radicand;
    if (e->binop.op == OP_POW) {
        PFrac p;
        const char* why = NULL;
        bool integer = param_to_pfrac(e->binop.right, &p, &why) && mv_is_const(&p.num) && mv_is_const(&p.den) && p.num.n == 1
                    && mpz_cmp_ui(mpq_denref(p.num.t[0].c.val), 1) == 0 && rat_is_one(&p.den.t[0].c);
        if (integer) n = mpz_get_si(mpq_numref(p.num.t[0].c.val));
        if (why == NULL) pq_free(&p);
        if (!integer || !collected(e->binop.left, c, &l)) return false;
        bool ok = sqrt_pair_power(&l, n, q, out);
        sqrt_pair_free(&l);
        return ok;
    }
    if (!collected(e->binop.left, c, &l)) return false;
    if (!collected(e->binop.right, c, &r)) { sqrt_pair_free(&l); return false; }
    bool ok = true;
    switch (e->binop.op) {
        case OP_ADD: *out = sqrt_pair_add(&l, &r, 1); break;
        case OP_SUB: *out = sqrt_pair_add(&l, &r, -1); break;
        case OP_MUL: *out = sqrt_pair_mul(&l, &r, q); break;
        default: ok = sqrt_pair_div(&l, &r, q, out); break;
    }
    sqrt_pair_free(&l); sqrt_pair_free(&r);
    return ok;
}

// e (an answer in u) as A + B·sqrt(R) over K(x, w); false for ln, atan and anything else
static bool collected(const Expr* e, const Collector* c, SqrtPair* out) {
    if (e->type == EXPR_SIN || e->type == EXPR_COS) return trig_pair(e, c->inv, out);
    if (e->type == EXPR_EXP) return exp_pair(e, c->inv, out);
    if (e->type == EXPR_BINOP) return collected_binop(e, c, out);
    if (e->type == EXPR_NEG) {
        SqrtPair u, zero = sqrt_pair_const(pq_const_si(0));
        bool ok = collected(e->operand, c, &u);
        if (ok) { *out = sqrt_pair_add(&zero, &u, -1); sqrt_pair_free(&u); }
        sqrt_pair_free(&zero);
        return ok;
    }
    if (!rational_piece(e)) return false;
    char name[2] = { c->w, 0 };                         // a polynomial in u: u written w
    Expr* w = create_var(name), *in_w = param_subst_x(e, w);
    PFrac p;
    const char* why = NULL;
    bool ok = param_to_pfrac(in_w, &p, &why);
    free_expr(w); free_expr(in_w);
    if (ok) *out = sqrt_pair_const(p);
    return ok;
}

// F^j (nothing for j = 0)
static Expr* f_power(const Expr* f, int j) {
    return j == 1 ? expr_copy(f) : create_binop_expr(OP_POW, expr_copy(f), create_const(j));
}

// Σ_j (A_j + B_j·sqrt(R))·F^j from the highest power of w down; NULL when w is in a denominator
static Expr* by_powers(const SqrtPair* p, const Collector* c, const Expr* f) {
    if (mv_degree(&p->a.den, c->w) > 0 || mv_degree(&p->b.den, c->w) > 0) return NULL;
    int top = mv_degree(&p->a.num, c->w) > mv_degree(&p->b.num, c->w) ? mv_degree(&p->a.num, c->w) : mv_degree(&p->b.num, c->w);
    Expr* sum = NULL;
    for (int j = top; j >= 0; j--) {
        SqrtPair cj;
        pq_make(mv_coeff(&p->a.num, c->w, j), mv_copy(&p->a.den), &cj.a);
        pq_make(mv_coeff(&p->b.num, c->w, j), mv_copy(&p->b.den), &cj.b);
        if (!pq_is_zero(&cj.a) || !pq_is_zero(&cj.b)) {
            Expr* coefficient = pair_expr(&cj, c->inv), *term = j == 0 ? coefficient : create_mul(coefficient, f_power(f, j));
            sum = sum ? create_add(sum, term) : term;
        }
        sqrt_pair_free(&cj);
    }
    return sum ? sum : create_const(0);
}

// the answer collected by powers of F; NULL when it has ln, atan or anything else
static Expr* collected_answer(const Expr* e, const Inverse* inv, const Expr* f, char w) {
    Collector c = { inv, w };
    SqrtPair p;
    if (!w || !collected(e, &c, &p)) return NULL;
    Expr* out = by_powers(&p, &c, f);
    sqrt_pair_free(&p);
    return out;
}

static Expr* back(const Expr* e, const Inverse* inv, const Expr* u);

// a node with one argument, rebuilt from its argument in x
static Expr* function_back(const Expr* e, const Inverse* inv, const Expr* u) {
    Expr* arg = back(e->type == EXPR_LN ? e->ln_arg : e->fn_arg, inv, u);
    if (!arg) return NULL;
    return e->type == EXPR_LN ? create_ln(arg) : create_function(e->type, arg);
}

// an answer in u written in x: u = F(L), its sin, cos and exp multiples as A + B·sqrt(R) (exp(c·u) otherwise kept as
// exp(c·F(L))); NULL when it cannot
static Expr* back(const Expr* e, const Inverse* inv, const Expr* u) {
    switch (e->type) {
        case EXPR_SIN: case EXPR_COS: return function_pair_expr(e, inv);
        case EXPR_EXP: { Expr* pair = function_pair_expr(e, inv); return pair ? pair : function_back(e, inv, u); }
        case EXPR_LN: case EXPR_ATAN: case EXPR_ATANH: case EXPR_SQRT: return function_back(e, inv, u);
        case EXPR_NEG: { Expr* o = back(e->operand, inv, u); return o ? create_neg(o) : NULL; }
        case EXPR_BINOP: {
            Expr* l = back(e->binop.left, inv, u);
            if (!l) return NULL;
            Expr* r = back(e->binop.right, inv, u);
            if (!r) { free_expr(l); return NULL; }
            return create_binop_expr(e->binop.op, l, r);
        }
        default: return rational_piece(e) ? param_subst_x(e, u) : NULL;   // a polynomial in u
    }
}

// every case's answer put back in x, collected by powers of F when it can be; false when one cannot be
static bool all_back(ParamIntegral* out, const Inverse* inv, char w) {
    Expr* u = create_function(inv->type, param_expr(pq_copy(&inv->l)));
    bool ok = true;
    for (int i = 0; i < out->n_cases && ok; i++) {
        Expr* x_answer = collected_answer(out->cases[i].answer, inv, u, w);
        if (!x_answer) x_answer = back(out->cases[i].answer, inv, u);
        ok = x_answer != NULL;
        if (ok) { free_expr(out->cases[i].answer); out->cases[i].answer = x_answer; }
    }
    free_expr(u);
    return ok;
}

bool param_inverse_by_substitution(const Expr* e0, const ParamAssumptions* assume, ParamIntegral* out) {
    Inverse inv;
    if (!inverse_of(e0, &inv)) { out->reason = "an inverse function of an argument that is not linear in x (with parameters)"; return false; }
    ParamMerge m = { NULL, NULL };                      // (d − c²d·x²)^(k/2) written over R = 1 − c²x², a factor apart
    bool merged = param_merge_onto(e0, &inv.radicand, &m);
    const Expr* e = merged ? m.rewritten : e0;
    char p = param_spare_letter(e);
    Expr* integrand = integrand_in_u(e, &inv, p);
    bool ok = integrand != NULL;
    if (!ok) out->reason = "an inverse function with other roots or functions (with parameters)";
    if (ok) {
        param_parts_blocked++;                          // u outside sin and cos: the parts routes after this one
        ok = integrate_params_generic(integrand, assume, out);
        param_parts_blocked--;
        free_expr(integrand);
        if (ok && !all_back(out, &inv, p)) { free_param_integral(out); *out = (ParamIntegral){ 0 }; out->reason = "an answer in u = F(L) that does not go back to x"; ok = false; }
    }
    if (ok && merged) param_merge_apply(&m, out);
    if (merged) param_merge_free(&m);
    inverse_free(&inv);
    return ok;
}
