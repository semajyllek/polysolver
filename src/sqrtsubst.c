// Substitutions for square roots mixed with exp, ln, sin and cos where x also appears outside them:
// u = sqrt(a·x + b) (x = (u² - b)/a, dx = (2u/a)·du), which turns exp(sqrt(x)) or ln(x)/x^(5/2) into
// integrands without that root, and u = ln(x) for f = G(ln x)/x with x nowhere else. The integral in u
// goes to Risch, the algebraic integrator or the rational one; u is put back and the answer checked.
// Also the shift u = L = c + d·x (c ≠ 0) when every exp/sin/cos argument is a rational multiple of L
// (Rubi's sin(c + d·x)): x = (u - c)/d, dx = du/d, so the arguments become multiples of u.
#include "algsqrt.h"
#include "risch.h"
#include "polynomial.h"
#include <stdlib.h>
#include <string.h>

// --- u = sqrt(L), L = a·x + b ---

// the radicand of e when it is a square root of a linear polynomial (sqrt(L) or L^(n/2)); NULL otherwise
static Polynomial* linear_radicand(const Expr* e) {
    const Expr* arg = NULL;
    Rational k;
    rat_init(&k);
    if (e->type == EXPR_SQRT) arg = e->fn_arg;
    else if (e->type == EXPR_BINOP && e->binop.op == OP_POW && sqf_constant_of(e->binop.right, &k) &&
             mpz_cmp_ui(mpq_denref(k.val), 2) == 0) arg = e->binop.left;
    rat_clear(&k);
    Expr* c = arg ? canonicalize((Expr*)arg) : NULL;
    Polynomial* L = c && c->type == EXPR_POLY && polynomial_degree(c->poly) == 1 ? poly_copy(c->poly) : NULL;
    free_expr(c);
    return L;
}

// the first linear radicand in e
static Polynomial* find_linear_root(const Expr* e) {
    Polynomial* L = linear_radicand(e);
    if (L) return L;
    switch (e->type) {
        case EXPR_NEG: return find_linear_root(e->operand);
        case EXPR_LN: return find_linear_root(e->ln_arg);
        case EXPR_ATAN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_SQRT: return find_linear_root(e->fn_arg);
        case EXPR_BINOP: return (L = find_linear_root(e->binop.left)) ? L : find_linear_root(e->binop.right);
        default: return NULL;
    }
}

// the substitution: the root's radicand L, x = X(u) = (u² - b)/a, and u itself
typedef struct {
    const Polynomial* L;
    Expr* X;
} RootSub;

// q with arg = q·L, a nonzero rational; false otherwise
static bool multiple_of(const Expr* arg, const Polynomial* L, Rational* q) {
    Expr* c = canonicalize((Expr*)arg);
    bool ok = c && c->type == EXPR_POLY && polynomial_degree(c->poly) == 1;
    if (ok) {
        Rational a, b, la, lb;
        rat_init(&a); rat_init(&b); rat_init(&la); rat_init(&lb);
        poly_coeff(&a, c->poly, 1); poly_coeff(&b, c->poly, 0);
        poly_coeff(&la, L, 1); poly_coeff(&lb, L, 0);
        rat_div(q, &a, &la);
        rat_mul(&la, q, &lb);
        ok = rat_eq(&la, &b);                                  // b = q·lb as well
        rat_clear(&a); rat_clear(&b); rat_clear(&la); rat_clear(&lb);
    }
    free_expr(c);
    return ok;
}

// x as an expression (u when written in u)
static Expr* var_x(void) {
    Polynomial* x = create_polynomial();
    Rational one = rat_one_val();
    add_term(x, &one, 1);
    rat_clear(&one);
    return create_poly_expr(x);
}

// sqrt(q·L) = sqrt(q)·u
static Expr* scaled_u(const Rational* q) {
    Expr* ux = var_x();
    return rat_is_one(q) ? ux : create_mul(create_sqrt(create_const_rat(q)), ux);
}

static Expr* in_root(const Expr* e, const RootSub* s);

// sqrt(q·L) -> sqrt(q)·u and (q·L)^(n/2) -> (sqrt(q)·u)^n; NULL when e is no such root
static Expr* root_image(const Expr* e, const RootSub* s) {
    Rational q, k;
    rat_init(&q); rat_init(&k);
    Expr* r = NULL;
    if (e->type == EXPR_SQRT && multiple_of(e->fn_arg, s->L, &q)) r = scaled_u(&q);
    else if (e->type == EXPR_BINOP && e->binop.op == OP_POW && sqf_constant_of(e->binop.right, &k) &&
             mpz_cmp_ui(mpq_denref(k.val), 2) == 0 && multiple_of(e->binop.left, s->L, &q)) {
        Rational n;
        rat_init(&n);
        mpq_set_z(n.val, mpq_numref(k.val));
        r = create_pow(scaled_u(&q), create_const_rat(&n));
        rat_clear(&n);
    }
    rat_clear(&q); rat_clear(&k);
    return r;
}

// e in u: its roots of L as u, x elsewhere as X(u)
static Expr* in_root(const Expr* e, const RootSub* s) {
    Expr* r = root_image(e, s);
    if (r) return r;
    switch (e->type) {
        case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: return expr_subst_x(e, s->X);
        case EXPR_NEG: return create_neg(in_root(e->operand, s));
        case EXPR_LN: return create_ln(in_root(e->ln_arg, s));
        case EXPR_ATAN: return create_atan(in_root(e->fn_arg, s));
        case EXPR_EXP: return create_exp(in_root(e->fn_arg, s));
        case EXPR_SIN: return create_sin(in_root(e->fn_arg, s));
        case EXPR_COS: return create_cos(in_root(e->fn_arg, s));
        case EXPR_SQRT: return create_sqrt(in_root(e->fn_arg, s));
        case EXPR_BINOP: {
            Expr *l = in_root(e->binop.left, s), *rr = in_root(e->binop.right, s);
            switch (e->binop.op) {
                case OP_ADD: return create_add(l, rr);
                case OP_SUB: return create_sub(l, rr);
                case OP_MUL: return create_mul(l, rr);
                case OP_DIV: return create_div(l, rr);
                default: return create_pow(l, rr);
            }
        }
        default: return expr_copy(e);
    }
}

// a·x + b as a polynomial in u: (u² - b)/a, and 2u/a = dx/du
static Expr* x_of_u(const Polynomial* L, bool derivative) {
    Rational a, b, ia, c;
    rat_init(&a); rat_init(&b); rat_init(&ia); rat_init(&c);
    poly_coeff(&a, L, 1); poly_coeff(&b, L, 0);
    Rational one = rat_one_val();
    rat_div(&ia, &one, &a);
    Polynomial* p = create_polynomial();
    if (derivative) { rat_add(&c, &ia, &ia); add_term(p, &c, 1); }
    else { add_term(p, &ia, 2); rat_mul(&c, &b, &ia); rat_neg(&c, &c); add_term(p, &c, 0); }
    rat_clear(&a); rat_clear(&b); rat_clear(&ia); rat_clear(&c); rat_clear(&one);
    return create_poly_expr(p);
}

// --- u = ln(x): f = G(ln x)/x ---

// e as x^k·G(ln x): *k and G in u; NULL when x appears other than through ln(x) and such powers (inside
// a root, exp, sin, cos or atan, only through ln(x))
static Expr* log_form(const Expr* e, int* k);

static Expr* log_monomial(const Polynomial* p, int* k) {
    if (!p->head || p->head->next) return NULL;            // a single term c·x^d
    *k = p->head->exponent;
    return create_const_rat(&p->head->coeff);
}

// for ln, exp, sin, cos, atan and roots: the argument with no power of x left
static Expr* log_inner(const Expr* arg, Expr* (*make)(Expr*)) {
    int k = 0;
    Expr* a = log_form(arg, &k);
    if (!a) return NULL;
    if (k) { free_expr(a); return NULL; }
    return make(a);
}

// ln|c·x^j·G| = j·u + ln|c·G| (j·u alone for |c·G| = 1); NULL when c·G is another constant (ln 2 would stay)
static Expr* log_of(const Expr* arg) {
    int j = 0;
    Expr* a = log_form(arg, &j);
    if (!a) return NULL;
    Expr* c = canonicalize(a);
    bool constant = c && c->type == EXPR_POLY && polynomial_degree(c->poly) <= 0, unit = false;
    if (constant) { Rational v; rat_init(&v); poly_coeff(&v, c->poly, 0); rat_abs(&v, &v); unit = rat_is_one(&v); rat_clear(&v); }
    free_expr(c);
    if (constant && !unit) { free_expr(a); return NULL; }
    if (unit) {
        free_expr(a);
        Polynomial* ju = create_polynomial();
        Rational jr = rat_from_int(j);
        add_term(ju, &jr, 1);
        rat_clear(&jr);
        return create_poly_expr(ju);
    }
    Polynomial* ju = create_polynomial();
    Rational jr = rat_from_int(j);
    add_term(ju, &jr, 1);
    rat_clear(&jr);
    Expr* rest = create_ln(a);
    return j ? create_add(create_poly_expr(ju), rest) : (free_polynomial(ju), rest);
}

static Expr* log_binop(const Expr* e, int* k) {
    int kl = 0, kr = 0;
    Expr *l = log_form(e->binop.left, &kl), *r = l ? log_form(e->binop.right, &kr) : NULL;
    Rational n;
    rat_init(&n);
    bool ok = l && r;
    Expr* out = NULL;
    switch (ok ? e->binop.op : OP_ADD) {
        case OP_ADD: case OP_SUB: ok = ok && kl == kr; *k = kl; if (ok) out = e->binop.op == OP_ADD ? create_add(l, r) : create_sub(l, r); break;
        case OP_MUL: *k = kl + kr; out = create_mul(l, r); break;
        case OP_DIV: *k = kl - kr; out = create_div(l, r); break;
        default:                                               // a power: an integer, or a half-integer of x^0
            ok = kr == 0 && sqf_constant_of(e->binop.right, &n);
            if (ok && mpz_cmp_ui(mpq_denref(n.val), 1) == 0) { *k = kl * (int)mpz_get_si(mpq_numref(n.val)); out = create_pow(l, r); }
            else if (ok && kl == 0) { *k = 0; out = create_pow(l, r); }
            else ok = false;
    }
    rat_clear(&n);
    if (!out) { free_expr(l); free_expr(r); }
    return ok ? out : NULL;
}

static Expr* make_sqrt(Expr* a) { return create_sqrt(a); }
static Expr* make_exp(Expr* a) { return create_exp(a); }
static Expr* make_sin(Expr* a) { return create_sin(a); }
static Expr* make_cos(Expr* a) { return create_cos(a); }
static Expr* make_atan(Expr* a) { return create_atan(a); }

static Expr* log_form(const Expr* e, int* k) {
    *k = 0;
    switch (e->type) {
        case EXPR_CONST: case EXPR_TRIG: return expr_copy(e);
        case EXPR_VAR: *k = 1; return create_const(1);
        case EXPR_POLY: return log_monomial(e->poly, k);
        case EXPR_RATIONAL_FN: {
            int kn = 0, kd = 0;
            Expr *n = log_monomial(e->ratfn.num, &kn), *d = n ? log_monomial(e->ratfn.den, &kd) : NULL;
            if (!d) { free_expr(n); return NULL; }
            *k = kn - kd;
            return create_div(n, d);
        }
        case EXPR_NEG: { Expr* a = log_form(e->operand, k); return a ? create_neg(a) : NULL; }
        case EXPR_LN: return log_of(e->ln_arg);
        case EXPR_SQRT: return log_inner(e->fn_arg, make_sqrt);
        case EXPR_EXP: return log_inner(e->fn_arg, make_exp);
        case EXPR_SIN: return log_inner(e->fn_arg, make_sin);
        case EXPR_COS: return log_inner(e->fn_arg, make_cos);
        case EXPR_ATAN: return log_inner(e->fn_arg, make_atan);
        case EXPR_BINOP: return log_binop(e, k);
        default: return NULL;
    }
}

// --- the integral in u ---

// ∫ g du by whichever integrator its functions call for
static RischResult integrate_in_u(const Expr* g) {
    if (expr_has_sqrt(g)) return integrate_sqrt_plain(g);
    if (expr_has_exp(g) || expr_has_ln(g) || expr_has_trig(g)) return integrate_exp(g);
    Expr* F = integrate((Expr*)g, "x");
    return F ? (RischResult){ RISCH_OK, F, NULL } : (RischResult){ RISCH_UNSUPPORTED, NULL, integrate_error() };
}

// p(u) for u = sqrt(L): A(x) + B(x)·sqrt(L), u^(2k) = L^k
static Expr* poly_in_root(const Polynomial* p, const void* Lv) {
    const Polynomial* L = Lv;
    Polynomial *A = create_polynomial(), *B = create_polynomial();
    for (const Term* t = p->head; t; t = t->next) {
        Polynomial *Lk = poly_pow(L, (unsigned)t->exponent / 2), *c = poly_scale(Lk, &t->coeff);
        Polynomial** acc = t->exponent % 2 ? &B : &A;
        Polynomial* s = poly_add(*acc, c);
        free_polynomial(*acc); free_polynomial(Lk); free_polynomial(c);
        *acc = s;
    }
    Expr* root = create_sqrt(create_poly_expr(poly_copy(L)));
    Rational b0;
    rat_init(&b0);
    poly_coeff(&b0, B, 0);
    bool one = polynomial_degree(B) == 0 && rat_is_one(&b0);   // 1·sqrt(L) is sqrt(L)
    rat_clear(&b0);
    Expr* e = poly_is_zero(B) ? (free_expr(root), NULL) : one ? root : create_mul(create_poly_expr(poly_copy(B)), root);
    free_polynomial(B);
    if (poly_is_zero(A)) { free_polynomial(A); return e ? e : create_const(0); }
    return e ? create_add(create_poly_expr(A), e) : create_poly_expr(A);
}

// the result in u written back in x (back(F) given); a proof's part p(u) becomes p(U)·U'
static RischResult back_in_x(RischResult r, Expr* (*back_of)(const Expr*, const void*), const void* ctx, const Expr* dU, const Expr* f) {
    if (r.status == RISCH_UNSUPPORTED) return r;
    Expr* back = back_of(r.result, ctx);
    free_expr(r.result);
    if (!back) return (RischResult){ RISCH_UNSUPPORTED, NULL, "internal error: the answer in u could not be substituted back" };
    if (r.status == RISCH_NONELEMENTARY) return (RischResult){ r.status, create_mul(back, expr_copy(dU)), r.reason };
    if (!sqrt_agrees(back, f)) { free_expr(back); return (RischResult){ RISCH_UNSUPPORTED, NULL, "internal check failed: the substituted integral does not differentiate back" }; }
    return (RischResult){ RISCH_OK, back, NULL };
}

static Expr* root_back(const Expr* F, const void* L) { return expr_map_polys(F, poly_in_root, L); }
static Expr* log_back(const Expr* F, const void* U) { return expr_subst_x(F, U); }

static RischResult through_root(const Expr* f, const Polynomial* L) {
    Expr* X = x_of_u(L, false);
    Expr* g = create_mul(in_root(f, &(RootSub){ L, X }), x_of_u(L, true));
    Expr* U = create_sqrt(create_poly_expr(poly_copy(L)));
    Rational a;                                                // dU/dx = a/(2·sqrt(L))
    rat_init(&a);
    poly_coeff(&a, L, 1);
    Expr* dU = create_div(create_const_rat(&a), create_mul(create_const(2), expr_copy(U)));
    RischResult r = back_in_x(integrate_in_u(g), root_back, L, dU, f);
    free_expr(X); free_expr(g); free_expr(U); free_expr(dU);
    rat_clear(&a);
    return r;
}

static RischResult through_log(const Expr* f, const Expr* G) {
    Expr* U = create_ln(var_x());
    Expr* dU = create_div(create_const(1), var_x());
    RischResult r = back_in_x(integrate_in_u(G), log_back, U, dU, f);
    free_expr(U); free_expr(dU);
    return r;
}

// --- u = L = c + d·x ---

// a and b proportional: a·lc(b) = b·lc(a)
static bool proportional(const Polynomial* a, const Polynomial* b) {
    Rational lead_a, lead_b;
    rat_init(&lead_a); rat_init(&lead_b);
    poly_coeff(&lead_a, a, polynomial_degree(a));
    poly_coeff(&lead_b, b, polynomial_degree(b));
    Polynomial *left = poly_scale(a, &lead_b), *right = poly_scale(b, &lead_a), *difference = poly_subtract(left, right);
    bool same = poly_is_zero(difference);
    free_polynomial(left); free_polynomial(right); free_polynomial(difference);
    rat_clear(&lead_a); rat_clear(&lead_b);
    return same;
}

// the argument of exp/sin/cos e joined to *affine: false unless it is linear and proportional to the others
static bool join_argument(const Expr* argument, Polynomial** affine) {
    Expr* canonical = canonicalize((Expr*)argument);
    bool linear = canonical && canonical->type == EXPR_POLY && polynomial_degree(canonical->poly) == 1;
    bool ok = linear && (!*affine || proportional(canonical->poly, *affine));
    if (ok && !*affine) *affine = poly_copy(canonical->poly);
    free_expr(canonical);
    return ok;
}

// every exp/sin/cos argument in e is a rational multiple of one linear *affine (set by the first one met)
static bool common_affine(const Expr* e, Polynomial** affine) {
    switch (e->type) {
        case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return join_argument(e->fn_arg, affine);
        case EXPR_NEG: return common_affine(e->operand, affine);
        case EXPR_LN: return common_affine(e->ln_arg, affine);
        case EXPR_ATAN: case EXPR_SQRT: return common_affine(e->fn_arg, affine);
        case EXPR_BINOP: return common_affine(e->binop.left, affine) && common_affine(e->binop.right, affine);
        default: return true;
    }
}

// p(X) as one canonical polynomial (sin(7·((x - 5)/7) + 5) -> sin(7x))
static Expr* composed(const Polynomial* p, const void* X) {
    Expr* tree = expr_subst_x(&(Expr){ .type = EXPR_POLY, .poly = (Polynomial*)p }, X);
    Expr* canonical = canonicalize(tree);
    free_expr(tree);
    return canonical;
}

static Expr* shift_back(const Expr* F, const void* affine) { return expr_map_polys(F, composed, affine); }

// the shifted integrand's integral: all of integrate_sqrt when a root is left
static RischResult integrate_shifted(const Expr* g) {
    return expr_has_sqrt(g) ? integrate_sqrt(g) : integrate_in_u(g);
}

bool integrate_sqrt_shifted(const Expr* f, RischResult* out) {
    Polynomial* affine = NULL;
    bool applies = (expr_has_exp(f) || expr_has_trig(f)) && common_affine(f, &affine) && affine;
    Rational shift, slope;                                       // L = slope·x + shift
    rat_init(&shift); rat_init(&slope);
    if (applies) { poly_coeff(&shift, affine, 0); poly_coeff(&slope, affine, 1); applies = !rat_is_zero(&shift); }
    if (applies) {
        Rational inverse_slope, offset;                          // x = (u - shift)/slope
        rat_init(&inverse_slope); rat_init(&offset);
        Rational one = rat_one_val();
        rat_div(&inverse_slope, &one, &slope);
        rat_clear(&one);
        rat_mul(&offset, &shift, &inverse_slope);
        rat_neg(&offset, &offset);
        Polynomial* x_in_u = create_polynomial();
        add_term(x_in_u, &inverse_slope, 1); add_term(x_in_u, &offset, 0);
        Expr *X = create_poly_expr(x_in_u), *L = create_poly_expr(poly_copy(affine));
        Expr* g = create_mul(expr_map_polys(f, composed, X), create_const_rat(&inverse_slope));
        Expr* dU = create_const_rat(&slope);
        *out = back_in_x(integrate_shifted(g), shift_back, L, dU, f);
        free_expr(X); free_expr(L); free_expr(g); free_expr(dU);
        rat_clear(&inverse_slope); rat_clear(&offset);
    }
    rat_clear(&shift); rat_clear(&slope);
    free_polynomial(affine);
    return applies;
}

RischResult integrate_sqrt_substituted(const Expr* f) {
    RischResult r = { RISCH_UNSUPPORTED, NULL, NULL };
    Polynomial* L = find_linear_root(f);
    if (L) { r = through_root(f, L); free_polynomial(L); if (r.status != RISCH_UNSUPPORTED) return r; }
    int k = 0;
    Expr* G = expr_has_ln(f) ? log_form(f, &k) : NULL;
    if (G && k == -1) { r = through_log(f, G); }
    free_expr(G);
    return r;
}
