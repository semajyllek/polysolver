#include "expression.h"
#include "polynomial.h"
#include "factor.h"
#include "strbuf.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include "roots.h"
#include "qsurd.h"
#include "pfrac.h"
#include "paramexpr.h"

// --- constructors ---

Expr* create_const_rat(const Rational* value) {
    Expr* e = malloc(sizeof(Expr));
    e->type = EXPR_CONST;
    rat_init_set(&e->constant, value);
    return e;
}

Expr* create_const(long value) {
    Rational r = rat_from_int(value);
    Expr* e = create_const_rat(&r);
    rat_clear(&r);
    return e;
}

Expr* create_const_str(const char* literal) {
    Rational r;
    rat_init(&r);
    if (!rat_parse_literal(&r, literal)) mpq_set_si(r.val, 0, 1);
    Expr* e = create_const_rat(&r);
    rat_clear(&r);
    return e;
}

Expr* create_var(const char* name) {
    Expr* e = malloc(sizeof(Expr));
    e->type = strcmp(name, "x") == 0 ? EXPR_VAR : EXPR_PARAM;   // every other name is a parameter, never a second x
    e->var_name = strdup(name);
    return e;
}

Expr* create_pfrac(struct PFrac* value) {
    Expr* e = malloc(sizeof(Expr));
    e->type = EXPR_PFRAC;
    e->pfrac = value;
    return e;
}

static Expr* create_binop(BinOp op, Expr* left, Expr* right) {
    Expr* e = malloc(sizeof(Expr));
    e->type = EXPR_BINOP;
    e->binop.op = op;
    e->binop.left = left;
    e->binop.right = right;
    return e;
}

Expr* create_add(Expr* left, Expr* right) { return create_binop(OP_ADD, left, right); }
Expr* create_sub(Expr* left, Expr* right) { return create_binop(OP_SUB, left, right); }
Expr* create_mul(Expr* left, Expr* right) { return create_binop(OP_MUL, left, right); }
Expr* create_div(Expr* numerator, Expr* denominator) { return create_binop(OP_DIV, numerator, denominator); }
Expr* create_pow(Expr* base, Expr* exponent) { return create_binop(OP_POW, base, exponent); }

Expr* create_neg(Expr* operand) {
    Expr* e = malloc(sizeof(Expr));
    e->type = EXPR_NEG;
    e->operand = operand;
    return e;
}

Expr* create_poly_expr(Polynomial* poly) {
    Expr* e = malloc(sizeof(Expr));
    e->type = EXPR_POLY;
    e->poly = poly;
    return e;
}

Expr* create_rational_fn(Polynomial* num, Polynomial* den) {
    Expr* e = malloc(sizeof(Expr));
    e->type = EXPR_RATIONAL_FN;
    e->ratfn.num = num;
    e->ratfn.den = den;
    return e;
}

Expr* create_ln(Expr* arg) {
    Expr* e = malloc(sizeof(Expr));
    e->type = EXPR_LN;
    e->ln_arg = arg;
    return e;
}

static Expr* create_unary_fn(ExprType type, Expr* arg) {
    Expr* e = malloc(sizeof(Expr));
    e->type = type;
    e->fn_arg = arg;
    return e;
}

Expr* create_atan(Expr* arg) { return create_unary_fn(EXPR_ATAN, arg); }
Expr* create_exp(Expr* arg) { return create_unary_fn(EXPR_EXP, arg); }
Expr* create_sin(Expr* arg) { return create_unary_fn(EXPR_SIN, arg); }
Expr* create_cos(Expr* arg) { return create_unary_fn(EXPR_COS, arg); }
Expr* create_function(ExprType type, Expr* arg) { return create_unary_fn(type, arg); }
Expr* create_binop_expr(BinOp op, Expr* left, Expr* right) { return create_binop(op, left, right); }
bool is_inverse_function(ExprType type) { return type >= EXPR_ASIN && type <= EXPR_ATANH; }
bool is_special_function(ExprType type) { return type >= EXPR_ERF && type <= EXPR_FRESNEL_C; }

Expr* create_elliptic(ExprType type, Expr* phi, Expr* m) {
    Expr* e = calloc(1, sizeof(Expr));
    e->type = type;
    e->elliptic.phi = phi;
    e->elliptic.m = m;
    return e;
}

Expr* create_elliptic_pi(Expr* n, Expr* phi, Expr* m) {
    Expr* e = create_elliptic(EXPR_ELLIPTIC_PI, phi, m);
    e->elliptic.n = n;
    return e;
}

// an elliptic node of e's kind with new arguments (n NULL for F and E); takes all three
static Expr* elliptic_like(const Expr* e, Expr* n, Expr* phi, Expr* m) {
    return e->type == EXPR_ELLIPTIC_PI ? create_elliptic_pi(n, phi, m) : create_elliptic(e->type, phi, m);
}

Expr* create_rootsum(Polynomial* q, Polynomial** s, int s_deg) {
    Expr* e = malloc(sizeof(Expr));
    e->type = EXPR_ROOTSUM;
    e->rootsum.q = q;
    e->rootsum.s = s;
    e->rootsum.s_deg = s_deg;
    e->rootsum.c = NULL;
    return e;
}

Expr* create_rootsum_terms(Polynomial* q, Expr** c) {
    Expr* e = create_rootsum(q, NULL, -1);
    e->rootsum.c = c;
    return e;
}
Expr* create_sqrt(Expr* arg) { return create_unary_fn(EXPR_SQRT, arg); }

// the term c_i = Σ_k [t^i]s[k]·x^k of an s-form RootSum, NULL when it is 0
static Expr* rootsum_term(const Expr* F, int i) {
    Polynomial* p = create_polynomial();
    Rational k;
    rat_init(&k);
    for (int e = 0; e <= F->rootsum.s_deg; e++) { poly_coeff(&k, F->rootsum.s[e], i); add_term(p, &k, e); }
    rat_clear(&k);
    if (poly_is_zero(p)) { free_polynomial(p); return NULL; }
    return create_poly_expr(p);
}

// Σ c_k·X^k
static Expr* poly_of_expr(const Polynomial* p, const Expr* X) {
    Expr* sum = NULL;
    for (const Term* t = p->head; t; t = t->next) {
        Expr* c = create_const_rat(&t->coeff);
        if (t->exponent == 0) { sum = expr_append_sum(sum, c); continue; }
        Expr* xk = t->exponent == 1 ? expr_copy(X) : create_pow(expr_copy(X), create_const(t->exponent));
        sum = expr_append_sum(sum, rat_is_one(&t->coeff) ? (free_expr(c), xk) : create_mul(c, xk));
    }
    return sum ? sum : create_const(0);
}

// the fraction mapper and its context, for RootSum terms
typedef struct {
    Expr* (*frac)(const Polynomial*, const Polynomial*, const void*);
    const void* ctx;
} FracMap;

static Expr* map_term(const Expr* c, const void* m) {
    const FracMap* fm = m;
    return expr_map_fractions(c, fm->frac, fm->ctx);
}

Expr* expr_map_fractions(const Expr* e, Expr* (*frac)(const Polynomial*, const Polynomial*, const void*), const void* ctx) {
    switch (e->type) {
        case EXPR_VAR: { Polynomial* x = create_polynomial(); Rational one = rat_one_val(); add_term(x, &one, 1); rat_clear(&one);
                         Expr* r = frac(x, NULL, ctx); free_polynomial(x); return r; }
        case EXPR_POLY: return frac(e->poly, NULL, ctx);
        case EXPR_RATIONAL_FN: return frac(e->ratfn.num, e->ratfn.den, ctx);
        case EXPR_NEG: return create_neg(expr_map_fractions(e->operand, frac, ctx));
        case EXPR_LN: return create_ln(expr_map_fractions(e->ln_arg, frac, ctx));
        case EXPR_ATAN: return create_atan(expr_map_fractions(e->fn_arg, frac, ctx));
        case EXPR_EXP: return create_exp(expr_map_fractions(e->fn_arg, frac, ctx));
        case EXPR_SIN: return create_sin(expr_map_fractions(e->fn_arg, frac, ctx));
        case EXPR_COS: return create_cos(expr_map_fractions(e->fn_arg, frac, ctx));
        case EXPR_SQRT: return create_sqrt(expr_map_fractions(e->fn_arg, frac, ctx));
        case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: return create_unary_fn(e->type, expr_map_fractions(e->fn_arg, frac, ctx));
        case EXPR_ERF: case EXPR_ERFI: case EXPR_EI: case EXPR_LI: case EXPR_SI: case EXPR_CI: case EXPR_FRESNEL_S: case EXPR_FRESNEL_C: return create_unary_fn(e->type, expr_map_fractions(e->fn_arg, frac, ctx));
        case EXPR_BINOP: return create_binop(e->binop.op, expr_map_fractions(e->binop.left, frac, ctx), expr_map_fractions(e->binop.right, frac, ctx));
        case EXPR_ROOTSUM: return rootsum_map_terms(e, map_term, &(FracMap){ frac, ctx });
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI:
            return elliptic_like(e, e->elliptic.n ? expr_map_fractions(e->elliptic.n, frac, ctx) : NULL, expr_map_fractions(e->elliptic.phi, frac, ctx), expr_map_fractions(e->elliptic.m, frac, ctx));
        default: return expr_copy(e);                          // constants
    }
}

// a polynomial mapper as a fraction mapper: num and den each mapped
typedef struct {
    Expr* (*poly)(const Polynomial*, const void*);
    const void* ctx;
} PolyMap;

static Expr* poly_frac(const Polynomial* num, const Polynomial* den, const void* m) {
    const PolyMap* pm = m;
    Expr* n = pm->poly(num, pm->ctx);
    return den ? create_div(n, pm->poly(den, pm->ctx)) : n;
}

Expr* expr_map_polys(const Expr* e, Expr* (*poly)(const Polynomial*, const void*), const void* ctx) {
    return expr_map_fractions(e, poly_frac, &(PolyMap){ poly, ctx });
}

static Expr* poly_at(const Polynomial* p, const void* X) { return poly_of_expr(p, X); }

Expr* expr_subst_x(const Expr* e, const Expr* X) { return expr_map_polys(e, poly_at, X); }

Expr* rootsum_map_terms(const Expr* F, Expr* (*map)(const Expr*, const void*), const void* ctx) {
    int n = polynomial_degree(F->rootsum.q);
    Expr** c = calloc((size_t)n, sizeof(Expr*));
    bool ok = true;
    for (int i = 0; i < n && ok; i++) {
        Expr* t = F->rootsum.c ? (F->rootsum.c[i] ? expr_copy(F->rootsum.c[i]) : NULL) : rootsum_term(F, i);
        if (t) { c[i] = map(t, ctx); ok = c[i] != NULL; }
        free_expr(t);
    }
    if (ok) return create_rootsum_terms(poly_copy(F->rootsum.q), c);
    for (int i = 0; i < n; i++) free_expr(c[i]);
    free(c);
    return NULL;
}

Expr* create_trig(TrigKind kind, const Rational* angle) {
    Expr* e = malloc(sizeof(Expr));
    e->type = EXPR_TRIG;
    e->trig.kind = kind;
    rat_init_set(&e->trig.angle, angle);
    return e;
}

Expr* create_pi(void) {
    Rational one = rat_one_val();
    Expr* e = create_trig(TRIG_NONE, &one);
    rat_clear(&one);
    return e;
}

Expr* expr_copy(const Expr* e) {
    switch (e->type) {
        case EXPR_CONST: return create_const_rat(&e->constant);
        case EXPR_VAR: case EXPR_PARAM: return create_var(e->var_name);
        case EXPR_PFRAC: { PFrac* p = malloc(sizeof(PFrac)); *p = pq_copy(e->pfrac); return create_pfrac(p); }
        case EXPR_BINOP: return create_binop(e->binop.op, expr_copy(e->binop.left), expr_copy(e->binop.right));
        case EXPR_NEG: return create_neg(expr_copy(e->operand));
        case EXPR_POLY: return create_poly_expr(poly_copy(e->poly));
        case EXPR_RATIONAL_FN: return create_rational_fn(poly_copy(e->ratfn.num), poly_copy(e->ratfn.den));
        case EXPR_LN: return create_ln(expr_copy(e->ln_arg));
        case EXPR_ATAN: return create_atan(expr_copy(e->fn_arg));
        case EXPR_EXP: return create_exp(expr_copy(e->fn_arg));
        case EXPR_SIN: return create_sin(expr_copy(e->fn_arg));
        case EXPR_COS: return create_cos(expr_copy(e->fn_arg));
        case EXPR_SQRT: return create_sqrt(expr_copy(e->fn_arg));
        case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: return create_unary_fn(e->type, expr_copy(e->fn_arg));
        case EXPR_ERF: case EXPR_ERFI: case EXPR_EI: case EXPR_LI: case EXPR_SI: case EXPR_CI: case EXPR_FRESNEL_S: case EXPR_FRESNEL_C: return create_unary_fn(e->type, expr_copy(e->fn_arg));
        case EXPR_TRIG: return create_trig(e->trig.kind, &e->trig.angle);
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI:
            return elliptic_like(e, e->elliptic.n ? expr_copy(e->elliptic.n) : NULL, expr_copy(e->elliptic.phi), expr_copy(e->elliptic.m));
        case EXPR_ROOTSUM: {
            if (e->rootsum.c) {
                int n = polynomial_degree(e->rootsum.q);
                Expr** c = malloc((size_t)n * sizeof(Expr*));
                for (int i = 0; i < n; i++) c[i] = e->rootsum.c[i] ? expr_copy(e->rootsum.c[i]) : NULL;
                return create_rootsum_terms(poly_copy(e->rootsum.q), c);
            }
            Polynomial** s = malloc((size_t)(e->rootsum.s_deg + 1) * sizeof(Polynomial*));
            for (int k = 0; k <= e->rootsum.s_deg; k++) s[k] = poly_copy(e->rootsum.s[k]);
            return create_rootsum(poly_copy(e->rootsum.q), s, e->rootsum.s_deg);
        }
    }
    return NULL;
}

// a node of this type anywhere in e
static bool has_type(const Expr* e, ExprType t) {
    if (e->type == t) return true;
    switch (e->type) {
        case EXPR_BINOP: return has_type(e->binop.left, t) || has_type(e->binop.right, t);
        case EXPR_NEG: return has_type(e->operand, t);
        case EXPR_LN: return has_type(e->ln_arg, t);
        case EXPR_ATAN: case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return has_type(e->fn_arg, t);
        case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: return has_type(e->fn_arg, t);
        case EXPR_ERF: case EXPR_ERFI: case EXPR_EI: case EXPR_LI: case EXPR_SI: case EXPR_CI: case EXPR_FRESNEL_S: case EXPR_FRESNEL_C: return has_type(e->fn_arg, t);
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI:
            return has_type(e->elliptic.phi, t) || has_type(e->elliptic.m, t) || (e->elliptic.n && has_type(e->elliptic.n, t));
        default: return false;
    }
}

bool expr_has_exp(const Expr* e) { return has_type(e, EXPR_EXP); }
// one walk (it guards hot entry points such as simplify and integrate_sqrt)
bool expr_has_param(const Expr* e) {
    switch (e->type) {
        case EXPR_PARAM: case EXPR_PFRAC: return true;
        case EXPR_BINOP: return expr_has_param(e->binop.left) || expr_has_param(e->binop.right);
        case EXPR_NEG: return expr_has_param(e->operand);
        case EXPR_LN: return expr_has_param(e->ln_arg);
        case EXPR_ATAN: case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return expr_has_param(e->fn_arg);
        case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: return expr_has_param(e->fn_arg);
        case EXPR_ERF: case EXPR_ERFI: case EXPR_EI: case EXPR_LI: case EXPR_SI: case EXPR_CI: case EXPR_FRESNEL_S: case EXPR_FRESNEL_C: return expr_has_param(e->fn_arg);
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI:
            return expr_has_param(e->elliptic.phi) || expr_has_param(e->elliptic.m) || (e->elliptic.n && expr_has_param(e->elliptic.n));
        default: return false;
    }
}
bool expr_has_ln(const Expr* e) { return has_type(e, EXPR_LN); }
bool expr_has_trig(const Expr* e) { return has_type(e, EXPR_SIN) || has_type(e, EXPR_COS); }
bool expr_has_atan(const Expr* e) { return has_type(e, EXPR_ATAN); }
bool expr_has_inverse(const Expr* e) {
    for (ExprType t = EXPR_ASIN; t <= EXPR_ATANH; t++) if (has_type(e, t)) return true;
    return false;
}

bool expr_has_rootsum(const Expr* e) {
    if (e->type == EXPR_ROOTSUM) return true;
    if (e->type == EXPR_BINOP) return expr_has_rootsum(e->binop.left) || expr_has_rootsum(e->binop.right);
    return e->type == EXPR_NEG && expr_has_rootsum(e->operand);
}

// --- memory ---

void free_expr(Expr* expr) {
    if (!expr) return;
    switch (expr->type) {
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI:
            free_expr(expr->elliptic.phi);
            free_expr(expr->elliptic.m);
            free_expr(expr->elliptic.n);
            break;
        case EXPR_VAR: case EXPR_PARAM:
            free(expr->var_name);
            break;
        case EXPR_PFRAC:
            pq_free(expr->pfrac);
            free(expr->pfrac);
            break;
        case EXPR_BINOP:
            free_expr(expr->binop.left);
            free_expr(expr->binop.right);
            break;
        case EXPR_NEG:
            free_expr(expr->operand);
            break;
        case EXPR_POLY:
            free_polynomial(expr->poly);
            break;
        case EXPR_RATIONAL_FN:
            free_polynomial(expr->ratfn.num);
            free_polynomial(expr->ratfn.den);
            break;
        case EXPR_LN:
            free_expr(expr->ln_arg);
            break;
        case EXPR_ATAN:
        case EXPR_SQRT:
        case EXPR_EXP:
        case EXPR_SIN:
        case EXPR_COS:
        case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH:
        case EXPR_ERF: case EXPR_ERFI: case EXPR_EI: case EXPR_LI: case EXPR_SI: case EXPR_CI: case EXPR_FRESNEL_S: case EXPR_FRESNEL_C:
            free_expr(expr->fn_arg);
            break;
        case EXPR_ROOTSUM:
            if (expr->rootsum.c)
                for (int i = 0; i < polynomial_degree(expr->rootsum.q); i++) free_expr(expr->rootsum.c[i]);
            free(expr->rootsum.c);
            free_polynomial(expr->rootsum.q);
            for (int k = 0; k <= expr->rootsum.s_deg; k++) free_polynomial(expr->rootsum.s[k]);
            free(expr->rootsum.s);
            break;
        case EXPR_TRIG:
            rat_clear(&expr->trig.angle);
            break;
        case EXPR_CONST:
            rat_clear(&expr->constant);
            break;
    }
    free(expr);
}

// --- output ---

// check if an expression is a negative constant
static bool is_neg_const(const Expr* e) {
    return e->type == EXPR_CONST && rat_is_negative(&e->constant);
}

// check if expr is the constant 1
static bool is_one_const(const Expr* e) {
    return e->type == EXPR_CONST && rat_is_one(&e->constant);
}

// check if expr is the constant -1
static bool is_neg_one_const(const Expr* e) {
    if (e->type != EXPR_CONST) return false;
    Rational neg1 = rat_from_int(-1);
    bool result = rat_eq(&e->constant, &neg1);
    rat_clear(&neg1);
    return result;
}

// check if an expression is a negative-leading term (neg const, or neg const * something)
static bool is_negative_term(const Expr* e) {
    if (is_neg_const(e)) return true;
    if (e->type == EXPR_NEG) return true;
    if (e->type == EXPR_BINOP && e->binop.op == OP_MUL && is_neg_const(e->binop.left)) return true;
    return false;
}

// a positive rational, or a positive element p + q·sqrt(m) (decided exactly)
static bool positive_constant(const Expr* e) {
    if (e->type == EXPR_CONST) return mpq_sgn(e->constant.val) > 0;
    QSurd a;
    qs_init(&a);
    bool pos = qs_parse(e, &a) && qs_sign(&a) > 0;
    qs_clear(&a);
    return pos;
}

// positive for every real x by its shape: positive constants and exp(...) combined by + · /
// (exp(x) + 1, 2·exp(x)), so ln of it needs no abs
static bool evidently_positive(const Expr* e) {
    switch (e->type) {
        case EXPR_EXP: return true;
        case EXPR_POLY: return polynomial_degree(e->poly) == 0 && !rat_is_negative(&e->poly->head->coeff);
        case EXPR_BINOP:
            return (e->binop.op == OP_ADD || e->binop.op == OP_MUL || e->binop.op == OP_DIV)
                && evidently_positive(e->binop.left) && evidently_positive(e->binop.right);
        default: return positive_constant(e);
    }
}

static void expr_to_string_impl(const Expr* expr, StrBuf* sb);
static void emit_factor(const Expr* e, StrBuf* sb);
static bool is_sum(const Expr* e);

// emit a term with its sign flipped: -1/2 * ln(abs(x)) → 1/2 * ln(abs(x))
static char* factor_string(const Expr* e);

static void emit_negated_term(const Expr* expr, StrBuf* sb) {
    if (is_neg_const(expr)) {
        Rational pos; rat_init(&pos);
        rat_neg(&pos, &expr->constant);
        char* s = rat_to_string(&pos);
        sb_append(sb, s);
        free(s);
        rat_clear(&pos);
        return;
    }
    if (expr->type == EXPR_NEG) {
        emit_factor(expr->operand, sb);                   // -(x + 1) flipped: (x + 1), kept in parentheses
        return;
    }
    if (expr->type == EXPR_BINOP && expr->binop.op == OP_MUL
        && is_neg_const(expr->binop.left)) {
        Rational pos; rat_init(&pos);
        rat_neg(&pos, &expr->binop.left->constant);
        if (rat_is_one(&pos)) {
            emit_factor(expr->binop.right, sb);
        } else {                                          // k * -f as -k * f: the caller flips its operator
            char *s = rat_to_string(&pos), *f = factor_string(expr->binop.right);
            if (f[0] == '-') sb_append(sb, "-");
            sb_append(sb, s);
            sb_append(sb, " * ");
            sb_append(sb, f[0] == '-' ? f + 1 : f);
            free(s); free(f);
        }
        rat_clear(&pos);
        return;
    }
    expr_to_string_impl(expr, sb);
}

// a polynomial whose leading coefficient is negative (it prints with a leading "-")
static bool leading_minus_poly(const Expr* e) {
    return e->type == EXPR_POLY && e->poly->head && rat_is_negative(&e->poly->head->coeff);
}

// a product led by a one-term polynomial with a negative coefficient: -1/3x^3 * ln(abs(x))
static bool negative_monomial_product(const Expr* e) {
    return e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)
        && leading_minus_poly(e->binop.left) && !e->binop.left->poly->head->next;
}

// " op e" after a left operand, or " flipped e" without e's leading '-': in a sum, a + -t... reads as
// a - t... (the '-' binds to t's first term alone, whatever follows), and a - -t as a + t when t is no sum
static void emit_signed(const Expr* e, const char* op, const char* flipped, StrBuf* sb) {
    StrBuf rs = sb_new();
    expr_to_string_impl(e, &rs);
    char* str = sb_finish(&rs);
    bool minus = str[0] == '-';
    sb_append(sb, minus ? flipped : op);
    sb_append(sb, str + minus);
    free(str);
}

// " op −e" after a left operand, or " flipped" when −e still prints with a leading '-'
static void emit_negated_after(const Expr* e, const char* op, const char* flipped, StrBuf* sb) {
    StrBuf b = sb_new();
    emit_negated_term(e, &b);
    char* text = sb_finish(&b);
    bool minus = text[0] == '-';
    sb_append(sb, minus ? flipped : op);
    sb_append(sb, text + minus);
    free(text);
}

// emit a + b, absorbing negative right-hand sides as subtraction
static void emit_add(const Expr* left, const Expr* right, StrBuf* sb) {
    expr_to_string_impl(left, sb);
    if (is_negative_term(right) && !leading_minus_poly(right) && !negative_monomial_product(right)) emit_negated_after(right, " - ", " + ", sb);
    else emit_signed(right, " + ", " - ", sb);         // a + -x^2 + 3 -> a - x^2 + 3
}

// emit a - b: a sum on the right in parentheses, a negative term as addition
static void emit_sub(const Expr* left, const Expr* right, StrBuf* sb) {
    expr_to_string_impl(left, sb);
    if (is_sum(right)) { sb_append(sb, " - "); emit_factor(right, sb); }
    else if (is_negative_term(right)) emit_negated_after(right, " + ", " - ", sb);
    else emit_signed(right, " - ", " + ", sb);
}

// true for a sum that needs parentheses as a factor: a+b, a-b, or a multi-term polynomial
static bool is_sum(const Expr* e) {
    if (e->type == EXPR_BINOP) return e->binop.op == OP_ADD || e->binop.op == OP_SUB;
    if (e->type == EXPR_PFRAC) return e->pfrac->num.n > 1 && mv_is_const(&e->pfrac->den);
    return e->type == EXPR_POLY && e->poly->head && e->poly->head->next;
}

// emit an operand, parenthesized when it is a sum
static void emit_factor(const Expr* e, StrBuf* sb) {
    bool p = is_sum(e);
    if (p) sb_append(sb, "(");
    expr_to_string_impl(e, sb);
    if (p) sb_append(sb, ")");
}

// emit a * b, eliding coefficients of 1 and -1
static bool is_trig_ratio(const Expr* e, ExprType top, ExprType bottom);

// a / tan(u) for a times cot = cos(u)/sin(u)
static void emit_over_tan(const Expr* a, const Expr* cot, StrBuf* sb) {
    emit_factor(a, sb);
    sb_append(sb, " / tan(");
    expr_to_string_impl(cot->binop.left->fn_arg, sb);
    sb_append(sb, ")");
}

// the negation of a printed product or call: its leading minus dropped, or one added
static void append_negated(StrBuf* sb, char* text) {
    sb_append(sb, text[0] == '-' ? text + 1 : "-");
    if (text[0] != '-') sb_append(sb, text);
    free(text);
}

// e as a factor, into a new string
static char* factor_string(const Expr* e) {
    StrBuf b = sb_new();
    emit_factor(e, &b);
    return sb_finish(&b);
}

// a * b with b's leading minus moved to the front (a * -1/2 as -a * 1/2, -a * -b as a * b)
static void emit_product(const Expr* left, const Expr* right, StrBuf* sb) {
    char *a = factor_string(left), *b = factor_string(right);
    bool flip = b[0] == '-', a_minus = a[0] == '-';
    if (flip && !a_minus) sb_append(sb, "-");
    sb_append(sb, flip && a_minus ? a + 1 : a);
    sb_append(sb, " * ");
    sb_append(sb, flip ? b + 1 : b);
    free(a); free(b);
}

static void emit_mul(const Expr* left, const Expr* right, StrBuf* sb) {
    bool minus_one = right->type == EXPR_BINOP && right->binop.op == OP_MUL && is_neg_one_const(right->binop.left);
    if ((right->type == EXPR_NEG || minus_one) && !is_neg_one_const(left) && left->type != EXPR_NEG) {   // a * -b: -a * b
        StrBuf b = sb_new();
        emit_mul(left, minus_one ? right->binop.right : right->operand, &b);
        append_negated(sb, sb_finish(&b));
        return;
    }
    if (is_one_const(left)) {
        emit_factor(right, sb);
    } else if (is_neg_one_const(left)) {
        append_negated(sb, factor_string(right));
    } else if (is_trig_ratio(right, EXPR_COS, EXPR_SIN)) {         // a * cos(u)/sin(u) as a / tan(u)
        emit_over_tan(left, right, sb);
    } else if (right->type == EXPR_BINOP && right->binop.op == OP_MUL && is_trig_ratio(right->binop.left, EXPR_COS, EXPR_SIN)) {
        emit_over_tan(left, right->binop.left, sb);                 // a * (cos(u)/sin(u) * b) as a / tan(u) * b
        sb_append(sb, " * ");
        emit_factor(right->binop.right, sb);
    } else emit_product(left, right, sb);
}

// top(u)/bottom(u) with one argument u
static bool is_trig_ratio(const Expr* e, ExprType top, ExprType bottom) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_DIV) return false;
    const Expr *l = e->binop.left, *r = e->binop.right;
    if (l->type != top || r->type != bottom) return false;
    char *a = expr_to_string(l->fn_arg), *b = expr_to_string(r->fn_arg);
    bool same = strcmp(a, b) == 0;
    free(a); free(b);
    return same;
}

// sin(u)/cos(u), printed as tan(u)
static bool is_tan(const Expr* e) { return is_trig_ratio(e, EXPR_SIN, EXPR_COS); }

bool expr_is_tan_ratio(const Expr* e) { return is_tan(e) || is_trig_ratio(e, EXPR_COS, EXPR_SIN); }

Expr* expr_inverses_folded(const Expr* e) {
    if (e->type == EXPR_LN && e->ln_arg->type == EXPR_EXP) return expr_copy(e->ln_arg->fn_arg);
    if (e->type == EXPR_ATAN && is_tan(e->fn_arg)) return expr_copy(e->fn_arg->binop.left->fn_arg);
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, expr_inverses_folded(e->binop.left), expr_inverses_folded(e->binop.right));
    if (e->type == EXPR_NEG) return create_neg(expr_inverses_folded(e->operand));
    return expr_copy(e);
}

// emit a / b with minimal parenthesization
static void emit_div(const Expr* left, const Expr* right, StrBuf* sb) {
    bool lp = is_sum(left);
    bool monic_power = right->type == EXPR_POLY && right->poly->head && !right->poly->head->next && rat_is_one(&right->poly->head->coeff);
    bool power = right->type == EXPR_BINOP && right->binop.op == OP_POW && right->binop.left->type == EXPR_PFRAC   // / (c*g - d*f)^3
              && !is_neg_const(right->binop.right);
    bool rp = (right->type == EXPR_BINOP && !is_tan(right) && !power) || is_sum(right) || (right->type == EXPR_POLY && !monic_power)   // / (3x), not / 3x
           || (right->type == EXPR_PFRAC && !pq_is_atomic(right->pfrac) && !pq_is_power(right->pfrac))                                                // / (2*a)
           || (right->type == EXPR_CONST && mpz_cmp_ui(mpq_denref(right->constant.val), 1) != 0)                                                      // / (1/2)
           || right->type == EXPR_RATIONAL_FN                                                                                                           // / ((1) / (x))
           || right->type == EXPR_NEG;                                                                                                                  // / (-2 * y), not / -2 * y
    if (lp) sb_append(sb, "(");
    expr_to_string_impl(left, sb);
    if (lp) sb_append(sb, ")");
    sb_append(sb, " / ");
    if (rp) sb_append(sb, "(");
    expr_to_string_impl(right, sb);
    if (rp) sb_append(sb, ")");
}

// the exponent: parentheses around a fraction or anything but a plain number (2^(1/6), not 2^1/6)
static void emit_exponent(const Expr* exp, StrBuf* sb) {
    const Expr *l = exp->binop.left, *r = exp->binop.right;   // a parsed 1/3: (1/3), not (1 / 3)
    if (exp->type == EXPR_BINOP && exp->binop.op == OP_DIV && l->type == EXPR_CONST && r->type == EXPR_CONST) {
        sb_append(sb, "(");
        expr_to_string_impl(l, sb);
        sb_append(sb, "/");
        expr_to_string_impl(r, sb);
        sb_append(sb, ")");
        return;
    }
    bool plain = exp->type == EXPR_CONST && mpz_cmp_ui(mpq_denref(exp->constant.val), 1) == 0 && !is_neg_const(exp);
    if (!plain) sb_append(sb, "(");
    expr_to_string_impl(exp, sb);
    if (!plain) sb_append(sb, ")");
}

// x alone: a polynomial base that needs no parentheses
static bool is_plain_x(const Expr* e) {
    return e->type == EXPR_POLY && e->poly->head && !e->poly->head->next && e->poly->head->exponent == 1 && rat_is_one(&e->poly->head->coeff);
}

// emit base^exp, rendering negative exponents as fractions
static void emit_pow(const Expr* base, const Expr* exp, StrBuf* sb) {
    if (is_neg_const(exp)) {
        Rational pos_exp; rat_init(&pos_exp);
        rat_neg(&pos_exp, &exp->constant);
        sb_append(sb, "1/(");
        expr_to_string_impl(base, sb);
        sb_append(sb, ")");
        if (!rat_is_one(&pos_exp)) {
            sb_append(sb, "^");
            Expr* e = create_const_rat(&pos_exp);
            emit_exponent(e, sb);
            free_expr(e);
        }
        rat_clear(&pos_exp);
        return;
    }
    bool needs_parens = (base->type == EXPR_BINOP && !is_tan(base)) || (base->type == EXPR_POLY && !is_plain_x(base)) || base->type == EXPR_RATIONAL_FN
                     || (base->type == EXPR_PFRAC && !pq_is_atomic(base->pfrac));
    if (needs_parens) sb_append(sb, "(");
    expr_to_string_impl(base, sb);
    if (needs_parens) sb_append(sb, ")");
    sb_append(sb, "^");
    emit_exponent(exp, sb);
}

// cos(pi/7), sin(3*pi/10), ...
static void emit_trig(const Expr* e, StrBuf* sb) {
    static const char* names[] = { "", "cos", "sin", "cot", "csc" };
    if (e->trig.kind == TRIG_NONE) { sb_append(sb, "pi"); return; } // create_pi: angle 1
    const mpq_t* a = &e->trig.angle.val;
    sb_appendf(sb, "%s(", names[e->trig.kind]);
    if (mpz_cmp_ui(mpq_numref(*a), 1) != 0) { sb_append_owned(sb, mpz_get_str(NULL, 10, mpq_numref(*a))); sb_append(sb, "*"); }
    sb_append(sb, "pi");
    if (mpz_cmp_ui(mpq_denref(*a), 1) != 0) { sb_append(sb, "/"); sb_append_owned(sb, mpz_get_str(NULL, 10, mpq_denref(*a))); }
    sb_append(sb, ")");
}

// one x^k term of a bivariate S(t, x) whose coefficient c is a polynomial in t
static void emit_tx_term(StrBuf* sb, const Polynomial* c, int k) {
    bool first = sb->len == 0 || sb->buf[sb->len - 1] == '(';
    bool mono = c->head && !c->head->next;          // single term: fold its sign
    bool neg = mono && rat_is_negative(&c->head->coeff);
    if (!first) sb_append(sb, neg ? " - " : " + ");
    else if (neg) sb_append(sb, "-");
    Polynomial* shown = mono ? create_polynomial() : poly_copy(c);
    if (mono) { Rational a; rat_init(&a); rat_abs(&a, &c->head->coeff); add_term(shown, &a, c->head->exponent); rat_clear(&a); }
    bool unit = mono && c->head->exponent == 0 && rat_is_one(&shown->head->coeff);
    if (k == 0 || !unit) {
        if (!mono) sb_append(sb, "(");
        sb_append_owned(sb, poly_to_string_var(shown, "t"));
        if (!mono) sb_append(sb, ")");
        if (k > 0) sb_append(sb, "*");
    }
    if (k > 0) sb_append(sb, "x");
    if (k > 1) sb_appendf(sb, "^%d", k);
    free_polynomial(shown);
}

// c·t^i: c's sign folded into the sum, parentheses only around a sum, 1·t^i as t^i
static void emit_t_term(StrBuf* sb, const Expr* c, int i) {
    char* s = expr_to_string(c);
    bool sum = strstr(s + 1, " + ") || strstr(s + 1, " - ");
    bool neg = !sum && s[0] == '-';
    const char* body = neg ? s + 1 : s;
    if (sb->buf[sb->len - 1] != '(') sb_append(sb, neg ? " - " : " + ");
    else if (neg) sb_append(sb, "-");
    bool one = strcmp(body, "1") == 0 && i > 0;
    if (!one) sb_appendf(sb, sum && i > 0 ? "(%s)" : "%s", body);
    if (i > 0) sb_append(sb, one ? "t" : " * t");
    if (i > 1) sb_appendf(sb, "^%d", i);
    free(s);
}

// RootSum(q(t), t -> t * ln(S(t, x)))
static void emit_rootsum(const Expr* e, StrBuf* sb) {
    sb_append(sb, "RootSum(");
    sb_append_owned(sb, poly_to_string_var(e->rootsum.q, "t"));
    sb_append(sb, ", t -> t * ln(");
    if (e->rootsum.c) {                                   // Σ t^i·c[i], c[0] (with θ's top power) first
        for (int i = 0; i < polynomial_degree(e->rootsum.q); i++)
            if (e->rootsum.c[i]) emit_t_term(sb, e->rootsum.c[i], i);
        sb_append(sb, "))");
        return;
    }
    for (int k = e->rootsum.s_deg; k >= 0; k--)
        if (!poly_is_zero(e->rootsum.s[k])) emit_tx_term(sb, e->rootsum.s[k], k);
    sb_append(sb, "))");
}

static void expr_to_string_impl(const Expr* expr, StrBuf* sb) {
    if (!expr) { sb_append(sb, "NULL"); return; }

    switch (expr->type) {
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI:
            sb_append(sb, expr->type == EXPR_ELLIPTIC_F ? "elliptic_f(" : expr->type == EXPR_ELLIPTIC_E ? "elliptic_e(" : "elliptic_pi(");
            if (expr->elliptic.n) { expr_to_string_impl(expr->elliptic.n, sb); sb_append(sb, ", "); }
            expr_to_string_impl(expr->elliptic.phi, sb);
            sb_append(sb, ", ");
            expr_to_string_impl(expr->elliptic.m, sb);
            sb_append(sb, ")");
            break;
        case EXPR_CONST: {
            char* s = rat_to_string(&expr->constant);
            sb_append(sb, s);
            free(s);
            break;
        }
        case EXPR_VAR: case EXPR_PARAM:
            sb_append(sb, expr->var_name);
            break;
        case EXPR_PFRAC:
            sb_append_owned(sb, pq_to_string(expr->pfrac));
            break;
        case EXPR_NEG: {
            if (is_neg_const(expr->operand) || (expr->operand->type == EXPR_BINOP && expr->operand->binop.op == OP_MUL
                && is_neg_const(expr->operand->binop.left))) { emit_negated_term(expr->operand, sb); break; }   // -(-k·F): k·F
            ExprType t = expr->operand->type;              // a function call needs no parentheses
            bool call = t == EXPR_EXP || t == EXPR_SIN || t == EXPR_COS || t == EXPR_LN || t == EXPR_ATAN || t == EXPR_SQRT || t == EXPR_TRIG || is_inverse_function(t)
                     || (t == EXPR_BINOP && expr->operand->binop.op != OP_ADD && expr->operand->binop.op != OP_SUB);
            if (call) { append_negated(sb, expr_to_string(expr->operand)); break; }   // -(-a * b): a * b
            sb_append(sb, "-(");
            expr_to_string_impl(expr->operand, sb);
            sb_append(sb, ")");
            break;
        }
        case EXPR_BINOP:
            switch (expr->binop.op) {
                case OP_ADD: emit_add(expr->binop.left, expr->binop.right, sb); break;
                case OP_SUB: emit_sub(expr->binop.left, expr->binop.right, sb); break;
                case OP_MUL: emit_mul(expr->binop.left, expr->binop.right, sb); break;
                case OP_DIV:
                    if (is_tan(expr) || is_trig_ratio(expr, EXPR_COS, EXPR_SIN)) {   // cos(u)/sin(u) as 1 / tan(u)
                        sb_append(sb, is_tan(expr) ? "tan(" : "1 / tan(");
                        expr_to_string_impl(expr->binop.left->fn_arg, sb);
                        sb_append(sb, ")");
                    } else emit_div(expr->binop.left, expr->binop.right, sb);
                    break;
                case OP_POW: emit_pow(expr->binop.left, expr->binop.right, sb); break;
            }
            break;
        case EXPR_POLY: {
            char* s = poly_to_string(expr->poly);
            sb_append(sb, s);
            free(s);
            break;
        }
        case EXPR_RATIONAL_FN: {
            sb_append(sb, "(");
            char* ns = poly_to_string(expr->ratfn.num);
            sb_append(sb, ns);
            free(ns);
            sb_append(sb, ") / (");
            char* ds = poly_to_string(expr->ratfn.den);
            sb_append(sb, ds);
            free(ds);
            sb_append(sb, ")");
            break;
        }
        case EXPR_LN:
            if (evidently_positive(expr->ln_arg)) {
                sb_append(sb, "ln(");                    // ln(3/2), ln(3 + 2 * sqrt(2)), ln(exp(x) + 1): no abs
                expr_to_string_impl(expr->ln_arg, sb);
                sb_append(sb, ")");
                break;
            }
            sb_append(sb, "ln(abs(");
            expr_to_string_impl(expr->ln_arg, sb);
            sb_append(sb, "))");
            break;
        case EXPR_ATAN:
        case EXPR_SQRT:
        case EXPR_EXP:
        case EXPR_SIN:
        case EXPR_COS:
        case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH:
        case EXPR_ERF: case EXPR_ERFI: case EXPR_EI: case EXPR_LI: case EXPR_SI: case EXPR_CI: case EXPR_FRESNEL_S: case EXPR_FRESNEL_C: {
            static const char* names[] = { [EXPR_ATAN] = "atan(", [EXPR_SQRT] = "sqrt(", [EXPR_EXP] = "exp(", [EXPR_SIN] = "sin(", [EXPR_COS] = "cos(",
                                           [EXPR_ASIN] = "asin(", [EXPR_ACOS] = "acos(", [EXPR_ASINH] = "asinh(", [EXPR_ACOSH] = "acosh(", [EXPR_ATANH] = "atanh(",
                                           [EXPR_ERF] = "erf(", [EXPR_ERFI] = "erfi(", [EXPR_EI] = "Ei(", [EXPR_LI] = "li(", [EXPR_SI] = "Si(",
                                           [EXPR_CI] = "Ci(", [EXPR_FRESNEL_S] = "fresnels(", [EXPR_FRESNEL_C] = "fresnelc(" };
            sb_append(sb, names[expr->type]);
            expr_to_string_impl(expr->fn_arg, sb);
            sb_append(sb, ")");
            break;
        }
        case EXPR_ROOTSUM:
            emit_rootsum(expr, sb);
            break;
        case EXPR_TRIG:
            emit_trig(expr, sb);
            break;
    }
}

char* expr_to_string(const Expr* expr) {
    StrBuf sb = sb_new();
    expr_to_string_impl(expr, &sb);
    return sb_finish(&sb);
}

void print_expr(const Expr* expr) {
    char* s = expr_to_string(expr);
    printf("%s", s);
    free(s);
}

// --- canonicalization ---

static Expr* wrap_poly(Polynomial* poly) {
    return create_poly_expr(poly);
}

static Expr* wrap_ratfn(Polynomial* num, Polynomial* den) {
    if (poly_is_zero(den)) { // division by zero is an error, not a value
        free_polynomial(num);
        free_polynomial(den);
        return NULL;
    }
    if (polynomial_degree(den) == 0) { // constant denominator: scale the numerator
        Rational inv;
        rat_init(&inv);
        mpq_inv(inv.val, den->head->coeff.val);
        Polynomial* c = poly_constant(&inv);
        Polynomial* scaled = poly_multiply(num, c);
        free_polynomial(c); free_polynomial(num); free_polynomial(den);
        rat_clear(&inv);
        return wrap_poly(scaled);
    }
    Polynomial* g = poly_gcd(num, den);
    if (!poly_is_zero(g) && polynomial_degree(g) > 0) {
        Polynomial* rn = poly_divide(num, g);
        Polynomial* rd = poly_divide(den, g);
        free_polynomial(num);
        free_polynomial(den);
        free_polynomial(g);
        num = rn;
        den = rd;
    } else {
        free_polynomial(g);
    }
    if (den->head != NULL && den->head->next == NULL &&
        den->head->exponent == 0 && rat_is_one(&den->head->coeff)) {
        free_polynomial(den);
        return wrap_poly(num);
    }
    return create_rational_fn(num, den);
}

// largest polynomial degree a power may produce (guards against x^999999999)
#define MAX_POW_DEGREE 100000

// exact integer exponent from a constant polynomial; false if not an integer or too large
static bool exact_int_exponent(const Polynomial* rp, long* out) {
    if (rp->head == NULL) { *out = 0; return true; }
    if (rp->head->exponent != 0 || rp->head->next != NULL) return false;
    const mpq_t* q = &rp->head->coeff.val;
    if (mpz_cmp_ui(mpq_denref(*q), 1) != 0) return false; // x^(1/2) is not a polynomial
    if (!mpz_fits_slong_p(mpq_numref(*q))) return false;
    *out = mpz_get_si(mpq_numref(*q));
    return true;
}

// lp^rp for a constant integer rp; consumes both
static Expr* canon_int_pow(Polynomial* lp, Polynomial* rp) {
    long exp;
    bool ok = exact_int_exponent(rp, &exp);
    free_polynomial(rp);
    long deg = polynomial_degree(lp) > 0 ? polynomial_degree(lp) : 1;
    long mag = exp < 0 ? -exp : exp;
    if (!ok || mag > MAX_POW_DEGREE / deg) { free_polynomial(lp); return NULL; }
    Polynomial* powered = poly_pow(lp, (unsigned)mag);
    free_polynomial(lp);
    if (exp >= 0) return wrap_poly(powered);
    Rational one = rat_one_val();
    Polynomial* num = poly_constant(&one);
    rat_clear(&one);
    return wrap_ratfn(num, powered);
}

// a fraction num/den of polynomials, owned
typedef struct {
    Polynomial *num, *den;
} Fraction;

static void fraction_free(Fraction* f) {
    free_polynomial(f->num);
    free_polynomial(f->den);
}

// base^exponent for a fraction base and a constant integer exponent ((2 + 3/x)^3); NULL otherwise; consumes both
static Expr* canon_ratfn_pow(Fraction base, Fraction exponent) {
    long power = 0;
    bool constant = polynomial_degree(exponent.den) == 0 && rat_is_one(&exponent.den->head->coeff);
    bool ok = constant && exact_int_exponent(exponent.num, &power);
    fraction_free(&exponent);
    long degree = polynomial_degree(base.num) > polynomial_degree(base.den) ? polynomial_degree(base.num)
                                                                           : polynomial_degree(base.den);
    long magnitude = power < 0 ? -power : power;
    if (!ok || magnitude > MAX_POW_DEGREE / (degree > 0 ? degree : 1)) { fraction_free(&base); return NULL; }
    Polynomial* num_power = poly_pow(base.num, (unsigned)magnitude);       // coprime already: no gcd needed
    Polynomial* den_power = poly_pow(base.den, (unsigned)magnitude);
    fraction_free(&base);
    return power >= 0 ? wrap_ratfn(num_power, den_power) : wrap_ratfn(den_power, num_power);   // zero base: NULL
}

static Expr* canon_poly_op(BinOp op, Polynomial* lp, Polynomial* rp) {
    switch (op) {
        case OP_ADD: {
            Polynomial* result = poly_add(lp, rp);
            free_polynomial(lp); free_polynomial(rp);
            return wrap_poly(result);
        }
        case OP_SUB: {
            Polynomial* result = poly_subtract(lp, rp);
            free_polynomial(lp); free_polynomial(rp);
            return wrap_poly(result);
        }
        case OP_MUL: {
            Polynomial* result = poly_multiply(lp, rp);
            free_polynomial(lp); free_polynomial(rp);
            return wrap_poly(result);
        }
        case OP_DIV:
            return wrap_ratfn(lp, rp);
        case OP_POW:
            return canon_int_pow(lp, rp);
    }
    free_polynomial(lp); free_polynomial(rp);
    return NULL;
}

static Polynomial* extract_poly(Expr* e) {
    if (e->type == EXPR_POLY) {
        Polynomial* p = e->poly;
        e->poly = NULL;
        return p;
    }
    return NULL;
}

static bool extract_ratfn(Expr* e, Polynomial** num, Polynomial** den) {
    if (e->type == EXPR_POLY) {
        *num = e->poly;
        e->poly = NULL;
        *den = create_polynomial();
        Rational one_r = rat_one_val();
        add_term(*den, &one_r, 0);
        rat_clear(&one_r);
        return true;
    }
    if (e->type == EXPR_RATIONAL_FN) {
        *num = e->ratfn.num;
        *den = e->ratfn.den;
        e->ratfn.num = NULL;
        e->ratfn.den = NULL;
        return true;
    }
    return false;
}

Expr* canonicalize(Expr* expr) {
    if (!expr) return NULL;

    switch (expr->type) {
        case EXPR_CONST: {
            Polynomial* p = create_polynomial();
            add_term(p, &expr->constant, 0);
            return wrap_poly(p);
        }
        case EXPR_VAR: {
            Polynomial* p = create_polynomial();
            Rational one_r = rat_one_val();
            add_term(p, &one_r, 1);
            rat_clear(&one_r);
            return wrap_poly(p);
        }
        case EXPR_NEG: {
            Expr* inner = canonicalize(expr->operand);
            if (!inner) return NULL;
            if (inner->type == EXPR_POLY) {
                Polynomial* neg = create_polynomial();
                Term* t = inner->poly->head;
                while (t) {
                    Rational neg_c;
                    rat_init(&neg_c);
                    rat_neg(&neg_c, &t->coeff);
                    add_term(neg, &neg_c, t->exponent);
                    rat_clear(&neg_c);
                    t = t->next;
                }
                free_expr(inner);
                return wrap_poly(neg);
            }
            if (inner->type == EXPR_RATIONAL_FN) {
                Polynomial* neg_num = create_polynomial();
                Term* t = inner->ratfn.num->head;
                while (t) {
                    Rational neg_c;
                    rat_init(&neg_c);
                    rat_neg(&neg_c, &t->coeff);
                    add_term(neg_num, &neg_c, t->exponent);
                    rat_clear(&neg_c);
                    t = t->next;
                }
                Polynomial* den = poly_copy(inner->ratfn.den);
                free_expr(inner);
                return wrap_ratfn(neg_num, den);
            }
            free_expr(inner);
            return NULL;
        }
        case EXPR_BINOP: {
            Expr* left = canonicalize(expr->binop.left);
            Expr* right = canonicalize(expr->binop.right);
            if (!left || !right) {
                free_expr(left); free_expr(right);
                return NULL;
            }
            if (left->type == EXPR_POLY && right->type == EXPR_POLY) {
                Polynomial* lp = extract_poly(left);
                Polynomial* rp = extract_poly(right);
                free(left); free(right);
                return canon_poly_op(expr->binop.op, lp, rp);
            }
            Polynomial *ln, *ld, *rn, *rd;
            if (!extract_ratfn(left, &ln, &ld) || !extract_ratfn(right, &rn, &rd)) {
                free_expr(left); free_expr(right);
                return NULL;
            }
            free(left); free(right);

            switch (expr->binop.op) {
                case OP_ADD: case OP_SUB: {
                    Polynomial* ad = poly_multiply(ln, rd);
                    Polynomial* cb = poly_multiply(rn, ld);
                    Polynomial* num = (expr->binop.op == OP_ADD) ?
                        poly_add(ad, cb) : poly_subtract(ad, cb);
                    Polynomial* den = poly_multiply(ld, rd);
                    free_polynomial(ad); free_polynomial(cb);
                    free_polynomial(ln); free_polynomial(ld);
                    free_polynomial(rn); free_polynomial(rd);
                    return wrap_ratfn(num, den);
                }
                case OP_MUL: {
                    Polynomial* num = poly_multiply(ln, rn);
                    Polynomial* den = poly_multiply(ld, rd);
                    free_polynomial(ln); free_polynomial(ld);
                    free_polynomial(rn); free_polynomial(rd);
                    return wrap_ratfn(num, den);
                }
                case OP_DIV: {
                    Polynomial* num = poly_multiply(ln, rd);
                    Polynomial* den = poly_multiply(ld, rn);
                    free_polynomial(ln); free_polynomial(ld);
                    free_polynomial(rn); free_polynomial(rd);
                    return wrap_ratfn(num, den);
                }
                case OP_POW:                               // a power of a fraction: integer exponents only
                    return canon_ratfn_pow((Fraction){ln, ld}, (Fraction){rn, rd});
            }
            return NULL;
        }
        case EXPR_POLY:
            return wrap_poly(poly_copy(expr->poly));
        case EXPR_RATIONAL_FN:
            return wrap_ratfn(poly_copy(expr->ratfn.num), poly_copy(expr->ratfn.den));
        case EXPR_LN:
        case EXPR_ATAN:
        case EXPR_SQRT:
        case EXPR_ROOTSUM:
        case EXPR_TRIG:
        case EXPR_EXP:                                    // not a rational function (risch.c)
        case EXPR_SIN:
        case EXPR_COS:
        case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH:
        case EXPR_PARAM: case EXPR_PFRAC:                 // parameters: simplify_params (paramexpr.c)
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI:
        case EXPR_ERF: case EXPR_ERFI: case EXPR_EI: case EXPR_LI: case EXPR_SI: case EXPR_CI: case EXPR_FRESNEL_S: case EXPR_FRESNEL_C:
            return NULL;
    }
    return NULL;
}

Expr* simplify(Expr* expr) {
    if (expr && expr_has_param(expr)) return simplify_params(expr, NULL);
    return canonicalize(expr);
}

Expr* factor(Expr* expr) {
    if (!expr) return NULL;
    Expr* canonical = canonicalize(expr);
    if (!canonical || canonical->type != EXPR_POLY) {
        free_expr(canonical);
        return NULL;
    }

    Factorization* f = factorize(canonical->poly);
    free_expr(canonical);
    if (!f) return NULL;

    Expr* result = NULL;

    if (f->count == 0) {
        result = create_const_rat(&f->content);
        free_factorization(f);
        return result;
    }

    for (int i = 0; i < f->count; i++) {
        Expr* factor_expr = create_poly_expr(poly_copy(f->factors[i]));
        if (f->multiplicities[i] > 1) {
            Rational mi = rat_from_int(f->multiplicities[i]);
            factor_expr = create_pow(factor_expr, create_const_rat(&mi));
            rat_clear(&mi);
        }
        if (result == NULL)
            result = factor_expr;
        else
            result = create_mul(result, factor_expr);
    }

    if (!rat_is_one(&f->content)) {
        result = create_mul(create_const_rat(&f->content), result);
    }

    free_factorization(f);
    return result;
}

Expr* differentiate(Expr* expr, const char* variable) {
    if (!expr) return NULL;
    if (variable && strcmp(variable, "x") != 0) return NULL;        // only x is the variable
    if (expr_has_param(expr)) return differentiate_params(expr, NULL);

    Expr* canonical = canonicalize(expr);
    if (!canonical) return NULL;

    if (canonical->type == EXPR_POLY) {
        Polynomial* deriv = poly_derivative(canonical->poly);
        free_expr(canonical);
        return wrap_poly(deriv);
    }

    if (canonical->type == EXPR_RATIONAL_FN) {
        Polynomial* f = canonical->ratfn.num;
        Polynomial* g = canonical->ratfn.den;
        Polynomial* fp = poly_derivative(f);
        Polynomial* gp = poly_derivative(g);
        Polynomial* fp_g = poly_multiply(fp, g);
        Polynomial* f_gp = poly_multiply(f, gp);
        Polynomial* num = poly_subtract(fp_g, f_gp);
        Polynomial* den = poly_multiply(g, g);
        free_polynomial(fp); free_polynomial(gp);
        free_polynomial(fp_g); free_polynomial(f_gp);
        free_expr(canonical);
        return wrap_ratfn(num, den);
    }

    free_expr(canonical);
    return NULL;
}

// --- numeric evaluation ---

static double eval_binop(const Expr* e, double x, bool* ok) {
    double l = expr_eval(e->binop.left, x, ok), r = expr_eval(e->binop.right, x, ok);
    switch (e->binop.op) {
        case OP_ADD: return l + r;
        case OP_SUB: return l - r;
        case OP_MUL: return l * r;
        case OP_DIV: if (r == 0.0) *ok = false; return l / r;
        case OP_POW: return pow(l, r);
    }
    return 0.0;
}

// S(alpha, x) for complex alpha
static double complex eval_tx(const Expr* e, double complex alpha, double x, bool* ok) {
    if (e->rootsum.c) {                                   // Σ alpha^i·c[i](x)
        double complex sum = 0, ap = 1;
        for (int i = 0; i < polynomial_degree(e->rootsum.q); i++, ap *= alpha)
            if (e->rootsum.c[i]) sum += ap * expr_eval(e->rootsum.c[i], x, ok);
        return sum;
    }
    double complex sum = 0, xp = 1;
    for (int k = 0; k <= e->rootsum.s_deg; k++, xp *= x) {
        double complex c = 0, ap = 1;
        int deg = polynomial_degree(e->rootsum.s[k]);
        for (int l = 0; l <= deg; l++, ap *= alpha) {
            Rational r;
            rat_init(&r);
            poly_coeff(&r, e->rootsum.s[k], l);
            c += rat_to_double(&r) * ap;
            rat_clear(&r);
        }
        sum += c * xp;
    }
    return sum;
}

// real part of Σ alpha·log S(alpha, x) over the (numerically found) roots of q
static double eval_rootsum(const Expr* e, double x, bool* ok) {
    int n = polynomial_degree(e->rootsum.q);
    double complex* roots = malloc((size_t)n * sizeof(double complex));
    approx_complex_roots(e->rootsum.q, roots);
    double complex total = 0;
    for (int i = 0; i < n; i++) {
        double complex s = eval_tx(e, roots[i], x, ok);
        if (s == 0) *ok = false;
        total += roots[i] * clog(s);
    }
    free(roots);
    return creal(total);
}

// Carlson's symmetric integrals by duplication (to double precision): R_F(x, y, z) and R_D(x, y, z), x, y, z >= 0
static double carlson_rf(double x, double y, double z) {
    for (int k = 0; k < 60; k++) {
        double mu = (x + y + z) / 3, d = fmax(fabs(x - mu), fmax(fabs(y - mu), fabs(z - mu)));
        if (d < 1e-12 * mu) break;
        double l = sqrt(x) * sqrt(y) + sqrt(y) * sqrt(z) + sqrt(z) * sqrt(x);
        x = (x + l) / 4; y = (y + l) / 4; z = (z + l) / 4;
    }
    double mu = (x + y + z) / 3, X = 1 - x / mu, Y = 1 - y / mu, Z = 1 - z / mu;
    double e2 = X * Y - Z * Z, e3 = X * Y * Z;
    return (1 - e2 / 10 + e3 / 14 + e2 * e2 / 24 - 3 * e2 * e3 / 44) / sqrt(mu);
}

static double carlson_rd(double x, double y, double z) {
    double sum = 0, scale = 1;
    for (int k = 0; k < 60; k++) {
        double mu = (x + y + 3 * z) / 5, d = fmax(fabs(x - mu), fmax(fabs(y - mu), fabs(z - mu)));
        if (d < 1e-12 * mu) break;
        double l = sqrt(x) * sqrt(y) + sqrt(y) * sqrt(z) + sqrt(z) * sqrt(x);
        sum += scale / (sqrt(z) * (z + l));
        scale /= 4;
        x = (x + l) / 4; y = (y + l) / 4; z = (z + l) / 4;
    }
    double mu = (x + y + 3 * z) / 5, X = 1 - x / mu, Y = 1 - y / mu, Z = 1 - z / mu;
    double ea = X * Y, eb = Z * Z, ec = ea - eb, ed = ea - 6 * eb, ee = ed + ec + ec;
    double series = 1 + ed * (-3.0 / 14 + 9.0 / 88 * ed - 4.5 / 26 * Z * ee) + Z * (ee / 6 + Z * (-9.0 / 22 * ec + 3.0 / 26 * Z * ea));
    return 3 * sum + scale * series / (mu * sqrt(mu));
}

// R_C(x, y) = R_F(x, y, y), x >= 0, y != 0 (y < 0: the Cauchy principal value √(x/(x − y))·R_C(x − y, −y))
static double carlson_rc(double x, double y) {
    if (y < 0) return sqrt(x / (x - y)) * carlson_rc(x - y, -y);
    for (int k = 0; k < 60; k++) {
        double l = 2 * sqrt(x) * sqrt(y) + y;
        x = (x + l) / 4; y = (y + l) / 4;
        double mu = (x + 2 * y) / 3, s = (y - mu) / mu;
        if (fabs(s) < 1e-12) break;
    }
    double mu = (x + 2 * y) / 3, s = (y - mu) / mu;
    return (1 + s * s * (0.3 + s * (1.0 / 7 + s * (0.375 + s * 9.0 / 22)))) / sqrt(mu);
}

// R_J(x, y, z, p) for x, y, z >= 0 and p > 0, by duplication (Numerical Recipes' rj)
static double carlson_rj_positive(double x, double y, double z, double p) {
    double sum = 0, fac = 1, mu, dx, dy, dz, dp;
    for (int k = 0; k < 60; k++) {
        double sx = sqrt(x), sy = sqrt(y), sz = sqrt(z), l = sx * (sy + sz) + sy * sz;
        double alpha = p * (sx + sy + sz) + sx * sy * sz, beta = p * (p + l) * (p + l);
        sum += fac * carlson_rc(alpha * alpha, beta);
        fac /= 4;
        x = (x + l) / 4; y = (y + l) / 4; z = (z + l) / 4; p = (p + l) / 4;
        mu = (x + y + z + 2 * p) / 5;
        dx = (mu - x) / mu; dy = (mu - y) / mu; dz = (mu - z) / mu; dp = (mu - p) / mu;
        if (fmax(fmax(fabs(dx), fabs(dy)), fmax(fabs(dz), fabs(dp))) < 1e-12) break;
    }
    double ea = dx * (dy + dz) + dy * dz, eb = dx * dy * dz, ec = dp * dp, ed = ea - 3 * ec, ee = eb + 2 * dp * (ea - ec);
    double c1 = 3.0 / 14, c2 = 1.0 / 3, c3 = 3.0 / 22, c4 = 3.0 / 26, c5 = 0.75 * c3, c6 = 1.5 * c4, c7 = 0.5 * c2, c8 = c3 + c3;
    return 3 * sum + fac * (1 + ed * (-c1 + c5 * ed - c6 * ee) + eb * (c7 + dp * (-c8 + dp * c4)) + dp * ea * (c2 - dp * c3) - c2 * dp * ec) / (mu * sqrt(mu));
}

// R_J for p != 0: p < 0 by Carlson's principal-value transformation through q = y + (z − y)(y − x)/(y − p), x <= y <= z
static double carlson_rj(double x, double y, double z, double p) {
    if (p > 0) return carlson_rj_positive(x, y, z, p);
    double lo = fmin(x, fmin(y, z)), hi = fmax(x, fmax(y, z)), mid = x + y + z - lo - hi;
    double a = 1 / (mid - p), b = a * (hi - mid) * (mid - lo), q = mid + b;
    double rho = lo * hi / mid, tau = p * q / mid;
    return a * (b * carlson_rj_positive(lo, mid, hi, q) + 3 * (carlson_rc(rho, tau) - carlson_rf(lo, mid, hi)));
}

// F(φ|m) = sin φ·R_F(cos²φ, Δ², 1), E(φ|m) = F − (m/3)·sin³φ·R_D(cos²φ, Δ², 1), Δ² = 1 − m·sin²φ, for |φ| <= π/2;
// beyond, F(φ + kπ) = F(φ) + 2k·K(m) and E(φ + kπ) = E(φ) + 2k·E(m) (m < 1)
static double elliptic_reduced(bool first, double phi, double m) {
    double s = sin(phi), c2 = cos(phi) * cos(phi), d2 = 1 - m * s * s;
    double f = s * carlson_rf(c2, d2, 1);
    return first ? f : f - m / 3 * s * s * s * carlson_rd(c2, d2, 1);
}

// Π(n; φ|m) = sin φ·R_F(c², Δ², 1) + (n/3)·sin³φ·R_J(c², Δ², 1, 1 − n·sin²φ) for |φ| <= π/2 (beyond: not evaluated)
static double elliptic_pi_reduced(const EllipticArgs* a, bool* ok) {
    double s = sin(a->phi), c2 = cos(a->phi) * cos(a->phi), d2 = 1 - a->m * s * s, p = 1 - a->n * s * s;
    if (!isfinite(a->phi) || fabs(a->phi) > M_PI / 2 || d2 <= 0 || fabs(p) < 1e-12) { *ok = false; return 0; }
    return s * carlson_rf(c2, d2, 1) + a->n / 3 * s * s * s * carlson_rj(c2, d2, 1, p);
}

double elliptic_numeric(ExprType type, const EllipticArgs* a, bool* ok) {
    if (type == EXPR_ELLIPTIC_PI) return elliptic_pi_reduced(a, ok);
    if (!isfinite(a->phi) || a->m >= 1 || fabs(a->phi) > 1e6) { *ok = false; return 0; }
    bool first = type == EXPR_ELLIPTIC_F;
    double k = round(a->phi / M_PI);
    return elliptic_reduced(first, a->phi - k * M_PI, a->m) + 2 * k * elliptic_reduced(first, M_PI / 2, a->m);
}

// an elliptic node at x
static double elliptic_value(const Expr* e, double x, bool* ok) {
    EllipticArgs a = { e->elliptic.n ? expr_eval(e->elliptic.n, x, ok) : 0, expr_eval(e->elliptic.phi, x, ok), expr_eval(e->elliptic.m, x, ok) };
    return *ok ? elliptic_numeric(e->type, &a, ok) : 0;
}

double expr_eval(const Expr* e, double x, bool* ok) {
    switch (e->type) {
        case EXPR_CONST: return rat_to_double(&e->constant);
        case EXPR_VAR: return x;
        case EXPR_PARAM: case EXPR_PFRAC: *ok = false; return 0;   // no value without the parameters
        case EXPR_BINOP: return eval_binop(e, x, ok);
        case EXPR_NEG: return -expr_eval(e->operand, x, ok);
        case EXPR_POLY: return poly_evaluate(e->poly, x);
        case EXPR_RATIONAL_FN: {
            double d = poly_evaluate(e->ratfn.den, x);
            if (d == 0.0) *ok = false;
            return poly_evaluate(e->ratfn.num, x) / d;
        }
        case EXPR_LN: {
            double v = fabs(expr_eval(e->ln_arg, x, ok));
            if (v == 0.0) *ok = false;
            return log(v);
        }
        case EXPR_ATAN: return atan(expr_eval(e->fn_arg, x, ok));
        case EXPR_EXP: return exp(expr_eval(e->fn_arg, x, ok));
        case EXPR_SIN: return sin(expr_eval(e->fn_arg, x, ok));
        case EXPR_COS: return cos(expr_eval(e->fn_arg, x, ok));
        case EXPR_ASIN: case EXPR_ACOS: case EXPR_ATANH: {           // real on (-1, 1) ([-1, 1] for asin, acos)
            double v = expr_eval(e->fn_arg, x, ok);
            if (e->type == EXPR_ATANH ? fabs(v) >= 1.0 : fabs(v) > 1.0) *ok = false;
            return e->type == EXPR_ASIN ? asin(v) : e->type == EXPR_ACOS ? acos(v) : atanh(v);
        }
        case EXPR_ASINH: return asinh(expr_eval(e->fn_arg, x, ok));
        case EXPR_ERF: return erf(expr_eval(e->fn_arg, x, ok));
        case EXPR_ELLIPTIC_F: case EXPR_ELLIPTIC_E: case EXPR_ELLIPTIC_PI: return elliptic_value(e, x, ok);
        case EXPR_ERFI: case EXPR_EI: case EXPR_LI: case EXPR_SI: case EXPR_CI: case EXPR_FRESNEL_S: case EXPR_FRESNEL_C:
            *ok = false;                                  // not evaluated in doubles (checks on them fail closed)
            return 0.0;
        case EXPR_ACOSH: {
            double v = expr_eval(e->fn_arg, x, ok);
            if (v < 1.0) *ok = false;
            return acosh(v);
        }
        case EXPR_SQRT: {
            double v = expr_eval(e->fn_arg, x, ok);
            if (v < 0.0) *ok = false;
            return sqrt(v);
        }
        case EXPR_ROOTSUM: return eval_rootsum(e, x, ok);
        case EXPR_TRIG: {
            double a = rat_to_double(&e->trig.angle) * M_PI;
            switch (e->trig.kind) {
                case TRIG_COS: return cos(a);
                case TRIG_SIN: return sin(a);
                case TRIG_COT: return cos(a) / sin(a);
                case TRIG_CSC: return 1.0 / sin(a);
                case TRIG_NONE: return a;
            }
            break;
        }
    }
    *ok = false;
    return 0.0;
}

// acc + e with e's own sum spliced in term by term (so each term's sign prints as a - b);
// takes both; acc may be NULL
Expr* expr_append_sum(Expr* acc, Expr* e) {
    if (!acc) return e;
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB)) {
        Expr *l = e->binop.left, *r = e->binop.right;
        BinOp op = e->binop.op;
        e->binop.left = e->binop.right = NULL;
        free_expr(e);
        acc = expr_append_sum(acc, l);
        return op == OP_ADD ? expr_append_sum(acc, r) : create_sub(acc, r);
    }
    return create_add(acc, e);
}
