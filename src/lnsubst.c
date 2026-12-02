// u = ln(L), L = a·x + b, when every ln in f is ln(L) and sin, cos and exp see x only through ln(L) (`sin(ln(x))`,
// `cos(ln(6 + 3x))`, `1/(x*(1 + sin(ln(x))))`): x = (e^u - b)/a, dx = (e^u/a)·du, so f dx is an exp/sin/cos
// integrand in u for the Risch and exponential-sum integrators. The answer goes back with e^(k·u) = L^k and
// u = ln(L) (L > 0), and is checked numerically where f is real.
// Letters in the comments: f the integrand, L = a·x + b the log argument (a its slope, b its intercept), u the new
// variable (written as the variable "x" in the integrand in u), X(u) = (e^u - b)/a, F the antiderivative, k an integer.
#include "risch.h"
#include "algsqrt.h"
#include <stdlib.h>

// the substitution: L and x as a function of u (the variable of the new integrand)
typedef struct {
    Polynomial* log_argument;                                   // L
    Expr* x_in_u;                                               // X(u) = (exp(u) - b)/a
    bool ok;
} LnSub;

// expr is ln(L) (its argument equal to L)
static bool is_log_of_argument(const Expr* expr, const LnSub* sub) {
    if (expr->type != EXPR_LN) return false;
    Expr* canonical = canonicalize(expr->ln_arg);
    bool same = canonical && canonical->type == EXPR_POLY && sqf_same_poly(canonical->poly, sub->log_argument);
    if (canonical) free_expr(canonical);
    return same;
}

// the first ln's argument when it is linear
static Polynomial* first_linear_log(const Expr* expr) {
    if (expr->type == EXPR_LN) {
        Expr* canonical = canonicalize(expr->ln_arg);
        Polynomial* linear = canonical && canonical->type == EXPR_POLY && polynomial_degree(canonical->poly) == 1
                                 ? poly_copy(canonical->poly) : NULL;
        if (canonical) free_expr(canonical);
        return linear;
    }
    switch (expr->type) {
        case EXPR_NEG: return first_linear_log(expr->operand);
        case EXPR_ATAN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_SQRT: return first_linear_log(expr->fn_arg);
        case EXPR_BINOP: {
            Polynomial* linear = first_linear_log(expr->binop.left);
            return linear ? linear : first_linear_log(expr->binop.right);
        }
        default: return NULL;
    }
}

static Expr* to_u(const Expr* expr, LnSub* sub, bool inside_function);

// sin, cos or exp of an argument that sees x only through ln(L)
static Expr* to_u_function(const Expr* expr, LnSub* sub) {
    Expr* argument_in_u = to_u(expr->fn_arg, sub, true);
    switch (expr->type) {
        case EXPR_SIN: return create_sin(argument_in_u);
        case EXPR_COS: return create_cos(argument_in_u);
        default: return create_exp(argument_in_u);
    }
}

// f in u: ln(L) -> u, x -> X(u) (not inside sin, cos or exp: there x may appear only in ln(L)); sub->ok false otherwise
static Expr* to_u(const Expr* expr, LnSub* sub, bool inside_function) {
    if (is_log_of_argument(expr, sub)) return create_var("x");
    switch (expr->type) {
        case EXPR_CONST: return expr_copy(expr);
        case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN:
            if (inside_function && !(expr->type == EXPR_POLY && polynomial_degree(expr->poly) <= 0)) sub->ok = false;
            return expr_subst_x(expr, sub->x_in_u);
        case EXPR_SIN: case EXPR_COS: case EXPR_EXP: return to_u_function(expr, sub);
        case EXPR_SQRT: return create_sqrt(to_u(expr->fn_arg, sub, inside_function));
        case EXPR_NEG: return create_neg(to_u(expr->operand, sub, inside_function));
        case EXPR_BINOP: {
            Expr *left = to_u(expr->binop.left, sub, inside_function), *right = to_u(expr->binop.right, sub, inside_function);
            Expr* (*constructor[])(Expr*, Expr*) = { [OP_ADD] = create_add, [OP_SUB] = create_sub, [OP_MUL] = create_mul,
                                                      [OP_DIV] = create_div, [OP_POW] = create_pow };
            return constructor[expr->binop.op](left, right);
        }
        default: sub->ok = false; return create_const(0);       // another ln, atan, RootSum: not this substitution
    }
}

// --- e^(p(u)) factors of a product merged into one (x·(1/x) leaves e^u/e^u, which the integrators do not cancel) ---

enum { MAX_FACTORS = 32 };

// a product's factors split into numerator and denominator, its exp factors summed into one exponent
typedef struct {
    const Expr* numerator[MAX_FACTORS];
    const Expr* denominator[MAX_FACTORS];
    int numerator_count, denominator_count;
    Polynomial* exponent_sum;                                   // the exponents of the exp factors, summed
    bool ok;
} Factors;

// expr's factors into factors (in the denominator when in_denominator)
static void collect(const Expr* expr, Factors* factors, bool in_denominator) {
    if (expr->type == EXPR_BINOP && (expr->binop.op == OP_MUL || expr->binop.op == OP_DIV)) {
        collect(expr->binop.left, factors, in_denominator);
        collect(expr->binop.right, factors, expr->binop.op == OP_DIV ? !in_denominator : in_denominator);
        return;
    }
    Expr* exponent = expr->type == EXPR_EXP ? canonicalize(expr->fn_arg) : NULL;
    if (exponent && exponent->type == EXPR_POLY) {
        Polynomial* sum = in_denominator ? poly_subtract(factors->exponent_sum, exponent->poly)
                                         : poly_add(factors->exponent_sum, exponent->poly);
        free_polynomial(factors->exponent_sum);
        factors->exponent_sum = sum;
    } else if (in_denominator ? factors->denominator_count < MAX_FACTORS : factors->numerator_count < MAX_FACTORS) {
        if (in_denominator) factors->denominator[factors->denominator_count++] = expr;
        else factors->numerator[factors->numerator_count++] = expr;
    } else factors->ok = false;
    if (exponent) free_expr(exponent);
}

// the product of the factors (1 when none)
static Expr* product_of(const Expr* const* factor_list, int count) {
    Expr* product = count ? expr_copy(factor_list[0]) : create_const(1);
    for (int i = 1; i < count; i++) product = create_mul(product, expr_copy(factor_list[i]));
    return product;
}

// expr with the exp factors of its top product merged into one; a copy when it is no product
static Expr* merge_exps(const Expr* expr) {
    Factors factors = { .exponent_sum = create_polynomial(), .ok = true };
    collect(expr, &factors, false);
    Expr* merged = NULL;
    if (factors.ok) {
        Expr* numerator = product_of(factors.numerator, factors.numerator_count);
        if (!poly_is_zero(factors.exponent_sum))
            numerator = create_mul(numerator, create_exp(create_poly_expr(poly_copy(factors.exponent_sum))));
        merged = factors.denominator_count
                     ? create_div(numerator, product_of(factors.denominator, factors.denominator_count)) : numerator;
    }
    free_polynomial(factors.exponent_sum);
    return merged ? merged : expr_copy(expr);
}

// --- back to x ---

// e^(k·u) as L^k (k an integer); sub->ok false for any other exp
static Expr* exp_back(const Expr* expr, LnSub* sub) {
    Expr* exponent = canonicalize(expr->fn_arg);
    Rational power, constant_term;                              // k, and the exponent's constant term (must be 0)
    rat_init(&power); rat_init(&constant_term);
    bool linear = exponent && exponent->type == EXPR_POLY && polynomial_degree(exponent->poly) == 1;
    if (linear) { poly_coeff(&power, exponent->poly, 1); poly_coeff(&constant_term, exponent->poly, 0); }
    bool integer_multiple = linear && rat_is_zero(&constant_term) && mpz_cmp_ui(mpq_denref(power.val), 1) == 0;
    Expr* out = NULL;
    bool negative = integer_multiple && rat_is_negative(&power);
    if (negative) rat_neg(&power, &power);                      // L^-k as 1/L^k
    if (!integer_multiple) { sub->ok = false; out = create_const(0); }
    else {
        Expr* base = create_poly_expr(poly_copy(sub->log_argument));
        out = rat_is_one(&power) ? base : create_pow(base, create_const_rat(&power));
        if (negative) out = create_div(create_const(1), out);
    }
    if (exponent) free_expr(exponent);
    rat_clear(&power); rat_clear(&constant_term);
    return out;
}

// F in u written in x: e^(k·u) = L^k, u = ln(L)
static Expr* to_x(const Expr* expr, LnSub* sub) {
    switch (expr->type) {
        case EXPR_CONST: case EXPR_TRIG: return expr_copy(expr);
        case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: {
            Expr* log_of_argument = create_ln(create_poly_expr(poly_copy(sub->log_argument)));
            Expr* in_x = expr_subst_x(expr, log_of_argument);
            free_expr(log_of_argument);
            return in_x;
        }
        case EXPR_EXP: return exp_back(expr, sub);
        case EXPR_SIN: return create_sin(to_x(expr->fn_arg, sub));
        case EXPR_COS: return create_cos(to_x(expr->fn_arg, sub));
        case EXPR_ATAN: return create_atan(to_x(expr->fn_arg, sub));
        case EXPR_SQRT: return create_sqrt(to_x(expr->fn_arg, sub));
        case EXPR_LN: return create_ln(to_x(expr->ln_arg, sub));
        case EXPR_NEG: return create_neg(to_x(expr->operand, sub));
        case EXPR_BINOP: {
            Expr *left = to_x(expr->binop.left, sub), *right = to_x(expr->binop.right, sub);
            Expr* (*constructor[])(Expr*, Expr*) = { [OP_ADD] = create_add, [OP_SUB] = create_sub, [OP_MUL] = create_mul,
                                                      [OP_DIV] = create_div, [OP_POW] = create_pow };
            return constructor[expr->binop.op](left, right);
        }
        default: sub->ok = false; return create_const(0);       // a RootSum: not written back here
    }
}

// X(u) = (exp(u) - b)/a and dx/du = exp(u)/a for L = a·x + b
static Expr* x_of_u(const Polynomial* log_argument, bool derivative) {
    Rational slope, intercept;                                  // a, b
    rat_init(&slope); rat_init(&intercept);
    poly_coeff(&slope, log_argument, 1); poly_coeff(&intercept, log_argument, 0);
    Expr* numerator = create_exp(create_var("x"));
    if (!derivative && !rat_is_zero(&intercept)) numerator = create_sub(numerator, create_const_rat(&intercept));
    Expr* result = rat_is_one(&slope) ? numerator : create_div(numerator, create_const_rat(&slope));
    rat_clear(&slope); rat_clear(&intercept);
    return result;
}

RischResult integrate_ln_substituted(const Expr* integrand) {
    RischResult answer = { RISCH_UNSUPPORTED, NULL, NULL };
    LnSub sub = { first_linear_log(integrand), NULL, true };
    if (!sub.log_argument) return answer;
    sub.x_in_u = x_of_u(sub.log_argument, false);
    Expr* integrand_in_u = to_u(integrand, &sub, false);
    if (sub.ok && !expr_has_ln(integrand_in_u)) {
        Expr* product = create_mul(integrand_in_u, x_of_u(sub.log_argument, true)), *merged_integrand = merge_exps(product);
        free_expr(product);
        integrand_in_u = NULL;                                  // owned by product, now freed
        RischResult in_u = integrate_exp(merged_integrand);
        free_expr(merged_integrand);
        if (in_u.status == RISCH_OK) {
            Expr* antiderivative = to_x(in_u.result, &sub);
            if (sub.ok && sqrt_agree_points(antiderivative, integrand, NULL, 0) >= 3)
                answer = (RischResult){ RISCH_OK, antiderivative, NULL };
            else free_expr(antiderivative);
        }
        if (in_u.result) free_expr(in_u.result);
    }
    if (integrand_in_u) free_expr(integrand_in_u);
    free_expr(sub.x_in_u); free_polynomial(sub.log_argument);
    return answer;
}
