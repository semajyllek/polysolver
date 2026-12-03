// Logarithms by parts and by "the derivative divides": f = A + Σ B_i·ln(H_i)^k_i with A, B_i and H_i free of ln (x,
// roots, exp, sin, cos), k_i = 1, a positive power, or -1 (1/ln). When B_i = c·H_i'/H_i for a rational constant c
// (decided exactly: Q(x), the tan(H) or exp field, or the root field), ∫ B_i·ln(H_i)^k = c·ln(H_i)^(k+1)/(k+1), or
// c·ln|ln(H_i)| for k = -1 (`ln(cos(x))*tan(x)`, `tan(x)/ln(cos(x))`). Otherwise, for k = 1, when G_i = ∫ B_i has no ln,
// atan or RootSum of its own, ∫ B_i·ln(H_i) = G_i·ln(H_i) - ∫ G_i·H_i'/H_i (`ln(x + sqrt(1 + x^2))`,
// `cos(x)*ln(sin(x))`). The rest A - Σ G_i·H_i'/H_i is free of ln. Since the ln terms are elementary, a proof for
// the rest is one for ∫ f. The answer is checked numerically. Then powers of x by parts (below).
// Inverse functions arc(g) (atan, asin .. atanh of any argument g free of ln and inverse functions) are taken the same
// way, with arc(g)' = g'/(1 + g²), ±g'/sqrt(1 - g²), g'/sqrt(1 + g²), g'/sqrt(g² - 1) or g'/(1 - g²) in place of H'/H
// (`x*atan(x^2)`, `asin(sqrt(x))`): arcsubst.c calls it when u = arc(L) does not apply or refuses.
// Letters in the comments: f the integrand, F its antiderivative, A the log-free part, B_i a ln's cofactor, H_i a ln's
// argument, k_i the power of that ln, G_i = ∫ B_i (the cofactor's integral), c the constant in B = c·H'/H; for powers
// of x, g_k is the cofactor of x^k and G_k = ∫ g_k.
#include "algsqrt.h"
#include "tanfield.h"
#include <stdlib.h>

enum { MAX_LOGS = 4, MAX_LOG_POWER = 6 };                       // ln terms in one integrand; the power of one ln

// A + Σ B[i]·φ_i^k[i], φ_i = ln(H_i) or an inverse function arc(g_i) (log_free_part NULL for 0; the φ_i, in
// functions, borrowed from the integrand)
typedef struct {
    Expr* log_free_part;
    Expr* cofactors[MAX_LOGS];
    const Expr* functions[MAX_LOGS];
    int log_powers[MAX_LOGS];
    int count;
} LinearInLogs;

static void linear_free(LinearInLogs* linear) {
    if (linear->log_free_part) free_expr(linear->log_free_part);
    for (int i = 0; i < linear->count; i++) free_expr(linear->cofactors[i]);
    *linear = (LinearInLogs){ 0 };
}

// an inverse function: atan, asin .. atanh
static bool is_arc(ExprType type) { return type == EXPR_ATAN || is_inverse_function(type); }

// no ln and no inverse function anywhere in expr
static bool ln_free(const Expr* expr) { return !expr_has_ln(expr) && !expr_has_atan(expr) && !expr_has_inverse(expr); }

// addend appended to sum (negated when subtract): the log-free parts added, the ln terms appended; false when too many
static bool linear_join(LinearInLogs* sum, LinearInLogs* addend, bool subtract) {
    if (sum->count + addend->count > MAX_LOGS) return false;
    Expr *old = sum->log_free_part, *add = addend->log_free_part;
    if (add) sum->log_free_part = !old ? (subtract ? create_neg(add) : add) : subtract ? create_sub(old, add) : create_add(old, add);
    for (int i = 0; i < addend->count; i++) {
        sum->cofactors[sum->count] = subtract ? create_neg(addend->cofactors[i]) : addend->cofactors[i];
        sum->functions[sum->count] = addend->functions[i]; sum->log_powers[sum->count++] = addend->log_powers[i];
    }
    *addend = (LinearInLogs){ 0 };                              // its parts now belong to sum
    return true;
}

// every part of linear multiplied by factor (divided by it when divide; negated when factor is NULL); factor copied
static void linear_scale(LinearInLogs* linear, const Expr* factor, bool divide) {
    Expr* (*op)(Expr*, Expr*) = divide ? create_div : create_mul;
    if (linear->log_free_part) {
        linear->log_free_part = factor ? op(linear->log_free_part, expr_copy(factor)) : create_neg(linear->log_free_part);
    }
    for (int i = 0; i < linear->count; i++) {
        linear->cofactors[i] = factor ? op(linear->cofactors[i], expr_copy(factor)) : create_neg(linear->cofactors[i]);
    }
}

// value an integer of small size: it in *small
static bool rat_integral_small(const Rational* value, int* small) {
    bool ok = mpz_cmp_ui(mpq_denref(value->val), 1) == 0 && mpz_fits_sint_p(mpq_numref(value->val));
    if (ok) *small = (int)mpz_get_si(mpq_numref(value->val));
    return ok;
}

// expr = φ^k, φ = ln(H) (H free of ln) or arc(g) (g free of ln and inverse functions), 1 <= k <= MAX_LOG_POWER:
// φ returned, k in *log_power; NULL otherwise
static const Expr* ln_power(const Expr* expr, int* log_power) {
    Rational exponent;
    rat_init(&exponent);
    const Expr* log_expr = expr;
    *log_power = 1;
    if (expr->type == EXPR_BINOP && expr->binop.op == OP_POW && sqf_constant_of(expr->binop.right, &exponent) &&
        rat_integral_small(&exponent, log_power)) log_expr = expr->binop.left;
    rat_clear(&exponent);
    bool function = (log_expr->type == EXPR_LN && !expr_has_ln(log_expr->ln_arg)) ||
                    (is_arc(log_expr->type) && ln_free(log_expr->fn_arg));
    return function && *log_power >= 1 && *log_power <= MAX_LOG_POWER ? log_expr : NULL;
}

static bool linear_of(const Expr* expr, LinearInLogs* linear);

// a sum, difference, product or quotient in which ln appears linearly (or as c/ln(H)^k)
static bool linear_binop(const Expr* expr, LinearInLogs* linear) {
    const Expr *left = expr->binop.left, *right = expr->binop.right;
    BinOp op = expr->binop.op;
    if (op == OP_ADD || op == OP_SUB) {
        LinearInLogs right_linear = { 0 };
        bool ok = linear_of(left, linear) && linear_of(right, &right_linear) && linear_join(linear, &right_linear, op == OP_SUB);
        linear_free(&right_linear);
        return ok;
    }
    int log_power;
    const Expr* function = op == OP_DIV && ln_free(left) ? ln_power(right, &log_power) : NULL;
    if (function) {                                         // B/ln(H): derivative divides only
        linear->cofactors[0] = expr_copy(left); linear->functions[0] = function;
        linear->log_powers[0] = -log_power; linear->count = 1;
        return log_power == 1;
    }
    const Expr *factor = op == OP_MUL && ln_free(left) ? left : ln_free(right) ? right : NULL;
    const Expr *rest = factor == left ? right : left;
    if (!factor || (op != OP_MUL && op != OP_DIV) || (op == OP_DIV && factor == left)) return false;  // ln·ln, ln in a denominator
    if (!linear_of(rest, linear)) return false;
    linear_scale(linear, factor, op == OP_DIV);
    return true;
}

// expr as A + Σ B_i·ln(H_i)^k_i with A, B_i, H_i free of ln; false otherwise (linear then holds whatever was built)
static bool linear_of(const Expr* expr, LinearInLogs* linear) {
    if (ln_free(expr)) { linear->log_free_part = expr_copy(expr); return true; }
    int log_power;
    const Expr* function = ln_power(expr, &log_power);
    if (function) {
        linear->cofactors[0] = create_const(1); linear->functions[0] = function;
        linear->log_powers[0] = log_power; linear->count = 1;
        return true;
    }
    switch (expr->type) {
        case EXPR_NEG:
            if (!linear_of(expr->operand, linear)) return false;
            linear_scale(linear, NULL, false);
            return true;
        case EXPR_BINOP: return linear_binop(expr, linear);
        default: return false;
    }
}

// --- exact tests and the integrators ---

// ∫ integrand by whichever integrator its functions call for: roots, exp/sin/cos (Risch), or rational
static RischResult integrate_any(const Expr* integrand) {
    if (expr_has_sqrt(integrand)) return integrate_sqrt(integrand);
    if (expr_has_exp(integrand) || expr_has_trig(integrand) || expr_has_ln(integrand)) return integrate_exp(integrand);
    Expr* antiderivative = integrate((Expr*)integrand, "x");
    return antiderivative ? (RischResult){ RISCH_OK, antiderivative, NULL }
                          : (RischResult){ RISCH_UNSUPPORTED, NULL, integrate_error() };
}

// d/dx expr by whichever differentiator fits
static Expr* derivative_of(const Expr* expr) {
    const char* why = NULL;
    if (expr_has_sqrt(expr)) return differentiate_sqrt(expr, &why);
    if (expr_has_exp(expr) || expr_has_trig(expr)) return differentiate_exp(expr, &why);
    return differentiate((Expr*)expr, "x");
}

// quotient a rational constant, decided exactly (Q(x), the tan(H) field, the exp field, or the root field): its value in *value
static bool exact_constant(const Expr* quotient, Rational* value) {
    bool ok = false;
    if (expr_has_sqrt(quotient)) {
        const char* why = NULL;
        Expr* simplified = simplify_sqrt(quotient, &why);
        ok = simplified && sqf_constant_of(simplified, value);
        if (simplified) free_expr(simplified);
    } else if (expr_has_trig(quotient) || expr_has_exp(quotient)) {
        ExpForm form = expr_has_trig(quotient) ? tan_form(quotient) : exp_form(quotient);
        if (!form.unsupported && form.f.lo == 0 && form.f.n == 1 && form.den.lo == 0 && form.den.n == 1) {
            QFn den_inverse = qfn_inv(&form.den.a[0]), ratio = qfn_mul(&form.f.a[0], &den_inverse);   // f/den, both constant in θ
            ok = qfn_constant(&ratio, value);
            qfn_free(&ratio); qfn_free(&den_inverse);
        }
        exp_form_free(&form);
    } else {
        Expr* canonical = canonicalize((Expr*)quotient);
        ok = canonical && sqf_constant_of(canonical, value);
        if (canonical) free_expr(canonical);
    }
    return ok;
}

// no ln, atan or RootSum in the antiderivative: one without logarithms
static bool log_free_answer(const Expr* antiderivative) {
    switch (antiderivative->type) {
        case EXPR_LN: case EXPR_ATAN: case EXPR_ROOTSUM: return false;
        case EXPR_NEG: return log_free_answer(antiderivative->operand);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return log_free_answer(antiderivative->fn_arg);
        case EXPR_BINOP: return log_free_answer(antiderivative->binop.left) && log_free_answer(antiderivative->binop.right);
        default: return true;
    }
}

// expr in canonical form where that is possible (a copy otherwise)
static Expr* tidied(const Expr* expr) {
    const char* why = NULL;
    Expr* simplified = expr_has_sqrt(expr) ? simplify_sqrt(expr, &why)
                       : expr_has_trig(expr) || expr_has_exp(expr) ? NULL : simplify((Expr*)expr);
    return simplified ? simplified : expr_copy(expr);
}

// 1 + sign·g² tidied (sqrt(x)² = x, so no root of a root appears below)
static Expr* one_plus_square(const Expr* argument, int sign) {
    Expr* square = create_pow(expr_copy(argument), create_const(2));
    Expr* sum = sign > 0 ? create_add(create_const(1), square) : create_sub(create_const(1), square);
    Expr* out = tidied(sum);
    free_expr(sum);
    return out;
}

// the derivative of arc(g) over g': 1/(1 + g²) (atan), 1/(1 - g²) (atanh), ±1/sqrt(1 - g²) (asin, acos), 1/sqrt(1 + g²)
// (asinh), 1/sqrt(g² - 1) (acosh: real for g > 1 only, where it is the principal 1/(sqrt(g - 1)·sqrt(g + 1)))
static Expr* arc_factor(ExprType kind, const Expr* argument) {
    switch (kind) {
        case EXPR_ATAN: return create_div(create_const(1), one_plus_square(argument, 1));
        case EXPR_ATANH: return create_div(create_const(1), one_plus_square(argument, -1));
        case EXPR_ASINH: return create_div(create_const(1), create_sqrt(one_plus_square(argument, 1)));
        case EXPR_ACOSH: return create_div(create_const(1), create_sqrt(create_neg(one_plus_square(argument, -1))));
        case EXPR_ACOS: return create_div(create_const(-1), create_sqrt(one_plus_square(argument, -1)));
        default: return create_div(create_const(1), create_sqrt(one_plus_square(argument, -1)));
    }
}

// φ' over φ's own derivative divisor: H'/H for φ = ln(H), g'·arc'(g) for φ = arc(g); NULL when g' or H' is not found
static Expr* log_derivative(const Expr* function) {
    bool ln = function->type == EXPR_LN;
    const Expr* argument = ln ? function->ln_arg : function->fn_arg;
    Expr* derivative = derivative_of(argument);
    if (!derivative) return NULL;
    Expr* product = ln ? create_div(derivative, expr_copy(argument)) : create_mul(derivative, arc_factor(function->type, argument));
    Expr* out = tidied(product);
    free_expr(product);
    return out;
}

// φ with its argument in canonical form where that is possible
static Expr* printed_ln(const Expr* function) {
    bool ln = function->type == EXPR_LN;
    Expr* argument = tidied(ln ? function->ln_arg : function->fn_arg);
    return ln ? create_ln(argument) : create_function(function->type, argument);
}

// the parts so far: the integrated terms (the ln terms, or x^k·G_k) and the rest A - Σ G_i·H_i'/H_i still to integrate
typedef struct {
    Expr* integrated;
    Expr* rest;
    const char* why;
} Parts;

// one term B·φ^k, φ = ln(H) or arc(g)
typedef struct {
    const Expr* cofactor;
    const Expr* function;
    int log_power;
} LogTerm;

// B = c·H'/H exactly: c·ln(H)^(k+1)/(k+1), or c·ln|ln(H)| for k = -1, into the integrated terms
static bool derivative_divides(Parts* parts, const LogTerm* term, const Expr* log_deriv) {
    Rational constant;
    rat_init(&constant);
    Expr* quotient = create_div(expr_copy(term->cofactor), expr_copy(log_deriv));
    bool ok = exact_constant(quotient, &constant) && !rat_is_zero(&constant);
    free_expr(quotient);
    if (ok) {
        Expr* integrated_term;
        if (term->log_power == -1) integrated_term = create_mul(create_const_rat(&constant), create_ln(printed_ln(term->function)));
        else {
            Rational new_power = rat_from_si(term->log_power + 1, 1);
            rat_div(&constant, &constant, &new_power);
            Expr* log_expr = printed_ln(term->function);
            integrated_term = create_mul(create_const_rat(&constant), create_pow(log_expr, create_const(term->log_power + 1)));
            rat_clear(&new_power);
        }
        parts->integrated = parts->integrated ? create_add(parts->integrated, integrated_term) : integrated_term;
    }
    rat_clear(&constant);
    return ok;
}

// G = ∫ B, then G·ln(H) into the integrated terms and -G·H'/H into the rest; false with parts->why when G has logs
static bool by_parts(Parts* parts, const LogTerm* term, Expr* log_deriv) {
    RischResult cofactor_integral = term->log_power == 1 ? integrate_any(term->cofactor)
                                                         : (RischResult){ RISCH_UNSUPPORTED, NULL, NULL };
    if (cofactor_integral.status != RISCH_OK || !log_free_answer(cofactor_integral.result)) {
        if (cofactor_integral.result) free_expr(cofactor_integral.result);
        free_expr(log_deriv);
        parts->why = "integration by parts needs an antiderivative without logarithms of each ln's cofactor";
        return false;
    }
    Expr* integrated_term = create_mul(expr_copy(cofactor_integral.result), printed_ln(term->function));
    parts->integrated = parts->integrated ? create_add(parts->integrated, integrated_term) : integrated_term;
    parts->rest = create_sub(parts->rest, create_mul(cofactor_integral.result, log_deriv));
    return true;
}

// one ln term: the derivative divides, else by parts
static bool one_part(Parts* parts, const LogTerm* term) {
    Expr* log_deriv = log_derivative(term->function);
    if (!log_deriv) { parts->why = "the derivative of a logarithm's argument was not found"; return false; }
    if (derivative_divides(parts, term, log_deriv)) { free_expr(log_deriv); return true; }
    return by_parts(parts, term, log_deriv);
}

// the rest in one canonical form when it is algebraic: as written it can mix sqrt(x + 1)·sqrt(x) with
// sqrt((x + 1)/x), real where f is not (-1 < x < 0) and there unequal to its own conversion, which the
// integrator's check would then reject (∫ ln(sqrt((x + 1)/x))); unchanged otherwise
static void canonical_rest(Parts* parts) {
    if (!expr_has_sqrt(parts->rest) || expr_has_exp(parts->rest) || expr_has_trig(parts->rest) || expr_has_ln(parts->rest)) return;
    const char* why = NULL;
    Expr* simplified = simplify_sqrt(parts->rest, &why);
    if (!simplified) return;
    free_expr(parts->rest);
    parts->rest = simplified;
}

// points for inverse functions, dense near 0 where a domain such as |5x²| <= 1 is narrow
static const double ARC_POINTS[] = { -6.3, -3.9, -2.6, -1.81, -1.27, -0.93, -0.66, -0.41, -0.29, -0.17, -0.083, -0.037,
                                     0.021, 0.058, 0.11, 0.23, 0.35, 0.47, 0.71, 0.97, 1.21, 1.73, 2.43, 3.7, 5.9 };
#define ARC_POINT_COUNT (int)(sizeof ARC_POINTS / sizeof ARC_POINTS[0])

// F' = f: at three points (the fixed ones for ln); with an inverse function at three of ARC_POINTS on both sides of its
// branch cuts (C's +0·i and mpmath's -0·i), gross errors only (relative 1e-4, as for the substitution u = arc(L))
static bool holds(const Expr* antiderivative, const Expr* integrand) {
    if (!expr_has_inverse(integrand) && !expr_has_atan(integrand)) return sqrt_agree_points(antiderivative, integrand, NULL, 0) >= 3;
    PointSet above = { ARC_POINTS, ARC_POINT_COUNT, false, 1e15, 1e-4, 0 }, below = above;
    below.below = true;
    return sqrt_agree_only(antiderivative, integrand, &above) >= 3 && sqrt_agree_only(antiderivative, integrand, &below) >= 3;
}

// the answer from the parts and the integral of the rest, checked against the integrand
static RischResult finish(Parts* parts, const Expr* integrand) {
    canonical_rest(parts);
    RischResult rest_result = integrate_any(parts->rest);
    // ∫ f elementary would make ∫ rest elementary
    if (rest_result.status == RISCH_NONELEMENTARY) { free_expr(parts->integrated); return rest_result; }
    if (rest_result.status != RISCH_OK) { free_expr(parts->integrated); return rest_result; }
    Rational rest_constant;
    rat_init(&rest_constant);
    bool zero = sqf_constant_of(rest_result.result, &rest_constant) && rat_is_zero(&rest_constant);   // nothing left: no "+ 0"
    rat_clear(&rest_constant);
    Expr* antiderivative = zero ? parts->integrated : create_add(parts->integrated, rest_result.result);
    if (zero) free_expr(rest_result.result);
    if (!holds(antiderivative, integrand)) {
        free_expr(antiderivative);
        return (RischResult){ RISCH_UNSUPPORTED, NULL, "internal check failed: the integral by parts does not differentiate back" };
    }
    return (RischResult){ RISCH_OK, antiderivative, NULL };
}

static RischResult log_parts(const Expr* integrand) {
    LinearInLogs linear = { 0 };
    RischResult result = { RISCH_UNSUPPORTED, NULL, "ln of an algebraic function, other than linearly, is not supported yet" };
    if (linear_of(integrand, &linear) && linear.count > 0) {
        Parts parts = { NULL, linear.log_free_part ? expr_copy(linear.log_free_part) : create_const(0), NULL };
        bool ok = true;
        for (int i = 0; ok && i < linear.count; i++) {
            ok = one_part(&parts, &(LogTerm){ linear.cofactors[i], linear.functions[i], linear.log_powers[i] });
        }
        if (ok) result = finish(&parts, integrand);
        else { if (parts.integrated) free_expr(parts.integrated); result.reason = parts.why; }
        free_expr(parts.rest);
    }
    linear_free(&linear);
    return result;
}

RischResult integrate_ln_parts(const Expr* integrand) { return log_parts(integrand); }

RischResult integrate_arc_parts(const Expr* integrand) { return log_parts(integrand); }

// --- polynomial parts: f = Σ x^k·g_k with x only inside exp, sin or cos in each g_k ---

enum { MAX_POWER = 6 };                                         // the highest power of x taken by parts

// Σ x^k·cofactors[k] (cofactors[k] NULL for 0)
typedef struct {
    Expr* cofactors[MAX_POWER + 1];
} PowerSum;

static void power_sum_free(PowerSum* sum) {
    for (int power = 0; power <= MAX_POWER; power++) if (sum->cofactors[power]) free_expr(sum->cofactors[power]);
    *sum = (PowerSum){ 0 };
}

// x somewhere in expr outside exp, sin and cos
static bool x_outside(const Expr* expr) {
    switch (expr->type) {
        case EXPR_VAR: case EXPR_RATIONAL_FN: return true;
        case EXPR_POLY: return polynomial_degree(expr->poly) > 0;
        case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return false;
        case EXPR_NEG: return x_outside(expr->operand);
        case EXPR_LN: return x_outside(expr->ln_arg);
        case EXPR_ATAN: case EXPR_SQRT: return x_outside(expr->fn_arg);
        case EXPR_BINOP: return x_outside(expr->binop.left) || x_outside(expr->binop.right);
        default: return false;
    }
}

// *acc + sign·term (acc NULL for 0); takes term
static void accumulate(Expr** acc, Expr* term, int sign) {
    if (!*acc) *acc = sign < 0 ? create_neg(term) : term;
    else *acc = sign < 0 ? create_sub(*acc, term) : create_add(*acc, term);
}

// sum ± addend into sum; addend emptied
static void power_sum_join(PowerSum* sum, PowerSum* addend, int sign) {
    for (int power = 0; power <= MAX_POWER; power++) {
        if (!addend->cofactors[power]) continue;
        accumulate(&sum->cofactors[power], addend->cofactors[power], sign);
        addend->cofactors[power] = NULL;
    }
}

// left·right into *product; false when a power passes MAX_POWER
static bool power_sum_mul(const PowerSum* left, const PowerSum* right, PowerSum* product) {
    for (int i = 0; i <= MAX_POWER; i++) for (int j = 0; j <= MAX_POWER; j++) {
        if (!left->cofactors[i] || !right->cofactors[j]) continue;
        if (i + j > MAX_POWER) return false;
        accumulate(&product->cofactors[i + j], create_mul(expr_copy(left->cofactors[i]), expr_copy(right->cofactors[j])), 1);
    }
    return true;
}

static bool power_sum_of(const Expr* expr, PowerSum* sum);

// a polynomial's terms c·x^k
static bool power_sum_poly(const Polynomial* poly, PowerSum* sum) {
    for (const Term* term = poly->head; term; term = term->next) {
        if (term->exponent > MAX_POWER) return false;
        accumulate(&sum->cofactors[term->exponent], create_const_rat(&term->coeff), 1);
    }
    return true;
}

// a sum, product or quotient (the denominator free of x outside exp, sin, cos), or x^k
static bool power_sum_binop(const Expr* expr, PowerSum* sum) {
    const Expr *left = expr->binop.left, *right = expr->binop.right;
    Rational exponent;
    rat_init(&exponent);
    bool ok = false;
    if (expr->binop.op == OP_POW) {
        ok = left->type == EXPR_VAR && sqf_constant_of(right, &exponent) && mpz_cmp_ui(mpq_denref(exponent.val), 1) == 0 &&
             !rat_is_negative(&exponent) && mpz_cmp_ui(mpq_numref(exponent.val), MAX_POWER) <= 0;
        if (ok) sum->cofactors[mpz_get_ui(mpq_numref(exponent.val))] = create_const(1);
    } else if (expr->binop.op == OP_DIV) {
        ok = !x_outside(right) && power_sum_of(left, sum);
        for (int i = 0; ok && i <= MAX_POWER; i++) {
            if (sum->cofactors[i]) sum->cofactors[i] = create_div(sum->cofactors[i], expr_copy(right));
        }
    } else {
        PowerSum left_sum = { 0 }, right_sum = { 0 };
        ok = power_sum_of(left, &left_sum) && power_sum_of(right, &right_sum);
        if (ok && expr->binop.op == OP_MUL) ok = power_sum_mul(&left_sum, &right_sum, sum);
        else if (ok) { power_sum_join(sum, &left_sum, 1); power_sum_join(sum, &right_sum, expr->binop.op == OP_SUB ? -1 : 1); }
        power_sum_free(&left_sum); power_sum_free(&right_sum);
    }
    rat_clear(&exponent);
    return ok;
}

// expr as Σ x^k·g_k; false otherwise (sum then holds whatever was built)
static bool power_sum_of(const Expr* expr, PowerSum* sum) {
    if (!x_outside(expr)) { sum->cofactors[0] = expr_copy(expr); return true; }
    switch (expr->type) {
        case EXPR_VAR: sum->cofactors[1] = create_const(1); return true;
        case EXPR_POLY: return power_sum_poly(expr->poly, sum);
        case EXPR_NEG: {
            bool ok = power_sum_of(expr->operand, sum);
            for (int i = 0; ok && i <= MAX_POWER; i++) if (sum->cofactors[i]) sum->cofactors[i] = create_neg(sum->cofactors[i]);
            return ok;
        }
        case EXPR_BINOP: return power_sum_binop(expr, sum);
        default: return false;
    }
}


// x^power (x for power = 1)
static Expr* x_power(int power) { return power == 1 ? create_var("x") : create_pow(create_var("x"), create_const(power)); }

// x^k·G written with G's leading constant in front (c·x^k·rest, not x^k·c·rest); takes G (the integral)
static Expr* times_power(Expr* integral, int power) {
    if (integral->type == EXPR_NEG) {
        Expr* product = times_power(integral->operand, power);
        integral->operand = NULL; free_expr(integral);
        return create_neg(product);
    }
    if (integral->type == EXPR_BINOP && integral->binop.op == OP_DIV) {
        integral->binop.left = times_power(integral->binop.left, power);
        return integral;
    }
    if (integral->type == EXPR_BINOP && integral->binop.op == OP_MUL && integral->binop.left->type == EXPR_CONST) {
        integral->binop.left = create_mul(integral->binop.left, x_power(power));
        return integral;
    }
    return create_mul(x_power(power), integral);
}

// x^k·G_k into the answer and -k·x^(k-1)·G_k into the rest, G_k = ∫ g_k free of x outside exp, sin, cos
static bool power_part(Parts* parts, const Expr* cofactor, int power) {
    RischResult cofactor_integral = integrate_any(cofactor);
    if (cofactor_integral.status != RISCH_OK || x_outside(cofactor_integral.result)) {
        if (cofactor_integral.result) free_expr(cofactor_integral.result);
        parts->why = "integration by parts needs an antiderivative of each power of x's cofactor";
        return false;
    }
    Expr* derivative_term = power == 1 ? cofactor_integral.result
                                       : times_power(create_mul(create_const(power), cofactor_integral.result), power - 1);   // no x^0
    accumulate(&parts->integrated, times_power(expr_copy(cofactor_integral.result), power), 1);
    parts->rest = create_sub(parts->rest, derivative_term);
    return true;
}

// ∫ Σ x^k·g_k = Σ x^k·G_k - ∫ Σ k·x^(k-1)·G_k, the rest one power of x lower
static RischResult power_parts(const Expr* integrand) {
    PowerSum sum = { 0 };
    RischResult result = { RISCH_UNSUPPORTED, NULL, NULL };
    bool any = false;
    if (power_sum_of(integrand, &sum)) for (int power = 1; power <= MAX_POWER; power++) any = any || sum.cofactors[power];
    if (any) {
        Parts parts = { NULL, sum.cofactors[0] ? expr_copy(sum.cofactors[0]) : create_const(0), NULL };
        bool ok = true;
        for (int power = 1; ok && power <= MAX_POWER; power++) {
            if (sum.cofactors[power]) ok = power_part(&parts, sum.cofactors[power], power);
        }
        if (ok) {
            RischResult rest_result = integrate_any(parts.rest);
            if (rest_result.status == RISCH_OK) {
                Expr* antiderivative = create_add(parts.integrated, rest_result.result);
                if (sqrt_agree_points(antiderivative, integrand, NULL, 0) >= 3) result = (RischResult){ RISCH_OK, antiderivative, NULL };
                else {
                    free_expr(antiderivative);
                    result.reason = "internal check failed: the integral by parts does not differentiate back";
                }
            } else {
                free_expr(parts.integrated);
                if (rest_result.result) free_expr(rest_result.result);
                result.reason = rest_result.reason;
            }
        } else { if (parts.integrated) free_expr(parts.integrated); result.reason = parts.why; }
        free_expr(parts.rest);
    }
    power_sum_free(&sum);
    return result;
}

RischResult integrate_sqrt_parts(const Expr* integrand) {
    RischResult result = expr_has_ln(integrand) ? log_parts(integrand) : (RischResult){ RISCH_UNSUPPORTED, NULL, NULL };
    if (result.status == RISCH_UNSUPPORTED && (expr_has_exp(integrand) || expr_has_trig(integrand))) {
        RischResult power_result = power_parts(integrand);
        if (power_result.status == RISCH_OK) return power_result;
    }
    return result;
}

// ln with sin/cos (from the trig integrator): u = ln(L) first (lnsubst.c), then the ln terms by parts
RischResult integrate_ln_trig(const Expr* integrand) {
    RischResult result = integrate_ln_substituted(integrand);
    return result.status != RISCH_UNSUPPORTED ? result : log_parts(integrand);
}
