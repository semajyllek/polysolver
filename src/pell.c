// Residues at infinity under one square root of even degree n (Pell's equation): when the split leaves P/y with
// deg P <= genus and no finite poles, the log part sits at the two places ∞± (rational when lc(U) is a square). A
// function g = A + B·y with divisor m·(∞+) - m·(∞-) satisfies A² - B²·U = κ, a constant, and with t = 1/x and
// S(t) = sqrt(t^n·U(1/t)) (S(0) = sqrt(lc U)) its zero at ∞- reads Ã(t) - B̃(t)·S(t) = O(t^(2m)), Ã = t^m·A(1/t),
// B̃ = t^(m - n/2)·B(1/t): a Padé system, linear over Q, nontrivial exactly when ∞+ - ∞- has order dividing m.
// d/dx ln(A + B·y) = W·y/(2κ·U) with W = 2U·(A·B' - A'·B) + A·B·U', so 2κ·P = λ·W gives the answer λ·ln|A + B·y|.
// In the comments U is the radicand, y = sqrt(U), n = deg U, P the numerator, g = A + B·y the candidate (A its
// rational part, B its root coefficient), κ its norm, m the order tried, S the series of sqrt(U) at ∞ in t = 1/x,
// h = n/2, W the numerator of d/dx ln(g) and λ the coefficient of the log.
#include "algsqrt.h"
#include "matrix.h"
#include <stdlib.h>

enum { MAX_PELL = 24, MAX_TERMS = 2 * MAX_PELL + 2 };          // the order searched; series terms kept

// the coefficients series[0 .. count-1] of S(t) = sqrt(V(t)), V = t^n·U(1/t), series[0] = sqrt(lc U); false when lc U
// is no square
static bool root_series(const Polynomial* radicand, Rational* series, int count) {
    int degree = polynomial_degree(radicand);
    Rational leading, two, residual, product;
    rat_init(&leading); rat_init(&residual); rat_init(&product);
    two = rat_from_si(2, 1);
    poly_coeff(&leading, radicand, degree);
    mpz_t num_root, den_root;
    mpz_init(num_root); mpz_init(den_root);
    bool ok = !rat_is_negative(&leading) && !rat_is_zero(&leading) && mpz_root(num_root, mpq_numref(leading.val), 2)
              && mpz_root(den_root, mpq_denref(leading.val), 2);
    if (ok) { mpq_set_num(series[0].val, num_root); mpq_set_den(series[0].val, den_root); mpq_canonicalize(series[0].val); }
    for (int j = 1; ok && j < count; j++) {                     // 2·s0·s_j = v_j - Σ s_i·s_(j-i)
        poly_coeff(&residual, radicand, degree - j);            // v_j, 0 past the constant term
        for (int i = 1; i < j; i++) { rat_mul(&product, &series[i], &series[j - i]); rat_sub(&residual, &residual, &product); }
        rat_mul(&product, &two, &series[0]);
        rat_div(&series[j], &residual, &product);
    }
    mpz_clear(num_root); mpz_clear(den_root);
    rat_clear(&leading); rat_clear(&two); rat_clear(&residual); rat_clear(&product);
    return ok;
}

// the Padé system for order m: rows t^0 .. t^(2m-1) of Ã - B̃·S, columns Ã's m + 1 coefficients, then B̃'s
static Matrix* pade_matrix(const Rational* series, int order, int half_degree) {
    int rows = 2 * order, cols = (order + 1) + (order - half_degree + 1);
    Matrix* system = matrix_create(rows, cols);
    for (int j = 0; j < rows; j++) {
        if (j <= order) rat_set_si(&MAT_AT(system, j, j), 1, 1);
        for (int i = 0; i <= order - half_degree && i <= j; i++) rat_neg(&MAT_AT(system, j, order + 1 + i), &series[j - i]);
    }
    return system;
}

// the fixed inputs: U, P, the series S of sqrt(U) at ∞, and the order m tried
typedef struct {
    const Polynomial *radicand, *numerator;
    const Rational* series;
    int order;
} PellSystem;

// a candidate g = A + B·y, A² - B²·U = κ ≠ 0, with its λ; has_rest: 2κ·P - λ·W ≠ 0 has no residues (no_residue_rest)
typedef struct {
    Polynomial *rational_part, *root_coefficient;
    Rational kappa, lambda;
    bool has_rest;
} PellCandidate;

// A and B of a candidate
typedef struct {
    Polynomial *rational_part, *root_coefficient;
} CandidatePair;

// the null vector of the reduced system for a free column as A(x) = x^m·Ã(1/x), B(x) = x^(m-h)·B̃(1/x)
static CandidatePair pell_pair(const Matrix* reduced, int free_column, const PellSystem* system) {
    CandidatePair pair;
    int order = system->order, cols = reduced->cols, half_degree = 2 * order + 2 - cols;   // cols = (m + 1) + (m - h + 1)
    Rational* null_vector = calloc((size_t)cols, sizeof(Rational));
    for (int k = 0; k < cols; k++) { rat_init(&null_vector[k]); rat_set_si(&null_vector[k], k == free_column ? 1 : 0, 1); }
    for (int row = 0, k = 0; row < reduced->rows && k < cols; k++) {
        if (rat_is_zero(&MAT_AT(reduced, row, k))) continue;    // the row's pivot is column k
        rat_neg(&null_vector[k], &MAT_AT(reduced, row, free_column));
        row++;
    }
    pair.rational_part = create_polynomial(); pair.root_coefficient = create_polynomial();
    for (int k = 0; k <= order; k++)
        if (!rat_is_zero(&null_vector[k])) add_term(pair.rational_part, &null_vector[k], order - k);
    for (int k = order + 1; k < cols; k++)
        if (!rat_is_zero(&null_vector[k])) add_term(pair.root_coefficient, &null_vector[k], (order - half_degree) - (k - order - 1));
    for (int k = 0; k < cols; k++) rat_clear(&null_vector[k]);
    free(null_vector);
    return pair;
}

// whether the given column of the reduced system is a pivot column
static bool pivot_column(const Matrix* reduced, int column) {
    for (int row = 0, k = 0; row < reduced->rows && k <= column; k++) {
        if (rat_is_zero(&MAT_AT(reduced, row, k))) continue;
        if (k == column) return true;
        row++;
    }
    return false;
}

// A² - B²·U as the constant κ ≠ 0; false otherwise
static bool norm_constant(const Polynomial* radicand, PellCandidate* candidate) {
    Polynomial *a_squared = poly_multiply(candidate->rational_part, candidate->rational_part);
    Polynomial *b_squared = poly_multiply(candidate->root_coefficient, candidate->root_coefficient);
    Polynomial *b_squared_u = poly_multiply(b_squared, radicand), *norm = poly_subtract(a_squared, b_squared_u);
    bool ok = !poly_is_zero(norm) && polynomial_degree(norm) == 0;
    if (ok) poly_coeff(&candidate->kappa, norm, 0);
    free_polynomial(a_squared); free_polynomial(b_squared); free_polynomial(b_squared_u); free_polynomial(norm);
    return ok;
}

// λ with 2κ·P = λ·W, W = 2U·(A·B' - A'·B) + A·B·U', or up to a differential without residues (has_rest); false
// when no constant fits
static bool pell_lambda(const Polynomial* radicand, const Polynomial* numerator, PellCandidate* candidate) {
    const Polynomial *rational_part = candidate->rational_part, *root_coefficient = candidate->root_coefficient;
    Polynomial *rational_derivative = poly_derivative(rational_part), *root_derivative = poly_derivative(root_coefficient);
    Polynomial *radicand_derivative = poly_derivative(radicand);
    Polynomial *a_db = poly_multiply(rational_part, root_derivative), *da_b = poly_multiply(rational_derivative, root_coefficient);
    Polynomial *wronskian = poly_subtract(a_db, da_b), *twice_radicand = poly_add(radicand, radicand);
    Polynomial *wronskian_term = poly_multiply(twice_radicand, wronskian), *ab = poly_multiply(rational_part, root_coefficient);
    Polynomial *ab_du = poly_multiply(ab, radicand_derivative), *log_numerator = poly_add(wronskian_term, ab_du);   // W
    Rational twice_kappa, numerator_lead, log_lead;
    rat_init(&numerator_lead); rat_init(&log_lead);
    twice_kappa = rat_from_si(2, 1);
    rat_mul(&twice_kappa, &twice_kappa, &candidate->kappa);
    Polynomial* scaled_numerator = poly_scale(numerator, &twice_kappa);                 // 2κ·P
    int genus_degree = polynomial_degree(log_numerator);                               // the genus: W/y has simple poles at ∞±
    bool ok = !poly_is_zero(log_numerator);
    if (ok) {
        poly_coeff(&numerator_lead, scaled_numerator, genus_degree); poly_coeff(&log_lead, log_numerator, genus_degree);
        ok = !rat_is_zero(&numerator_lead);
    }
    if (ok) {
        rat_div(&candidate->lambda, &numerator_lead, &log_lead);                         // the residues at ∞± agree
        Polynomial *lambda_w = poly_scale(log_numerator, &candidate->lambda), *rest = poly_subtract(scaled_numerator, lambda_w);
        candidate->has_rest = no_residue_rest(radicand, rest);  // what is left has no residues and is not exact
        ok = poly_is_zero(rest) || candidate->has_rest;
        free_polynomial(lambda_w); free_polynomial(rest);
    }
    Polynomial* temporaries[] = { rational_derivative, root_derivative, radicand_derivative, a_db, da_b, wronskian, twice_radicand,
                                  wronskian_term, ab, ab_du, log_numerator, scaled_numerator };
    for (size_t i = 0; i < sizeof temporaries / sizeof temporaries[0]; i++) free_polynomial(temporaries[i]);
    rat_clear(&twice_kappa); rat_clear(&numerator_lead); rat_clear(&log_lead);
    return ok;
}

// the first null vector of order m's system that solves Pell's equation and matches P; false if none
static bool pell_at(const PellSystem* system, PellCandidate* candidate) {
    const Polynomial *radicand = system->radicand, *numerator = system->numerator;
    Matrix *pade = pade_matrix(system->series, system->order, polynomial_degree(radicand) / 2), *reduced = matrix_rref(pade);
    bool found = false;
    for (int free_column = 0; free_column < reduced->cols && !found; free_column++) {
        if (pivot_column(reduced, free_column)) continue;
        CandidatePair pair = pell_pair(reduced, free_column, system);
        candidate->rational_part = pair.rational_part; candidate->root_coefficient = pair.root_coefficient;
        found = !poly_is_zero(candidate->root_coefficient) && norm_constant(radicand, candidate)
                && pell_lambda(radicand, numerator, candidate);
        if (!found) { free_polynomial(candidate->rational_part); free_polynomial(candidate->root_coefficient); }
    }
    matrix_free(pade); matrix_free(reduced);
    return found;
}

// λ·ln|A + B·y| with A and B scaled to integer coefficients (a constant inside the ln)
static Expr* pell_term(const Polynomial* radicand, const PellCandidate* candidate) {
    mpz_t denominator_lcm;
    mpz_init_set_ui(denominator_lcm, 1);
    for (const Term* term = candidate->rational_part->head; term; term = term->next)
        mpz_lcm(denominator_lcm, denominator_lcm, mpq_denref(term->coeff.val));
    for (const Term* term = candidate->root_coefficient->head; term; term = term->next)
        mpz_lcm(denominator_lcm, denominator_lcm, mpq_denref(term->coeff.val));
    Rational scale;
    rat_init(&scale);
    mpq_set_z(scale.val, denominator_lcm);
    Polynomial *integer_rational_part = poly_scale(candidate->rational_part, &scale);
    Polynomial *integer_root_coefficient = poly_scale(candidate->root_coefficient, &scale);
    Expr* root = create_sqrt(create_poly_expr(poly_copy(radicand)));
    Expr* arg = create_add(create_poly_expr(integer_rational_part), create_mul(create_poly_expr(integer_root_coefficient), root));
    Expr* log_term = create_mul(create_const_rat(&candidate->lambda), create_ln(arg));
    mpz_clear(denominator_lcm); rat_clear(&scale);
    return log_term;
}

Expr* pell_log_part(const Polynomial* radicand, const Polynomial* numerator, bool* first_kind) {
    int degree = polynomial_degree(radicand);
    if (degree % 2 || poly_is_zero(numerator)) return NULL;
    Rational series[MAX_TERMS];
    for (int i = 0; i < MAX_TERMS; i++) rat_init(&series[i]);
    Expr* result = NULL;
    if (root_series(radicand, series, MAX_TERMS)) {
        PellCandidate candidate;
        rat_init(&candidate.kappa); rat_init(&candidate.lambda);
        for (int order = degree / 2; order <= MAX_PELL && !result; order++)
            if (pell_at(&(PellSystem){ radicand, numerator, series, order }, &candidate)) {
                if (candidate.has_rest) *first_kind = true;          // the logs leave a differential of the first kind
                else result = pell_term(radicand, &candidate);
                free_polynomial(candidate.rational_part); free_polynomial(candidate.root_coefficient);
                if (candidate.has_rest) break;
            }
        rat_clear(&candidate.kappa); rat_clear(&candidate.lambda);
    }
    for (int i = 0; i < MAX_TERMS; i++) rat_clear(&series[i]);
    return result;
}
