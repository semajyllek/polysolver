// Purely algebraic antiderivatives under one square root of any degree: ∫ b·sqrt(U) = Q·sqrt(U) with Q
// rational exactly when Q' + Q·U'/(2U) = b has a rational solution. At a pole of b of order e + 1 (a root of U
// or not) Q has order e, so Q = A/W with W = gcd(M, M') for b = N/M; at infinity Q ~ x^d gives b ~ (d + n/2)·x^(d-1)
// (n = deg U), so deg Q is deg b + 1, or -n/2 when the leading terms cancel. A's coefficients solve the linear
// system (2U·(A'·W - A·W') + A·W·U')·M = 2U·N·W²; the solution is checked exactly. Elliptic integrands whose
// integral is elementary without logarithms, such as 1/cos(x)^(3/2) + sqrt(cos(x)) in u = cos(x), take this path.
// In the comments U is the radicand (y = sqrt(U)), b = N/M the cofactor, Q = A/W the algebraic part, P/D the log
// part (D the simple poles off U), n = deg U and g = (n - 1)/2 the genus, L the operator A -> the system's left side.
#include "algsqrt.h"
#include "expfield.h"
#include "matrix.h"
#include <stdlib.h>

enum { MAX_UNKNOWNS = 64 };                                    // coefficients of A

// the problem: U, b = N/M and W
typedef struct {
    const Polynomial *radicand, *numerator, *denominator;
    Polynomial* answer_denominator;
} Problem;

// L(x^i) = (2U·(i·x^(i-1)·W - x^i·W') + x^i·W·U')·M, one column of the system
static Polynomial* column(int power, const Problem* problem) {
    Polynomial* monomial = create_polynomial();
    Rational one = rat_one_val();
    add_term(monomial, &one, power);
    Polynomial* monomial_derivative = poly_derivative(monomial);
    Polynomial* answer_denominator_derivative = poly_derivative(problem->answer_denominator);
    Polynomial* radicand_derivative = poly_derivative(problem->radicand);
    Polynomial *derivative_times_w = poly_multiply(monomial_derivative, problem->answer_denominator);   // (x^i)'·W
    Polynomial *monomial_times_dw = poly_multiply(monomial, answer_denominator_derivative);            // x^i·W'
    Polynomial *quotient_numerator = poly_subtract(derivative_times_w, monomial_times_dw);            // (x^i)'·W - x^i·W'
    Polynomial* twice_radicand = poly_add(problem->radicand, problem->radicand);
    Polynomial* radicand_term = poly_multiply(twice_radicand, quotient_numerator);                     // 2U·((x^i)'·W - x^i·W')
    Polynomial* monomial_times_w = poly_multiply(monomial, problem->answer_denominator);
    Polynomial* radicand_derivative_term = poly_multiply(monomial_times_w, radicand_derivative);        // x^i·W·U'
    Polynomial* operator_sum = poly_add(radicand_term, radicand_derivative_term);
    Polynomial* result = poly_multiply(operator_sum, problem->denominator);
    Polynomial* temporaries[] = { monomial, monomial_derivative, answer_denominator_derivative, radicand_derivative,
                                  derivative_times_w, monomial_times_dw, quotient_numerator, twice_radicand, radicand_term,
                                  monomial_times_w, radicand_derivative_term, operator_sum };
    for (size_t k = 0; k < sizeof temporaries / sizeof temporaries[0]; k++) free_polynomial(temporaries[k]);
    rat_clear(&one);
    return result;
}

// the right side 2U·N·W²
static Polynomial* right_side(const Problem* problem) {
    Polynomial* twice_radicand = poly_add(problem->radicand, problem->radicand);
    Polynomial* radicand_numerator = poly_multiply(twice_radicand, problem->numerator);
    Polynomial *denominator_squared = poly_multiply(problem->answer_denominator, problem->answer_denominator);
    Polynomial* result = poly_multiply(radicand_numerator, denominator_squared);
    free_polynomial(twice_radicand); free_polynomial(radicand_numerator); free_polynomial(denominator_squared);
    return result;
}

// a linear system Σ v_i·columns[i] = right_hand_side over column_count columns
typedef struct {
    Polynomial** columns;
    int column_count;
    const Polynomial* right_hand_side;
} Linear;

// a solution (free unknowns 0) into solution; false when there is none
static bool solve(const Linear* system, Rational* solution) {
    Polynomial** columns = system->columns;
    int column_count = system->column_count;
    const Polynomial* right_hand_side = system->right_hand_side;
    int rows = polynomial_degree(right_hand_side) + 1;
    for (int c = 0; c < column_count; c++) {
        int column_rows = polynomial_degree(columns[c]) + 1;
        if (column_rows > rows) rows = column_rows;
    }
    Matrix* augmented = matrix_create(rows, column_count + 1);
    for (int r = 0; r < rows; r++) {
        for (int c = 0; c < column_count; c++) poly_coeff(&MAT_AT(augmented, r, c), columns[c], r);
        poly_coeff(&MAT_AT(augmented, r, column_count), right_hand_side, r);
    }
    Matrix* reduced = matrix_rref(augmented);
    bool consistent = true;
    for (int c = 0; c < column_count; c++) rat_set_si(&solution[c], 0, 1);
    for (int r = 0; r < rows && consistent; r++) {
        int pivot = 0;
        while (pivot < column_count && rat_is_zero(&MAT_AT(reduced, r, pivot))) pivot++;
        if (pivot == column_count) consistent = rat_is_zero(&MAT_AT(reduced, r, column_count));   // 0 = c ≠ 0: inconsistent
        else rat_set(&solution[pivot], &MAT_AT(reduced, r, column_count));                     // a pivot (rref: its entry is 1)
    }
    matrix_free(augmented); matrix_free(reduced);
    return consistent;
}

// Q' + Q·U'/(2U) == b exactly
static bool derivative_is(const QFn* answer, const Problem* problem) {
    QFn answer_derivative = qfn_derivative(answer);
    QFn half_log_derivative = qfn_from(poly_derivative(problem->radicand), poly_add(problem->radicand, problem->radicand));   // U'/(2U)
    QFn answer_times_half = qfn_mul(answer, &half_log_derivative);
    QFn left_side = qfn_add(&answer_derivative, &answer_times_half, 1);
    QFn cofactor = qfn_from(poly_copy(problem->numerator), poly_copy(problem->denominator));
    QFn difference = qfn_add(&left_side, &cofactor, -1);
    bool same = qfn_is_zero(&difference);
    qfn_free(&answer_derivative); qfn_free(&half_log_derivative); qfn_free(&answer_times_half);
    qfn_free(&left_side); qfn_free(&cofactor); qfn_free(&difference);
    return same;
}

// the degree bound for A: deg W + deg Q, deg Q = deg b + 1 or -n/2 (n even)
static int numerator_bound(const Problem* problem) {
    int radicand_degree = polynomial_degree(problem->radicand);
    int answer_degree = polynomial_degree(problem->numerator) - polynomial_degree(problem->denominator) + 1;
    if (radicand_degree % 2 == 0 && -radicand_degree / 2 > answer_degree) answer_degree = -radicand_degree / 2;
    return polynomial_degree(problem->answer_denominator) + answer_degree;
}

bool algebraic_antiderivative(const Polynomial* radicand, const QFn* cofactor, QFn* answer) {
    Polynomial* denominator_derivative = poly_derivative(cofactor->den);
    Problem problem = { radicand, cofactor->num, cofactor->den, poly_gcd(cofactor->den, denominator_derivative) };
    free_polynomial(denominator_derivative);
    int max_power = numerator_bound(&problem);
    bool found = false;
    if (!qfn_is_zero(cofactor) && max_power >= 0 && max_power < MAX_UNKNOWNS) {
        Polynomial* columns[MAX_UNKNOWNS];
        Rational solution[MAX_UNKNOWNS];
        for (int i = 0; i <= max_power; i++) { columns[i] = column(i, &problem); rat_init(&solution[i]); }
        Polynomial* right_hand_side = right_side(&problem);
        if (solve(&(Linear){ columns, max_power + 1, right_hand_side }, solution)) {
            Polynomial* answer_numerator = create_polynomial();
            for (int i = 0; i <= max_power; i++) if (!rat_is_zero(&solution[i])) add_term(answer_numerator, &solution[i], i);
            *answer = qfn_from(answer_numerator, poly_copy(problem.answer_denominator));
            found = derivative_is(answer, &problem);
            if (!found) qfn_free(answer);
        }
        for (int i = 0; i <= max_power; i++) { free_polynomial(columns[i]); rat_clear(&solution[i]); }
        free_polynomial(right_hand_side);
    }
    free_polynomial(problem.answer_denominator);
    return found;
}

// --- the split b·y = (Q·y)' + P/(D·y), D the simple poles off U (for the log part, trager.c) ---

// the distinct factors of M that do not divide U, monic
static Polynomial* log_denominator(const Polynomial* denominator, const Polynomial* radicand) {
    Polynomial *denominator_derivative = poly_derivative(denominator), *repeated_part = poly_gcd(denominator, denominator_derivative);
    Polynomial *squarefree_part = poly_divide(denominator, repeated_part);
    Polynomial* shared_with_radicand = poly_gcd(squarefree_part, radicand);
    Polynomial* simple_poles = poly_divide(squarefree_part, shared_with_radicand);
    poly_make_monic(simple_poles);
    free_polynomial(denominator_derivative); free_polynomial(repeated_part);
    free_polynomial(squarefree_part); free_polynomial(shared_with_radicand);
    return simple_poles;
}

// the numbers of unknowns: A's coefficients 0 .. algebraic_degree, P's 0 .. log_degree
typedef struct {
    int algebraic_degree, log_degree;
} Unknowns;

// the columns: L(x^i)·D for A's unknowns (i <= algebraic_degree), then 2·W²·M·x^j for P's (j <= log_degree)
static Polynomial** split_columns(const Problem* problem, const Polynomial* simple_poles, Unknowns degrees) {
    int algebraic_degree = degrees.algebraic_degree, log_degree = degrees.log_degree;
    Polynomial** columns = calloc((size_t)(algebraic_degree + log_degree + 2), sizeof(Polynomial*));
    for (int i = 0; i <= algebraic_degree; i++) {
        Polynomial* operator_column = column(i, problem);
        columns[i] = poly_multiply(operator_column, simple_poles);
        free_polynomial(operator_column);
    }
    Rational two = rat_from_si(2, 1);
    Polynomial *denominator_squared = poly_multiply(problem->answer_denominator, problem->answer_denominator);
    Polynomial* squared_times_m = poly_multiply(denominator_squared, problem->denominator);
    Polynomial* log_column_base = poly_scale(squared_times_m, &two);                                   // 2·W²·M
    for (int j = 0; j <= log_degree; j++) {
        Polynomial* monomial = create_polynomial();
        Rational one = rat_one_val();
        add_term(monomial, &one, j);
        columns[algebraic_degree + 1 + j] = poly_multiply(log_column_base, monomial);
        free_polynomial(monomial); rat_clear(&one);
    }
    free_polynomial(denominator_squared); free_polynomial(squared_times_m); free_polynomial(log_column_base); rat_clear(&two);
    return columns;
}

// the polynomial Σ coefficients[offset + i]·x^i, i <= degree
static Polynomial* from_coeffs(const Rational* coefficients, int offset, int degree) {
    Polynomial* polynomial = create_polynomial();
    for (int i = 0; i <= degree; i++) if (!rat_is_zero(&coefficients[offset + i])) add_term(polynomial, &coefficients[offset + i], i);
    return polynomial;
}

// Q' + Q·U'/(2U) + P/(D·U) == b exactly
static bool split_holds(const HermiteLog* candidate, const Problem* problem) {
    QFn log_part = qfn_from(poly_copy(candidate->log_numerator), poly_multiply(candidate->log_denominator, problem->radicand));
    QFn cofactor = qfn_from(poly_copy(problem->numerator), poly_copy(problem->denominator));
    QFn rest = qfn_add(&cofactor, &log_part, -1);
    Problem rest_problem = { problem->radicand, rest.num, rest.den, NULL };
    bool holds = qfn_is_zero(&rest) ? qfn_is_zero(&candidate->algebraic)
                                    : derivative_is(&candidate->algebraic, &rest_problem);
    qfn_free(&log_part); qfn_free(&cofactor); qfn_free(&rest);
    return holds;
}

// the split b·y = (Q·y)' + P/(D·y) for any D (D = 1 included); false when the system has no solution
static bool solve_split(const Polynomial* radicand, const QFn* cofactor, HermiteLog* out) {
    Polynomial* simple_poles = log_denominator(cofactor->den, radicand);
    Polynomial* denominator_derivative = poly_derivative(cofactor->den);
    Problem problem = { radicand, cofactor->num, cofactor->den, poly_gcd(cofactor->den, denominator_derivative) };
    free_polynomial(denominator_derivative);
    int radicand_degree = polynomial_degree(radicand), genus = (radicand_degree - 1) / 2;
    int algebraic_degree = numerator_bound(&problem);
    int log_degree = polynomial_degree(simple_poles) + 2 * genus - 1 + (radicand_degree % 2 == 0);   // P/(D·y) up to x^(2g-1 or 2g)/y
    int min_algebraic_degree = polynomial_degree(problem.answer_denominator) - 1;   // deg Q >= -1: (Q·y)' meets second-kind x^j/y
    if (algebraic_degree < min_algebraic_degree) algebraic_degree = min_algebraic_degree;
    if (algebraic_degree < -1) algebraic_degree = -1;
    bool found = false;
    int column_count = algebraic_degree + log_degree + 2;
    if (column_count <= MAX_UNKNOWNS) {
        Polynomial** columns = split_columns(&problem, simple_poles, (Unknowns){ algebraic_degree, log_degree });
        Polynomial *plain_right_side = right_side(&problem), *right_hand_side = poly_multiply(plain_right_side, simple_poles);
        Rational solution[MAX_UNKNOWNS];
        for (int i = 0; i < column_count; i++) rat_init(&solution[i]);
        if (solve(&(Linear){ columns, column_count, right_hand_side }, solution)) {
            *out = (HermiteLog){ qfn_from(from_coeffs(solution, 0, algebraic_degree), poly_copy(problem.answer_denominator)),
                                 from_coeffs(solution, algebraic_degree + 1, log_degree), poly_copy(simple_poles) };
            found = split_holds(out, &problem);
            if (!found) hermite_log_free(out);
        }
        for (int i = 0; i < column_count; i++) { free_polynomial(columns[i]); rat_clear(&solution[i]); }
        free(columns); free_polynomial(plain_right_side); free_polynomial(right_hand_side);
    }
    free_polynomial(problem.answer_denominator); free_polynomial(simple_poles);
    return found;
}

bool hermite_log_split(const Polynomial* radicand, const QFn* cofactor, HermiteLog* out) {
    Polynomial* simple_poles = log_denominator(cofactor->den, radicand);
    bool no_logs = polynomial_degree(simple_poles) < 1 && polynomial_degree(radicand) % 2;   // no poles off U, one ∞: no logs
    free_polynomial(simple_poles);
    return !no_logs && solve_split(radicand, cofactor, out);
}

bool squarefree_root(const Polynomial* radicand) {
    Polynomial *radicand_derivative = poly_derivative(radicand), *common_factor = poly_gcd(radicand, radicand_derivative);
    bool squarefree = polynomial_degree(common_factor) == 0;
    free_polynomial(radicand_derivative); free_polynomial(common_factor);
    return squarefree;
}

bool no_residue_rest(const Polynomial* radicand, const Polynomial* rest) {
    int radicand_degree = polynomial_degree(radicand), genus = (radicand_degree - 1) / 2;
    if (poly_is_zero(rest) || polynomial_degree(rest) > 2 * genus - (radicand_degree % 2)) return false;
    if (radicand_degree % 2) return true;
    Rational genus_coefficient;
    rat_init(&genus_coefficient);
    poly_coeff(&genus_coefficient, rest, genus);                // x^g·dx/y has residues at ∞±
    bool no_residues = rat_is_zero(&genus_coefficient);
    rat_clear(&genus_coefficient);
    return no_residues;
}

bool first_kind_remains(const Polynomial* radicand, const QFn* cofactor) {
    HermiteLog split;
    if (polynomial_degree(radicand) < 3 || !squarefree_root(radicand) || !solve_split(radicand, cofactor, &split)) return false;
    PolyDivResult division = poly_divmod(split.log_numerator, split.log_denominator);   // D | P: every residue at D's roots is 0
    bool rest = poly_is_zero(division.remainder) && no_residue_rest(radicand, division.quotient);
    free_polynomial(division.quotient); free_polynomial(division.remainder);
    hermite_log_free(&split);
    return rest;
}

void hermite_log_free(HermiteLog* split) {
    qfn_free(&split->algebraic); free_polynomial(split->log_numerator); free_polynomial(split->log_denominator);
}
