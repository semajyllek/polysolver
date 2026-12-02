// The logarithmic part of ∫ b·y, y = sqrt(U), deg U >= 3 (Trager's method restricted to rational s): after the
// split b·y = (Q·y)' + P/(D·y) (algpart.c), the simple poles a of P/(D·y) off U have residues
// ±ρ(a)/y(a), ρ = P/D'. Where s = ρ²/U is the same rational constant on a set of poles (one class, modulus D_c),
// the residue there is ±sqrt(s), and y = sqrt(s)·Z near the places with residue +sqrt(s), Z ≡ ρ/s (mod D_c),
// Z² ≡ U/s. A function g = sqrt(s)·A + B·y vanishing m times at those places is A + B·Z ≡ 0 (mod D_c^m): a linear
// system over Q for A, B (Abel's and Chebyshev's torsion: m is searched up to MAX_ORDER). Then
// d/dx[sqrt(s)·ln(g/ḡ)] = s·T·y/U with T = (2U·(A·B' - A'·B) + A·B·U')/(s·A² - B²·U), and P/D = Σ κ_c·s_c·T_c is
// solved exactly for the κ_c. The answer is checked numerically; failing anywhere is "not found", never a proof.
// In the comments U is the radicand, y = sqrt(U), b the cofactor, Q·y the algebraic part, P/D the log part, ρ = P/D'
// the residue ratio, s = ρ²/U the residue square (residue_square), D_c a class's modulus, Z0 its root seed (y/sqrt(s)
// mod D_c), Z the root lifted mod D_c^m (root_lift, m the vanishing order), A and B the rational and root parts of
// g = sqrt(s)·A + B·y, T the log coefficient, κ (kappa) the log multiplier of a class, and S = ρ²/U mod F the square
// ratio of one irreducible factor F.
#include "algsqrt.h"
#include "expfield.h"
#include "factor.h"
#include "matrix.h"
#include "residue.h"
#include <stdlib.h>

enum { MAX_ORDER = 12, MAX_CLASSES = 6, MAX_COLS = 80 };       // torsion order searched; residue classes; unknowns

// value^-1 mod modulus (s·value + t·modulus = 1 from the extended gcd); NULL when they share a factor
static Polynomial* inverse_mod(const Polynomial* value, const Polynomial* modulus) {
    PolyBezout bezout = poly_xgcd(value, modulus);
    Polynomial* inverse = polynomial_degree(bezout.g) == 0 ? poly_mod(bezout.s, modulus) : NULL;   // g is monic: 1
    free_bezout(&bezout);
    return inverse;
}

// left·right mod modulus
static Polynomial* mul_mod(const Polynomial* left, const Polynomial* right, const Polynomial* modulus) {
    Polynomial *product = poly_multiply(left, right), *reduced = poly_mod(product, modulus);
    free_polynomial(product);
    return reduced;
}

// one residue class: the places whose residue has the component ±sqrt(s) (all of it when s = ρ²/U is rational there)
typedef struct {
    Rational residue_square;                                    // s
    Polynomial* modulus;                                        // D_c: the product of its factors, monic
    Polynomial* root_seed;                                      // Z0 = y/sqrt(s) at the places with +sqrt(s), mod D_c
    Polynomial* residue_numerator;                              // the component's residue numerator s·Z0·D' mod D_c
    Polynomial *rational_part, *root_part;                      // A and B of g = sqrt(s)·A + B·y, once found
    Rational log_multiplier;                                    // κ
} ResidueClass;

typedef struct {
    const Polynomial *radicand, *log_numerator, *log_denominator;   // U and the split's P/(D·y)
    Polynomial* denominator_derivative;                         // D'
    ResidueClass classes[MAX_CLASSES];
    int class_count;
} Logs;

static void logs_free(Logs* logs) {
    for (int i = 0; i < logs->class_count; i++) {
        ResidueClass* log_class = &logs->classes[i];
        rat_clear(&log_class->residue_square); rat_clear(&log_class->log_multiplier);
        free_polynomial(log_class->modulus); free_polynomial(log_class->root_seed); free_polynomial(log_class->residue_numerator);
        if (log_class->rational_part) free_polynomial(log_class->rational_part);
        if (log_class->root_part) free_polynomial(log_class->root_part);
    }
    free_polynomial(logs->denominator_derivative);
}

// ρ = P/D' mod factor
static Polynomial* residue_ratio_mod(const Logs* logs, const Polynomial* factor) {
    Polynomial* inverse = inverse_mod(logs->denominator_derivative, factor);
    Polynomial* ratio = inverse ? mul_mod(logs->log_numerator, inverse, factor) : NULL;
    if (inverse) free_polynomial(inverse);
    return ratio;
}

// one factor's share of a class: the component s and y/sqrt(s) mod F at its places
typedef struct {
    const Polynomial* factor;                                   // F
    Rational residue_square;                                    // s
    Polynomial* root_seed;                                      // y/sqrt(s) mod F
} FactorPart;

// the CRT combination of Z ≡ root_so_far (mod modulus) and Z ≡ part's root seed (mod F), mod modulus·F
static Polynomial* crt(const Polynomial* root_so_far, const Polynomial* modulus, const FactorPart* part) {
    Polynomial *difference = poly_subtract(part->root_seed, root_so_far), *inverse = inverse_mod(modulus, part->factor);
    Polynomial *correction = mul_mod(difference, inverse, part->factor);
    Polynomial *lifted_correction = poly_multiply(modulus, correction), *combined = poly_add(root_so_far, lifted_correction);
    free_polynomial(difference); free_polynomial(inverse); free_polynomial(correction); free_polynomial(lifted_correction);
    return combined;
}

// the part joined to the class of its s (a new class when none has it); false when too many
static bool join_class(Logs* logs, const FactorPart* part) {
    ResidueClass* log_class = NULL;
    for (int i = 0; i < logs->class_count && !log_class; i++)
        if (rat_eq(&logs->classes[i].residue_square, &part->residue_square)) log_class = &logs->classes[i];
    if (log_class) {
        Polynomial *combined_root = crt(log_class->root_seed, log_class->modulus, part);
        Polynomial *combined_modulus = poly_multiply(log_class->modulus, part->factor);
        free_polynomial(log_class->root_seed); free_polynomial(log_class->modulus);
        log_class->root_seed = combined_root; log_class->modulus = combined_modulus;
        return true;
    }
    if (logs->class_count == MAX_CLASSES) return false;
    log_class = &logs->classes[logs->class_count++];
    *log_class = (ResidueClass){ .modulus = poly_copy(part->factor), .root_seed = poly_copy(part->root_seed) };
    rat_init(&log_class->residue_square); rat_init(&log_class->log_multiplier);
    rat_set(&log_class->residue_square, &part->residue_square);
    return true;
}

// the residue numerator of each class's component: s·Z0·D' mod D_c (P itself when s is the whole residue square)
static void class_targets(Logs* logs) {
    for (int i = 0; i < logs->class_count; i++) {
        ResidueClass* log_class = &logs->classes[i];
        Polynomial *scaled_root = poly_scale(log_class->root_seed, &log_class->residue_square);
        log_class->residue_numerator = mul_mod(scaled_root, logs->denominator_derivative, log_class->modulus);
        free_polynomial(scaled_root);
    }
}

// part->root_seed = ρ·(s + S')^-1 mod F, S' = half_shift = (S - u)/2: y/sqrt(s) at the places where the component
// sqrt(s) is +
static void component_root(const Polynomial* residue_ratio, const Polynomial* half_shift, FactorPart* part) {
    Polynomial *constant = poly_constant(&part->residue_square), *denominator = poly_add(constant, half_shift);
    Polynomial *inverse = inverse_mod(denominator, part->factor);
    part->root_seed = inverse ? mul_mod(residue_ratio, inverse, part->factor) : NULL;
    free_polynomial(constant); free_polynomial(denominator);
    if (inverse) free_polynomial(inverse);
}

// S = ρ²/U mod F of degree 2 over Q: S² = α·S + β; with u = α/2 and N = -β a rational square, the residue is
// ±sqrt(X) ± sqrt(Y), X, Y = (u ± sqrt(N))/2, and 2·(±sqrt(X·Y)) = S - u at each place
typedef struct {
    Rational first_square, second_square;                       // X and Y
    Polynomial* half_shift;                                     // (S - u)/2
} QuadraticSplit;

static bool quadratic_split(const Polynomial* square_ratio, const Polynomial* factor, QuadraticSplit* split) {
    Polynomial* ratio_squared = mul_mod(square_ratio, square_ratio, factor);
    Rational alpha, beta, leading, half_alpha, norm, norm_root;
    rat_init(&alpha); rat_init(&beta); rat_init(&leading); rat_init(&half_alpha); rat_init(&norm); rat_init(&norm_root);
    int degree = polynomial_degree(square_ratio);
    poly_coeff(&alpha, ratio_squared, degree); poly_coeff(&leading, square_ratio, degree);
    rat_div(&alpha, &alpha, &leading);                          // α from the top coefficient
    Polynomial *alpha_ratio = poly_scale(square_ratio, &alpha), *remainder = poly_subtract(ratio_squared, alpha_ratio);
    bool ok = degree > 0 && polynomial_degree(remainder) <= 0;
    mpz_t squarefree;
    mpz_init(squarefree);
    if (ok) {
        poly_coeff(&beta, remainder, 0);
        rat_set_si(&norm_root, 2, 1); rat_div(&half_alpha, &alpha, &norm_root);   // norm_root holds 2 until sqrt(N)
        rat_neg(&norm, &beta);
        ok = !rat_is_negative(&norm) && !rat_is_zero(&norm);
        if (ok) { rat_sqrt_split(&norm, &norm_root, squarefree); ok = mpz_cmp_ui(squarefree, 1) == 0; }   // sqrt(N) rational
    }
    if (ok) {
        Rational two = rat_from_si(2, 1);
        rat_add(&split->first_square, &half_alpha, &norm_root); rat_div(&split->first_square, &split->first_square, &two);
        rat_sub(&split->second_square, &half_alpha, &norm_root); rat_div(&split->second_square, &split->second_square, &two);
        Rational minus_half_alpha, half = rat_from_si(1, 2);
        rat_init(&minus_half_alpha); rat_neg(&minus_half_alpha, &half_alpha);
        Polynomial *shift_constant = poly_constant(&minus_half_alpha), *shifted_ratio = poly_add(square_ratio, shift_constant);
        split->half_shift = poly_scale(shifted_ratio, &half);
        free_polynomial(shift_constant); free_polynomial(shifted_ratio);
        rat_clear(&two); rat_clear(&minus_half_alpha); rat_clear(&half);
        ok = !rat_is_zero(&split->first_square) && !rat_is_zero(&split->second_square);
        if (!ok) free_polynomial(split->half_shift);
    }
    mpz_clear(squarefree);
    free_polynomial(ratio_squared); free_polynomial(alpha_ratio); free_polynomial(remainder);
    rat_clear(&alpha); rat_clear(&beta); rat_clear(&leading); rat_clear(&half_alpha); rat_clear(&norm); rat_clear(&norm_root);
    return ok;
}

// the factor F's parts joined to the classes: one class when S is a rational constant s (y/sqrt(s) = ρ/s), two when
// S is quadratic with the residue ±sqrt(X) ± sqrt(Y); false otherwise
static bool factor_parts(Logs* logs, const Polynomial* factor, const Polynomial* residue_ratio) {
    Polynomial *radicand_inverse = inverse_mod(logs->radicand, factor);
    Polynomial *ratio_squared = radicand_inverse ? mul_mod(residue_ratio, residue_ratio, factor) : NULL;
    Polynomial *square_ratio = radicand_inverse ? mul_mod(ratio_squared, radicand_inverse, factor) : NULL;
    bool ok = false;
    if (square_ratio && polynomial_degree(square_ratio) == 0 && !poly_is_zero(square_ratio)) {
        FactorPart part = { factor, rat_one_val(), NULL };
        poly_coeff(&part.residue_square, square_ratio, 0);
        Polynomial* zero = create_polynomial();
        component_root(residue_ratio, zero, &part);
        ok = part.root_seed && join_class(logs, &part);
        free_polynomial(zero);
        if (part.root_seed) free_polynomial(part.root_seed);
        rat_clear(&part.residue_square);
    } else if (square_ratio) {
        QuadraticSplit split;
        rat_init(&split.first_square); rat_init(&split.second_square);
        if (quadratic_split(square_ratio, factor, &split)) {
            FactorPart first_part = { factor, split.first_square, NULL }, second_part = { factor, split.second_square, NULL };
            component_root(residue_ratio, split.half_shift, &first_part); component_root(residue_ratio, split.half_shift, &second_part);
            ok = first_part.root_seed && second_part.root_seed && join_class(logs, &first_part) && join_class(logs, &second_part);
            if (first_part.root_seed) free_polynomial(first_part.root_seed);
            if (second_part.root_seed) free_polynomial(second_part.root_seed);
            free_polynomial(split.half_shift);
        }
        rat_clear(&split.first_square); rat_clear(&split.second_square);
    }
    if (radicand_inverse) free_polynomial(radicand_inverse);
    if (ratio_squared) free_polynomial(ratio_squared);
    if (square_ratio) free_polynomial(square_ratio);
    return ok;
}

// the classes of D's irreducible factors; false when some residue is not of the forms above
static bool classes_of(Logs* logs) {
    Factorization* factorization = factorize(logs->log_denominator);
    bool ok = factorization != NULL;
    for (int i = 0; ok && i < factorization->count; i++) {
        Polynomial* factor = poly_copy(factorization->factors[i]);
        poly_make_monic(factor);
        Polynomial* residue_ratio = residue_ratio_mod(logs, factor);
        ok = residue_ratio != NULL;
        if (ok && !poly_is_zero(residue_ratio)) ok = factor_parts(logs, factor, residue_ratio);   // residue 0: no logarithm there
        if (residue_ratio) free_polynomial(residue_ratio);
        free_polynomial(factor);
    }
    if (factorization) free_factorization(factorization);
    if (ok) class_targets(logs);
    return ok && logs->class_count > 0;
}

// Z mod D_c^m (denominator_power) with Z ≡ Z0 (mod D_c) and Z² ≡ U/s, by Newton's iteration
static Polynomial* lifted_root(const Logs* logs, const ResidueClass* log_class, const Polynomial* denominator_power) {
    Rational inverse_square = rat_one_val();
    rat_div(&inverse_square, &inverse_square, &log_class->residue_square);
    Polynomial *root_lift = poly_mod(log_class->root_seed, denominator_power);
    Polynomial *scaled_radicand = poly_scale(logs->radicand, &inverse_square), *target = poly_mod(scaled_radicand, denominator_power);
    free_polynomial(scaled_radicand);
    for (int precision = 1; precision < 2 * MAX_ORDER && root_lift; precision *= 2) {   // each step doubles the precision
        Polynomial *root_squared = mul_mod(root_lift, root_lift, denominator_power), *error = poly_subtract(root_squared, target);
        Polynomial *twice_root = poly_add(root_lift, root_lift), *inverse = inverse_mod(twice_root, denominator_power);
        Polynomial* step = inverse ? mul_mod(error, inverse, denominator_power) : NULL;
        Polynomial* next = step ? poly_subtract(root_lift, step) : NULL;
        free_polynomial(root_squared); free_polynomial(error); free_polynomial(twice_root);
        if (inverse) free_polynomial(inverse);
        if (step) free_polynomial(step);
        free_polynomial(root_lift);
        root_lift = next;
    }
    free_polynomial(target); rat_clear(&inverse_square);
    return root_lift;
}

// --- the function g for one class ---

// the place conditions A + B·Z ≡ 0 (mod D_c^m) with deg A <= degree_a, deg B <= degree_b
typedef struct {
    const Polynomial *root_lift, *denominator_power;            // Z and D_c^m
    int degree_a, degree_b;
} Places;

// x^power·base mod modulus
static Polynomial* shifted(const Polynomial* base, int power, const Polynomial* modulus) {
    Polynomial* monomial = create_polynomial();
    Rational one = rat_one_val();
    add_term(monomial, &one, power);
    Polynomial* reduced = mul_mod(monomial, base, modulus);
    free_polynomial(monomial); rat_clear(&one);
    return reduced;
}

// the columns x^i (i <= degree_a) and x^j·Z (j <= degree_b), reduced mod D_c^m, as a matrix of their coefficients
static Matrix* place_matrix(const Places* places) {
    const Polynomial *root_lift = places->root_lift, *modulus = places->denominator_power;
    int rows = polynomial_degree(modulus), cols = places->degree_a + places->degree_b + 2;
    Matrix* matrix = matrix_create(rows, cols);
    for (int column = 0; column < cols; column++) {
        Polynomial* unit = create_polynomial();
        Rational one = rat_one_val();
        add_term(unit, &one, 0);
        Polynomial* column_poly = column <= places->degree_a ? shifted(unit, column, modulus)
                                                             : shifted(root_lift, column - places->degree_a - 1, modulus);
        for (int row = 0; row < rows; row++) poly_coeff(&MAT_AT(matrix, row, column), column_poly, row);
        free_polynomial(column_poly); free_polynomial(unit); rat_clear(&one);
    }
    return matrix;
}

// A and B of a candidate
typedef struct {
    Polynomial *rational_part, *root_part;
} Pair;

// the null vector of the reduced matrix for its free column, as A and B
static Pair null_pair(const Matrix* reduced, int free_column, const Places* places) {
    Pair candidate;
    int cols = places->degree_a + places->degree_b + 2;
    Rational null_vector[MAX_COLS];
    for (int k = 0; k < cols; k++) { rat_init(&null_vector[k]); rat_set_si(&null_vector[k], k == free_column ? 1 : 0, 1); }
    for (int row = 0, k = 0; row < reduced->rows && k < cols; k++) {
        if (rat_is_zero(&MAT_AT(reduced, row, k))) continue;   // the pivot of this row is column k
        rat_neg(&null_vector[k], &MAT_AT(reduced, row, free_column));
        row++;
    }
    candidate.rational_part = create_polynomial(); candidate.root_part = create_polynomial();
    for (int k = 0; k < cols; k++)
        if (!rat_is_zero(&null_vector[k]))
            add_term(k <= places->degree_a ? candidate.rational_part : candidate.root_part, &null_vector[k],
                     k <= places->degree_a ? k : k - places->degree_a - 1);
    for (int k = 0; k < cols; k++) rat_clear(&null_vector[k]);
    return candidate;
}

// whether this column of the reduced matrix is a pivot column
static bool is_pivot(const Matrix* reduced, int column) {
    for (int row = 0, k = 0; row < reduced->rows && k <= column; k++) {
        if (rat_is_zero(&MAT_AT(reduced, row, k))) continue;
        if (k == column) return true;
        row++;
    }
    return false;
}

// T = (2U·(A·B' - A'·B) + A·B·U')/(s·A² - B²·U): d/dx[sqrt(s)·ln(g/ḡ)] = s·T·y/U
static QFn log_coefficient_of(const Polynomial* radicand, const ResidueClass* log_class) {
    const Polynomial *rational_part = log_class->rational_part, *root_part = log_class->root_part;   // A, B
    Polynomial *derivative_a = poly_derivative(rational_part), *derivative_b = poly_derivative(root_part);
    Polynomial* derivative_radicand = poly_derivative(radicand);
    Polynomial *a_derivative_b = poly_multiply(rational_part, derivative_b), *derivative_a_b = poly_multiply(derivative_a, root_part);
    Polynomial *wronskian = poly_subtract(a_derivative_b, derivative_a_b), *twice_radicand = poly_add(radicand, radicand);
    Polynomial *wronskian_term = poly_multiply(twice_radicand, wronskian), *a_times_b = poly_multiply(rational_part, root_part);
    Polynomial *radicand_term = poly_multiply(a_times_b, derivative_radicand), *numerator = poly_add(wronskian_term, radicand_term);
    Polynomial* a_squared = poly_multiply(rational_part, rational_part);
    Polynomial* scaled_a_squared = poly_scale(a_squared, &log_class->residue_square);
    Polynomial *b_squared = poly_multiply(root_part, root_part), *b_squared_radicand = poly_multiply(b_squared, radicand);
    Polynomial* denominator = poly_subtract(scaled_a_squared, b_squared_radicand);
    Polynomial* temporaries[] = { derivative_a, derivative_b, derivative_radicand, a_derivative_b, derivative_a_b, wronskian,
                                  twice_radicand, wronskian_term, a_times_b, radicand_term, a_squared, scaled_a_squared,
                                  b_squared, b_squared_radicand };
    for (size_t i = 0; i < sizeof temporaries / sizeof temporaries[0]; i++) free_polynomial(temporaries[i]);
    if (poly_is_zero(denominator)) { free_polynomial(numerator); free_polynomial(denominator); return qfn_zero(); }
    return qfn_from(numerator, denominator);
}

// κ·s·T - P_c/D_c is a polynomial: g adds no poles elsewhere (the polynomial parts are settled by logs_match)
static bool exact_part(const QFn* log_coefficient, const ResidueClass* log_class, const Polynomial* component_numerator) {
    Rational kappa_square;
    rat_init(&kappa_square);
    rat_mul(&kappa_square, &log_class->log_multiplier, &log_class->residue_square);
    QFn scale = qfn_rat(&kappa_square), scaled_log = qfn_mul(log_coefficient, &scale);
    QFn target = qfn_from(poly_copy(component_numerator), poly_copy(log_class->modulus));
    QFn difference = qfn_add(&scaled_log, &target, -1);
    bool same = polynomial_degree(difference.den) == 0;
    qfn_free(&scale); qfn_free(&scaled_log); qfn_free(&target); qfn_free(&difference); rat_clear(&kappa_square);
    return same;
}

// κ with κ·s·T ≡ P/D near D_c (their residues agree up to the constant κ); false when no constant does
static bool class_kappa(const Logs* logs, ResidueClass* log_class) {
    QFn log_coefficient = log_coefficient_of(logs->radicand, log_class), modulus_fn = qfn_poly(log_class->modulus);
    QFn square_fn = qfn_rat(&log_class->residue_square), times_modulus = qfn_mul(&log_coefficient, &modulus_fn);
    QFn residue_fn = qfn_mul(&times_modulus, &square_fn);                  // s·T·D_c
    Polynomial *other_poles = poly_divide(logs->log_denominator, log_class->modulus);
    Polynomial *other_inverse = inverse_mod(other_poles, log_class->modulus);
    Polynomial *residue_den_inverse = inverse_mod(residue_fn.den, log_class->modulus);
    bool ok = false;
    if (other_inverse && residue_den_inverse && !qfn_is_zero(&log_coefficient)) {
        // this component's residues: P_c from P0, X_c from s·T·D_c
        Polynomial *component_numerator = mul_mod(log_class->residue_numerator, other_inverse, log_class->modulus);
        Polynomial *component_residue = mul_mod(residue_fn.num, residue_den_inverse, log_class->modulus);
        Rational numerator_lead, residue_lead;
        rat_init(&numerator_lead); rat_init(&residue_lead);
        int degree = polynomial_degree(component_residue);
        if (!poly_is_zero(component_residue) && polynomial_degree(component_numerator) == degree) {
            poly_coeff(&numerator_lead, component_numerator, degree); poly_coeff(&residue_lead, component_residue, degree);
            rat_div(&log_class->log_multiplier, &numerator_lead, &residue_lead);
            Polynomial *scaled_residue = poly_scale(component_residue, &log_class->log_multiplier);
            Polynomial *difference = poly_subtract(component_numerator, scaled_residue);
            ok = poly_is_zero(difference) && exact_part(&log_coefficient, log_class, component_numerator);
            free_polynomial(scaled_residue); free_polynomial(difference);
        }
        rat_clear(&numerator_lead); rat_clear(&residue_lead);
        free_polynomial(component_numerator); free_polynomial(component_residue);
    }
    if (other_inverse) free_polynomial(other_inverse);
    if (residue_den_inverse) free_polynomial(residue_den_inverse);
    free_polynomial(other_poles);
    qfn_free(&log_coefficient); qfn_free(&modulus_fn); qfn_free(&square_fn); qfn_free(&times_modulus); qfn_free(&residue_fn);
    return ok;
}

// the first null vector of the place conditions with B ≠ 0 whose residues match (into log_class); false if none
static bool try_degrees(const Logs* logs, ResidueClass* log_class, const Places* places) {
    Matrix *matrix = place_matrix(places), *reduced = matrix_rref(matrix);
    bool found = false;
    for (int free_column = 0; free_column < places->degree_a + places->degree_b + 2 && !found; free_column++) {
        if (is_pivot(reduced, free_column)) continue;
        Pair candidate = null_pair(reduced, free_column, places);
        log_class->rational_part = candidate.rational_part; log_class->root_part = candidate.root_part;
        found = !poly_is_zero(log_class->root_part) && !poly_is_zero(log_class->rational_part) && class_kappa(logs, log_class);
        if (!found) {
            free_polynomial(log_class->rational_part); free_polynomial(log_class->root_part);
            log_class->rational_part = log_class->root_part = NULL;
        }
    }
    matrix_free(matrix); matrix_free(reduced);
    return found;
}

// g for the class: vanishing order m = 1 .. MAX_ORDER at its places, pole order at ∞ up to m·deg D_c + deg U
static bool find_function(const Logs* logs, ResidueClass* log_class) {
    int radicand_degree = polynomial_degree(logs->radicand), modulus_degree = polynomial_degree(log_class->modulus);
    Polynomial* denominator_power = poly_copy(log_class->modulus);
    bool found = false;
    for (int order = 1; order <= MAX_ORDER && !found; order++) {
        if (order > 1) {
            Polynomial* next_power = poly_multiply(denominator_power, log_class->modulus);
            free_polynomial(denominator_power); denominator_power = next_power;
        }
        Polynomial* root_lift = lifted_root(logs, log_class, denominator_power);
        int lowest = order * modulus_degree;
        for (int pole_order = lowest; root_lift && pole_order <= lowest + radicand_degree && !found; pole_order++) {
            Places places = { root_lift, denominator_power, pole_order / 2,
                              radicand_degree % 2 ? (pole_order - radicand_degree) / 2 : pole_order / 2 - radicand_degree / 2 };
            if ((radicand_degree % 2 && pole_order < radicand_degree) || places.degree_b < 0
                || places.degree_a + places.degree_b + 2 > MAX_COLS) continue;
            found = try_degrees(logs, log_class, &places);
        }
        if (root_lift) free_polynomial(root_lift);
    }
    free_polynomial(denominator_power);
    return found;
}

// --- the answer ---

// how P/D compares with the logs' Σ κ_c·s_c·T_c
typedef enum { LOGS_DIFFER, LOGS_MATCH, LOGS_FIRST_KIND } LogsFit;

// P/D - Σ κ_c·s_c·T_c: 0, or a polynomial R with R·dx/y not exact and without residues, or anything else
static LogsFit logs_match(const Logs* logs) {
    QFn sum = qfn_zero();
    for (int i = 0; i < logs->class_count; i++) {
        const ResidueClass* log_class = &logs->classes[i];
        QFn log_coefficient = log_coefficient_of(logs->radicand, log_class);
        Rational kappa_square;
        rat_init(&kappa_square);
        rat_mul(&kappa_square, &log_class->log_multiplier, &log_class->residue_square);
        QFn scale = qfn_rat(&kappa_square), term = qfn_mul(&log_coefficient, &scale), next = qfn_add(&sum, &term, 1);
        qfn_free(&sum); qfn_free(&log_coefficient); qfn_free(&scale); qfn_free(&term);
        sum = next;
        rat_clear(&kappa_square);
    }
    QFn target = qfn_from(poly_copy(logs->log_numerator), poly_copy(logs->log_denominator)), difference = qfn_add(&sum, &target, -1);
    LogsFit fit = qfn_is_zero(&difference) ? LOGS_MATCH
                : polynomial_degree(difference.den) == 0 && no_residue_rest(logs->radicand, difference.num) ? LOGS_FIRST_KIND
                                                                                                         : LOGS_DIFFER;
    qfn_free(&sum); qfn_free(&target); qfn_free(&difference);
    return fit;
}

// the printed form of g = sqrt(s)·A + B·y: sqrt(m)·A2 + B2·y with sqrt(|s|) = r·sqrt(m), A2 = λ·r·A and B2 = λ·B for
// one λ (B2 monic, then integer coefficients), which leaves g/ḡ and A/(B·y) unchanged; flip when A2 led negative
typedef struct {
    Polynomial *rational_part, *root_part;                      // A2 and B2
    mpz_t squarefree;                                           // m
    bool flip;
} Printed;

// the lcm of the denominators of first's and second's coefficients
static void denominator_lcm(const Polynomial* first, const Polynomial* second, mpz_t lcm) {
    mpz_set_ui(lcm, 1);
    for (const Term* term = first->head; term; term = term->next) mpz_lcm(lcm, lcm, mpq_denref(term->coeff.val));
    for (const Term* term = second->head; term; term = term->next) mpz_lcm(lcm, lcm, mpq_denref(term->coeff.val));
}

static Printed printed_of(const ResidueClass* log_class) {
    Printed printed;
    mpz_init(printed.squarefree);
    Rational abs_square, lead_a, root_rational, lead_b, scale;            // |s|, the leading coefficient of A2, ...
    rat_init(&abs_square); rat_init(&lead_a); rat_init(&root_rational); rat_init(&lead_b); rat_init(&scale);
    rat_abs(&abs_square, &log_class->residue_square);
    rat_sqrt_split(&abs_square, &root_rational, printed.squarefree);
    poly_coeff(&lead_b, log_class->root_part, polynomial_degree(log_class->root_part));
    rat_div(&scale, &root_rational, &lead_b);
    Polynomial *scaled_a = poly_scale(log_class->rational_part, &scale), *monic_b = poly_copy(log_class->root_part);
    poly_make_monic(monic_b);
    mpz_t lcm;
    mpz_init(lcm);
    denominator_lcm(scaled_a, monic_b, lcm);
    mpq_set_z(scale.val, lcm);
    printed.rational_part = poly_scale(scaled_a, &scale); printed.root_part = poly_scale(monic_b, &scale);
    poly_coeff(&lead_a, printed.rational_part, polynomial_degree(printed.rational_part));
    printed.flip = rat_is_negative(&lead_a);
    if (printed.flip) {
        Rational minus_one = rat_from_si(-1, 1);
        Polynomial* negated = poly_scale(printed.rational_part, &minus_one);
        free_polynomial(printed.rational_part); printed.rational_part = negated; rat_clear(&minus_one);
    }
    free_polynomial(scaled_a); free_polynomial(monic_b); mpz_clear(lcm);
    rat_clear(&abs_square); rat_clear(&lead_a); rat_clear(&root_rational); rat_clear(&lead_b); rat_clear(&scale);
    return printed;
}

// sqrt(squarefree)·poly (poly alone when squarefree = 1)
static Expr* surd_times_poly(const mpz_t squarefree, const Polynomial* poly) {
    Rational one = rat_one_val();
    Expr* expr = mpz_cmp_ui(squarefree, 1) == 0 ? create_poly_expr(poly_copy(poly))
                                                : surd_times(&one, squarefree, create_poly_expr(poly_copy(poly)));
    rat_clear(&one);
    return expr;
}

// coefficient·y (y alone when the coefficient is 1)
static Expr* poly_times_root(const Polynomial* coefficient, const Polynomial* radicand) {
    Expr* root = create_sqrt(create_poly_expr(poly_copy(radicand)));
    Rational constant;
    rat_init(&constant);
    poly_coeff(&constant, coefficient, 0);
    bool is_one = polynomial_degree(coefficient) == 0 && rat_is_one(&constant);
    rat_clear(&constant);
    return is_one ? root : create_mul(create_poly_expr(poly_copy(coefficient)), root);
}

// factor·sqrt(|s|)·expr, the coefficient in front of a term
static Expr* coefficient_times(const ResidueClass* log_class, const Rational* factor, Expr* expr) {
    Rational abs_square, root_rational, product;
    rat_init(&abs_square); rat_init(&root_rational); rat_init(&product);
    rat_abs(&abs_square, &log_class->residue_square);
    mpz_t squarefree;
    mpz_init(squarefree);
    rat_sqrt_split(&abs_square, &root_rational, squarefree);
    rat_mul(&product, &root_rational, factor);
    Expr* result = surd_times(&product, squarefree, expr);
    mpz_clear(squarefree); rat_clear(&abs_square); rat_clear(&root_rational); rat_clear(&product);
    return result;
}

// κ·sqrt(s)·ln|(sqrt(s)·A + B·y)/(sqrt(s)·A - B·y)| for s > 0; -2κ·sqrt(-s)·atan(sqrt(-s)·A/(B·y)) for s < 0
static Expr* class_term(const Polynomial* radicand, const ResidueClass* log_class) {
    Printed printed = printed_of(log_class);
    Expr *surd_part = surd_times_poly(printed.squarefree, printed.rational_part);
    Expr *root_part = poly_times_root(printed.root_part, radicand), *term;
    bool positive = !rat_is_negative(&log_class->residue_square);
    Rational factor = rat_from_si(positive ? 1 : -2, 1);              // -2κ for atan, κ for ln; negated when flipped
    rat_mul(&factor, &factor, &log_class->log_multiplier);
    if (printed.flip) rat_neg(&factor, &factor);
    if (positive) {
        Expr* sum = create_add(expr_copy(surd_part), expr_copy(root_part));
        term = coefficient_times(log_class, &factor, create_ln(create_div(sum, create_sub(surd_part, root_part))));
    } else term = coefficient_times(log_class, &factor, create_atan(create_div(surd_part, root_part)));
    rat_clear(&factor);
    free_polynomial(printed.rational_part); free_polynomial(printed.root_part); mpz_clear(printed.squarefree);
    return term;
}

Expr* algebraic_with_logs(const Polynomial* radicand, const QFn* cofactor, bool* first_kind) {
    HermiteLog hermite;
    if (!hermite_log_split(radicand, cofactor, &hermite)) return NULL;
    if (polynomial_degree(hermite.log_denominator) == 0) {      // residues at infinity only: Pell's equation (pell.c)
        Expr* pell_part = pell_log_part(radicand, hermite.log_numerator, first_kind);
        Expr* result = pell_part && !qfn_is_zero(&hermite.algebraic)
                     ? create_add(create_mul(qfn_expr(&hermite.algebraic), create_sqrt(create_poly_expr(poly_copy(radicand)))), pell_part)
                     : pell_part;
        hermite_log_free(&hermite);
        return result;
    }
    Logs logs = { radicand, hermite.log_numerator, hermite.log_denominator, poly_derivative(hermite.log_denominator), .class_count = 0 };
    bool ok = classes_of(&logs);
    for (int i = 0; ok && i < logs.class_count; i++) ok = find_function(&logs, &logs.classes[i]);
    Expr* result = NULL;
    LogsFit fit = ok ? logs_match(&logs) : LOGS_DIFFER;
    *first_kind = fit == LOGS_FIRST_KIND;
    if (fit == LOGS_MATCH) {
        result = qfn_is_zero(&hermite.algebraic)
               ? NULL : create_mul(qfn_expr(&hermite.algebraic), create_sqrt(create_poly_expr(poly_copy(radicand))));
        for (int i = 0; i < logs.class_count; i++) {
            Expr* term = class_term(radicand, &logs.classes[i]);
            result = result ? create_add(result, term) : term;
        }
    }
    logs_free(&logs);
    hermite_log_free(&hermite);
    return result;
}
