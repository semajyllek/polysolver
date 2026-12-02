// Elliptic integrals of the third kind proved non-elementary by Mazur's bound. In the comments U is the radicand (a
// squarefree cubic), b the cofactor of y = sqrt(U), P and D the numerator and denominator of the split's log part, d a
// square class (the twist factor). For y² = U the split b·y = (Q·y)' + P/(D·y) leaves residues ρ(a)/y(a) at the places
// (a, ±y(a)) over the roots a of D, ρ = P/D'
// (∞ is one place, its residue 0). With every residue at rational a, U(a) = d·q² puts the residues of one square
// class d in Q·(1/sqrt(d)), classes of different d being independent over Q. By Risch and Trager, ∫ b·y elementary
// needs each class's divisor Σ w·((a, q·sqrt(d)) - (a, -q·sqrt(d))), w = ρ(a)/q, to be torsion in the Jacobian,
// that is the point Σ n·(a, q) (n the w scaled to coprime integers) on the twist d·y² = U to be torsion. That curve
// is an elliptic curve over Q and the point is rational, so by Mazur its order would be at most 12: when no k·Q,
// k <= 12, is the identity, the integral is not elementary. A quartic with a rational root r becomes a cubic by
// x = r + 1/t.
#include "algsqrt.h"
#include "factor.h"
#include <stdlib.h>

enum { MAZUR_BOUND = 12, MAX_POLES = 16 };                     // Mazur's bound on torsion orders over Q

// y² = x³ + A2·x² + A4·x + A6
typedef struct {
    Rational x2_coeff, x_coeff, constant;                       // A2, A4, A6
} Curve;

// a point of the curve, or the identity ∞
typedef struct {
    Rational x, y;
    bool at_infinity;
} Point;

static void point_init(Point* point) { rat_init(&point->x); rat_init(&point->y); point->at_infinity = true; }
static void point_clear(Point* point) { rat_clear(&point->x); rat_clear(&point->y); }
static void point_set(Point* target, const Point* source) {
    rat_set(&target->x, &source->x); rat_set(&target->y, &source->y); target->at_infinity = source->at_infinity;
}

// the slope of the tangent at first = second, or of the chord through first and second
static Rational slope(const Curve* curve, const Point* first, const Point* second) {
    Rational rise, run, result;
    rat_init(&rise); rat_init(&run); rat_init(&result);
    if (rat_eq(&first->x, &second->x)) {                        // (3x² + 2·A2·x + A4)/(2y)
        Rational three = rat_from_si(3, 1), x2_term;
        rat_init(&x2_term);
        rat_mul(&rise, &first->x, &first->x); rat_mul(&rise, &rise, &three);
        rat_mul(&x2_term, &curve->x2_coeff, &first->x); rat_add(&rise, &rise, &x2_term); rat_add(&rise, &rise, &x2_term);
        rat_add(&rise, &rise, &curve->x_coeff);
        rat_add(&run, &first->y, &first->y);
        rat_clear(&three); rat_clear(&x2_term);
    } else { rat_sub(&rise, &second->y, &first->y); rat_sub(&run, &second->x, &first->x); }
    rat_div(&result, &rise, &run);
    rat_clear(&rise); rat_clear(&run);
    return result;
}

// sum += addend in the group with identity ∞ (addend may be sum itself: doubling)
static void point_add(const Curve* curve, Point* sum, const Point* addend) {
    if (addend->at_infinity) return;
    if (sum->at_infinity) { point_set(sum, addend); return; }
    Rational y_sum, new_x;
    rat_init(&y_sum); rat_init(&new_x);
    rat_add(&y_sum, &sum->y, &addend->y);
    if (rat_eq(&sum->x, &addend->x) && rat_is_zero(&y_sum)) sum->at_infinity = true;   // addend = -sum (or 2-torsion doubled)
    else {
        Rational lambda = slope(curve, sum, addend), drop;
        rat_init(&drop);
        rat_mul(&new_x, &lambda, &lambda); rat_sub(&new_x, &new_x, &curve->x2_coeff);         // x3 = λ² - A2 - x1 - x2
        rat_sub(&new_x, &new_x, &sum->x); rat_sub(&new_x, &new_x, &addend->x);
        rat_sub(&drop, &sum->x, &new_x); rat_mul(&drop, &drop, &lambda);
        rat_sub(&sum->y, &drop, &sum->y);                                                 // y3 = λ·(x1 - x3) - y1
        rat_set(&sum->x, &new_x);
        rat_clear(&lambda); rat_clear(&drop);
    }
    rat_clear(&y_sum); rat_clear(&new_x);
}

// point = multiplier·point by doubling and adding (multiplier < 0: the negative of |multiplier|·point)
static void point_times(const Curve* curve, Point* point, const mpz_t multiplier) {
    Point result;
    point_init(&result);
    mpz_t magnitude;
    mpz_init(magnitude);
    mpz_abs(magnitude, multiplier);
    for (size_t bit = mpz_sizeinbase(magnitude, 2); bit-- > 0;) {
        point_add(curve, &result, &result);
        if (mpz_tstbit(magnitude, bit)) point_add(curve, &result, point);
    }
    if (mpz_sgn(multiplier) < 0 && !result.at_infinity) rat_neg(&result.y, &result.y);
    point_set(point, &result);
    point_clear(&result);
    mpz_clear(magnitude);
}

// order·point = ∞ for some 1 <= order <= 12
static bool has_small_order(const Curve* curve, const Point* point) {
    Point multiple;
    point_init(&multiple);
    bool hit_identity = false;
    for (int order = 1; order <= MAZUR_BOUND && !hit_identity; order++) {
        point_add(curve, &multiple, point);
        hit_identity = multiple.at_infinity;
    }
    point_clear(&multiple);
    return hit_identity;
}

// --- the residues ---

// a pole x = a with ρ(a) = P(a)/D'(a) ≠ 0 and U(a); in its square class U(a) = d·q² and the weight ρ/q
typedef struct {
    Rational x, residue_numerator, radicand_value, class_root, weight;
    int class_head;                                             // the index of its class's first pole, -1 before
} Pole;

typedef struct {
    Pole pole[MAX_POLES];
    int count;
} Poles;

static void poles_free(Poles* poles) {
    for (int i = 0; i < poles->count; i++) {
        Pole* pole = &poles->pole[i];
        rat_clear(&pole->x); rat_clear(&pole->residue_numerator); rat_clear(&pole->radicand_value);
        rat_clear(&pole->class_root); rat_clear(&pole->weight);
    }
}

// the split's numerator P and denominator D with the radicand U, read together
typedef struct {
    const Polynomial *radicand, *numerator, *denominator;
} Residues;

// the root of a linear polynomial c1·x + c0
static Rational linear_root(const Polynomial* linear) {
    Rational root, slope_coeff;
    rat_init(&root); rat_init(&slope_coeff);
    poly_coeff(&root, linear, 0); poly_coeff(&slope_coeff, linear, 1);
    rat_div(&root, &root, &slope_coeff); rat_neg(&root, &root);
    rat_clear(&slope_coeff);
    return root;
}

// the pole at the root of a linear factor into poles when its residue is nonzero; false when poles is full
static bool add_pole(const Residues* split, const Polynomial* factor, Poles* poles) {
    Rational x = linear_root(factor), numerator_value, derivative_value;
    rat_init(&numerator_value); rat_init(&derivative_value);
    Polynomial* denominator_derivative = poly_derivative(split->denominator);
    poly_eval_rat(&numerator_value, split->numerator, &x);
    poly_eval_rat(&derivative_value, denominator_derivative, &x);
    rat_div(&numerator_value, &numerator_value, &derivative_value);   // ρ(x) = P(x)/D'(x)
    free_polynomial(denominator_derivative);
    bool room = true;
    if (!rat_is_zero(&numerator_value) && (room = poles->count < MAX_POLES)) {
        Pole* pole = &poles->pole[poles->count++];
        rat_init(&pole->x); rat_init(&pole->residue_numerator); rat_init(&pole->radicand_value);
        rat_init(&pole->class_root); rat_init(&pole->weight);
        rat_set(&pole->x, &x); rat_set(&pole->residue_numerator, &numerator_value);
        poly_eval_rat(&pole->radicand_value, split->radicand, &x);
        pole->class_head = -1;
    }
    rat_clear(&x); rat_clear(&numerator_value); rat_clear(&derivative_value);
    return room;
}

// the poles of P/(D·y), each at a rational point; false when a factor of degree >= 2 carries a residue
static bool collect_poles(const Residues* split, Poles* poles) {
    Factorization* factors = factorize(split->denominator);
    bool ok = factors != NULL;
    for (int i = 0; ok && i < factors->count; i++) {
        const Polynomial* factor = factors->factors[i];
        if (polynomial_degree(factor) == 1) { ok = add_pole(split, factor, poles); continue; }
        Polynomial* remainder = poly_mod(split->numerator, factor);   // ρ ≡ 0 mod the factor: no residue there
        ok = poly_is_zero(remainder);
        free_polynomial(remainder);
    }
    if (factors) free_factorization(factors);
    return ok;
}

// sqrt(square) for a rational square; false otherwise
static bool rat_square_root(Rational* root, const Rational* square) {
    if (rat_is_negative(square)) return false;
    if (!mpz_perfect_square_p(mpq_numref(square->val)) || !mpz_perfect_square_p(mpq_denref(square->val))) return false;
    mpz_t numerator_root, denominator_root;
    mpz_init(numerator_root); mpz_init(denominator_root);
    mpz_sqrt(numerator_root, mpq_numref(square->val)); mpz_sqrt(denominator_root, mpq_denref(square->val));
    mpq_set_num(root->val, numerator_root); mpq_set_den(root->val, denominator_root); mpq_canonicalize(root->val);
    mpz_clear(numerator_root); mpz_clear(denominator_root);
    return true;
}

// the twist d·y² = a3·x³ + a2·x² + a1·x + a0 as Y² = X³ + d·a2·X² + d²·a1·a3·X + d³·a0·a3² (X = d·a3·x, Y = d²·a3·y)
static Curve twist(const Polynomial* cubic, const Rational* twist_factor) {
    Curve curve;
    Rational coeff[4], product;
    for (int i = 0; i < 4; i++) { rat_init(&coeff[i]); poly_coeff(&coeff[i], cubic, i); }
    rat_init(&product); rat_init(&curve.x2_coeff); rat_init(&curve.x_coeff); rat_init(&curve.constant);
    rat_mul(&curve.x2_coeff, twist_factor, &coeff[2]);
    rat_mul(&product, twist_factor, twist_factor); rat_mul(&product, &product, &coeff[1]); rat_mul(&curve.x_coeff, &product, &coeff[3]);
    rat_mul(&product, twist_factor, twist_factor); rat_mul(&product, &product, twist_factor); rat_mul(&product, &product, &coeff[0]);
    rat_mul(&product, &product, &coeff[3]); rat_mul(&curve.constant, &product, &coeff[3]);
    for (int i = 0; i < 4; i++) rat_clear(&coeff[i]);
    rat_clear(&product);
    return curve;
}

static void curve_clear(Curve* curve) { rat_clear(&curve->x2_coeff); rat_clear(&curve->x_coeff); rat_clear(&curve->constant); }

// the class of pole head: every unclassed pole with U(x)/U(x_head) a square q² joins it, with weight ρ/q
static void square_class(Poles* poles, int head) {
    Rational ratio;
    rat_init(&ratio);
    for (int j = head; j < poles->count; j++) {
        Pole* pole = &poles->pole[j];
        if (pole->class_head >= 0) continue;
        rat_div(&ratio, &pole->radicand_value, &poles->pole[head].radicand_value);
        if (!rat_square_root(&pole->class_root, &ratio)) continue;
        rat_div(&pole->weight, &pole->residue_numerator, &pole->class_root);
        pole->class_head = head;
    }
    rat_clear(&ratio);
}

// a class's scale: weight·lcm/gcd are coprime integers
typedef struct {
    mpz_t lcm, gcd;                                             // of the weights' denominators, of the scaled numerators
} Scale;

// weight·lcm/gcd for one weight of the class
static void integer_weight(mpz_t out, const Rational* weight, const Scale* scale) {
    mpz_divexact(out, scale->lcm, mpq_denref(weight->val));
    mpz_mul(out, out, mpq_numref(weight->val));
    if (mpz_sgn(scale->gcd)) mpz_divexact(out, out, scale->gcd);
}

// the scale of class head's weights (initializes scale)
static void class_scale(const Poles* poles, int head, Scale* scale) {
    mpz_t scaled;
    mpz_init(scaled);
    mpz_init_set_ui(scale->lcm, 1); mpz_init_set_ui(scale->gcd, 0);
    for (int j = head; j < poles->count; j++)
        if (poles->pole[j].class_head == head) mpz_lcm(scale->lcm, scale->lcm, mpq_denref(poles->pole[j].weight.val));
    for (int j = head; j < poles->count; j++)
        if (poles->pole[j].class_head == head) {
            integer_weight(scaled, &poles->pole[j].weight, scale);
            mpz_gcd(scale->gcd, scale->gcd, scaled);
        }
    mpz_clear(scaled);
}

// the curve of a class with the scale of its coordinates: X = d·a3·x, Y = d²·a3·y
typedef struct {
    Curve curve;
    Rational x_scale, y_scale;
} Twist;

// a pole's point taken multiplier times
typedef struct {
    const Pole* pole;
    mpz_srcptr multiplier;
} Multiple;

// multiplier·(X, Y) of the pole added to sum
static void add_multiple(const Twist* twisted, const Multiple* term, Point* sum) {
    Point point;
    point_init(&point);
    point.at_infinity = false;
    rat_mul(&point.x, &twisted->x_scale, &term->pole->x); rat_mul(&point.y, &twisted->y_scale, &term->pole->class_root);
    point_times(&twisted->curve, &point, term->multiplier);
    point_add(&twisted->curve, sum, &point);
    point_clear(&point);
}

// class head's point Σ n·(x, q) on d·y² = U has order above 12 (so it is not torsion)
static bool class_refutes(const Polynomial* cubic, const Poles* poles, int head) {
    const Rational* twist_factor = &poles->pole[head].radicand_value;
    Twist twisted;
    twisted.curve = twist(cubic, twist_factor);
    Rational lead;
    rat_init(&lead); rat_init(&twisted.x_scale); rat_init(&twisted.y_scale);
    poly_coeff(&lead, cubic, 3);
    rat_mul(&twisted.x_scale, twist_factor, &lead); rat_mul(&twisted.y_scale, &twisted.x_scale, twist_factor);
    Scale scale;
    class_scale(poles, head, &scale);
    mpz_t multiplier;
    mpz_init(multiplier);
    Point sum;
    point_init(&sum);
    for (int j = head; j < poles->count; j++) if (poles->pole[j].class_head == head) {
        integer_weight(multiplier, &poles->pole[j].weight, &scale);
        add_multiple(&twisted, &(Multiple){ &poles->pole[j], multiplier }, &sum);
    }
    bool refutes = !has_small_order(&twisted.curve, &sum);
    point_clear(&sum);
    mpz_clear(scale.lcm); mpz_clear(scale.gcd); mpz_clear(multiplier);
    rat_clear(&lead); rat_clear(&twisted.x_scale); rat_clear(&twisted.y_scale); curve_clear(&twisted.curve);
    return refutes;
}

// a squarefree cubic: some square class of the residues of cofactor·sqrt(cubic) is not torsion
static bool cubic_refutes(const Polynomial* cubic, const QFn* cofactor) {
    HermiteLog hermite;
    if (!hermite_log_split(cubic, cofactor, &hermite)) return false;
    Residues split = { cubic, hermite.log_numerator, hermite.log_denominator };            // the log part P/(D·y)
    Poles poles = { .count = 0 };
    bool refutes = false;
    if (collect_poles(&split, &poles))
        for (int head = 0; head < poles.count && !refutes; head++)
            if (poles.pole[head].class_head < 0) { square_class(&poles, head); refutes = class_refutes(cubic, &poles, head); }
    poles_free(&poles);
    hermite_log_free(&hermite);
    return refutes;
}

// --- quartics with a rational root r: t = 1/(x - r), b·sqrt(U) dx = -b(r + 1/t)/t^4 · sqrt(V(t)) dt, V = t^4·U(r + 1/t) ---

// t^k·p(r + 1/t) = Σ c_i·(r·t + 1)^i·t^(k-i) for k = total_degree >= deg p
static Polynomial* at_inverse(const Polynomial* poly, const Rational* root, int total_degree) {
    Polynomial *shifted = create_polynomial(), *sum = create_polynomial();
    Rational one = rat_one_val();
    add_term(shifted, root, 1); add_term(shifted, &one, 0);   // r·t + 1
    for (const Term* term = poly->head; term; term = term->next) {
        Polynomial *power = poly_pow(shifted, (unsigned)term->exponent), *monomial = create_polynomial();
        add_term(monomial, &term->coeff, total_degree - term->exponent);
        Polynomial *product = poly_multiply(power, monomial), *next = poly_add(sum, product);
        free_polynomial(power); free_polynomial(monomial); free_polynomial(product); free_polynomial(sum);
        sum = next;
    }
    free_polynomial(shifted); rat_clear(&one);
    return sum;
}

// a rational root of poly into root; false when there is none
static bool rational_root(const Polynomial* poly, Rational* root) {
    Factorization* factors = factorize(poly);
    bool found = false;
    for (int i = 0; factors && i < factors->count && !found; i++) {
        if (polynomial_degree(factors->factors[i]) != 1) continue;
        Rational linear = linear_root(factors->factors[i]);
        rat_set(root, &linear);
        rat_clear(&linear);
        found = true;
    }
    if (factors) free_factorization(factors);
    return found;
}

bool quartic_as_cubic(const Polynomial* radicand, const QFn* cofactor, Cubic* out) {
    Rational root;
    rat_init(&root);
    bool found = polynomial_degree(radicand) == 4 && rational_root(radicand, &root);
    if (found) {
        int num_degree = polynomial_degree(cofactor->num), den_degree = polynomial_degree(cofactor->den);
        int total_degree = num_degree > den_degree ? num_degree : den_degree;
        Polynomial* numerator = at_inverse(cofactor->num, &root, total_degree);
        Polynomial* denominator = at_inverse(cofactor->den, &root, total_degree);
        Polynomial* t4 = create_polynomial();
        Rational one = rat_one_val(), minus_one = rat_from_si(-1, 1);
        add_term(t4, &one, 4);
        out->radicand = at_inverse(radicand, &root, 4);         // deg 3: U(r) = 0
        out->cofactor = qfn_from(poly_scale(numerator, &minus_one), poly_multiply(denominator, t4));   // -b(r + 1/t)/t^4
        free_polynomial(numerator); free_polynomial(denominator); free_polynomial(t4);
        rat_clear(&one); rat_clear(&minus_one);
    }
    rat_clear(&root);
    return found;
}

bool torsion_refutes(const Polynomial* radicand, const QFn* cofactor) {
    int degree = polynomial_degree(radicand);
    if ((degree != 3 && degree != 4) || !squarefree_root(radicand)) return false;
    if (degree == 3) return cubic_refutes(radicand, cofactor);
    Cubic cubic;
    if (!quartic_as_cubic(radicand, cofactor, &cubic)) return false;
    bool refutes = cubic_refutes(cubic.radicand, &cubic.cofactor);
    free_polynomial(cubic.radicand); qfn_free(&cubic.cofactor);
    return refutes;
}
