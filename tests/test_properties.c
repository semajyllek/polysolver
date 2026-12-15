#include <time.h>
// Regression tests for every defect found by probing the CLI, plus seeded
// property tests that check invariants on generated inputs instead of fixed outputs:
//   factor:     content · Π f_i^m_i == input, and known irreducibles come back exactly
//   roots:      every isolating interval brackets a sign change; real-root counts match
//   integrate:  d/dx F == f exactly, on integrands built backwards from known pieces
//   linear:     A · solve(A, A·x) == A·x exactly, det(A)·det(A^-1) == 1
//   printing:   parse(print(p)) == p for large random polynomials
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "parser.h"
#include "expression.h"
#include "factor.h"
#include "solver.h"
#include "matrix.h"
#include "logpart.h"
#include "test_subres_ref.h"
#include "rootform.h"
#include "definite.h"
#include "constfold.h"
#include "k2poly.h"
#include "qsurd.h"
#include "modgcd.h"
#include "risch.h"
#include "expfield.h"
#include "algsqrt.h"
#include "paramexpr.h"
#include "paramint.h"
#include "answersimp.h"
#include "groebner.h"
#include "polysys.h"
#include "limit.h"
#include "treediff.h"
#include "elliptic.h"
#include "paramint.h"
#include "pfrac.h"
#include "strbuf.h"
#include <complex.h>

static bool derivative_is(const Expr* F, const Polynomial* num, const Polynomial* den);

typedef struct { double x0, h; } Stencil;

// 5-point central difference of F at st.x0 with step st.h
static double stencil(const Expr* F, Stencil st, bool* ok) {
    double x0 = st.x0, h = st.h;
    return (-expr_eval(F, x0 + 2 * h, ok) + 8 * expr_eval(F, x0 + h, ok)
            - 8 * expr_eval(F, x0 - h, ok) + expr_eval(F, x0 - 2 * h, ok)) / (12 * h);
}

// F' == num/den in double precision at sample points where the difference quotient has
// converged (two step sizes agree, i.e. no pole nearby); for answers with radicals and trig
// constants, which the exact recognizer does not model
static bool numeric_derivative_is(const Expr* F, const Polynomial* num, const Polynomial* den) {
    const double xs[] = { -2.7, -1.3, -0.45, 0.35, 1.15, 2.45, -3.9, 3.7 };
    int checked = 0;
    for (size_t i = 0; i < sizeof xs / sizeof xs[0]; i++) {
        double x0 = xs[i], d = poly_evaluate(den, x0);
        bool ok = d != 0;
        double f = poly_evaluate(num, x0) / d, d1 = stencil(F, (Stencil){ x0, 1e-3 }, &ok),
               d2 = stencil(F, (Stencil){ x0, 5e-4 }, &ok);
        if (!ok || fabs(d1 - d2) > 1e-9 * (1 + fabs(f))) continue; // not converged: pole nearby
        if (fabs(d2 - f) > 1e-7 * (1 + fabs(f))) return false;
        checked++;
    }
    return checked >= 3;
}

#define SEED 20261113ULL
#define TRIALS 60

// --- deterministic PRNG (xorshift64*) ---

static unsigned long long rng_state = SEED;

static long rnd(long lo, long hi) { // inclusive range
    rng_state ^= rng_state >> 12;
    rng_state ^= rng_state << 25;
    rng_state ^= rng_state >> 27;
    unsigned long long v = rng_state * 2685821657736338717ULL;
    return lo + (long)(v % (unsigned long long)(hi - lo + 1));
}

// --- helpers ---

// run a CLI-style action on an input string and return the printed result (caller frees)
static char* simplify_str(const char* in) {
    Expr* e = parse_and_simplify(in);
    assert(e);
    char* s = expr_to_string(e);
    free_expr(e);
    return s;
}

static char* factor_str(const char* in) {
    Expr* e = parse_and_simplify(in);
    assert(e && e->type == EXPR_POLY);
    Factorization* f = factorize(e->poly);
    char* s = factorization_to_string(f);
    free_factorization(f);
    free_expr(e);
    return s;
}

typedef Expr* (*IntegrateFn)(Expr*, const char*);

static Expr* integrate_with(IntegrateFn fn, const char* in) {
    Expr* e = parse_and_simplify(in);
    assert(e);
    Expr* r = fn(e, "x");
    free_expr(e);
    return r;
}

static Expr* integrate_str(const char* in) { return integrate_with(integrate, in); }

static void expect_str(char* got, const char* want) {
    if (strcmp(got, want) != 0) {
        fprintf(stderr, "    expected: %s\n    got:      %s\n", want, got);
        assert(0);
    }
    free(got);
}

static Polynomial* poly_si(const long* c, int deg) { // c[i] is the coefficient of x^i
    Polynomial* p = create_polynomial();
    for (int i = deg; i >= 0; i--) {
        Rational r = rat_from_int(c[i]);
        add_term(p, &r, i);
        rat_clear(&r);
    }
    return p;
}

static bool poly_equal(const Polynomial* a, const Polynomial* b) {
    Polynomial* d = poly_subtract(a, b);
    bool eq = poly_is_zero(d);
    free_polynomial(d);
    return eq;
}

/***********************************************************************
*  regression tests: one per defect found by running the CLI
*************************************************************************/

static void test_reg_big_literals_exact(void) {
    expect_str(simplify_str("x^2 - 10000000000000000000000*x"), "x^2 - 10000000000000000000000x");
    expect_str(simplify_str("9007199254740993x"), "9007199254740993x"); // 2^53 + 1
    expect_str(simplify_str("0.1x + 0.2x"), "3/10x");
    expect_str(simplify_str("1.5e3x + 2e-2"), "1500x + 1/50");
    printf("  test_reg_big_literals_exact PASSED\n");
}

static void test_reg_matrix_big_entries(void) {
    Matrix* m = matrix_parse("[[10000000000000000000000,0],[0,1]]");
    assert(m);
    Rational d;
    rat_init(&d);
    matrix_det(&d, m);
    expect_str(rat_to_string(&d), "10000000000000000000000");
    rat_clear(&d);
    matrix_free(m);
    printf("  test_reg_matrix_big_entries PASSED\n");
}

static void test_reg_output_not_truncated(void) {
    Expr* e = parse_and_simplify("(x+1)^500");
    assert(e && e->type == EXPR_POLY);
    char* s = expr_to_string(e);
    mpz_t binom;
    mpz_init(binom);
    mpz_bin_uiui(binom, 500, 250); // 150 digits, past the old 128-byte buffer
    char* want = mpz_get_str(NULL, 10, binom);
    size_t cap = strlen(want) + 8;
    char* needle = malloc(cap);
    snprintf(needle, cap, " %sx^250 ", want);
    assert(strstr(s, needle) != NULL);
    free(needle); free(want); free(s);
    mpz_clear(binom);
    free_expr(e);
    printf("  test_reg_output_not_truncated PASSED\n");
}

static void test_reg_rejects_non_polynomials(void) {
    assert(parse_and_simplify("1/0") == NULL);
    assert(parse_and_simplify("x^(1/2)") == NULL);
    assert(parse_and_simplify("x^1000000000") == NULL);
    printf("  test_reg_rejects_non_polynomials PASSED\n");
}

// trailing or malformed input is an error, never a silently shortened expression
// Lazard–Rioboo–Trager: irreducible denominator factors of degree >= 3 (RootSum kept)
static void test_reg_integrate_lrt(void) {
    struct { const char* f; const char* F; } cases[] = {
        { "1/(x^3-2)", "RootSum(108t^3 - 1, t -> t * ln(x - 6t))" },        // used to be refused
        { "1/(x^4+1)", "RootSum(256t^4 + 1, t -> t * ln(x + 4t))" },
        { "x/(x^4+1)", "1/2 * atan(x^2)" },                                 // complex pair, LogToAtan
        { "x^2/(x^6+1)", "1/3 * atan(x^3)" },                               // like terms merged
        { "(x^2+1)/(x^4-x^2+1)", "atan(x^3) + atan(x)" },                   // continuous atans
        { "x/(x^4-2)", "-1/8 * sqrt(2) * ln(abs((x^2 + sqrt(2)) / (x^2 - sqrt(2))))" }, // real pair
        { "3x^2/(x^3-2)", "ln(abs(x^3 - 2))" },                                  // rational log coefficient
        { "x/(x^4+3)", "1/6 * sqrt(3) * atan(x^2 / sqrt(3))" },             // complex pair, irrational i-part
        { "x^3/(x^8+5)", "1/20 * sqrt(5) * atan(x^4 / sqrt(5))" },
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        Expr* r = integrate_with(integrate_rootsum, cases[i].f);
        assert(r != NULL);
        expect_str(expr_to_string(r), cases[i].F);
        free_expr(r);
    }
    printf("  test_reg_integrate_lrt PASSED\n");
}

// RootSum expanded into radicals, cos/sin(kπ/N) and real ln/atan when the roots are known
// (binomials and rescaled cyclotomics); every string was checked to 60 digits with SymPy
static void test_reg_integrate_radicals(void) {
    struct { const char* f; const char* F; } cases[] = {
        { "1/(x^3-2)", // real root + one pair
          "1/6 * 2^(1/3) * ln(abs(x - 2^(1/3))) - 1/12 * 2^(1/3) * ln(abs(x^2 + 2^(1/3) * x + 2^(2/3))) - 1/6 * 2^(1/3) * sqrt(3) * atan(1/3 * 2^(2/3) * sqrt(3) * x + 1/3 * sqrt(3))" },
        { "1/(x^4+1)", // textbook sqrt(2) form
          "-1/8 * sqrt(2) * ln(abs(x^2 - sqrt(2) * x + 1)) + 1/4 * sqrt(2) * atan(sqrt(2) * x - 1) + 1/8 * sqrt(2) * ln(abs(x^2 + sqrt(2) * x + 1)) + 1/4 * sqrt(2) * atan(sqrt(2) * x + 1)" },
        { "1/(x^6+1)", // cyclotomic factors, table angles
          "1/3 * atan(x) - 1/12 * sqrt(3) * ln(abs(x^2 - sqrt(3) * x + 1)) + 1/6 * atan(2 * x - sqrt(3)) + 1/12 * sqrt(3) * ln(abs(x^2 + sqrt(3) * x + 1)) + 1/6 * atan(2 * x + sqrt(3))" },
        { "1/(x^5-1)", // cyclotomic, symbolic cos(2*pi/5)
          "1/5 * ln(abs(x - 1)) + 1/5 * cos(2*pi/5) * ln(abs(x^2 - 2 * cos(2*pi/5) * x + 1)) - 2/5 * sin(2*pi/5) * atan(csc(2*pi/5) * x - cot(2*pi/5)) - 1/5 * cos(pi/5) * ln(abs(x^2 + 2 * cos(pi/5) * x + 1)) - 2/5 * sin(pi/5) * atan(csc(pi/5) * x + cot(pi/5))" },
        { "1/(x^6-8)", // Q(x^2) = 4·Φ_3(x^2/2)
          "1/48 * sqrt(2) * ln(abs((x - sqrt(2)) / (x + sqrt(2)))) + 1/96 * sqrt(2) * ln(abs(x^2 - sqrt(2) * x + 2)) - 1/48 * sqrt(6) * atan(1/3 * sqrt(6) * x - 1/3 * sqrt(3)) - 1/96 * sqrt(2) * ln(abs(x^2 + sqrt(2) * x + 2)) - 1/48 * sqrt(6) * atan(1/3 * sqrt(6) * x + 1/3 * sqrt(3))" },
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        Expr* f = parse_and_simplify(cases[i].f);
        Expr* r = integrate_str(cases[i].f);
        assert(r != NULL && f && f->type == EXPR_RATIONAL_FN);
        assert(numeric_derivative_is(r, f->ratfn.num, f->ratfn.den));
        expect_str(expr_to_string(r), cases[i].F);
        free_expr(r); free_expr(f);
    }
    printf("  test_reg_integrate_radicals PASSED (%zu cases)\n", sizeof cases / sizeof cases[0]);
}

// definite integrals: exact values (folded constants, atan jump corrections, a pole of an
// atan argument at a bound), divergence on a pole in [a, b], and the RootSum fallback
// "inf" / "-inf" → ±1, else 0 with *r set to the rational
static int bound_str(Rational* r, const char* text) {
    if (strcmp(text, "inf") == 0 || strcmp(text, "-inf") == 0) return text[0] == '-' ? -1 : 1;
    Expr* e = parse_and_simplify(text);
    poly_coeff(r, e->poly, 0);
    free_expr(e);
    return 0;
}

static DefiniteResult definite_str(const char* f, const char* a, const char* b) {
    Expr* e = parse_and_simplify(f);
    Rational ra, rb;
    rat_init(&ra); rat_init(&rb);
    Bounds ab = { { &ra, bound_str(&ra, a), false }, { &rb, bound_str(&rb, b), false } };
    DefiniteResult r = integrate_definite(e, &ab);
    rat_clear(&ra); rat_clear(&rb);
    free_expr(e);
    return r;
}

static void test_reg_integrate_definite(void) {
    const char* cases[][4] = {
        { "1/(x+1)", "0", "1", "ln(2)" },
        { "1/(x^2+1)", "1", "0", "-1/4 * pi" },
        { "1/((x+1)(x+2))", "0", "1", "ln(4/3)" },
        { "1/(x^2+x+1)", "0", "1", "1/9 * sqrt(3) * pi" },
        { "1/(x^4+x^2+1)", "-1", "1", "1/6 * sqrt(3) * pi + 1/2 * ln(3)" },
        { "1/(x^2+1)^2", "0", "1", "1/8 * pi + 1/4" },
        { "(x^2+1)/(x^4+3x^2+1)", "-1", "1", "1/5 * sqrt(5) * pi" },     // atan(N/(sqrt(5)·x)) jumps at 0
        { "(x^2+1)/(x^4+4x^2+1)", "0", "1", "1/12 * sqrt(6) * pi" },     // that pole at a bound
        { "1/(x^2-2)", "-1", "1", "-sqrt(2) * ln(1 + sqrt(2))" },             // ln|1-√2| - ln|1+√2| = -2·ln(1+√2)
        { "1/(x^4+1)", "0", "1", "1/4 * sqrt(2) * ln(1 + sqrt(2)) + 1/8 * sqrt(2) * pi" }, // atan(1±√2) pair → π/2
        { "1/(x^4+1)", "-1", "0", "1/4 * sqrt(2) * ln(1 + sqrt(2)) + 1/8 * sqrt(2) * pi" }, // pair with u < 0: -π/2
        { "1/(x^6+1)", "0", "1", "1/6 * sqrt(3) * ln(2 + sqrt(3)) + 1/6 * pi" },           // 7+4√3 = (2+√3)²
        { "(x+1)/(x^4+1)", "0", "1", "1/4 * sqrt(2) * ln(1 + sqrt(2)) + 1/8 * sqrt(2) * pi + 1/8 * pi" },
        { "1/(x^2-8)", "0", "2", "-1/4 * sqrt(2) * ln(1 + sqrt(2))" },        // |2-2√2| = 2·√2·(√2-1)
        { "1/(x^4+1)", "-2", "-1", "-1/4 * sqrt(2) * ln(1 + 3 * sqrt(2)) + 1/8 * sqrt(2) * ln(17) - 1/4 * sqrt(2) * atan(2/3 * sqrt(2)) + 1/8 * sqrt(2) * pi" }, // ln(-1+3√2) = ln 17 - ln(1+3√2)
        { "1/(x^4+1)", "-3", "-1/2", "-1/4 * sqrt(2) * ln(5 + 19 * sqrt(2)) + 1/8 * sqrt(2) * ln(697) - 1/4 * sqrt(2) * atan(25/12 * sqrt(2)) + 1/4 * sqrt(2) * pi" }, // ln(697²)/16
        { "1/(x^2-3)", "2", "3", "1/3 * sqrt(3) * ln(1 + sqrt(3)) - 1/6 * sqrt(3) * ln(2)" },   // ln 4 = 2 ln 2
        { "x^2", "0", "3", "9" },
        { "x^100", "0", "1", "1/101" },                                  // the quadrature check unshifted: (1+u)^100 cancels
        { "x^2000+1", "-1", "1", "4004/2001" },                          // above the shift's degree limit
        { "1/(x^2+1)", "0", "1e40", "atan(10000000000000000000000000000000000000000)" }, // geometric pieces from 0
        { "1/(x^2+1e-300)", "0", "1", "1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000"
          " * atan(1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000)" }, // a peak of width 1e-150
        { "x", "2", "2", "0" },
        { "1/(x^4+1)", "-inf", "inf", "1/2 * sqrt(2) * pi" },          // infinite bounds
        { "1/(x^4+1)", "0", "inf", "1/4 * sqrt(2) * pi" },
        { "x/(x^3+1)", "0", "inf", "2/9 * sqrt(3) * pi" },               // ln terms: lc ratio 1
        { "1/(x^6+2)", "-inf", "inf", "1/3 * 2^(1/6) * pi" },
        { "1/(x^2+2x+5)", "-inf", "1", "3/8 * pi" },
        { "1/(x^2+1)", "inf", "0", "-1/2 * pi" },
        { "1/((x-1)(x-2))", "3", "inf", "ln(2)" },                       // ln|x-2| - ln|x-1| → 0
        { "1/(4x^2-1)", "1", "inf", "1/4 * ln(3)" },                     // lc ratio ln(2x-1)/(2x+1)
        { "1/(x^2+1)^2", "0", "inf", "1/4 * pi" },                       // rational term → 0
        { "x/(x^4+1)", "-inf", "0", "-1/4 * pi" },                       // atan(x^2) → +π/2 at -∞
        { "(x^2+1)/(x^4+3x^2+1)", "-inf", "inf", "2/5 * sqrt(5) * pi" }, // atan jump over R
        { "1/(x^2+1)", "inf", "inf", "0" },
        { "1/((x-1000)^2+1)", "-inf", "inf", "pi" },                    // peak far from 0: cut there
        { "1/((x-50)^2+1/10000)", "0", "100", "200 * atan(5000)" },     // narrow peak, no cancellation
        { "-8/(9x^2+12x+9)", "-2/3", "inf", "-4/15 * sqrt(5) * pi" },  // critical point at a bound
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        DefiniteResult r = definite_str(cases[i][0], cases[i][1], cases[i][2]);
        assert(!r.error && r.exact);
        expect_str(expr_to_string(r.exact), cases[i][3]);
        definite_free(&r);
    }
    DefiniteResult d = definite_str("1/x", "-1", "1");               // pole inside
    assert(d.error && !d.exact);
    d = definite_str("1/(x-1)^2", "1", "2");                         // pole at a bound
    assert(d.error && !d.exact);
    d = definite_str("1/(x^5+x+3)", "0", "1");                       // RootSum: number only
    assert(!d.error && !d.exact && d.note && fabs(d.approx - 0.2777409846) < 1e-9);
    d = definite_str("x/(x^2+1)", "0", "inf");                       // decays only like 1/x
    assert(d.error && strstr(d.error, "infinity"));
    d = definite_str("1/(x^2-1)", "2", "-inf");                      // pole on the way to -∞
    assert(d.error && strstr(d.error, "pole"));
    d = definite_str("x^2", "inf", "inf");                           // still diverges, not 0
    assert(d.error);
    d = definite_str("x^2/(x^4+x^2+3)", "-inf", "inf");              // an even quartic: real form, exact
    assert(!d.error && d.exact && fabs(d.approx - 1.486903682) < 1e-8);
    definite_free(&d);
    d = definite_str("x^2", "0", "1e200");                            // 10^600/3: exact, beyond doubles
    assert(!d.error && d.exact && d.note && strstr(d.note, "double"));
    char* big = expr_to_string(d.exact);
    assert(strlen(big) == 603 && strncmp(big, "1000", 4) == 0 && strcmp(big + 601, "/3") == 0);
    free(big);
    definite_free(&d);
    printf("  test_reg_integrate_definite PASSED (%zu exact, 8 special)\n", sizeof cases / sizeof cases[0]);
}

// expr_lead: the leading coefficient and degree of the expression shapes that appear in
// antiderivatives (sums with the higher degree on either side, surd products, quotients,
// x-free powers), and NULL when the leading terms cancel
static Expr* sqrt_of(long m) { return create_sqrt(create_const(m)); }

static void check_lead(Expr* e, const char* coef, int deg) {
    int d;
    Expr* c = expr_lead(e, &d);
    if (!coef) assert(!c);
    else { assert(c && d == deg); expect_str(expr_to_string(c), coef); free_expr(c); }
    free_expr(e);
}

static void test_reg_expr_lead(void) {
    Expr* x = create_var("x");
    check_lead(create_sub(create_const(1), create_mul(sqrt_of(2), expr_copy(x))), "-sqrt(2)", 1);
    check_lead(create_add(create_pow(expr_copy(x), create_const(2)), create_mul(sqrt_of(3), expr_copy(x))), "1", 2);
    check_lead(create_div(create_sub(create_mul(create_const(2), expr_copy(x)), create_const(1)), sqrt_of(3)),
               "2/3 * sqrt(3)", 1);
    check_lead(create_div(create_const(5), create_add(expr_copy(x), create_const(1))), "5", -1);
    check_lead(create_mul(create_pow(create_const(2), create_const_str("0.5")), expr_copy(x)), "2^(1/2)", 1);
    check_lead(create_neg(create_pow(create_sub(create_const(3), expr_copy(x)), create_const(3))), "1", 3);
    check_lead(create_sub(create_mul(sqrt_of(2), expr_copy(x)), create_mul(sqrt_of(2), expr_copy(x))), NULL, 0);
    free_expr(x);
    printf("  test_reg_expr_lead PASSED (7 cases)\n");
}

// Q(sqrt(m)) arithmetic: parse, the four operations, exact signs at near-ties, printing
static void qs_of(QSurd* a, long p, long q, long m) {
    Expr* e = create_add(create_const(p), create_mul(create_const(q), sqrt_of(m)));
    assert(qs_parse(e, a));
    free_expr(e);
}

static char* expr_to_string_free(Expr* e) {
    char* s = expr_to_string(e);
    free_expr(e);
    return s;
}

// the two canonical forms print the same; frees both
static void expect_same_form(Expr* got, Expr* want) {
    char* w = expr_to_string_free(want);
    expect_str(expr_to_string_free(got), w);
    free(w);
}

static void expect_qs(const QSurd* a, const char* s) {
    Expr* e = qs_expr(a);
    expect_str(expr_to_string(e), s);
    free_expr(e);
}

// square roots in antiderivative constants merge (sqrt(2)·sqrt(3) = sqrt(6)); beside a radical
// that is not a square root they stay apart (2^(1/12)·sqrt(3)); trig values stay symbolic
static void test_reg_radical_products(void) {
    const char* cases[][2] = {
        { "1/(x^6+8)", "1/24 * sqrt(2) * atan(x / sqrt(2)) - 1/96 * sqrt(6) * ln(abs(x^2 - sqrt(6) * x + 2)) + 1/48 * sqrt(2) * atan(sqrt(2) * x - sqrt(3)) + 1/96 * sqrt(6) * ln(abs(x^2 + sqrt(6) * x + 2)) + 1/48 * sqrt(2) * atan(sqrt(2) * x + sqrt(3))" },
        { "1/(x^6+216)", "1/648 * sqrt(6) * atan(x / sqrt(6)) - 1/864 * sqrt(2) * ln(abs(x^2 - 3 * sqrt(2) * x + 6)) + 1/1296 * sqrt(6) * atan(1/3 * sqrt(6) * x - sqrt(3)) + 1/864 * sqrt(2) * ln(abs(x^2 + 3 * sqrt(2) * x + 6)) + 1/1296 * sqrt(6) * atan(1/3 * sqrt(6) * x + sqrt(3))" },                     // sqrt(6)·sqrt(3) = 3·sqrt(2)
        { "1/(x^12-2)", "1/24 * 2^(1/12) * ln(abs(x - 2^(1/12))) + 1/48 * 2^(1/12) * sqrt(3) * ln(abs(x^2 - 2^(1/12) * sqrt(3) * x + 2^(1/6))) - 1/24 * 2^(1/12) * atan(2^(11/12) * x - sqrt(3)) + 1/48 * 2^(1/12) * ln(abs(x^2 - 2^(1/12) * x + 2^(1/6))) - 1/24 * 2^(1/12) * sqrt(3) * atan(1/3 * 2^(11/12) * sqrt(3) * x - 1/3 * sqrt(3)) - 1/12 * 2^(1/12) * atan(1/2 * 2^(11/12) * x) - 1/48 * 2^(1/12) * ln(abs(x^2 + 2^(1/12) * x + 2^(1/6))) - 1/24 * 2^(1/12) * sqrt(3) * atan(1/3 * 2^(11/12) * sqrt(3) * x + 1/3 * sqrt(3)) - 1/48 * 2^(1/12) * sqrt(3) * ln(abs(x^2 + 2^(1/12) * sqrt(3) * x + 2^(1/6))) - 1/24 * 2^(1/12) * atan(2^(11/12) * x + sqrt(3)) - 1/24 * 2^(1/12) * ln(abs(x + 2^(1/12)))" },
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        Expr* f = parse_and_simplify(cases[i][0]);
        Expr* F = integrate(f, "x");
        expect_str(expr_to_string(F), cases[i][1]);
        free_expr(f); free_expr(F);
    }
    Expr* f = parse_and_simplify("1/(x^5+1)");
    Expr* F = integrate(f, "x");
    char* str = expr_to_string(F);
    assert(strstr(str, "cos(pi/5)") && !strstr(str, "sqrt(5)"));    // kept as cos(pi/5)
    free(str); free_expr(f); free_expr(F);
    printf("  test_reg_radical_products PASSED\n");
}

static void test_reg_qsurd(void) {
    QSurd a, b, r;
    qs_init(&a); qs_init(&b); qs_init(&r);
    qs_of(&a, 2, 1, 2); qs_of(&b, 2, -1, 2);
    assert(qs_div(&r, &a, &b)); expect_qs(&r, "3 + 2 * sqrt(2)");     // (2+√2)/(2-√2)
    assert(qs_mul(&r, &a, &b)); expect_qs(&r, "2");                   // norm
    assert(qs_sub(&r, &a, &b)); expect_qs(&r, "2 * sqrt(2)");
    qs_of(&a, 1, -1, 2); assert(qs_sign(&a) < 0);                     // 1 - √2
    qs_of(&a, 7, -4, 3); assert(qs_sign(&a) > 0);                     // 49 > 48
    qs_of(&a, -7, 4, 3); assert(qs_sign(&a) < 0);
    qs_of(&b, 1, 1, 3);
    qs_of(&a, 1, 1, 2); assert(!qs_mul(&r, &a, &b));                  // different fields
    Expr* e = create_div(create_mul(create_const(3), sqrt_of(5)), create_const(4));
    assert(qs_parse(e, &a)); expect_qs(&a, "3/4 * sqrt(5)");
    free_expr(e);
    e = create_mul(sqrt_of(2), sqrt_of(3));                           // two radicals: not one field
    assert(!qs_parse(e, &a));
    free_expr(e);
    qs_of(&a, 3, 2, 2); assert(qs_sqrt(&r, &a)); expect_qs(&r, "1 + sqrt(2)");   // (1+√2)²
    qs_of(&a, 7, -4, 3); assert(qs_sqrt(&r, &a)); expect_qs(&r, "2 - sqrt(3)");  // positive root
    qs_of(&a, 2, 1, 2); assert(!qs_sqrt(&r, &a));
    const long atans[][3] = { { -1, 1, 2 }, { 1, 1, 2 }, { 2, -1, 3 }, { 2, 1, 3 }, { -2, -1, 3 } };
    const char* turns[] = { "1/8 * pi", "3/8 * pi", "1/12 * pi", "5/12 * pi", "-5/12 * pi" };
    Rational zero = rat_zero_val();
    for (int i = 0; i < 5; i++) {                                     // tan of π/8, 3π/8, π/12, 5π/12
        Expr* t = create_atan(create_add(create_const(atans[i][0]), create_mul(create_const(atans[i][1]), sqrt_of(atans[i][2]))));
        Expr* v = expr_at(t, &zero);
        expect_str(expr_to_string(v), turns[i]);
        free_expr(t); free_expr(v);
    }
    rat_clear(&zero);
    qs_of(&a, 9, -4, 2); assert(qs_sqrt(&r, &a)); expect_qs(&r, "-1 + 2 * sqrt(2)"); // not 1 - 2√2
    qs_clear(&a); qs_clear(&b); qs_clear(&r);
    Expr* sums[][2] = {
        { create_atan(create_const(-2)), create_atan(create_div(create_const(-1), create_const(2))) }, // 1 - uv = 0, u < 0
        { create_atan(create_const(2)), create_atan(create_const(3)) },            // 1 - uv < 0: + π
        { create_mul(sqrt_of(2), create_pi()), create_mul(sqrt_of(2), create_ln(create_const(3))) },
    };
    const char* folded[] = { "-1/2 * pi", "3/4 * pi", "sqrt(2) * ln(3) + sqrt(2) * pi" };
    for (int i = 0; i < 3; i++) expect_str(expr_to_string_free(const_fold_sum(sums[i], 2)), folded[i]);
    Expr* lone[][1] = {
        { create_ln(create_add(create_const(3), create_mul(create_const(2), sqrt_of(2)))) },   // (1+√2)²
        { create_ln(create_add(create_const(-1), create_mul(create_const(3), sqrt_of(2)))) },  // conjugate
    };
    const char* canon[] = { "2 * ln(1 + sqrt(2))", "-ln(1 + 3 * sqrt(2)) + ln(17)" };
    for (int i = 0; i < 2; i++) expect_str(expr_to_string_free(const_fold_sum(lone[i], 1)), canon[i]);
    Expr* ratio[] = {                                                 // c_j/c_i = -1/2: merged as j, i
        create_mul(create_div(sqrt_of(2), create_const(2)), create_ln(create_add(create_const(1), sqrt_of(2)))),
        create_mul(create_div(sqrt_of(2), create_const(-4)), create_ln(create_add(create_const(1), create_mul(create_const(3), sqrt_of(2))))),
    };
    expect_str(expr_to_string_free(const_fold_sum(ratio, 2)), "-1/4 * sqrt(2) * ln(17) + 1/4 * sqrt(2) * ln(9 + 7 * sqrt(2))");
    Expr* roots[][3] = {                                              // square roots multiply into one
        { create_mul(sqrt_of(2), sqrt_of(6)), create_const(0), create_const(0) },
        { create_mul(sqrt_of(3), sqrt_of(3)), create_const(0), create_const(0) },
        { create_mul(create_mul(sqrt_of(2), sqrt_of(3)), sqrt_of(5)), create_const(0), create_const(0) },
    };
    const char* merged[] = { "2 * sqrt(3)", "3", "sqrt(30)" };
    for (int i = 0; i < 3; i++) expect_str(expr_to_string_free(const_fold_sum(roots[i], 3)), merged[i]);
    Expr* rest[] = { create_mul(sqrt_of(2), create_pi()), sqrt_of(3) };   // π multiples last
    expect_str(expr_to_string_free(const_fold_sum(rest, 2)), "sqrt(3) + sqrt(2) * pi");
    e = create_ln(create_add(create_const(1), create_mul(create_const(-1), sqrt_of(2))));
    expect_str(expr_to_string(e), "ln(abs(1 - sqrt(2)))");            // negative: keeps abs
    free_expr(e);
    printf("  test_reg_qsurd PASSED\n");
}

// lrt_log_part on its own, including reducible square-free d where R(t) has repeated
// roots (x^3 - x with a = 1: coefficients -1, 1/2, 1/2 force S_2 = a - t·d')
static void test_lrt_direct(void) {
    const char* cases[][2] = {
        { "1", "x^3 - x" }, { "x + 2", "x^3 - x" }, { "1", "(x-1)(x-2)(x-3)" },
        { "5x^2 - 1", "x^3 - x" }, { "1", "x^4 - 5x^2 + 4" }, { "x^2", "(x^2+1)(x^2+4)" },
        { "x^3 + 1", "(x^3-2)(x^2+1)" }, { "1", "x^5 + x + 3" }, { "x^2 + x", "x^4 + 3" },
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        Expr *a = parse_and_simplify(cases[i][0]), *d = parse_and_simplify(cases[i][1]);
        assert(a && d && a->type == EXPR_POLY && d->type == EXPR_POLY);
        Expr* F = lrt_log_part(a->poly, d->poly);
        if (!F || !derivative_is(F, a->poly, d->poly)) {
            char* Fs = F ? expr_to_string(F) : NULL;
            fprintf(stderr, "    LRT failed for %s / (%s): %s\n", cases[i][0], cases[i][1], Fs ? Fs : "NULL");
            free(Fs);
            assert(0);
        }
        free_expr(F); free_expr(a); free_expr(d);
    }
    printf("  test_lrt_direct PASSED (%zu cases)\n", sizeof cases / sizeof cases[0]);
}

// parameters: rational functions in x and letters, reduced by the multivariate gcd, printed re-parseably
static void test_reg_params(void) {
    const char* simplified[][2] = {
        { "a*x^2/(x+b)", "a*x^2 / (x + b)" },
        { "(x^2-a^2)/(x-a)", "x + a" },
        { "a*x/a", "x" },                                           // no parameter left: the usual form
        { "x/(b-a*x)", "-x / (a*x - b)" },                          // the denominator's leading coefficient positive
        { "(x+a)^3", "x^3 + 3*a*x^2 + 3*a^2*x + a^3" },
        { "(a^2*x^2 - b^2)/(a*x - b)", "a*x + b" },
        { "(a^2 - b^2)/(a + b)*x", "(a - b)*x" },
        { "(x*a + x*b + a + b)/(x + 1)", "a + b" },
        { "x/2/a - b/3", "(1/2*x - 1/3*a*b) / a" },
    };
    for (size_t i = 0; i < sizeof simplified / sizeof simplified[0]; i++) {
        expect_str(simplify_str(simplified[i][0]), simplified[i][1]);
        expect_str(simplify_str(simplified[i][1]), simplified[i][1]);   // the printed form reads back to itself
    }
    Expr* e = parse_input("(a*x+b)/(c*x+d)"), *d = differentiate_params(e, NULL);
    expect_str(expr_to_string(d), "(a*d - b*c) / (c^2*x^2 + 2*c*d*x + d^2)");
    free_expr(e); free_expr(d);
    // d/dx of n/D^3 has the denominator D^4 (only gcd(d, d') is computed; the full gcd used to take minutes)
    Expr *big = parse_input("(a*x^3+b*x^2+c*x+d)/(x^2+a*x+b)^3"), *dbig = differentiate_params(big, NULL);
    Expr *den = parse_input("(x^2+a*x+b)^4"), *want = simplify_params(den, NULL);
    assert(dbig && dbig->type == EXPR_PFRAC && mv_eq(&dbig->pfrac->den, &want->pfrac->num));
    free_expr(big); free_expr(dbig); free_expr(den); free_expr(want);
    const char* refused[] = { "x^a", "sin(a*x)", "a/(b-b)" };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* r = parse_input(refused[i]);
        const char* why = NULL;
        assert(r && !simplify_params(r, &why) && why);
        free_expr(r);
    }
    Expr* f = parse_input("a*x");
    assert(!integrate(f, "x") && strstr(integrate_error(), "parameters"));
    free_expr(f);
    printf("  test_reg_params PASSED (%zu simplified, %zu refused)\n", sizeof simplified / sizeof simplified[0],
           sizeof refused / sizeof refused[0]);
}

// a random expression in x, a and b (or with a, b replaced by values when values is not NULL; the same shape for
// the same generator state)
static Expr* random_param_tree(int depth, const long* values) {
    long pick = rnd(0, depth > 0 ? 7 : 3);
    if (pick == 0) return create_var("x");
    if (pick == 1 || pick == 2) {
        const char* name = pick == 1 ? "a" : "b";
        return values ? create_const(values[pick - 1]) : create_var(name);
    }
    if (pick == 3) return create_const(rnd(-3, 3));
    if (pick == 7) return create_pow(random_param_tree(depth - 1, values), create_const(rnd(-2, 3)));
    static const BinOp OPS[] = { OP_ADD, OP_SUB, OP_MUL, OP_DIV };
    BinOp op = OPS[pick - 4 < 4 ? pick - 4 : 0];
    Expr* l = random_param_tree(depth - 1, values);
    return create_binop_expr(op, l, random_param_tree(depth - 1, values));
}

// e (a polynomial, rational function or EXPR_PFRAC) at a = values[0], b = values[1], as num/den in Q[x]; false
// when the denominator vanishes there
static bool specialized_fraction(const Expr* e, const long* values, Polynomial** num, Polynomial** den) {
    if (e->type == EXPR_POLY) {
        Rational one = rat_one_val();
        *num = poly_copy(e->poly); *den = poly_constant(&one);
        rat_clear(&one);
        return true;
    }
    if (e->type == EXPR_RATIONAL_FN) { *num = poly_copy(e->ratfn.num); *den = poly_copy(e->ratfn.den); return true; }
    Rational v[MP_VARS];
    for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
    mpq_set_si(v[0].val, values[0], 1); mpq_set_si(v[1].val, values[1], 1);
    *num = mv_specialize(&e->pfrac->num, v);
    *den = mv_specialize(&e->pfrac->den, v);
    for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
    if (!poly_is_zero(*den)) return true;
    free_polynomial(*num); free_polynomial(*den);
    return false;
}

// p/q = r/s exactly
static bool same_fraction(Polynomial* p, Polynomial* q, Polynomial* r, Polynomial* s) {
    Polynomial *ps = poly_multiply(p, s), *rq = poly_multiply(r, q), *diff = poly_subtract(ps, rq);
    bool same = poly_is_zero(diff);
    free_polynomial(ps); free_polynomial(rq); free_polynomial(diff);
    free_polynomial(p); free_polynomial(q); free_polynomial(r); free_polynomial(s);
    return same;
}

// the parametric result specialized equals the univariate result on the specialized input (simplify, d/dx)
static int param_trial(bool derivative) {
    long values[2] = { rnd(-4, 4), rnd(-4, 4) };
    int depth = rnd(3, 4);
    unsigned long long saved = rng_state;
    Expr* general = random_param_tree(depth, NULL);
    rng_state = saved;                                          // the same shape again, with numbers
    Expr* special = random_param_tree(depth, values);
    Expr* g = derivative ? differentiate_params(general, NULL) : simplify_params(general, NULL);
    Expr* h = derivative ? differentiate(special, "x") : simplify(special);
    int checked = 0;
    Polynomial *p, *q, *r, *t;
    if (g && h && specialized_fraction(g, values, &p, &q)) {
        if (!specialized_fraction(h, values, &r, &t)) { free_polynomial(p); free_polynomial(q); }
        else {
            if (!same_fraction(p, q, r, t)) {
                char *gs = expr_to_string(general), *ss = expr_to_string(special);
                fprintf(stderr, "    param mismatch (%s): %s at a=%ld b=%ld vs %s\n", derivative ? "d/dx" : "simplify", gs, values[0], values[1], ss);
                assert(0);
            }
            checked = 1;
        }
    }
    free_expr(general); free_expr(special); free_expr(g); free_expr(h);
    return checked;
}

static void test_prop_params(void) {
    unsigned long long outer = rng_state;                       // the later tests keep their own random inputs
    rng_state ^= 0x9e3779b97f4a7c15ULL;
    int checked = 0;
    for (int i = 0; i < 4 * TRIALS; i++) checked += param_trial(i % 2 == 1);
    rng_state = outer;
    assert(checked >= TRIALS);
    printf("  test_prop_params PASSED (%d of %d trials compared with the univariate engine)\n", checked, 4 * TRIALS);
}

// a random polynomial in x, a and b with small integer coefficients
static MPoly random_mpoly(void) {
    MPoly p = mv_zero();
    for (int k = (int)rnd(1, 4); k > 0; k--) {
        MPoly t = mv_const_si(rnd(-4, 4)), x = mv_times_power(&t, 'x', (int)rnd(0, 2)), xa = mv_times_power(&x, 'a', (int)rnd(0, 3));
        MPoly xab = mv_times_power(&xa, 'b', (int)rnd(0, 2)), sum = mv_add(&p, &xab, 1);
        mv_free(&t); mv_free(&x); mv_free(&xa); mv_free(&xab); mv_free(&p);
        p = sum;
    }
    return p;
}

// the multivariate gcd (heuristic, shortcuts, PRS): for a = g·u and b = g·v, g divides gcd(a, b), which divides both
static void test_prop_mpoly_gcd(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x3c6ef372fe94f82bULL;
    int nontrivial = 0;
    for (int i = 0; i < TRIALS; i++) {
        MPoly g = random_mpoly(), u = random_mpoly(), v = random_mpoly(), a = mv_mul(&g, &u), b = mv_mul(&g, &v), q = mv_zero();
        if (mv_is_zero(&a) || mv_is_zero(&b)) { mv_free(&g); mv_free(&u); mv_free(&v); mv_free(&a); mv_free(&b); continue; }
        MPoly h = mv_gcd(&a, &b);
        assert(mv_divexact(&h, &g, &q)); mv_free(&q);
        assert(mv_divexact(&a, &h, &q)); mv_free(&q);
        assert(mv_divexact(&b, &h, &q)); mv_free(&q);
        nontrivial += !mv_is_const(&h);
        mv_free(&g); mv_free(&u); mv_free(&v); mv_free(&a); mv_free(&b); mv_free(&h);
    }
    rng_state = outer;
    printf("  test_prop_mpoly_gcd PASSED (%d nontrivial gcds of %d)\n", nontrivial, TRIALS);
}

// --- Gröbner bases ---

// the basis of a text in an order, as text; NULL when refused
static char* basis_str(const char* text, MonoOrder order) {
    GRing r;
    GPoly* polys = NULL;
    int n = 0;
    const char* why = NULL;
    assert(gb_parse(text, order, &r, &polys, &n, &why));
    GBasis g;
    char* s = groebner_basis(&r, polys, n, &g) ? gb_basis_to_string(&r, &g) : NULL;
    if (s) free_basis(&g);
    for (int k = 0; k < n; k++) gp_free(&polys[k]);
    free(polys);
    return s;
}

// the orders tell x·z from y² (x > y > z): lex and grlex put x·z first, grevlex y²; known bases; the unit ideal
static void test_reg_groebner(void) {
    GRing r = { 3, { 'x', 'y', 'z' }, ORDER_LEX };
    int xz[GB_MAX_VARS] = { 1, 0, 1 }, y2[GB_MAX_VARS] = { 0, 2, 0 };
    assert(gp_mono_cmp(&r, xz, y2) > 0);
    r.order = ORDER_GRLEX;
    assert(gp_mono_cmp(&r, xz, y2) > 0);
    r.order = ORDER_GREVLEX;
    assert(gp_mono_cmp(&r, xz, y2) < 0);
    expect_str(basis_str("x^3 - 2*x*y, x^2*y - 2*y^2 + x", ORDER_GRLEX), "[x^2, x*y, 2*y^2 - x]");   // Cox, Little, O'Shea
    expect_str(basis_str("x+y+z, x*y+y*z+z*x, x*y*z-1", ORDER_LEX), "[x + y + z, y^2 + y*z + z^2, z^3 - 1]");   // cyclic-3
    expect_str(basis_str("x^2-1, x^3-1", ORDER_LEX), "[x - 1]");                 // one variable: the gcd
    expect_str(basis_str("x*y - 1, x, y", ORDER_GREVLEX), "[1]");                // the unit ideal
    expect_str(basis_str("[2*x + 4*y - 2, x - y + 1/2]", ORDER_LEX), "[x, 2*y - 1]");   // linear: x = 0, y = 1/2 (RREF), denominators cleared
    printf("  test_reg_groebner PASSED (5 bases)\n");
}

// polynomial systems: rational points without shape position, x + y not separating x² = y² = 2, a triple point,
// infinitely many solutions, none, cyclic-3's six complex points, a quartic's component with decimals
static void test_reg_polysys(void) {
    const char* why = NULL;
    expect_str(solve_polynomial_system("x^2 + y^2 - 1, x - y", &why), "x = -1/2*sqrt(2), y = -1/2*sqrt(2)\nx = 1/2*sqrt(2), y = 1/2*sqrt(2)");
    expect_str(solve_polynomial_system("x^2-1, y^2-1", &why), "x = -1, y = -1\nx = 1, y = -1\nx = -1, y = 1\nx = 1, y = 1");
    char* two = solve_polynomial_system("x^2-2, y^2-2", &why);              // four points in Q(√2)
    assert(two && strstr(two, "x = sqrt(2), y = -sqrt(2)") && strstr(two, "x = -sqrt(2), y = -sqrt(2)"));
    free(two);
    expect_str(solve_polynomial_system("x^2, x*y, y^2", &why), "x = 0, y = 0");   // multiplicity 3, one point
    assert(!solve_polynomial_system("x*y", &why) && strstr(why, "infinitely many"));
    expect_str(solve_polynomial_system("x*y - 1, x", &why), "no solutions");
    char* cyclic = solve_polynomial_system("x+y+z, x*y+y*z+z*x, x*y*z-1", &why);
    int lines = 1;
    for (const char* c = cyclic; *c; c++) lines += *c == '\n';
    assert(cyclic && lines == 6 && strstr(cyclic, "x = 1, y = -1/2 + 1/2*sqrt(3)*i, z = -1/2 - 1/2*sqrt(3)*i"));
    free(cyclic);
    expect_str(solve_polynomial_system("x^2+y^2-1, x^2-y", &why),
               "y = x^2, where x^4 + x^2 - 1 = 0\n  x ~ -0.7861513777, y ~ 0.6180339887\n  x ~ 0.7861513777, y ~ 0.6180339887\n  (2 non-real solutions)");
    printf("  test_reg_polysys PASSED (8 systems)\n");
}

// systems with known rational points: Π (x − a_k) and y − L(x), L interpolating b_k at the distinct a_k; every
// point is found, and nothing else
static void test_prop_polysys(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x6a09e667f3bcc909ULL;
    int found = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        int m = (int)rnd(1, 4);
        long a[4], b[4];
        for (int k = 0; k < m; k++) {
            bool fresh;
            do { a[k] = rnd(-5, 5); fresh = true; for (int j = 0; j < k; j++) fresh = fresh && a[j] != a[k]; } while (!fresh);
            b[k] = rnd(-5, 5);
        }
        StrBuf sb = sb_new();                           // Π (x − a_k), then y − Σ b_k·Π_{j≠k} (x − a_j)/(a_k − a_j)
        for (int k = 0; k < m; k++) sb_appendf(&sb, "%s(x - (%ld))", k ? "*" : "", a[k]);
        sb_append(&sb, ", y");
        for (int k = 0; k < m; k++) {
            long den = 1;
            for (int j = 0; j < m; j++) if (j != k) den *= a[k] - a[j];
            sb_appendf(&sb, " - (%ld)/(%ld)", b[k], den);
            for (int j = 0; j < m; j++) if (j != k) sb_appendf(&sb, "*(x - (%ld))", a[j]);
        }
        char* text = sb_finish(&sb);
        const char* why = NULL;
        char* out = solve_polynomial_system(text, &why);
        assert(out);
        int lines = 1;
        for (const char* c = out; *c; c++) lines += *c == '\n';
        assert(lines == m);
        for (int k = 0; k < m; k++) {
            char point[64];
            snprintf(point, sizeof point, "x = %ld, y = %ld", a[k], b[k]);
            assert(strstr(out, point));
            found++;
        }
        free(out); free(text);
    }
    rng_state = outer;
    printf("  test_prop_polysys PASSED (%d points found)\n", found);
}

// the limit text of f at a point ("0", "inf", "1/2", "pi"), side 0 for both; NULL when refused
static char* limit_str(const char* f, const char* point, int side, const char** why) {
    LimitPoint p;
    Endpoint end;
    rat_init(&p.a);
    end.x = &p.a;
    assert(parse_endpoint(&p.a, &end, point));
    p.pi = end.pi; p.inf = end.inf;
    Expr* e = parse_input(f);
    char* out = limit_text(e, &p, side, why);
    free_expr(e); rat_clear(&p.a);
    return out;
}

static char* series_str(const char* f, const char* point, int order) {
    LimitPoint p;
    Endpoint end;
    rat_init(&p.a);
    end.x = &p.a;
    assert(parse_endpoint(&p.a, &end, point));
    p.pi = end.pi; p.inf = end.inf;
    Expr* e = parse_input(f);
    const char* why = NULL;
    char* out = series_text(e, &p, order, &why);
    free_expr(e); rat_clear(&p.a);
    return out;
}

// limits that tell designs apart: depth (a retry), an identically zero part, the sides at 0, constants, infinity
// through 1/x, and the refusals (essential singularities, log terms) left to Gruntz's algorithm
static void test_reg_limits(void) {
    const char* why = NULL;
    expect_str(limit_str("(sin(x)-x)/x^3", "0", 0, &why), "-1/6");
    expect_str(limit_str("(tan(x)-sin(x))/x^3", "0", 0, &why), "1/2");
    expect_str(limit_str("(sin(x)-x+x^3/6)/x^5", "0", 0, &why), "1/120");
    expect_str(limit_str("(sin(x)^2+cos(x)^2-1)/x^4", "0", 0, &why), "0");
    expect_str(limit_str("1/x", "0", 0, &why), "no limit: -inf from the left, inf from the right");
    expect_str(limit_str("1/x^2", "0", 0, &why), "inf");
    expect_str(limit_str("1/x", "0", -1, &why), "-inf");
    expect_str(limit_str("sqrt(x)", "0", 0, &why), "0 (from the right; not real on the left)");
    expect_str(limit_str("x/sqrt(x^2)", "0", 0, &why), "no limit: -1 from the left, 1 from the right");
    expect_str(limit_str("(exp(x)-exp(1))/(x-1)", "1", 0, &why), "exp(1)");
    expect_str(limit_str("(2^x-1)/x", "0", 0, &why), "ln(2)");
    expect_str(limit_str("exp(x*ln(1+1/x))", "inf", 0, &why), "exp(1)");
    expect_str(limit_str("atan(x)", "inf", 0, &why), "1/2 * pi");
    expect_str(limit_str("sin(x)/(x-1)", "pi", 1, &why), "0");
    assert(!limit_str("sin(1/x)", "0", 0, &why) && strstr(why, "essential"));
    expect_str(series_str("sin(x)", "0", 8), "x - 1/6*x^3 + 1/120*x^5 - 1/5040*x^7 + O(x^8)");
    expect_str(series_str("sqrt(x)*sin(x)", "0", 4), "x^(3/2) - 1/6*x^(7/2) + O(x^4)");
    expect_str(series_str("atan(x)", "inf", 4), "1/2 * pi - 1/x + 1/(3*x^3) + O(1/x^4)");
    expect_str(series_str("cos(x)", "pi", 4), "-1 + 1/2*(x - pi)^2 + O((x - pi)^4)");
    printf("  test_reg_limits PASSED (14 limits, 1 refused, 4 series)\n");
}

// Gruntz's algorithm: essential singularities, log terms, nested exponentials (one class rewritten in another),
// a constant outside the field as the value, logarithms of powers and inverse functions at infinity; refusals
// for oscillation and negative bases, irrational ratios of growth rates (sparse series), and hidden zeros (0 or
// refused, never a wrong nonzero)
static void test_reg_gruntz(void) {
    const char* why = NULL;
    expect_str(limit_str("exp(x)/x^5", "inf", 0, &why), "inf");
    expect_str(limit_str("x*ln(x)", "0", 1, &why), "0");
    expect_str(limit_str("x^x", "0", 1, &why), "1");
    expect_str(limit_str("x^(1/x)", "inf", 0, &why), "1");
    expect_str(limit_str("exp(x+exp(-x))-exp(x)", "inf", 0, &why), "1");
    expect_str(limit_str("exp(exp(x+exp(-x)))/exp(exp(x))", "inf", 0, &why), "exp(1)");
    expect_str(limit_str("exp(exp(x))*exp(-exp(x - exp(-exp(exp(x)))))", "inf", 0, &why), "1");
    expect_str(limit_str("(x^(-x - 1)*(x^(x + 1) + (x + 1)^x))^x", "inf", 0, &why), "exp(exp(1))");
    expect_str(limit_str("asinh(x)+ln(-x)", "-inf", 0, &why), "-ln(2)");
    expect_str(limit_str("x/ln(x^ln(2))", "inf", 0, &why), "inf");
    expect_str(limit_str("(exp(x+1) - exp(1)*exp(x))*exp(x)", "inf", 0, &why), "0");
    char* hidden = limit_str("x*(ln(2*x) - ln(x) - ln(2))", "inf", 0, &why);
    assert(!hidden || !strcmp(hidden, "0"));
    free(hidden);
    assert(!limit_str("sin(x)/x", "inf", 0, &why) && strstr(why, "essential"));
    assert(!limit_str("(-2)^x", "inf", 0, &why) && strstr(why, "negative base"));
    expect_str(limit_str("x^ln(3)/x", "inf", 0, &why), "inf");                 // x^(ln 3 − 1): irrational ω-powers
    expect_str(limit_str("(2^(x + 1) + 3^(x + 1))/(2^x + 3^x)", "inf", 0, &why), "3");
    expect_str(limit_str("(3^(1/x) + 5^(1/x))^x", "0", 1, &why), "5");
    expect_str(limit_str("(3^x + 2*x^10)/(x^10 + exp(x))", "-inf", 0, &why), "2");
    expect_str(limit_str("exp(-exp(exp(x)))*exp(exp(exp(x + exp(-x))))", "inf", 0, &why), "inf");   // ratio e
    char* hidden3 = limit_str("(2^x*3^x - 6^x + 2^x)/(2^x)", "inf", 0, &why);
    assert(!hidden3 || !strcmp(hidden3, "1"));
    free(hidden3);
    printf("  test_reg_gruntz PASSED (16 limits, 3 refused)\n");
}

// hidden zeros under Gruntz's letters (sqrt(x)^2 − x, exp(2x) − exp(x)^2, ln(2x) − ln x − ln 2 look nonzero as
// letters): (Z + a)^(−1)·(Z + b), (Z + b)/(Z + a), ln(Z + a)·b/a/ln(a) and sqrt(Z + a)/sqrt(a) at +∞ must give the
// limit without Z, or be refused; never another value
static void test_prop_hidden_zero(void) {
    static const char* ZERO[] = { "sqrt(x)^2 - x", "exp(2*x) - exp(x)^2", "ln(2*x) - ln(x) - ln(2)" };
    static const char* PAIR[][2] = { { "exp(-x)", "exp(-2*x)" }, { "x*exp(-x)", "exp(-x)" }, { "exp(-x^2)", "exp(-x)/x" }, { "1/x", "ln(x)/x^2" } };
    static const char* FORM[] = { "(%1$s + %2$s)^(-1)*(%1$s + %3$s)", "(%1$s + %3$s)/(%1$s + %2$s)",
                                  "ln(%1$s + %2$s)*(%3$s)/((%2$s)*ln(%2$s))", "sqrt(%1$s + %2$s)/sqrt(%2$s)" };
    static const char* PLAIN[] = { "(%2$s)^(-1)*(%3$s)", "(%3$s)/(%2$s)", "ln(%2$s)*(%3$s)/((%2$s)*ln(%2$s))", "sqrt(%2$s)/sqrt(%2$s)" };
    int answered = 0, refused = 0;
    for (int z = 0; z < 3; z++)
        for (int p = 0; p < 4; p++)
            for (int f = 0; f < 4; f++) {
                char hidden[300], plain[300];
                snprintf(hidden, sizeof hidden, FORM[f], ZERO[z], PAIR[p][0], PAIR[p][1]);
                snprintf(plain, sizeof plain, PLAIN[f], ZERO[z], PAIR[p][0], PAIR[p][1]);
                const char* why = NULL;
                char* got = limit_str(hidden, "inf", 0, &why), *want = limit_str(plain, "inf", 0, &why);
                if (got) { assert(want && !strcmp(got, want)); answered++; } else refused++;
                free(got); free(want);
            }
    printf("  test_prop_hidden_zero PASSED (%d answered alike, %d refused)\n", answered, refused);
}

// whether d/dx answer = f at a few points (relative 1e-8; points where either is not finite skipped); the count
// of points compared, or -1 at a mismatch
static int tree_derivative_matches(const Expr* answer, const Expr* f) {
    Expr* d = tree_derivative(answer);
    if (!d) return -1;
    static const double X[] = { 0.37, 1.31, 2.93, -0.83, -2.17, 4.41 };
    int compared = 0;
    for (int k = 0; k < 6; k++) {
        bool ok1 = true, ok2 = true;
        double a = expr_eval(d, X[k], &ok1), b = expr_eval(f, X[k], &ok2);
        if (!ok1 || !ok2 || !isfinite(a) || !isfinite(b)) continue;
        if (fabs(a - b) > 1e-8 * (1 + fabs(b))) { free_expr(d); return -1; }
        compared++;
    }
    free_expr(d);
    return compared;
}

// answers in special functions, checked by differentiating them: Ei with multiple poles and two roots, Si and Ci with
// shifted arguments, erf and erfi of shifted quadratics, Fresnel integrals; and the check rejects erfi for erf
static void test_prop_special(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x3c6ef372fe94f82bULL;
    static const char* SHAPES[] = { "exp(%1$ld*x + %2$ld)/(%3$ld*x + %4$ld)^%5$ld", "exp(%1$ld*x)/((x - %3$ld)*(x + %4$ld))",
                                    "sin(%1$ld*x + %2$ld)/(%3$ld*x + %4$ld)^%5$ld", "cos(%1$ld*x + %2$ld)/(%3$ld*x + %4$ld)",
                                    "x^%5$ld*exp(%1$ld*x^2 + %2$ld*x + %4$ld)", "x^%5$ld*sin(%1$ld*x^2 + %2$ld*x + %4$ld)",
                                    "(x + %4$ld)*cos(%1$ld*x^2 + %2$ld)" };
    ParamAssumptions none = { { 0 } };
    int answered = 0, points = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        long a = rnd(1, 3) * (rnd(0, 1) ? 1 : -1), b = rnd(-2, 2), c = rnd(1, 3), d = rnd(-3, 3), m = rnd(1, 3);
        char text[200];
        snprintf(text, sizeof text, SHAPES[trial % 7], a, b, c, d, m);
        Expr* f = parse_input(text);
        ParamIntegral r;
        if (integrate_params(f, &none, &r) && r.n_cases == 1) {
            int n = tree_derivative_matches(r.cases[0].answer, f);
            if (n < 0) { char* t = expr_to_string(r.cases[0].answer); printf("mismatch: %s -> %s\n", text, t); free(t); }
            assert(n >= 0);
            answered++; points += n;
        }
        free_param_integral(&r);
        free_expr(f);
    }
    Expr* g = parse_input("exp(-x^2)");                 // the check itself: erfi in place of erf is caught
    Expr* wrong = create_mul(create_div(create_sqrt(create_pi()), create_const(2)), create_function(EXPR_ERFI, create_var("x")));
    assert(tree_derivative_matches(wrong, g) < 0);
    free_expr(g); free_expr(wrong);
    rng_state = outer;
    assert(answered >= TRIALS / 2 && points >= 3 * answered);   // compared, not skipped
    printf("  test_prop_special PASSED (%d answers in special functions, %d points checked)\n", answered, points);
}

// d/dx answer = f at points spread over [lo, hi] where both evaluate (asin past 1 and negative radicands do not: the
// principal interval); the count compared, or -1 at a mismatch
static int matches_on(const Expr* answer, const Expr* f, double lo, double hi) {
    Expr* d = tree_derivative(answer);
    if (!d) return -1;
    int compared = 0;
    for (int k = 1; k < 12; k++) {
        double x0 = lo + (hi - lo) * k / 12.0 + 1e-3;
        bool ok1 = true, ok2 = true;
        double a = expr_eval(d, x0, &ok1), b = expr_eval(f, x0, &ok2);
        if (!ok1 || !ok2 || !isfinite(a) || !isfinite(b)) continue;
        if (fabs(a - b) > 1e-7 * (1 + fabs(b))) { free_expr(d); return -1; }
        compared++;
    }
    free_expr(d);
    return compared;
}

// the interval each test shape of test_prop_elliptic is sampled on, where it is not around its random roots (shapes
// 0 .. 8 and 17 keep [r1 − 1, r3 + 1]): the whole line, a half line, or where its roots are real
static void elliptic_range(int shape, double* lo, double* hi) {
    static const double RANGE[][2] = {
        [9] = { -4, 4 }, [10] = { -4, 4 }, [11] = { -8, 4 }, [12] = { -1, 4 }, [13] = { -0.9, 0.9 }, [14] = { -1, 4 },
        [15] = { -0.5, 4 }, [16] = { -2, 4 }, [18] = { -0.5, 4 }, [19] = { -3, 4 }, [20] = { -0.5, 4 }, [21] = { 0.05, 4 },
        [22] = { -0.4, 4 }, [23] = { -3, 4 }, [24] = { -0.4, 4 }, [25] = { -1.4, 4 }, [26] = { -1.4, 1.4 }, [27] = { -6, 6 },
        [28] = { -1.4, 1.4 },
    };
    if (shape < 9 || shape == 17) return;
    *lo = RANGE[shape][0]; *hi = RANGE[shape][1];
}

// elliptic integrals of the first and second kind: random cubics k·(x − r1)(x − r2)(x − r3) with distinct integer
// roots and biquadratics k·(x² − p)(x² − q), the roots written joined or apart, numerators up to x², poles at branch points; each answer differentiated
// on its principal interval, and its negative rejected
static void test_prop_elliptic(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x510e527fade682d1ULL;
    static const char* SHAPES[] = { "(%4$ld + %5$ld*x)/sqrt(%6$ld*(x - %1$ld)*(x - %2$ld)*(x - %3$ld))",
                                    "1/(sqrt(x - %1$ld)*sqrt(x - %2$ld)*sqrt(%3$ld - x))",
                                    "x^2/sqrt(%6$ld*(x - %1$ld)*(x - %2$ld)*(x - %3$ld))",
                                    "1/((x - %1$ld)*sqrt(%6$ld*(x - %1$ld)*(x - %2$ld)*(x - %3$ld)))",
                                    "(x - %2$ld)^(3/2)*sqrt(x - %1$ld)*sqrt(%3$ld - x)",
                                    "sqrt(x - %1$ld)/sqrt((x - %2$ld)*(%3$ld - x))",
                                    "(%4$ld + x^2)/sqrt(%6$ld*(x^2 - %3$ld)*(x^2 - %1$ld))",          // biquadratics: p = r3 > q = r1
                                    "1/(sqrt(%3$ld - x^2)*sqrt(x^2 - %1$ld))",
                                    "(%6$ld*(x^2 - %3$ld)*(x^2 - %1$ld))^(3/2)",
                                    "(%4$ld + x^2)/sqrt(%5$ld + %4$ld*x^2 + %5$ld*x^4)",     // complex roots: |p0| < 2·p1
                                    "(%4$ld + x^2)/sqrt(%5$ld + %4$ld*x^2 + 3*%5$ld*x^4)",   // C/A = 3: constants in (A·C)^(1/4)
                                    "(%4$ld + x)/sqrt(%6$ld*(x - %1$ld)*(%5$ld + x^2))",     // one rational root: u = √(±(x − r1))
                                    "(%4$ld + x)/sqrt(2*%5$ld + 3*x^3)",                     // a binomial with an irrational root: x = k·t
                                    "(%4$ld + x^2)/sqrt(2*%5$ld - 3*x^4)",
                                    "(%4$ld + x^2)*sqrt(x)/sqrt(%5$ld*x^2 + 3*x^4)",         // a square factor: ρ = ε·x·√V
                                    "(%4$ld + x^3)*x/sqrt(%5$ld*x^2 + 3*x^5)",               // ε = ±1 on either side of 0
                                    "(%4$ld + x)/(sqrt(x)*sqrt(%5$ld + 3*x^3))",             // a quartic with a rational root: x = r + 1/s
                                    "1/sqrt(-(x - %1$ld)*(x - %2$ld)*(x - %3$ld)*(x - %3$ld - 6))",    // real on (r3, r3 + 6)
                                    "(%4$ld + x)*sqrt(%5$ld + x)*(2*%5$ld + 3*x)^(1/4)",        // fourth roots: w = L^(1/4)
                                    "(%4$ld + x)*x^2/(%5$ld + 3*x^2)^(1/4)",                     // u = x², even and odd parts
                                    "(2*%5$ld + 3*x)^(1/4)*(%5$ld + x)^(5/4)",                    // two bases: t⁴ = B2/B1
                                    "(5*x)^(3/2)*(%5$ld + 3*x^2)^(1/4)",                          // √x beside a base in x²
                                    "(%5$ld + 3*x)^(1/3)/sqrt(1 + 2*x)",                          // cube roots: w = L^(1/3)
                                    "x^4*(%5$ld + 3*x^2)^(1/3)",
                                    "(1 + x)^(1/3)*(%5$ld + 2*x)^(1/3)",                          // two cube roots joined
                                    "(%4$ld + cos(2 + 3*x))*sqrt(cos(2 + 3*x))",                 // sin and cos: t = tan(A/2)
                                    "(%5$ld + cos(x)^2)/sqrt(cos(x))",
                                    "(%4$ld + x)/((2*x + 2*%5$ld - 1)*sqrt(%6$ld*x*(x - 4)*(x + 4)))",          // the third kind: Π (roots spread for points)
                                    "sqrt(cos(x))/(%5$ld + 1 + cos(x))" };
    int answered = 0, points = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        long r1 = rnd(-4, 0), r2 = r1 + rnd(1, 3), r3 = r2 + rnd(1, 3), p0 = rnd(-3, 3), p1 = rnd(1, 3), k = rnd(0, 1) ? 1 : -2;
        int shape = trial % 29;
        if (shape >= 6 && shape <= 8 && r1 == 0) r1 = -1;   // x² − 0 would square x
        if (shape >= 6 && shape <= 8 && r3 == 0) r3 = 1;
        char text[200];
        if (shape == 9) p1 = rnd(2, 3);                     // p0² < 4·p1²: complex roots in x²
        snprintf(text, sizeof text, SHAPES[shape], r1, r2, r3, p0, p1, k);
        Expr* f = parse_input(text);
        const char* why = NULL;
        Expr* F = expr_has_trig(f) ? integrate_trig_elliptic(f, &why) : integrate_elliptic(f, &why);
        if (F) {
            double lo = (double)r1 - 1, hi = (double)r3 + (shape == 17 ? 7 : 1);
            elliptic_range(shape, &lo, &hi);
            int n = matches_on(F, f, lo, hi);
            if (n < 2) { char* t = expr_to_string(F); printf("elliptic: %s -> %s (%d points)\n", text, t, n); free(t); }
            assert(n >= 2);
            Expr* negated = create_neg(expr_copy(F));
            assert(matches_on(negated, f, lo, hi) < 0);   // the check catches a sign
            free_expr(negated);
            answered++; points += n;
            free_expr(F);
        }
        free_expr(f);
    }
    rng_state = outer;
    assert(answered >= TRIALS / 2);
    printf("  test_prop_elliptic PASSED (%d answers in F and E, %d points checked)\n", answered, points);
}

// a random polynomial in x with a zero constant term, as text
static void random_small_poly(StrBuf* sb) {
    for (int k = 1; k <= 3; k++) sb_appendf(sb, " + (%ld)*x^%d", rnd(-3, 3), k);
}

// series at 0 checked exactly: a rational function's series S has S·D ≡ N to its order; and the series of f' (the
// symbolic derivative) equals the derivative of f's series, for compositions of exp, sin, cos, ln(1 + ·), atan
static void test_prop_series(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0xbb67ae8584caa73bULL;
    static const char* OUTER[] = { "exp(%s)", "sin(%s)", "cos(%s)", "ln(1 + %s)", "atan(%s)", "exp(%s)*cos(x)" };
    LimitPoint zero;
    rat_init(&zero.a);
    zero.pi = false; zero.inf = 0;
    int checked = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        StrBuf in = sb_new();
        sb_append(&in, "0");
        random_small_poly(&in);
        char* inner = sb_finish(&in);
        StrBuf fb = sb_new();
        sb_appendf(&fb, OUTER[rnd(0, 5)], inner);
        char* text = sb_finish(&fb);
        Expr* f = parse_input(text);
        const char* why = NULL;
        Expr* d = differentiate_exp(f, &why);
        Series sf, sd;
        ConstField ff, fd;
        if (d && expand_at(f, &zero, 7, &sf, &ff, &why) && expand_at(d, &zero, 6, &sd, &fd, &why)) {
            Series df = ser_derivative(&sf);
            for (int k = 0; k < 6; k++) {               // coefficient of t^k in both (n = 1, exponents from val)
                PFrac zero_c = pq_const_si(0);
                const PFrac* a = (k >= df.val && k - df.val < df.count) ? &df.c[k - df.val] : &zero_c;
                const PFrac* b = (k >= sd.val && k - sd.val < sd.count) ? &sd.c[k - sd.val] : &zero_c;
                assert(pq_eq(a, b));
                pq_free(&zero_c);
            }
            checked++;
            ser_free(&df); ser_free(&sf); ser_free(&sd);
            cf_free(&ff); cf_free(&fd);
        }
        if (d) free_expr(d);
        free_expr(f); free(text); free(inner);
    }
    rat_clear(&zero.a);
    rng_state = outer;
    printf("  test_prop_series PASSED (%d derivatives checked)\n", checked);
}

// a random polynomial in x, y (and z), small degree and coefficients, as text
static void random_poly_text(StrBuf* sb, int vars) {
    static const char* V = "xyz";
    int terms = (int)rnd(1, 4);
    for (int t = 0; t < terms; t++) {
        sb_appendf(sb, "%s%ld", t ? " + " : "", rnd(-3, 3));
        for (int v = 0; v < vars; v++) { long e = rnd(0, 2); if (e) sb_appendf(sb, "*%c^%ld", V[v], e); }
    }
}

// the monomials under the staircase of the leading monomials (−1 when infinite or past 2,000)
static long staircase(const GRing* r, const GBasis* g) {
    int bound[GB_MAX_VARS];
    for (int v = 0; v < r->nvars; v++) {                // a pure power of each variable must lead
        bound[v] = -1;
        for (int k = 0; k < g->n; k++) {
            const int* e = g->polys[k].t[0].e;
            bool pure = e[v] > 0;
            for (int w = 0; w < r->nvars && pure; w++) if (w != v && e[w]) pure = false;
            if (pure && (bound[v] < 0 || e[v] < bound[v])) bound[v] = e[v];
        }
        if (bound[v] < 0) return -1;
    }
    long count = 0, total = 1;
    for (int v = 0; v < r->nvars; v++) total *= bound[v];
    if (total > 2000) return -1;
    for (long i = 0; i < total; i++) {                  // every monomial in the box, under no leading monomial
        int e[GB_MAX_VARS] = { 0 };
        long rest = i;
        for (int v = 0; v < r->nvars; v++) { e[v] = (int)(rest % bound[v]); rest /= bound[v]; }
        bool under = true;
        for (int k = 0; k < g->n && under; k++) if (gp_divides(r, g->polys[k].t[0].e, e)) under = false;
        count += under;
    }
    return count;
}

// random systems: each basis certified the slow way (every input and S-pair reduces to 0, reduced), in all three
// orders; for zero-dimensional ones lex and grevlex have the same number of monomials under the staircase
static void test_prop_groebner(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x9e3779b97f4a7c15ULL;
    int bases = 0, zero_dim = 0;
    for (int i = 0; i < TRIALS; i++) {
        StrBuf sb = sb_new();
        int vars = (int)rnd(2, 3), polys = (int)rnd(2, 3);
        for (int p = 0; p < polys; p++) { if (p) sb_append(&sb, ", "); random_poly_text(&sb, vars); }
        char* text = sb_finish(&sb);
        long count[3] = { -2, -2, -2 };
        for (MonoOrder o = ORDER_LEX; o <= ORDER_GREVLEX; o++) {
            GRing r;
            GPoly* in = NULL;
            int n = 0;
            const char* why = NULL;
            if (!gb_parse(text, o, &r, &in, &n, &why)) break;
            GBasis g;
            if (groebner_basis(&r, in, n, &g)) {
                assert(groebner_certified(&r, in, n, &g));
                count[o] = staircase(&r, &g);
                bases++;
                free_basis(&g);
            }
            for (int k = 0; k < n; k++) gp_free(&in[k]);
            free(in);
        }
        if (count[ORDER_LEX] >= 0 && count[ORDER_GREVLEX] >= 0) { assert(count[ORDER_LEX] == count[ORDER_GREVLEX]); zero_dim++; }
        free(text);
    }
    rng_state = outer;
    printf("  test_prop_groebner PASSED (%d bases certified, %d zero-dimensional pairs)\n", bases, zero_dim);
}

// a random polynomial in x and 3 .. 5 more letters (past the heuristic gcd's 3), small degrees
static MPoly random_wide_mpoly(int letters) {
    static const char LETTERS[] = "abcdfg";
    MPoly p = mv_zero();
    for (int k = (int)rnd(1, 4); k > 0; k--) {
        MPoly t = mv_const_si(rnd(-5, 5)), m = mv_times_power(&t, 'x', (int)rnd(0, 2));
        mv_free(&t);
        for (int l = 0; l < letters; l++) { MPoly n = mv_times_power(&m, LETTERS[l], (int)rnd(0, 2)); mv_free(&m); m = n; }
        MPoly sum = mv_add(&p, &m, 1);
        mv_free(&m); mv_free(&p);
        p = sum;
    }
    return p;
}

// Brown's modular gcd against the pseudo-remainder sequence: the gcd is unique (primitive, positive leading
// coefficient), so they must be equal, not merely divide (a gcd too small would pass the divisibility test above)
static void test_prop_mpoly_gcd_modular(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x5be0cd19137e2179ULL;
    int nontrivial = 0, compared = 0;
    for (int i = 0; i < TRIALS; i++) {
        int letters = (int)rnd(3, 5);                     // with x at most 6: the modular gcd's limit
        MPoly g = random_wide_mpoly(letters), u = random_wide_mpoly(letters), v = random_wide_mpoly(letters);
        MPoly a = mv_mul(&g, &u), b = mv_mul(&g, &v), modular;
        if (!mv_is_zero(&a) && !mv_is_zero(&b) && mv_modular_gcd(&a, &b, &modular)) {
            MPoly reference = mv_gcd_prs(&a, &b);
            assert(mv_eq(&modular, &reference));
            nontrivial += !mv_is_const(&modular);
            compared++;
            mv_free(&modular); mv_free(&reference);
        }
        mv_free(&g); mv_free(&u); mv_free(&v); mv_free(&a); mv_free(&b);
    }
    rng_state = outer;
    assert(compared >= TRIALS / 4);                     // it may decline (then the PRS answers): compared when it does
    printf("  test_prop_mpoly_gcd_modular PASSED (%d equal to the PRS, %d nontrivial)\n", compared, nontrivial);
}

// ∫ with parameters: the answer text (cases, conditions) for f under the assumptions (NULL: none); NULL when refused
static char* param_integral_str(const char* f, const char* assumptions) {
    Expr* e = parse_input(f);
    ParamAssumptions assume;
    ParamIntegral r;
    const char* why = NULL;
    assert(e && parse_assumptions(assumptions ? assumptions : "", &assume, &why));
    char* s = integrate_params(e, &assume, &r) ? param_integral_to_string(&r) : NULL;
    if (s) free_param_integral(&r);
    free_expr(e);
    return s;
}

static int specialized_agrees(const Expr* e, const ParamIntegral* r, const Rational* v);

// 6 letters (past the heuristic gcd's limit, like most of Rubi's problems), checked by the derivative at two points
static void many_letters_regression(void) {
    Expr* e = parse_input("(a+b*x)^2/((c+d*x)^3*(f+g*x)*(x^2+h*x+1))");
    ParamIntegral r;
    assert(e && integrate_params(e, NULL, &r));
    static const char LETTERS[] = "abcdfgh";
    static const long VALUES[][7] = { { 2, 3, 5, 7, 11, 13, 3 }, { -2, 3, -5, 7, -11, 13, -1 } };   // h: Δ = h² − 4 of both signs
    for (size_t i = 0; i < 2; i++) {
        Rational v[MP_VARS];
        for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
        for (int k = 0; k < 7; k++) mpq_set_si(v[LETTERS[k] - 'a'].val, VALUES[i][k], 1);
        assert(specialized_agrees(e, &r, v) >= 3);
        for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
    }
    free_param_integral(&r); free_expr(e);
}

// rational integrals over Q(a, b, ...): exact answers, cases by the sign of a discriminant, conditions, refusals
static void test_reg_param_integrals(void) {
    const char* exact[][3] = {
        { "1/(a*x+b)", NULL, "ln(abs(a*x + b)) / a\nprovided a != 0\nif a = 0 and b != 0: x / b" },   // a special value
        { "1/(x^2+a^2)", NULL, "atan(x / a) / a\nprovided a != 0\nif a = 0: -1 / x" },
        { "1/(x^2-a^2)", NULL, "ln(abs(x - a)) / (2*a) - ln(abs(x + a)) / (2*a)\nprovided a != 0\nif a = 0: -1 / x" },
        { "1/(x^2+a)", NULL, "if a > 0: atan(x / sqrt(a)) / sqrt(a)\nif a < 0: ln(abs((x - sqrt(-a)) / (x + sqrt(-a)))) / (2 * sqrt(-a))\nprovided a != 0\nif a = 0: -1 / x" },
        { "1/(x^2+a)", "a > 0", "atan(x / sqrt(a)) / sqrt(a)" },               // the assumption decides the case and a ≠ 0
        { "1/(x^2+a)", "a<0", "ln(abs((x - sqrt(-a)) / (x + sqrt(-a)))) / (2 * sqrt(-a))" },
        { "1/(x^2+b^2+1)", NULL, "atan(x / sqrt(b^2 + 1)) / sqrt(b^2 + 1)" },   // the sign of every term: no cases
        { "1/((x+a)*(x+b))", NULL, "-ln(abs(x + a)) / (a - b) + ln(abs(x + b)) / (a - b)\nprovided a - b != 0\nif a = b: -1 / (x + b)" },
        { "1/(a+b*x)^3", NULL, "-1 / (2*b * (b*x + a)^2)\nprovided b != 0\nif b = 0 and a != 0: x / a^3" },   // factored
        { "x/(a*x^2+b*x)", "a > 0", "ln(abs(a*x + b)) / a" },                   // x cancels; a > 0 settles a != 0
        { "x^2/(x^3+a)", NULL, "1/3 * ln(abs(x^3 + a))" },                     // s = κ·P': any degree
        { "x/(a^2+x^2)^2", NULL, "-1 / (2 * (x^2 + a^2))" },                   // Hermite alone, no condition
        { "a*x/a", NULL, "1/2x^2" },                                            // no parameter left: the usual integral
    };
    for (size_t i = 0; i < sizeof exact / sizeof exact[0]; i++) expect_str(param_integral_str(exact[i][0], exact[i][1]), exact[i][2]);
    char* lead = param_integral_str("1/(a*x^2+b*x+c)", NULL);              // the log forms need the leading coefficient
    assert(lead && strstr(lead, "provided ") && strstr(lead, "a != 0"));
    free(lead);
    char* plain = param_integral_str("(a+b*x)/(x^3+2)", NULL);             // a part without parameters: the usual integrator
    assert(plain && strstr(plain, "2^(1/3)") && strstr(plain, "atan"));
    free(plain);
    many_letters_regression();
    char* split = param_integral_str("(a*x+2)/((x+b)^2*(x^2+a*x+3))", NULL);             // factors the input wrote
    assert(split && strstr(split, "if a^2 - 12 > 0: ") && strstr(split, "if a^2 - 12 < 0: "));
    free(split);
    Expr* f = parse_input("1/(x^2+a)");                          // the public API: every answer with its condition
    ps_cases* c = ps_integrate_cases(f, NULL, NULL);
    assert(c && ps_cases_count(c) == 3);
    expect_str(strdup(ps_cases_condition(c, 0)), "a > 0");
    expect_str(strdup(ps_cases_condition(c, 2)), "a = 0");
    expect_str(expr_to_string(ps_cases_answer(c, 2)), "-1 / x");
    ps_cases_free(c);
    const char* reason = NULL;
    assert(!ps_integrate_cases(f, "a >= 0", &reason) && reason);
    free_expr(f);
    char* si = param_integral_str("sin(a*x)/x", NULL);                   // a special function now: Si
    assert(si && strstr(si, "Si(a*x)"));
    free(si);
    const char* refused[] = { "1/(x^3+a*x+1)", "exp(x)*sin(a*x)/x", "x^a" };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) assert(!param_integral_str(refused[i], NULL));
    ParamAssumptions assume;
    const char* why = NULL;
    assert(!parse_assumptions("x > 0", &assume, &why) && why);
    assert(!parse_assumptions("a >= 0", &assume, &why));
    assert(parse_assumptions("a > 0 and b<0", &assume, &why) && assume.sign[0] == 1 && assume.sign[1] == -1);
    printf("  test_reg_param_integrals PASSED (%zu answers, %zu refused)\n", sizeof exact / sizeof exact[0], sizeof refused / sizeof refused[0]);
}

// a random coefficient: an integer, a, b, or a sum of them
static void random_coefficient(StrBuf* sb) {
    static const char* PICKS[] = { "1", "2", "-3", "a", "b", "(a+1)", "(b-2)", "(a+b)", "-a" };
    sb_append(sb, PICKS[rnd(0, 8)]);
}

// "(c1*x + c0)", "(x^2 + c1*x + c0)" or "(c2*x^2 + c1*x + c0)"
static void random_factor(StrBuf* sb) {
    bool quadratic = rnd(0, 2) == 0;
    sb_append(sb, "(");
    if (quadratic && rnd(0, 1)) { random_coefficient(sb); sb_append(sb, "*x^2+"); }   // a leading coefficient that can vanish
    else if (quadratic) sb_append(sb, "x^2+");
    random_coefficient(sb);
    sb_append(sb, "*x+");
    random_coefficient(sb);
    sb_append(sb, ")");
    if (rnd(0, 3) == 0) sb_append(sb, "^2");
}

// a random rational integrand with the denominator's factors written out
static char* random_param_integrand(void) {
    StrBuf sb = sb_new();
    sb_append(&sb, "(");
    for (int k = (int)rnd(0, 3); k >= 0; k--) {
        random_coefficient(&sb);
        sb_appendf(&sb, "*x^%d+", k);
    }
    sb_append(&sb, "0)/(");
    for (int k = (int)rnd(1, 3); k > 0; k--) { random_factor(&sb); sb_append(&sb, k > 1 ? "*" : ")"); }
    return sb_finish(&sb);
}

// p at the values, a number (p has no x)
static double value_at(const MPoly* p, const Rational* v) {
    Polynomial* q = mv_specialize(p, v);
    double d = poly_evaluate(q, 0);
    free_polynomial(q);
    return d;
}

// the case of r whose signs hold at v (NULL when a sign or a condition is 0 there)
static const ParamCase* case_at(const ParamIntegral* r, const Rational* v) {
    for (int i = 0; i < r->n_nonzero; i++) if (value_at(&r->nonzero[i], v) == 0) return NULL;
    for (int i = 0; i < r->n_cases; i++) {
        bool holds = true;
        for (int k = 0; k < r->cases[i].n_signs; k++) holds = holds && value_at(&r->cases[i].signs[k].poly, v) * r->cases[i].signs[k].sign > 0;
        if (holds) return &r->cases[i];
    }
    return NULL;
}

// F' = f numerically at a few points away from poles; the number of points compared
static int derivative_agrees(const Expr* F, const Expr* f) {
    static const double POINTS[] = { -3.7, -1.3, 0.45, 1.9, 4.1 };
    int compared = 0;
    for (size_t i = 0; i < sizeof POINTS / sizeof POINTS[0]; i++) {
        bool ok = true, ok1 = true, ok2 = true;
        double x0 = POINTS[i], h = 1e-5, y = expr_eval(f, x0, &ok);
        if (!ok || !isfinite(y) || fabs(y) > 1e4) continue;                // a pole, or outside the real domain (pow gives NaN)
        double d = (expr_eval(F, x0 + h, &ok1) - expr_eval(F, x0 - h, &ok2)) / (2 * h);
        if (!ok1 || !ok2 || fabs(d - y) > 1e-4 * (1 + fabs(y))) return -1;
        compared++;
    }
    return compared;
}

// the answer r for e specialized at v (the case whose signs hold) against e specialized: the number of points where
// F' = f was compared, 0 when a condition or sign is 0 at v; asserts on a mismatch
static int specialized_agrees(const Expr* e, const ParamIntegral* r, const Rational* v) {
    const ParamCase* c = case_at(r, v);
    Expr* F = c ? param_specialize(c->answer, v) : NULL, *f = F ? param_specialize(e, v) : NULL;
    int compared = f ? derivative_agrees(F, f) : 0;
    if (compared < 0) {
        char *s = param_integral_to_string(r), *es = expr_to_string(e);
        fprintf(stderr, "    param integral wrong for %s at a=%s b=%s:\n%s\n", es, rat_to_string(&v[0]), rat_to_string(&v[1]), s);
        assert(0);
    }
    if (F) free_expr(F);
    if (f) free_expr(f);
    return compared;
}

// the printed integral of text by route (integrate_trig_elliptic or integrate_elliptic) is expected exactly
static void assert_elliptic_printed(const char* text, Expr* (*route)(const Expr*, const char**), const char* expected) {
    Expr* f = parse_input(text);
    const char* why = NULL;
    Expr* F = route(f, &why);
    char* s = F ? expr_to_string(F) : NULL;
    if (!s || strcmp(s, expected) != 0) fprintf(stderr, "    %s: %s\n", text, s ? s : why);
    assert(s && strcmp(s, expected) == 0);
    free(s); free_expr(F); free_expr(f);
}

// short forms of elliptic answers: the half-angle algebraic part in sin, cos and the integrand's own root, its odd part
// through tan(x/2) (trigroots.c); Legendre's p/x² outside a biquadratic's roots; with letters each elliptic node once,
// its letter coefficients summed (ellcollect.c), and the sign factor t/sqrt(t²) put back as x/sqrt(x²) (tputback.c);
// surds of fourth powers halved (paramletters.c) and the groups' algebraic parts as one fraction (algcollect.c);
// binomials reduced to the class member with the shortest answer (binomreduce.c), sign(x) taken into an odd power of
// |x| or an odd amplitude, the other terms under one x/sqrt(x²) (radicalbase.c); a half-angle answer's rational terms
// in sin and cos too, atan(tan(u)) as u and constants dropped (trigroots.c)
static void test_reg_elliptic_short_forms(void) {
    assert_elliptic_printed("x^2*(1+x^4)^(3/4)", integrate_elliptic,
        "(1/6x^7 + 5/12x^3) / ((x^4 + 1)^(1/4)) - 1/4 * (-(elliptic_f(asin(x / ((x^4 + 1)^(1/4))), -1)) + elliptic_e(asin(x / ((x^4 + 1)^(1/4))), -1))");
    assert_elliptic_printed("1/(1-x^2)^(1/4)", integrate_elliptic,
        "x * (2 * elliptic_f(asin((-x^2 + 1)^(1/4)), -1) - 2 * elliptic_e(asin((-x^2 + 1)^(1/4)), -1)) / sqrt(x^2)");
    assert_elliptic_printed("x/(2+3*x^3)^(5/2)", integrate_elliptic,
        "(5/54x^5 + 8/81x^2) / (x^3 + 2/3) / sqrt(3x^3 + 2) - 5/108 * (2/3 * 12^(1/3) * sqrt(3x^3 + 2) / (12^(1/3) * x + 2 + 2 * sqrt(3)) + (-1/3 * 12^(1/12) + 1/3 * 8748^(1/12)) * elliptic_f(2 * atan(1/3 * 3^(3/4) * sqrt(1/2 * 12^(1/3) * x + 1)), 1/2 + 1/4 * sqrt(3)) - 2/3 * 8748^(1/12) * elliptic_e(2 * atan(1/3 * 3^(3/4) * sqrt(1/2 * 12^(1/3) * x + 1)), 1/2 + 1/4 * sqrt(3)))");
    assert_elliptic_printed("sin(5 + 7*x)*(2 + 3/sqrt(sin(5 + 7*x)) + 5*sin(5 + 7*x))", integrate_trig_elliptic,
        "(-6/7 / cos(7x + 5) + 6/7 * tan(7x + 5)) * sqrt(sin(7 * x + 5)) - 2/7 * cos(7x + 5) - 5/14 * cos(7x + 5) * sin(7x + 5) + 5/2x - 3/7 * sqrt(2) * elliptic_f(2 * atan(sqrt(tan(7/2x + 5/2))), 1/2) + 6/7 * sqrt(2) * elliptic_e(2 * atan(sqrt(tan(7/2x + 5/2))), 1/2)");
    assert_elliptic_printed("cos(x)^(5/2)", integrate_trig_elliptic,
        "tan(1/2x) * (2/5 * cos(x)^2 + 2/5 * cos(x) + 6/5) * sqrt(cos(x)) - 6/5 * elliptic_f(asin(tan(1/2x)), -1) + 6/5 * elliptic_e(asin(tan(1/2x)), -1)");
    assert_elliptic_printed("sqrt(-cos(x))", integrate_trig_elliptic,
        "-2 / tan(1/2x) * sqrt(-cos(x)) + 2 * elliptic_f(asin(1 / tan(1/2x)), -1) - 2 * elliptic_e(asin(1 / tan(1/2x)), -1)");
    assert_elliptic_printed("1/sqrt(x^4-1)", integrate_elliptic, "-elliptic_f(asin(1 / x), -1)");
    char* p = param_integral_str("(a + b*cos(c + d*x))*(z + y*cos(c + d*x)^2)*sqrt(1/cos(c + d*x))", NULL);
    const char* first = strstr(p, "elliptic_f(");
    assert(first && !strstr(first + 1, "elliptic_f(") && strstr(p, "(2/3*a*y + 2*a*z - 6/5*b*y - 2*b*z) / d * elliptic_f("));
    free(p);
    p = param_integral_str("(a - b*x^2)^(3/4)", NULL);
    assert(strstr(p, "elliptic_f(") && strstr(p, "x / sqrt(x^2)") && !strstr(p, "/ sqrt((sqrt(b / a) * x)^2)"));
    free(p);
    p = param_integral_str("(1 + c^2*x^2)/sqrt(1 - c^4*x^4)", NULL);        // (1/c⁴)^(3/4) as (1/c²)^(3/2): one group, E alone
    assert(strstr(p, "sqrt(1 / c^2) * elliptic_e(asin(sqrt(c^2) * x), -1)") && !strstr(p, "elliptic_f("));
    free(p);
    p = param_integral_str("(a + b*cos(c + d*x))^3*(z + y*cos(c + d*x) + w*cos(c + d*x)^2)*sqrt(1/cos(c + d*x))", NULL);
    const char* root = strstr(p, "sqrt(1/(cos(d*x + c)))"), *second = root ? strstr(root + 1, "sqrt(1/(cos(d*x + c)))") : NULL;
    assert(strstr(p, "(sqrt(1/(cos(d*x + c))) * sin(d*x + c) * (cos(d*x + c) * (2/3*a^3*w")        // the groups' algebraic
           && second && !strstr(second + 1, "sqrt(1/(cos(d*x + c)))"));                         // parts: the root twice
    free(p);
    printf("  test_reg_elliptic_short_forms PASSED\n");
}

// elliptic integrals with letters (paramletters.c: x = ρ·t + σ, one sign case per key): each answer specialized at
// random nonzero letters (the case whose signs hold) against the specialized integrand
static void test_prop_elliptic_letters(void) {
    static const char* SHAPES[] = { "1/sqrt(a + b*x^4)", "x^2/sqrt(a + b*x^4)", "x^2/(a + b*x^2)^(1/4)",
                                    "(c + x)/sqrt(a + b*x^3)", "sqrt(cos(c + d*x))", "(a + b*cos(c + d*x))^2/sqrt(cos(c + d*x))" };
    enum { SHAPE_COUNT = sizeof SHAPES / sizeof SHAPES[0], SPECIALIZATIONS = 6 };
    unsigned long long outer = rng_state;               // the other tests' random inputs unchanged
    rng_state ^= 0x9b05688c2b3e6c1fULL;
    int points = 0;
    for (int shape = 0; shape < SHAPE_COUNT; shape++) {
        Expr* e = parse_input(SHAPES[shape]);
        ParamIntegral r;
        if (!integrate_params(e, NULL, &r)) { fprintf(stderr, "    letters refused for %s: %s\n", SHAPES[shape], r.reason); assert(0); }
        for (int s = 0; s < SPECIALIZATIONS; s++) {
            Rational v[MP_VARS];
            for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
            for (int k = 0; k < 4; k++) mpq_set_si(v[k].val, rnd(0, 1) ? rnd(1, 5) : -rnd(1, 5), 1);   // a, b, c, d nonzero
            points += specialized_agrees(e, &r, v);
            for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
        }
        free_param_integral(&r);
        free_expr(e);
    }
    rng_state = outer;
    assert(points >= SHAPE_COUNT * 4);
    printf("  test_prop_elliptic_letters PASSED (%d shapes, %d points checked)\n", SHAPE_COUNT, points);
}

// what the trials did: refusals, and answers at special values compared
typedef struct {
    int refused, specials;
} TrialCounts;

// one random integrand: its answer specialized at random a, b against the specialized integrand; 1 when compared
static int param_integral_trial(TrialCounts* counts) {
    char* text = random_param_integrand();
    Expr* e = parse_input(text);
    ParamIntegral r;
    if (!integrate_params(e, NULL, &r)) { counts->refused++; free_expr(e); free(text); return 0; }
    Rational v[MP_VARS];
    for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
    mpq_set_si(v[0].val, rnd(-5, 5), 1); mpq_set_si(v[1].val, rnd(-5, 5), 1);
    int compared = specialized_agrees(e, &r, v);
    for (int i = 0; i < r.n_specials; i++) {             // each special value that is a number, checked there
        const ParamSpecial* sp = &r.specials[i];
        if (!mv_is_const(&sp->value)) continue;
        Rational saved;
        rat_init_set(&saved, &v[sp->letter - 'a']);
        if (sp->value.n) rat_set(&v[sp->letter - 'a'], &sp->value.t[0].c);
        else rat_set_si(&v[sp->letter - 'a'], 0, 1);
        counts->specials += specialized_agrees(e, &sp->integral, v) > 0;
        rat_set(&v[sp->letter - 'a'], &saved);
        rat_clear(&saved);
    }
    for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
    free_param_integral(&r); free_expr(e); free(text);
    return compared > 0;
}

static void test_prop_param_integrals(void) {
    unsigned long long outer = rng_state;                       // the later tests keep their own random inputs
    rng_state ^= 0x7f4a7c159e3779b9ULL;
    int checked = 0;
    TrialCounts counts = { 0, 0 };
    for (int i = 0; i < TRIALS; i++) checked += param_integral_trial(&counts);
    rng_state = outer;
    assert(checked >= TRIALS / 2 && counts.refused == 0 && counts.specials > 0);
    printf("  test_prop_param_integrals PASSED (%d of %d specialized answers and %d at special values checked by their derivative)\n",
           checked, TRIALS, counts.specials);
}

// exp with parameters: exact answers, constant factors, merged exponentials, special values, refusals
static void test_reg_param_exp(void) {
    const char* exact[][2] = {
        { "x*exp(a*x)", "(a*x - 1) / a^2 * exp(a*x)\nprovided a != 0\nif a = 0: 1/2x^2" },
        { "x^2*exp(a*x+b)", "(a^2*x^2 - 2*a*x + 2) / a^3 * exp(a*x + b)\nprovided a != 0\nif a = 0: 1/3x^3 * exp(b)" },
        { "x*exp(a*x^2)", "1 / (2*a) * exp(a*x^2)\nprovided a != 0\nif a = 0: 1/2x^2" },
        { "exp(a*x)*exp(b*x)", "1 / (a + b) * exp((a + b)*x)\nprovided a + b != 0\nif a = -b: x" },   // merged
        { "exp(a*x)*(1+a*x)", "x * exp(a*x)" },                                // no condition: y = x
        { "x/(x^2+a)+exp(a*x)", "1/2 * ln(abs(x^2 + a)) + 1 / a * exp(a*x)\nprovided a != 0\nif a = 0: x + ln(abs(x))" },
    };
    for (size_t i = 0; i < sizeof exact / sizeof exact[0]; i++) expect_str(param_integral_str(exact[i][0], NULL), exact[i][1]);
    expect_str(param_integral_str("exp(a*x)/x", NULL), "Ei(a*x)\nprovided a != 0\nif a = 0: ln(abs(x))");   // special
    const char* refused[] = { "exp(a*x)/(x^2+1)", "exp(a*x)*sqrt(x)", "exp(a/x)", "exp(a*x)/(1+exp(x))" };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) assert(!param_integral_str(refused[i], NULL));
    printf("  test_reg_param_exp PASSED (%zu answers, %zu refused)\n", sizeof exact / sizeof exact[0], sizeof refused / sizeof refused[0]);
}

// a random polynomial in x of degree <= max with coefficients 0, ±1, ±2, a, b, a + b
static MPoly random_kx(int max) {
    MPoly p = mv_zero();
    for (int k = 0; k <= max; k++) {
        static const char* PICKS[] = { "0", "1", "-2", "a", "b", "a+b", "2", "-1" };
        Expr* c = parse_input(PICKS[rnd(0, 7)]);
        PFrac f;
        const char* why = NULL;
        assert(param_to_pfrac(c, &f, &why));
        MPoly t = mv_times_power(&f.num, 'x', k), sum = mv_add(&p, &t, 1);
        mv_free(&t); mv_free(&p); pq_free(&f); free_expr(c);
        p = sum;
    }
    return p;
}

// one elementary exp integrand: r·exp(w) with r = y' + w'·y for random y = P/L^k and w; its answer checked by the
// derivative at random a, b; 1 when compared
static int param_exp_trial(void) {
    MPoly w = random_kx((int)rnd(1, 2)), p = random_kx((int)rnd(0, 3)), l = random_kx(1), lk = mv_pow(&l, (unsigned)rnd(0, 2));
    PFrac y, wf = pq_from_mp(w), dw = pq_derivative(&wf, 'x');
    int compared = 0;
    bool made = pq_make(p, lk, &y);                              // takes p and lk
    if (mv_degree(&wf.num, 'x') < 1 || !made) { if (made) pq_free(&y); pq_free(&wf); pq_free(&dw); mv_free(&l); return 0; }
    PFrac dy = pq_derivative(&y, 'x'), wy = pq_mul(&dw, &y), r = pq_add(&dy, &wy, 1);
    PFrac* heap = malloc(sizeof(PFrac));
    *heap = r;
    Expr* e = create_mul(create_pfrac(heap), create_exp(param_expr(pq_copy(&wf))));
    ParamIntegral res;
    if (!pq_is_zero(heap)) {
        bool ok = integrate_params(e, NULL, &res);
        if (!ok) { char* es = expr_to_string(e); fprintf(stderr, "    exp integral refused for %s: %s\n", es, res.reason); assert(0); }
        Rational v[MP_VARS];
        for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
        mpq_set_si(v[0].val, rnd(-3, 3), 1); mpq_set_si(v[1].val, rnd(-3, 3), 1);
        compared = specialized_agrees(e, &res, v) > 0;
        for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
        free_param_integral(&res);
    }
    free_expr(e);
    pq_free(&y); pq_free(&wf); pq_free(&dw); pq_free(&dy); pq_free(&wy); mv_free(&l);
    return compared;
}

static void test_prop_param_exp(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x2545f4914f6cdd1dULL;
    int checked = 0;
    for (int i = 0; i < TRIALS; i++) checked += param_exp_trial();
    rng_state = outer;
    assert(checked >= TRIALS / 3);
    printf("  test_prop_param_exp PASSED (%d of %d answers checked by their derivative)\n", checked, TRIALS);
}

// ln with parameters: exact answers (Liouville's levels), a log of a constant, refusals
static void test_reg_param_log(void) {
    const char* exact[][2] = {
        { "ln(a*x+b)", "x * ln(abs(a*x + b)) - x + b * ln(abs(a*x + b)) / a\nprovided a != 0\nif a = 0: x * ln(abs(b))" },
        { "x*ln(x^2+a)", "1/2x^2 * ln(abs(x^2 + a)) - 1/2x^2 + 1/2*a * ln(abs(x^2 + a))" },
        { "ln(a*x)/x", "1/2 * ln(abs(a*x))^2" },                               // the top level's constant
        { "ln(b)*x", "1/2x^2 * ln(abs(b))" },                                   // a constant log
        { "(a+b*x)*ln(x)", "(1/2*b*x^2 + a*x) * ln(abs(x)) - 1/4*b*x^2 - a*x" },
    };
    for (size_t i = 0; i < sizeof exact / sizeof exact[0]; i++) expect_str(param_integral_str(exact[i][0], NULL), exact[i][1]);
    const char* refused[] = { "ln(x)/(a+b*x)", "ln(x)*ln(x+a)", "1/ln(a*x)", "ln(a*x)*exp(x)" };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) assert(!param_integral_str(refused[i], NULL));
    printf("  test_reg_param_log PASSED (%zu answers, %zu refused)\n", sizeof exact / sizeof exact[0], sizeof refused / sizeof refused[0]);
}

// one elementary log integrand: Σ a_k·ln(u)^k with a_k = b_k' + (k+1)·b_(k+1)·η for random b_1 = P/L, b_2 a constant,
// plus a random polynomial a_0; its answer checked by the derivative at random a, b; 1 when compared
static int param_log_trial(void) {
    MPoly u = random_kx((int)rnd(1, 2)), p = random_kx((int)rnd(0, 2)), l = random_kx(1), c = random_kx(0), p0 = random_kx(2);
    PFrac uf = pq_from_mp(u), b1, b2 = pq_from_mp(c), a0 = pq_from_mp(p0), du = pq_derivative(&uf, 'x'), eta;
    bool made = pq_make(p, l, &b1);
    int compared = 0;
    if (!made || !pq_has_x(&uf) || !pq_div(&du, &uf, &eta)) { if (made) pq_free(&b1); pq_free(&uf); pq_free(&b2); pq_free(&a0); pq_free(&du); return 0; }
    PFrac two = pq_const_si(2), db1 = pq_derivative(&b1, 'x'), b2e = pq_mul(&b2, &eta), a1 = pq_mul(&two, &b2e), b1e = pq_mul(&b1, &eta);
    PFrac a1s = pq_add(&db1, &a1, 1), a0s = pq_add(&a0, &b1e, 1);         // a_0 + b_1·η keeps ∫ (a_0 + b_1·η − b_1·η) rational
    PFrac* coeffs[2] = { malloc(sizeof(PFrac)), malloc(sizeof(PFrac)) };
    *coeffs[0] = a0s; *coeffs[1] = a1s;
    Expr* theta = create_ln(param_expr(pq_copy(&uf)));
    Expr* e = create_add(create_pfrac(coeffs[0]), create_mul(create_pfrac(coeffs[1]), theta));
    ParamIntegral res;
    if (!integrate_params(e, NULL, &res)) { char* es = expr_to_string(e); fprintf(stderr, "    log integral refused for %s: %s\n", es, res.reason); assert(0); }
    Rational v[MP_VARS];
    for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
    mpq_set_si(v[0].val, rnd(-3, 3), 1); mpq_set_si(v[1].val, rnd(-3, 3), 1);
    compared = specialized_agrees(e, &res, v) > 0;
    for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
    free_param_integral(&res); free_expr(e);
    pq_free(&uf); pq_free(&b1); pq_free(&b2); pq_free(&a0); pq_free(&du); pq_free(&eta);
    pq_free(&two); pq_free(&db1); pq_free(&b2e); pq_free(&a1); pq_free(&b1e);
    return compared;
}

static void test_prop_param_log(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x6a09e667f3bcc909ULL;
    int checked = 0;
    for (int i = 0; i < TRIALS; i++) checked += param_log_trial();
    rng_state = outer;
    assert(checked >= TRIALS / 3);
    printf("  test_prop_param_log PASSED (%d of %d answers checked by their derivative)\n", checked, TRIALS);
}

// sin and cos with parameters (complex exponentials, conjugate pairs written back in real form)
static void test_reg_param_trig(void) {
    const char* exact[][2] = {
        { "x*sin(a*x)", "-x / a * cos(a*x) + 1 / a^2 * sin(a*x)\nprovided a != 0\nif a = 0: 0" },
        { "exp(a*x)*sin(b*x)", "(-b / (a^2 + b^2) * cos(b*x) + a / (a^2 + b^2) * sin(b*x)) * exp(a*x)\nprovided a^2 + b^2 != 0" },
        { "sin(a*x)^3", "1 / (12*a) * cos(3*a*x) - 3 / (4*a) * cos(a*x)\nprovided a != 0\nif a = 0: 0" },
        { "cos(a)*x", "1/2x^2 * cos(a)" },                                     // a constant factor
    };
    for (size_t i = 0; i < sizeof exact / sizeof exact[0]; i++) expect_str(param_integral_str(exact[i][0], NULL), exact[i][1]);
    const char* refused[] = { "exp(x)*sin(a*x)/x", "x*tan(a*x)", "sin(a/x)", "sin(a*x)*ln(x)" };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) assert(!param_integral_str(refused[i], NULL));
    printf("  test_reg_param_trig PASSED (%zu answers, %zu refused)\n", sizeof exact / sizeof exact[0], sizeof refused / sizeof refused[0]);
}

// c·f for an expression f, c in K(x) (copied)
static Expr* pfrac_times(const PFrac* c, Expr* f) {
    PFrac* heap = malloc(sizeof(PFrac));
    *heap = pq_copy(c);
    return create_mul(create_pfrac(heap), f);
}

// one elementary trig integrand: d/dx (exp(E)·(P·sin F + Q·cos F)) = exp(E)·((P' − Q·F' + E'·P)·sin F + (Q' + P·F' + E'·Q)·cos F)
// for random P = p/L, Q and polynomials E, F; its answer checked by the derivative at random a, b; 1 when compared
static int param_trig_trial(void) {
    MPoly fp = random_kx((int)rnd(1, 2)), ep = random_kx((int)rnd(0, 1)), pp = random_kx((int)rnd(0, 2)), l = random_kx(1), qp = random_kx((int)rnd(0, 2));
    PFrac F = pq_from_mp(fp), E = pq_from_mp(ep), P, Q = pq_from_mp(qp);
    bool made = pq_make(pp, l, &P);
    if (!made || !pq_has_x(&F)) { if (made) pq_free(&P); pq_free(&F); pq_free(&E); pq_free(&Q); return 0; }
    PFrac dF = pq_derivative(&F, 'x'), dE = pq_derivative(&E, 'x'), dP = pq_derivative(&P, 'x'), dQ = pq_derivative(&Q, 'x');
    PFrac qf = pq_mul(&Q, &dF), ep_ = pq_mul(&dE, &P), pf = pq_mul(&P, &dF), eq = pq_mul(&dE, &Q);
    PFrac s1 = pq_add(&dP, &qf, -1), sin_c = pq_add(&s1, &ep_, 1), c1 = pq_add(&dQ, &pf, 1), cos_c = pq_add(&c1, &eq, 1);
    Expr* body = create_add(pfrac_times(&sin_c, create_sin(param_expr(pq_copy(&F)))), pfrac_times(&cos_c, create_cos(param_expr(pq_copy(&F)))));
    Expr* e = pq_is_zero(&E) ? body : create_mul(body, create_exp(param_expr(pq_copy(&E))));
    ParamIntegral res;
    int compared = 0;
    if (!integrate_params(e, NULL, &res)) { char* es = expr_to_string(e); fprintf(stderr, "    trig integral refused for %s: %s\n", es, res.reason); assert(0); }
    Rational v[MP_VARS];
    for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
    mpq_set_si(v[0].val, rnd(-3, 3), 1); mpq_set_si(v[1].val, rnd(-3, 3), 1);
    compared = specialized_agrees(e, &res, v) > 0;
    for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
    free_param_integral(&res); free_expr(e);
    PFrac* all[] = { &F, &E, &P, &Q, &dF, &dE, &dP, &dQ, &qf, &ep_, &pf, &eq, &s1, &sin_c, &c1, &cos_c };
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) pq_free(all[i]);
    return compared;
}

static void test_prop_param_trig(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0xbb67ae8584caa73bULL;
    int checked = 0;
    for (int i = 0; i < TRIALS; i++) checked += param_trig_trial();
    rng_state = outer;
    assert(checked >= TRIALS / 3);
    printf("  test_prop_param_trig PASSED (%d of %d answers checked by their derivative)\n", checked, TRIALS);
}

// exp, sin and cos in denominators with parameters: t = exp(H), tan(H) or tan(H/2), then the rational integral
static void test_reg_param_subst(void) {
    const char* exact[][2] = {
        { "1/cos(c+d*x)^2", "1 / d * tan(d*x + c)\nprovided d != 0" },
        { "1/(a+b*exp(c+d*x))", "-ln(abs(b * exp(d*x + c) + a)) / (a*d) + (d*x + c) / (a*d)\nprovided a != 0, d != 0\n"
                                "if a = 0 and b != 0 and d != 0: -1 / (b*d) * exp(-d*x - c)\nif a = 0 and d = 0 and b != 0: x / b * exp(-c)" },
        { "(a+b*tan(c+d*x))^2", "b^2 / d * tan(d*x + c) + a*b * ln(abs(tan(d*x + c)^2 + 1)) / d + (a^2 - b^2) * (d*x + c) / d\nprovided d != 0" },
    };
    for (size_t i = 0; i < sizeof exact / sizeof exact[0]; i++) expect_str(param_integral_str(exact[i][0], NULL), exact[i][1]);
    char* cases = param_integral_str("1/(a+b*cos(c+d*x))", NULL);          // cases by a^2 - b^2, and a = b
    assert(cases && strstr(cases, "if a^2 - b^2 > 0: ") && strstr(cases, "if a = b and b != 0 and d != 0: "));
    free(cases);
    const char* refused[] = { "x/(a+b*cos(x))", "1/(a+b*cos(x)+sin(2*x+c))", "1/(exp(a*x)+sin(a*x))" };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) assert(!param_integral_str(refused[i], NULL));
    printf("  test_reg_param_subst PASSED (%zu answers, %zu refused)\n", sizeof exact / sizeof exact[0], sizeof refused / sizeof refused[0]);
}

// a random quotient (c·f(k·H) + ...)/(c + c·f(H)), f sin and cos or exp, H = (a + b*x) or (2*x + a)
static char* random_subst_integrand(bool trig) {
    static const char* ARGS[][2] = { { "(a+b*x)", "(2*(a+b*x))" }, { "(2*x+a)", "(4*x+2*a)" } };
    int family = (int)rnd(0, 1);
    StrBuf sb = sb_new();
    static const char* COEFFS[] = { "1", "2", "a", "b", "(a+b)", "(a-1)", "-3" };
    static const char* TRIG[] = { "sin", "cos" };
    sb_append(&sb, "(");
    for (int k = (int)rnd(1, 2), first = 1; k > 0; k--, first = 0)
        sb_appendf(&sb, "%s%s*%s(%s)", first ? "" : "+", COEFFS[rnd(0, 6)], trig ? TRIG[rnd(0, 1)] : "exp", ARGS[family][rnd(0, 1)]);
    sb_appendf(&sb, ")/(%s+%s*%s(%s))", COEFFS[rnd(0, 6)], COEFFS[rnd(0, 6)], trig ? TRIG[rnd(0, 1)] : "exp", ARGS[family][0]);
    return sb_finish(&sb);
}

static int param_subst_trial(bool trig) {
    char* text = random_subst_integrand(trig);
    Expr* e = parse_input(text);
    ParamIntegral r;
    int compared = 0;
    if (e && integrate_params(e, NULL, &r)) {
        Rational v[MP_VARS];
        for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
        mpq_set_si(v[0].val, rnd(-4, 4), 1); mpq_set_si(v[1].val, rnd(-4, 4), 1);
        compared = specialized_agrees(e, &r, v) > 0;
        for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
        free_param_integral(&r);
    }
    if (e) free_expr(e);
    free(text);
    return compared;
}

static void test_prop_param_subst(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x3c6ef372a54ff53aULL;
    int checked = 0;
    for (int i = 0; i < TRIALS; i++) checked += param_subst_trial(i % 2 == 0);
    rng_state = outer;
    assert(checked >= TRIALS / 4);
    printf("  test_prop_param_subst PASSED (%d of %d answers checked by their derivative)\n", checked, TRIALS);
}

// roots of a linear expression with parameters: u = L^(1/N)
static void test_reg_param_roots(void) {
    const char* exact[][2] = {
        { "x*sqrt(a+b*x)", "(2/5*b^2*x^2 + 2/15*a*b*x - 4/15*a^2) / b^2 * sqrt(b*x + a)\nprovided b != 0" },
        { "1/(x*sqrt(a+b*x))", "if a > 0: ln(abs((sqrt(b*x + a) - sqrt(a)) / (sqrt(b*x + a) + sqrt(a)))) / sqrt(a)\n"
                               "if a < 0: 2 * atan(sqrt(b*x + a) / sqrt(-a)) / sqrt(-a)\nprovided a != 0, b != 0\nif a = 0 and b != 0: -2 / sqrt(b*x)" },
        { "sin(a+b*sqrt(x))", "-2 * sqrt(x) / b * cos(a + b * sqrt(x)) + 2 / b^2 * sin(a + b * sqrt(x))\nprovided b != 0\nif b = 0: x * sin(a)" },
    };
    for (size_t i = 0; i < sizeof exact / sizeof exact[0]; i++) expect_str(param_integral_str(exact[i][0], NULL), exact[i][1]);
    const char* refused[] = { "sqrt(a+b*x+x^3)", "sqrt(a+b*x)*sin(c+d*x)" };   // a trinomial cubic, Fresnel (two linear roots: paramsqfree.c)
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) assert(!param_integral_str(refused[i], NULL));
    printf("  test_reg_param_roots PASSED (%zu answers, %zu refused)\n", sizeof exact / sizeof exact[0], sizeof refused / sizeof refused[0]);
}

// a random algebraic integrand in one linear root: P·L^(k/N), sometimes over another linear factor
static char* random_root_integrand(void) {
    static const char* COEFFS[] = { "1", "2", "a", "b", "(a+b)", "(a-1)", "-3" };
    static const char* LINES[] = { "(a+b*x)", "(b*x-a)", "(2+a*x)", "(a*x)" };
    static const char* POWERS[] = { "(1/2)", "(-1/2)", "(3/2)", "(-3/2)", "(1/3)", "(2/3)" };
    StrBuf sb = sb_new();
    sb_appendf(&sb, "(%s*x^%ld+%s)*%s^%s", COEFFS[rnd(0, 6)], rnd(0, 3), COEFFS[rnd(0, 6)], LINES[rnd(0, 3)], POWERS[rnd(0, 5)]);
    if (rnd(0, 2) == 0) sb_appendf(&sb, "/(x+%s)", COEFFS[rnd(0, 6)]);
    return sb_finish(&sb);
}

static int param_root_trial(void) {
    char* text = random_root_integrand();
    Expr* e = parse_input(text);
    ParamIntegral r;
    int compared = 0;
    if (e && integrate_params(e, NULL, &r)) {
        Rational v[MP_VARS];
        for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
        mpq_set_si(v[0].val, rnd(-4, 4), 1); mpq_set_si(v[1].val, rnd(-4, 4), 1);
        compared = specialized_agrees(e, &r, v) > 0;
        for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
        free_param_integral(&r);
    }
    if (e) free_expr(e);
    free(text);
    return compared;
}

static void test_prop_param_roots(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0xa54ff53a5f1d36f1ULL;
    int checked = 0;
    for (int i = 0; i < TRIALS; i++) checked += param_root_trial();
    rng_state = outer;
    assert(checked >= TRIALS / 4);
    printf("  test_prop_param_roots PASSED (%d of %d answers checked by their derivative)\n", checked, TRIALS);
}

// square roots of a quadratic with parameters: Euler's substitutions, cases by the signs of α and δ
static void test_reg_param_quadratic_roots(void) {
    expect_str(param_integral_str("1/sqrt(x^2+a)", NULL), "ln(abs(sqrt(x^2 + a) + x))\nprovided a != 0");   // Q a square at a = 0
    expect_str(param_integral_str("1/sqrt(a+b*x^2)", NULL),                // tidied: E2's atan as asin
               "if b > 0: ln(abs(sqrt(b*x^2 + a) + sqrt(b) * x)) / sqrt(b)\nif b < 0 and a > 0: asin(sqrt(-b) * x / sqrt(a)) / sqrt(-b)\nprovided a*b != 0");
    expect_str(param_integral_str("x^3*sqrt(a+b*x^2)", NULL),              // reduced: purely algebraic, one case
               "(3*b^2*x^4 + a*b*x^2 - 2*a^2) / (15*b^2) * sqrt(b*x^2 + a)\nprovided a*b != 0");
    char* split = param_integral_str("sqrt(a+b*x^2)", NULL);              // b > 0 by E1; b < 0 needs a > 0 (E2)
    assert(split && strstr(split, "if b > 0: ") && strstr(split, "if b < 0 and a > 0: ") && !strstr(split, "a < 0"));
    free(split);
    char* shifted = param_integral_str("1/sqrt(a+b*x+c*x^2)", NULL);       // completing the square first
    assert(shifted && strstr(shifted, "if c > 0: ") && strstr(shifted, "sqrt(c*x^2 + b*x + a)"));
    free(shifted);
    expect_str(param_integral_str("sqrt(b*x+c*x^2)/x^6", NULL),           // poles at a branch point: no log part
               "(32*c^4*x^4 - 16*b*c^3*x^3 + 12*b^2*c^2*x^2 - 10*b^3*c*x - 70*b^4) / (315*b^4*x^5) * sqrt(c*x^2 + b*x)\nprovided b != 0\nif b = 0: -sqrt(c*x^2) / x * 1/4 / x^4");
    char* seventh = param_integral_str("(a+b*x+c*x^2)^(3/2)/(d+z*x)^7", NULL); // reduced to one simple pole (was 10 s and more)
    assert(seventh && strstr(seventh, "if c > 0") && strstr(seventh, "sqrt(c*x^2 + b*x + a)"));
    free(seventh);
    char* even = param_integral_str("1/((1+x^2)*sqrt(a+b*x^2))", NULL);   // w = x/sqrt(Q): an even quadratic, not a quartic
    assert(even && strstr(even, "if a - b > 0: atan((a - b) * x / sqrt(b*x^2 + a) / sqrt(a - b)) / sqrt(a - b)\n"));
    free(even);
    char* odd = param_integral_str("x^3*sqrt(a+b*x^2)/(1+x^2)", NULL);     // s = sqrt(Q)
    assert(odd && strstr(odd, "if a - b < 0: ") && strstr(odd, "atan(sqrt(b*x^2 + a) / sqrt(b - a))"));
    free(odd);
    char* tangent = param_integral_str("tan(x)^3*sqrt(a+b*tan(x)^2)", NULL);   // t = tan(x), then s
    assert(tangent && strstr(tangent, "sqrt(b * tan(x)^2 + a)"));
    free(tangent);
    char* exponential = param_integral_str("sqrt(a+b*exp(x))", NULL);      // t = exp(x), then u = sqrt(a + b·t)
    assert(exponential && strstr(exponential, "if a > 0: 2 * sqrt(b * exp(x) + a)"));
    free(exponential);
    char* half = param_integral_str("1/sqrt(1/4-c*x^2)", NULL);            // sqrt(γ) = 1/2 folded: 2 * sqrt(c) * x
    assert(half && strstr(half, "if c > 0: asin(2 * sqrt(c) * x) / sqrt(c)\n"));
    free(half);
    Rational h = rat_from_si(1, 2);                                       // x / (1/2), never x / 1/2 (= x/2 read back)
    Expr* over_half = create_div(create_var("x"), create_const_rat(&h));
    char* printed = expr_to_string(over_half);
    expect_str(printed, "x / (1/2)");
    free_expr(over_half); rat_clear(&h);
    assert(!param_integral_str("sqrt(a+b*x^2)*sqrt(c+x)", NULL));
    assert(!param_integral_str("sqrt(a+b*x+x^3)", NULL));
    expect_str(param_integral_str("sqrt(b*x^2)", NULL),                     // Euler degenerates; normalized: ±sqrt(b)·x
               "sqrt(b*x^2) / x * 1/2x^2");
    printf("  test_reg_param_quadratic_roots PASSED (13 answers, 2 refused, 1 printed)\n");
}

// a random integrand in one square root of a quadratic: P·Q^(k/2), sometimes over a power of a linear factor
static char* random_quadratic_root_integrand(void) {
    static const char* COEFFS[] = { "1", "2", "a", "b", "(a+b)", "(a-1)", "-3" };
    static const char* QUADS[] = { "(a+b*x^2)", "(x^2+a)", "(a+b*x+x^2)", "(b*x^2+2*x+a)", "(a-x^2)", "(1+a*x+b*x^2)", "(a*x+b*x^2)", "(a^2-b^2*x^2)" };
    static const char* POWERS[] = { "(1/2)", "(-1/2)", "(3/2)", "(-3/2)" };
    StrBuf sb = sb_new();
    long quad = rnd(0, 7);
    bool even = quad == 0 || quad == 1 || quad == 4 || quad == 7;                       // no x term
    sb_appendf(&sb, "(%s*x^%ld+%s)*%s^%s", COEFFS[rnd(0, 6)], rnd(0, 2), COEFFS[rnd(0, 6)], QUADS[quad], POWERS[rnd(0, 3)]);
    if (rnd(0, 2) == 0) sb_appendf(&sb, "/(x+%s)^%ld", COEFFS[rnd(0, 6)], rnd(1, 3));   // repeated poles: the reduction
    else if (rnd(0, 3) == 0) sb_appendf(&sb, "/x^%ld", rnd(1, 3));                     // at a branch point of (a*x+b*x^2)
    else if (even && rnd(0, 1) == 0) sb_appendf(&sb, "/(x^2+%s)", COEFFS[rnd(0, 6)]);   // another even quadratic: s or w
                                                                                        // (with an x term it falls to Euler's
                                                                                        // slow quartics: the multivariate gcd)
    return sb_finish(&sb);
}

static int param_quadratic_root_trial(void) {
    char* text = random_quadratic_root_integrand();
    Expr* e = parse_input(text);
    ParamIntegral r;
    int compared = 0;
    if (e && integrate_params(e, NULL, &r)) {
        Rational v[MP_VARS];
        for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
        mpq_set_si(v[0].val, rnd(-4, 4), 1); mpq_set_si(v[1].val, rnd(-4, 4), 1);
        compared = specialized_agrees(e, &r, v) > 0;
        for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
        free_param_integral(&r);
    }
    if (e) free_expr(e);
    free(text);
    return compared;
}

static void test_prop_param_quadratic_roots(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x510e527fade682d1ULL;
    int checked = 0;
    for (int i = 0; i < TRIALS / 2; i++) checked += param_quadratic_root_trial();   // half: Euler's integrals are the costly ones
    rng_state = outer;
    assert(checked >= TRIALS / 8);
    printf("  test_prop_param_quadratic_roots PASSED (%d of %d answers checked by their derivative)\n", checked, TRIALS / 2);
}

// one inverse function by parts: exact forms, and refusals that are not ours (polylogs, powers, two functions)
static void test_reg_param_inverse(void) {
    expect_str(param_integral_str("x*atan(a*x)", NULL), "1/2x^2 * atan(a*x) - 1/2*x / a + atan(a*x) / (2*a^2)\nprovided a != 0");
    expect_str(param_integral_str("acosh(c*x)", NULL), "x * acosh(c*x) - 1 / c * sqrt(c^2*x^2 - 1)\nprovided c != 0");
    expect_str(param_integral_str("atanh(c*x)/x^2", NULL),                // 1 − c²x² written (1 − cx)(1 + cx)
               "(-1) / (x) * atanh(c*x) + c * ln(abs(x)) - 1/2*c * ln(abs(c*x - 1)) - 1/2*c * ln(abs(c*x + 1))");
    expect_str(param_integral_str("sqrt(1-c^2*x^2)", NULL),               // E2's atan(t/c), c in K, as asin
               "1/2x * sqrt(-c^2*x^2 + 1) + 1/2 * asin(c * x) / c\nprovided c != 0");
    char* shifted = param_integral_str("x*acos(a+b*x)", NULL);            // asin's argument canonical after the shift
    assert(shifted && strstr(shifted, "asin(b*x + a)"));
    free(shifted);
    char* signed_root = param_integral_str("1/sqrt(a^2-x^2)", NULL);      // sqrt(γ) = a may be negative: no asin(x/a)
    assert(signed_root && !strstr(signed_root, "asin"));
    free(signed_root);
    assert(!param_integral_str("atan(a*x)/x", NULL));                      // a polylog
    expect_str(param_integral_str("asin(c*x)^2", NULL),                   // u = asin(c·x), collected by powers of F
               "x * asin(c*x)^2 + 2 / c * sqrt(-c^2*x^2 + 1) * asin(c*x) - 2x\nprovided c != 0");
    expect_str(param_integral_str("asin(c*x)^2/sqrt(1-c^2*x^2)", NULL),   // the root cancels with dx in x-space
               "1/3 / c * asin(c*x)^3\nprovided c != 0");
    expect_str(param_integral_str("asinh(c*x)^2", NULL),                  // exp(±u) back through c·x + sqrt(R)
               "x * asinh(c*x)^2 - 2 / c * sqrt(c^2*x^2 + 1) * asinh(c*x) + 2x\nprovided c != 0");
    expect_str(param_integral_str("exp(2*atanh(a*x))*x^2", NULL),          // exp(2·atanh(a·x)) = (1 + a·x)/(1 − a·x)
               "(-1/3*a^2*x^3 - a*x^2 - 2*x) / a^2 - 2 * ln(abs(a*x - 1)) / a^3\nprovided a != 0");
    char* odd = param_integral_str("exp(atanh(a*x))/(c-a^2*c*x^2)^5", NULL);   // odd: sqrt(1 − a²x²)/(1 − a·x)
    assert(odd && strstr(odd, "provided a != 0, c != 0"));
    free(odd);
    char* sinh = param_integral_str("x^3*exp(asinh(a+b*x))", NULL);        // (L + sqrt(L² + 1))^k
    assert(sinh && strstr(sinh, "sqrt(b^2*x^2 + 2*a*b*x + a^2 + 1)"));
    free(sinh);
    char* cofactor = param_integral_str("asin(c*x)^2*sqrt(d-c^2*d*x^2)", NULL);   // sqrt(d − c²d·x²) over 1 − c²x²
    assert(cofactor && strstr(cofactor, "sqrt(-c^2*d*x^2 + d) / sqrt(-c^2*x^2 + 1) * (1/6 / c * asin(c*x)^3"));
    free(cofactor);
    expect_str(param_integral_str("x*sqrt(c-a^2*c*x^2)/sqrt(1-a^2*x^2)", NULL),   // proportional radicands merged
               "sqrt(-a^2*c*x^2 + c) / sqrt(-a^2*x^2 + 1) * 1/2x^2\nprovided a != 0\nif a = 0: sqrt(c) * 1/2x^2");
    char* cosh = param_integral_str("x*exp(acosh(a+b*x))", NULL);         // the branch kept: sqrt(L − 1)·sqrt(L + 1)
    assert(cosh && strstr(cosh, "sqrt(b*x + a - 1) * sqrt(b*x + a + 1)"));
    free(cosh);
    assert(!param_integral_str("x/asin(c*x)", NULL));                      // Si/Ci
    assert(!param_integral_str("atan(a*x)^2", NULL));
    assert(!param_integral_str("asin(a*x)*acos(a*x)", NULL));
    printf("  test_reg_param_inverse PASSED (15 answers, 4 refused)\n");
}

// a random integrand P·F(L)^k: F an inverse function, P a small polynomial, L linear, k = 1 .. 3, sometimes over x^j
static char* random_inverse_integrand(void) {
    static const char* FUNCS[] = { "asin", "acos", "atan", "asinh", "acosh", "atanh" };
    static const char* ARGS[] = { "a*x", "(a*x+b)", "(x+a)", "(2*x+b)" };
    static const char* COEFFS[] = { "1", "2", "a", "b", "(a+b)", "-3" };
    StrBuf sb = sb_new();
    long form = rnd(0, 3), f = rnd(0, 5);
    if (form == 3) {                                                       // exp(k·atanh or asinh): algebraic
        static const char* EXPF[] = { "atanh", "asinh" };
        sb_appendf(&sb, "(%s*x^%ld+%s)*exp(%ld*%s(%s))", COEFFS[rnd(0, 5)], rnd(0, 2), COEFFS[rnd(0, 5)], rnd(1, 3), EXPF[rnd(0, 1)], ARGS[rnd(0, 3)]);
        return sb_finish(&sb);
    }
    bool cofactor = form == 2 && f != 2 && f != 5;                         // b·R(a·x)^(k/2), R = 1 − L², 1 + L², L² − 1
    sb_appendf(&sb, "(%s*x^%ld+%s)*%s(%s)^%ld", COEFFS[rnd(0, 5)], rnd(0, 3), COEFFS[rnd(0, 5)], FUNCS[f], cofactor ? "a*x" : ARGS[rnd(0, 3)], rnd(1, 3));
    if (cofactor) {
        static const char* R[] = { "(b-b*a^2*x^2)", "(b-b*a^2*x^2)", "", "(b+b*a^2*x^2)", "(b*a^2*x^2-b)" };
        sb_appendf(&sb, "*%s^(%ld/2)", R[f], 2 * rnd(0, 1) + 1);
    }
    if (rnd(0, 3) == 0) sb_appendf(&sb, "/x^%ld", rnd(2, 3));
    return sb_finish(&sb);
}

static int param_inverse_trial(void) {
    char* text = random_inverse_integrand();
    Expr* e = parse_input(text);
    ParamIntegral r;
    int compared = 0;
    if (e && integrate_params(e, NULL, &r)) {
        Rational v[MP_VARS];
        for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
        mpq_set_si(v[0].val, rnd(-4, 4), 1); mpq_set_si(v[1].val, rnd(-4, 4), 1);
        compared = specialized_agrees(e, &r, v) > 0;
        for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
        free_param_integral(&r);
    }
    if (e) free_expr(e);
    free(text);
    return compared;
}

// odd powers of sin or cos times a root of a + b·sin or cos (u = sin or cos), repeated special lines dropped, and
// cases with one answer merged
static void test_reg_param_trig_odd(void) {
    char* up = param_integral_str("cos(x)^5/(a+b*sin(x))^(3/2)", NULL);    // u = sin x, then a linear root
    assert(up && !strstr(up, "if ") && strstr(up, "sqrt(b * sin(x) + a)"));
    free(up);
    char* down = param_integral_str("sin(x)^3*sqrt(a+b*cos(x))", NULL);     // u = cos x
    assert(down && strstr(down, "sqrt(b * cos(x) + a)"));
    free(down);
    char* lines = param_integral_str("x^2/((a+b*x)*(c+d*x))", NULL);       // b = 0, d = 0 reached twice: printed once
    assert(lines && strstr(lines, "if b = 0 and d = 0 and a != 0 and c != 0: ") && !strstr(lines, "if d = 0 and b = 0"));
    free(lines);
    ParamIntegral r = { 0 };                                               // b > 0 and b < 0 with one answer: one case
    r.n_cases = 2;
    r.cases = malloc(2 * sizeof(ParamCase));
    for (int i = 0; i < 2; i++) {
        r.cases[i].signs = malloc(sizeof(ParamSign));
        r.cases[i].signs[0] = (ParamSign){ mv_var('b'), i ? -1 : 1 };
        r.cases[i].n_signs = 1;
        r.cases[i].answer = create_var("x");
    }
    merge_equal_cases(&r);
    assert(r.n_cases == 1 && r.cases[0].n_signs == 0 && r.n_nonzero == 1);
    free_param_integral(&r);
    printf("  test_reg_param_trig_odd PASSED (2 answers, 1 line dropped, 1 merge)\n");
}

// a random P·sin^k or cos^k (k odd) times (a + b·cos or sin)^(j/2): u = the other function
static char* random_trig_odd_integrand(void) {
    static const char* COEFFS[] = { "1", "2", "a", "b", "(a+b)", "-3" };
    static const char* POWERS[] = { "(1/2)", "(-1/2)", "(3/2)", "(-3/2)" };
    bool sine = rnd(0, 1);
    StrBuf sb = sb_new();
    sb_appendf(&sb, "%s*%s(x)^%ld*(%s+%s*%s(x))^%s", COEFFS[rnd(0, 5)], sine ? "sin" : "cos", 2 * rnd(0, 2) + 1,
               COEFFS[rnd(0, 5)], COEFFS[rnd(0, 5)], sine ? "cos" : "sin", POWERS[rnd(0, 3)]);
    return sb_finish(&sb);
}

static void test_prop_param_trig_odd(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x1f83d9abfb41bd6bULL;
    int checked = 0;
    for (int i = 0; i < TRIALS / 2; i++) {
        char* text = random_trig_odd_integrand();
        Expr* e = parse_input(text);
        ParamIntegral r;
        if (e && integrate_params(e, NULL, &r)) {
            Rational v[MP_VARS];
            for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
            mpq_set_si(v[0].val, rnd(-4, 4), 1); mpq_set_si(v[1].val, rnd(-4, 4), 1);
            checked += specialized_agrees(e, &r, v) > 0;
            for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
            free_param_integral(&r);
        }
        if (e) free_expr(e);
        free(text);
    }
    rng_state = outer;
    assert(checked >= TRIALS / 8);
    printf("  test_prop_param_trig_odd PASSED (%d of %d answers checked by their derivative)\n", checked, TRIALS / 2);
}

// roots of constants times squares: sqrt(a + a·cos x) = (sqrt(B)/cos(x/2))·cos(x/2), the ratio locally constant
static void test_reg_param_half_angle(void) {
    expect_str(param_integral_str("sqrt(a+a*cos(x))", NULL), "sqrt(a + a * cos(x)) / cos(1/2x) * 2 * sin(1/2x)");
    char* both = param_integral_str("sqrt(a+a*sin(x))*sqrt(c-c*sin(x))", NULL);   // two roots: (1 + sin)(1 − sin) = cos²
    assert(both && strstr(both, "* sin(x)") && !strstr(both, "if "));
    free(both);
    char* square = param_integral_str("(a-a*sin(x)^2)^(3/2)", NULL);       // κ·(1 − sin²) = κ·cos²
    assert(square && strstr(square, "(sqrt(a - a * sin(x)^2) / cos(x))^3"));
    free(square);
    char* below = param_integral_str("1/sqrt(a+a*cos(x))", NULL);         // in a quotient: (sqrt(B)/w)^(-1)
    assert(below && strstr(below, "1/(sqrt(a + a * cos(x)) / cos(1/2x))"));
    free(below);
    assert(!param_integral_str("sqrt(a+b*cos(x))", NULL));                 // not a square: elliptic
    assert(!param_integral_str("1/(1+sqrt(a+a*cos(x)))", NULL));           // inside a sum: no constant ratio factors out
    printf("  test_reg_param_half_angle PASSED (4 answers, 2 refused)\n");
}

// a random trig polynomial times or over (κ·(1 ± sin or cos))^(k/2), k odd
static char* random_half_angle_integrand(void) {
    static const char* KAPPA[] = { "a", "b", "(a+b)", "2" };
    static const char* POWERS[] = { "(1/2)", "(-1/2)", "(3/2)", "(-3/2)", "(5/2)" };
    static const char* COFACTORS[] = { "1", "sin(x)", "cos(x)", "sin(x)^2", "(a+cos(x))", "cos(x)*sin(x)" };
    const char* trig = rnd(0, 1) ? "sin" : "cos";
    StrBuf sb = sb_new();
    const char* kappa = KAPPA[rnd(0, 3)];
    sb_appendf(&sb, "%s%s(%s%s%s*%s(x))^%s", COFACTORS[rnd(0, 5)], rnd(0, 1) ? "*" : "/", kappa, rnd(0, 1) ? "+" : "-", kappa, trig,
               POWERS[rnd(0, 4)]);                                         // "/": the root in a quotient (its exponent negated)
    return sb_finish(&sb);
}

static void test_prop_param_half_angle(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0xa54ff53a5f1d36f1ULL;
    int checked = 0;
    for (int i = 0; i < TRIALS / 2; i++) {
        char* text = random_half_angle_integrand();
        Expr* e = parse_input(text);
        ParamIntegral r;
        if (e && integrate_params(e, NULL, &r)) {
            Rational v[MP_VARS];
            for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
            mpq_set_si(v[0].val, rnd(1, 4), 1); mpq_set_si(v[1].val, rnd(1, 4), 1);   // κ > 0: real somewhere
            checked += specialized_agrees(e, &r, v) > 0;
            for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
            free_param_integral(&r);
        }
        if (e) free_expr(e);
        free(text);
    }
    rng_state = outer;
    assert(checked >= TRIALS / 8);
    printf("  test_prop_param_half_angle PASSED (%d of %d answers checked by their derivative)\n", checked, TRIALS / 2);
}

// several square roots normalized to one squarefree radicand of degree <= 2 (their ratio locally constant)
// u = (x + s)^n for a denominator the input does not split: x^(n−1)·G(x^n), after Tschirnhaus's shift for
// (d + z·x), the input's written factors kept as hints in u; even quartics without the x refused (they need factors)
static void test_reg_param_power_substitution(void) {
    char* odd = param_integral_str("x^3/(a+b*x^2+c*x^4)^2", NULL);          // u = x²: a quadratic in u
    assert(odd && strstr(odd, "if 4*a*c - b^2 > 0: ") && strstr(odd, "c * x^4 + b * x^2 + a"));
    free(odd);
    char* shift = param_integral_str("1/((d+z*x)*(a+b*(d+z*x)^2+c*(d+z*x)^4))", NULL);   // v = x + d/z, u = v²
    assert(shift && strstr(shift, "(x + d / z)"));
    free(shift);
    char* hints = param_integral_str("x^7/((d+z*x^2)*(a+b*x^2+c*x^4))", NULL);   // (d + z·u)(a + b·u + c·u²) split
    assert(hints && strstr(hints, "ln(abs(z * x^2 + d))"));
    free(hints);
    assert(!param_integral_str("1/(a+b*x+c*x^3)", NULL));                   // a general cubic: Cardano's roots needed
    printf("  test_reg_param_power_substitution PASSED (3 answers, 1 refused)\n");
}

// by parts with algebraic A and B: G = ∫ B one algebraic case, the rest A − G·F' through every route, a sum term by
// term when the router refuses it whole (the cases the cross product); x^k pulled out of fraction nodes for u = x^n
static void test_reg_param_algebraic_parts(void) {
    char* asin = param_integral_str("(a+b*asin(c*x))/(d-c^2*d*x^2)^(3/2)", NULL);
    assert(asin && strstr(asin, "asin(c * x)") && strstr(asin, "provided "));
    free(asin);
    char* acos = param_integral_str("acos(a*x)/(c+d*x^2)^(3/2)", NULL);     // the rest rational in u = x²
    assert(acos && strstr(acos, "acos(a * x)") && strstr(acos, "if d < 0: "));
    free(acos);
    char* special = param_integral_str("(a+b*x^2)^(1/3)/x", NULL);          // a = 0: (b·x²)^(1/3)/x, u = x²
    assert(special && strstr(special, "if a = 0 and b != 0: 3/2 * (b * x^2)^(1/3)"));
    free(special);
    char* square = param_integral_str("(a+b*asin(c*x))*(d-c^2*d*x^2)^(5/2)/x^2", NULL);   // G with asin: asin²
    assert(square && strstr(square, "asin(c * x)^2"));
    free(square);
    printf("  test_reg_param_algebraic_parts PASSED (4 answers)\n");
}

// inverse functions to powers by parts, one power at a time: G + C with C cancelling 1 ± g² (x·atan², no new atan),
// B_n = G' + κ·F' adding κ·F^(n+1)/(n+1) (∫ x/(1 − a²x²)² beside atanh²), the derivative dividing (u = atanh(a·x)),
// asin² by two algebraic cofactors; x⁴·atan² needs a polylogarithm
static void test_reg_param_inverse_powers(void) {
    char* atan2 = param_integral_str("x*atan(a*x)^2", NULL);
    assert(atan2 && strstr(atan2, "(1/2*a^2*x^2 + 1/2) / a^2 * atan(a * x)^2") && strstr(atan2, "ln(abs(a^2*x^2 + 1))"));
    free(atan2);
    char* kappa = param_integral_str("x*atanh(a*x)^2/(1-a^2*x^2)^2", NULL);
    assert(kappa && strstr(kappa, "- 1/4 / a^2 * atanh(a * x)^2"));
    free(kappa);
    char* divides = param_integral_str("1/((1-a^2*x^2)*atanh(a*x)^2)", NULL);
    assert(divides && strstr(divides, "-1 / (a * atanh(a * x))"));
    free(divides);
    char* asin2 = param_integral_str("asin(a*x)^2/x^3", NULL);
    assert(asin2 && strstr(asin2, "-1/2 / x^2 * asin(a * x)^2"));
    free(asin2);
    assert(!param_integral_str("x^4*atan(a*x)^2", NULL));
    printf("  test_reg_param_inverse_powers PASSED (4 answers, 1 refused)\n");
}

// atanh(tanh(H)) = H (tanh written with exp) before routing; ∫ B_n = G0 + κ·F(g) for asin .. acosh (∫ sqrt(1 − c²x²)/x²
// has asin(c·x), ∫ (1 + c²x²)^(3/2)/x² its log form ln|sqrt(1 + c²x²) + c·x| = asinh(c·x)) adds κ·F^(n+1)/(n+1); roots
// proportional to F's radicand merged onto it first
static void test_reg_param_inverse_compositions(void) {
    char* tanh = param_integral_str("atanh(((exp(a+b*x)-exp(-(a+b*x)))/(exp(a+b*x)+exp(-(a+b*x)))))/x^2", NULL);
    assert(tanh && strstr(tanh, "-a / x + b * ln(abs(x))"));
    free(tanh);
    char* asin = param_integral_str("(a+b*asin(c*x))*(d-c^2*d*x^2)^(1/2)/x^2", NULL);
    assert(asin && strstr(asin, "sqrt(-c^2*d*x^2 + d) / sqrt(-c^2*x^2 + 1) * (") && strstr(asin, "- 1/2*b*c * asin(c * x)^2"));
    free(asin);
    char* asinh = param_integral_str("(d+c^2*d*x^2)^(3/2)*(a+b*asinh(c*x))/x^2", NULL);
    assert(asinh && strstr(asinh, "3/4*b*c * asinh(c * x)^2"));
    free(asinh);
    printf("  test_reg_param_inverse_compositions PASSED (3 answers)\n");
}

// fractional powers: a root whose base has roots in it is kept in u = L^(1/N) (sqrt(a + b·x^(1/3)): sqrt(a + b·u));
// the derivative dividing with F^(p/q) (w = F^(1/q)), sqrt(F) too, roots proportional to F's radicand merged first
static void test_reg_param_fractional_powers(void) {
    char* nested = param_integral_str("sqrt(a+b*x^(1/3))", NULL);
    assert(nested && strstr(nested, "sqrt(b * x^(1/3) + a)") && !strstr(nested, "(x^(1/3))^3"));
    free(nested);
    char* asin = param_integral_str("asin(a*x)^(3/2)/(c-a^2*c*x^2)^(1/2)", NULL);
    assert(asin && strstr(asin, "2/5 / a * asin(a * x)^(5/2)"));
    free(asin);
    char* root = param_integral_str("1/(sqrt(c+a^2*c*x^2)*sqrt(asinh(a*x)))", NULL);
    assert(root && strstr(root, "2 / a * asinh(a * x)^(1/2)"));
    free(root);
    char* atan = param_integral_str("atan(a*x)^(5/2)/(c+a^2*c*x^2)", NULL);
    assert(atan && strstr(atan, "2/7 / (a*c) * atan(a * x)^(7/2)"));
    free(atan);
    printf("  test_reg_param_fractional_powers PASSED (4 answers)\n");
}

// powers B^V with a base in the parameters and x in the exponent: exp(V·ln B) with ln B a letter, put back as B^V and
// ln(B); conditions Σ k·ln Bᵢ ≠ 0 as Π Bᵢ^k ≠ 1, the special value ln b = 0 as b = 1, each case for B > 0; a base
// assumed negative refused
static void test_reg_param_symbolic_bases(void) {
    char* one = param_integral_str("a^x", NULL);
    assert(one && strstr(one, "if a > 0: 1 / ln(abs(a)) * a^(x)") && strstr(one, "provided a - 1 != 0") && strstr(one, "if a = 1: x"));
    free(one);
    char* two = param_integral_str("a^x*b^x", NULL);                        // ln a + ln b ≠ 0: a·b ≠ 1
    assert(two && strstr(two, "a > 0 and b > 0") && strstr(two, "provided a*b - 1 != 0") && !strstr(two, "if a = "));
    free(two);
    char* half = param_integral_str("sqrt(f^x)*(a+b*x)^2", NULL);           // sqrt(f^x) = f^(x/2)
    assert(half && strstr(half, "f^(1/2x)") && strstr(half, "16*b^2"));
    free(half);
    char* trig = param_integral_str("d^x*sin(x)", NULL);
    assert(trig && strstr(trig, "1 + ln(abs(d))^2"));
    free(trig);
    assert(!param_integral_str("a^x", "a < 0"));                             // not real
    printf("  test_reg_param_symbolic_bases PASSED (4 answers, 1 refused)\n");
}

// x outside exp, sin and cos (parameters): by parts with x outside as a letter X, G = ∫ h(X, x), ∫ f = G(x, x) −
// ∫ G_X(x, x), the rest back through the router (a second round for x²); u^0 = 1 retried after a refusal; u = x² with
// x^(1−1) written at once; a·x·cos − sin in a denominator refused
static void test_reg_param_x_by_parts(void) {
    char* sech = param_integral_str("x*(2/(exp(a+b*x)+exp(-(a+b*x))))^2", NULL);
    assert(sech && strstr(sech, "-2x / (b * (exp(b*x + a)^2 + 1))") && strstr(sech, "ln(abs(exp(b*x + a)^2 + 1)) / b^2"));
    free(sech);
    char* twice = param_integral_str("x^2*(2/(exp(a+b*x)+exp(-(a+b*x))))^3*((exp(a+b*x)-exp(-(a+b*x)))/2)", NULL);
    assert(twice && strstr(twice, "-2x^2 * exp(b*x + a)^2") && strstr(twice, "/ b^3"));
    free(twice);
    char* zero = param_integral_str("x^0*(2/(exp(a+b*x)+exp(-(a+b*x))))*((exp(a+b*x)-exp(-(a+b*x)))/2)", NULL);
    assert(zero && strstr(zero, "ln(abs(exp(b*x + a)^2 + 1)) / b"));
    free(zero);
    char* square = param_integral_str("x*(a+b*tan(c+d*x^2))^2", NULL);
    assert(square && strstr(square, "tan(d * x^2 + c)"));
    free(square);
    char* scaled = param_integral_str("x*sin(a*x)/(a*x*cos(a*x)-sin(a*x))^2", NULL);   // t = a·x: letter-free (paramletters.c)
    assert(scaled && strstr(scaled, "tan(1/2 * a*x)") && strstr(scaled, "provided a != 0"));
    free(scaled);
    printf("  test_reg_param_x_by_parts PASSED (5 answers)\n");
}

// hyperbolic functions (written with exp) under a root, odd in sinh or cosh: u = sinh H or cosh H with z² = u² ± 1
// eliminated as for sin and cos, after the exp route refuses; u put back as (exp(H) ± exp(−H))/2
static void test_reg_param_hyperbolic_roots(void) {
    char* sinh = param_integral_str("((exp(z + f*x)+exp(-(z + f*x)))/2)/(a + b*((exp(z + f*x)-exp(-(z + f*x)))/2)^2)^(3/2)", NULL);
    assert(sinh && strstr(sinh, "(exp(f*x + z) - exp(-(f*x + z))) / 2") && strstr(sinh, "sqrt(b * ((exp(f*x + z) - exp(-(f*x + z))) / 2)^2 + a)"));
    free(sinh);
    char* cosh = param_integral_str("((exp(z + f*x)-exp(-(z + f*x)))/2)*sqrt(a + b*((exp(z + f*x)-exp(-(z + f*x)))/2)^2)", NULL);
    assert(cosh && strstr(cosh, "if b > 0: ") && strstr(cosh, "asin("));
    free(cosh);
    assert(!param_integral_str("sqrt(a + b*((exp(x)-exp(-(x)))/2)^2)", NULL));   // even in both: elliptic
    printf("  test_reg_param_hyperbolic_roots PASSED (2 answers, 1 refused)\n");
}

// Chebyshev's second case with parameters: x^m·(a + b·x^n)^p with (m + 1)/n + p an integer, by
// t = ((a + b·x^n)/x^n)^(1/N), put back as Σ A(x)·(a + b·x^n)^(e/N); roots (c·x)^r scaled to w = c·x first
static void test_reg_param_chebyshev(void) {
    char* cube = param_integral_str("(a + b*x^3)^(2/3)/x^6", NULL);
    assert(cube && strstr(cube, "(-1/5*b*x^3 - 1/5*a) / (a*x^5) * (b*x^3 + a)^(2/3)"));
    free(cube);
    char* fourth = param_integral_str("1/(x^2*(a+b*x^4)^(3/4))", NULL);
    assert(fourth && strstr(fourth, "-1 / (a*x) * (b*x^4 + a)^(1/4)"));
    free(fourth);
    char* scaled = param_integral_str("(a + b*x^2)^(1/3)/(c*x)^(11/3)", NULL);   // w = c·x
    assert(scaled && strstr(scaled, "(c * x)^(1/3) * (b*x^2 + a)^(1/3)") && strncmp(scaled, "if ", 3) != 0);   // no sign cases
    free(scaled);
    assert(!param_integral_str("x^2*(a+b*x^4)^(1/3)", NULL));                // neither of Chebyshev's cases
    printf("  test_reg_param_chebyshev PASSED (3 answers, 1 refused)\n");
}

// no roots: u = cos H or sin H first for integrands odd in the other function (the shorter of the two, and of the t
// routes), u² − 1 put back as −sin² or −cos²; the divisors' images in u as hints (a binomial or an even quartic in u)
static void test_reg_param_odd_in_u(void) {
    char* quartic = param_integral_str("sin(x)^5/(a - b*sin(x)^4)", NULL);          // u = cos: an even quartic
    assert(quartic && strstr(quartic, "1 / b * cos(x)") && strstr(quartic, "sqrt(1 + sqrt(a / b))"));
    free(quartic);
    char* cubic = param_integral_str("1/(cos(x)*(a + b*sin(x)^3))", NULL);          // u = sin, split along a + b·u³
    assert(cubic && strstr(cubic, "ln(abs(sin(x) + 1))") && strstr(cubic, "(a / b)^(1/3)"));
    free(cubic);
    assert(!param_integral_str("1/(a + b*cos(x)^6)", NULL));                         // even: degree 6 in tan
    expect_str(param_integral_str("1/tan(a+b*x)", NULL), "ln(abs(sin(b*x + a))) / b\nprovided b != 0");   // u first
    char* odd = param_integral_str("cos(x)/(a^2 - b^2*sin(x)^2)", NULL);            // not tan(x/2): u = sin x
    assert(odd && strstr(odd, "ln(abs(b * sin(x) + a)) / (2*a*b)") && !strstr(odd, "tan("));
    free(odd);
    char* squared = param_integral_str("1/cos(f*x)*(1-2/cos(f*x)^2)", NULL);        // u² − 1 back as −cos²
    assert(squared && strstr(squared, "-sin(f*x) / (f * cos(f*x)^2)"));
    free(squared);
    printf("  test_reg_param_odd_in_u PASSED (5 answers, 1 refused)\n");
}

// roots of a Möbius fraction (order >= 3) by u = L^(1/N), x rational in u, the answer grouped as Σ A(x)·L^(e/N);
// A^α·B^β of two linear bases with α + β whole joined as B^(α+β)·(A/B)^α; exp(k·atanh L) for fractional k as
// (1 + L)^(k/2)·(1 − L)^(−k/2)
static void test_reg_param_mobius_roots(void) {
    char* atanh = param_integral_str("exp((1/2*atanh(a*x)))/(1 - a^2*x^2)", NULL);
    assert(atanh && strstr(atanh, "2 / a * ((-a*x - 1) / (a*x - 1))^(1/4)"));
    free(atanh);
    char* bases = param_integral_str("(1+a*x)^(1/4)/(1-a*x)^(1/4)", NULL);        // two linear bases joined
    assert(bases && strstr(bases, "(a*x - 1) / a * ((-a*x - 1) / (a*x - 1))^(1/4)") && strstr(bases, "atan("));
    free(bases);
    char* square = param_integral_str("sqrt((1+a*x)/(1-a*x))*x^2", NULL);          // square roots: their own route
    assert(square && strstr(square, "asin(a * x)"));
    free(square);
    assert(!param_integral_str("(1+a*x)^(1/4)/(1-a*x)^(1/3)", NULL));             // α + β not whole
    printf("  test_reg_param_mobius_roots PASSED (3 answers, 1 refused)\n");
}

// two roots whose radicands differ by a square (answerroots.c): sqrt(B) written sqrt(A)/R, only toward the root that
// occurs more often, under the strict check; the c < 0 case once swapped the wrong way (σ = x·sqrt(c·x² + b)/
// sqrt(c·x⁴ + b·x²) dropped as if it were 1, wrong for x < 0)
static void test_reg_param_root_signs(void) {
    char* sec = param_integral_str("sin(a + b*x)*(d/cos(a + b*x))^(3/2)", NULL);
    assert(sec && strstr(sec, "2*d / b * sqrt(d / cos(b*x + a))"));
    free(sec);
    char* quartic = param_integral_str("1/sqrt(b*x^2 + c*x^4)", NULL);
    assert(quartic && strstr(quartic, "if c < 0 and b > 0: ln(abs((sqrt(c*x^4 + b*x^2) / x - sqrt(b)) / x)) / sqrt(b)"));
    free(quartic);
    printf("  test_reg_param_root_signs PASSED (2 answers)\n");
}

// quarter angles (answerquarter.c): (sqrt(a + a·sin H)/(sin(H/2) + cos(H/2)))^k·R(tan(H/4)) written in cos H, sin H and
// sqrt(a + a·sin H), the half unchanged by t → −1/t through u = t − 1/t, the other half a locally constant term dropped,
// the root's power traded against its radicand; log terms keep their sign factor
static void test_reg_param_quarter_angles(void) {
    char* three = param_integral_str("sin(c + d*x)/(a + a*sin(c + d*x))^(3/2)", NULL);
    assert(three && strstr(three, "1/2 * cos(d*x + c) / d / (sqrt(a + a * sin(c + d * x))^3)") && strstr(three, "ln(abs("));
    free(three);
    char* five = param_integral_str("(1/sin(c + d*x))^1*(a + a*sin(c + d*x))^(5/2)", NULL);
    assert(five && strstr(five, "/ sqrt(a + a * sin(c + d * x))") && !strstr(five, "cos(d*x + c)^5"));
    free(five);
    printf("  test_reg_param_quarter_angles PASSED (2 answers)\n");
}

// like ln/atan terms joined (answeratoms.c): the t = tan(H) route repeats the quartic's four terms under each coefficient
// group; each node now comes once, its coefficients summed exactly over their atoms
static int occurrences_of(const char* s, const char* part) {
    int n = 0;
    for (const char* p = strstr(s, part); p; p = strstr(p + 1, part)) n++;
    return n;
}

static void test_reg_param_joined_nodes(void) {
    char* cube = param_integral_str("(a + b*tan(c + d*x))^3/sqrt(tan(c + d*x))", NULL);
    assert(cube && occurrences_of(cube, "ln(abs(tan(d*x + c) - sqrt(2) * sqrt(tan(d*x + c)) + 1))") == 1);
    assert(occurrences_of(cube, "atan(sqrt(2) * sqrt(tan(d*x + c)) - 1)") == 1);
    free(cube);
    printf("  test_reg_param_joined_nodes PASSED (1 answer)\n");
}

// forms that tie alone chosen where they go: tan(H/2)·sin² beside numbers that merge; a letter-free elliptic answer
// chosen with x = ρ·t put back (one t, not three)
static void test_reg_param_forms_in_place(void) {
    char* half = param_integral_str("(z + y*cos(c + d*x)^2)/(cos(c + d*x)^(5/2)*sqrt(a + a*cos(c + d*x)))", NULL);
    assert(half && strstr(half, "tan(1/2*d*x + 1/2*c) * 1/3*z * sin(d*x + c)^2"));
    char* scaled = param_integral_str("x^2/(a + b*x^2)^(5/4)", NULL);
    assert(scaled && strstr(scaled, "(2 * sqrt((sqrt(-b / a) * x)^2 - 1) - 2) * sqrt(-b / a) * x / "));
    free(half); free(scaled);
    printf("  test_reg_param_forms_in_place PASSED (2 answers)\n");
}

// exp(k·acosh L) as (L + sqrt(L − 1)·sqrt(L + 1))^k (principal branches: −sqrt(L² − 1) for L <= −1), exp(k·asinh L)
// for rational L, negative k through the conjugate; products over the sums distributed when the whole refuses
static void test_reg_param_exp_inverse(void) {
    char* acosh = param_integral_str("x*exp(acosh(a*x))", NULL);
    assert(acosh && strstr(acosh, "1/3*a*x^3 + (a^2*x^2 - 1) / (3*a^2) * sqrt(a*x - 1) * sqrt(a*x + 1)"));
    free(acosh);
    char* inverse = param_integral_str("exp(acosh(1/(a*x)))/x^3", NULL);         // L = 1/(a·x)
    assert(inverse && strstr(inverse, "-1 / (3*a*x^3)") && strstr(inverse, "sqrt((-a*x + 1) / (a*x))"));
    free(inverse);
    char* asinh = param_integral_str("x^2*exp(asinh(1/(a*x)))", NULL);
    assert(asinh && strstr(asinh, "1/2*x^2 / a") && strstr(asinh, "sqrt((a^2*x^2 + 1) / (a^2*x^2))"));
    free(asinh);
    assert(!param_integral_str("exp(acosh(a*x^3))", NULL));                       // sqrt(a·x³ ∓ 1): roots of cubics
    printf("  test_reg_param_exp_inverse PASSED (3 answers, 1 refused)\n");
}

// no special-value line where the integrand itself divides by zero for every x
static void test_reg_param_undefined_specials(void) {
    char* both = param_integral_str("(d + z*x)^(1/2)/(c*d^2 - c*z^2*x^2)^(1/2)", NULL);   // d = z = 0: 0/0
    assert(both && !strstr(both, "d = 0") && strstr(both, "if z = 0 and d != 0: "));
    free(both);
    char* root = param_integral_str("1/(sqrt((-b + b*c)/d + b*x)*sqrt(c + d*x))", NULL);    // b = 0: 1/sqrt(0)
    assert(root && !strstr(root, "if b = 0") && !strstr(root, "sqrt(0)"));
    free(root);
    expect_str(param_integral_str("1/(x^2+a)", NULL),                                       // a = 0 stays: 1/x²
               "if a > 0: atan(x / sqrt(a)) / sqrt(a)\nif a < 0: ln(abs((x - sqrt(-a)) / (x + sqrt(-a)))) / (2 * sqrt(-a))\nprovided a != 0\nif a = 0: -1 / x");
    printf("  test_reg_param_undefined_specials PASSED (3 answers)\n");
}

// --simplify: the answer text after integrate_params and simplify_param_integral (NULL when refused)
static char* simplified_integral_str(const char* f) {
    Expr* e = parse_input(f);
    ParamAssumptions assume;
    ParamIntegral r;
    const char* why = NULL;
    assert(e && parse_assumptions("", &assume, &why));
    char* s = NULL;
    if (integrate_params(e, &assume, &r)) {
        simplify_param_integral(&r, e, NULL);
        s = param_integral_to_string(&r);
        free_param_integral(&r);
    }
    free_expr(e);
    return s;
}

// the cost counts SymPy's nodes of the printed answer; the check rejects a wrong rewrite and keeps a constant shift
static void test_reg_answer_cost_and_check(void) {
    assert(answer_leaves(answer_cost_text("x^2 + 1")) == 5);                       // Add(Pow(x, 2), 1)
    assert(answer_leaves(answer_cost_text("ln(abs(x))")) == 2);                    // log(x): the benchmark reads ln(abs(u)) as log(u)
    assert(answer_leaves(answer_cost_text("x * 1/x + sqrt(u) * u")) == 5);         // Add(1, Pow(u, 3/2)): equal bases merged
    assert(answer_cost_text("x * 1/x + sqrt(u) * u") > answer_cost_text("1 + u^(3/2)"));   // a tie-break: a base written twice
    assert(answer_leaves(answer_cost_text("2 * (b + d)")) == 7);                   // Add(Mul(2, b), Mul(2, d)): a number distributed
    assert(answer_leaves(answer_cost_text("(x^(1/3))^2")) == 3);                   // Pow(x, 2/3)
    assert(answer_leaves(answer_cost_text("1 / x")) == 3);                         // Pow(x, -1): no coefficient 1
    assert(answer_leaves(answer_cost_text("sqrt(x)^3")) == 3);                     // x^(3/2)
    assert(answer_leaves(answer_cost_text("a - b")) == 5);                         // Add(a, Mul(-1, b))
    Expr* old = parse_input("x^2"), *shifted = parse_input("x^2 + 5"), *wrong = parse_input("x^3");
    SimplifyDomain d = { NULL, 0, NULL, 0 };
    assert(same_antiderivative(old, shifted, &d) && !same_antiderivative(old, wrong, &d));
    free_expr(old); free_expr(shifted); free_expr(wrong);
    printf("  test_reg_answer_cost_and_check PASSED\n");
}

// one example per rule family, each in Rubi's form
static void test_reg_answer_simplify(void) {
    char* root = simplified_integral_str("(a + b*x^2)^(9/2)/x^12");               // products folded into the root
    assert(root && strstr(root, "(b*x^2 + a)^(11/2)"));
    free(root);
    char* base = simplified_integral_str("(a + b*x)^1*(c + d*x)^3");               // powers of a linear base
    assert(base && strstr(base, "(d*x + c)^5") && strstr(base, "(d*x + c)^4"));
    assert(strstr(base, "provided d != 0") && strstr(base, "if d = 0: "));       // it divides by the slope: d = 0 apart
    free(base);
    expect_str(simplified_integral_str("(a + b*x)^3/x^5"),                        // one product of two bases' powers
               "-(b*x + a)^4 / (4*a * x^4)\nprovided a != 0\nif a = 0: -b^3 / x");
    expect_str(simplified_integral_str("(c + d*x)^5"), "(d*x + c)^6 / (6*d)\nprovided d != 0\nif d = 0: c^5*x");
    expect_str(simplified_integral_str("(b + 2*c*x)*(a + b*x + c*x^2)^13"), "(c*x^2 + b*x + a)^14 / 14");   // the derivative divides
    expect_str(simplified_integral_str("(1/cos(z + f*x))^1*(1 - 2*(1/cos(z + f*x))^2)"),   // tan(H/2) back in sin, cos
               "-sin(f*x + z) / (f * cos(f*x + z)^2)\nprovided f != 0");
    char* laurent = simplified_integral_str("(c + d*x)^10/(a + b*x)^4");          // joined, in powers of a + b·x
    assert(laurent && strstr(laurent, "(a*d - b*c)^10 / b^11 / (b*x + a)^3"));
    free(laurent);
    char* det = simplified_integral_str("(y + z*x)*(d + w*x)^4/(a^2 + 2*a*b*x + b^2*x^2)^2");   // the bases' determinants
    assert(det && strstr(det, "(a*w - b*d)") && strstr(det, "ln(abs(b*x + a))"));
    free(det);
    expect_str(simplified_integral_str("(c + d*x)^3/(a + b*x)^5"),                // b != 0 no longer needed: dropped
               "(d*x + c)^4 / ((4*a*d - 4*b*c) * (b*x + a)^4)\nprovided a*d - b*c != 0\n"
               "if b = 0 and a != 0 and d != 0: (d*x + c)^4 / (4*a^5*d)\nif b = 0 and d = 0 and a != 0: c^3*x / a^5");
    char* logs = simplified_integral_str("sqrt(c + d*x)/sqrt(a + b*x)");           // the root ratio into the log
    assert(logs && strstr(logs, "ln(abs(sqrt(d*x + c) * sqrt(b*x + a) + "));
    free(logs);
    Expr* half = parse_input("(-2 * tan(1/2x)^3 - 2 * tan(1/2x)) / (tan(1/2x)^4 - 2 * tan(1/2x)^2 + 1)");   // no parameters
    SimplifyDomain none = { NULL, 0, NULL, 0 };
    Expr* written = half_angle_answer(half);                                       // the default rewrites first, as the CLI
    Expr* plain = simplify_antiderivative(written, &none, NULL);
    free_expr(written);
    char* text = expr_to_string(plain);
    assert(strcmp(text, "-sin(x) / (cos(x)^2)") == 0);
    free(text); free_expr(plain); free_expr(half);
    Expr* in_tan = parse_input("sqrt(3*tan(x) + 2) * sqrt(7*tan(x) + 5) / (tan(x) + 2/3)");   // x only in tan(x): as u
    Expr* ratio = simplify_antiderivative(in_tan, &none, NULL);
    char* ratio_text = expr_to_string(ratio);
    assert(strcmp(ratio_text, "3 * sqrt(7 * tan(x) + 5) / sqrt(3 * tan(x) + 2)") == 0);
    free(ratio_text); free_expr(ratio); free_expr(in_tan);
    char* impossible = param_integral_str("(cos(c + d*x)/sin(c + d*x))^3*sqrt(a + a*(1/cos(c + d*x)))", NULL);
    assert(impossible && strstr(impossible, "if a > 0: ") && !strstr(impossible, "a > 0 and -a"));   // a > 0 and −a > 0: no case
    free(impossible);
    Expr* negated = create_div(create_var("x"), create_neg(create_mul(create_const(2), create_var("x"))));
    char* shown = expr_to_string(negated);                                        // a negated divisor in parentheses
    assert(strstr(shown, " / (-"));
    free(shown); free_expr(negated);
    printf("  test_reg_answer_simplify PASSED (10 answers)\n");
}

// roots of a + b·tan under t = tan(H): s = sqrt(a + b·t) leaves the even quartic (s² − a)² + b², integrated over
// K(sqrt(a² + b²)); a general quadratic radicand, and a heavy denominator with 8 or more parameters, refused at once
static void test_reg_param_tan_roots(void) {
    char* root = param_integral_str("sqrt(a + b*tan(c + d*x))", NULL);
    assert(root && strstr(root, "sqrt(2 * sqrt(a^2 + b^2) + 2*a)") && strstr(root, "sqrt(b * tan(d*x + c) + a)"));
    free(root);
    char* cot = param_integral_str("(cos(c + d*x)/sin(c + d*x))^3*sqrt(a + b*tan(c + d*x))", NULL);
    assert(cot);
    free(cot);
    assert(!param_integral_str("(cos(d + z*x)/sin(d + z*x))/(a + b*tan(d + z*x) + c*tan(d + z*x)^2)^(3/2)", NULL));
    assert(!param_integral_str("(sqrt(c + d*tan(v + f*x))*(z + y*tan(v + f*x) + w*tan(v + f*x)^2))/(a + b*tan(v + f*x))^3", NULL));
    printf("  test_reg_param_tan_roots PASSED (2 answers, 2 refused)\n");
}

// x moved once every route refuses: x = w − b/(2c) makes tan(a + b·x + c·x²) a function of w² (like terms joined
// first), x = 1/w makes sin(a + b/x²) one of w²; the arguments written in x again
static void test_reg_param_moved_x(void) {
    char* shifted = param_integral_str("x*tan(a + b*x + c*x^2) + (b*tan(a + b*x + c*x^2))/(2*c)", NULL);
    assert(shifted && strstr(shifted, "-ln(abs(cos(c*x^2 + b*x + a))) / (2*c)") && strstr(shifted, "provided c != 0"));
    free(shifted);
    char* inverted = param_integral_str("cos(a + b/x)/x^3", NULL);
    assert(inverted && strstr(inverted, "-1 / b^2 * cos((a*x + b) / x) - 1 / (b*x) * sin((a*x + b) / x)"));
    free(inverted);
    char* square = param_integral_str("sin(a + b/x^2)/x^3", NULL);
    assert(square && strstr(square, "cos((a * x^2 + b) / (x^2))") && strstr(square, "if b = 0: "));
    free(square);
    assert(!param_integral_str("x*tan(a+b*x+c*x^2)", NULL));               // b·tan/(2c) left over: not elementary
    char* zero = param_integral_str("(a + b*asin(1/(c*x)))/(d + z*x)^2", NULL);   // at z = d = 0 it divides by 0: no line
    assert(zero && !strstr(zero, "if z = 0 and d = 0"));
    free(zero);
    printf("  test_reg_param_moved_x PASSED (4 answers, 1 refused)\n");
}

// u = x^n for any integrand x^(n−1)·G(x^n) once every route refuses: roots of polynomials in x^n become linear or
// quadratic roots, inverse functions of a quadratic in x one of a line in u; u = x^n put back
static void test_reg_param_any_power_substitution(void) {
    char* linear = param_integral_str("1/(x^7*sqrt(a+b*x^3))", NULL);      // u = x³: a linear root
    assert(linear && strstr(linear, "if a > 0: ") && strstr(linear, "sqrt(b * x^3 + a)"));
    free(linear);
    char* quadratic = param_integral_str("x/sqrt(a+b*x^4)", NULL);          // u = x²: a quadratic root
    assert(quadratic && strstr(quadratic, "asin(sqrt(-b) * x^2 / sqrt(a))"));
    free(quadratic);
    char* inverse = param_integral_str("x^3*(a+b*asin(c+d*x^2))", NULL);   // u = x²: asin of a line
    assert(inverse && strstr(inverse, "asin(d * x^2 + c)") && !strstr(inverse, "if "));
    free(inverse);
    assert(!param_integral_str("sqrt(a+b*x+x^3)", NULL));                     // x·f = x·sqrt(a + b·x³): no n
    printf("  test_reg_param_any_power_substitution PASSED (3 answers, 1 refused)\n");
}

// one letter values tuple: letters and their values (numerators over 10)
typedef struct {
    const char* letters;
    long tenths[6];
} LetterValues;

// the default output of f (simplified) checked by F' = f at the values: at least two points compared
static void default_output_agrees(const char* text, const LetterValues* at, int n) {
    Expr* e = parse_input(text);
    ParamIntegral r;
    assert(e && integrate_params(e, NULL, &r));
    simplify_param_integral(&r, e, NULL);
    for (int i = 0; i < n; i++) {
        Rational v[MP_VARS];
        for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
        for (int k = 0; at[i].letters[k]; k++) mpq_set_si(v[at[i].letters[k] - 'a'].val, at[i].tenths[k], 10);
        for (int k = 0; at[i].letters[k]; k++) mpq_canonicalize(v[at[i].letters[k] - 'a'].val);
        int compared = specialized_agrees(e, &r, v);
        if (compared < 2) fprintf(stderr, "    %s: %d points at set %d\n", text, compared, i);
        assert(compared >= 2);
        for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
    }
    free_param_integral(&r); free_expr(e);
}

// the default output of f as text
static char* default_output(const char* text) {
    Expr* e = parse_input(text);
    ParamIntegral r;
    char* s = NULL;
    if (e && integrate_params(e, NULL, &r)) { simplify_param_integral(&r, e, NULL); s = param_integral_to_string(&r); free_param_integral(&r); }
    free_expr(e);
    return s;
}

// even quartics c·v⁴ + b·v² + a: the odd part by u = v², the even part by the signs of Δ = b² − 4ac, a·c and b·c
// together (Δ < 0 with a·c < 0 impossible: no such case); a root's line with a parameter below (x = (u²·den − p)/q);
// a case repeating one sign and contradicting another dropped once (it was freed twice); Δ a square in K split into two
// quadratics, else its number's squares taken out of sqrt(Δ); q = r² in K: m = ±r, real factors when 2m − p is a square;
// the letters' squares out of sqrt(Δ) when both roots take one form
static void test_reg_param_trinomials(void) {
    char* quartic = param_integral_str("1/(a+b*x^2+c*x^4)", NULL);
    assert(quartic && strstr(quartic, "if 4*a*c - b^2 > 0 and a*c > 0: ") && strstr(quartic, "if 4*a*c - b^2 < 0 and a*c < 0: "));
    assert(strstr(quartic, "and b*c > 0: ") && strstr(quartic, "and b*c < 0: ") && !strstr(quartic, "4*a*c - b^2 > 0 and a*c < 0"));
    free(quartic);
    char* numeric = param_integral_str("1/(1+a*x^2+x^4)", NULL);             // m = 1: 2m ± p in K
    assert(numeric && strstr(numeric, "sqrt(2 - a)") && strstr(numeric, "sqrt(a + 2)"));
    free(numeric);
    char* odd = param_integral_str("(d+f*x+g*x^2+h*x^3)/(a+b*x^2+c*x^4)", NULL);
    assert(odd && strstr(odd, "ln(abs(c * x^4 + b * x^2 + a))"));
    free(odd);
    char* line = param_integral_str("1/(sqrt(c/b+x)*(1+x^2))", NULL);       // L = (b·x + c)/b
    assert(line && strstr(line, "sqrt((b^2 + c^2) / b^2)"));
    free(line);
    char* clash = param_integral_str("(a+a*sin(c+d*x))^(3/2)/(z*cos(c+d*x))^(3/2)", NULL);
    assert(clash);
    free(clash);
    char* split = param_integral_str("sqrt(c+d*x)/(1-x^2)", NULL);          // Δ = 4d²: v² − (c ± d), each by its sign
    assert(split && strstr(split, "sqrt(c + d)") && strstr(split, "atan(sqrt(d*x + c) / sqrt(d - c))") && !strstr(split, "sqrt(4"));
    free(split);
    char* reduced = param_integral_str("x^2/(a-b+2*a*x^2+a*x^4)", NULL);    // Δ = 4b/a: sqrt(1 ± sqrt(b/a))
    assert(reduced && strstr(reduced, "atan(x / sqrt(1 - sqrt(b / a)))") && !strstr(reduced, "sqrt(4*b"));
    free(reduced);
    char* factors = param_integral_str("(a-b*x^2)/(a^2+(2*a*b-1)*x^2+b^2*x^4)", NULL);   // q = r², 2r − p = 1/b²: real factors
    assert(factors && strstr(factors, "ln(abs(b*x^2 + x + a))") && !strstr(factors, "atan"));
    free(factors);
    char* signed_m = param_integral_str("(d-z*x^2)/(d^2-f*x^2+z^2*x^4)", NULL);   // q = (d/z)², m = ±d/z by the sign of d·z
    assert(signed_m && strstr(signed_m, "and d*z > 0: ") && strstr(signed_m, "and d*z < 0: ") && !strstr(signed_m, "sqrt(d^2 / z^2)"));
    free(signed_m);
    char* squares = param_integral_str("1/(x*sqrt(a+b*sqrt(c+d*x)))", NULL);   // Δ = 4b²c: a ± b·sqrt(c) where both roots agree
    assert(squares && strstr(squares, "sqrt(a + b * sqrt(c))") && strstr(squares, "sqrt(-a - b * sqrt(c))"));
    free(squares);
    char* positive = default_output("1/(sqrt(d + z*x)*(a - c*x^2))");      // v = sqrt(d + z·x) > 0: one atan, and atanh for the logs
    assert(positive && strstr(positive, "atanh(") && strstr(positive, "* sqrt(z*x + d))) / sqrt(") && !strstr(positive, "sqrt(z*x + d)^2"));
    free(positive);
    default_output_agrees("1/(sqrt(d + z*x)*(a - c*x^2))", (LetterValues[]){ { "acdz", { 20, -30, 10, 20 } }, { "acdz", { -20, 30, 50, 10 } } }, 2);
    char* plain = default_output("x^2/(1+a*x^2+x^4)");                     // v = x crosses 0: the two atans stay
    assert(plain && strstr(plain, "atan((2 * x + sqrt(2 - a)) / sqrt(a + 2)) + atan((2 * x - sqrt(2 - a)) / sqrt(a + 2))") && strstr(plain, "atanh("));
    free(plain);
    default_output_agrees("x^2/(1+a*x^2+x^4)", (LetterValues[]){ { "a", { 10 } }, { "a", { -15 } } }, 2);
    default_output_agrees("(z + y*x)/((a + c*x^2)*sqrt(d + f*x^2))",        // Euler's letter put back inside atanh
                          (LetterValues[]){ { "acdfyz", { -37, -80, 330, 165, 10, 32 } } }, 1);
    printf("  test_reg_param_trinomials PASSED (13 answers)\n");
}

// letters' squares out of roots: the quadratic route's forms even in sqrt(Δ) (either sign of the square's root), E1's
// root m·s for α = m²·v (s = sqrt(v) > 0), keys a^4·c read c when a ≠ 0, a case's known signs (sqrt(4·a·c²) = 2c·sqrt(a)
// for c > 0); each checked where the letter taken out is negative
static void test_reg_param_letter_squares(void) {
    char* quad = default_output("x/(z^2 + 4*z*f*x^2 + 4*d*f*x^4 + 4*f^2*x^4)");    // Δ = −16·d·f·z²
    assert(quad && strstr(quad, "sqrt(d*f)") && !strstr(quad, "z^2)"));
    free(quad);
    default_output_agrees("x/(z^2 + 4*z*f*x^2 + 4*d*f*x^4 + 4*f^2*x^4)",
                          (LetterValues[]){ { "dfz", { 20, 30, -50 } }, { "dfz", { -20, 30, -50 } }, { "dfz", { 20, 30, 50 } } }, 3);
    char* euler = default_output("1/(sqrt(a + b*x)*sqrt(-a*d + b*d*x))");          // α = b²·d: the root b·sqrt(d)
    assert(euler && strstr(euler, "b * sqrt(d)") && strstr(euler, "if d > 0: "));
    free(euler);
    default_output_agrees("1/(sqrt(a + b*x)*sqrt(-a*d + b*d*x))",
                          (LetterValues[]){ { "abd", { 10, -20, 30 } }, { "abd", { 10, 20, 30 } }, { "abd", { 10, -2, -30 } } }, 3);
    char* cubed = default_output("1/sqrt(a^3*x^2+b)");                             // α = a²·a
    assert(cubed && strstr(cubed, "a^(3/2) * x"));
    free(cubed);
    default_output_agrees("1/sqrt(a^3*x^2+b)", (LetterValues[]){ { "ab", { -5, 30 } }, { "ab", { 5, 30 } }, { "ab", { 5, -1 } } }, 3);
    default_output_agrees("1/sqrt(c - a^2*c*x^2)", (LetterValues[]){ { "ac", { -2, 20 } }, { "ac", { -10, -20 } }, { "ac", { 2, 20 } } }, 3);
    char* known = default_output("sqrt(a + b*x + c*x^2)/x");                       // c > 0 in the case: 2c·sqrt(a)
    assert(known && strstr(known, "2*c * sqrt(a)") && !strstr(known, "sqrt(4*a*c^2)"));
    free(known);
    default_output_agrees("sqrt(a + b*x + c*x^2)/x", (LetterValues[]){ { "abc", { 20, -30, 50 } }, { "abc", { -20, 30, 50 } } }, 2);
    char* keys = default_output("acos(a*x)/(c+d*x^2)^(3/2)");                      // a^2·d read d (a ≠ 0)
    assert(keys && strstr(keys, "if d < 0: ") && !strstr(keys, "a^2*d < 0"));
    free(keys);
    default_output_agrees("acos(a*x)/(c+d*x^2)^(3/2)", (LetterValues[]){ { "acd", { -2, 30, -1 } }, { "acd", { -2, 30, 10 } } }, 2);
    printf("  test_reg_param_letter_squares PASSED (6 integrals, 16 value sets)\n");
}

// parts of degree >= 3 scaled to parameter-free ones: x = ρ·w − σ with ρ a monomial in K, or ρ = |c0/c|^(1/n) for a
// binomial by the sign of c0/c (the root of the whole quotient, real and positive in its case); u = x^n first
static void test_reg_param_scaled_parts(void) {
    char* cube = param_integral_str("1/(a*x^3-b)", NULL);
    assert(cube && strstr(cube, "if a*b > 0: ") && strstr(cube, "(b / a)^(1/3)") && strstr(cube, "(-b / a)^(1/3)"));
    free(cube);
    char* homogeneous = param_integral_str("x/(x^3-6*a*x^2+11*a^2*x-6*a^3)", NULL);   // ρ = a, as written
    assert(homogeneous && strstr(homogeneous, "ln(abs(x / a - 3))") && !strstr(homogeneous, " > 0"));
    free(homogeneous);
    char* quartic = param_integral_str("1/(x^4-a^4)", NULL);
    assert(quartic && strstr(quartic, "atan(x / a)"));
    free(quartic);
    char* first = param_integral_str("x/(a+b*x^4)", NULL);                  // u = x² answers first
    assert(first && strstr(first, "sqrt(a*b)") && !strstr(first, "^(1/4)"));
    free(first);
    char* shifted = param_integral_str("1/(a+b*(c+d*x)^3)", NULL);          // v = x + c/d
    assert(shifted && strstr(shifted, "(x + c / d) / (a / (b*d^3))^(1/3)"));
    free(shifted);
    assert(!param_integral_str("1/(a+b*x^3+c*x^6)", NULL));                 // a sextic trinomial: not scaled
    printf("  test_reg_param_scaled_parts PASSED (5 answers, 1 refused)\n");
}

// exp of inverse functions: exp(k·atanh(1/(a·x))) with a root of the ratio for odd k; u = atan(L) with f·dx as
// polynomials in sin u, cos u; exp(c·F(L)) factors with c in K (a letter n too) kept as exp(c·u)
static void test_reg_param_exp_inverse_factors(void) {
    char* acoth = param_integral_str("exp(atanh(1/(a*x)))/x^2", NULL);     // sqrt(1 + L)/sqrt(1 − L), L = 1/(a·x)
    assert(acoth && strstr(acoth, "sqrt((a*x + 1) / (a*x)) / sqrt((a*x - 1) / (a*x))"));
    free(acoth);
    expect_str(param_integral_str("atan(a*x)^2/(1+a^2*x^2)", NULL), "1/3 / a * atan(a*x)^3\nprovided a != 0");
    char* symbolic = param_integral_str("exp(n*atan(a*x))*x/(c+a^2*c*x^2)^2", NULL);
    assert(symbolic && strstr(symbolic, "exp(n * atan(a*x))") && strstr(symbolic, "provided a != 0, c != 0"));
    free(symbolic);
    char* asin = param_integral_str("exp(asin(a*x))*x", NULL);              // exp(u) beside sin u: paramexp.c
    assert(asin && strstr(asin, "exp(asin(a*x))"));
    free(asin);
    assert(!param_integral_str("atan(a*x)^2", NULL));                       // u²·sec² u: polylogarithms
    printf("  test_reg_param_exp_inverse_factors PASSED (4 answers, 1 refused)\n");
}

// roots under t = tan(H/2): radicands ratios of quadratics normalized to one; a factor written beside a root sharing a
// factor with its radicand cancelled first; the spare letter for cos H never one inside a root; slow shapes refused
static void test_reg_param_half_tangent_roots(void) {
    char* sec = param_integral_str("(cos(c+d*x)/sin(c+d*x))^2/sqrt(a+a/cos(c+d*x))", NULL);   // a + a·sec = 2a/(1 − t²)
    assert(sec && strstr(sec, "if a > 0: ") && strstr(sec, "if a < 0: ") && strstr(sec, "tan(1/2*d*x + 1/2*c)"));
    free(sec);
    expect_str(param_integral_str("sqrt(b-b*x^2)/(1-x^2)", NULL),           // = b/sqrt(b − b·x²)
               "if b < 0: b * ln(abs(sqrt(-b*x^2 + b) + sqrt(-b) * x)) / sqrt(-b)\n"
               "if b > 0: b * asin(x) / sqrt(b)\n"
               "provided b != 0");
    char* letter = param_integral_str("sqrt(z^2+y^2*sin(x)^2)/sin(x)", NULL); // z is a parameter, not cos H
    assert(letter && strstr(letter, "1/2*z * ln(") && strstr(letter, "provided z != 0"));
    free(letter);
    assert(!param_integral_str("(a+a*sin(z+f*x))^(3/2)*(c+d*sin(z+f*x))^(3/2)", NULL));   // Euler's quartic beside 1 + t²
    assert(!param_integral_str("(a+b*tan(z+f*x))^(7/2)/(c+d*tan(z+f*x))^(5/2)", NULL));   // a quartic radicand, found first
    assert(!param_integral_str("(a+a*sin(z+f*x))^(3/2)/(c+d*sin(z+f*x))^(9/2)", NULL));   // powers too large to build
    printf("  test_reg_param_half_tangent_roots PASSED (3 answers, 3 refused at once)\n");
}

static void test_reg_param_normalized_roots(void) {
    char* two = param_integral_str("sqrt(a+a*x)*sqrt(c-c*x)", NULL);       // sqrt(a·c·(1 − x²)), the sign kept inside
    assert(two && strstr(two, "if a*c > 0: ") && strstr(two, "if a*c < 0: ") && !strstr(two, "a*c > 0 and a*c"));
    free(two);
    char* square = param_integral_str("x^(3/2)*sqrt(b*x+c*x^2)", NULL);   // sqrt(x²·(b + c·x)), back through the roots
    assert(square && strstr(square, "sqrt(c*x^2 + b*x) / sqrt(x)") && !strstr(square, "if c > 0"));
    free(square);
    char* quotient = param_integral_str("x^2*(a+b/x)^(5/2)", NULL);        // sqrt(N/D) = sqrt(N·D)/D
    assert(quotient && strstr(quotient, "sqrt(a*x^2 + b*x)"));
    free(quotient);
    char* linear = param_integral_str("sqrt(a+b*x)*(c+d*x)^(5/2)", NULL);  // no case with b·d both > 0 and < 0
    assert(linear && strstr(linear, "if b*d > 0: ") && !strstr(linear, "b*d < 0 and a^2*b*d^3 - 2*a*b^2*c*d^2 + b^3*c^2*d < 0 and b*d"));
    free(linear);
    expect_str(param_integral_str("sqrt(b/x^2)", NULL),                     // the ratio folded: x·sqrt(b/x²)
               "x * sqrt(b / x^2) * ln(abs(x))");
    assert(!param_integral_str("1/((d+z*x)^(3/2)*sqrt(f+g*x)*(a+c*x^2))", NULL));   // Euler's quartic: refused at once
    char* secant = param_integral_str("(cos(c+d*x)/sin(c+d*x))/(a+b/cos(c+d*x))^(3/2)", NULL);   // gcd(D, D') of degree 8:
    assert(secant && strstr(secant, "tan(1/2*d*x + 1/2*c)"));                // modular (few points); now answered term by term
    free(secant);
    printf("  test_reg_param_normalized_roots PASSED (6 answers, 1 refused)\n");
}

// a random product of square roots of two linear expressions, or of x and a quadratic
static char* random_normalized_integrand(void) {
    static const char* LINEARS[] = { "(a+b*x)", "(1+a*x)", "(a-x)", "(2+b*x)" };
    static const char* POWERS[] = { "(1/2)", "(-1/2)", "(3/2)", "(-3/2)" };
    StrBuf sb = sb_new();
    if (rnd(0, 1))
        sb_appendf(&sb, "x^%ld*%s^%s*%s^%s", rnd(0, 2), LINEARS[rnd(0, 3)], POWERS[rnd(0, 3)], LINEARS[rnd(0, 3)], POWERS[rnd(0, 3)]);
    else
        sb_appendf(&sb, "x^(%ld/2)*(a*x+b*x^2)^%s", 2 * rnd(-2, 2) + 1, POWERS[rnd(0, 3)]);
    return sb_finish(&sb);
}

static void test_prop_param_normalized_roots(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x6a09e667bb67ae85ULL;
    int checked = 0;
    for (int i = 0; i < TRIALS / 2; i++) {
        char* text = random_normalized_integrand();
        Expr* e = parse_input(text);
        ParamIntegral r;
        if (e && integrate_params(e, NULL, &r)) {
            Rational v[MP_VARS];
            for (int k = 0; k < MP_VARS; k++) rat_init(&v[k]);
            mpq_set_si(v[0].val, rnd(-4, 4), 1); mpq_set_si(v[1].val, rnd(-4, 4), 1);
            checked += specialized_agrees(e, &r, v) > 0;
            for (int k = 0; k < MP_VARS; k++) rat_clear(&v[k]);
            free_param_integral(&r);
        }
        if (e) free_expr(e);
        free(text);
    }
    rng_state = outer;
    assert(checked >= TRIALS / 8);
    printf("  test_prop_param_normalized_roots PASSED (%d of %d answers checked by their derivative)\n", checked, TRIALS / 2);
}

static void test_prop_param_inverse(void) {
    unsigned long long outer = rng_state;
    rng_state ^= 0x9b05688c2b3e6c1fULL;
    int checked = 0;
    for (int i = 0; i < TRIALS / 2; i++) checked += param_inverse_trial();
    rng_state = outer;
    assert(checked >= TRIALS / 8);
    printf("  test_prop_param_inverse PASSED (%d of %d answers checked by their derivative)\n", checked, TRIALS / 2);
}

static void test_reg_parser_rejects_partial(void) {
    // other single letters are parameters now; two letters together, e and i are errors, never products or a second x
    const char* bad[] = { "x^2 = 4", "2x $ 3", "2x)", "(2x", "2 +", "*3",
                          "ax^2", "sqr(x)", "3*pi*x", "x+e", "i^2" };
    for (size_t i = 0; i < sizeof bad / sizeof bad[0]; i++) assert(parse_and_simplify(bad[i]) == NULL);
    expect_str(simplify_str("  3x  "), "3x");
    expect_str(simplify_str("-x^2 + 1"), "-x^2 + 1");  // used to parse as (-x)^2
    expect_str(simplify_str("-2^2"), "-4");
    expect_str(simplify_str("x^-1 * x^2"), "x");
    expect_str(simplify_str("-2*-3x"), "6x");
    printf("  test_reg_parser_rejects_partial PASSED\n");
}

static void test_reg_factor_content_and_big_roots(void) {
    expect_str(factor_str("2x^2 - 3x + 1"), "(2x - 1)(x - 1)");       // the 2 used to be dropped
    expect_str(factor_str("6x^2+5x+1"), "(2x + 1)(3x + 1)");
    expect_str(factor_str("(x - 4294967296)^3"), "(x - 4294967296)^3"); // constant -2^96
    expect_str(factor_str("x^2 - 10000000000000000000000*x"), "(x)(x - 10000000000000000000000)");
    printf("  test_reg_factor_content_and_big_roots PASSED\n");
}

static void test_reg_factor_beyond_rational_roots(void) {
    expect_str(factor_str("x^4 - 5x^2 + 6"), "(x^2 - 3)(x^2 - 2)");
    expect_str(factor_str("x^4+4"), "(x^2 - 2x + 2)(x^2 + 2x + 2)");
    expect_str(factor_str("x^4+1"), "(x^4 + 1)");                 // splits mod every prime
    expect_str(factor_str("x^4-10x^2+1"), "(x^4 - 10x^2 + 1)");   // splits mod every prime
    expect_str(factor_str("(x^2-2)^2"), "(x^2 - 2)^2");           // square-free decomposition
    expect_str(factor_str("(2x^2-1)(3x^2+1)"), "(2x^2 - 1)(3x^2 + 1)");
    expect_str(factor_str("x^8 + 98x^4 + 1"), "(x^4 - 4x^3 + 8x^2 + 4x + 1)(x^4 + 4x^3 + 8x^2 - 4x + 1)");
    printf("  test_reg_factor_beyond_rational_roots PASSED\n");
}

// x^n - 1 has one cyclotomic factor per divisor of n
static void test_reg_cyclotomic_counts(void) {
    int ns[] = { 6, 12, 30, 64 }, divisors[] = { 4, 6, 8, 7 };
    for (int i = 0; i < 4; i++) {
        char in[32];
        snprintf(in, sizeof in, "x^%d - 1", ns[i]);
        Expr* e = parse_and_simplify(in);
        Factorization* f = factorize(e->poly);
        assert(f->count == divisors[i]);
        free_factorization(f);
        free_expr(e);
    }
    printf("  test_reg_cyclotomic_counts PASSED\n");
}

// isolation may hand back an interval whose endpoint is a neighbouring exact root, e.g.
// (0, 4) beside [0, 0] for x(x-1)(x+1); refinement must still close in on the inner root
static void test_reg_refine_shared_endpoint(void) {
    const char* polys[] = { "x(x-1)(x+1)", "(x-1)(x-2)(x^2-3)", "x(x^2-2)", "(x-1)(x^3-2)" };
    Rational w = rat_from_si(1, 1000000), vlo, vhi;
    rat_init(&vlo); rat_init(&vhi);
    for (size_t i = 0; i < sizeof polys / sizeof polys[0]; i++) {
        Expr* e = parse_and_simplify(polys[i]);
        RootIntervalList L = isolate_real_roots(e->poly);
        for (int k = 0; k < L.count; k++) {
            refine_root(&L.items[k], e->poly, &w);
            poly_eval_rat(&vlo, e->poly, &L.items[k].lo);
            poly_eval_rat(&vhi, e->poly, &L.items[k].hi);
            bool exact = rat_eq(&L.items[k].lo, &L.items[k].hi) && rat_is_zero(&vlo);
            bool narrow = rat_to_double(&L.items[k].hi) - rat_to_double(&L.items[k].lo) <= 1e-6;
            assert(exact || (narrow && mpq_sgn(vlo.val) * mpq_sgn(vhi.val) < 0));
        }
        root_interval_list_free(&L);
        free_expr(e);
    }
    rat_clear(&w); rat_clear(&vlo); rat_clear(&vhi);
    printf("  test_reg_refine_shared_endpoint PASSED\n");
}

static void test_reg_solve_irrational_exact(void) {
    Expr* e = parse_and_simplify("x^3 - 2");
    Solutions* s = solve_polynomial(e->poly);
    assert(s->num_rational == 0 && s->num_irr == 1 && s->irr[0].num_real == 1);
    double lo = rat_to_double(&s->irr[0].real[0].lo), hi = rat_to_double(&s->irr[0].real[0].hi);
    assert(lo <= cbrt(2.0) && cbrt(2.0) <= hi && hi - lo < 1e-11);
    char* str = solutions_to_string(s);
    assert(strstr(str, "x = 2^(1/3) ~ 1.2599210498"));                    // exact, plus the decimal
    assert(strstr(str, "x = -1/2 * 2^(1/3) +/- 1/2 * 2^(1/3) * sqrt(3) * i"));
    free(str);
    free_solutions(s);
    free_expr(e);
    Expr* q = parse_and_simplify("x^2 + x + 1");
    s = solve_polynomial(q->poly);
    expect_str(solutions_to_string(s), "x = -1/2 +/- 1/2*sqrt(3)*i");
    free_solutions(s);
    free_expr(q);
    const char* known[][2] = {                                              // binomial, cyclotomic
        { "x^6 + 2", "x = 1/2 * 2^(1/6) * sqrt(3) +/- 1/2 * 2^(1/6) * i ~ (0.9720806486 +/- 0.5612310242i), "
                     "x = +/- 2^(1/6) * i ~ (0.0000000000 +/- 1.1224620483i), "
                     "x = -1/2 * 2^(1/6) * sqrt(3) +/- 1/2 * 2^(1/6) * i ~ (-0.9720806486 +/- 0.5612310242i)" },
        { "x^5 - 1", "x = 1, x = cos(2*pi/5) +/- sin(2*pi/5) * i ~ (0.3090169944 +/- 0.9510565163i), "
                     "x = -cos(pi/5) +/- sin(pi/5) * i ~ (-0.8090169944 +/- 0.5877852523i)" },
        { "x^3 - 1000000000000000000000000000000x + 1",                    // a root near 10^-30: significant digits
          "x ~ -1000000000000000.0000000000, x ~ 1.000000000e-30, x ~ 999999999999999.9999999999" },
        { "100000000000000000000x^3 - 1", "x = 1/10000000 * 10^(1/3) ~ 2.154434690e-07, "
          "x = -1/20000000 * 10^(1/3) +/- 1/20000000 * 10^(1/3) * sqrt(3) * i ~ (-1.077217345e-07 +/- 1.865795172e-07i)" },
    };
    for (size_t i = 0; i < sizeof known / sizeof known[0]; i++) {
        q = parse_and_simplify(known[i][0]);
        s = solve_polynomial(q->poly);
        expect_str(solutions_to_string(s), known[i][1]);
        free_solutions(s);
        free_expr(q);
    }
    printf("  test_reg_solve_irrational_exact PASSED\n");
}

static void test_reg_integrate_complete(void) {
    Expr* r = integrate_str("1/((x-1)(x^2+1))"); // used to silently drop two terms
    expect_str(expr_to_string(r), "1/2 * ln(abs(x - 1)) - 1/4 * ln(abs(x^2 + 1)) - 1/2 * atan(x)");
    free_expr(r);
    r = integrate_str("1/(2x^2 - 3x + 1)");      // used to come out doubled
    expect_str(expr_to_string(r), "-ln(abs(2x - 1)) + ln(abs(x - 1))");
    free_expr(r);
    r = integrate_str("1/(x^2+1)^2");
    expect_str(expr_to_string(r), "1/2x / (x^2 + 1) + 1/2 * atan(x)");
    free_expr(r);
    printf("  test_reg_integrate_complete PASSED\n");
}

/***********************************************************************
*  property tests on generated inputs
*************************************************************************/

static long gcd_l(long a, long b) { return b == 0 ? a : gcd_l(b, a % b); }

// a random factor whose irreducibility over Q is known by construction: linear a·x + b,
// x^2 + k (k > 0), x^2 - d (d not a square), a rootless cubic, or x^4 + k; returns real-root count
// x^3 + b·x + c with no integer root dividing c is irreducible over Q
static Polynomial* irreducible_cubic(int* real_roots) {
    long c[4] = { 0, 0, 0, 1 };
    bool has_root;
    do {
        c[1] = rnd(-6, 6);
        c[0] = rnd(-9, 9);
        has_root = c[0] == 0;
        for (long r = 1; r <= labs(c[0]) && !has_root; r++)
            if (c[0] % r == 0)
                for (long sgn = -1; sgn <= 1; sgn += 2) {
                    long x = sgn * r;
                    if (x * x * x + c[1] * x + c[0] == 0) has_root = true;
                }
    } while (has_root);
    long disc = -4 * c[1] * c[1] * c[1] - 27 * c[0] * c[0]; // > 0: three real roots
    *real_roots = disc > 0 ? 3 : 1;
    return poly_si(c, 3);
}

static Polynomial* known_irreducible(int* real_roots) {
    long c[3] = { 0, 0, 0 };
    int kind = (int)rnd(0, 4);
    if (kind == 3) return irreducible_cubic(real_roots);
    if (kind == 4) { // x^4 + k is irreducible for k > 0 unless k = 4c^4
        static const long ks[] = { 1, 2, 3, 5, 6, 7 };
        long q[5] = { ks[rnd(0, 5)], 0, 0, 0, 1 };
        *real_roots = 0;
        return poly_si(q, 4);
    }
    if (kind == 0) { // primitive a·x + b, i.e. gcd(a, |b|) == 1
        do { c[1] = rnd(1, 9); c[0] = rnd(-12, 12); } while (gcd_l(c[1], labs(c[0])) != 1);
        *real_roots = 1;
        return poly_si(c, 1);
    }
    c[2] = 1;
    if (kind == 1) { c[0] = rnd(1, 30); *real_roots = 0; }
    else {
        static const long nonsquares[] = { 2, 3, 5, 6, 7, 10, 11, 13, 15, 17 };
        c[0] = -nonsquares[rnd(0, 9)];
        *real_roots = 2;
    }
    return poly_si(c, 2);
}

// true if p was already generated (keeps the factor set distinct)
static bool already_used(Polynomial** fs, int n, const Polynomial* p) {
    for (int i = 0; i < n; i++) if (poly_equal(fs[i], p)) return true;
    return false;
}

typedef struct {
    Polynomial* product;
    Polynomial* factors[4];
    int mult[4];
    int real_roots[4];
    int count;
} Generated;

static Generated generate_product(void) {
    Generated g = { NULL, { NULL }, { 0 }, { 0 }, (int)rnd(1, 4) };
    Rational content = rat_from_si(rnd(1, 7) * (rnd(0, 1) ? 1 : -1), rnd(1, 5));
    g.product = poly_constant(&content);
    for (int i = 0; i < g.count; i++) {
        Polynomial* f;
        do { f = known_irreducible(&g.real_roots[i]); }
        while (already_used(g.factors, i, f) && (free_polynomial(f), 1));
        g.factors[i] = f;
        g.mult[i] = (int)rnd(1, 3);
        Polynomial* pw = poly_pow(f, (unsigned)g.mult[i]);
        Polynomial* t = poly_multiply(g.product, pw);
        free_polynomial(g.product); free_polynomial(pw);
        g.product = t;
    }
    rat_clear(&content);
    return g;
}

static void free_generated(Generated* g) {
    free_polynomial(g->product);
    for (int i = 0; i < g->count; i++) free_polynomial(g->factors[i]);
}

static void test_prop_factor_roundtrip(void) {
    for (int trial = 0; trial < TRIALS; trial++) {
        Generated g = generate_product();
        Factorization* f = factorize(g.product);
        Polynomial* back = poly_constant(&f->content);
        for (int i = 0; i < f->count; i++) {
            Polynomial* pw = poly_pow(f->factors[i], (unsigned)f->multiplicities[i]);
            Polynomial* t = poly_multiply(back, pw);
            free_polynomial(back); free_polynomial(pw);
            back = t;
        }
        assert(poly_equal(back, g.product));            // exact reconstruction
        assert(f->count == g.count);                     // known irreducibles: same multiset
        for (int i = 0; i < g.count; i++) {
            bool found = false;
            for (int j = 0; j < f->count; j++)
                if (poly_equal(f->factors[j], g.factors[i]) && f->multiplicities[j] == g.mult[i]) found = true;
            assert(found);
        }
        free_polynomial(back);
        free_factorization(f);
        free_generated(&g);
    }
    printf("  test_prop_factor_roundtrip PASSED (%d trials)\n", TRIALS);
}

static void test_prop_root_isolation(void) {
    for (int trial = 0; trial < TRIALS; trial++) {
        Generated g = generate_product();
        Solutions* s = solve_polynomial(g.product);
        int expect_real = 0, got_real = s->num_rational;
        for (int i = 0; i < g.count; i++) expect_real += g.real_roots[i] * g.mult[i];
        Rational v;
        rat_init(&v);
        for (int i = 0; i < s->num_rational; i++) { // rational roots are exact zeros
            poly_eval_rat(&v, g.product, &s->rational_roots[i]);
            assert(rat_is_zero(&v));
        }
        for (int i = 0; i < s->num_irr; i++) {
            const IrrationalFactor* e = &s->irr[i];
            got_real += e->num_real * e->multiplicity;
            for (int k = 0; k < e->num_real; k++) { // each interval brackets a sign change
                Rational a;
                rat_init(&a);
                poly_eval_rat(&a, e->factor, &e->real[k].lo);
                poly_eval_rat(&v, e->factor, &e->real[k].hi);
                assert(mpq_sgn(a.val) * mpq_sgn(v.val) < 0);
                rat_clear(&a);
            }
        }
        assert(got_real == expect_real);
        rat_clear(&v);
        free_solutions(s);
        free_generated(&g);
    }
    printf("  test_prop_root_isolation PASSED (%d trials)\n", TRIALS);
}

// --- exact derivative of an antiderivative produced by integrate() ---
// Every term shape the integrator emits has a rational derivative over Q:
//   c·ln|P|                        -> c·P'/P
//   c·atan(L)                      -> c·L'/(1 + L^2)
//   c·sqrt(m)·atan(L/sqrt(m))      -> c·m·L'/(L^2 + m)
//   c·sqrt(m)·ln|(L-√m)/(L+√m)|    -> c·2m·L'/(L^2 - m)
//   N/D, -1·(N/D), polynomial      -> quotient rule
typedef struct { Polynomial* num; Polynomial* den; } RF;

static RF rf_make(Polynomial* n, Polynomial* d) { return (RF){ n, d }; }

static void rf_free(RF* r) { free_polynomial(r->num); free_polynomial(r->den); }

static void rf_add_into(RF* acc, RF t) { // consumes t
    Polynomial *a = poly_multiply(acc->num, t.den), *b = poly_multiply(t.num, acc->den);
    Polynomial *n = poly_add(a, b), *d = poly_multiply(acc->den, t.den);
    free_polynomial(a); free_polynomial(b); rf_free(acc); rf_free(&t);
    *acc = rf_make(n, d);
}

static void rf_scale(RF* r, const Rational* c) {
    Polynomial* n = poly_scale(r->num, c);
    free_polynomial(r->num);
    r->num = n;
}

static Polynomial* poly_one_t(void) { Rational o = rat_one_val(); Polynomial* p = poly_constant(&o); rat_clear(&o); return p; }

// (N/D)' = (N'D - ND')/D^2
static RF rf_quotient_rule(const Polynomial* N, const Polynomial* D) {
    Polynomial *np = poly_derivative(N), *dp = poly_derivative(D);
    Polynomial *a = poly_multiply(np, D), *b = poly_multiply(N, dp);
    RF r = rf_make(poly_subtract(a, b), poly_multiply(D, D));
    free_polynomial(np); free_polynomial(dp); free_polynomial(a); free_polynomial(b);
    return r;
}

// k·L'/(L^2 + s) with s = shift (m, -m, or 1)
static RF rf_arc(const Polynomial* L, const Rational* k, const Rational* shift) {
    Polynomial *lp = poly_derivative(L), *l2 = poly_multiply(L, L), *sh = poly_constant(shift);
    RF r = rf_make(poly_scale(lp, k), poly_add(l2, sh));
    free_polynomial(lp); free_polynomial(l2); free_polynomial(sh);
    return r;
}

static const Rational* sqrt_arg(const Expr* e) { // the m in sqrt(m), or NULL
    return (e->type == EXPR_SQRT && e->fn_arg->type == EXPR_CONST) ? &e->fn_arg->constant : NULL;
}

// k·(U·W' - U'·W) / (U^2 + shift·W^2): the derivative of every atan / log-ratio shape
typedef struct { const Rational* k; const Rational* shift; } CrossSpec;

static RF rf_cross(const Polynomial* U, const Polynomial* W, const CrossSpec* sp) {
    Polynomial *up = poly_derivative(U), *wp = poly_derivative(W);
    Polynomial *a = poly_multiply(U, wp), *b = poly_multiply(up, W), *n = poly_subtract(a, b);
    Polynomial *u2 = poly_multiply(U, U), *w2 = poly_multiply(W, W), *sw2 = poly_scale(w2, sp->shift);
    RF r = rf_make(poly_scale(n, sp->k), poly_add(u2, sw2));
    Polynomial* tmp[] = { up, wp, a, b, n, u2, w2, sw2 };
    for (size_t i = 0; i < sizeof tmp / sizeof tmp[0]; i++) free_polynomial(tmp[i]);
    return r;
}

// "sqrt(m)" (W = 1) or "sqrt(m) * W": returns W (caller frees) or NULL for another shape
static Polynomial* sqrt_w(const Expr* e) {
    if (sqrt_arg(e)) return poly_one_t();
    if (e->type == EXPR_BINOP && e->binop.op == OP_MUL && sqrt_arg(e->binop.left) && e->binop.right->type == EXPR_POLY)
        return poly_copy(e->binop.right->poly);
    return NULL;
}

// sqrt(m)·h for h = atan(U/(√m·W)), atan(√m·W/U) or ln|(U ± √m·W)/(U ∓ √m·W)|
static bool rf_sqrt_term(const Expr* rest, const Rational* m, RF* out) {
    Rational k, sh;
    rat_init(&k); rat_init(&sh);
    bool ok = false;
    const Expr* arg = rest->type == EXPR_ATAN ? rest->fn_arg : rest->type == EXPR_LN ? rest->ln_arg : NULL;
    if (arg && arg->type == EXPR_BINOP && arg->binop.op == OP_DIV) {
        const Expr *l = arg->binop.left, *r = arg->binop.right;
        Polynomial* Wr = (rest->type == EXPR_ATAN && l->type == EXPR_POLY) ? sqrt_w(r) : NULL;
        if (Wr) {                                                            // atan(U/(√m·W)):
            rat_neg(&k, m); rat_set(&sh, m);                                 // -m·(UW' - U'W)/(U^2 + mW^2)
            CrossSpec sp = { &k, &sh };
            *out = rf_cross(l->poly, Wr, &sp);
            free_polynomial(Wr);
            ok = true;
        } else if (rest->type == EXPR_ATAN && r->type == EXPR_POLY) {        // m·(UW' - U'W)/(U^2 + mW^2)
            Polynomial* W = sqrt_w(l);
            if (W) {
                rat_set(&k, m); rat_set(&sh, m);
                CrossSpec sp = { &k, &sh };
                *out = rf_cross(r->poly, W, &sp);
                free_polynomial(W);
                ok = true;
            }
        } else if (rest->type == EXPR_LN && l->type == EXPR_BINOP && l->binop.left->type == EXPR_POLY) {
            Polynomial* W = sqrt_w(l->binop.right);                          // ±2m·(UW' - U'W)/(U^2 - mW^2)
            if (W) {
                rat_add(&k, m, m);
                if (l->binop.op == OP_SUB) rat_neg(&k, &k);
                rat_neg(&sh, m);
                CrossSpec sp = { &k, &sh };
                *out = rf_cross(l->binop.left->poly, W, &sp);
                free_polynomial(W);
                ok = true;
            }
        }
    }
    rat_clear(&k); rat_clear(&sh);
    return ok;
}

// derivative of one emitted term c·(...)
static bool rf_scaled_term(const Expr* t, RF* out) {
    const Rational* c = &t->binop.left->constant;
    const Expr* g = t->binop.right;
    bool ok = true;
    Rational one = rat_one_val();
    if (g->type == EXPR_LN && g->ln_arg->type == EXPR_POLY) {
        *out = rf_make(poly_derivative(g->ln_arg->poly), poly_copy(g->ln_arg->poly));
    } else if (g->type == EXPR_ATAN && g->fn_arg->type == EXPR_POLY) {
        *out = rf_arc(g->fn_arg->poly, &one, &one);
    } else if (g->type == EXPR_ATAN && g->fn_arg->type == EXPR_BINOP && g->fn_arg->binop.op == OP_DIV &&
               g->fn_arg->binop.left->type == EXPR_POLY && g->fn_arg->binop.right->type == EXPR_POLY) {
        CrossSpec sp = { &one, &one };                                       // atan(N/G)
        *out = rf_cross(g->fn_arg->binop.right->poly, g->fn_arg->binop.left->poly, &sp);
    } else if (g->type == EXPR_BINOP && g->binop.op == OP_DIV) {
        *out = rf_quotient_rule(g->binop.left->poly, g->binop.right->poly);
    } else if (g->type == EXPR_BINOP && g->binop.op == OP_MUL && sqrt_arg(g->binop.left)) {
        ok = rf_sqrt_term(g->binop.right, sqrt_arg(g->binop.left), out);
    } else {
        ok = false;
    }
    rat_clear(&one);
    if (ok) rf_scale(out, c);
    return ok;
}

typedef struct {
    const Expr* items[16];
    int count;
} RootSums;

// exact derivative of F into acc; RootSum terms are set aside for a numeric check
static bool rf_derivative(const Expr* F, RF* acc, RootSums* rs) {
    RF t;
    if (F->type == EXPR_BINOP && F->binop.op == OP_ADD)
        return rf_derivative(F->binop.left, acc, rs) && rf_derivative(F->binop.right, acc, rs);
    if (F->type == EXPR_ROOTSUM && rs->count < 16) { rs->items[rs->count++] = F; return true; }
    if (F->type == EXPR_POLY) t = rf_make(poly_derivative(F->poly), poly_one_t());
    else if (F->type == EXPR_BINOP && F->binop.op == OP_DIV) t = rf_quotient_rule(F->binop.left->poly, F->binop.right->poly);
    else if (F->type == EXPR_BINOP && F->binop.op == OP_MUL && F->binop.left->type == EXPR_CONST) {
        if (!rf_scaled_term(F, &t)) return false;
    } else return false;
    rf_add_into(acc, t);
    return true;
}

// --- exact RootSum derivative at a rational point, via traces in K = Q[t]/(q) ---

// power sums p_i = Σ alpha^i over the roots of q, i < deg q (Newton's identities)
static Rational* power_sums(const Polynomial* q) {
    int n = polynomial_degree(q);
    Rational *a = malloc((size_t)(n + 1) * sizeof(Rational)), *ps = malloc((size_t)n * sizeof(Rational));
    Rational lc, t;
    rat_init(&lc); rat_init(&t);
    poly_coeff(&lc, q, n);
    for (int k = 0; k <= n; k++) { rat_init(&a[k]); poly_coeff(&a[k], q, k); rat_div(&a[k], &a[k], &lc); }
    for (int k = 0; k < n; k++) {
        rat_init(&ps[k]);
        if (k == 0) { mpq_set_si(ps[0].val, n, 1); continue; }
        Rational kk = rat_from_int(k);                // p_k = -(k·a_{n-k} + Σ a_{n-j}·p_{k-j})
        rat_mul(&ps[k], &kk, &a[n - k]);
        for (int j = 1; j < k; j++) { rat_mul(&t, &a[n - j], &ps[k - j]); rat_add(&ps[k], &ps[k], &t); }
        rat_neg(&ps[k], &ps[k]);
        rat_clear(&kk);
    }
    for (int k = 0; k <= n; k++) rat_clear(&a[k]);
    free(a);
    rat_clear(&lc); rat_clear(&t);
    return ps;
}

// S(t, x0) (deriv = 0) or dS/dx(t, x0) (deriv = 1) as a polynomial in t
static Polynomial* s_at(const Expr* e, const Rational* x0, int deriv) {
    Polynomial* r = create_polynomial();
    Rational xp, w;
    rat_init(&xp); rat_init(&w);
    for (int k = deriv; k <= e->rootsum.s_deg; k++) {
        rat_pow_int(&xp, x0, k - deriv);
        if (deriv) { Rational kk = rat_from_int(k); rat_mul(&xp, &xp, &kk); rat_clear(&kk); }
        Polynomial* term = poly_scale(e->rootsum.s[k], &xp);
        Polynomial* sum2 = poly_add(r, term);
        free_polynomial(r); free_polynomial(term);
        r = sum2;
    }
    rat_clear(&xp); rat_clear(&w);
    return r;
}

// Σ alpha·S_x(alpha, x0)/S(alpha, x0) = Tr(t·S_x·S^-1 mod q), exactly; false at a pole
static bool rootsum_derivative_at(const Expr* e, const Rational* x0, Rational* out) {
    const Polynomial* q = e->rootsum.q;
    Polynomial *sv = s_at(e, x0, 0), *sx = s_at(e, x0, 1);
    PolyBezout bz = poly_xgcd(sv, q);
    bool ok = polynomial_degree(bz.g) == 0;           // S(alpha, x0) != 0 for every root
    if (ok) {
        Rational one = rat_one_val();
        Polynomial* tpoly = create_polynomial();
        add_term(tpoly, &one, 1);
        Polynomial *u = poly_multiply(tpoly, sx), *v = poly_multiply(u, bz.s), *el = poly_mod(v, q);
        Rational* ps = power_sums(q);
        Rational c;
        rat_init(&c);
        mpq_set_si(out->val, 0, 1);
        for (int i = 0; i < polynomial_degree(q); i++) {
            poly_coeff(&c, el, i);
            rat_mul(&c, &c, &ps[i]);
            rat_add(out, out, &c);
            rat_clear(&ps[i]);
        }
        free(ps);
        rat_clear(&c); rat_clear(&one);
        free_polynomial(tpoly); free_polynomial(u); free_polynomial(v); free_polynomial(el);
    }
    free_bezout(&bz);
    free_polynomial(sv); free_polynomial(sx);
    return ok;
}

// F' == num/den: as rational functions when F has no RootSum, else exactly at rational points
static bool derivative_is(const Expr* F, const Polynomial* num, const Polynomial* den) {
    RF acc = rf_make(create_polynomial(), poly_one_t());
    RootSums rs = { { NULL }, 0 };
    bool ok = rf_derivative(F, &acc, &rs);
    if (ok && rs.count == 0) {
        Polynomial *x = poly_multiply(acc.num, den), *y = poly_multiply(num, acc.den);
        ok = poly_equal(x, y);
        free_polynomial(x); free_polynomial(y);
    }
    static const long pts[][2] = { { -10, 3 }, { -17, 10 }, { -3, 5 }, { 9, 20 }, { 13, 10 }, { 29, 10 } };
    Rational x0, f, d, got, part;
    rat_init(&x0); rat_init(&f); rat_init(&d); rat_init(&got); rat_init(&part);
    int checked = 0;
    for (size_t i = 0; ok && rs.count > 0 && i < sizeof pts / sizeof pts[0]; i++) {
        rat_set_si(&x0, pts[i][0], pts[i][1]);
        poly_eval_rat(&d, den, &x0);
        poly_eval_rat(&part, acc.den, &x0);
        if (rat_is_zero(&d) || rat_is_zero(&part)) continue; // a pole: skip this point
        poly_eval_rat(&f, num, &x0); rat_div(&f, &f, &d);
        poly_eval_rat(&got, acc.num, &x0); rat_div(&got, &got, &part);
        bool pole = false;
        for (int k = 0; k < rs.count && !pole; k++) {
            pole = !rootsum_derivative_at(rs.items[k], &x0, &part);
            rat_add(&got, &got, &part);
        }
        if (pole) continue;
        ok = rat_eq(&got, &f);
        checked++;
    }
    if (rs.count > 0 && checked < 3) ok = false;        // demand real evidence
    rat_clear(&x0); rat_clear(&f); rat_clear(&d); rat_clear(&got); rat_clear(&part);
    rf_free(&acc);
    return ok;
}

// integrate()'s user-facing answer: numerically checked when RootSum was expanded; true if so
static bool check_expanded(Expr* integrand, const Polynomial* num, const Polynomial* den) {
    Expr* G = integrate(integrand, "x");
    char* Gs = expr_to_string(G);
    bool radical = !strstr(Gs, "RootSum") && (strstr(Gs, "^(") || strstr(Gs, "pi"));
    if (radical && !numeric_derivative_is(G, num, den)) {
        char* fs = expr_to_string(integrand);
        fprintf(stderr, "    expanded antiderivative wrong for %s: %s\n", fs, Gs);
        free(fs);
        assert(0);
    }
    free(Gs);
    free_expr(G);
    return radical;
}

// backward generation: integrands built from known irreducible factors (incl. cubics -> LRT)
static void test_prop_integrate_derivative(void) {
    int with_rootsum = 0, expanded = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        Generated g = generate_product();
        long nc[6];
        int nd = (int)rnd(0, polynomial_degree(g.product) + 1);
        if (nd > 5) nd = 5;
        for (int i = 0; i <= nd; i++) nc[i] = rnd(-9, 9);
        nc[nd] = nc[nd] ? nc[nd] : 1;
        Polynomial* num = poly_si(nc, nd);
        Expr* integrand = create_div(create_poly_expr(poly_copy(num)), create_poly_expr(poly_copy(g.product)));
        Expr* F = integrate_rootsum(integrand, "x");      // exact form, checked exactly below
        if (!F) fprintf(stderr, "    integrate failed: %s\n", integrate_error());
        assert(F != NULL);
        char* Fs0 = expr_to_string(F);
        with_rootsum += strstr(Fs0, "RootSum") != NULL;
        free(Fs0);
        if (!derivative_is(F, num, g.product)) {
            char *fs = expr_to_string(integrand), *Fs = expr_to_string(F);
            fprintf(stderr, "    d/dx F != f\n    f = %s\n    F = %s\n", fs, Fs);
            free(fs); free(Fs);
            assert(0);
        }
        expanded += check_expanded(integrand, num, g.product);
        free_expr(F);
        free_expr(integrand);
        free_polynomial(num);
        free_generated(&g);
    }
    printf("  test_prop_integrate_derivative PASSED (%d trials, %d with RootSum terms, %d expanded)\n",
           TRIALS, with_rootsum, expanded);
}

// random (a, d) with deg d in 2..7; when step > 1 both use only powers r + step·k, a
// symmetry that makes the chain over Q[t] defective (gaps between nonzero subresultants)
static RTPair random_rt_pair(void) {
    long dc[8] = { 0 }, ac[8] = { 0 };
    int step = (int)rnd(1, 3), m = step * (int)rnd(step == 1 ? 2 : 1, 7 / step), r = (int)rnd(0, step - 1);
    for (int i = 0; i < m; i += step) dc[i] = rnd(-3, 3);
    dc[m] = rnd(1, 3);
    for (int i = r; i < m; i += step) ac[i] = rnd(-3, 3);
    return (RTPair){ poly_si(dc, m), poly_si(ac, m - 1) };
}

// a == b as bivariate polynomials (missing coefficients are zero)
static bool ptx_equal(const PolyTX* a, const PolyTX* b) {
    int n = a->deg > b->deg ? a->deg : b->deg;
    for (int k = 0; k <= n; k++) {
        Polynomial* z = create_polynomial();
        bool eq = poly_equal(k <= a->deg ? a->c[k] : z, k <= b->deg ? b->c[k] : z);
        free_polynomial(z);
        if (!eq) return false;
    }
    return true;
}

// rt_chain(p) == the Sylvester-determinant definition, index by index; true if defective
static bool check_chain(const RTPair* p) {
    SubresChain ch = rt_chain(p);
    bool defective = false;
    for (int j = 0; j <= ch.m - 2; j++) {
        PolyTX ref = ref_subresultant(p, j);
        if (!ptx_equal(&ch.S[j], &ref)) {
            char *d = poly_to_string(p->d), *a = poly_to_string(p->a);
            fprintf(stderr, "    S_%d differs for d = %s, a = %s\n", j, d, a);
            assert(0);
        }
        defective |= !ptx_is_zero(&ch.S[j]) && ch.S[j].deg < j; // S_j similar to a lower one
        ptx_free(&ref);
    }
    chain_free(&ch);
    return defective;
}

// fixed chains with wide gaps (e.g. 1/(x^6+2): S_3 = S_2 = 0), then random pairs
static void test_prop_subres_chain(void) {
    const char* fixed[][2] = {
        { "1", "x^6 + 2" }, { "1", "x^4 + 1" }, { "x", "x^4 + 1" }, { "x^2", "x^6 + 1" },
        { "x^3", "x^8 + 5" }, { "1", "x^7 - 3" }, { "x + 1", "x^6 - x^3 + 2" }, { "0", "x^5 + x + 3" },
    };
    for (size_t i = 0; i < sizeof fixed / sizeof fixed[0]; i++) {
        Expr *a = parse_and_simplify(fixed[i][0]), *d = parse_and_simplify(fixed[i][1]);
        RTPair p = { d->poly, a->poly };
        check_chain(&p);
        free_expr(a); free_expr(d);
    }
    int defective = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        RTPair p = random_rt_pair();
        defective += check_chain(&p);
        free_polynomial((Polynomial*)p.d); free_polynomial((Polynomial*)p.a);
    }
    printf("  test_prop_subres_chain PASSED (%zu fixed, %d trials, %d defective)\n",
           sizeof fixed / sizeof fixed[0], TRIALS, defective);
}

// c·x^n ± e or x^(sN) ± b^N, sometimes times (x - k) or (x^2 + k)
static Polynomial* radical_denominator(void) {
    long dc[13] = { 0 }, sign = rnd(0, 1) ? 1 : -1;
    int n;
    if (rnd(0, 1)) {
        n = (int)rnd(3, 9);
        dc[n] = rnd(1, 4);
        dc[0] = sign * rnd(1, 7);
    } else {                                              // splits into rescaled cyclotomics
        int s = (int)rnd(1, 2), N = (int)rnd(3, 6);
        long b = rnd(1, 3), bN = 1;
        for (int i = 0; i < N; i++) bN *= b;
        n = s * N;
        dc[n] = 1;
        dc[0] = sign * bN;
    }
    Polynomial* d = poly_si(dc, n);
    long extra[3] = { rnd(-3, 3), rnd(0, 1), 0 };
    int shape = (int)rnd(0, 2);                           // 0: none, 1: x - k, 2: x^2 + k
    if (shape == 0) return d;
    if (shape == 1) extra[1] = 1;
    else { extra[0] = rnd(1, 5); extra[1] = 0; extra[2] = 1; }
    Polynomial* e = poly_si(extra, shape);
    Polynomial* p = poly_multiply(d, e);
    free_polynomial(d); free_polynomial(e);
    return p;
}

// denominators whose roots are known exactly: integrate() must expand RootSum, and the
// answer is checked numerically (exactly, when a RootSum is left)
static void test_prop_integrate_radicals(void) {
    int expanded = 0, kept = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        Polynomial* den = radical_denominator();
        long nc[8];
        int nd = (int)rnd(0, 6);
        for (int i = 0; i <= nd; i++) nc[i] = rnd(-5, 5);
        nc[nd] = nc[nd] ? nc[nd] : 1;
        Polynomial* num = poly_si(nc, nd);
        Expr* integrand = create_div(create_poly_expr(poly_copy(num)), create_poly_expr(poly_copy(den)));
        Expr* G = integrate(integrand, "x");
        assert(G != NULL);
        char* Gs = expr_to_string(G);
        bool has_rs = strstr(Gs, "RootSum") != NULL;
        bool ok = has_rs ? derivative_is(G, num, den) : numeric_derivative_is(G, num, den);
        if (!ok) {
            char* fs = expr_to_string(integrand);
            fprintf(stderr, "    d/dx F != f\n    f = %s\n    F = %s\n", fs, Gs);
            assert(0);
        }
        kept += has_rs;
        expanded += !has_rs && (strstr(Gs, "^(") || strstr(Gs, "pi"));
        free(Gs); free_expr(G); free_expr(integrand);
        free_polynomial(num); free_polynomial(den);
    }
    printf("  test_prop_integrate_radicals PASSED (%d trials, %d expanded, %d RootSum kept)\n",
           TRIALS, expanded, kept);
}

// P(z) in complex double precision
static double _Complex poly_at(const Polynomial* P, double _Complex z) {
    double _Complex v = 0;
    for (int k = polynomial_degree(P); k >= 0; k--) {
        Rational c;
        rat_init(&c);
        poly_coeff(&c, P, k);
        v = v * z + rat_to_double(&c);
        rat_clear(&c);
    }
    return v;
}

// every exact root that solve prints for a binomial/cyclotomic factor is a root of it,
// and there are exactly deg P of them (conjugate pairs counted twice)
static void test_prop_exact_roots(void) {
    int factors = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        Polynomial* d = radical_denominator();
        Solutions* s = solve_polynomial(d);
        for (int i = 0; i < s->num_irr; i++) {
            const Polynomial* P = s->irr[i].factor;
            RootSet rs;
            if (!known_roots(P, &rs)) continue;
            double scale = 0;
            for (const Term* t = P->head; t; t = t->next) scale += fabs(rat_to_double(&t->coeff));
            int roots = 0;
            for (int j = 0; j < rs.count; j++) {
                Rational theta = rat_from_si(rs.js[j], rs.L);
                Expr *re = root_part(&rs, &theta, TRIG_COS), *im = root_part(&rs, &theta, TRIG_SIN);
                bool ok = true;
                double a = re ? expr_eval(re, 0, &ok) : 0, b = im ? expr_eval(im, 0, &ok) : 0;
                assert(ok && cabs(poly_at(P, a + b * I)) < 1e-9 * scale);
                roots++;
                if (re) free_expr(re);
                if (im) free_expr(im);
                rat_clear(&theta);
            }
            assert(roots == polynomial_degree(P));
            root_set_free(&rs);
            factors++;
        }
        char* str = solutions_to_string(s);                   // and the printer copes with all of them
        assert(!strstr(str, "non-real roots of (") || strstr(str, "x^4"));  // only Capelli quartics left
        free(str);
        free_solutions(s);
        free_polynomial(d);
    }
    printf("  test_prop_exact_roots PASSED (%d trials, %d factors with exact roots)\n", TRIALS, factors);
}

// random rational bound p/q with |p| <= 12, q <= 4
static void random_bound(Rational* r) { rat_set_si(r, rnd(-12, 12), rnd(1, 4)); }

// definite integrals of generated integrands over random bounds: the exact value must always
// pass the built-in quadrature check (a failure leaves only the number and a note)
static void test_prop_integrate_definite(void) {
    int exact = 0, poles = 0, numeric = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        Generated g = generate_product();
        long nc[4];
        int nd = (int)rnd(0, 3);
        for (int i = 0; i <= nd; i++) nc[i] = rnd(-9, 9);
        nc[nd] = nc[nd] ? nc[nd] : 1;
        Polynomial* num = poly_si(nc, nd);
        Expr* f = create_div(create_poly_expr(poly_copy(num)), create_poly_expr(poly_copy(g.product)));
        Rational a, b;
        rat_init(&a); rat_init(&b);
        random_bound(&a);
        random_bound(&b);
        DefiniteResult r = integrate_definite(f, &(Bounds){ { &a, 0, false }, { &b, 0, false } });
        if (r.note && strstr(r.note, "internal")) {
            char* fs = expr_to_string(f);
            fprintf(stderr, "    definite integral check failed: %s on [%g, %g]\n", fs, rat_to_double(&a), rat_to_double(&b));
            assert(0);
        }
        exact += r.exact != NULL;
        poles += r.error != NULL;
        numeric += !r.error && !r.exact;
        definite_free(&r);
        rat_clear(&a); rat_clear(&b);
        free_expr(f); free_polynomial(num); free_generated(&g);
    }
    printf("  test_prop_integrate_definite PASSED (%d trials: %d exact, %d RootSum numeric, %d divergent)\n",
           TRIALS, exact, numeric, poles);
}

// p² + c with c > 0: a denominator with no real roots, so an infinite range has no pole
static Polynomial* positive_denominator(void) {
    long pc[4];
    int dp = (int)rnd(1, 3);
    for (int i = 0; i <= dp; i++) pc[i] = rnd(-4, 4);
    pc[dp] = pc[dp] ? pc[dp] : 1;
    Polynomial *p = poly_si(pc, dp), *sq = poly_multiply(p, p), *c = poly_si((long[]){ rnd(1, 6) }, 0);
    Polynomial* d = poly_add(sq, c);
    free_polynomial(p); free_polynomial(sq); free_polynomial(c);
    return d;
}

// infinite bounds on convergent integrands (deg num <= deg den - 2, no real pole) over
// (-∞, ∞), [a, ∞) and (-∞, b]: the exact limit must always pass the quadrature check
static void test_prop_integrate_infinite(void) {
    int exact = 0, numeric = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        Polynomial* den = positive_denominator();
        long nc[5];
        int nd = (int)rnd(0, polynomial_degree(den) - 2);
        for (int i = 0; i <= nd; i++) nc[i] = rnd(-9, 9);
        Polynomial* num = poly_si(nc, nd);
        Expr* f = create_div(create_poly_expr(num), create_poly_expr(den));
        Rational a, b;
        rat_init(&a); rat_init(&b);
        random_bound(&a);
        random_bound(&b);
        int kind = trial % 3;                                 // both infinite, then each side alone
        Bounds ab = { { &a, kind == 2 ? 0 : -1, false }, { &b, kind == 1 ? 0 : 1, false } };
        DefiniteResult r = integrate_definite(f, &ab);
        if (r.error || (r.note && strstr(r.note, "internal"))) {
            char* fs = expr_to_string(f);
            fprintf(stderr, "    infinite integral failed: %s (kind %d): %s\n", fs, kind, r.error ? r.error : r.note);
            assert(0);
        }
        assert(r.exact || strstr(r.note, "RootSum"));      // the limits themselves are always found
        exact += r.exact != NULL;
        numeric += !r.exact;
        definite_free(&r);
        rat_clear(&a); rat_clear(&b);
        free_expr(f);
    }
    printf("  test_prop_integrate_infinite PASSED (%d trials: %d exact, %d RootSum numeric)\n", TRIALS, exact, numeric);
}


// canonical definite values: an even integrand p(x²)/q(x²) prints the same on [a, b] and
// [-b, -a] (the antiderivative's terms arrive in another order with other arguments)
static void test_prop_definite_symmetric(void) {
    int compared = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        int k = (int)rnd(1, 4);
        long dc[9] = { 0 }, nc[9] = { 0 };
        dc[2 * k] = 1;
        dc[0] = rnd(-8, 8);
        if (rnd(0, 1)) dc[k] = rnd(-3, 3);                    // x^2k + b·x^k + c with k even below
        if (k % 2) dc[k] = 0;
        nc[0] = rnd(1, 4);
        if (k > 1 && rnd(0, 1)) nc[2] = rnd(-3, 3);
        Polynomial *num = poly_si(nc, k > 1 ? 2 : 0), *den = poly_si(dc, 2 * k);
        Expr* f = create_div(create_poly_expr(num), create_poly_expr(den));
        Rational a, b, na, nb;
        rat_init(&a); rat_init(&b); rat_init(&na); rat_init(&nb);
        rat_set_si(&a, rnd(0, 6), rnd(1, 3));
        rat_set_si(&b, rnd(7, 12), rnd(1, 3));
        rat_neg(&na, &a); rat_neg(&nb, &b);
        DefiniteResult r1 = integrate_definite(f, &(Bounds){ { &a, 0, false }, { &b, 0, false } });
        DefiniteResult r2 = integrate_definite(f, &(Bounds){ { &nb, 0, false }, { &na, 0, false } });
        if (r1.exact && r2.exact) {
            char *s1 = expr_to_string(r1.exact), *s2 = expr_to_string(r2.exact);
            if (strcmp(s1, s2) != 0) { fprintf(stderr, "    asymmetric:\n    %s\n    %s\n", s1, s2); assert(0); }
            free(s1); free(s2);
            compared++;
        }
        definite_free(&r1); definite_free(&r2);
        rat_clear(&a); rat_clear(&b); rat_clear(&na); rat_clear(&nb);
        free_expr(f);
    }
    printf("  test_prop_definite_symmetric PASSED (%d trials, %d exact pairs equal as strings)\n", TRIALS, compared);
}

// random polynomial of degree d, coefficients up to 10^big (or small rationals)
static Polynomial* random_q_poly(int d, int big) {
    Polynomial* p = create_polynomial();
    for (int i = 0; i <= d; i++) {
        Rational c;
        rat_init(&c);
        if (big) {
            char lit[64];
            snprintf(lit, sizeof lit, "%ld%09ld", rnd(1, 999999), rnd(0, 999999999));
            rat_parse_literal(&c, lit);
            if (rnd(0, 1)) rat_neg(&c, &c);
        } else rat_set_si(&c, rnd(-9, 9), rnd(1, 4));
        if (i == d && rat_is_zero(&c)) rat_set_si(&c, 1, 1);
        add_term(p, &c, i);
        rat_clear(&c);
    }
    return p;
}

static bool poly_eq(const Polynomial* a, const Polynomial* b) {
    Polynomial* d = poly_subtract(a, b);
    bool e = poly_is_zero(d);
    free_polynomial(d);
    return e;
}

// modular gcd and inverse agree with Euclid over Q: random a = g·u, b = g·v (so the gcd is
// usually g, with large or fractional coefficients), and inverses modulo random M
static void test_prop_modular_gcd(void) {
    int nontrivial = 0, inverses = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        int big = trial % 3 == 0;
        Polynomial *g = random_q_poly((int)rnd(0, 4), big), *u = random_q_poly((int)rnd(1, 6), big),
                   *v = random_q_poly((int)rnd(1, 6), big);
        Polynomial *a = poly_multiply(g, u), *b = poly_multiply(g, v);
        Polynomial *fast = modular_gcd(a, b), *slow = poly_gcd(a, b);
        assert(fast && poly_eq(fast, slow));
        nontrivial += polynomial_degree(slow) > 0;
        Polynomial* inv = modular_inverse(u, v);              // u invertible modulo v iff coprime
        if (polynomial_degree(v) > 0) {
            Polynomial* uv = poly_gcd(u, v);
            if (polynomial_degree(uv) == 0) {
                PolyBezout bz = poly_xgcd(u, v);
                Polynomial* s = poly_mod(bz.s, v);
                assert(inv && poly_eq(inv, s));
                free_polynomial(s);
                free_bezout(&bz);
                inverses++;
            }
            free_polynomial(uv);
        }
        free_polynomial(inv);
        free_polynomial(fast); free_polynomial(slow);
        free_polynomial(a); free_polynomial(b); free_polynomial(g); free_polynomial(u); free_polynomial(v);
    }
    // the first prime 2^31 - 1 is unlucky for x and x - (2^31 - 1) (both become x), and divides
    // the leading coefficient of (2^31 - 1)·x^2 + 1: the image is discarded or skipped
    Polynomial *x = poly_si((long[]){ 0, 1 }, 1), *y = poly_si((long[]){ -2147483647L, 1 }, 1);
    Polynomial* h = modular_gcd(x, y);
    assert(h && polynomial_degree(h) == 0);
    Polynomial* z = poly_si((long[]){ 1, 0, 2147483647L }, 2);
    Polynomial* hz = modular_gcd(z, x);
    assert(hz && polynomial_degree(hz) == 0);
    // x - p1·p2 looks like x for both first primes: a stable but wrong reconstruction that only
    // the exact check rejects
    Polynomial* y2 = poly_si((long[]){ -4611685975477714963L, 1 }, 1);
    Polynomial* h2 = modular_gcd(x, y2);
    assert(h2 && polynomial_degree(h2) == 0);
    // with 40-digit coefficients the gcd needs many primes, and the fifth (2147483563) is
    // unlucky for x and x - 2147483563: its longer image must be skipped, not mixed in
    Polynomial *g = random_q_poly(3, 1), *g2 = poly_multiply(g, g);
    Polynomial *gx = poly_multiply(g2, x), *y5 = poly_si((long[]){ -2147483563L, 1 }, 1), *gy = poly_multiply(g2, y5);
    Polynomial *h5 = modular_gcd(gx, gy), *m5 = poly_gcd(gx, gy);
    assert(h5 && poly_eq(h5, m5));
    free_polynomial(y2); free_polynomial(h2); free_polynomial(g); free_polynomial(g2); free_polynomial(gx);
    free_polynomial(y5); free_polynomial(gy); free_polynomial(h5); free_polynomial(m5);
    free_polynomial(x); free_polynomial(y); free_polynomial(h); free_polynomial(z); free_polynomial(hz);
    printf("  test_prop_modular_gcd PASSED (%d trials, %d nontrivial gcds, %d inverses)\n", TRIALS, nontrivial, inverses);
}

// --- exp integration (Risch) ---

static RischResult risch_str(const char* f) {
    Expr* e = parse_input(f);
    assert(e);
    RischResult r = integrate_exp(e);
    free_expr(e);
    return r;
}

// pinned antiderivatives, proofs of non-elementarity, unsupported input, and the parser
static void test_reg_integrate_exp(void) {
    const char* ok[][2] = {
        { "x*exp(x)", "(x - 1) * exp(x)" },
        { "x^2*exp(3x)", "(1/3x^2 - 2/9x + 2/27) * exp(3x)" },
        { "2x*exp(x^2)", "exp(x^2)" },
        { "(2x^2+1)*exp(x^2)", "x * exp(x^2)" },
        { "(x-1)*exp(x)/x^2", "exp(x) / x" },                     // a pole in the answer
        { "exp(-x)", "-exp(-x)" },
        { "exp(x)^2+exp(-x)", "-exp(-x) + 1/2 * exp(2x)" },
        { "(1+x)exp(x)+1/x", "x * exp(x) + ln(abs(x))" },          // the θ-free part uses LRT/Hermite
        { "exp(2x)*exp(x/2)", "2/5 * exp(5/2x)" },                 // one tower, θ = exp(x/2)
        { "exp(x)/exp(x)", "x" },
        { "x^3*exp(-x^2)", "(-1/2x^2 - 1/2) * exp(-x^2)" },
        { "-exp(-x)+2exp(x)", "exp(-x) + 2 * exp(x)" },            // unary minus before a function
        { "exp(1/x)/x^2", "-exp(1 / x)" },                          // u = 1/(x - c): exp(-u)
        { "sin(1/x)/x^2", "cos(1 / x)" },
        { "exp(2+3/(5+7*x))/(5+7*x)^3", "(1/63x + 2/441) / (x + 5/7) * exp(2 + 3 / (7x + 5))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        RischResult r = risch_str(ok[i][0]);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        free_expr(r.result);
    }
    const char* none[] = { "exp(x^2)", "exp(x)/x", "exp(x)/x^2", "exp(x)/(x^2+1)", "(x+1)*exp(x^2)",
                           "exp(1/x)", "x^3*cos(2+3/x)", "exp(11 + 13*(2 + 3*x)/(5 + 7*x))/(17 + 19*x)" };   // u = 1/(x - c)
    for (size_t i = 0; i < sizeof none / sizeof none[0]; i++) {
        RischResult r = risch_str(none[i]);
        assert(r.status == RISCH_NONELEMENTARY && r.result);
        free_expr(r.result);
    }
    const char* outside[] = { "exp(x)/(exp(7x)+2)", "exp(x)/(exp(x)+exp(x^2))", "exp(x + 1/x)", "exp(3)", "exp(exp(x))", "exp(x)^(1/2)" };
    for (size_t i = 0; i < sizeof outside / sizeof outside[0]; i++) {
        RischResult r = risch_str(outside[i]);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
    }
    const char* parsed[][2] = {                                    // parse, then canonical form
        { "x exp(x)", "x * exp(x)" }, { "2exp(x)", "2 * exp(x)" }, { "exp (x)^2", "exp(2x)" },
        { "-exp(-x)", "-exp(-x)" }, { "exp(0)*x", "x" },
        { "(exp(x)+1)/x*(x/(exp(x)+1))", "1" },                      // Henrici: products cancel
        { "x/(exp(x)+1)*(exp(x)+1)/(x+1)", "x / (x + 1)" },
        { "(exp(2x)-1)/x*(1/(exp(x)-1))", "1 / x + exp(x) / x" },
        { "1/(exp(x)+1)+exp(x)/(exp(x)+1)", "1" },                   // and sums
    };
    for (size_t i = 0; i < sizeof parsed / sizeof parsed[0]; i++) {
        Expr* e = parse_input(parsed[i][0]);
        const char* why = NULL;
        Expr* c = simplify_exp(e, &why);
        assert(c);
        expect_str(expr_to_string(c), parsed[i][1]);
        free_expr(e); free_expr(c);
    }
    printf("  test_reg_integrate_exp PASSED (%zu exact, %zu non-elementary, %zu unsupported)\n",
           sizeof ok / sizeof ok[0], sizeof none / sizeof none[0], sizeof outside / sizeof outside[0]);
}

// a random rational function with denominator (x - r)^m or 1
static Expr* random_coeff(void) {
    long nc[4];
    int nd = (int)rnd(0, 3);
    for (int i = 0; i <= nd; i++) nc[i] = rnd(-5, 5);
    Expr* num = create_poly_expr(poly_si(nc, nd));
    if (rnd(0, 2) == 0) return num;
    Polynomial* lin = poly_si((long[]){ -rnd(-3, 3), 1 }, 1);
    Polynomial* den = poly_pow(lin, (unsigned)rnd(1, 2));
    free_polynomial(lin);
    return create_div(num, create_poly_expr(den));
}

// F = Σ y_k·exp(k·v) with k in [-2, 2] \ {0}; v = c·x or c·x² + d·x (returned in *vout)
static Expr* random_exp_sum(Polynomial** vout) {
    long vc[3] = { 0, rnd(1, 3) * (rnd(0, 1) ? 1 : -1), rnd(0, 1) ? rnd(-2, 2) : 0 };
    Polynomial* v = poly_si(vc, vc[2] ? 2 : 1);
    *vout = poly_copy(v);
    Expr* F = NULL;
    for (int k = -2; k <= 2; k++) {
        if (k == 0 || rnd(0, 1)) continue;
        Rational kk = rat_from_int(k);
        Expr* t = create_mul(random_coeff(), create_exp(create_poly_expr(poly_scale(v, &kk))));
        rat_clear(&kk);
        F = F ? create_add(F, t) : t;
    }
    if (!F) F = create_mul(random_coeff(), create_exp(create_poly_expr(poly_copy(v))));
    free_polynomial(v);
    return F;
}

// equal as functions of x: the 5-point derivative of G against f, at points where two step
// sizes agree (a pole nearby makes the stencil unreliable, so such points are skipped). This
// check does not share the tower, so a wrong construction of v would show.
static bool derivative_matches(const Expr* G, const Expr* f) {
    const double xs[] = { -2.35, -1.85, -1.45, -1.15, -0.65, -0.35, 0.3, 0.6, 1.4, 1.7, 2.3, 0.85 };
    int checked = 0;                                       // poles sit at integers; exp(c·x²) grows fast
    for (size_t i = 0; i < sizeof xs / sizeof xs[0]; i++) {
        bool ok = true;
        double x0 = xs[i], v = expr_eval(f, x0, &ok), d1 = stencil(G, (Stencil){ x0, 1e-3 }, &ok),
               d2 = stencil(G, (Stencil){ x0, 5e-4 }, &ok);
        if (!ok || !isfinite(v) || fabs(v) > 1e8 || fabs(d1 - d2) > 1e-9 * (1 + fabs(v))) continue;
        if (fabs(d2 - v) > 1e-7 * (1 + fabs(v))) return false;
        checked++;
    }
    return checked >= 2;
}

// round trip: integrate(d/dx F) gives F's exp terms back exactly (the y_k are unique), and
// adding c·exp(k·v)/(x - r) to a solvable integrand makes it non-elementary, also when r is
// already a double pole of that coefficient (so the remainder test, not the simple-pole test, decides)
static void test_prop_integrate_exp(void) {
    int roundtrips = 0, rejected = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        Polynomial* v;
        Expr* F = random_exp_sum(&v);
        const char* why = NULL;
        Expr* f = differentiate_exp(F, &why);
        assert(f);
        RischResult r = integrate_exp(f);
        assert(r.status == RISCH_OK);
        const char* w1 = NULL;                                     // canonical forms spell out each
        Expr *cF = simplify_exp(F, &w1), *cI = simplify_exp(r.result, &w1); // exp(k·v), whatever the tower
        assert(cF && cI);
        expect_same_form(cI, cF);
        assert(derivative_matches(r.result, f));
        roundtrips++;
        long root = trial % 2 ? 1 : rnd(-3, 3);                   // odd trials: on a double pole of y = 1/(x-1)
        Expr* G = create_add(expr_copy(F), create_div(create_exp(create_poly_expr(poly_copy(v))), create_poly_expr(poly_si((long[]){ -1, 1 }, 1))));
        Expr* g = differentiate_exp(G, &why);
        assert(g);
        Expr* bad = create_add(expr_copy(g), create_div(create_mul(create_const(rnd(1, 5)), create_exp(create_poly_expr(poly_copy(v)))),
                                                         create_poly_expr(poly_si((long[]){ -root, 1 }, 1))));
        RischResult rb = integrate_exp(bad);
        assert(rb.status == RISCH_NONELEMENTARY);                   // always in the setting now
        rejected++;
        free_expr(rb.result);
        free_expr(G); free_expr(g); free_expr(bad);
        free_expr(r.result); free_expr(f); free_expr(F); free_polynomial(v);
    }
    printf("  test_prop_integrate_exp PASSED (%d round trips, %d non-elementary by construction)\n", roundtrips, rejected);
}

// --- ln integration (Risch, primitive case) ---

static void test_reg_integrate_log(void) {
    const char* ok[][2] = {
        { "ln(x)", "x * ln(abs(x)) - x" },
        { "ln(x)^2", "x * ln(abs(x))^2 - 2x * ln(abs(x)) + 2x" },
        { "x^2*ln(x)^3", "1/3x^3 * ln(abs(x))^3 - 1/3x^3 * ln(abs(x))^2 + 2/9x^3 * ln(abs(x)) - 2/27x^3" },
        { "ln(x)/x", "1/2 * ln(abs(x))^2" },                       // the constant d_2 from level 1
        { "ln(x)/x^2", "-ln(abs(x)) / x - 1 / x" },
        { "x*ln(x^2+1)", "1/2x^2 * ln(abs(x^2 + 1)) - 1/2x^2 + 1/2 * ln(abs(x^2 + 1))" },
        { "ln(x^2+1)", "x * ln(abs(x^2 + 1)) - 2x + 2 * atan(x)" }, // level 0 via the rational integrator
        { "2x*ln(x^2+1)/(x^2+1)", "1/2 * ln(abs(x^2 + 1))^2" },
        { "ln(1/x)*x", "-1/2x^2 * ln(abs(x)) + 1/4x^2" },          // ln(1/x) = -ln(x)
        { "ln(x^2)+ln(x)", "3x * ln(abs(x)) - 3x" },               // ln(x^2) = 2·ln(x)
        { "ln((x+1)/(x-1))", "x * ln(abs((x + 1) / (x - 1))) + ln(abs(x + 1)) + ln(abs(x - 1))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        RischResult r = risch_str(ok[i][0]);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        free_expr(r.result);
    }
    const char* none[] = { "ln(x)/(x+1)", "ln(x)^2/(x+1)", "ln(x^2+1)/x", "ln(x)^2+ln(x)/(x+1)", "ln(x)/(x^2+1)" };
    for (size_t i = 0; i < sizeof none / sizeof none[0]; i++) {
        RischResult r = risch_str(none[i]);
        assert(r.status == RISCH_NONELEMENTARY && r.result);
        free_expr(r.result);
    }
    const char* outside[] = { "ln(2x)*ln(x)", "ln(3)", "sin(x*ln(x))" };
    for (size_t i = 0; i < sizeof outside / sizeof outside[0]; i++) {
        RischResult r = risch_str(outside[i]);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
    }
    printf("  test_reg_integrate_log PASSED (%zu exact, %zu non-elementary, %zu unsupported)\n",
           sizeof ok / sizeof ok[0], sizeof none / sizeof none[0], sizeof outside / sizeof outside[0]);
}

// F = Σ_{k=1}^{3} b_k·ln(u)^k (u = x or x² + c), b_k random rational functions
static Expr* random_log_sum(long c) {
    Expr* F = NULL;
    for (int k = 1; k <= 3; k++) {
        if (k > 1 && rnd(0, 1)) continue;
        Expr* u = c ? create_add(create_pow(create_var("x"), create_const(2)), create_const(c)) : create_var("x");
        Expr* t = create_mul(random_coeff(), create_pow(create_ln(u), create_const(k)));
        F = F ? create_add(F, t) : t;
    }
    return F;
}

// round trip: ∫ d/dx F agrees with F up to a constant (checked numerically, independent of the
// tower; integrate_exp also checks its own result exactly); adding c·ln(x)/(x - r), r ≠ 0, to
// the integrand always makes it non-elementary
static void test_prop_integrate_log(void) {
    int roundtrips = 0, rejected = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        long c = trial % 2 ? rnd(1, 4) : 0;
        Expr* F = random_log_sum(c);
        const char* why = NULL;
        Expr* f = differentiate_exp(F, &why);
        assert(f);
        RischResult r = integrate_exp(f);
        assert(r.status == RISCH_OK);
        assert(derivative_matches(r.result, f));
        roundtrips++;
        if (!c) {                                                   // u = x: ln(x - r) is a new log
            long root = rnd(1, 3) * (rnd(0, 1) ? 1 : -1);
            Expr* bad = create_add(expr_copy(f), create_div(create_mul(create_const(rnd(1, 5)), create_ln(create_var("x"))),
                                                             create_poly_expr(poly_si((long[]){ -root, 1 }, 1))));
            RischResult rb = integrate_exp(bad);
            assert(rb.status == RISCH_NONELEMENTARY);
            rejected++;
            free_expr(rb.result);
            free_expr(bad);
        }
        free_expr(r.result); free_expr(f); free_expr(F);
    }
    printf("  test_prop_integrate_log PASSED (%d round trips, %d non-elementary by construction)\n", roundtrips, rejected);
}

// --- denominators in θ (Hermite reduction and the residue test) ---

static void test_reg_integrate_tower_fractions(void) {
    const char* ok[][2] = {
        { "1/(1+exp(x))", "x - ln(exp(x) + 1)" },                   // residue -1, plus deg·v' at θ^0
        { "exp(x)/(exp(x)+1)", "ln(exp(x) + 1)" },
        { "exp(x)/(exp(x)+1)^2", "-1 / (exp(x) + 1)" },             // Hermite only
        { "exp(2x)/(exp(x)+1)^3", "(-exp(x) - 1/2) / (exp(2x) + 2 * exp(x) + 1)" },
        { "1/(exp(x)-exp(-x))", "1/2 * ln(abs(exp(x) - 1)) - 1/2 * ln(exp(x) + 1)" }, // a Laurent denominator
        { "1/(x*ln(x))", "ln(abs(ln(abs(x))))" },
        { "1/(x*ln(x)^2)", "-1 / ln(abs(x))" },
        { "(2x/(x^2+1))/ln(x^2+1)", "ln(abs(ln(abs(x^2 + 1))))" },
        { "1/(x*ln(x)*(ln(x)+1))", "ln(abs(ln(abs(x)))) - ln(abs(ln(abs(x)) + 1))" },
        { "(1+exp(x))/(x+exp(x))", "ln(abs(exp(x) + x))" },         // θ-coefficients in Q[x]
        { "exp(x)/(1+exp(2x))", "atan(exp(x))" },                    // residues ±i/2
        { "1/(exp(x)+exp(-x))", "atan(exp(x))" },
        { "1/(x*(ln(x)^2+1))", "atan(ln(abs(x)))" },
        { "(ln(x)+1)/(x*ln(x)^2+x)", "1/2 * ln(abs(ln(abs(x))^2 + 1)) + atan(ln(abs(x)))" }, // 1/2 ± i/2
        { "1/(1+exp(x)+exp(2x))", "x - 1/2 * ln(exp(2x) + exp(x) + 1) - 1/3 * sqrt(3) * atan(1/3 * sqrt(3) * (2 * exp(x) + 1))" },
        { "1/(x*(ln(x)^2+3))", "1/3 * sqrt(3) * atan(1/3 * sqrt(3) * ln(abs(x)))" }, // ±i/√3: Rioboo with κ = √3/3
        { "exp(x)/(exp(2x)-2)", "-1/4 * sqrt(2) * ln(exp(x) + sqrt(2)) + 1/4 * sqrt(2) * ln(abs(exp(x) - sqrt(2)))" }, // real ±√2/4
        { "x*exp(x^2)/(exp(2x^2)+1)", "1/2 * atan(exp(x^2))" },
        { "exp(x)*(exp(2x)+3)/(exp(2x)+1)^2", "exp(x) / (exp(2x) + 1) + 2 * atan(exp(x))" }, // Hermite, then atan
        { "exp(2x)/(exp(4x)+1)", "1/2 * atan(exp(2x))" },
        { "-(exp(3x)+2exp(2x))/(exp(4x)+exp(2x)+2exp(x)+1)",          // g_α of degree 2: Rioboo's general step
          "atan(exp(3x) - exp(2x) + exp(x) + 1) - atan(exp(x) - 1)" },
        { "(-ln(x)^2-2ln(x))/(x*(ln(x)^4+3ln(x)^2+6ln(x)+3))",          // the same with κ = √3/3
          "1/3 * sqrt(3) * atan(1/3 * sqrt(3) * (ln(abs(x))^3 - ln(abs(x))^2 + 3 * ln(abs(x)) + 3)) - 1/3 * sqrt(3) * atan(1/3 * sqrt(3) * (ln(abs(x)) - 1))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        RischResult r = risch_str(ok[i][0]);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        free_expr(r.result);
    }
    const char* none[] = { "1/ln(x)", "x/(1+exp(x))", "1/(exp(x)+x)", "ln(x)/(ln(x)+1)", "exp(x)/(exp(x)+x)^2", "1/(exp(x^2)+1)" };
    for (size_t i = 0; i < sizeof none / sizeof none[0]; i++) {
        RischResult r = risch_str(none[i]);
        assert(r.status == RISCH_NONELEMENTARY && r.result);
        free_expr(r.result);
    }
    const char* roots[][2] = {                                     // residues of degree 3 .. 6: RootSum over θ, checked numerically
        { "exp(x)/(exp(3x)+2)", "RootSum(108t^3 - 1, t -> t * ln(exp(x) + 6 * t))" },
        { "1/(x*(ln(x)^3+2))", "RootSum(108t^3 - 1, t -> t * ln(ln(abs(x)) + 6 * t))" },
        { "1/(1+exp(x)+exp(3x))", "x + RootSum(31t^3 + 31t^2 + 9t + 1, t -> t * ln(exp(x) - 3 - 31/2 * t - 31/2 * t^2))" },
        { "1/(x*(ln(x)^4+ln(x)+1))",                                    // a quartic, every slice of g_α nonzero
          "RootSum(229t^4 + 18t^2 + 8t + 1, t -> t * ln(ln(abs(x)) + 27/64 + 391/64 * t - 687/64 * t^2 + 2061/64 * t^3))" },
        { "x*exp(x^2)/(exp(3x^2)+exp(x^2)+1)", "RootSum(248t^3 - 6t - 1, t -> t * ln(exp(x^2) + 4/9 + 62/9 * t - 248/9 * t^2))" },
        { "exp(x)/(exp(6x)+2)", "RootSum(1492992t^6 + 1, t -> t * ln(exp(x) + 12 * t))" },   // degree 6, the limit
    };
    for (size_t i = 0; i < sizeof roots / sizeof roots[0]; i++) {
        Expr* f = parse_input(roots[i][0]);
        RischResult r = integrate_exp(f);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), roots[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* outside[] = { "exp(x)/(exp(7x)+2)", "1/(x*(ln(x)^7+2))" };   // residues of degree 7
    for (size_t i = 0; i < sizeof outside / sizeof outside[0]; i++) {
        RischResult r = risch_str(outside[i]);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
    }
    printf("  test_reg_integrate_tower_fractions PASSED (%zu exact, %zu RootSums, %zu non-elementary, %zu unsupported)\n",
           sizeof ok / sizeof ok[0], sizeof roots / sizeof roots[0], sizeof none / sizeof none[0], sizeof outside / sizeof outside[0]);
}

// θ for a trial: exp(±x), exp(2x), exp(x²), ln(x) or ln(x² + 1)
static Expr* random_theta(int kind) {
    Expr* x = create_var("x");
    switch (kind) {
        case 0: return create_exp(rnd(0, 1) ? x : create_neg(x));
        case 1: return create_exp(create_mul(create_const(2), x));
        case 2: return create_exp(create_pow(x, create_const(2)));
        case 3: return create_ln(x);
        default: return create_ln(create_add(create_pow(x, create_const(2)), create_const(1)));
    }
}

// a + b·x with small integers, a ≠ 0 when b = 0
static Expr* small_linear(void) {
    long a = rnd(-3, 3), b = rnd(0, 2) ? 0 : rnd(-2, 2);
    if (!a && !b) a = 1;
    return create_poly_expr(poly_si((long[]){ a, b }, 1));
}

// θ + c: c a nonzero integer
static Expr* shifted_theta(int kind) {
    long c = rnd(1, 3) * (rnd(0, 1) ? 1 : -1);
    return create_add(random_theta(kind), create_const(c));
}

// D(θ)·(c1·θ + c0)/(θ³ + a·θ + b), b ≠ 0: residues (c1·β + c0)/q'(β) (times β for exp) are constants, so
// the integrand stays elementary, through a RootSum when q is irreducible
static Expr* cubic_residue_term(int kind) {
    const char* why = NULL;
    Expr* T = random_theta(kind);
    Expr* dT = differentiate_exp(T, &why);
    assert(dT);
    long b = rnd(1, 3) * (rnd(0, 1) ? 1 : -1);
    Expr* q = create_add(create_add(create_pow(expr_copy(T), create_const(3)), create_mul(create_const(rnd(-2, 2)), expr_copy(T))), create_const(b));
    Expr* p = create_add(create_mul(create_const(rnd(-2, 2)), expr_copy(T)), create_const(rnd(1, 3)));
    free_expr(T);
    return create_div(create_mul(dT, p), q);
}

// F = A/B^m + c·ln(G) + a·θ (+ atan(√e·Q/P)/√e on 2 of 3 trials, P = 1 or quadratic in θ) with
// B, G linear or quadratic in θ: the integrand f = F' (built
// from the pieces, since ln(G) is outside the input setting) integrates back to F up to a
// constant, checked numerically (on 1 of 4 trials plus a cubic-residue term, cubic_residue_term);
// adding x/(θ + r) for θ = exp(c·x), or 1/(θ + r) for exp(x²)
// and ln (residues -1/(2r·x), 1/L), makes it non-elementary
static void test_prop_integrate_tower_fractions(void) {
    int roundtrips = 0, rejected = 0, rootsums = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        int kind = trial % 5;
        Expr* B = shifted_theta(kind);
        if (rnd(0, 1)) B = create_mul(B, shifted_theta(kind));
        Expr* A = create_add(create_mul(small_linear(), random_theta(kind)), small_linear());
        Expr* rat = create_div(A, create_pow(B, create_const(rnd(1, 2))));
        Expr* part = create_add(rat, create_mul(small_linear(), random_theta(kind)));
        Expr* G = shifted_theta(kind);
        const char* why = NULL;
        Expr *dpart = differentiate_exp(part, &why), *dG = differentiate_exp(G, &why);
        assert(dpart && dG);
        long c = rnd(1, 3) * (rnd(0, 1) ? 1 : -1);
        Expr* f = create_add(dpart, create_div(create_mul(create_const(c), dG), G));
        if (trial % 3) {                                            // + (P·Q' - Q·P')/(P² + e·Q²): atan(√e·Q/P)/√e
            Expr* P = trial % 3 == 1 ? create_const(1) : create_add(create_pow(random_theta(kind), create_const(2)), create_const(rnd(1, 3)));
            Expr* Q = shifted_theta(kind);                          // P = 1: residues ±i/(2√e); P quadratic: Rioboo's general step
            Expr *dP = differentiate_exp(P, &why), *dQ = differentiate_exp(Q, &why);
            Expr* W = create_sub(create_mul(expr_copy(P), dQ), create_mul(expr_copy(Q), dP));
            Expr* q = create_add(create_pow(P, create_const(2)), create_mul(create_const(rnd(1, 3)), create_pow(Q, create_const(2))));
            f = create_add(f, create_div(W, q));
        }
        if (trial % 4 == 0) f = create_add(f, cubic_residue_term(kind));
        RischResult r = integrate_exp(f);
        assert(r.status == RISCH_OK);
        assert(derivative_matches(r.result, f));
        roundtrips++;
        rootsums += expr_has_rootsum(r.result);
        Expr* extra = kind < 2 ? create_var("x") : create_const(1); // residue -x/(r·v') or 1/(r·v'), 1/L
        Expr* bad = create_add(expr_copy(f), create_div(extra, shifted_theta(kind)));
        RischResult rb = integrate_exp(bad);
        assert(rb.status == RISCH_NONELEMENTARY);
        rejected++;
        free_expr(rb.result); free_expr(bad);
        free_expr(r.result); free_expr(f); free_expr(part);
    }
    printf("  test_prop_integrate_tower_fractions PASSED (%d round trips, %d with a RootSum, %d non-elementary by construction)\n", roundtrips, rootsums, rejected);
}

// --- sin and cos: exponential sums over Q(i)(x) ---

static void test_reg_integrate_trig(void) {
    const char* ok[][2] = {
        { "x*sin(x)", "sin(x) - x * cos(x)" },
        { "x*cos(x)", "x * sin(x) + cos(x)" },
        { "sin(x)^2", "1/2x - 1/4 * sin(2x)" },                     // the e^0 part by the rational integrator
        { "sin(x)*cos(x)", "-1/4 * cos(2x)" },
        { "sin(2x)*cos(3x)", "1/2 * cos(x) - 1/10 * cos(5x)" },
        { "sin(x)^3", "-3/4 * cos(x) + 1/12 * cos(3x)" },
        { "exp(x)*cos(x)", "1/2 * exp(x) * sin(x) + 1/2 * exp(x) * cos(x)" },
        { "x*exp(x)*sin(x)", "1/2x * exp(x) * sin(x) + (-1/2x + 1/2) * exp(x) * cos(x)" },
        { "x^2*sin(3x)", "2/9x * sin(3x) + (-1/3x^2 + 2/27) * cos(3x)" },
        { "x*cos(x^2)", "1/2 * sin(x^2)" },
        { "sin(x+1)", "-cos(x + 1)" },                                // a constant inside is fine
        { "(x*cos(x)-sin(x))/x^2", "sin(x) / x" },                    // double pole: h = x
        { "exp(x)*exp(x^2)*(2x+1)", "exp(x^2 + x)" },                 // exponents add: one term
        { "exp(x)*sin(x)^2", "1/2 * exp(x) - 1/5 * exp(x) * sin(2x) - 1/10 * exp(x) * cos(2x)" },
        { "sin(x)/exp(x)", "-1/2 * exp(-x) * sin(x) - 1/2 * exp(-x) * cos(x)" },          // 1/e^w = e^{-w}
        { "cos(x)*exp(x)^(-2)", "1/5 * exp(-2x) * sin(x) - 2/5 * exp(-2x) * cos(x)" },     // negative power
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        RischResult r = risch_str(ok[i][0]);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        free_expr(r.result);
    }
    const char* none[] = { "sin(x)/x", "cos(x^2)", "exp(-x)*sin(x)/x", "exp(x)+exp(x^2)", "exp(x)*cos(x)/(x+1)", "sin(x)/(x^2+1)",
                           "sin(1/x)" };
    for (size_t i = 0; i < sizeof none / sizeof none[0]; i++) {
        RischResult r = risch_str(none[i]);
        assert(r.status == RISCH_NONELEMENTARY && r.result);
        free_expr(r.result);
    }
    const char* outside[] = { "exp(x)/(1+cos(x))", "1/(1+cos(x)+cos(x^2))", "sin(x + 1/x)", "cos(1)*x", "sin(x*ln(x))", "sin(sin(x))" };
    for (size_t i = 0; i < sizeof outside / sizeof outside[0]; i++) {
        RischResult r = risch_str(outside[i]);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
    }
    const char* simp[][2] = {                                        // canonical forms
        { "sin(x)^2+cos(x)^2", "1" }, { "2sin(x)cos(x)", "sin(2x)" }, { "cos(x)^2-sin(x)^2", "cos(2x)" },
        { "sin(-x)", "-sin(x)" }, { "cos(-x)", "cos(x)" }, { "exp(x)*exp(-x)", "1" },
        { "sin(x)^2+2", "5/2 - 1/2 * cos(2x)" },                      // a constant prints without "* 1"
    };
    for (size_t i = 0; i < sizeof simp / sizeof simp[0]; i++) {
        Expr* raw = parse_input(simp[i][0]);
        const char* why = NULL;
        Expr* s = simplify_exp(raw, &why);
        assert(s);
        expect_str(expr_to_string(s), simp[i][1]);
        free_expr(s); free_expr(raw);
    }
    printf("  test_reg_integrate_trig PASSED (%zu exact, %zu non-elementary, %zu unsupported, %zu identities)\n",
           sizeof ok / sizeof ok[0], sizeof none / sizeof none[0], sizeof outside / sizeof outside[0], sizeof simp / sizeof simp[0]);
}

// two levels: θ2 = ln(u) over K1 = Q(x)(exp(x)) or Q(x)(ln(x)), polynomials in θ2. Each answer
// is also checked numerically; the proofs exercise each way a level can fail
static void test_reg_integrate_tower2(void) {
    const char* ok[][2] = {
        { "exp(x)*(ln(x)+1/x)", "exp(x) * ln(abs(x))" },                                     // c = 0
        { "ln(ln(x))/x", "ln(abs(x)) * ln(abs(ln(abs(x)))) - ln(abs(x))" },                  // the tower only inside u
        { "ln(ln(x))/(x*ln(x))", "1/2 * ln(abs(ln(abs(x))))^2" },                            // c from the simple part
        { "(exp(x)+1/x)*ln(x)+exp(x)/x", "1/2 * ln(abs(x))^2 + exp(x) * ln(abs(x))" },       // c from the θ1^0 part
        { "(1/x+1/(x+1))*ln(x+1)+ln(x)/(x+1)", "ln(abs(x + 1)) * ln(abs(x)) + 1/2 * ln(abs(x + 1))^2" }, // d·L1
        { "ln(x)+ln(x+1)", "x * ln(abs(x + 1)) + x * ln(abs(x)) - 2x + ln(abs(x + 1))" },
        { "exp(x)*ln(exp(x)+1)", "exp(x) * ln(exp(x) + 1) - exp(x) + ln(exp(x) + 1)" },     // level 0 has a log in exp
        { "1/((x+1)*ln(x)) - ln(x+1)/(x*ln(x)^2)", "ln(abs(x + 1)) / ln(abs(x))" },          // a Hermite part in θ1
        { "1/(x*(exp(x)+1)) - exp(x)*ln(x)/(exp(x)+1)^2", "ln(abs(x)) / (1 + exp(x))" },
        { "exp(-x)*(1/x - ln(x))", "exp(-x) * ln(abs(x))" },                                 // a negative power of exp
        { "1/(x*ln(x)*ln(ln(x)))", "ln(abs(ln(abs(ln(abs(x))))))" },                         // θ2 in a denominator: residue 1
        { "1/(x*ln(x)*(ln(ln(x))+1)^2)", "-1 / (ln(abs(ln(abs(x)))) + 1)" },                 // Hermite over K1[θ2]
        { "(1/x+exp(x))/(ln(x)+exp(x))", "ln(abs(ln(abs(x)) + exp(x)))" },
        { "1/((x+1)*ln(x+1)) + 1/(x*ln(x))", "ln(abs(ln(abs(x + 1)))) + ln(abs(ln(abs(x))))" },
        { "1/(x*ln(x)*ln(ln(x))*(ln(ln(x))+1))", "-ln(abs(ln(abs(ln(abs(x)))) + 1)) + ln(abs(ln(abs(ln(abs(x))))))" }, // residues ±1
        { "(ln(ln(x)) + 1/ln(x))/(x*ln(ln(x)) + 1)", "ln(abs(x)) + ln(abs(ln(abs(ln(abs(x)))) + 1 / x))" },   // lc(den) = x
        { "1/(x*ln(x)*ln(ln(x))) - 1/(x*ln(x)*(ln(ln(x))+1)^2)",                            // residue 0 after Hermite: no 0·ln
          "1 / (ln(abs(ln(abs(x)))) + 1) + ln(abs(ln(abs(ln(abs(x))))))" },
        { "1/(x*ln(x)*(ln(ln(x))^2+1))", "atan(ln(abs(ln(abs(x)))))" },                    // residues ±i/2
        { "1/(x*ln(x)*(ln(ln(x))^2-2))",                                                     // ±√2/4: a real pair
          "-1/4 * sqrt(2) * ln(abs(ln(abs(ln(abs(x)))) + sqrt(2))) + 1/4 * sqrt(2) * ln(abs(ln(abs(ln(abs(x)))) - sqrt(2)))" },
        { "(ln(ln(x))+1)/(x*ln(x)*(ln(ln(x))^2+2))",                                       // a ≠ 0: a·ln|N| too
          "1/2 * ln(abs(ln(abs(ln(abs(x))))^2 + 2)) + 1/2 * sqrt(2) * atan(1/2 * sqrt(2) * ln(abs(ln(abs(x)))))" },
        { "(ln(x)/(x+1)-ln(x+1)/x)/(ln(x)^2+ln(x+1)^2)", "atan(ln(abs(x + 1)) / ln(abs(x)))" },   // Q with a K1 coefficient
        { "(exp(x)*ln(x)+exp(x)/x)/(1+exp(2x)*ln(x)^2)", "atan(exp(x) * ln(abs(x)))" },
        { "ln(ln(x))/(x*ln(x)*(ln(ln(x))^4+1))", "1/2 * atan(ln(abs(ln(abs(x))))^2)" },     // deg g_α = 2: LogToAtan steps
        { "1/(x*ln(x)*(ln(ln(x))^2+1)*(ln(ln(x))^2-3))",                                   // a complex and a real pair
          "-1/4 * atan(ln(abs(ln(abs(x))))) - 1/24 * sqrt(3) * ln(abs(ln(abs(ln(abs(x)))) + sqrt(3))) + 1/24 * sqrt(3) * ln(abs(ln(abs(ln(abs(x)))) - sqrt(3)))" },
        { "1/(x*ln(x)*ln(ln(x))*(ln(ln(x))^2+1))",                                          // rational and quadratic
          "-1/2 * ln(abs(ln(abs(ln(abs(x))))^2 + 1)) + ln(abs(ln(abs(ln(abs(x))))))" },
        { "1/(x*ln(x)*(ln(ln(x))^3-2))", "RootSum(108t^3 - 1, t -> t * ln(ln(abs(ln(abs(x)))) - 6 * t))" },   // cubic residues
        { "1/(x*ln(x)*(ln(ln(x))^3+ln(ln(x))+1))",
          "RootSum(31t^3 - 3t - 1, t -> t * ln(ln(abs(ln(abs(x)))) + 4/9 + 31/9 * t - 62/9 * t^2))" },
        { "-ln(x)*(ln(x)*x-ln(x+1)*x-ln(x+1))/(x*(2*ln(x)^3-ln(x+1)^3)*(x+1))",                 // a K1 coefficient in g_α
          "RootSum(108t^3 - 1, t -> t * ln(ln(abs(x + 1)) - 6 * ln(abs(x)) * t))" },
        { "(exp(x)*ln(x)+exp(x)/x)/(exp(3x)*ln(x)^3+2)", "RootSum(108t^3 - 1, t -> t * ln(ln(abs(x)) + 6 * exp(-x) * t))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_exp(f);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* none[] = { "exp(x)*ln(x)", "x*exp(x)*ln(x)", "ln(ln(x))", "ln(x)*ln(x+1)", "ln(exp(x)+1)", "x*ln(x)*ln(x+1)",
                           "ln(x)/ln(x+1)",                         // a polynomial in ln(x) over Q(x)(ln(x+1)): level 1 is ∫ 1/ln(x+1)
                           "ln(x+1)/exp(x)", "1/(ln(x)*ln(x+1))", "1/(ln(x+1)*ln(x))",   // both orientations
                           "ln(x+1)/(x*ln(x)^2)", "1/(ln(x)+ln(x+1))", "ln(ln(x))^(-1)",   // residues not constant
                           "1/(ln(x)*(ln(x+1)^2+1))", "exp(x)/(x*(ln(x)^2+exp(2x)))" };     // ... over a quadratic
    for (size_t i = 0; i < sizeof none / sizeof none[0]; i++) {
        RischResult r = risch_str(none[i]);
        assert(r.status == RISCH_NONELEMENTARY && r.result);
        free_expr(r.result);
    }
    const char* outside[] = { "ln(x)*ln(2x)", "exp(x)*ln(exp(x))",                       // θ2 in K1
                              "1/(x*ln(x)*(ln(ln(x))^7-2))",                             // residues of degree 7
                              "ln(ln(ln(x)))", "exp(x)*ln(x)*ln(x+1)" };                 // three levels
    for (size_t i = 0; i < sizeof outside / sizeof outside[0]; i++) {
        RischResult r = risch_str(outside[i]);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
    }
    printf("  test_reg_integrate_tower2 PASSED (%zu exact, %zu non-elementary, %zu unsupported)\n",
           sizeof ok / sizeof ok[0], sizeof none / sizeof none[0], sizeof outside / sizeof outside[0]);
}

// a random element (c1·θ1 + c0)/(θ1 + c2) or c1·θ1 + c0 of K1 = Q(x)(θ1), θ1 = exp(x), small integers c_i
static KFrac random_k1(void) {
    LPoly n = { 0, 0, NULL };
    for (int i = 0; i < 2; i++) {
        QFn c = qfn_const(rnd(-3, 3), 1);
        LPoly t = lpoly_term(c, i), s2 = lpoly_add(&n, &t, 1);
        lpoly_free(&n); lpoly_free(&t);
        n = s2;
    }
    LPoly d = kp_one();
    if (rnd(0, 1)) {
        LPoly t = lpoly_term(qfn_const(1, 1), 1), c = lpoly_term(qfn_const(rnd(1, 3), 1), 0), a = lpoly_add(&t, &c, 1);
        lpoly_free(&d); lpoly_free(&t); lpoly_free(&c);
        d = a;
    }
    return kfrac_make(n, d, TOWER_EXP);
}

// a random monic-free polynomial of degree deg in θ2 over K1
static K2Poly random_k2(int deg) {
    K2Poly p = k2_zeros(0, TOWER_EXP);
    for (int k = 0; k <= deg; k++) k2_accumulate(&p, k, random_k1());
    k2_trim(&p);                                                     // a zero draw on top
    if (k2_deg(&p) < deg) k2_accumulate(&p, deg, kfrac_make(kp_one(), kp_one(), TOWER_EXP));
    return p;
}

static bool k2_equal(const K2Poly* a, const K2Poly* b) {
    K2Poly d = k2_add(a, b, -1);
    bool z = d.n == 0;
    k2_free(&d);
    return z;
}

// the kpoly_tmpl.h algorithms over K1 = Q(x)(exp(x)): a = q·b + r with deg r < deg b, gcd(a·c, b·c)
// = monic c for coprime random a, b, s·a + t·b = 1 for a and a + 1, and Yun's parts of c²·b multiply back
static void test_prop_k2poly(void) {
    for (int trial = 0; trial < TRIALS / 10; trial++) {          // few: Euclid over K1 is costly
        K2Poly a = random_k2((int)rnd(1, 2)), b = random_k2(1), c = random_k2(1);
        K2Div d = k2_divmod(&a, &b);
        K2Poly qb = k2_mul(&d.q, &b), back = k2_add(&qb, &d.r, 1);
        assert(k2_equal(&back, &a) && k2_deg(&d.r) < k2_deg(&b));
        K2Poly ac = k2_mul(&a, &c), bc = k2_mul(&b, &c), g = k2_gcd(&ac, &bc), cm = k2_monic(&c), r1 = k2_exact_div(&ac, &g), r2 = k2_exact_div(&bc, &g);
        K2Poly g1 = k2_gcd(&a, &b);
        if (k2_deg(&g1) == 0) assert(k2_equal(&g, &cm));      // gcd(a, b) = 1 for almost every draw
        K2Poly back1 = k2_mul(&r1, &g);
        assert(k2_equal(&back1, &ac));
        K2Poly one = k2_const(kfrac_make(kp_one(), kp_one(), TOWER_EXP), TOWER_EXP), a1 = k2_add(&a, &one, 1);
        K2Bezout z = k2_bezout(&a, &a1, &one);
        K2Poly sa = k2_mul(&z.s, &a), ta = k2_mul(&z.t, &a1), sum = k2_add(&sa, &ta, 1);
        assert(k2_equal(&sum, &one) && k2_deg(&z.s) < k2_deg(&a1));
        K2Poly sq = k2_mul(&cm, &cm), D = k2_copy(&sq), sfd = k2_mul(&D, &b), m = k2_monic(&sfd);  // c²·b
        K2SquareFree sf = k2_square_free(&m);
        K2Poly prod = k2_copy(&one);
        for (int i = 0; i < sf.m; i++)
            for (int j = 0; j <= i; j++) { K2Poly t = k2_mul(&prod, &sf.f[i]); k2_free(&prod); prod = t; }
        assert(k2_equal(&prod, &m));
        K2Poly* all[] = { &a, &b, &c, &qb, &back, &ac, &bc, &g, &cm, &r1, &r2, &g1, &back1, &one, &a1, &sa, &ta, &sum, &sq, &D, &sfd, &m, &prod };
        for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) k2_free(all[i]);
        k2div_free(&d); k2bezout_free(&z); k2sf_free(&sf);
    }
    printf("  test_prop_k2poly PASSED (%d trials: divmod, gcd, bezout, square-free over Q(x)(exp(x)))\n", TRIALS / 10);
}

// d/dx of e built from x, constants, + - · /, integer powers, exp and ln (for the two-level test)
static Expr* deriv(const Expr* e) {
    switch (e->type) {
        case EXPR_CONST: return create_const(0);
        case EXPR_VAR: return create_const(1);
        case EXPR_POLY: return create_poly_expr(poly_derivative(e->poly));
        case EXPR_NEG: return create_neg(deriv(e->operand));
        case EXPR_EXP: return create_mul(expr_copy(e), deriv(e->fn_arg));
        case EXPR_LN: return create_div(deriv(e->ln_arg), expr_copy(e->ln_arg));
        case EXPR_BINOP: {
            const Expr *l = e->binop.left, *r = e->binop.right;
            switch (e->binop.op) {
                case OP_ADD: return create_add(deriv(l), deriv(r));
                case OP_SUB: return create_sub(deriv(l), deriv(r));
                case OP_MUL: return create_add(create_mul(deriv(l), expr_copy(r)), create_mul(expr_copy(l), deriv(r)));
                case OP_DIV: return create_div(create_sub(create_mul(deriv(l), expr_copy(r)), create_mul(expr_copy(l), deriv(r))),
                                               create_pow(expr_copy(r), create_const(2)));
                case OP_POW: return create_mul(create_mul(expr_copy(r), create_pow(expr_copy(l), create_sub(expr_copy(r), create_const(1)))), deriv(l));
            }
        }
        default: assert(0); return NULL;
    }
}

// random F = Σ_{k=0}^{2} c_k(x)·θ1^j_k·θ2^k in one of four two-level towers; integrate(F') must give
// an answer whose derivative is F' (checked numerically), and F' + g, g a non-elementary
// integrand of the same towers, must be proved non-elementary
// D(atan(r·θ2)) = r·D(θ2)/(1 + r²·θ2²) or D(ln(θ2² + r)) = 2·θ2·D(θ2)/(θ2² + r): quadratic residues
static Expr* quadratic_tower2_term(const char* th2) {
    long r = rnd(1, 2);
    Expr* t = parse_input(th2), *d = deriv(t), *t2 = create_pow(expr_copy(t), create_const(2));
    if (rnd(0, 1)) {
        free_expr(t);
        return create_div(create_mul(create_const(r), d), create_add(create_const(1), create_mul(create_const(r * r), t2)));
    }
    return create_div(create_mul(create_const(2), create_mul(t, d)), create_add(t2, create_const(r)));
}

// D(θ2)·(c1·θ2 + c0)/(θ2³ + a·θ2 + b), b ≠ 0: constant residues (c1·β + c0)/q'(β), a RootSum when q is irreducible
static Expr* cubic_tower2_term(const char* th2) {
    Expr* t = parse_input(th2), *d = deriv(t);
    long b = rnd(1, 3) * (rnd(0, 1) ? 1 : -1);
    Expr* q = create_add(create_add(create_pow(expr_copy(t), create_const(3)), create_mul(create_const(rnd(-2, 2)), expr_copy(t))), create_const(b));
    Expr* p = create_add(create_mul(create_const(rnd(-2, 2)), t), create_const(rnd(1, 3)));
    return create_div(create_mul(d, p), q);
}

static void test_prop_integrate_tower2(void) {
    const char* towers[][3] = {                                    // θ1, θ2, a non-elementary g
        { "exp(x)", "ln(x)", "exp(x)*ln(x)" }, { "ln(x)", "ln(x+1)", "ln(x)*ln(x+1)" },
        { "ln(x)", "ln(ln(x))", "ln(ln(x))" }, { "exp(x)", "ln(exp(x)+1)", "ln(exp(x)+1)" },
    };
    int roundtrips = 0, rejected = 0, rootsums = 0;
    for (int trial = 0; trial < TRIALS / 2; trial++) {
        const char* const* tw = towers[rnd(0, 3)];
        Expr* F = NULL, *extra = NULL;
        bool den = false;                                         // a θ2 denominator so far (the cap is degree 6)
        for (int k = 0; k <= 2; k++) {
            if (k < 2 && !rnd(0, 2)) continue;
            Expr* t = create_mul(create_poly_expr(poly_si((long[]){ rnd(-2, 2), rnd(0, 2) }, 1)), parse_input(tw[0]));
            long shape = rnd(0, 2);                               // θ1², θ1, or θ1/(θ1 + 2): a Hermite part in θ1
            if (shape == 0) t = create_mul(t, parse_input(tw[0]));
            if (shape == 2) t = create_div(t, create_add(parse_input(tw[0]), create_const(2)));
            for (int i = 0; i < k; i++) t = create_mul(t, parse_input(tw[1]));
            if (k == 2 && !rnd(0, 5)) {                               // θ2 below (Hermite): c·θ2²/(θ2 + 3)
                free_expr(t);
                den = true;
                t = create_div(create_mul(create_const(rnd(1, 2)), create_pow(parse_input(tw[1]), create_const(2))),
                               create_add(parse_input(tw[1]), create_const(3)));
            }
            if (k == 1 && !rnd(0, 5)) {                               // quadratic residues, added to f directly
                free_expr(t);
                Expr* q = quadratic_tower2_term(tw[1]);
                extra = extra ? create_add(extra, q) : q;
                den = true;
                continue;
            }
            F = F ? create_add(F, t) : t;
        }
        if (trial % 4 == 0 && !den) {                             // cubic residues: a RootSum over K1
            Expr* c = cubic_tower2_term(tw[1]);
            extra = extra ? create_add(extra, c) : c;
        }
        Expr* f = F ? deriv(F) : create_const(0);
        if (extra) f = create_add(f, extra);
        RischResult r = integrate_exp(f);
        if (r.status != RISCH_OK) { char* s = expr_to_string(f); fprintf(stderr, "tower2 f = %s: %s\n", s, r.reason ? r.reason : "-"); free(s); }
        assert(r.status == RISCH_OK);
        assert(derivative_matches(r.result, f));
        roundtrips++;
        rootsums += expr_has_rootsum(r.result);
        Expr* bad = create_add(expr_copy(f), parse_input(tw[2]));
        RischResult rb = integrate_exp(bad);
        assert(rb.status == RISCH_NONELEMENTARY);
        rejected++;
        free_expr(rb.result); free_expr(bad);
        free_expr(r.result); free_expr(f); if (F) free_expr(F);
    }
    printf("  test_prop_integrate_tower2 PASSED (%d round trips, %d with a RootSum, %d non-elementary by construction)\n", roundtrips, rootsums, rejected);
}

// denominators in sin/cos: θ = tan(x) (Bioche) or tan(x/2); normal part, polynomial part
// (p1·θ = c·D(ln(1 + θ²))) and special part (expsum), each with answers and proofs; an integrand odd in sin or cos
// also by u = cos x or sin x (paramsubst.c), that answer kept when shorter
static void test_reg_integrate_tan(void) {
    const char* ok[][2] = {
        { "tan(x)", "-ln(abs(cos(x)))" },                                 // p1 = 1: -ln|cos|
        { "1/cos(x)^2", "tan(x)" },                                       // polynomial reduction
        { "tan(x)^3", "1/2 * tan(x)^2 + ln(abs(cos(x)))" },
        { "1/(1+cos(x))", "tan(1/2x)" },                                  // half angle
        { "1/(1+cos(x))^2", "1/6 * tan(1/2x)^3 + 1/2 * tan(1/2x)" },
        { "x/(1+cos(x))", "x * tan(1/2x) + 2 * ln(abs(cos(1/2x)))" },     // p1 = -x reduced away
        { "1/sin(x)", "ln(abs(tan(1/2x)))" },                             // ln|cos| does not cancel: kept in tan
        { "cos(x)/(1+sin(x))", "ln(abs(1 + sin(x)))" },                   // logs rewritten in sin/cos
        { "1/(1+tan(x))", "1/2x + 1/2 * ln(abs(sin(x) + cos(x)))" },      // all three parts
        { "x*cos(x)+tan(x)", "x * sin(x) + cos(x) - ln(abs(cos(x)))" },   // with a special part
        { "x*sin(x)+1/(1+cos(x))", "sin(x) - x * cos(x) + tan(1/2x)" },
        { "1/(2+cos(x))", "2/3 * sqrt(3) * atan(1/3 * sqrt(3) * tan(1/2x))" }, // complex residues: Rioboo
        { "1/(5+3cos(x))", "1/2 * atan(1/2 * tan(1/2x))" },
        { "1/(1+sin(x)^2)", "1/2 * sqrt(2) * atan(sqrt(2) * tan(x))" },
        { "1/(cos(x)+2sin(x)+3)", "atan(tan(1/2x) + 1)" },
        { "1/sin(x)^3", "1/8 * tan(1/2x)^2 - 1/8 / (tan(1/2x)^2) + 1/2 * ln(abs(tan(1/2x)))" }, // printed in sin, cos: 16 leaves
        { "(1+cos(x))/(x+sin(x))", "ln(abs(x + sin(x)))" },
        { "1/(2+sin(-x))", "2/3 * sqrt(3) * atan(1/3 * sqrt(3) * (2 * tan(1/2x) - 1))" }, // sin(-x) = -sin(x)
        { "sin(-x)/(2+cos(x))", "ln(abs(2 + cos(x)))" },
        { "tan(x)*(1/cos(x))^3", "1/3 / (cos(x)^3)" },                  // odd in sin: u = cos x, shorter than tan(x/2)
        { "sin(x)^3/cos(x)^4", "-(cos(x)^2 - 1/3) / (cos(x)^3)" },
        { "-2*cos(x)/((2*sin(x) + 1)^2 + 1)", "-atan(2 * sin(x) + 1)" }, // u = sin x, not two atans of cubics
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_exp(f);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));          // the printed form, not just the θ-form
        free_expr(r.result); free_expr(f);
    }
    const char* none[] = { "x*tan(x)", "x*sin(x)/(1+cos(x))", "x^2/(1+cos(x))", "1/(x+sin(x))", "sin(x)/x+tan(x)" };
    for (size_t i = 0; i < sizeof none / sizeof none[0]; i++) {
        RischResult r = risch_str(none[i]);
        assert(r.status == RISCH_NONELEMENTARY && r.result);
        free_expr(r.result);
    }
    const char* roots[][2] = {                                     // residues of degree 4 and 6: RootSums in tan(x/2)
        { "1/(sin(x)+cos(x)^2)", "RootSum(25t^4 - 5t^2 - 1, t -> t * ln(tan(1/2x) + t + 5 * t^2 - 10 * t^3))" },
        { "1/(2+sin(x)^3)",
          "RootSum(34992t^6 + 3888t^4 + 108t^2 + 1, t -> t * ln(tan(1/2x) + 2 + 18 * t + 162 * t^2 + 648 * t^3 + 1944 * t^4 + 5832 * t^5))" },
    };
    for (size_t i = 0; i < sizeof roots / sizeof roots[0]; i++) {
        Expr* f = parse_input(roots[i][0]);
        RischResult r = integrate_exp(f);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), roots[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* outside[] = { "1/(sin(x)^7+2)", "ln(x)*x/(1+cos(x))", "1/(1+sin(x)*cos(1))" };   // residues of degree 14 first
    for (size_t i = 0; i < sizeof outside / sizeof outside[0]; i++) {
        RischResult r = risch_str(outside[i]);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
    }
    const char* diff[][2] = { { "tan(x)", "tan(x)^2 + 1" }, { "x*tan(2x)", "2x * tan(2x)^2 + tan(2x) + 2x" } };
    for (size_t i = 0; i < sizeof diff / sizeof diff[0]; i++) {
        Expr* f = parse_input(diff[i][0]);
        const char* why = NULL;
        Expr* d = differentiate_exp(f, &why);
        assert(d);
        expect_str(expr_to_string_free(d), diff[i][1]);
        free_expr(f);
    }
    Expr* half = parse_input("1/(1+cos(x))");                       // tan(x/2) form: integrate only
    const char* why = NULL;
    assert(!differentiate_exp(half, &why) && why);
    free_expr(half);
    printf("  test_reg_integrate_tan PASSED (%zu exact, %zu non-elementary, %zu unsupported, %zu derivatives)\n",
           sizeof ok / sizeof ok[0], sizeof none / sizeof none[0], sizeof outside / sizeof outside[0], sizeof diff / sizeof diff[0]);
}

// c0 + one or two terms c·sin(kx) or c·cos(kx), 1 <= k <= kmax, c = ±1, ±2 (a trig polynomial)
static Expr* random_trig_poly(long c0, long kmax) {
    Expr* acc = create_const(c0);
    for (long n = rnd(1, 2); n > 0; n--) {
        long c = rnd(1, 2) * (rnd(0, 1) ? 1 : -1);
        Expr* arg = create_mul(create_const(rnd(1, kmax)), create_var("x"));
        acc = create_add(acc, create_mul(create_const(c), rnd(0, 1) ? create_sin(arg) : create_cos(arg)));
    }
    return acc;
}

// d/dx of a trig polynomial (exponential sums)
static Expr* trig_derivative(const Expr* p) {
    const char* why = NULL;
    Expr* d = differentiate_exp(p, &why);
    assert(d);
    return d;
}

// f = D(N/E) + c·D(G)/G + d·D(P)/(1 + P²): elementary by construction (quotient rule by hand,
// so the integrand is in sin/cos of x, not in tan); E = 5 + ..., G = 7 + ... never vanish.
// Multiples 2x only in N keep the degrees in θ = tan(x/2) small.
static Expr* random_tan_integrand(void) {
    Expr *N = create_mul(create_poly_expr(poly_si((long[]){ rnd(-2, 2), rnd(0, 1) }, 1)), random_trig_poly(rnd(-2, 2), 2));
    Expr *E = random_trig_poly(5, 1), *G = random_trig_poly(7, 1), *P = random_trig_poly(rnd(-1, 1), 1);
    Expr *dN = trig_derivative(N), *dE = trig_derivative(E), *dG = trig_derivative(G), *dP = trig_derivative(P);
    Expr* f = create_div(create_sub(create_mul(dN, expr_copy(E)), create_mul(expr_copy(N), dE)), create_pow(expr_copy(E), create_const(2)));
    if (rnd(0, 1)) f = create_add(f, create_mul(create_const(rnd(1, 3)), create_div(dG, expr_copy(G))));
    else free_expr(dG);
    if (rnd(0, 1)) f = create_add(f, create_div(dP, create_add(create_const(1), create_pow(expr_copy(P), create_const(2)))));
    else free_expr(dP);
    free_expr(N); free_expr(E); free_expr(G); free_expr(P);
    return f;
}

// integrands with sin/cos denominators that are derivatives integrate back (checked numerically
// on the printed answer); adding x·sin(x)/(1 + cos(x)) (= x·tan(x/2), p1 = -x) never does
static void test_prop_integrate_tan(void) {
    int roundtrips = 0, rejected = 0, skipped = 0;
    for (int trial = 0; trial < TRIALS / 2; trial++) {    // half: each integrand is large
        Expr* f = random_tan_integrand();
        RischResult r = integrate_exp(f);
        if (r.status == RISCH_UNSUPPORTED) { skipped++; free_expr(f); continue; } // residues of degree >= 3
        assert(r.status == RISCH_OK);
        assert(derivative_matches(r.result, f));
        roundtrips++;
        Expr* x = create_var("x");
        Expr* bad = create_add(expr_copy(f), create_div(create_mul(x, create_sin(create_var("x"))), create_add(create_const(1), create_cos(create_var("x")))));
        RischResult rb = integrate_exp(bad);
        assert(rb.status != RISCH_OK);
        if (rb.status == RISCH_NONELEMENTARY) rejected++;
        free_expr(rb.result); free_expr(bad);
        free_expr(r.result); free_expr(f);
    }
    assert(roundtrips >= TRIALS / 4);
    printf("  test_prop_integrate_tan PASSED (%d round trips, %d non-elementary by construction, %d unsupported)\n", roundtrips, rejected, skipped);
}

// a definite integral from text, as the CLI reads it (bounds q·π, raw exp/sin/cos trees)
static DefiniteResult definite_text(const char* f, const char* a, const char* b) {
    Expr* e = parse_integrand(f);
    Rational ra, rb;
    rat_init(&ra); rat_init(&rb);
    Bounds ab = { { &ra, 0, false }, { &rb, 0, false } };
    assert(e && parse_endpoint(&ra, &ab.a, a) && parse_endpoint(&rb, &ab.b, b));
    DefiniteResult r = integrate_definite(e, &ab);
    rat_clear(&ra); rat_clear(&rb);
    free_expr(e);
    return r;
}

// definite integrals of exponential sums and with bounds q·π: exact values (π powers, exp(1),
// sin/cos at rational multiples of π and shifted by quarter turns), numeric-only values without
// an elementary antiderivative, and the cases reported as divergent or unsupported
static void test_reg_definite_exp(void) {
    const char* cases[][4] = {
        { "x*sin(x)", "0", "pi", "pi" },
        { "x^2*sin(x)", "0", "pi", "pi^2 - 4" },
        { "x*exp(x)", "0", "1", "1" },                                  // exp(0) = 1, 0·exp(1) = 0
        { "exp(x)", "0", "1", "exp(1) - 1" },
        { "exp(-x)*cos(x)", "0", "inf", "1/2" },
        { "(3-x)*exp(-x)*sin(2x)+(2x-4)*exp(-x)*cos(2x)+(1-2x)*exp(-x)*sin(3x)+(6x+3)*exp(-x)*cos(3x)", "0", "inf", "0" }, // oscillations: [0, 32] directly
        { "x*exp(-x)*sin(x)", "0", "inf", "1/2" },
        { "exp(x)", "-inf", "0", "1" },
        { "x*sin(x)", "-1", "1", "-2 * cos(1) + 2 * sin(1)" },          // sin(-1) = -sin(1)
        { "cos(x)^2", "0", "pi", "1/2 * pi" },
        { "sin(x)", "0", "3pi/4", "1/2 * sqrt(2) + 1" },
        { "cos(x)", "0", "pi/5", "sin(pi/5)" },                         // off the table: symbolic
        { "cos(x+1)", "0", "pi", "-2 * sin(1)" },                       // sin(1 + π) = -sin(1)
        { "sin(x+1)", "0", "pi/2", "cos(1) + sin(1)" },                 // cos(1 + π/2) = -sin(1)
        { "cos(x-1)", "pi/2", "3pi/2", "-2 * cos(1)" },                 // sin(a + π/2), sin(a + 3π/2)
        { "exp(x)*sin(x)", "0", "pi", "1/2 * exp(pi) + 1/2" },
        { "x", "0", "pi", "1/2 * pi^2" },                               // rational integrand, π bound
        { "1/(x-4)", "0", "pi", "ln(abs(4 - pi)) - 2 * ln(2)" },
        { "1/(1+x^2)", "-inf", "pi", "atan(pi) + 1/2 * pi" },
        { "sin(x)", "2pi", "0", "0" },
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        DefiniteResult r = definite_text(cases[i][0], cases[i][1], cases[i][2]);
        assert(!r.error && r.exact);
        expect_str(expr_to_string(r.exact), cases[i][3]);
        definite_free(&r);
    }
    const char* numeric[][4] = { { "exp(-x^2)", "0", "1", "0.7468241328" }, { "exp(-x^2)", "-inf", "inf", "1.7724538509" } };
    for (size_t i = 0; i < sizeof numeric / sizeof numeric[0]; i++) {
        DefiniteResult r = definite_text(numeric[i][0], numeric[i][1], numeric[i][2]);
        assert(!r.error && !r.exact && r.note && fabs(r.approx - atof(numeric[i][3])) < 1e-9);
    }
    const char* refused[][3] = {
        { "cos(x)", "0", "inf" }, { "exp(x)", "0", "inf" }, { "sin(x)/x", "0", "1" },   // oscillating, growing, 0/0
        { "ln(x)*exp(x)", "1", "2" }, { "1/(x-3)", "0", "pi" }, { "exp(-x)+1/x", "1", "inf" },
    };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        DefiniteResult r = definite_text(refused[i][0], refused[i][1], refused[i][2]);
        assert(r.error && !r.exact);
    }
    Expr* x = create_var("x");                                     // a bare x at q·π
    Rational q = rat_from_si(3, 2);
    expect_str(expr_to_string_free(expr_at_pi(x, &q)), "3/2 * pi");
    rat_clear(&q);
    free_expr(x);
    printf("  test_reg_definite_exp PASSED (%zu exact, %zu numeric, %zu refused)\n",
           sizeof cases / sizeof cases[0], sizeof numeric / sizeof numeric[0], sizeof refused / sizeof refused[0]);
}

// definite integrals with a sum of exp or sin/cos in a denominator: tan crossings inside the
// range (atan(tan(x/2)/√3) jumps at π) and at a bound, poles (θ = ∞ with deg N > deg D, roots
// of D), points where N may vanish too (left unsupported, not called divergent)
static void test_reg_definite_tower(void) {
    const char* cases[][4] = {
        { "1/(2+cos(x))", "0", "pi", "1/3 * sqrt(3) * pi" },             // tan(x/2) infinite at the bound
        { "1/(2+cos(x))", "0", "2pi", "2/3 * sqrt(3) * pi" },            // one crossing
        { "1/(2+cos(x))", "0", "4pi", "4/3 * sqrt(3) * pi" },            // two
        { "1/(2+cos(x))", "2pi", "0", "-2/3 * sqrt(3) * pi" },
        { "1/(2+sin(x))", "0", "2pi", "2/3 * sqrt(3) * pi" },
        { "1/(5+3cos(x))", "0", "2pi", "1/2 * pi" },
        { "1/(1+sin(x)^2)", "0", "pi", "1/2 * sqrt(2) * pi" },          // tan(x) infinite at π/2 inside
        { "1/(1+cos(x))", "0", "1", "tan(1/2)" },
        { "tan(x)", "0", "1", "-ln(abs(cos(1)))" },
        { "1/(1+exp(x))", "0", "1", "-ln(1 + exp(1)) + ln(2) + 1" },
        { "1/(exp(x)-2)", "1", "2", "-1/2 * ln(abs(2 - exp(1))) + 1/2 * ln(abs(2 - exp(2))) - 1/2" },
        { "1/(2+exp(x))", "0", "1", "-1/2 * ln(2 + exp(1)) + 1/2 * ln(3) + 1/2" },  // exp(x) never meets -2
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        DefiniteResult r = definite_text(cases[i][0], cases[i][1], cases[i][2]);
        assert(!r.error && r.exact);
        expect_str(expr_to_string(r.exact), cases[i][3]);
        definite_free(&r);
    }
    const char* poles[][3] = {
        { "1/(1+cos(x))", "0", "pi" }, { "1/sin(x)", "-1", "1" }, { "1/(exp(x)-1)", "-1", "1" },
        { "1/(exp(x)-2)", "0", "1" }, { "tan(x)", "0", "2" }, { "1/(2+cos(x)) + 1/(1+cos(x))", "3", "4" },
        { "1/(exp(x)-1)", "0", "1" },                                    // at a bound
        { "1/(1-2*cos(x+1))", "0", "1/2" },                              // at -1 + π/3: H = (x + 1)/2
    };
    for (size_t i = 0; i < sizeof poles / sizeof poles[0]; i++) {
        DefiniteResult r = definite_text(poles[i][0], poles[i][1], poles[i][2]);
        assert(r.error && strstr(r.error, "diverges"));
    }
    const char* unsupported[][3] = {
        { "x/sin(x)", "-1", "1" }, { "(x+1)/sin(x+1)", "-2", "0" }, { "x/(exp(x)-1)", "-1", "1" },  // finite there
        { "1/(1+exp(x))", "0", "inf" }, { "1/(x+exp(x))", "0", "1" }, { "1/(2+cos(x^2))", "0", "1" },
        { "(x+cos(x)-1)/sin(x)", "-1", "1" },                            // N = x/2 + (x - 2)/2·θ²: only N(0, 0) counts
        { "1/(x*(2+cos(x)))", "-1", "1" },                               // a coefficient's pole
        { "1/(1-tan(x))", "0", "0.785398163397" },                       // just below π/4: undecided, not divergent
    };
    for (size_t i = 0; i < sizeof unsupported / sizeof unsupported[0]; i++) {
        DefiniteResult r = definite_text(unsupported[i][0], unsupported[i][1], unsupported[i][2]);
        assert(r.error && !strstr(r.error, "diverges"));
    }
    printf("  test_reg_definite_tower PASSED (%zu exact, %zu poles, %zu unsupported)\n",
           sizeof cases / sizeof cases[0], sizeof poles / sizeof poles[0], sizeof unsupported / sizeof unsupported[0]);
}

// ∫ 1/(a + b·cos(x) + c·sin(x)) over k full periods is 2πk/√(a² - b² - c²) (a² > b² + c²): the
// crossings of tan(x/2) inside the range are all corrected; over random [q1·π, q2·π] the
// exact value exists and agrees with quadrature
static void test_prop_definite_tan(void) {
    const char* qs[] = { "0", "pi/4", "pi/2", "pi", "3pi/2", "2pi", "-pi/3", "-pi", "5pi/2" };
    int periods = 0, pieces = 0;
    for (int trial = 0; trial < TRIALS / 2; trial++) {
        long a = rnd(3, 6), b = rnd(-2, 2), c = rnd(-2, 2), k = rnd(1, 3);
        char f[96], hi[16];
        snprintf(f, sizeof f, "1/(%ld + %ld*cos(x) + %ld*sin(x))", a, b, c);
        snprintf(hi, sizeof hi, "%ldpi", 2 * k);
        DefiniteResult r = definite_text(f, "0", hi);
        bool ok = true;
        assert(!r.error && r.exact);
        assert(fabs(expr_eval(r.exact, 0, &ok) - 2 * M_PI * k / sqrt((double)(a * a - b * b - c * c))) < 1e-9 && ok);
        definite_free(&r);
        periods++;
        DefiniteResult q = definite_text(f, qs[rnd(0, 8)], qs[rnd(0, 8)]);
        assert(!q.error && q.exact && fabs(expr_eval(q.exact, 0, &ok) - q.approx) < 1e-8);
        definite_free(&q);
        pieces++;
    }
    printf("  test_prop_definite_tan PASSED (%d full periods, %d ranges with q·pi bounds)\n", periods, pieces);
}

// random r(x)·exp(-x)·sin/cos(kx) sums F: ∫_a^b F' over [q1·π, q2·π] (q multiples of 1/4) or
// [q·π, ∞) is exact, equals F(b) - F(a) numerically, and has every sin/cos folded away
static void test_prop_definite_exp(void) {
    const char* qs[] = { "0", "pi/4", "pi/2", "pi", "3pi/2", "2pi", "-pi/4", "-pi" };
    int exact = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        Expr* F = NULL;
        for (long n = rnd(1, 2); n > 0; n--) {
            Expr* arg = create_mul(create_const(rnd(1, 3)), create_var("x"));
            Expr* t = create_mul(create_mul(create_poly_expr(poly_si((long[]){ rnd(-2, 2), rnd(1, 3) }, 1)),
                                            create_exp(create_neg(create_var("x")))), rnd(0, 1) ? create_sin(arg) : create_cos(arg));
            F = F ? create_add(F, t) : t;
        }
        const char* why = NULL;
        Expr* f = differentiate_exp(F, &why);
        const char *a = qs[rnd(0, 7)], *b = rnd(0, 3) ? qs[rnd(0, 7)] : "inf";
        Expr* fe = expr_copy(f);
        Rational ra, rb;
        rat_init(&ra); rat_init(&rb);
        Bounds ab = { { &ra, 0, false }, { &rb, 0, false } };
        assert(parse_endpoint(&ra, &ab.a, a) && parse_endpoint(&rb, &ab.b, b));
        DefiniteResult r = integrate_definite(fe, &ab);
        if (r.error || !r.exact) { char* fs = expr_to_string(f); fprintf(stderr, "definite exp f = %s on [%s, %s]: %s\n", fs, a, b, r.error ? r.error : r.note); free(fs); }
        assert(!r.error && r.exact);
        char* s = expr_to_string(r.exact);
        assert(!strstr(s, "sin(") && !strstr(s, "cos("));          // kx at q·π: on the table
        bool ok = true;
        double pa = rat_to_double(&ra) * (ab.a.pi ? M_PI : 1), Fa = expr_eval(F, pa, &ok);
        double Fb = ab.b.inf ? 0 : expr_eval(F, rat_to_double(&rb) * (ab.b.pi ? M_PI : 1), &ok);
        double v = expr_eval(r.exact, 0, &ok);
        assert(ok && fabs(v - (Fb - Fa)) < 1e-9 * (1 + fabs(Fa) + fabs(Fb)));
        exact++;
        free(s);
        definite_free(&r);
        rat_clear(&ra); rat_clear(&rb);
        free_expr(fe); free_expr(f); free_expr(F);
    }
    printf("  test_prop_definite_exp PASSED (%d exact values, each F(b) - F(a))\n", exact);
}

// r(x)·exp(E)·trig(F) with E = 0 or ±x, F = k·x or x², trig = sin or cos
static Expr* random_trig_term(void) {
    Expr* x = create_var("x");
    Expr* F = rnd(0, 3) ? create_mul(create_const(rnd(1, 3)), x) : create_pow(x, create_const(2));
    Expr* t = rnd(0, 1) ? create_sin(F) : create_cos(F);
    long e = rnd(-1, 1);
    if (e) t = create_mul(create_exp(create_mul(create_const(e), create_var("x"))), t);
    return create_mul(random_coeff(), t);
}

// round trip: integrate(d/dx F) gives back F's canonical form exactly (no e^0 part, so the
// answer is unique) and matches numerically; adding exp(E)·sin(x)/(x - 5) (a simple pole no
// coefficient has) always makes it non-elementary
static void test_prop_integrate_trig(void) {
    int roundtrips = 0, rejected = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        Expr* F = random_trig_term();
        if (rnd(0, 1)) F = create_add(F, random_trig_term());
        const char* why = NULL;
        Expr* f = differentiate_exp(F, &why);
        assert(f);
        RischResult r = integrate_exp(f);
        assert(r.status == RISCH_OK);
        Expr *cF = simplify_exp(F, &why), *cI = simplify_exp(r.result, &why);
        assert(cF && cI);
        expect_same_form(cI, cF);
        assert(derivative_matches(r.result, f));
        roundtrips++;
        Expr* bad = create_add(expr_copy(f), create_div(create_sin(create_var("x")), create_poly_expr(poly_si((long[]){ -5, 1 }, 1))));
        RischResult rb = integrate_exp(bad);
        assert(rb.status == RISCH_NONELEMENTARY);
        rejected++;
        free_expr(rb.result); free_expr(bad);
        free_expr(r.result); free_expr(f); free_expr(F);
    }
    printf("  test_prop_integrate_trig PASSED (%d round trips, %d non-elementary by construction)\n", roundtrips, rejected);
}

static Matrix* random_matrix(int n) {
    Matrix* A = matrix_create(n, n);
    for (int i = 0; i < n * n; i++) rat_set_si(&A->data[i], rnd(-20, 20), rnd(1, 4));
    return A;
}

static void test_prop_linear_systems(void) {
    for (int trial = 0; trial < TRIALS; trial++) {
        int n = (int)rnd(1, 6);
        Matrix* A = random_matrix(n);
        Rational det;
        rat_init(&det);
        matrix_det(&det, A);
        if (rat_is_zero(&det)) { rat_clear(&det); matrix_free(A); continue; }
        Vector* x = vector_create(n);
        Vector* b = vector_create(n);
        Rational t;
        rat_init(&t);
        for (int i = 0; i < n; i++) rat_set_si(&x->data[i], rnd(-50, 50), rnd(1, 7));
        for (int r = 0; r < n; r++) // b = A·x
            for (int c = 0; c < n; c++) {
                rat_mul(&t, &MAT_AT(A, r, c), &x->data[c]);
                rat_add(&b->data[r], &b->data[r], &t);
            }
        LinSysResult* res = linsys_solve(A, b);
        assert(res->status == LINSYS_UNIQUE);
        for (int i = 0; i < n; i++) assert(rat_eq(&res->solution->data[i], &x->data[i]));
        Matrix* inv = matrix_inverse(A);
        matrix_det(&t, inv);
        rat_mul(&t, &t, &det);
        assert(rat_is_one(&t)); // det(A)·det(A^-1) == 1
        matrix_free(inv);
        linsys_result_free(res);
        rat_clear(&t); rat_clear(&det);
        vector_free(x); vector_free(b); matrix_free(A);
    }
    printf("  test_prop_linear_systems PASSED (%d trials)\n", TRIALS);
}

// parse(print(p)) == p, with coefficients far beyond 64 bits
static void test_prop_print_parse_roundtrip(void) {
    for (int trial = 0; trial < TRIALS; trial++) {
        Polynomial* p = create_polynomial();
        for (int e = (int)rnd(0, 12); e >= 0; e--) {
            Rational c;
            rat_init(&c);
            mpz_ui_pow_ui(mpq_numref(c.val), (unsigned long)rnd(2, 97), (unsigned long)rnd(1, 60));
            mpz_set_ui(mpq_denref(c.val), (unsigned long)rnd(1, 30));
            mpq_canonicalize(c.val);
            if (rnd(0, 1)) rat_neg(&c, &c);
            add_term(p, &c, e);
            rat_clear(&c);
        }
        char* s = poly_to_string(p);
        Expr* back = parse_and_simplify(s);
        assert(back && back->type == EXPR_POLY && poly_equal(back->poly, p));
        free_expr(back);
        free(s);
        free_polynomial(p);
    }
    printf("  test_prop_print_parse_roundtrip PASSED (%d trials)\n", TRIALS);
}

// runs one test (or skips it when POLY_ONLY names another); with POLY_TIME set, prints its CPU time to stderr
// --- one square root: Q(x)(sqrt(U)), integrals through a rational parametrization of y² = U ---

static void test_reg_integrate_sqrt(void) {
    const char* ok[][2] = {
        { "sqrt(x+1)", "(2/3x + 2/3) * sqrt(x + 1)" },                                      // U linear: t = y
        { "x/sqrt(x+1)", "(2/3x - 4/3) * sqrt(x + 1)" },
        { "1/((x+2)*sqrt(x+1))", "2 * atan(sqrt(x + 1))" },
        { "x^(3/2)+x^(-1/2)", "(2/5x^2 + 2) * sqrt(x)" },                                   // half-integer powers
        { "1/sqrt(x^2+1)", "ln(abs(x + sqrt(x^2 + 1)))" },                                  // a square: Euler's t = y + x
        { "sqrt(x^2+1)", "1/2x * sqrt(x^2 + 1) + 1/2 * ln(abs(x + sqrt(x^2 + 1)))" },
        { "x^3*sqrt(x^2+1)", "(1/5x^4 + 1/15x^2 - 2/15) * sqrt(x^2 + 1)" },
        { "(x+1)/sqrt(x^2+2x+5)", "sqrt(x^2 + 2x + 5)" },
        { "x*sqrt(x^2-1)", "(1/3x^2 - 1/3) * sqrt(x^2 - 1)" },
        { "1/(x*sqrt(x^2-1))", "2 * atan(x + sqrt(x^2 - 1))" },
        { "sqrt(1-x^2)", "1/2x * sqrt(-x^2 + 1) - atan((-1 + sqrt(-x^2 + 1)) / x)" },       // the point (0, 1)
        { "1/(x^2*sqrt(1-x^2))", "-sqrt(-x^2 + 1) / x" },
        { "sqrt(2-x^2)", "1/2x * sqrt(-x^2 + 2) - 2 * atan((-1 + sqrt(-x^2 + 2)) / (x - 1))" }, // the point (1, 1)
        { "sqrt(x)/(1+x)", "2 * sqrt(x) - 2 * atan(sqrt(x))" },
        { "(1+sqrt(x))^2/x", "x + ln(abs(x)) + 4 * sqrt(x)" },                              // a + b·y: both parts
        { "sqrt(4x+4)+sqrt(x+1)", "(2x + 2) * sqrt(x + 1)" },                               // 2·sqrt(x + 1): one radicand
        { "sqrt(2)*x", "1/2x^2 * sqrt(2)" },                                                // a constant radicand
        { "sqrt(3*x^2)", "1/2x * sqrt(3x^2)" },                                             // |x|·sqrt(3): the sign kept
        { "sqrt(3*(x+1)^2)", "(1/2x^2 + x) * sqrt(3x^2 + 6x + 3) / (x + 1)" },
        { "1/sqrt(3-x^2)", "atan(x / sqrt(-x^2 + 3))" },                                    // no rational point: reduction
        { "sqrt(3-x^2)", "1/2x * sqrt(-x^2 + 3) + 3/2 * atan(x / sqrt(-x^2 + 3))" },
        { "x^2*sqrt(5-2x^2)", "(1/4x^3 - 5/16x) * sqrt(-2x^2 + 5) + 25/32 * sqrt(2) * atan(sqrt(2) * x / sqrt(-2x^2 + 5))" },
        { "1/(3-x^2)^(3/2)", "-1/3x * sqrt(-x^2 + 3) / (x^2 - 3)" },                          // m = 1: one reduction step
        { "x^3/sqrt(7-x^2)", "(-1/3x^2 - 14/3) * sqrt(-x^2 + 7)" },                           // λ = 0
        { "sqrt(3x^2+2)", "1/2x * sqrt(3x^2 + 2) + 1/3 * sqrt(3) * ln(abs(6x + 2 * sqrt(3) * sqrt(3x^2 + 2)))" }, // a > 0
        { "1/(x*sqrt(3-x^2))", "-1/3 * sqrt(3) * ln(abs(1 + 1/3 * sqrt(3) * sqrt(-x^2 + 3))) + 1/3 * sqrt(3) * ln(abs(x))" }, // other poles: U(0) > 0
        { "1/((x-2)*sqrt(3-x^2))", "atan(-(2x - 3) / sqrt(-x^2 + 3))" },                       // U(2) < 0: atan
        { "1/((x^2+1)*sqrt(3-x^2))", "1/4 * atan(1/4 * (5x^2 - 3) / (x * sqrt(-x^2 + 3)))" },  // rational s at ±i: one norm
        { "1/((x^2-2)*sqrt(3-x^2))", "-1/4 * sqrt(2) * ln(abs(x^2 - 6 - 2 * sqrt(2) * x * sqrt(-x^2 + 3))) + 1/4 * sqrt(2) * ln(abs(x^2 - 2))" },
        { "1/(x^2*sqrt(3-x^2))", "-1/3 * sqrt(-x^2 + 3) / x" },                                 // a Hermite step, no log left
        { "x/((x+3)^2*sqrt(3-x^2))", "-1/2 * sqrt(-x^2 + 3) / (x + 3) + 1/12 * sqrt(6) * atan(-1/2 * sqrt(6) * (x + 1) / sqrt(-x^2 + 3))" },
        { "1/((x+1)*sqrt(3x^2+2))", "-1/5 * sqrt(5) * ln(abs(3x - 2 - sqrt(5) * sqrt(3x^2 + 2))) + 1/5 * sqrt(5) * ln(abs(x + 1))" },
        { "1/((x^2+x+1)*sqrt(3-x^2))",                                                          // s generates Q(ρ): a RootSum
          "1/156 * sqrt(-273 + 78 * sqrt(13)) * ln(abs((4x^2 + 12x + 36 + sqrt(13) * (-4x^2 + 12) + 1/78 * sqrt(-273 + 78 * sqrt(13)) * (48x + 36) * sqrt(-x^2 + 3) - 1/24336 * sqrt(3) * sqrt(273 + 78 * sqrt(13)) * (-2496x - 26208) * sqrt(-x^2 + 3)) / (4x^2 + 12x + 36 + sqrt(13) * (-4x^2 + 12) - (1/78 * sqrt(-273 + 78 * sqrt(13)) * (48x + 36) * sqrt(-x^2 + 3) - 1/24336 * sqrt(3) * sqrt(273 + 78 * sqrt(13)) * (-2496x - 26208) * sqrt(-x^2 + 3))))) - 1/78 * sqrt(273 + 78 * sqrt(13)) * atan((1/24336 * sqrt(3) * sqrt(-273 + 78 * sqrt(13)) * (-2496x - 26208) * sqrt(-x^2 + 3) + 1/78 * sqrt(273 + 78 * sqrt(13)) * (48x + 36) * sqrt(-x^2 + 3)) * (4x^2 + 12x + 36 - sqrt(13) * (4x^2 - 12)) / (-192x^4 + 96x^3 + 1680x^2 + 864x - 576))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "sqrt: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    Expr* pair = parse_input("1/((x^2+1)*sqrt(3x+2)*sqrt(7x+5))");     // the line through the root (-2/3, 0): even in t
    RischResult paired = integrate_sqrt(pair);
    assert(paired.status == RISCH_OK && derivative_matches(paired.result, pair));
    char* paired_text = expr_to_string(paired.result);                 // each coefficient one nested root, not two
    assert(strstr(paired_text, "/ (x + 2/3)") && strstr(paired_text, "sqrt(806 + 26 * sqrt(962)) * 3/13"));
    free(paired_text); free_expr(paired.result); free_expr(pair);
    const char* outside[] = { "1/((x^2+2)*sqrt(x^3+1))",           // elliptic, residues off Q
                              "1/((x^4+1)*sqrt(3-x^2))",           // the residues generate only Q(i) inside Q(ρ)
                              "x/sqrt(x^4+x+1)", "1/(sqrt(x^2)-x)", "sqrt(-2)", "sqrt(sqrt(x^3+1)+1)" };
    for (size_t i = 0; i < sizeof outside / sizeof outside[0]; i++) {
        Expr* f = parse_input(outside[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
        free_expr(f);
    }
    const char* never_real[] = { "sqrt(-9-4x^2)/x", "1/(x*sqrt(-2+4x-3x^2))",   // real on no interval: refused
                                 "1/sqrt(-(3x+2)^2)", "x*sqrt(-x^4-1)" };          // (zero at one point; degree 4)
    for (size_t i = 0; i < sizeof never_real / sizeof never_real[0]; i++) {
        Expr* f = parse_input(never_real[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason && strstr(r.reason, "never positive"));
        free_expr(f);
    }
    const char* forms[][3] = {                                     // simplify, differentiate
        { "(sqrt(x)+1)^2 - 2sqrt(x)", "x + 1", NULL },
        { "1/(1+sqrt(x+1))", "(-1 + sqrt(x + 1)) / x", NULL },
        { "sqrt(x^2+1)", NULL, "x * sqrt(x^2 + 1) / (x^2 + 1)" },
        { "x*sqrt(1-x^2)", NULL, "(2x^2 - 1) * sqrt(-x^2 + 1) / (x^2 - 1)" },
    };
    for (size_t i = 0; i < sizeof forms / sizeof forms[0]; i++) {
        Expr* f = parse_input(forms[i][0]);
        const char* why = NULL;
        if (forms[i][1]) expect_str(expr_to_string_free(simplify_sqrt(f, &why)), forms[i][1]);
        if (forms[i][2]) expect_str(expr_to_string_free(differentiate_sqrt(f, &why)), forms[i][2]);
        free_expr(f);
    }
    printf("  test_reg_integrate_sqrt PASSED (%zu exact, %zu unsupported, %zu never real, %zu forms)\n",
           sizeof ok / sizeof ok[0], sizeof outside / sizeof outside[0], sizeof never_real / sizeof never_real[0],
           sizeof forms / sizeof forms[0]);
}

// several square roots: f split by root products, each a one-root integral, the roots put back
// unmerged (sqrt(x)·sqrt(x + 1) = -sqrt(x² + x) for x < -1, which integrate_sqrt checks numerically)
static void test_reg_integrate_two_roots(void) {
    const char* ok[][2] = {
        { "sqrt(x)*sqrt(x+1)", "(1/2x + 1/4) * sqrt(x) * sqrt(x + 1) - 1/8 * ln(abs(2x + 1 + 2 * sqrt(x) * sqrt(x + 1)))" },
        { "1/(sqrt(x)+sqrt(x+1))", "-2/3x * sqrt(x) + (2/3x + 2/3) * sqrt(x + 1)" },
        { "sqrt(2x)*sqrt(2x+2)",                                      // y1·y2 = 2·sqrt(x² + x)
          "(1/2x + 1/4) * sqrt(2x) * sqrt(2x + 2) - 1/4 * ln(abs(2x + 1 + sqrt(2x) * sqrt(2x + 2)))" },
        { "1/(sqrt(1 + x) + sqrt(1 - x))^2",
          "-1/2 / x + 1/2 * sqrt(x + 1) * sqrt(-x + 1) / x - atan((-1 + sqrt(x + 1) * sqrt(-x + 1)) / x)" },
        { "1/sqrt(x^2-1)+10/sqrt(x^2-4)", "ln(abs(x + sqrt(x^2 - 1))) + 10 * ln(abs(x + sqrt(x^2 - 4)))" },
        { "sqrt(-1 + x^2)/sqrt(-1 + x^4)",                            // the product is (x² - 1)²·(x² + 1)
          "ln(abs(x + sqrt(x^2 - 1) * sqrt(x^4 - 1) / (x^2 - 1)))" },
        { "sqrt(3)*sqrt(x)/(x+1)", "2 * sqrt(3) * sqrt(x) - 2 * sqrt(3) * atan(sqrt(x))" },   // canonical after the swap
        { "(x + 1/x)/sqrt((x + 1)^3*(x - 2))",
          "-4/3 * sqrt(x^4 + x^3 - 3x^2 - 5x - 2) / (x^2 + 2x + 1) + ln(abs(2x - 1 + 2 * sqrt(x^4 + x^3 - 3x^2 - 5x - 2) / (x + 1))) + sqrt(2) * atan((x + sqrt(x^4 + x^3 - 3x^2 - 5x - 2) / (x + 1)) / sqrt(2))" },
        { "1/sqrt(x^3 - 5*x^2 + 3*x + 9)", "-1/2 * ln(abs(2 + sqrt(x^3 - 5x^2 + 3x + 9) / (x - 3))) + 1/2 * ln(abs(-2 + sqrt(x^3 - 5x^2 + 3x + 9) / (x - 3)))" },     // (x - 3)²·(x + 1): one root, a square out
        { "1/(sqrt(x)*sqrt(x*(3-3x+x^2)))",
          "1/3 * sqrt(3) * ln(abs((x + sqrt(x) * sqrt(x^3 - 3x^2 + 3x) / x - sqrt(3)) / (x + sqrt(x) * sqrt(x^3 - 3x^2 + 3x) / x + sqrt(3))))" },
        { "(sqrt(x)*sqrt(1 + x) + sqrt(x)*sqrt(2 + x) + sqrt(1 + x)*sqrt(2 + x))/(2*sqrt(x)*sqrt(1 + x)*sqrt(2 + x))",
          "sqrt(x) + sqrt(x + 1) + sqrt(x + 2)" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "two roots: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* refused[][2] = {
        { "1/((x^2+2)*sqrt(x)*sqrt(x+1)*sqrt(x+3))", "degree 3" },   // the triple product is cubic, logs at ±i·sqrt(2)
        { "sqrt(x)*sqrt(x+1)*sqrt(x^2+x)", "product of the others" },
        { "sqrt(x)*sqrt(-x)", "never real together" },
        { "sqrt(x-2)+sqrt(1-x)", "real together on no interval" },
        { "sqrt(x)+sqrt(x+1)+sqrt(x+2)+sqrt(x+3)+sqrt(x+4)", "more than four" },
    };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i][0]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason && strstr(r.reason, refused[i][1]));
        free_expr(f);
    }
    const char* forms[][3] = {                                     // simplify, differentiate
        { "(sqrt(x)+sqrt(x+1))*(sqrt(x+1)-sqrt(x))", "1", NULL },
        { "1/(sqrt(x)+sqrt(x+1))", "-sqrt(x) + sqrt(x + 1)", NULL },
        { "sqrt(x)*sqrt(x+1)", NULL, "(x + 1/2) * sqrt(x) * sqrt(x + 1) / (x^2 + x)" },
    };
    for (size_t i = 0; i < sizeof forms / sizeof forms[0]; i++) {
        Expr* f = parse_input(forms[i][0]);
        const char* why = NULL;
        if (forms[i][1]) expect_str(expr_to_string_free(simplify_sqrt(f, &why)), forms[i][1]);
        if (forms[i][2]) expect_str(expr_to_string_free(differentiate_sqrt(f, &why)), forms[i][2]);
        free_expr(f);
    }
    printf("  test_reg_integrate_two_roots PASSED (%zu exact, %zu refused, %zu forms)\n",
           sizeof ok / sizeof ok[0], sizeof refused / sizeof refused[0], sizeof forms / sizeof forms[0]);
}

// binomial radicands x^j·(a + b·x^n) of degree >= 3: Chebyshev's theorem, ∫ x^m·(a + b·x^n)^p elementary
// exactly when (m + 1)/n (t = y) or (m + 1)/n + p (t = y/x^((n + j)/2)) is an integer, else a proof
static void test_reg_integrate_chebyshev(void) {
    const char* ok[][2] = {
        { "x^2/sqrt(x^3+1)", "2/3 * sqrt(x^3 + 1)" },
        { "x^3*sqrt(x^4+1)", "(1/6x^4 + 1/6) * sqrt(x^4 + 1)" },
        { "1/(x*sqrt(x^3+1))", "-1/3 * ln(abs(1 + sqrt(x^3 + 1))) + 1/3 * ln(abs(-1 + sqrt(x^3 + 1)))" },
        { "x^5*(x^3+1)^(3/2)", "(2/21x^9 + 16/105x^6 + 2/105x^3 - 4/105) * sqrt(x^3 + 1)" },
        { "1/(x^3*sqrt(x^4+1))", "-1/2 * sqrt(x^4 + 1) / x^2" },
        { "sqrt(x^6+1)/x^4", "-1/3 * sqrt(x^6 + 1) / x^3 + 1/3 * ln(abs(x^3 + sqrt(x^6 + 1)))" },
        { "x^11*sqrt(x^4-2)", "(1/14x^12 - 1/35x^8 - 8/105x^4 - 32/105) * sqrt(x^4 - 2)" },
        { "sqrt(x)*sqrt(x^3+1)", "1/3x * sqrt(x) * sqrt(x^3 + 1) + 1/6 * ln(abs((x^2 + sqrt(x) * sqrt(x^3 + 1)) / x^2)) - 1/6 * ln(abs((-x^2 + sqrt(x) * sqrt(x^3 + 1)) / x^2))" },
        { "x^2*(1+x^3)^(-3/2)", "-2/3 * sqrt(x^3 + 1) / (x^3 + 1)" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "chebyshev: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* proved[] = { "1/sqrt(x^3+1)", "sqrt(1-x^3)", "1/sqrt(x^3+x)", "1/(x^2*(x^4+1)^(3/2))",
                             "x + 1/sqrt(x^3+1)",                                // the rational part does not help
                             "1/(sqrt(x)*sqrt(2+3x)*sqrt(2-3x))",                // three roots, one binomial 4x - 9x³
                             "1/((x^2+2)*sqrt(x^3+1)) + 1/sqrt(x^3+2)" };         // a proof outranks an unsupported piece
    for (size_t i = 0; i < sizeof proved / sizeof proved[0]; i++) {
        Expr* f = parse_input(proved[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_NONELEMENTARY && r.result && strstr(r.reason, "Chebyshev"));
        free_expr(r.result); free_expr(f);
    }
    printf("  test_reg_integrate_chebyshev PASSED (%zu exact, %zu proofs)\n", sizeof ok / sizeof ok[0], sizeof proved / sizeof proved[0]);
}

// square roots of rational functions: sqrt(P/Q) = sqrt(P)/sqrt(Q) (or sqrt(-P)/sqrt(-Q)) wherever it is real,
// the signs those of P and Q at the rightmost point where P/Q > 0; when that answer fails the check (the
// integrand real where P/Q < 0), sqrt(P·Q)/|Q|, exact wherever Q ≠ 0
static void test_reg_integrate_rational_radicand(void) {
    const char* ok[][2] = {
        { "sqrt(1/x)", "2 * sqrt(x)" },
        { "sqrt(-1/x)", "-2 * sqrt(-x)" },
        { "sqrt((x+1)/(x-1))", "sqrt(x + 1) * sqrt(x - 1) + ln(abs(x + sqrt(x + 1) * sqrt(x - 1)))" },
        { "sqrt(x/(1-x))", "-sqrt(x) * sqrt(-x + 1) - atan(sqrt(x) * sqrt(-x + 1) / x)" },
        { "sqrt((x-1)/(2-x))", "-sqrt(x - 1) * sqrt(-x + 2) - atan(sqrt(x - 1) * sqrt(-x + 2) / (x - 1))" },
        { "1/(x*sqrt(1/x+1))", "ln(abs(2x + 1 + 2 * sqrt(x + 1) * sqrt(x)))" },
        { "sqrt((1+x)/(1-x))/x", "ln(abs((-1 + sqrt(x + 1) * sqrt(-x + 1)) / x)) - 2 * atan((-1 + sqrt(x + 1) * sqrt(-x + 1)) / x)" },
        { "sqrt(1/(x^2+1))", "ln(abs(x + sqrt(x^2 + 1)))" },
        { "sqrt(x/(x+1))*sqrt(x+1)", "2/3x * sqrt(x)" },
        { "(1/x)^(3/2)", "-2 * sqrt(x) / x" },
        { "x^(7/2)/sqrt(2+3/x)", "(1/9x^4 - 4/21x^3 + 12/35x^2 - 24/35x + 72/35) * sqrt(x) * sqrt(2x^2 + 3x) * sqrt(x^2) / x^2" },  // real on (-3/2, 0) too
        { "sqrt(x)*sqrt(3x+5x^2)", "(2/5x^2 + 2/25x - 12/125) * sqrt(x) * sqrt(5x^2 + 3x) / x" },   // the check's roots principal at -0.31
        { "cos(x)^(3/2)*(2+2/cos(x))^(3/2)", "sqrt(cos(x)^2) / cos(x) * (4/3 * cos(x) + 20/3) * sin(x) * sqrt(cos(x)) * sqrt(2 * cos(x)^2 + 2 * cos(x)) / (cos(x)^2 + cos(x))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "rational radicand: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* refused[][2] = {
        { "sqrt(-1/(x^2+1))", "never positive" },
        { "sqrt((x^2+1)/(2x+3))/(x^2+5)", "degree 3" },           // the product is cubic, logs at ±i·sqrt(5)
        { "sqrt(sqrt(x^3+1)+1)", "another square root" },
    };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i][0]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason && strstr(r.reason, refused[i][1]));
        free_expr(f);
    }
    const char* forms[][3] = {                                     // simplify, differentiate
        { "sqrt(1/x)*sqrt(x)", "1", NULL },
        { "sqrt(x/(1-x))", "-sqrt(x) * sqrt(-x + 1) / (x - 1)", NULL },
        { "sqrt(1/x)", NULL, "-1/2 * sqrt(x) / x^2" },
    };
    for (size_t i = 0; i < sizeof forms / sizeof forms[0]; i++) {
        Expr* f = parse_input(forms[i][0]);
        const char* why = NULL;
        if (forms[i][1]) expect_str(expr_to_string_free(simplify_sqrt(f, &why)), forms[i][1]);
        if (forms[i][2]) expect_str(expr_to_string_free(differentiate_sqrt(f, &why)), forms[i][2]);
        free_expr(f);
    }
    printf("  test_reg_integrate_rational_radicand PASSED (%zu exact, %zu refused, %zu forms)\n",
           sizeof ok / sizeof ok[0], sizeof refused / sizeof refused[0], sizeof forms / sizeof forms[0]);
}

// u = x^n for U = V(x^n) and x·b = C(x^n): (1/n)·∫ (C(u)/u)·sqrt(V(u)) du, of lower degree; proofs carry over
static void test_reg_integrate_power(void) {
    const char* ok[][2] = {
        { "x*sqrt((1-x^2)/(1+x^2))", "1/2 * sqrt(-x^2 + 1) * sqrt(x^2 + 1) - atan((-1 + sqrt(-x^2 + 1) * sqrt(x^2 + 1)) / x^2)" },
        { "x^2*sqrt((1-x^3)/(1+x^3))", "1/3 * sqrt(-x^3 + 1) * sqrt(x^3 + 1) - 2/3 * atan((-1 + sqrt(-x^3 + 1) * sqrt(x^3 + 1)) / x^3)" },
        { "x/sqrt(x^4+x^2+1)", "1/2 * ln(abs(2x^2 + 1 + 2 * sqrt(x^4 + x^2 + 1)))" },
        { "x^3/sqrt(x^4+3x^2+2)", "1/2 * sqrt(x^4 + 3x^2 + 2) - 3/4 * ln(abs(2x^2 + 3 + 2 * sqrt(x^4 + 3x^2 + 2)))" },
        { "x/((x^2+2)*sqrt(x^4+1))", "1/10 * sqrt(5) * ln(abs((x^2 + 2 + sqrt(x^4 + 1) - sqrt(5)) / (x^2 + 2 + sqrt(x^4 + 1) + sqrt(5))))" },
        { "x*sqrt(x^4+x^2+1)", "(1/4x^2 + 1/8) * sqrt(x^4 + x^2 + 1) + 3/16 * ln(abs(2x^2 + 1 + 2 * sqrt(x^4 + x^2 + 1)))" },
        { "x^2/sqrt(x^6+1)", "1/3 * ln(abs(x^3 + sqrt(x^6 + 1)))" },
        { "x^5/sqrt(x^12-x^6+2)", "1/6 * ln(abs(2x^6 - 1 + 2 * sqrt(x^12 - x^6 + 2)))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "power: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* proved[] = { "x/sqrt(x^6+1)", "x^3/sqrt(x^12+1)",   // 1/(2·sqrt(u³ + 1)), 1/(4·sqrt(u³ + 1)) in u
                             "x/sqrt(x^6+x^2+1)" };                 // u = x²: dx/y for a cubic, no binomial
    for (size_t i = 0; i < sizeof proved / sizeof proved[0]; i++) {
        Expr* f = parse_input(proved[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_NONELEMENTARY && r.result && sqrt_is_proof(r.reason));
        free_expr(r.result); free_expr(f);
    }
    const char* refused[] = { "x/((x^4+2)*sqrt(x^6+x^2+1))" };         // u = x²: a cubic with logs at u = ±i·sqrt(2)
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && strstr(r.reason, "degree 3"));
        free_expr(f);
    }
    printf("  test_reg_integrate_power PASSED (%zu exact, %zu proofs, %zu refused)\n", sizeof ok / sizeof ok[0],
           sizeof proved / sizeof proved[0], sizeof refused / sizeof refused[0]);
}

// sums print with the signs they mean: a sum on the right of "-" or under a negation keeps its parentheses,
// and a leading '-' on the right folds into the operator (a + -2·t -> a - 2·t, a - -2·t -> a + 2·t), into the front of a
// product (a * -b -> -a * b) or away under a negation (-(-a * b) -> a * b): no "--", "* -" or "+ -"
static void test_reg_print_signs(void) {
    Expr* a = create_ln(parse_input("x"));
    Rational half_neg = rat_from_si(-1, 2);
    struct { Expr* e; const char* want; } cases[] = {
        { create_add(expr_copy(a), create_neg(parse_input("x+1"))), "ln(abs(x)) - (x + 1)" },
        { create_sub(expr_copy(a), parse_input("x+1")), "ln(abs(x)) - (x + 1)" },
        { create_sub(expr_copy(a), create_add(create_ln(parse_input("x+2")), create_const(1))), "ln(abs(x)) - (ln(abs(x + 2)) + 1)" },
        { create_add(expr_copy(a), create_mul(create_neg(create_sqrt(parse_input("x"))), create_sqrt(parse_input("x+1")))),
          "ln(abs(x)) - sqrt(x) * sqrt(x + 1)" },
        { create_add(expr_copy(a), create_div(create_mul(create_const(-2), create_ln(parse_input("x"))), parse_input("x+1"))),
          "ln(abs(x)) - 2 * ln(abs(x)) / (x + 1)" },
        { create_sub(expr_copy(a), create_mul(create_const(-2), create_ln(parse_input("x")))), "ln(abs(x)) + 2 * ln(abs(x))" },
        { create_add(expr_copy(a), create_mul(create_const(-3), parse_input("x+1"))), "ln(abs(x)) - 3 * (x + 1)" },
        { create_mul(expr_copy(a), create_neg(create_sqrt(parse_input("x")))), "-ln(abs(x)) * sqrt(x)" },            // a * -b
        { create_mul(expr_copy(a), create_const_rat(&half_neg)), "-ln(abs(x)) * 1/2" },
        { create_neg(create_mul(create_neg(create_sqrt(parse_input("x"))), expr_copy(a))), "sqrt(x) * ln(abs(x))" },  // not --
        { create_mul(create_const(-1), create_neg(create_sqrt(parse_input("x")))), "sqrt(x)" },
        { create_add(expr_copy(a), create_mul(create_const(-3), create_neg(create_sqrt(parse_input("x"))))), "ln(abs(x)) + 3 * sqrt(x)" },
        { create_sub(expr_copy(a), create_mul(create_const(-3), create_neg(create_sqrt(parse_input("x"))))), "ln(abs(x)) - 3 * sqrt(x)" },
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        expect_str(expr_to_string(cases[i].e), cases[i].want);
        free_expr(cases[i].e);
    }
    free_expr(a);
    rat_clear(&half_neg);
    printf("  test_reg_print_signs PASSED (%zu forms)\n", sizeof cases / sizeof cases[0]);
}

// u = e^(g·x) for integrands algebraic in exp(k·x): ∫ f(u)/(g·u) du over u > 0, where a square without a
// root u > 0 leaves its root (sqrt(1 + sinh²) = cosh); proofs carry over
// powers of numbers (numbase.c): θ = β^w over Q(ln β)(x), y = Σ y_j·ln(β)^(-j)
static void test_reg_integrate_numeric_base(void) {
    const char* ok[][2] = {
        { "x*13^x", "(x / ln(13) - 1 / (ln(13)^2)) * 13^(x)" },
        { "13^(2+3*x^2)*x", "1/6 / ln(13) * 13^(3x^2 + 2)" },
        { "4^x/2^x", "1 / ln(2) * 2^(x)" },                         // one base β = 2
        { "x*(1/2)^x", "(-x / ln(2) - 1 / (ln(2)^2)) * 2^(-x)" },
        { "13^(2+3/x)/x^2", "-1/3 * 13^(2 + 3 / x) / ln(13)" },     // u = 1/x first
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        RischResult r = risch_str(ok[i][0]);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        free_expr(r.result);
    }
    const char* none[] = { "13^(2+3*x^2)", "13^x/x", "2^x/x^2", "13^(2 + 3/x)*x^2" };
    for (size_t i = 0; i < sizeof none / sizeof none[0]; i++) {
        RischResult r = risch_str(none[i]);
        assert(r.status == RISCH_NONELEMENTARY && r.result);
        free_expr(r.result);
    }
    const char* outside[] = { "2^x*3^x", "2^x/(1+4^x)", "7^x*sin(x)", "(-2)^x", "2^(x+1/x)" };
    for (size_t i = 0; i < sizeof outside / sizeof outside[0]; i++) {
        RischResult r = risch_str(outside[i]);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
    }
    printf("  test_reg_integrate_numeric_base PASSED (%zu exact, %zu proofs, %zu refused)\n", sizeof ok / sizeof ok[0],
           sizeof none / sizeof none[0], sizeof outside / sizeof outside[0]);
}

// inverse trig and hyperbolic functions of one argument (a·x + b)/(c·x + d) (arcsubst.c): u = asin(L), ...
static void test_reg_integrate_inverse(void) {
    const char* ok[][2] = {
        { "x*asin(x)", "(1/2x^2 - 1/4) * asin(x) + 1/4x * sqrt(-x^2 + 1)" },
        { "atan(x)", "x * atan(x) - 1/2 * ln(abs(x^2 + 1))" },
        { "asinh(x)", "x * asinh(x) - sqrt(x^2 + 1)" },
        { "x*acosh(x)^2", "(1/2x^2 - 1/4) * acosh(x)^2 - 1/2x * sqrt(x^2 - 1) * acosh(x) + 1/4x^2 - 1/8" },
        { "atanh(1/(2*x))", "(x + 1/2) * atanh(1 / (2x)) + 1/2 * ln(abs(2x - 1))" },   // a Möbius argument
        { "asin(x)/sqrt(7-7*x^2)", "1/14 * sqrt(7) * asin(x)^2" },                     // sqrt(7) taken out
        { "asin(x)/(sqrt(1-x)*sqrt(1+x))", "1/2 * asin(x)^2" },                       // two linear roots paired
        // a second atan in the answer is not u = atan(5x) (it used to be collected as one: wrong by 5-10%)
        // real through acos's cut (|2x| > 1): it holds there under the standard convention (C's +0·i flips acos(2) alone)
        { "x^4*acos(2*x)^2", "1/5x^5 * acos(2x)^2 + (-1/25x^4 - 1/75x^2 - 1/150) * sqrt(-4x^2 + 1) * acos(2x) - 2/125x^5 - 2/225x^3 - 1/75x" },
        // by parts for a nonlinear argument (sqrtparts.c): G·arc(g) - ∫ G·g'·arc'(g)
        { "x*atan(x^2)", "1/2x^2 * atan(x^2) - 1/4 * ln(abs(x^4 + 1))" },
        { "x*acosh(x^2)", "1/2x^2 * acosh(x^2) - 1/2 * sqrt(x^4 - 1)" },
        { "atan(sqrt(x))", "x * atan(sqrt(x)) - sqrt(x) + atan(sqrt(x))" },
        { "x^3*(2+3*atan(5*x))/(7+11*x^2)^3", "(11475/13017664x^4 - 3/591712x^2 - 21/13017664) / (x^4 + 14/11x^2 + 49/121) * atan(5x) + (15/158752x^3 - 1/1331x^2 + 105/1746272x - 7/29282) / (x^4 + 14/11x^2 + 49/121) - 1065/91123648 * sqrt(77) * atan(1/7x * sqrt(77))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        RischResult r = risch_str(ok[i][0]);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        free_expr(r.result);
    }
    // a large answer through u = acosh(1/(5x)) (13,749 leaves of nested roots of e^u): by parts too, the shorter kept
    RischResult large = risch_str("x^7*(2 + 3*acosh(1/(5*x)))/sqrt(1 - 5^4*x^4)");
    assert(large.status == RISCH_OK && answer_leaves(answer_cost(large.result)) < 400);
    free_expr(large.result);
    // the last by parts: the rest |x|/sqrt(25x^6 + 1) is Chebyshev's non-elementary binomial
    const char* none[] = { "asin(x)/x", "x*atan(x)/(1+x^2)", "sqrt(5+20*x^2)*atan(2*x)", "x*asinh(1/(5*x^3))" };
    const char* near_pole[] = { "asin(5+7*x)/(5+7*x)^5", "(7+35*x)^2*(2+3*atanh(5*x))/x^5" };   // checked despite large values
    for (size_t i = 0; i < sizeof near_pole / sizeof near_pole[0]; i++) {
        RischResult r = risch_str(near_pole[i]);
        assert(r.status == RISCH_OK && r.result);
        free_expr(r.result);
    }
    for (size_t i = 0; i < sizeof none / sizeof none[0]; i++) {
        RischResult r = risch_str(none[i]);
        assert(r.status == RISCH_NONELEMENTARY && r.result);
        free_expr(r.result);
    }
    // ln with an inverse function, two functions, and answers that fail through a cut (atanh's |1/(2x)| > 1, acosh's
    // 3x + 2 < -1: there F' = -f or another real function)
    const char* outside[] = { "ln(x)*atan(x^2)", "asin(x)*acos(x)", "exp(3*atanh(1/(2*x)))*sqrt(5-5/(2*x))*x^3",
                              "x*exp(acosh(2+3*x))" };
    for (size_t i = 0; i < sizeof outside / sizeof outside[0]; i++) {
        RischResult r = risch_str(outside[i]);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
    }
    printf("  test_reg_integrate_inverse PASSED (%zu exact, %zu proofs, %zu refused)\n", sizeof ok / sizeof ok[0],
           sizeof none / sizeof none[0], sizeof outside / sizeof outside[0]);
}

static void test_reg_integrate_exp_root(void) {
    const char* ok[][2] = {
        { "exp(x)/sqrt(-3 + exp(2*x))", "ln(abs(exp(x) + sqrt(exp(2x) - 3)))" },
        { "exp(x)*sqrt(3 - 4*exp(2*x))", "1/2 * exp(x) * sqrt(-4 * exp(2x) + 3) + 3/4 * atan(2 * exp(x) / sqrt(-4 * exp(2x) + 3))" },
        { "((exp(x)-exp(-x))/(exp(x)+exp(-x)))/sqrt(exp(2*x) + exp(x))", "2 * sqrt(exp(2x) + exp(x)) / exp(x) + 1/2 * sqrt(-1 + sqrt(2)) * ln(abs((2 * exp(2x) + exp(x) + 1 + 2 * exp(x) * sqrt(exp(2x) + exp(x)) + sqrt(2) - sqrt(-2 + 2 * sqrt(2)) * (exp(x) + sqrt(exp(2x) + exp(x))) + sqrt(2 + 2 * sqrt(2))) / (2 * exp(2x) + exp(x) + 1 + 2 * exp(x) * sqrt(exp(2x) + exp(x)) + sqrt(2) - (-sqrt(-2 + 2 * sqrt(2)) * (exp(x) + sqrt(exp(2x) + exp(x))) + sqrt(2 + 2 * sqrt(2)))))) - sqrt(1 + sqrt(2)) * atan((sqrt(2 + 2 * sqrt(2)) * (exp(x) + sqrt(exp(2x) + exp(x))) + sqrt(-2 + 2 * sqrt(2))) * (2 * exp(2x) + exp(x) + 1 + 2 * exp(x) * sqrt(exp(2x) + exp(x)) + sqrt(2)) / (8 * exp(4x) + 8 * exp(3x) + 5 * exp(2x) + 2 * exp(x) - 1 + (8 * exp(3x) + 4 * exp(2x) + 4 * exp(x)) * sqrt(exp(2x) + exp(x))))" },   // a RootSum put back
        { "sqrt(exp(x)+1)", "2 * sqrt(exp(x) + 1) - ln(abs(1 + sqrt(exp(x) + 1))) + ln(abs(-1 + sqrt(exp(x) + 1)))" },
        { "sqrt(exp(2x)-1)", "sqrt(exp(2x) - 1) - atan(sqrt(exp(2x) - 1))" },
        { "1/(exp(x)*sqrt(1 - exp(-2*x)))", "2 * atan(exp(x) + sqrt(exp(2x) - 1))" },
        { "exp(x)*sqrt(exp(2x)+exp(x)+1)", "(1/2 * exp(x) + 1/4) * sqrt(exp(2x) + exp(x) + 1) + 3/8 * ln(abs(2 * exp(x) + 1 + 2 * sqrt(exp(2x) + exp(x) + 1)))" },
        { "sqrt(1 + ((exp(x)-exp(-x))/2)^2)", "1/2 * exp(x) - 1/2 / exp(x)" },
        { "sqrt(exp(2x)+2exp(x)+1)", "exp(x) + x" },
        { "1/sqrt(exp(x)^3+1)", "-1/3 * ln(abs(1 + sqrt(exp(3x) + 1))) + 1/3 * ln(abs(-1 + sqrt(exp(3x) + 1)))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "exp root: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* proved[] = { "exp(x)/sqrt(exp(3x)+1)", "sqrt((exp(x)-exp(-x))/2)" };   // 1/sqrt(u³ + 1); sqrt(sinh(x))
    for (size_t i = 0; i < sizeof proved / sizeof proved[0]; i++) {
        Expr* f = parse_input(proved[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_NONELEMENTARY && r.result && strstr(r.reason, "Chebyshev"));
        free_expr(r.result); free_expr(f);
    }
    const char* refused[][2] = {
        { "sqrt(-exp(x))", "real on no interval" },                    // real for u < 0 only
        { "x*sqrt(exp(x)+x)", "together with exp" },                   // x outside an exp, under the root
        { "sqrt(exp(x^2))", "together with exp" },
    };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i][0]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason && strstr(r.reason, refused[i][1]));
        free_expr(f);
    }
    printf("  test_reg_integrate_exp_root PASSED (%zu exact, %zu proofs, %zu refused)\n", sizeof ok / sizeof ok[0],
           sizeof proved / sizeof proved[0], sizeof refused / sizeof refused[0]);
}

// sin and cos of k·x under a root: x = tan, sin or cos of g·t maps Q(sin, cos) onto Q(x)(y0), y0 reserved
// (sqrt(1 - sin²) = |cos| is refused, not taken for y0); proofs carry over
static void test_reg_integrate_trig_root(void) {
    const char* ok[][2] = {
        { "(1 - 3*tan(x))/sqrt(4 + 3*tan(x))", "1/2 * sqrt(2) * ln(abs((3 * tan(x) + 9 + sqrt(2) * 3 * sqrt(3 * tan(x) + 4)) / (3 * tan(x) + 9 - sqrt(2) * 3 * sqrt(3 * tan(x) + 4))))" },
        { "sqrt(tan(x)^2 + 2*tan(x) + 2)", "ln(abs(tan(x) + 1 + sqrt(tan(x)^2 + 2 * tan(x) + 2))) + 1/4 * sqrt(-2 + 2 * sqrt(5)) * ln(abs((2 * tan(x)^2 + 2 * tan(x) + 3 + 2 * tan(x) * sqrt(tan(x)^2 + 2 * tan(x) + 2) + sqrt(5) - sqrt(2 + 2 * sqrt(5)) * (tan(x) + sqrt(tan(x)^2 + 2 * tan(x) + 2)) + sqrt(-2 + 2 * sqrt(5))) / (2 * tan(x)^2 + 2 * tan(x) + 3 + 2 * tan(x) * sqrt(tan(x)^2 + 2 * tan(x) + 2) + sqrt(5) - (-sqrt(2 + 2 * sqrt(5)) * (tan(x) + sqrt(tan(x)^2 + 2 * tan(x) + 2)) + sqrt(-2 + 2 * sqrt(5)))))) - 1/2 * sqrt(2 + 2 * sqrt(5)) * atan((sqrt(-2 + 2 * sqrt(5)) * (tan(x) + sqrt(tan(x)^2 + 2 * tan(x) + 2)) + sqrt(2 + 2 * sqrt(5))) * (2 * tan(x)^2 + 2 * tan(x) + 3 + 2 * tan(x) * sqrt(tan(x)^2 + 2 * tan(x) + 2) + sqrt(5)) / (8 * tan(x)^4 + 16 * tan(x)^3 + 24 * tan(x)^2 + 12 * tan(x) + 4 + (8 * tan(x)^3 + 8 * tan(x)^2 + 12 * tan(x)) * sqrt(tan(x)^2 + 2 * tan(x) + 2)))" },   // a RootSum put back
        { "sqrt(cos(2*x))*cos(x)", "1/2 * sin(x) * sqrt(-2 * sin(x)^2 + 1) - 1/2 * sqrt(2) * atan((-1 + sqrt(-2 * sin(x)^2 + 1)) / sin(x) / sqrt(2))" },
        { "(1/cos(x))*sqrt(4 + 3*(1/cos(x)))*tan(x)", "(8/9 * cos(x) + 2/3) * sqrt(4 * cos(x) + 3) * sqrt(cos(x)) / (cos(x)^2)" },
        { "sin(x)*sqrt(cos(x))", "-2/3 * cos(x) * sqrt(cos(x))" },
        { "cos(x)/sqrt(1+sin(x))", "2 * sqrt(sin(x) + 1)" },
        { "sqrt(1+sin(x))", "-2 * cos(x) * sqrt(sin(x) + 1) / (sin(x) + 1)" },
        { "sqrt(tan(x))", "1/4 * sqrt(2) * ln(abs(tan(x) - sqrt(2) * sqrt(tan(x)) + 1)) + 1/2 * sqrt(2) * atan(sqrt(2) * sqrt(tan(x)) - 1) - 1/4 * sqrt(2) * ln(abs(tan(x) + sqrt(2) * sqrt(tan(x)) + 1)) + 1/2 * sqrt(2) * atan(sqrt(2) * sqrt(tan(x)) + 1)" },
        { "sqrt(sin(x)^2+1)*cos(x)", "1/2 * sin(x) * sqrt(sin(x)^2 + 1) + 1/2 * ln(abs(sin(x) + sqrt(sin(x)^2 + 1)))" },
        { "sin(2x)/sqrt(1+cos(x)^2)", "-2 * sqrt(cos(x)^2 + 1)" },
        { "sqrt(2+2*sin(5+7*x))", "-2/7 * cos(7x + 5) * sqrt(2 * sin(7x + 5) + 2) / (sin(7x + 5) + 1)" },  // u = 7x + 5 first
        { "exp(2+3*x)*sqrt(1+exp(2+3*x))", "(2/9 * exp(3x + 2) + 2/9) * sqrt(exp(3x + 2) + 1)" },
        // the half angle u = tan(x/2) when every map leaves a root of y0: |sin|/sqrt(cos) = -2·sign(sin)·sqrt(cos)
        { "sqrt(sin(x)*tan(x))", "-2 * sqrt(tan(1/2x)^2) * sqrt(-tan(1/2x)^4 + 1) / (tan(1/2x)^3 + tan(1/2x))" },
        { "1/(sqrt(cos(x))*sqrt(2+2*sin(x)))", "-sqrt(-tan(1/2x)^2 + 1) * sqrt(2 * tan(1/2x)^2 + 4 * tan(1/2x) + 2) / (tan(1/2x)^2 + 2 * tan(1/2x) + 1)" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "trig root: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* proved[] = { "sqrt(cos(x))", "1/sqrt(sin(2x))", "1/sqrt(2+cos(x))", "1/sqrt(2+cos(1+3*x))",
                             "sqrt(sin(x))*sqrt(cos(x))" };   // the last in u = tan(x/2): sqrt(2u)·sqrt(1 - u²)   // the last: dx/y left in u = cos(x)
    for (size_t i = 0; i < sizeof proved / sizeof proved[0]; i++) {
        Expr* f = parse_input(proved[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_NONELEMENTARY && r.result && sqrt_is_proof(r.reason));
        free_expr(r.result); free_expr(f);
    }
    const char* refused[][2] = {
        { "1/((3+cos(x)^2)*sqrt(2+cos(x)))", "degree 3" },         // elliptic third kind, irrational poles
        { "x*sqrt(sin(x))", "together with" },                     // x outside sin
        { "sqrt(sin(1+x))*cos(2+x)", "together with" },            // arguments not multiples of one c + d·x
    };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i][0]);
        RischResult r = integrate_sqrt(f);
        if (!(r.status == RISCH_UNSUPPORTED && r.reason && strstr(r.reason, refused[i][1]))) fprintf(stderr, "trig refused: %s: %s\n", refused[i][0], r.reason);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason && strstr(r.reason, refused[i][1]));
        free_expr(f);
    }
    printf("  test_reg_integrate_trig_root PASSED (%zu exact, %zu proofs, %zu refused)\n", sizeof ok / sizeof ok[0],
           sizeof proved / sizeof proved[0], sizeof refused / sizeof refused[0]);
}

// x outside exp, ln, sin or cos: u = sqrt(a·x + b) (x = (u² - b)/a) or u = ln(x) (f = G(ln x)/x), then Risch,
// the algebraic or the rational integrator in u, and u put back; proofs carry over
static void test_reg_integrate_substituted(void) {
    const char* ok[][2] = {
        { "exp(sqrt(x))", "(-2 + 2 * sqrt(x)) * exp(sqrt(x))" },
        { "cos(sqrt(x))", "2 * sqrt(x) * sin(sqrt(x)) + 2 * cos(sqrt(x))" },
        { "tan(sqrt(x))/sqrt(x)", "-2 * ln(abs(cos(sqrt(x))))" },
        { "sin(sqrt(x + 1))/sqrt(x + 1)", "-2 * cos(sqrt(x + 1))" },
        { "ln(x)^2/x^(5/2)", "-2/3 * ln(abs(x))^2 / (x * sqrt(x)) - 8/9 * ln(abs(x)) / (x * sqrt(x)) - 16/27 / (x * sqrt(x))" },
        { "sqrt(x)*ln(x)", "2/3x * sqrt(x) * ln(abs(x)) - 4/9x * sqrt(x)" },
        { "exp(sqrt(2x+1))", "(-1 + sqrt(2x + 1)) * exp(sqrt(2x + 1))" },
        { "1/(x*sqrt(4 + ln(x)^2))", "ln(abs(ln(abs(x)) + sqrt(ln(abs(x))^2 + 4)))" },
        { "(ln(x)^2*sqrt(1 + ln(x)^2))/x", "(1/4 * ln(abs(x))^3 + 1/8 * ln(abs(x))) * sqrt(ln(abs(x))^2 + 1) - 1/8 * ln(abs(ln(abs(x)) + sqrt(ln(abs(x))^2 + 1)))" },
        { "ln(x)/(x*sqrt(1 + ln(x)))", "(2/3 * ln(abs(x)) - 4/3) * sqrt(ln(abs(x)) + 1)" },
        { "sqrt(ln(x))/x", "2/3 * ln(abs(x)) * sqrt(ln(abs(x)))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "substituted: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* proved[] = { "sqrt(x)*exp(x)", "cos(x)/sqrt(x)", "sin(x)/sqrt(1 + x)" };   // erf, Fresnel C and S
    for (size_t i = 0; i < sizeof proved / sizeof proved[0]; i++) {
        Expr* f = parse_input(proved[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_NONELEMENTARY && r.result);
        free_expr(r.result); free_expr(f);
    }
    const char* refused[] = { "x*sqrt(exp(x)+x)", "1/(x*sqrt(ln(2x)))" };  // ln 2 would stay
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result);
        free_expr(f);
    }
    printf("  test_reg_integrate_substituted PASSED (%zu exact, %zu proofs, %zu refused)\n", sizeof ok / sizeof ok[0],
           sizeof proved / sizeof proved[0], sizeof refused / sizeof refused[0]);
}

// fractional powers B^(p/q) (fracpow.c): one base, y = B^(1/N) through λ·L1^a1·L2^a2 in x^k (Möbius, Chebyshev's
// two cases), after a shift, u = B, several bases combined in one product, or t = L^(1/M) for inner roots;
// Chebyshev's proof for c·x^m·(a + b·x^n)^p; everything else refused
static void test_reg_integrate_fracpow(void) {
    const char* ok[][2] = {
        { "x^(1/3)/(1+x)", "3 * x^(1/3) - ln(abs(1 + x^(1/3))) + 1/2 * ln(abs(1 - x^(1/3) + x^(2/3))) - sqrt(3) * atan((-1 + 2 * x^(1/3)) / sqrt(3))" },
        { "1/(x^(1/4)+x^(1/3))", "-12 * x^(1/12) + 6 * x^(1/6) - 4 * x^(1/4) + 3 * x^(1/3) - 12/5 * x^(5/12) + 2 * sqrt(x) - 12/7 * x^(7/12) + 3/2 * x^(2/3) + 12 * ln(abs(1 + x^(1/12)))" },
        { "x^5*(1+x^3)^(1/3)", "(1/7x^6 + 1/28x^3 - 3/28) * (x^3 + 1)^(1/3)" },
        { "1/(x^2*(1+x^4)^(3/4))", "-1 / x * (x^4 + 1)^(1/4)" },                         // (m + 1)/n + p = -1
        { "(1 + 1/x^2)^(5/3)/x^3", "(-3/16x^4 - 3/8x^2 - 3/16) / x^4 * ((x^2 + 1) / x^2)^(2/3)" },
        { "1/((x - 1)^2*(x + 1))^(1/3)", "-ln(abs(-1 + 1 / (x - 1) * (x^3 - x^2 - x + 1)^(1/3))) + 1/2 * ln(abs(1 + 1 / (x - 1) * (x^3 - x^2 - x + 1)^(1/3) + 1 / (x^2 - 2x + 1) * (x^3 - x^2 - x + 1)^(2/3))) - sqrt(3) * atan((1 + 2 / (x - 1) * (x^3 - x^2 - x + 1)^(1/3)) / sqrt(3))" },
        { "(-3 + 2*x)*(-3*x + x^2)^(2/3)", "(3/5x^2 - 9/5x) * (x^2 - 3x)^(2/3)" },                   // u = B
        { "(x-1)/(3*x^2-6*x+4)^(1/3)", "1/4 * (3x^2 - 6x + 4)^(2/3)" },                            // x = t + 1
        { "(1 + x)^(1/4)/(1 - x)^(1/4)/x^2", "(x - 1) / x * ((x + 1) / (-x + 1))^(1/4) - 1/2 * ln(abs(1 + ((x + 1) / (-x + 1))^(1/4))) + 1/2 * ln(abs(-1 + ((x + 1) / (-x + 1))^(1/4))) - atan(((x + 1) / (-x + 1))^(1/4))" },
        { "(1 + x^(1/4))^(1/3)/sqrt(x)", "(-9/7 + 3/7 * x^(1/4) + 12/7 * sqrt(x)) * (1 + x^(1/4))^(1/3)" },   // t = x^(1/4)
        { "(1 + sqrt(x + 3))^(1/3)", "(6/7x + 27/14 + 3/14 * sqrt(x + 3)) * (1 + sqrt(x + 3))^(1/3)" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "fracpow: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* proved[] = { "(1+x^3)^(1/3)", "1/(x^6*(2+3*x^2)^(3/4))", "(x-1)^2*(3*x^2-6*x+4)^(1/3)" };
    for (size_t i = 0; i < sizeof proved / sizeof proved[0]; i++) {
        Expr* f = parse_input(proved[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_NONELEMENTARY && r.result);
        free_expr(r.result); free_expr(f);
    }
    const char* refused[] = { "1/((x + 1)*(x^3 + 2)^(1/3))", "x^(1/3)*sqrt(x+1)", "exp(x)*x^(1/3)", "2^(1/3)*x" };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
        free_expr(f);
    }
    const char* why = NULL;                                        // simplify and differentiate refuse them
    Expr* g = parse_input("x^(1/3)");
    assert(!simplify_sqrt(g, &why) && why && strstr(why, "indefinite"));
    free_expr(g);
    printf("  test_reg_integrate_fracpow PASSED (%zu exact, %zu proofs, %zu refused)\n", sizeof ok / sizeof ok[0],
           sizeof proved / sizeof proved[0], sizeof refused / sizeof refused[0]);
}

// roots of other roots (fracpow.c): inner roots of a Möbius V become powers of t = V^(1/M), inner square roots
// of a quadratic Q become rational through the conic's parametrization, and the integral in t (one level less
// nested) goes back to the root integrators; t is put back whole
static void test_reg_integrate_nested(void) {
    const char* ok[][2] = {
        { "sqrt(1+x+sqrt(x))", "(2/3x + 5/12 + 1/6 * sqrt(x)) * sqrt(x + 1 + sqrt(x)) - 3/8 * ln(abs(1 + 2 * sqrt(x) + 2 * sqrt(x + 1 + sqrt(x))))" },
        { "1/sqrt(2+sqrt(1+sqrt(x)))", "(-64/3 - 96/35 * sqrt(x) + (608/105 + 8/7 * sqrt(x)) * sqrt(1 + sqrt(x))) * sqrt(2 + sqrt(1 + sqrt(x)))" },
        { "sqrt(1/x+sqrt(1+1/x))", "x * sqrt(1 / x + sqrt((x + 1) / x)) + 3/4 * ln(abs(sqrt((x + 1) / x) + sqrt(1 / x + sqrt((x + 1) / x)))) - 3/4 * ln(abs(-2 + sqrt((x + 1) / x) + sqrt(1 / x + sqrt((x + 1) / x)))) - 1/2 * atan(1 + sqrt((x + 1) / x) + sqrt(1 / x + sqrt((x + 1) / x)))" },
        { "(1-x^(1/3))^(3/4)/x", "4 * (1 - x^(1/3))^(3/4) - 3 * ln(abs(1 + (1 - x^(1/3))^(1/4))) + 3 * ln(abs(-1 + (1 - x^(1/3))^(1/4))) + 6 * atan((1 - x^(1/3))^(1/4))" },
        { "sqrt(x-sqrt(x^2-1))", "2x * sqrt(x - sqrt(x^2 - 1)) - 2/3 * (x - sqrt(x^2 - 1))^(3/2)" },
        { "sqrt(1+sqrt(1+x^2))", "2/3x / sqrt(1 + sqrt(1 + x^2)) + 2/3x * sqrt(1 + sqrt(1 + x^2))" },
        { "x/(sqrt(1+x^2)*sqrt(1+sqrt(1+x^2)))", "2 * sqrt(1 + sqrt(1 + x^2))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "nested: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* refused[] = { "sqrt(sqrt(x^4+1)+x^2)/sqrt(x^4+1)", "sqrt(1+sqrt(1+x^3))" };   // quartic, cubic inside
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
        free_expr(f);
    }
    printf("  test_reg_integrate_nested PASSED (%zu exact, %zu refused)\n", sizeof ok / sizeof ok[0], sizeof refused / sizeof refused[0]);
}

// pseudo-elliptic integrands (fracpow.c): f = S·B^(q/N) with f·dx = u^s·T(u^N) du for u = R/B^(1/N), R = x, a
// linear factor or the tangent line of B at a rational pole (T found exactly by linear algebra); a sum, the even
// and odd parts or the partial fractions of S integrated piece by piece; a piece's proof proves nothing
static void test_reg_integrate_pullback(void) {
    const char* ok[][2] = {
        { "1/((2-x^2)*(x^2-1)^(1/4))", "-1/8 * sqrt(2) * ln(abs((x / ((x^2 - 1)^(1/4)) - sqrt(2)) / (x / ((x^2 - 1)^(1/4)) + sqrt(2)))) + 1/4 * sqrt(2) * atan(x / ((x^2 - 1)^(1/4)) / sqrt(2))" },
        { "1/(x*(x^2-3*x+2)^(1/3))", "1/4 * 2^(2/3) * ln(abs((-3x + 6) / ((x^2 - 3x + 2)^(1/3)) - 3 * 2^(2/3))) - 1/8 * 2^(2/3) * ln(abs((9x^2 - 36x + 36) / ((x^2 - 3x + 2)^(2/3)) + 3 * 2^(2/3) * (-3x + 6) / ((x^2 - 3x + 2)^(1/3)) + 18 * 2^(1/3))) - 1/4 * 2^(2/3) * sqrt(3) * atan(1/9 * 2^(1/3) * sqrt(3) * (-3x + 6) / ((x^2 - 3x + 2)^(1/3)) + 1/3 * sqrt(3))" },
        { "1/((1+x)*(1-x^3)^(1/3))", "1/4 * 2^(2/3) * ln(abs((-3x + 3) / ((-x^3 + 1)^(1/3)) - 3 * 2^(2/3))) - 1/8 * 2^(2/3) * ln(abs((9x^2 - 18x + 9) / ((-x^3 + 1)^(2/3)) + 3 * 2^(2/3) * (-3x + 3) / ((-x^3 + 1)^(1/3)) + 18 * 2^(1/3))) - 1/4 * 2^(2/3) * sqrt(3) * atan(1/9 * 2^(1/3) * sqrt(3) * (-3x + 3) / ((-x^3 + 1)^(1/3)) + 1/3 * sqrt(3))" },
        { "(3-x)/((1-x^2)^(1/3)*(3+x^2))", "-1/4 * 2^(1/3) * ln(abs((x^2 + 2x + 1) / ((-x^2 + 1)^(2/3)) - 2^(1/3) * (x + 1) / ((-x^2 + 1)^(1/3)) + 2^(2/3))) + 1/2 * 2^(1/3) * sqrt(3) * atan(1/3 * 2^(2/3) * sqrt(3) * (x + 1) / ((-x^2 + 1)^(1/3)) - 1/3 * sqrt(3)) + 1/2 * 2^(1/3) * ln(abs((x + 1) / ((-x^2 + 1)^(1/3)) + 2^(1/3)))" },
        { "x/((1+x)*(1-x^3)^(1/3))", "1/3 * ln(abs(1 + 1 / x * (-x^3 + 1)^(1/3))) - 1/6 * ln(abs(1 - 1 / x * (-x^3 + 1)^(1/3) + 1 / x^2 * (-x^3 + 1)^(2/3))) - 1/3 * sqrt(3) * atan((-1 + 2 / x * (-x^3 + 1)^(1/3)) / sqrt(3)) - 1/4 * 2^(2/3) * ln(abs((-3x + 3) / ((-x^3 + 1)^(1/3)) - 3 * 2^(2/3))) + 1/8 * 2^(2/3) * ln(abs((9x^2 - 18x + 9) / ((-x^3 + 1)^(2/3)) + 3 * 2^(2/3) * (-3x + 3) / ((-x^3 + 1)^(1/3)) + 18 * 2^(1/3))) + 1/4 * 2^(2/3) * sqrt(3) * atan(1/9 * 2^(1/3) * sqrt(3) * (-3x + 3) / ((-x^3 + 1)^(1/3)) + 1/3 * sqrt(3))" },
        { "(1-x^6)^(2/3)+(1-x^6)^(2/3)/x^6", "(-1/5x^12 + 2/5x^6 - 1/5) / x^5 / ((-x^6 + 1)^(1/3))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "pullback: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* refused[] = { "1/((5+x^2)*(2+3*x^2)^(1/3))", "1/((x+1)*(x^3+2)^(1/3))" };   // no family; no candidate
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
        free_expr(f);
    }
    printf("  test_reg_integrate_pullback PASSED (%zu exact, %zu refused)\n", sizeof ok / sizeof ok[0], sizeof refused / sizeof refused[0]);
}

// cube roots of even quadratics (fracpow.c): k/((x² + c')·(a + b·x²)^(1/3)), a > 0, b·c' = 9a or -3a, by the four
// closed forms (families A and B, signs of b/a), scaled by s = sqrt(|b/a|)·x; anything else refused
static void test_reg_integrate_cube_even(void) {
    const char* ok[][2] = {
        { "1/((3-x^2)*(1+x^2)^(1/3))", "-1/12 * 2^(1/3) * atan(x) + 1/4 * 2^(1/3) * atan(x / (1 + 2^(1/3) * (x^2 + 1)^(1/3))) - 1/24 * 2^(1/3) * sqrt(3) * ln(abs((x + sqrt(3)) / (x - sqrt(3)))) - 1/24 * 2^(1/3) * sqrt(3) * ln(abs((x + sqrt(3) * (1 - 2^(1/3) * (x^2 + 1)^(1/3))) / (x - sqrt(3) * (1 - 2^(1/3) * (x^2 + 1)^(1/3)))))" },
        { "1/((1+x^2)^(1/3)*(9+x^2))", "1/12 * atan(1/3 * x) + 1/12 * atan(1/3 * (1 - (x^2 + 1)^(1/3))^2 / x) - 1/24 * sqrt(3) * ln(abs((x + sqrt(3) * (1 - (x^2 + 1)^(1/3))) / (x - sqrt(3) * (1 - (x^2 + 1)^(1/3)))))" },
        { "1/((3+x^2)*(1-x^2)^(1/3))", "1/12 * 2^(1/3) * sqrt(3) * atan(sqrt(3) / x) + 1/12 * 2^(1/3) * sqrt(3) * atan(sqrt(3) * (1 - 2^(1/3) * (-x^2 + 1)^(1/3)) / x) - 1/24 * 2^(1/3) * ln(abs((1 + x) / (1 - x))) + 1/8 * 2^(1/3) * ln(abs((1 + 2^(1/3) * (-x^2 + 1)^(1/3) + x) / (1 + 2^(1/3) * (-x^2 + 1)^(1/3) - x)))" },
        { "1/((3-x^2)*(1-3*x^2)^(1/3))", "1/4 * atan((1 - (-3x^2 + 1)^(1/3)) / x) + 1/24 * sqrt(3) * ln(abs((1 + 1/3 * sqrt(3) * x) / (1 - 1/3 * sqrt(3) * x))) - 1/24 * sqrt(3) * ln(abs((x + 1/9 * sqrt(3) * (1 - (-3x^2 + 1)^(1/3))^2) / (x - 1/9 * sqrt(3) * (1 - (-3x^2 + 1)^(1/3))^2)))" },
        { "1/((18+x^2)*(2+x^2)^(1/3))", "1/24 * sqrt(2) * atan(1/6 * sqrt(2) * x) / (2^(1/3)) + 1/24 * sqrt(2) * atan(1/3 * sqrt(2) * (1 - (x^2 + 2)^(1/3) / (2^(1/3)))^2 / x) / (2^(1/3)) - 1/48 * sqrt(6) * ln(abs((x + sqrt(6) * (1 - (x^2 + 2)^(1/3) / (2^(1/3)))) / (x - sqrt(6) * (1 - (x^2 + 2)^(1/3) / (2^(1/3)))))) / (2^(1/3))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "cube even: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    printf("  test_reg_integrate_cube_even PASSED (%zu exact)\n", sizeof ok / sizeof ok[0]);
}

// powers of monomials (fracpow.c): (c·x^m)^(p/q) folded to c^(p/q)·x^(m·p/q) for m odd (real for x > 0 only), or
// for m even when m·p/q is an even integer; |x|-like powers ((x^4)^(1/4) = |x|) are left alone and refused
static void test_reg_integrate_monomial_power(void) {
    const char* ok[][2] = {
        { "1/(1+(x^3)^(2/3))", "atan(x)" },
        { "1/(1+4*(x^6)^(1/3))", "1/2 * atan(2x)" },
        { "(8*x^3)^(1/3)", "x^2" },
        { "(x^3)^(5/6)", "2/7x^3 * sqrt(x)" },
        { "1/(x+(x^9)^(1/3))", "ln(abs(x)) - 1/2 * ln(abs(x^2 + 1))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "monomial power: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* refused[] = { "(x^4)^(1/4)", "1/(1+(x^2)^(1/4))" };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
        free_expr(f);
    }
    printf("  test_reg_integrate_monomial_power PASSED (%zu exact, %zu refused)\n", sizeof ok / sizeof ok[0], sizeof refused / sizeof refused[0]);
}

// ln of algebraic functions by parts (sqrtparts.c): ∫ B·ln(H) = G·ln(H) - ∫ G·H'/H with G = ∫ B algebraic; refused
// when ln appears non-linearly or a cofactor's antiderivative has logs of its own
static void test_reg_integrate_sqrt_parts(void) {
    const char* ok[][2] = {
        { "ln(x+sqrt(1+x^2))", "x * ln(abs(x + sqrt(x^2 + 1))) - sqrt(x^2 + 1)" },
        { "x*ln(x+sqrt(1+x^2))/sqrt(1+x^2)", "sqrt(x^2 + 1) * ln(abs(x + sqrt(x^2 + 1))) - x" },
        { "x*ln(x)/sqrt(x^2-1)", "sqrt(x^2 - 1) * ln(abs(x)) - sqrt(x^2 - 1) + 2 * atan(x + sqrt(x^2 - 1))" },
        { "ln(x-sqrt(1+x^2))", "x * ln(abs(x - sqrt(x^2 + 1))) + sqrt(x^2 + 1)" },
        { "ln(x - sqrt(-1 + x^2))", "x * ln(abs(x - sqrt(x^2 - 1))) + sqrt(x^2 - 1)" },        // was refused
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "by parts: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        free_expr(r.result); free_expr(f);
    }
    const char* refused[] = { "ln(x)*ln(x+sqrt(1+x^2))", "ln(1+x)/(x*sqrt(1+x^2))" };
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
        free_expr(f);
    }
    printf("  test_reg_integrate_sqrt_parts PASSED (%zu exact, %zu refused)\n", sizeof ok / sizeof ok[0], sizeof refused / sizeof refused[0]);
}

// purely algebraic antiderivatives under a root of any degree (algpart.c: Q' + Q·U'/(2U) = b by a linear system),
// and parts with powers of x (sqrtparts.c: ∫ x^k·g = x^k·G - k·∫ x^(k-1)·G); Chebyshev's proofs stay proofs
static void test_reg_integrate_alg_part(void) {
    const char* ok[][2] = {
        { "(2+5*x^4)*sqrt(2*x+x^5)", "(2/3x^5 + 4/3x) * sqrt(x^5 + 2x)" },
        { "(x^4-1)/(1+x^4)^(3/2)", "-x * sqrt(x^4 + 1) / (x^4 + 1)" },
        { "(x^4-1)/(x^2*sqrt(x^4+x^2+1))", "sqrt(x^4 + x^2 + 1) / x" },
        { "1/cos(x)^(3/2)+sqrt(cos(x))", "2 * sin(x) * sqrt(cos(x)) / cos(x)" },
        { "x/cos(x)^(3/2)+x*sqrt(cos(x))", "2 * x * sin(x) * sqrt(cos(x)) / cos(x) + 4 * sqrt(cos(x))" },
        { "x^2*sqrt(exp(x))", "2 * x^2 * sqrt(exp(x)) - 8 * x * sqrt(exp(x)) + 16 * sqrt(exp(x))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "algebraic part: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        free_expr(r.result); free_expr(f);
    }
    Expr* f = parse_input("1/sqrt(x^4+1)");                        // still Chebyshev's proof
    RischResult r = integrate_sqrt(f);
    assert(r.status == RISCH_NONELEMENTARY);
    free_expr(r.result); free_expr(f);
    f = parse_input("x*sqrt(cos(x))");                             // the cofactor's integral is elliptic: refused
    r = integrate_sqrt(f);
    assert(r.status == RISCH_UNSUPPORTED && !r.result);
    free_expr(f);
    printf("  test_reg_integrate_alg_part PASSED (%zu exact, 1 proof, 1 refused)\n", sizeof ok / sizeof ok[0]);
}
// ln with sin/cos (lnsubst.c, sqrtparts.c): u = ln(a·x + b) when sin, cos and exp see x only through it; else the
// derivative divides (B = c·H'/H, c exact through tan(H)) or by parts (∫ B without logs); a proof for the rest
// after parts is one for the whole
static void test_reg_integrate_ln_trig(void) {
    const char* ok[][2] = {
        { "sin(ln(x))", "1/2 * x * sin(ln(abs(x))) - 1/2 * x * cos(ln(abs(x)))" },
        { "1/(x*(1+sin(ln(x))))", "-2 / (tan(1/2 * ln(abs(x))) + 1)" },                      // e^u/e^u merged
        { "ln(cos(x))*tan(x)", "-1/2 * ln(abs(cos(x)))^2" },                                  // the derivative divides
        { "tan(x)/ln(cos(x))", "-ln(abs(ln(abs(cos(x)))))" },
        { "cos(x)*ln(sin(x))", "sin(x) * ln(abs(sin(x))) - sin(x)" },                         // by parts
        { "ln(tan(x))/cos(x)^4", "(1/3 * tan(x)^3 + tan(x)) * ln(abs(tan(x))) - 1/9 * tan(x)^3 - tan(x)" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_exp(f);
        if (r.status != RISCH_OK) fprintf(stderr, "ln trig: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        free_expr(r.result); free_expr(f);
    }
    const char* proved[] = { "ln(sin(x))*sin(x)^2", "ln(x)*sin(x)" };   // the rests x·cot(x) and cos(x)/x (Ci)
    for (size_t i = 0; i < 2; i++) {
        Expr* g = parse_input(proved[i]);
        RischResult p = integrate_exp(g);
        assert(p.status == RISCH_NONELEMENTARY);
        free_expr(p.result); free_expr(g);
    }
    Expr* f;
    RischResult r;
    f = parse_input("ln(exp(cos(x)))");                            // exp of a non-polynomial in the rest: refused
    r = integrate_exp(f);
    assert(r.status == RISCH_UNSUPPORTED && !r.result);
    free_expr(f);
    printf("  test_reg_integrate_ln_trig PASSED (%zu exact, 2 proofs, 1 refused)\n", sizeof ok / sizeof ok[0]);
}



// Trager's log part for one root of degree >= 3 (trager.c): residues ±sqrt(s), s rational, at the simple poles off U;
// g = sqrt(s)·A + B·y vanishing m times there from a linear system mod D^m; κ fixed by an exact identity; a nonzero
// rest without residues (x^j·dx/y) after the logs is a proof
static void test_reg_integrate_trager(void) {
    const char* ok[][2] = {
        { "(1+x)/((2-x)*sqrt(1+x^3))", "1/3 * ln(abs((x^2 + 2x + 1 + 3 * sqrt(x^3 + 1)) / (x^2 + 2x + 1 - 3 * sqrt(x^3 + 1))))" },  // m = 3
        { "(2-2*x-x^2)/((2+x^2)*sqrt(1+x^3))", "2 * atan((x + 1) / sqrt(x^3 + 1))" },                                           // s < 0
        { "(1-x^2)/((1+x^2)*sqrt(1+x^4))", "1/2 * sqrt(2) * atan(sqrt(2) * x / sqrt(x^4 + 1))" },
        { "sqrt(1+x^4)/(1-x^4)", "1/8 * sqrt(2) * ln(abs((sqrt(2) * x + sqrt(x^4 + 1)) / (sqrt(2) * x - sqrt(x^4 + 1)))) + 1/4 * sqrt(2) * atan(sqrt(2) * x / sqrt(x^4 + 1))" },
        { "sqrt(1-x^4)/(1+x^4)",                                                            // residues ±1/4 ± i/4: two classes
          "-1/4 * ln(abs((x^3 - x + sqrt(-x^4 + 1)) / (x^3 - x - sqrt(-x^4 + 1)))) + 1/2 * atan((x^3 + x) / sqrt(-x^4 + 1))" },
        { "x/sqrt(x^4+10*x^2-96*x-71)",                                                     // Pell: residues at ∞, m = 8
          "1/8 * ln(abs(x^8 + 20x^6 - 128x^5 + 54x^4 - 1408x^3 + 3124x^2 + 10001 + (x^6 + 15x^4 - 80x^3 + 27x^2 - 528x + 781) * sqrt(x^4 + 10x^2 - 96x - 71)))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "trager: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* refused[] = { "1/((x^2+2)*sqrt(x^3+1))",               // residues over Q(sqrt(-2)): no Mazur here
                              "x/((4-x^3)*sqrt(1-x^3))",               // residues in Q(2^(1/3), sqrt(-3)): degree 6
                              "x/sqrt(x^4+x+1)" };                     // ∞+ - ∞- not torsion of order <= 24
    for (size_t i = 0; i < sizeof refused / sizeof refused[0]; i++) {
        Expr* f = parse_input(refused[i]);
        RischResult r = integrate_sqrt(f);
        assert(r.status == RISCH_UNSUPPORTED && !r.result && r.reason);
        free_expr(f);
    }
    const char* proved[] = { "1/sqrt(x*(1-x)*(2-x))",                  // dx/y: the first kind
                             "1/((x+1)*sqrt(x^3+1))",                  // a Hermite step leaves (x + 1)/(3y): the second kind
                             "1/((x-2)*sqrt(x^3+1))",                  // the log at x = 2 leaves dx/y
                             "(1+x)/sqrt(x^4+1)",                      // Pell takes x/y, dx/y is left
                             "(3*x^2+1)/sqrt(x^4+x^2+1)",              // x^2/y: the second kind at ∞±
                             "1/(sqrt(x)*sqrt(x+1)*sqrt(x+2))",        // one piece of a product of roots
                             "(2+3*x^2)/(x^2*sqrt(5+x^4))",            // a pole at 0 with residue 0: D | P
                             "sqrt(8*x-8*x^2+4*x^3-x^4)" };            // in t = 1/x the places at ∞ carry no residue
    for (size_t i = 0; i < sizeof proved / sizeof proved[0]; i++) {
        Expr* f = parse_input(proved[i]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_NONELEMENTARY) fprintf(stderr, "trager: %s: %s\n", proved[i], r.reason);
        assert(r.status == RISCH_NONELEMENTARY && r.reason == ELLIPTIC_PROOF);
        free_expr(f);
        if (r.result) free_expr(r.result);
    }
    const char* mazur[] = { "1/((x+2)*sqrt(x^3+1))",                     // (-2, sqrt(-7)·1): the twist by -7, infinite order
                            "1/((x-2)*sqrt(x^4-1))", "1/((3+cos(x))*sqrt(2+cos(x)))",
                            "1/((x+2)*sqrt(x)*sqrt(x+1)*sqrt(x+3))" };
    for (size_t i = 0; i < sizeof mazur / sizeof mazur[0]; i++) {
        Expr* f = parse_input(mazur[i]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_NONELEMENTARY) fprintf(stderr, "mazur: %s: %s\n", mazur[i], r.reason);
        assert(r.status == RISCH_NONELEMENTARY && r.reason == MAZUR_PROOF);
        free_expr(f);
        if (r.result) free_expr(r.result);
    }
    const char* torsion[][2] = { { "x^3+1", "(1+x)/((2-x)*(1+x^3))" },   // (2, 3) has order 6: the answer above
                                 { "x^3+1", "1/(x*(x^3+1))" },            // (0, 1) has order 3 (Chebyshev: elementary)
                                 { "x^4-1", "1/(x*(x^4-1))" } };          // a quartic, through x = r + 1/t
    for (size_t i = 0; i < sizeof torsion / sizeof torsion[0]; i++) {
        Expr *pu = parse_input(torsion[i][0]), *pb = parse_input(torsion[i][1]), *u = canonicalize(pu), *b = canonicalize(pb);
        QFn q = qfn_from(poly_copy(b->ratfn.num), poly_copy(b->ratfn.den));
        assert(!torsion_refutes(u->poly, &q));                         // elementary integrals: never refuted
        qfn_free(&q); free_expr(u); free_expr(b); free_expr(pu); free_expr(pb);
    }
    printf("  test_reg_integrate_trager PASSED (%zu exact, %zu non-elementary, %zu by Mazur, %zu refused)\n", sizeof ok / sizeof ok[0],
           sizeof proved / sizeof proved[0], sizeof mazur / sizeof mazur[0], sizeof refused / sizeof refused[0]);
}

// RootSums over an even quartic c4·t⁴ + c2·t² + c0 written as ln and atan with radicals (rootreal.c): pairs
// ±τ, real (ln), imaginary (atan) or complex (one ln and one atan over all four roots); definite values exact
static void test_reg_rootsum_real(void) {
    const char* ok[][2] = {
        { "1/(x^4+x^2+2)", "1/56 * sqrt(14 + 28 * sqrt(2)) * ln(abs((x^2 + sqrt(2) + sqrt(-1 + 2 * sqrt(2)) * x) / (x^2 + sqrt(2) - sqrt(-1 + 2 * sqrt(2)) * x))) - 1/28 * sqrt(-14 + 28 * sqrt(2)) * atan(sqrt(1 + 2 * sqrt(2)) * x * (x^2 + sqrt(2)) / (x^4 - 2))" },
        { "1/(x^4+3x^2+1)", "(-1/2 + 1/10 * sqrt(5)) * atan((-1/2 - 1/2 * sqrt(5)) / x) + (-1/2 - 1/10 * sqrt(5)) * atan((-1/2 + 1/2 * sqrt(5)) / x)" },
        { "1/(x^4+3*x^2-1)", "1/52 * sqrt(78 + 26 * sqrt(13)) * ln(abs((x + (-1/4 + 3/52 * sqrt(13)) * sqrt(78 + 26 * sqrt(13))) / (x - (-1/4 + 3/52 * sqrt(13)) * sqrt(78 + 26 * sqrt(13))))) - 1/26 * sqrt(-78 + 26 * sqrt(13)) * atan((-1/4 - 3/52 * sqrt(13)) * sqrt(-78 + 26 * sqrt(13)) / x)" },
        { "x^2/(x^4+x^2+2)", "1/28 * sqrt(7 + 14 * sqrt(2)) * ln(abs((x^2 + sqrt(2) - sqrt(-1 + 2 * sqrt(2)) * x) / (x^2 + sqrt(2) + sqrt(-1 + 2 * sqrt(2)) * x))) - 1/14 * sqrt(-7 + 14 * sqrt(2)) * atan(sqrt(1 + 2 * sqrt(2)) * x * (x^2 + sqrt(2)) / (x^4 - 2))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        Expr* F = integrate(f, "x");
        assert(F && !expr_has_rootsum(F));
        expect_str(expr_to_string(F), ok[i][1]);
        assert(derivative_matches(F, f));
        free_expr(F); free_expr(f);
    }
    const char* exact[][4] = {                                     // f, a, b, the value
        { "1/(x^4+x^2+2)", "-inf", "inf", "1/14 * sqrt(-14 + 28 * sqrt(2)) * pi" },
        { "1/(x^4+3x^2+1)", "0", "1", "1/2 * atan(1/2) + 1/20 * sqrt(5) * pi" },
        { "x^2/(x^4+x^2+2)", "0", "inf", "1/14 * sqrt(-7 + 14 * sqrt(2)) * pi" },
    };
    for (size_t i = 0; i < sizeof exact / sizeof exact[0]; i++) {
        DefiniteResult d = definite_str(exact[i][0], exact[i][1], exact[i][2]);
        assert(d.exact && !d.error);
        expect_str(expr_to_string(d.exact), exact[i][3]);
        definite_free(&d);
    }
    Expr* f = parse_input("1/(x^4+x+1)");                            // not even: the RootSum stays
    Expr* F = integrate(f, "x");
    assert(F && expr_has_rootsum(F));
    free_expr(F); free_expr(f);
    printf("  test_reg_rootsum_real PASSED (%zu forms, %zu definite values, 1 kept)\n", sizeof ok / sizeof ok[0], sizeof exact / sizeof exact[0]);
}

// U for a trial: linear, a square leading coefficient (Euler), -a·x² + b·x + k² (the point (0, k)),
// or with no rational point at all (the reduction): c - x², shifted or scaled
static Expr* random_radicand(int kind) {
    long a = rnd(1, 3), b = rnd(-2, 2), k = rnd(2, 3);
    switch (kind) {
        case 0: return create_poly_expr(poly_si((long[]){ rnd(1, 3), a }, 1));
        case 1: {
            long c = rnd(1, 4);
            if (b * b == 4 * a * a * c) c++;                        // a perfect square is |p|: not this setting
            return create_poly_expr(poly_si((long[]){ c, b, a * a }, 2));
        }
        case 2: return create_poly_expr(poly_si((long[]){ k * k, b, -(a + 1) }, 2));
        default: {                                              // no rational point: c - x², c ∈ {3, 7, 11}, 7 - (x - 1)², 2·(7 - x²)
            static const long cs[][3] = { { 3, 0, -1 }, { 7, 0, -1 }, { 11, 0, -1 }, { 6, 2, -1 }, { 14, 0, -2 } };
            const long* c = cs[rnd(0, 4)];
            return create_poly_expr(poly_si((long[]){ c[0], c[1], c[2] }, 2));
        }
    }
}

// (c1·x + c0)/(x + d)·sqrt(U) + (e1·x + e0)/sqrt(U) integrates (deg U <= 2 with a parametrization),
// and so does D(p·sqrt(U) + q) for polynomials p, q; every answer is checked by the numeric derivative
static void test_prop_integrate_sqrt(void) {
    int checked = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        Expr* U = random_radicand(trial % 4);
        Expr* y = create_sqrt(expr_copy(U));
        Expr* f;
        if (trial % 4 == 3) {                                       // reduction: p(x)·y + q(x)/y + k/((x + e)·y) [+ 1/((x² + g)^j·y)]
            f = create_add(create_mul(create_poly_expr(poly_si((long[]){ rnd(-3, 3), rnd(-2, 2), rnd(-2, 2) }, 2)), expr_copy(y)),
                           create_div(create_poly_expr(poly_si((long[]){ rnd(-3, 3), rnd(1, 3) }, 1)), expr_copy(y)));
            Expr* lin = create_mul(create_poly_expr(poly_si((long[]){ rnd(3, 5), 1 }, 1)), expr_copy(y));
            f = create_add(f, create_div(create_const(rnd(1, 3)), lin));
            if (trial % 8 == 7) {
                Expr* q = create_pow(create_poly_expr(poly_si((long[]){ rnd(1, 3), 0, 1 }, 2)), create_const(rnd(1, 2)));
                f = create_add(f, create_div(create_poly_expr(poly_si((long[]){ rnd(-2, 2), 1 }, 1)), create_mul(q, expr_copy(y))));
            }
        } else if (trial % 2) {
            Expr* r = create_div(create_poly_expr(poly_si((long[]){ rnd(-3, 3), rnd(1, 3) }, 1)),
                                 create_add(create_var("x"), create_const(rnd(3, 5))));   // poles outside the sample range
            f = create_add(create_mul(r, expr_copy(y)),
                           create_div(create_poly_expr(poly_si((long[]){ rnd(-3, 3), rnd(-2, 2) }, 1)), expr_copy(y)));
        } else {
            Expr* F = create_add(create_mul(create_poly_expr(poly_si((long[]){ rnd(-3, 3), rnd(-2, 2), rnd(1, 2) }, 2)), expr_copy(y)),
                                 create_poly_expr(poly_si((long[]){ 0, rnd(-3, 3) }, 1)));
            const char* why = NULL;
            f = differentiate_sqrt(F, &why);
            assert(f);
            free_expr(F);
        }
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) { char* s = expr_to_string(f); fprintf(stderr, "sqrt f = %s: %s\n", s, r.reason); free(s); }
        assert(r.status == RISCH_OK);
        assert(derivative_matches(r.result, f));
        checked++;
        free_expr(r.result); free_expr(f); free_expr(y); free_expr(U);
    }
    printf("  test_prop_integrate_sqrt PASSED (%d trials, each checked by its derivative)\n", checked);
}

// ∫_a^b with a square root, through integrate_definite_sqrt (bounds as for definite_str)
static DefiniteResult definite_sqrt_str(const char* f, const char* a, const char* b) {
    Expr* e = parse_input(f);
    Rational ra, rb;
    rat_init(&ra); rat_init(&rb);
    Bounds ab = { { &ra, bound_str(&ra, a), false }, { &rb, bound_str(&rb, b), false } };
    DefiniteResult r = integrate_definite_sqrt(e, &ab);
    rat_clear(&ra); rat_clear(&rb);
    free_expr(e);
    return r;
}

static void test_reg_definite_sqrt(void) {
    const char* cases[][4] = {
        { "sqrt(1-x^2)", "0", "1", "1/4 * pi" },                       // the point (0, 1): atan((y - 1)/x) is 0/0 at 0
        { "sqrt(1-x^2)", "1", "0", "-1/4 * pi" },
        { "1/sqrt(1-x^2)", "0", "1", "1/2 * pi" },                     // an infinite (integrable) end
        { "x/sqrt(1-x^2)", "0", "1", "1" },
        { "1/sqrt(1+x^2)", "0", "1", "ln(1 + sqrt(2))" },
        { "sqrt(x)", "0", "4", "16/3" },
        { "1/sqrt(x*(1-x))", "0", "1", "pi" },                         // atan(y/x) → π/2 as x → 0+
        { "sqrt(2x-x^2)", "0", "2", "1/2 * pi" },
        { "1/sqrt(4x-x^2)", "0", "1", "1/3 * pi" },
        { "1/(x*sqrt(x^2-1))", "1", "2", "1/3 * pi" },
        { "x^3*sqrt(x^2+1)", "0", "2", "10/3 * sqrt(5) + 2/15" },
        { "1/sqrt(3-x^2)", "-1", "1", "2 * atan(1/2 * sqrt(2))" },     // the reduction (no rational point)
        { "1/sqrt(3x^2+2)", "0", "1", "1/3 * sqrt(3) * ln(3 + sqrt(15)) - 1/6 * sqrt(3) * ln(6)" }, // sqrt(3)·sqrt(U) folded
        { "1/((x-2)*sqrt(3-x^2))", "-3/2", "3/2", "-atan(4 * sqrt(3))" },                 // other poles, no rational point
        { "1/(x*sqrt(3x^2+2))", "1/2", "1", "-1/2 * sqrt(2) * ln(2 + sqrt(10)) + 1/2 * sqrt(2) * ln(4 + sqrt(22))" },
        { "1/((x^2+1)*sqrt(3-x^2))", "-1", "1/2", "1/4 * atan(1/4 * sqrt(2)) - 1/4 * atan(7/44 * sqrt(11)) + 1/4 * pi" }, // atan's jump at 0
        { "1/(1+x^2)^(3/2)", "0", "inf", "1" },                                           // infinite bounds: x = 1/u
        { "1/(1+x^2)^(3/2)", "-inf", "inf", "2" },
        { "1/(1+x^2)^(3/2)", "inf", "0", "-1" },
        { "1/(x*sqrt(x^2-1))", "1", "inf", "1/2 * pi" },
        { "(sqrt(x^2+1)-x)^2", "0", "inf", "2/3" },                                        // a and b·y cancel at ∞
        { "1/((x+1)*sqrt(x))", "0", "inf", "pi" },
        { "1/((x^2+1)*sqrt(x^2+3))", "0", "inf", "-1/2 * sqrt(2) * atan(1/2 * sqrt(2)) + 1/4 * sqrt(2) * pi" }, // = 1/2·sqrt(2)·atan(sqrt(2))
        { "x/(x^2+2)^(3/2)", "-inf", "-1", "-1/3 * sqrt(3)" },
        { "1/((x+3)*sqrt(x^2+2))", "0", "inf", "1/11 * sqrt(11) * ln(3 + sqrt(11) + sqrt(2)) - 1/11 * sqrt(11) * ln(abs(3 - sqrt(11) + sqrt(2)))" }, // ∞/∞ in the ln
    };
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        DefiniteResult r = definite_sqrt_str(cases[i][0], cases[i][1], cases[i][2]);
        if (!r.exact) fprintf(stderr, "definite sqrt %s: %s\n", cases[i][0], r.error ? r.error : r.note);
        assert(!r.error && r.exact);
        expect_str(expr_to_string(r.exact), cases[i][3]);
        definite_free(&r);
    }
    const char* errors[][3] = { { "sqrt(x^2-1)", "0", "1" },             // not real on the range
                                { "sqrt(x)/(x-1/2)", "0", "1" },          // a pole inside
                                { "1/(1-x)^(3/2)", "0", "1" },            // (1 - x)^(-3/2) at 1 diverges
                                { "sqrt(1-x^2)", "0", "inf" },           // not real on the range
                                { "1/sqrt(x^2+1)", "0", "inf" },         // ~ 1/x: diverges
                                { "(sqrt(x^2+1)-x)^3", "-inf", "inf" } }; // ~ 8|x|³ at -∞
    for (size_t i = 0; i < sizeof errors / sizeof errors[0]; i++) {
        DefiniteResult r = definite_sqrt_str(errors[i][0], errors[i][1], errors[i][2]);
        assert(r.error && !r.exact);
    }
    DefiniteResult d = definite_sqrt_str("1/sqrt(x^3+1)", "0", "1");     // elliptic: the number only
    assert(!d.error && !d.exact && d.note && fabs(d.approx - 0.9096042426) < 1e-9);
    DefiniteResult e = definite_sqrt_str("1/((x^2+x+1)*sqrt(3-x^2))", "0", "1");   // a RootSum over an even quartic: exact
    assert(!e.error && e.exact && fabs(e.approx - 0.3657491027) < 1e-9);
    definite_free(&e);
    DefiniteResult g = definite_sqrt_str("1/sqrt(x^4+1)", "0", "inf");             // elliptic on [0, ∞): Γ(1/4)²/(4√π)
    assert(!g.error && !g.exact && g.note && fabs(g.approx - 1.8540746773013719) < 1e-9);
    printf("  test_reg_definite_sqrt PASSED (%zu exact, %zu errors, 3 numeric)\n", sizeof cases / sizeof cases[0], sizeof errors / sizeof errors[0]);
}

// |p| = sqrt(p²) as a sign root: ∫ c·|p|·y = (|p|/p)·∫ c·p·y between the roots of p; definite integrals
// split at the rational roots of p inside, |p| = ±p on each piece
static void test_reg_integrate_abs(void) {
    const char* ok[][2] = {
        { "sqrt(x^2)", "1/2x * sqrt(x^2)" },
        { "1/sqrt(x^2)", "sqrt(x^2) / x * ln(abs(x))" },
        { "x*sqrt((x+1)^2)", "(1/3x^3 + 1/2x^2) * sqrt(x^2 + 2x + 1) / (x + 1)" },
        { "sqrt(x^2*(x+1)^2)", "(1/3x^2 + 1/2x) * sqrt(x^2 + 2x + 1) * sqrt(x^2) / (x + 1)" },
        { "sqrt(x^6)", "1/4x^3 * sqrt(x^2)" },
        { "sqrt(1+1/x^2)", "sqrt(x^2) / x * (sqrt(x^2 + 1) - ln(abs(x + 1 + sqrt(x^2 + 1))) + ln(abs(x - 1 + sqrt(x^2 + 1))))" },
        { "sqrt(x^2)*sqrt(x+1)", "(2/5x^2 + 2/15x - 4/15) * sqrt(x^2) * sqrt(x + 1) / x" },
        { "sqrt(1-sin(x)^2)", "sqrt(cos(x)^2) / cos(x) * sin(x)" },
        { "sqrt(1+tan(x)^2)", "-sqrt(cos(x)^2) / cos(x) * ln(abs((-1 + sin(x)) / cos(x)))" },
        { "1/sqrt(-1 + ((exp(x)+exp(-x))/2)^2)", "sqrt(exp(2x) - 2 * exp(x) + 1) / (exp(x) - 1) * (-ln(exp(x) + 1) + ln(abs(exp(x) - 1)))" },
    };
    for (size_t i = 0; i < sizeof ok / sizeof ok[0]; i++) {
        Expr* f = parse_input(ok[i][0]);
        RischResult r = integrate_sqrt(f);
        if (r.status != RISCH_OK) fprintf(stderr, "abs: %s: %s\n", ok[i][0], r.reason);
        assert(r.status == RISCH_OK);
        expect_str(expr_to_string(r.result), ok[i][1]);
        assert(derivative_matches(r.result, f));
        free_expr(r.result); free_expr(f);
    }
    const char* exact[][4] = {                                     // f, a, b, the value
        { "sqrt((x-1)^2)", "0", "2", "1" },
        { "x*sqrt((x-1)^2)", "0", "3", "29/6" },
        { "sqrt(x^2*(x-1)^2)", "-1", "2", "11/6" },
        { "sqrt(x^2)", "1", "-1", "-1" },
        { "sqrt(x^2)/(x^2+1)^2", "-inf", "inf", "1" },
    };
    for (size_t i = 0; i < sizeof exact / sizeof exact[0]; i++) {
        DefiniteResult d = definite_sqrt_str(exact[i][0], exact[i][1], exact[i][2]);
        assert(d.exact && !d.error);
        expect_str(expr_to_string(d.exact), exact[i][3]);
        definite_free(&d);
    }
    DefiniteResult d = definite_sqrt_str("sqrt((x^2-2)^2)", "0", "2");  // |x² - 2| changes sign at sqrt(2)
    assert(d.error && strstr(d.error, "irrational"));
    definite_free(&d);
    Expr* f = parse_input("1/(sqrt(x^2)-x)");                          // 0 for x > 0
    RischResult r = integrate_sqrt(f);
    assert(r.status == RISCH_UNSUPPORTED && strstr(r.reason, "zero on an interval"));
    free_expr(f);
    printf("  test_reg_integrate_abs PASSED (%zu exact, %zu definite, 2 refused)\n", sizeof ok / sizeof ok[0], sizeof exact / sizeof exact[0]);
}


// random integrands of test_prop_integrate_sqrt on [0, 1/2] ([-1, 1/2] with no rational point), where every kind of U is positive:
// the exact value always passes the run-time quadrature check
static void test_prop_definite_sqrt(void) {
    int exact = 0;
    for (int trial = 0; trial < TRIALS; trial++) {
        Expr* U = random_radicand(trial % 4);
        Expr* y = create_sqrt(U);
        Expr* r = create_div(create_poly_expr(poly_si((long[]){ rnd(-3, 3), rnd(1, 3) }, 1)),
                             create_add(create_var("x"), create_const(rnd(3, 5))));
        Expr* f = create_add(create_mul(r, expr_copy(y)), create_div(create_const(rnd(1, 3)), expr_copy(y)));
        Rational a, b;
        rat_init(&a); rat_init(&b);
        mpq_set_si(b.val, 1, 2);
        if (trial % 4 == 3) {                                       // no rational point: + 1/(((x - h)² + g)·y) on [-1, 1/2], across h = 0
            Rational b1;                                           // h = -b/(2a), U's centre (0 or 1): U(ρ) rational, one atan
            rat_init(&b1);
            poly_coeff(&b1, U->poly, 1);
            long h = rat_is_zero(&b1) ? 0 : 1, g = rnd(1, 3);
            rat_clear(&b1);
            Expr* q = create_mul(create_poly_expr(poly_si((long[]){ h * h + g, -2 * h, 1 }, 2)), expr_copy(y));
            f = create_add(f, create_div(create_const(1), q));
            mpq_set_si(a.val, -1, 1);
        }
        Bounds ab = { { &a, 0, false }, { &b, 0, false } };
        DefiniteResult d = integrate_definite_sqrt(f, &ab);
        if (!d.exact) { char* s = expr_to_string(f); fprintf(stderr, "definite sqrt f = %s: %s\n", s, d.error ? d.error : d.note); free(s); }
        assert(!d.error && d.exact);
        exact++;
        definite_free(&d);
        rat_clear(&a); rat_clear(&b);
        free_expr(f); free_expr(y);
    }
    int tails = 0;
    for (int trial = 0; trial < TRIALS / 2; trial++) {          // ∫_0^∞ of k/((x + e)·y) + 1/(U·y) [or 1/((x² + g)·y)] + y/(x + e)³, U > 0 on [0, ∞)
        Expr* U = random_radicand(trial % 2);
        Expr* y = create_sqrt(U);
        long e = rnd(2, 4);
        Expr* xe = create_poly_expr(poly_si((long[]){ e, 1 }, 1));
        Expr* f = create_div(create_const(rnd(1, 3)), create_mul(expr_copy(xe), expr_copy(y)));
        Expr* q = trial % 5 == 4 ? create_poly_expr(poly_si((long[]){ rnd(1, 3), 0, 1 }, 2)) : expr_copy(U);   // x² + g: often a RootSum
        f = create_add(f, create_div(create_const(1), create_mul(q, expr_copy(y))));
        if (trial % 3 == 0) f = create_add(f, create_div(expr_copy(y), create_pow(xe, create_const(3))));
        else free_expr(xe);
        Rational a;
        rat_init(&a);
        Bounds ab = { { &a, 0, false }, { NULL, 1, false } };
        DefiniteResult d = integrate_definite_sqrt(f, &ab);
        if (d.error) { char* str = expr_to_string(f); fprintf(stderr, "tail sqrt f = %s: %s\n", str, d.error); free(str); }
        assert(!d.error && (d.exact || d.note) && isfinite(d.approx));
        tails += d.exact != NULL;
        definite_free(&d);
        rat_clear(&a);
        free_expr(f); free_expr(y);
    }
    assert(tails >= TRIALS / 3);                                   // most tails exact: only x² + g gives RootSums
    printf("  test_prop_definite_sqrt PASSED (%d exact values, each checked against tanh-sinh quadrature; %d of %d on [0, inf) exact)\n",
           exact, tails, TRIALS / 2);
}

static void run_timed(const char* name, void (*t)(void)) {
    const char* only = getenv("POLY_ONLY"); // run just this one test (profiling)
    if (only && strcmp(only, name) != 0) return;
    clock_t c0 = clock();
    t();
    if (getenv("POLY_TIME")) fprintf(stderr, "%8.3f s  %s\n", (double)(clock() - c0) / CLOCKS_PER_SEC, name);
}
#define RUN(t) run_timed(#t, t)

void run_property_tests(void) {
    const char* env = getenv("POLY_SEED"); // optional override to sweep other seeds
    if (env) rng_state = strtoull(env, NULL, 10);
    printf("\nRegression Tests (CLI probes):\n");
    RUN(test_reg_big_literals_exact);
    RUN(test_reg_matrix_big_entries);
    RUN(test_reg_output_not_truncated);
    RUN(test_reg_rejects_non_polynomials);
    RUN(test_reg_parser_rejects_partial);
    RUN(test_reg_params);
    RUN(test_prop_params);
    RUN(test_prop_mpoly_gcd);
    RUN(test_prop_groebner);
    RUN(test_prop_polysys);
    RUN(test_prop_series);
    RUN(test_prop_mpoly_gcd_modular);
    RUN(test_reg_param_integrals);
    RUN(test_prop_param_integrals);
    RUN(test_reg_param_exp);
    RUN(test_prop_param_exp);
    RUN(test_reg_param_log);
    RUN(test_prop_param_log);
    RUN(test_reg_param_trig);
    RUN(test_prop_param_trig);
    RUN(test_reg_param_subst);
    RUN(test_prop_param_subst);
    RUN(test_reg_param_roots);
    RUN(test_prop_param_roots);
    RUN(test_reg_param_quadratic_roots);
    RUN(test_prop_param_quadratic_roots);
    RUN(test_reg_param_inverse);
    RUN(test_prop_param_inverse);
    RUN(test_reg_param_trig_odd);
    RUN(test_prop_param_trig_odd);
    RUN(test_reg_param_half_angle);
    RUN(test_prop_param_half_angle);
    RUN(test_reg_param_normalized_roots);
    RUN(test_reg_param_half_tangent_roots);
    RUN(test_reg_param_exp_inverse_factors);
    RUN(test_reg_param_power_substitution);
    RUN(test_reg_param_scaled_parts);
    RUN(test_reg_param_trinomials);
    RUN(test_reg_param_letter_squares);
    RUN(test_reg_param_any_power_substitution);
    RUN(test_reg_param_algebraic_parts);
    RUN(test_reg_param_inverse_powers);
    RUN(test_reg_param_inverse_compositions);
    RUN(test_reg_param_fractional_powers);
    RUN(test_reg_param_symbolic_bases);
    RUN(test_reg_param_x_by_parts);
    RUN(test_reg_param_moved_x);
    RUN(test_reg_param_tan_roots);
    RUN(test_reg_param_hyperbolic_roots);
    RUN(test_reg_param_chebyshev);
    RUN(test_reg_param_odd_in_u);
    RUN(test_reg_param_mobius_roots);
    RUN(test_reg_param_root_signs);
    RUN(test_reg_param_quarter_angles);
    RUN(test_reg_param_joined_nodes);
    RUN(test_reg_param_forms_in_place);
    RUN(test_reg_param_exp_inverse);
    RUN(test_reg_param_undefined_specials);
    RUN(test_reg_answer_cost_and_check);
    RUN(test_reg_answer_simplify);
    RUN(test_reg_groebner);
    RUN(test_reg_polysys);
    RUN(test_reg_limits);
    RUN(test_reg_gruntz);
    RUN(test_prop_hidden_zero);
    RUN(test_prop_special);
    RUN(test_prop_elliptic);
    RUN(test_prop_elliptic_letters);
    RUN(test_reg_elliptic_short_forms);
    RUN(test_prop_param_normalized_roots);
    RUN(test_reg_factor_content_and_big_roots);
    RUN(test_reg_factor_beyond_rational_roots);
    RUN(test_reg_cyclotomic_counts);
    RUN(test_reg_solve_irrational_exact);
    RUN(test_reg_refine_shared_endpoint);
    RUN(test_reg_integrate_complete);
    RUN(test_reg_integrate_lrt);
    RUN(test_reg_integrate_radicals);
    RUN(test_reg_integrate_definite);
    RUN(test_reg_definite_exp);
    RUN(test_reg_definite_tower);
    RUN(test_reg_expr_lead);
    RUN(test_reg_qsurd);
    RUN(test_reg_radical_products);
    RUN(test_reg_integrate_exp);
    RUN(test_reg_integrate_log);
    RUN(test_reg_integrate_tower_fractions);
    RUN(test_reg_integrate_trig);
    RUN(test_reg_integrate_tan);
    RUN(test_reg_integrate_tower2);
    RUN(test_reg_integrate_sqrt);
    RUN(test_reg_integrate_two_roots);
    RUN(test_reg_integrate_chebyshev);
    RUN(test_reg_integrate_rational_radicand);
    RUN(test_reg_integrate_power);
    RUN(test_reg_print_signs);
    RUN(test_reg_integrate_exp_root);
    RUN(test_reg_integrate_numeric_base);
    RUN(test_reg_integrate_inverse);
    RUN(test_reg_integrate_trig_root);
    RUN(test_reg_integrate_substituted);
    RUN(test_reg_integrate_fracpow);
    RUN(test_reg_integrate_nested);
    RUN(test_reg_integrate_pullback);
    RUN(test_reg_integrate_cube_even);
    RUN(test_reg_integrate_monomial_power);
    RUN(test_reg_integrate_sqrt_parts);
    RUN(test_reg_integrate_alg_part);
    RUN(test_reg_integrate_trager);
    RUN(test_reg_integrate_ln_trig);
    RUN(test_reg_definite_sqrt);
    RUN(test_reg_integrate_abs);
    RUN(test_lrt_direct);
    printf("\nProperty Tests (seed %s):\n", env ? env : "default");
    RUN(test_prop_factor_roundtrip);
    RUN(test_prop_root_isolation);
    RUN(test_prop_integrate_derivative);
    RUN(test_prop_linear_systems);
    RUN(test_prop_print_parse_roundtrip);
    RUN(test_prop_subres_chain);
    RUN(test_prop_integrate_radicals);
    RUN(test_prop_exact_roots);
    RUN(test_prop_integrate_definite);
    RUN(test_prop_integrate_infinite);
    RUN(test_prop_definite_symmetric);
    RUN(test_reg_rootsum_real);
    RUN(test_prop_modular_gcd);
    RUN(test_prop_integrate_exp);
    RUN(test_prop_integrate_log);
    RUN(test_prop_integrate_tower_fractions);
    RUN(test_prop_integrate_trig);
    RUN(test_prop_integrate_tan);
    RUN(test_prop_k2poly);
    RUN(test_prop_integrate_tower2);
    RUN(test_prop_integrate_sqrt);
    RUN(test_prop_definite_sqrt);
    RUN(test_prop_definite_exp);
    RUN(test_prop_definite_tan);
}
