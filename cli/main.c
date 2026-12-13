#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include "parser.h"
#include "expression.h"
#include "polynomial.h"
#include "factor.h"
#include "solver.h"
#include "matrix.h"
#include "numbase.h"
#include "definite.h"
#include "risch.h"
#include "algsqrt.h"
#include "paramexpr.h"
#include "paramint.h"
#include "elliptic.h"
#include "answersimp.h"
#include "groebner.h"
#include "polysys.h"
#include "limit.h"

static bool simplify_answers = true;   // answers rewritten shorter (answersimp.c); --no-simplify turns it off

static void print_usage(const char* program_name) {
    fprintf(stderr, "Usage: %s <action> \"<expression>\"\n", program_name);
    fprintf(stderr, "Actions:\n");
    fprintf(stderr, "  simplify      - Simplify the expression\n");
    fprintf(stderr, "  factor        - Factor the expression\n");
    fprintf(stderr, "  differentiate - Differentiate the expression\n");
    fprintf(stderr, "  integrate     - Integrate the expression (add bounds a b for a definite integral; inf/-inf allowed;\n");
    fprintf(stderr, "                  with parameters, --assume \"a > 0, b < 0\" picks the sign cases; answers are written\n");
    fprintf(stderr, "                  shorter, as Rubi would; --no-simplify prints them as found)\n");
    fprintf(stderr, "  solve         - Solve polynomial equation (= 0); a list \"f1, f2, ...\" solves the system\n");
    fprintf(stderr, "  solve_system  - Solve linear system: solve_system \"[[A]]\" \"[b]\"\n");
    fprintf(stderr, "  limit         - limit \"f\" <point> [left|right]: the point a number, q*pi, inf or -inf\n");
    fprintf(stderr, "  series        - series \"f\" [<point> [<order>]]: the expansion at the point (0, order 6 by default)\n");
    fprintf(stderr, "  groebner      - Reduced Groebner basis: groebner \"f1, f2, ...\" [--order lex|grlex|grevlex]\n");
    fprintf(stderr, "                  (every letter a variable, x first, then a .. z; lex by default)\n");
    fprintf(stderr, "  det           - Determinant of a matrix\n");
    fprintf(stderr, "  inverse       - Inverse of a matrix\n");
    fprintf(stderr, "  rank          - Rank of a matrix\n");
    fprintf(stderr, "  rref          - Reduced row echelon form\n");
}

// matrix actions that take a single matrix argument
static int handle_matrix_action(const char* action, const char* input) {
    Matrix* m = matrix_parse(input);
    if (!m) {
        fprintf(stderr, "Error: could not parse matrix.\n");
        return 1;
    }

    if (strcmp(action, "det") == 0) {
        if (m->rows != m->cols) {
            fprintf(stderr, "Error: determinant requires a square matrix.\n");
            matrix_free(m);
            return 1;
        }
        Rational d;
        rat_init(&d);
        matrix_det(&d, m);
        char* s = rat_to_string(&d);
        printf("%s\n", s);
        free(s);
        rat_clear(&d);
    } else if (strcmp(action, "inverse") == 0) {
        if (m->rows != m->cols) {
            fprintf(stderr, "Error: inverse requires a square matrix.\n");
            matrix_free(m);
            return 1;
        }
        Matrix* inv = matrix_inverse(m);
        if (!inv) {
            printf("Matrix is singular (no inverse).\n");
        } else {
            char* s = matrix_to_string(inv);
            printf("%s\n", s);
            free(s);
            matrix_free(inv);
        }
    } else if (strcmp(action, "rank") == 0) {
        printf("%d\n", matrix_rank(m));
    } else if (strcmp(action, "rref") == 0) {
        Matrix* r = matrix_rref(m);
        char* s = matrix_to_string(r);
        printf("%s\n", s);
        free(s);
        matrix_free(r);
    }

    matrix_free(m);
    return 0;
}

// "exact ~ decimal", or "~ decimal (reason)" when only the number is available
// "exact ~ decimal", or "~ decimal (reason)" when only the number is available
static int print_definite(DefiniteResult* r) {
    if (r->error) { fprintf(stderr, "Error: %s.\n", r->error); return 1; }
    if (r->exact && r->note) { char* s = expr_to_string(r->exact); printf("%s (%s)\n", s, r->note); free(s); }
    else if (r->exact) {                                       // the decimal of the exact value (quadrature only checked it)
        bool ok = true;
        double v = expr_eval(r->exact, 0, &ok);
        char* s = expr_to_string(r->exact);
        printf("%s ~ %.10g\n", s, ok && isfinite(v) ? v : r->approx);
        free(s);
    }
    else printf("~ %.10g (%s)\n", r->approx, r->note);
    return 0;
}

static int handle_definite(const char* f_text, const char* a_text, const char* b_text) {
    Rational a, b;
    rat_init(&a); rat_init(&b);
    Expr* raw = parse_input(f_text);
    bool root = raw && expr_has_sqrt(raw);
    Expr* f = root ? NULL : parse_integrand(f_text);
    int rc = 1;
    Bounds ab = { { &a, 0, false }, { &b, 0, false } };
    if (!f && !root) fprintf(stderr, "Error: not a polynomial, rational function, or expression in exp, sin and cos.\n");
    else if (!parse_endpoint(&a, &ab.a, a_text) || !parse_endpoint(&b, &ab.b, b_text))
        fprintf(stderr, "Error: bounds must be rational numbers, rational multiples of pi, inf or -inf.\n");
    else {
        DefiniteResult r = root ? integrate_definite_sqrt(raw, &ab) : integrate_definite(f, &ab);
        rc = print_definite(&r);
        definite_free(&r);
    }
    free_expr(raw);
    if (f) free_expr(f);
    rat_clear(&a); rat_clear(&b);
    return rc;
}

// print e and free it
static int print_and_free(Expr* e) {
    char* s = expr_to_string(e);
    printf("%s\n", s);
    free(s);
    free_expr(e);
    return 0;
}

// an antiderivative with the default rewrites (tan(H/2) parts in sin H and cos H, ...), then written shorter unless
// --no-simplify (no parameters: the domain has no conditions)
static Expr* simplified(Expr* answer, const Expr* integrand) {
    if (!answer) return answer;
    Expr* half = expr_has_trig(answer) ? half_angle_answer(answer) : NULL;   // the default rewrites first
    if (half) { free_expr(answer); answer = half; }
    if (!simplify_answers) return answer;
    SimplifyDomain d = { NULL, 0, NULL, 0 };
    Expr* s = simplify_antiderivative(answer, &d, integrand);
    free_expr(answer);
    return s;
}

// an antiderivative in special functions (erf, Ei, Si, Ci, Fresnel) printed; false when there is none
static bool print_special(const Expr* integrand) {
    ParamAssumptions none = { { 0 } };
    ParamIntegral r;
    if (!expr_has_exp(integrand) && !expr_has_ln(integrand) && (!expr_has_trig(integrand) || expr_has_sqrt(integrand))) {
        const char* why = NULL;                         // roots: elliptic integrals (of sin and cos by t = tan(A/2))
        Expr* e = integrate_elliptic_any(integrand, &why);
        if (e) print_and_free(e);
        if (e || !expr_has_trig(integrand)) return e != NULL;
    }
    if (!expr_has_exp(integrand) && !expr_has_trig(integrand)) return false;
    bool ok = integrate_params(integrand, &none, &r);
    if (ok) { char* s = param_integral_to_string(&r); printf("%s\n", s); free(s); }
    free_param_integral(&r);
    return ok;
}

// an antiderivative, a proof that there is none (not an error), or why it was not found; the exit code
static int print_risch(RischResult r, const Expr* integrand) {
    if (r.status == RISCH_OK) return print_and_free(simplified(r.result, integrand));
    if (r.status != RISCH_NONELEMENTARY && expr_has_sqrt(integrand) && !expr_has_exp(integrand) && !expr_has_ln(integrand)) {
        const char* why = NULL;                         // refused without a proof: an elliptic integral, maybe
        Expr* e = integrate_elliptic_any(integrand, &why);
        if (e) { if (r.result) free_expr(r.result); return print_and_free(e); }
    }
    if (r.status != RISCH_NONELEMENTARY) { fprintf(stderr, "Error: could not integrate: %s.\n", r.reason); return 1; }
    char* t = expr_to_string(r.result);
    bool special = print_special(integrand);           // an answer in special functions, then the proof as a note
    printf("%sno elementary antiderivative: the part %s %s\n", special ? "note: " : "", t, r.reason + strlen("has no elementary antiderivative "));
    free(t);
    free_expr(r.result);
    return 0;
}

// actions on an expression with exp(...): simplify, differentiate, integrate (Risch)
static int handle_exp(const char* action, Expr* raw) {
    const char* why = NULL;
    Expr* out = NULL;
    int rc = 1;
    if (strcmp(action, "integrate") == 0) {
        rc = print_risch(integrate_exp(raw), raw);
    } else if (expr_has_inverse(raw) || expr_has_atan(raw)) {
        fprintf(stderr, "Error: inverse trig and hyperbolic functions are supported by integrate only, for now.\n");
    } else if (expr_has_numeric_power(raw)) {
        fprintf(stderr, "Error: powers of numbers such as 2^x are supported by integrate only, for now.\n");
    } else if (strcmp(action, "differentiate") == 0 || strcmp(action, "simplify") == 0) {
        out = action[0] == 'd' ? differentiate_exp(raw, &why) : simplify_exp(raw, &why);
        if (out) rc = print_and_free(out);
        else fprintf(stderr, "Error: %s.\n", why);
    } else {
        fprintf(stderr, "Error: '%s' works on polynomials; exp, ln, sin and cos are supported by simplify, differentiate and integrate.\n", action);
    }
    free_expr(raw);
    return rc;
}

// actions on an expression with a square root: simplify, differentiate, integrate
static int handle_sqrt(const char* action, Expr* raw) {
    const char* why = NULL;
    int rc = 1;
    if (strcmp(action, "integrate") == 0) {
        rc = print_risch(integrate_sqrt(raw), raw);
    } else if (strcmp(action, "differentiate") == 0 || strcmp(action, "simplify") == 0) {
        Expr* out = action[0] == 'd' ? differentiate_sqrt(raw, &why) : simplify_sqrt(raw, &why);
        if (out) rc = print_and_free(out);
        else fprintf(stderr, "Error: %s.\n", why);
    } else fprintf(stderr, "Error: '%s' works on polynomials; square roots are supported by simplify, differentiate and integrate.\n", action);
    free_expr(raw);
    return rc;
}

// ∫ raw dx with parameters under the assumptions (NULL: none): the cases and conditions, or why not
static int integrate_with_params(Expr* raw, const char* assumptions) {
    const char* why = NULL;
    ParamAssumptions assume;
    ParamIntegral r;
    int rc = 1;
    if (!parse_assumptions(assumptions ? assumptions : "", &assume, &why)) fprintf(stderr, "Error: %s.\n", why);
    else if (!integrate_params(raw, &assume, &r)) fprintf(stderr, "Error: could not integrate expression: %s.\n", r.reason);
    else {
        if (simplify_answers) simplify_param_integral(&r, raw, &assume);
        char* s = param_integral_to_string(&r);
        printf("%s\n", s);
        free(s);
        free_param_integral(&r);
        rc = 0;
    }
    free_expr(raw);
    return rc;
}

// integrate "<f>" --assume "a > 0, ..."
static int handle_assume(const char* input, const char* assumptions) {
    Expr* raw = parse_input(input);
    if (!raw) { fprintf(stderr, "Error: could not parse expression.\n"); return 1; }
    if (!expr_has_param(raw)) { free_expr(raw); fprintf(stderr, "Error: --assume needs parameters (letters other than x) in the expression.\n"); return 1; }
    return integrate_with_params(raw, assumptions);
}

// actions on an expression with parameters: simplify, differentiate and integrate (rational functions in x and the
// parameters)
static int handle_params(const char* action, Expr* raw) {
    const char* why = NULL;
    int rc = 1;
    bool simplify_action = strcmp(action, "simplify") == 0, differentiate_action = strcmp(action, "differentiate") == 0;
    if (strcmp(action, "integrate") == 0) return integrate_with_params(raw, NULL);
    if (simplify_action || differentiate_action) {
        Expr* out = simplify_action ? simplify_params(raw, &why) : differentiate_params(raw, &why);
        if (out) rc = print_and_free(out);
        else fprintf(stderr, "Error: %s.\n", why);
    } else fprintf(stderr, "Error: parameters (letters other than x) are supported by simplify, differentiate and integrate only, for now.\n");
    free_expr(raw);
    return rc;
}

// argv without --simplify and --no-simplify (anywhere after the action), the setting taken from the last one
static int without_simplify_flag(int argc, char* argv[]) {
    int kept = 0;
    for (int i = 0; i < argc; i++) {
        bool on = strcmp(argv[i], "--simplify") == 0, off = strcmp(argv[i], "--no-simplify") == 0;
        if (i >= 2 && (on || off)) { simplify_answers = on; continue; }
        argv[kept++] = argv[i];
    }
    return kept;
}

// whether text is a list "f1, f2" or "[...]": a comma outside parentheses
static bool is_list(const char* text) {
    int depth = 0;
    for (const char* c = text; *c; c++) {
        if (*c == '(') depth++;
        else if (*c == ')') depth--;
        else if ((*c == ',' && depth == 0) || *c == '[') return true;
    }
    return false;
}

// whether text names a letter other than x outside function names (y in "x*y"): then solve takes it as a system
static bool has_other_letters(const char* text) {
    for (const char* c = text; *c; c++) {
        if (!isalpha((unsigned char)*c)) continue;
        int n = 0;
        while (isalpha((unsigned char)c[n])) n++;
        if (n == 1 && *c != 'x' && *c != 'e' && *c != 'i') return true;
        c += n - 1;
    }
    return false;
}

// solve "f1, f2, ...": the solutions, one point per line, or why not
static int handle_polysys(const char* text) {
    const char* why = NULL;
    char* out = solve_polynomial_system(text, &why);
    if (!out) { fprintf(stderr, "Error: %s.\n", why); return 1; }
    printf("%s\n", out);
    free(out);
    return 0;
}

// a point from the command line (a rational, q*pi, inf or -inf); false when it does not read
static bool limit_point(const char* text, LimitPoint* p) {
    Endpoint end;
    rat_init(&p->a);
    end.x = &p->a;
    if (!parse_endpoint(&p->a, &end, text)) return false;
    p->pi = end.pi;
    p->inf = end.inf;
    return true;
}

// limit "f" <point> [left|right]
static int handle_limit(int argc, char* argv[]) {
    LimitPoint p;
    int side = 0;
    if (argc == 5) side = strcmp(argv[4], "left") == 0 ? -1 : strcmp(argv[4], "right") == 0 ? 1 : 2;
    if ((argc != 4 && argc != 5) || side == 2 || !limit_point(argv[3], &p)) {
        fprintf(stderr, "Usage: %s limit \"f\" <point> [left|right] (the point a number, q*pi, inf or -inf)\n", argv[0]);
        return 1;
    }
    Expr* f = parse_input(argv[2]);
    if (!f) { rat_clear(&p.a); return 1; }
    const char* why = NULL;
    char* out = limit_text(f, &p, side, &why);
    free_expr(f);
    rat_clear(&p.a);
    if (!out) { fprintf(stderr, "Error: could not find the limit: %s.\n", why); return 1; }
    printf("%s\n", out);
    free(out);
    return 0;
}

// series "f" [<point> [<order>]]
static int handle_series(int argc, char* argv[]) {
    LimitPoint p;
    int order = argc == 5 ? atoi(argv[4]) : 6;
    if (argc < 3 || argc > 5 || order < 1 || order > 60 || !limit_point(argc >= 4 ? argv[3] : "0", &p)) {
        fprintf(stderr, "Usage: %s series \"f\" [<point> [<order>]] (order 1 .. 60)\n", argv[0]);
        return 1;
    }
    Expr* f = parse_input(argv[2]);
    if (!f) { rat_clear(&p.a); return 1; }
    const char* why = NULL;
    char* out = series_text(f, &p, order, &why);
    free_expr(f);
    rat_clear(&p.a);
    if (!out) { fprintf(stderr, "Error: could not expand: %s.\n", why); return 1; }
    printf("%s\n", out);
    free(out);
    return 0;
}

// the order named on the command line; false for an unknown name
static bool order_named(const char* name, MonoOrder* order) {
    if (strcmp(name, "lex") == 0) *order = ORDER_LEX;
    else if (strcmp(name, "grlex") == 0) *order = ORDER_GRLEX;
    else if (strcmp(name, "grevlex") == 0) *order = ORDER_GREVLEX;
    else return false;
    return true;
}

// groebner "f1, f2, ..." [--order o]: the reduced basis, or why not
static int handle_groebner(int argc, char* argv[]) {
    MonoOrder order = ORDER_LEX;
    bool usage = argc != 3 && !(argc == 5 && strcmp(argv[3], "--order") == 0);
    if (usage || (argc == 5 && !order_named(argv[4], &order))) {
        fprintf(stderr, "Usage: %s groebner \"f1, f2, ...\" [--order lex|grlex|grevlex]\n", argv[0]);
        return 1;
    }
    GRing r;
    GPoly* polys = NULL;
    int n = 0;
    const char* why = NULL;
    if (!gb_parse(argv[2], order, &r, &polys, &n, &why)) { fprintf(stderr, "Error: %s.\n", why); return 1; }
    GBasis g;
    int rc = 0;
    if (groebner_basis(&r, polys, n, &g)) {
        char* s = gb_basis_to_string(&r, &g);
        printf("%s\n", s);
        free(s);
        free_basis(&g);
    } else { fprintf(stderr, "Error: could not compute the basis: %s.\n", g.reason); rc = 1; }
    for (int k = 0; k < n; k++) gp_free(&polys[k]);
    free(polys);
    return rc;
}

int main(int argc, char* argv[]) {
    argc = without_simplify_flag(argc, argv);
    if (argc < 2) {
        print_usage(argv[0]);
        return 1;
    }

    const char* action = argv[1];

    // limit "f" <point> [left|right]; series "f" [<point> [<order>]]
    if (strcmp(action, "limit") == 0) return handle_limit(argc, argv);
    if (strcmp(action, "series") == 0) return handle_series(argc, argv);

    // groebner "f1, f2, ..." [--order lex|grlex|grevlex]
    if (strcmp(action, "groebner") == 0) return handle_groebner(argc, argv);

    // solve "f1, f2, ...": a polynomial system (a comma at the top level), its solutions over C
    if (strcmp(action, "solve") == 0 && argc == 3 && (is_list(argv[2]) || has_other_letters(argv[2]))) return handle_polysys(argv[2]);

    // solve_system needs 4 args: program action matrix vector
    if (strcmp(action, "solve_system") == 0) {
        if (argc != 4) {
            fprintf(stderr, "Usage: %s solve_system \"[[a,b],[c,d]]\" \"[e,f]\"\n", argv[0]);
            return 1;
        }
        Matrix* A = matrix_parse(argv[2]);
        Vector* b = vector_parse(argv[3]);
        if (!A || !b) {
            fprintf(stderr, "Error: could not parse matrix/vector.\n");
            matrix_free(A);
            vector_free(b);
            return 1;
        }
        if (A->rows != b->n) {
            fprintf(stderr, "Error: matrix rows (%d) != vector length (%d).\n", A->rows, b->n);
            matrix_free(A);
            vector_free(b);
            return 1;
        }
        LinSysResult* res = linsys_solve(A, b);
        char* s = linsys_result_to_string(res);
        printf("%s\n", s);
        free(s);
        linsys_result_free(res);
        matrix_free(A);
        vector_free(b);
        return 0;
    }

    // matrix actions that take a single matrix arg
    if (strcmp(action, "det") == 0 || strcmp(action, "inverse") == 0 ||
        strcmp(action, "rank") == 0 || strcmp(action, "rref") == 0) {
        if (argc != 3) {
            fprintf(stderr, "Usage: %s %s \"[[a,b],[c,d]]\"\n", argv[0], action);
            return 1;
        }
        return handle_matrix_action(action, argv[2]);
    }

    // assumptions about the parameters: integrate "<f>" --assume "a > 0"
    if (strcmp(action, "integrate") == 0 && argc == 5 && strcmp(argv[3], "--assume") == 0) return handle_assume(argv[2], argv[4]);

    // definite integral: integrate "<f>" a b
    if (strcmp(action, "integrate") == 0 && argc == 5) return handle_definite(argv[2], argv[3], argv[4]);

    // polynomial actions require exactly 3 args
    if (argc != 3) {
        print_usage(argv[0]);
        return 1;
    }

    const char* input = argv[2];
    Expr* raw = parse_input(input);
    if (raw && expr_has_param(raw)) return handle_params(action, raw);
    if (raw && expr_has_sqrt(raw)) return handle_sqrt(action, raw);
    if (raw && (expr_has_exp(raw) || expr_has_ln(raw) || expr_has_trig(raw) || expr_has_numeric_power(raw) ||
                expr_has_inverse(raw) || expr_has_atan(raw))) return handle_exp(action, raw);
    Expr* expr = raw ? simplify(raw) : NULL;
    if (raw && expr && strcmp(action, "integrate") == 0 && simplify_answers) {   // the integrand as written: its factors
        Expr* integral = simplified(integrate(expr, "x"), raw);
        free_expr(raw);
        free_expr(expr);
        if (!integral) { fprintf(stderr, "Error: could not integrate expression: %s.\n", integrate_error()); return 1; }
        return print_and_free(integral);
    }
    free_expr(raw);
    if (expr == NULL) {
        fprintf(stderr, "Error: not a polynomial or rational function "
                        "(check syntax; exponents must be integers; division by zero is undefined).\n");
        return 1;
    }

    if (strcmp(action, "simplify") == 0) {
        char* s = expr_to_string(expr);
        printf("%s\n", s);
        free(s);

    } else if (strcmp(action, "factor") == 0) {
        if (expr->type != EXPR_POLY) {
            fprintf(stderr, "Error: can only factor polynomial expressions.\n");
            free_expr(expr);
            return 1;
        }
        Factorization* f = factorize(expr->poly);
        char* s = factorization_to_string(f);
        printf("%s\n", s);
        free(s);
        free_factorization(f);

    } else if (strcmp(action, "differentiate") == 0) {
        Expr* deriv = differentiate(expr, "x");
        if (!deriv) {
            fprintf(stderr, "Error: could not differentiate expression.\n");
            free_expr(expr);
            return 1;
        }
        char* s = expr_to_string(deriv);
        printf("%s\n", s);
        free(s);
        free_expr(deriv);

    } else if (strcmp(action, "integrate") == 0) {
        Expr* integral = integrate(expr, "x");
        if (!integral) {
            fprintf(stderr, "Error: could not integrate expression: %s.\n", integrate_error());
            free_expr(expr);
            return 1;
        }
        char* s = expr_to_string(integral);
        printf("%s\n", s);
        free(s);
        free_expr(integral);

    } else if (strcmp(action, "solve") == 0) {
        if (expr->type != EXPR_POLY) {
            fprintf(stderr, "Error: can only solve polynomial equations.\n");
            free_expr(expr);
            return 1;
        }
        Solutions* sol = solve_polynomial(expr->poly);
        char* s = solutions_to_string(sol);
        printf("%s\n", s);
        free(s);
        free_solutions(sol);

    } else {
        fprintf(stderr, "Error: unknown action '%s'.\n", action);
        free_expr(expr);
        return 1;
    }

    free_expr(expr);
    return 0;
}
