// Solving a polynomial system with finitely many solutions over C, exactly:
//   1. the grevlex basis: [1] means no solution; a variable without a pure power leading means infinitely many
//   2. a separating element t (a variable, else x_1 + k·x_2 + k²·x_3 + ...) whose minimal polynomial q in the
//      quotient has degree D and is squarefree: then Q[x]/I ≅ Q[t]/(q) is reduced, I is radical and each
//      x_i = h_i(t) by one linear solve in 1, t, .., t^(D−1). Minimal polynomials come from Krylov sequences of the
//      multiplication matrices M_v (NF(x_v·b_j) over the standard monomials), built once
//   3. when no candidate works, the radical: each variable's minimal polynomial made squarefree (Seidenberg),
//      multiplicities dropped, and step 2 again (D is then the number of distinct solutions)
//   4. q factored over Q: a linear factor gives a rational point, a quadratic two points in Q(√m) (or conjugate
//      complex ones), a factor of degree >= 3 its h_i mod p, decimals of its real roots and a count of the others
// Each component is certified exactly: every input f(h(t)) ≡ 0 and t's definition ℓ(h(t)) ≡ t modulo the factor,
// and the factors' degrees sum to D.
#include "polysys.h"
#include "gquot.h"
#include "factor.h"
#include "roots.h"
#include "strbuf.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_SOLUTIONS = 256, MAX_MULTIPLIER = 12, DIGITS = 10 };

// --- univariate pieces ---

// Σ c_i·t^i from n rationals
static Polynomial* from_coefficients(const mpq_t* c, int n) {
    Polynomial* p = create_polynomial();
    for (int i = n - 1; i >= 0; i--) {
        if (mpq_sgn(c[i]) == 0) continue;
        Rational r;
        rat_init(&r);
        mpq_set(r.val, c[i]);
        add_term(p, &r, i);
        rat_clear(&r);
    }
    return p;
}

// the minimal polynomial of the element whose multiplication matrix is m: the first u^k·1 that depends on the earlier
// ones (u^k·1 = m^k·e_1); the elimination keeps the rows of u^0 .. u^(deg − 1)
static Polynomial* minimal_polynomial(const Quotient* q, const mpq_t* m, Elimination* e) {
    elimination_init(e, q->dim);
    mpq_t* v = malloc((size_t)q->dim * sizeof(mpq_t));
    for (int i = 0; i < q->dim; i++) mpq_init(v[i]);
    mpq_set_ui(v[quotient_one(q)], 1, 1);
    Polynomial* poly = NULL;
    for (int k = 0; k <= q->dim && !poly; k++) {
        mpq_t* next = matrix_times(m, v, q->dim), *relation = NULL;
        if (elimination_add(e, v, k, &relation)) { poly = from_coefficients(relation, k + 1); free_vector(relation, q->dim + 1); free_vector(next, q->dim); }
        else v = next;                                  // v was taken by the elimination as a row
    }
    return poly;
}

// p(x_v) as a GPoly
static GPoly in_variable(const GRing* r, const Polynomial* p, int v) {
    GPoly f = gp_zero();
    for (const Term* t = p->head; t; t = t->next) {
        int e[GB_MAX_VARS] = { 0 };
        e[v] = t->exponent;
        gp_append(&f, t->coeff.val, e, r->nvars);
    }
    gp_sort(r, &f);
    return f;
}

// --- the system ---

typedef struct {
    GRing r;
    GPoly* inputs;
    int n_inputs;
    GBasis g;
    Quotient q;
    mpq_t** m;                  // the multiplication matrices M_v
    GPoly t;                    // the separating element ℓ(x)
    Polynomial* eliminant;      // q(t), squarefree, degree D
    Polynomial** h;             // x_v = h_v(t), one per variable
    const char* why;
} System;

// the basis and its quotient; false with why (no solution is not a failure: q.dim = 0)
static bool basis_and_quotient(System* s, const GPoly* polys, int n) {
    if (!groebner_basis(&s->r, polys, n, &s->g)) { s->why = s->g.reason; return false; }
    bool unit = s->g.n == 1 && s->g.polys[0].n == 1 && s->g.polys[0].t[0].deg == 0;
    if (unit) { s->q = (Quotient){ &s->r, &s->g, 0, NULL }; return true; }
    if (quotient_make(&s->q, &s->r, &s->g, MAX_SOLUTIONS)) {
        s->m = malloc((size_t)s->r.nvars * sizeof(mpq_t*));
        for (int v = 0; v < s->r.nvars; v++) s->m[v] = quotient_matrix(&s->q, v);
        return true;
    }
    s->why = s->q.dim < 0 ? "more than 256 solutions" : "infinitely many solutions (the system is not zero-dimensional)";
    return false;
}

static void free_matrices(System* s) {
    if (!s->m) return;
    for (int v = 0; v < s->r.nvars; v++) free_matrix(s->m[v], s->q.dim);
    free(s->m);
    s->m = NULL;
}

// the radical: each variable's squarefree minimal polynomial added when it had repeated factors (Seidenberg's lemma)
static bool made_radical(System* s) {
    GPoly* more = malloc((size_t)(s->n_inputs + s->r.nvars) * sizeof(GPoly));
    int n = 0;
    for (int k = 0; k < s->n_inputs; k++) more[n++] = gp_copy(&s->inputs[k]);
    bool added = false;
    for (int v = 0; v < s->r.nvars; v++) {
        Elimination e;
        Polynomial* m = minimal_polynomial(&s->q, s->m[v], &e);
        elimination_free(&e);
        Polynomial* free_part = poly_square_free_part(m);
        if (polynomial_degree(free_part) < polynomial_degree(m)) { more[n++] = in_variable(&s->r, free_part, v); added = true; }
        free_polynomial(m); free_polynomial(free_part);
    }
    bool ok = true;
    if (added) {                                        // the basis, quotient and matrices again, of the radical
        free_matrices(s);
        free_basis(&s->g);
        quotient_free(&s->q);
        ok = basis_and_quotient(s, more, n);
    }
    for (int k = 0; k < n; k++) gp_free(&more[k]);
    free(more);
    return ok;
}

// the coefficients of candidate ℓ number k: x_v for k < nvars (the last variable first), then Σ m^i·x_i, m = 2, 3, ..
static void candidate(const GRing* r, int k, long* c) {
    for (int v = 0; v < r->nvars; v++) c[v] = 0;
    if (k < r->nvars) { c[r->nvars - 1 - k] = 1; return; }
    long m = k - r->nvars + 2, p = 1;
    for (int v = 0; v < r->nvars; v++, p *= m) c[v] = p;
}

// Σ c_v·x_v as a GPoly, and its multiplication matrix Σ c_v·M_v
static GPoly linear_form(const GRing* r, const long* c) {
    GPoly f = gp_zero();
    mpq_t cq;
    mpq_init(cq);
    for (int v = 0; v < r->nvars; v++) {
        if (!c[v]) continue;
        int e[GB_MAX_VARS] = { 0 };
        e[v] = 1;
        mpq_set_si(cq, c[v], 1);
        gp_append(&f, cq, e, r->nvars);
    }
    mpq_clear(cq);
    gp_sort(r, &f);
    return f;
}

static mpq_t* combined_matrix(const System* s, const long* c) {
    int d = s->q.dim;
    mpq_t* m = malloc((size_t)d * d * sizeof(mpq_t)), t;
    mpq_init(t);
    for (int i = 0; i < d * d; i++) {
        mpq_init(m[i]);
        for (int v = 0; v < s->r.nvars; v++) {
            if (!c[v] || !mpq_sgn(s->m[v][i])) continue;
            mpq_set_si(t, c[v], 1);
            mpq_mul(t, t, s->m[v][i]);
            mpq_add(m[i], m[i], t);
        }
    }
    mpq_clear(t);
    return m;
}

// h_v(t) for every variable: x_v·1 = M_v·e_1 expressed in the powers of t
static void coordinates(System* s, const Elimination* e) {
    s->h = malloc((size_t)s->r.nvars * sizeof(Polynomial*));
    int d = s->q.dim;
    mpq_t* one = malloc((size_t)d * sizeof(mpq_t));
    for (int i = 0; i < d; i++) mpq_init(one[i]);
    mpq_set_ui(one[quotient_one(&s->q)], 1, 1);
    for (int v = 0; v < s->r.nvars; v++) {
        mpq_t* vec = matrix_times(s->m[v], one, d), *c = elimination_express(e, vec);
        s->h[v] = from_coefficients(c, d);              // c is there: the powers span the quotient
        free_vector(c, d + 1); free_vector(vec, d);
    }
    free_vector(one, d);
}

// a separating element: the first candidate whose minimal polynomial is squarefree of degree D (then the ideal is
// radical too); false when none is
static bool separated_now(System* s) {
    long c[GB_MAX_VARS];
    for (int k = 0; k < s->r.nvars + MAX_MULTIPLIER; k++) {
        candidate(&s->r, k, c);
        bool single = k < s->r.nvars;
        mpq_t* m = single ? s->m[s->r.nvars - 1 - k] : combined_matrix(s, c);
        Elimination e;
        Polynomial* q = minimal_polynomial(&s->q, m, &e);
        if (!single) free_matrix(m, s->q.dim);
        Polynomial* free_part = poly_square_free_part(q);
        bool found = polynomial_degree(q) == s->q.dim && polynomial_degree(free_part) == s->q.dim;
        free_polynomial(free_part);
        if (found) {
            s->t = linear_form(&s->r, c); s->eliminant = q;
            coordinates(s, &e);
            elimination_free(&e);
            return true;
        }
        free_polynomial(q); elimination_free(&e);
    }
    return false;
}

// a separating element, after the radical when the candidates fail at first
static bool separated(System* s) {
    if (separated_now(s)) return true;
    if (made_radical(s) && s->q.dim > 0 && separated_now(s)) return true;
    if (!s->why) s->why = "no separating linear form found among the ones tried";
    return false;
}

// --- the certificate ---

// a mod p after multiplying by b (both reduced): the product never grows past degree 2·deg p
static Polynomial* times_mod(const Polynomial* a, const Polynomial* b, const Polynomial* p) {
    Polynomial* prod = poly_multiply(a, b), *r = poly_mod(prod, p);
    free_polynomial(prod);
    return r;
}

// a GPoly with each x_v replaced by h_v(t), modulo p (the h_v reduced mod p already); powers by repeated products
static Polynomial* substituted(const GPoly* f, Polynomial** h, int nvars, const Polynomial* p) {
    Polynomial* sum = create_polynomial();
    for (int k = 0; k < f->n; k++) {
        Rational c;
        rat_init(&c);
        mpq_set(c.val, f->t[k].c);
        Polynomial* term = poly_constant(&c);
        rat_clear(&c);
        for (int v = 0; v < nvars; v++)
            for (int j = 0; j < f->t[k].e[v]; j++) { Polynomial* next = times_mod(term, h[v], p); free_polynomial(term); term = next; }
        Polynomial* next = poly_add(sum, term);
        free_polynomial(sum); free_polynomial(term);
        sum = next;
    }
    Polynomial* r = poly_mod(sum, p);
    free_polynomial(sum);
    return r;
}

// every input vanishes at x = h(t) and ℓ(h(t)) = t, modulo p
static bool certified(const System* s, const Polynomial* p) {
    Polynomial** hm = malloc((size_t)s->r.nvars * sizeof(Polynomial*));
    for (int v = 0; v < s->r.nvars; v++) hm[v] = poly_mod(s->h[v], p);
    bool ok = true;
    for (int k = 0; k < s->n_inputs && ok; k++) {
        Polynomial* v = substituted(&s->inputs[k], hm, s->r.nvars, p);
        ok = poly_is_zero(v);
        free_polynomial(v);
    }
    if (ok) {
        Polynomial* l = substituted(&s->t, hm, s->r.nvars, p), *t = create_polynomial(), *d, *r;
        Rational one = rat_from_si(1, 1);
        add_term(t, &one, 1);
        rat_clear(&one);
        d = poly_subtract(l, t);
        r = poly_mod(d, p);
        ok = poly_is_zero(r);
        free_polynomial(l); free_polynomial(t); free_polynomial(d); free_polynomial(r);
    }
    for (int v = 0; v < s->r.nvars; v++) free_polynomial(hm[v]);
    free(hm);
    return ok;
}

// --- output ---

// "r*sqrt(m)" (trivial parts elided)
static void append_radical(StrBuf* sb, const Rational* r, const mpz_t m) {
    bool unit_r = rat_is_one(r), unit_m = mpz_cmp_ui(m, 1) == 0;
    if (!unit_r || unit_m) sb_append_owned(sb, rat_to_string(r));
    if (!unit_r && !unit_m) sb_append(sb, "*");
    if (!unit_m) { sb_append(sb, "sqrt("); sb_append_owned(sb, mpz_get_str(NULL, 10, m)); sb_append(sb, ")"); }
}

// "A + B*sqrt(m)" (or "...*i" for complex), signs folded; B = 0 gives A alone
static void append_surd(StrBuf* sb, const Rational* a, const Rational* b, const mpz_t m, bool complex) {
    bool has_a = !rat_is_zero(a), has_b = !rat_is_zero(b);
    if (has_a || !has_b) sb_append_owned(sb, rat_to_string(a));
    if (!has_b) return;
    Rational ab;
    rat_init(&ab);
    rat_abs(&ab, b);
    bool negative = rat_is_negative(b);
    if (has_a) sb_append(sb, negative ? " - " : " + ");
    else if (negative) sb_append(sb, "-");
    bool unit = rat_is_one(&ab) && mpz_cmp_ui(m, 1) == 0;
    if (!unit || !complex) append_radical(sb, &ab, m);
    if (complex) sb_append(sb, unit ? "i" : "*i");
    rat_clear(&ab);
}

// the coordinate values of a linear factor's point: "x = 1/2, y = -3"
static void append_rational_point(StrBuf* sb, const System* s, const Polynomial* p) {
    Rational c0, c1, t0, v;
    rat_init(&c0); rat_init(&c1); rat_init(&t0); rat_init(&v);
    poly_coeff(&c0, p, 0); poly_coeff(&c1, p, 1);
    rat_div(&t0, &c0, &c1);
    rat_neg(&t0, &t0);
    for (int i = 0; i < s->r.nvars; i++) {
        poly_eval_rat(&v, s->h[i], &t0);
        sb_appendf(sb, "%s%c = ", i ? ", " : "", s->r.letters[i]);
        sb_append_owned(sb, rat_to_string(&v));
    }
    sb_append(sb, "\n");
    rat_clear(&c0); rat_clear(&c1); rat_clear(&t0); rat_clear(&v);
}

// the two points of a quadratic factor: t = P ± R·√M, x_v = a + b·t = (a + b·P) ± b·R·√M
static void append_quadratic_points(StrBuf* sb, const System* s, const Polynomial* p) {
    QuadRoots qr = poly_quad_roots(p);
    for (int sign = -1; sign <= 1; sign += 2) {
        for (int i = 0; i < s->r.nvars; i++) {
            Polynomial* hm = poly_mod(s->h[i], p);
            Rational a, b, A, B;
            rat_init(&a); rat_init(&b); rat_init(&A); rat_init(&B);
            poly_coeff(&a, hm, 0); poly_coeff(&b, hm, 1);
            rat_mul(&A, &b, &qr.p); rat_add(&A, &A, &a);
            rat_mul(&B, &b, &qr.r);
            if (sign < 0) rat_neg(&B, &B);
            sb_appendf(sb, "%s%c = ", i ? ", " : "", s->r.letters[i]);
            append_surd(sb, &A, &B, qr.m, qr.is_complex);
            rat_clear(&a); rat_clear(&b); rat_clear(&A); rat_clear(&B);
            free_polynomial(hm);
        }
        sb_append(sb, "\n");
    }
    quad_roots_clear(&qr);
}

// the letter naming t: the separating variable's, else the first letter the system does not use
static char t_letter(const System* s, int* var) {
    *var = -1;
    if (s->t.n == 1) for (int v = 0; v < s->r.nvars; v++) if (s->t.t[0].e[v]) *var = v;
    if (*var >= 0) return s->r.letters[*var];
    for (const char* c = "tuvwsrqponmlkjhgfdcba"; *c; c++) {
        bool used = false;
        for (int v = 0; v < s->r.nvars; v++) used = used || s->r.letters[v] == *c;
        if (!used) return *c;
    }
    return 't';
}

enum { REFINEMENTS = 12 };

// whether every h(lo) and h(hi) agree to 10^-14 relative: the decimals are then right whichever point of the
// interval the root is (the h_i of a degree-27 factor can carry thousand-digit coefficients)
static bool settled(Polynomial** h, int n, const RootInterval* r) {
    Rational a, b, d, size, tol;
    rat_init(&a); rat_init(&b); rat_init(&d); rat_init(&size); rat_init(&tol);
    bool ok = true;
    for (int i = 0; i < n && ok; i++) {
        poly_eval_rat(&a, h[i], &r->lo);
        poly_eval_rat(&b, h[i], &r->hi);
        rat_sub(&d, &a, &b); rat_abs(&d, &d);
        rat_abs(&size, &a);
        Rational one = rat_from_si(1, 1);
        rat_add(&size, &size, &one);
        rat_clear(&one);
        mpq_set_str(tol.val, "1/100000000000000", 10);
        rat_mul(&tol, &tol, &size);
        ok = rat_cmp(&d, &tol) <= 0;
    }
    rat_clear(&a); rat_clear(&b); rat_clear(&d); rat_clear(&size); rat_clear(&tol);
    return ok;
}

// one real root's coordinates to 10 digits: the interval refined until every coordinate has settled
static void append_decimals(StrBuf* sb, const System* s, Polynomial** h, const Polynomial* p, RootInterval* r) {
    Rational width = rat_from_si(1, 1), v, mid;
    rat_init(&v); rat_init(&mid);
    mpz_t ten;
    mpz_init_set_ui(ten, 10);
    for (int k = 0; k < REFINEMENTS; k++) {             // 10^-20, 10^-40, ...: each 20 digits narrower
        mpz_pow_ui(mpq_denref(width.val), ten, (unsigned long)(20 * (k + 1)));
        mpq_canonicalize(width.val);
        refine_root(r, p, &width);
        if (settled(h, s->r.nvars, r)) break;
    }
    rat_add(&mid, &r->lo, &r->hi);
    mpq_div_2exp(mid.val, mid.val, 1);
    for (int i = 0; i < s->r.nvars; i++) {
        poly_eval_rat(&v, h[i], &mid);
        sb_appendf(sb, "%s%c ~ ", i ? ", " : "", s->r.letters[i]);
        sb_append_owned(sb, rat_to_decimal(&v, DIGITS));
    }
    mpz_clear(ten);
    rat_clear(&width); rat_clear(&v); rat_clear(&mid);
}

// a factor of degree >= 3: "x = h_x(t), ..., where p(t) = 0", then each real root's decimals, then the others' count
static void append_general(StrBuf* sb, const System* s, const Polynomial* p) {
    int var;
    char name[2] = { t_letter(s, &var), 0 };
    Polynomial** hm = malloc((size_t)s->r.nvars * sizeof(Polynomial*));
    bool first = true;
    for (int i = 0; i < s->r.nvars; i++) {
        hm[i] = poly_mod(s->h[i], p);
        if (i == var) continue;
        sb_appendf(sb, "%s%c = ", first ? "" : ", ", s->r.letters[i]);
        sb_append_owned(sb, poly_to_string_var(hm[i], name));
        first = false;
    }
    sb_appendf(sb, "%swhere ", first ? "" : ", ");
    sb_append_owned(sb, poly_to_string_var(p, name));
    sb_append(sb, " = 0");
    if (var < 0) { sb_appendf(sb, " (%s = ", name); sb_append_owned(sb, gb_poly_to_string(&s->r, &s->t)); sb_append(sb, ")"); }
    sb_append(sb, "\n");
    RootIntervalList roots = isolate_real_roots(p);
    for (int k = 0; k < roots.count; k++) {
        sb_append(sb, "  ");
        append_decimals(sb, s, hm, p, &roots.items[k]);
        sb_append(sb, "\n");
    }
    int others = polynomial_degree(p) - roots.count;
    if (others) sb_appendf(sb, "  (%d non-real solution%s)\n", others, others == 1 ? "" : "s");
    root_interval_list_free(&roots);
    for (int i = 0; i < s->r.nvars; i++) free_polynomial(hm[i]);
    free(hm);
}

// every component, certified; NULL with why when a check fails
static char* components(System* s) {
    Factorization* f = factorize(s->eliminant);
    StrBuf sb = sb_new();
    int total = 0;
    bool ok = true;
    for (int k = 0; k < f->count && ok; k++) {
        const Polynomial* p = f->factors[k];
        int d = polynomial_degree(p);
        total += d;
        ok = certified(s, p);
        if (!ok) break;
        if (d == 1) append_rational_point(&sb, s, p);
        else if (d == 2) append_quadratic_points(&sb, s, p);
        else append_general(&sb, s, p);
    }
    free_factorization(f);
    char* out = sb_finish(&sb);
    if (ok && total == s->q.dim) {
        size_t len = strlen(out);
        if (len && out[len - 1] == '\n') out[len - 1] = '\0';
        return out;
    }
    free(out);
    s->why = "a solution failed its exact check";
    return NULL;
}

static void free_system(System* s) {
    free_matrices(s);
    for (int k = 0; k < s->n_inputs; k++) gp_free(&s->inputs[k]);
    free(s->inputs);
    free_basis(&s->g);
    quotient_free(&s->q);
    if (s->h) { for (int v = 0; v < s->r.nvars; v++) free_polynomial(s->h[v]); free(s->h); }
    if (s->eliminant) { free_polynomial(s->eliminant); gp_free(&s->t); }
}

char* solve_polynomial_system(const char* text, const char** why) {
    System s = { 0 };
    if (!gb_parse(text, ORDER_GREVLEX, &s.r, &s.inputs, &s.n_inputs, why)) return NULL;
    char* out = NULL;
    bool ok = basis_and_quotient(&s, s.inputs, s.n_inputs);
    if (ok && s.q.dim == 0) { out = malloc(13); strcpy(out, "no solutions"); }
    else if (ok && separated(&s)) out = components(&s);
    if (!out) *why = s.why ? s.why : "the system could not be solved";
    free_system(&s);
    return out;
}
