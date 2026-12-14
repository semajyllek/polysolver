// ∫ f dx for f = A/(c·D) in K(x), K = Q(a, b, ...): A, D in Q[a, b, ...][x], D primitive in x, c the content.
//
// With D⁻ = gcd(D, D'), D* = D/D⁻ (square-free) split into coprime parts P_j along the factors the input wrote
// (param_hints), Horowitz–Ostrogradsky's ansatz
//     A/D = Q' + (B/D⁻)' + Σ s_j/P_j,      Q a polynomial, deg B < deg D⁻, deg s_j < deg P_j
// is linear in the unknown coefficients: times D it reads A = Q'·D + B'·D* − B·H + Σ s_j·(D/P_j), H = D*·D⁻'/D⁻,
// one square system over Q[a, b, ...], solved fraction-free (Bareiss, Gauss–Jordan form: every division exact).
// The rational part Q + B/D⁻ and the s_j are checked exactly against f; then each s_j/P_j is integrated in closed
// form: c·ln|P| for deg P = 1, ln|P| plus atan or ln of a ratio for deg P = 2 (by the sign of the discriminant: two
// cases unless it is a square or its sign is known), and κ·ln|P| when s_j = κ·P_j'; anything else is refused.
#include "paramint.h"
#include "answersimp.h"
#include "paramexpr.h"
#include "pfrac.h"
#include "risch.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_UNKNOWNS = 60 };                              // the largest linear system attempted

// --- the denominator's parts ---

typedef struct {
    MPoly* parts;
    int n;
} Basis;

static void basis_push(Basis* b, MPoly p) {
    b->parts = realloc(b->parts, (size_t)(b->n + 1) * sizeof(MPoly));
    b->parts[b->n++] = p;
}

static void basis_free(Basis* b) {
    for (int i = 0; i < b->n; i++) mv_free(&b->parts[i]);
    free(b->parts);
}

// the parts of b split along h: each part p with g = gcd(p, h) of degree strictly between 0 and deg p becomes g, p/g
// (coprime, since p is square-free)
static void split_along(Basis* b, const MPoly* h) {
    for (int i = 0; i < b->n; i++) {
        MPoly g = mv_gcd(&b->parts[i], h), rest = mv_zero();
        int dg = mv_degree(&g, 'x');
        if (dg > 0 && dg < mv_degree(&b->parts[i], 'x') && mv_divexact(&b->parts[i], &g, &rest)) {
            mv_free(&b->parts[i]);
            b->parts[i] = g;
            basis_push(b, rest);                       // looked at again later in this loop
        } else { mv_free(&g); mv_free(&rest); }
    }
}

// D* split along the hints, pairwise coprime parts of positive degree
static Basis split_square_free(const MPoly* square_free, const Expr* e) {
    Basis b = { NULL, 0 };
    if (mv_degree(square_free, 'x') > 0) basis_push(&b, mv_copy(square_free));
    MPoly* hints = NULL;
    int n = param_hints(e, &hints);
    for (int i = 0; i < n; i++) { split_along(&b, &hints[i]); mv_free(&hints[i]); }
    free(hints);
    return b;
}

// --- the linear system ---

typedef struct {
    MPoly* columns;                 // the polynomial in x that each unknown multiplies
    int n;
} Columns;

static void column_push(Columns* c, MPoly p) {
    c->columns = realloc(c->columns, (size_t)(c->n + 1) * sizeof(MPoly));
    c->columns[c->n++] = p;
}

static MPoly x_power(int k) {
    MPoly one = mv_const_si(1), p = mv_times_power(&one, 'x', k);
    mv_free(&one);
    return p;
}

// a/b, b a factor of a
static MPoly quotient(const MPoly* a, const MPoly* b) {
    MPoly q = mv_zero();
    mv_divexact(a, b, &q);
    return q;
}

// the denominator's pieces: D, D⁻, D*, H = D*·D⁻'/D⁻ and the parts of D*
typedef struct {
    MPoly den, repeated, square_free, h;
    Basis basis;
    int poly_degree;                // deg Q (0: no polynomial part)
} Shape;

static Shape shape_of(const MPoly* num, const MPoly* den, const Expr* e) {
    Shape s;
    s.den = mv_copy(den);
    MPoly d1 = mv_derivative(den, 'x');
    s.repeated = mv_gcd(den, &d1);
    s.square_free = quotient(den, &s.repeated);
    MPoly r1 = mv_derivative(&s.repeated, 'x'), t = mv_mul(&s.square_free, &r1);
    s.h = quotient(&t, &s.repeated);
    mv_free(&d1); mv_free(&r1); mv_free(&t);
    s.basis = split_square_free(&s.square_free, e);
    int excess = mv_degree(num, 'x') - mv_degree(den, 'x') + 1;
    s.poly_degree = excess > 0 ? excess : 0;
    return s;
}

static void shape_free(Shape* s) {
    mv_free(&s->den); mv_free(&s->repeated); mv_free(&s->square_free); mv_free(&s->h);
    basis_free(&s->basis);
}

// the columns: k·x^(k−1)·D for Q's x^k (k ≥ 1), (x^k)'·D* − x^k·H for B's x^k, x^k·D/P_j for s_j's x^k
static Columns columns_of(const Shape* s) {
    Columns c = { NULL, 0 };
    for (int k = 1; k <= s->poly_degree; k++) {
        MPoly t = mv_times_power(&s->den, 'x', k - 1), kc = mv_const_si(k);
        column_push(&c, mv_mul(&t, &kc));
        mv_free(&t); mv_free(&kc);
    }
    for (int k = 0; k < mv_degree(&s->repeated, 'x'); k++) {
        MPoly xk = x_power(k), dxk = mv_derivative(&xk, 'x'), l = mv_mul(&dxk, &s->square_free), r = mv_mul(&xk, &s->h);
        column_push(&c, mv_add(&l, &r, -1));
        mv_free(&xk); mv_free(&dxk); mv_free(&l); mv_free(&r);
    }
    for (int j = 0; j < s->basis.n; j++) {
        MPoly cofactor = quotient(&s->den, &s->basis.parts[j]);
        for (int k = 0; k < mv_degree(&s->basis.parts[j], 'x'); k++) column_push(&c, mv_times_power(&cofactor, 'x', k));
        mv_free(&cofactor);
    }
    return c;
}

static void columns_free(Columns* c) {
    for (int i = 0; i < c->n; i++) mv_free(&c->columns[i]);
    free(c->columns);
}

static void accumulate(MPoly* acc, MPoly product, int sign);

// an n × (n + 1) matrix over Q[a, b, ...], row-major
typedef struct {
    MPoly* m;
    int n;
} System;

static MPoly* at(const System* s, int row, int col) { return &s->m[row * (s->n + 1) + col]; }

// row k: the coefficients of x^k in the columns, then in A
static System system_of(const Columns* c, const MPoly* num) {
    System s = { malloc((size_t)(c->n * (c->n + 1)) * sizeof(MPoly)), c->n };
    for (int k = 0; k < s.n; k++) {
        for (int i = 0; i < s.n; i++) *at(&s, k, i) = mv_coeff(&c->columns[i], 'x', k);
        *at(&s, k, s.n) = mv_coeff(num, 'x', k);
    }
    return s;
}

static void system_free(System* s) {
    for (int i = 0; i < s->n * (s->n + 1); i++) mv_free(&s->m[i]);
    free(s->m);
}

static void swap_rows(System* s, int a, int b) {
    for (int j = 0; j <= s->n; j++) { MPoly t = *at(s, a, j); *at(s, a, j) = *at(s, b, j); *at(s, b, j) = t; }
}

// one elimination step: the pivot's row and column k, and the previous pivot that every new entry is divisible by
typedef struct {
    int k;
    const MPoly* previous;
} Step;

// row i ← (p·row i − m_ik·row k)/previous over the columns after k, p = m_kk: Bareiss's exact step
static bool eliminate(System* s, int i, const Step* step) {
    int k = step->k;
    const MPoly* previous = step->previous;
    bool ok = true;
    for (int j = k + 1; j <= s->n && ok; j++) {
        MPoly l = mv_mul(at(s, k, k), at(s, i, j)), r = mv_mul(at(s, i, k), at(s, k, j)), d = mv_add(&l, &r, -1), q = mv_zero();
        ok = mv_divexact(&d, previous, &q);
        mv_free(at(s, i, j));
        *at(s, i, j) = q;
        mv_free(&l); mv_free(&r); mv_free(&d);
    }
    mv_free(at(s, i, k));
    return ok;
}

// ũ_i = (det·m_i,n − Σ_(j>i) m_ij·ũ_j)/m_ii from the bottom (exact: ũ = det·u is a polynomial by Cramer's rule),
// stored as m_i,n with m_ii = det
static bool back_substitute(System* s) {
    if (s->n == 0) return true;
    MPoly det = mv_copy(at(s, s->n - 1, s->n - 1));
    bool ok = true;
    for (int i = s->n - 1; i >= 0 && ok; i--) {
        MPoly acc = mv_mul(&det, at(s, i, s->n)), q = mv_zero();
        for (int j = i + 1; j < s->n; j++) accumulate(&acc, mv_mul(at(s, i, j), at(s, j, s->n)), -1);
        ok = mv_divexact(&acc, at(s, i, i), &q);
        mv_free(&acc);
        mv_free(at(s, i, s->n)); mv_free(at(s, i, i));
        *at(s, i, s->n) = q;
        *at(s, i, i) = mv_copy(&det);
    }
    mv_free(&det);
    return ok;
}

// fraction-free elimination (Bareiss) and back-substitution: afterwards row i reads det·u_i = m_i,n with m_ii = det;
// false when singular
static bool solve(System* s) {
    MPoly previous = mv_const_si(1);
    bool ok = true;
    for (int k = 0; k < s->n && ok; k++) {
        int pivot = k;
        while (pivot < s->n && mv_is_zero(at(s, pivot, k))) pivot++;
        if (pivot == s->n) { ok = false; break; }
        swap_rows(s, k, pivot);
        Step step = { k, &previous };
        for (int i = k + 1; i < s->n && ok; i++) ok = eliminate(s, i, &step);
        mv_free(&previous);
        previous = mv_copy(at(s, k, k));
    }
    mv_free(&previous);
    return ok && back_substitute(s);
}

// the unknowns first .. first + count − 1, the coefficients of x^lowest and up
typedef struct {
    int first, count, lowest;
} Span;

// Σ ũ_(first + i)·x^(lowest + i) for i < count, ũ the solved numerators (u = ũ/det: back-substitution leaves every
// pivot equal to the determinant, so the unknowns share it)
static MPoly numerator_poly(const System* s, Span span) {
    MPoly num = mv_zero();
    for (int i = 0; i < span.count; i++) {
        MPoly t = mv_times_power(at(s, span.first + i, s->n), 'x', span.lowest + i), sum = mv_add(&num, &t, 1);
        mv_free(&t); mv_free(&num);
        num = sum;
    }
    return num;
}

// whether the pivots m_ii all equal m_00 (the shared denominator)
static bool pivots_equal(const System* s) {
    for (int i = 1; i < s->n; i++) if (!mv_eq(at(s, i, i), at(s, 0, 0))) return false;
    return true;
}

// the solution as numerators over det: Q̃, B̃ and S̃_j
typedef struct {
    MPoly q, b;
    MPoly* s;
    int n;
    MPoly det;
} Numerators;

static Numerators numerators_of(const System* sys, const Shape* sh) {
    int nb = mv_degree(&sh->repeated, 'x'), at_s = sh->poly_degree + nb;
    Numerators u = { numerator_poly(sys, (Span){ 0, sh->poly_degree, 1 }), numerator_poly(sys, (Span){ sh->poly_degree, nb, 0 }),
                     malloc((size_t)(sh->basis.n > 0 ? sh->basis.n : 1) * sizeof(MPoly)), sh->basis.n, mv_copy(at(sys, 0, 0)) };
    for (int j = 0; j < sh->basis.n; j++) {
        int deg = mv_degree(&sh->basis.parts[j], 'x');
        u.s[j] = numerator_poly(sys, (Span){ at_s, deg, 0 });
        at_s += deg;
    }
    return u;
}

static void numerators_free(Numerators* u) {
    mv_free(&u->q); mv_free(&u->b); mv_free(&u->det);
    for (int j = 0; j < u->n; j++) mv_free(&u->s[j]);
    free(u->s);
}

// acc ± product (product taken)
static void accumulate(MPoly* acc, MPoly product, int sign) {
    MPoly sum = mv_add(acc, &product, sign);
    mv_free(&product); mv_free(acc);
    *acc = sum;
}

// A·D⁻·det = Q̃'·D·D⁻ + (B̃'·D⁻ − B̃·D⁻')·D* + Σ S̃_j·(D/P_j)·D⁻ exactly: the ansatz itself times D·D⁻·det, with
// polynomials only (no gcd), independent of the columns
static bool identity_holds(const Numerators* u, const Shape* sh, const MPoly* num) {
    MPoly dq = mv_derivative(&u->q, 'x'), db = mv_derivative(&u->b, 'x'), dr = mv_derivative(&sh->repeated, 'x');
    MPoly rhs = mv_zero(), dd = mv_mul(&sh->den, &sh->repeated), inner = mv_zero(), lhs = mv_mul(num, &sh->repeated);
    accumulate(&rhs, mv_mul(&dq, &dd), 1);
    accumulate(&inner, mv_mul(&db, &sh->repeated), 1);
    accumulate(&inner, mv_mul(&u->b, &dr), -1);
    accumulate(&rhs, mv_mul(&inner, &sh->square_free), 1);
    for (int j = 0; j < u->n; j++) {
        MPoly cofactor = quotient(&sh->den, &sh->basis.parts[j]), c2 = mv_mul(&cofactor, &sh->repeated);
        accumulate(&rhs, mv_mul(&u->s[j], &c2), 1);
        mv_free(&cofactor); mv_free(&c2);
    }
    MPoly scaled_lhs = mv_mul(&lhs, &u->det);
    bool ok = mv_eq(&scaled_lhs, &rhs);
    mv_free(&dq); mv_free(&db); mv_free(&dr); mv_free(&rhs); mv_free(&dd); mv_free(&inner); mv_free(&lhs); mv_free(&scaled_lhs);
    return ok;
}

// --- the decomposition ---

typedef struct {
    PFrac polynomial;               // Q
    PFrac fraction;                 // B/D⁻
    PFrac* numerators;              // s_j over the parts
    Basis basis;
} Decomposition;

static void decomposition_free(Decomposition* d) {
    pq_free(&d->polynomial); pq_free(&d->fraction);
    for (int j = 0; j < d->basis.n; j++) pq_free(&d->numerators[j]);
    free(d->numerators);
    basis_free(&d->basis);
}

// Q = Q̃/(det·c), B/D⁻ = B̃/(det·c·D⁻) and s_j = S̃_j/(det·c), each reduced once (the basis moved from the shape)
static Decomposition read_solution(const Numerators* u, Shape* sh, const MPoly* content) {
    MPoly scale = mv_mul(&u->det, content);
    Decomposition d = { { 0 }, { 0 }, malloc((size_t)(u->n > 0 ? u->n : 1) * sizeof(PFrac)), sh->basis };
    pq_make(mv_copy(&u->q), mv_copy(&scale), &d.polynomial);
    pq_make(mv_copy(&u->b), mv_mul(&scale, &sh->repeated), &d.fraction);
    for (int j = 0; j < u->n; j++) pq_make(mv_copy(&u->s[j]), mv_copy(&scale), &d.numerators[j]);
    sh->basis = (Basis){ NULL, 0 };
    mv_free(&scale);
    return d;
}

// f's decomposition into *out; NULL, or why not
static const char* decompose(const PFrac* f, const Expr* e, Decomposition* out) {
    MPoly content = mv_content(&f->den, 'x'), den = quotient(&f->den, &content);
    Shape s = shape_of(&f->num, &den, e);
    Columns c = columns_of(&s);
    const char* why = c.n > MAX_UNKNOWNS ? "the linear system for the partial fractions is too large (more than 60 unknowns)" : NULL;
    if (!why) {
        System sys = system_of(&c, &f->num);
        if (!solve(&sys) || !pivots_equal(&sys)) why = "internal error: the partial-fraction system is singular";
        else {
            Numerators u = numerators_of(&sys, &s);
            if (identity_holds(&u, &s, &f->num)) *out = read_solution(&u, &s, &content);
            else why = "internal error: the partial fractions do not add up to the integrand";
            numerators_free(&u);
        }
        system_free(&sys);
    }
    columns_free(&c); shape_free(&s);
    mv_free(&content); mv_free(&den);
    return why;
}

// --- closed forms ---

// the coefficient of x^k of a polynomial in x over K
static PFrac k_coeff(const PFrac* p, int k) {
    PFrac c;
    pq_make(mv_coeff(&p->num, 'x', k), mv_copy(&p->den), &c);
    return c;
}

static PFrac k_of(const MPoly* p) { return pq_from_mp(mv_copy(p)); }

// a/b for b ≠ 0
static PFrac k_div(const PFrac* a, const PFrac* b) {
    PFrac q;
    pq_div(a, b, &q);
    return q;
}

// --- denominators factored ---

// a denominator being split: what is left of it, the monomial in front (number and letters) and the other factors
typedef struct {
    MPoly rest, front;
    Expr* product;
} Split;

// each candidate's factors taken out of the rest (rest ← rest/f^k): a monomial f into the front, others as f^k
static void take_factors(Split* sp, const MPoly* candidates, int n) {
    for (int i = 0; i < n; i++) {
        if (mv_is_const(&candidates[i])) continue;
        int k = 0;
        MPoly q = mv_zero();
        while (mv_divexact(&sp->rest, &candidates[i], &q)) { mv_free(&sp->rest); sp->rest = q; q = mv_zero(); k++; }
        mv_free(&q);
        if (!k) continue;
        MPoly power = mv_pow(&candidates[i], (unsigned)k);
        if (candidates[i].n == 1) { MPoly f = mv_mul(&sp->front, &power); mv_free(&sp->front); sp->front = f; mv_free(&power); continue; }
        mv_free(&power);
        Expr* f = param_expr(pq_from_mp(mv_copy(&candidates[i])));
        if (k > 1) f = create_pow(f, create_const(k));
        sp->product = sp->product ? create_mul(sp->product, f) : f;
    }
}

// r = top/over with over split into the known factors (the conditions so far, no x, and the parts of D*, with x),
// what is left and top's rational denominator in front, top with integer coefficients: -1/(2*b*(b*x + a)^2), not
// -1/2 / (b^3*x^2 + 2*a*b^2*x + a^2*b); over NULL for 1
typedef struct {
    MPoly top;
    Expr* over;
} Factored;

static Factored factored(const ParamAnswer* a, const PFrac* r, const Basis* parts) {
    Rational unit, q;
    rat_init(&unit); rat_init(&q);
    MPoly n = mv_primitive(&r->num, &unit);
    mpq_set_z(q.val, mpq_denref(unit.val));
    mpz_set_ui(mpq_denref(unit.val), 1);               // n·(p/q): p onto the numerator, q in front of the denominator
    Split sp = { mv_copy(&r->den), mv_const(&q), NULL };
    take_factors(&sp, a->nonzero, a->n_nonzero);
    take_factors(&sp, parts->parts, parts->n);
    MPoly front = mv_mul(&sp.front, &sp.rest);
    if (!(mv_is_const(&front) && rat_is_one(&front.t[0].c))) {
        Expr* f = param_expr(pq_from_mp(mv_copy(&front)));
        sp.product = sp.product ? create_mul(f, sp.product) : f;
    }
    Factored out = { mv_scale(&n, &unit), sp.product };
    rat_clear(&unit); rat_clear(&q);
    mv_free(&n); mv_free(&sp.rest); mv_free(&sp.front); mv_free(&front);
    return out;
}

// k·e for an expression k in the parameters (k taken, e taken): e alone for 1, -e for -1
static Expr* times(MPoly k, Expr* e) {
    bool unit = k.n == 1 && mv_is_const(&k) && mpz_cmp_ui(mpq_denref(k.t[0].c.val), 1) == 0 && mpz_cmpabs_ui(mpq_numref(k.t[0].c.val), 1) == 0;
    if (!unit) return create_mul(param_expr(pq_from_mp(k)), e);
    bool minus = rat_is_negative(&k.t[0].c);
    mv_free(&k);
    return minus ? create_neg(e) : e;
}

// coefficient·body/divisor (divisor NULL for 1), all taken
typedef struct {
    PFrac coefficient;
    Expr* body;
    Expr* divisor;
} Scaled;

// c·e/divisor, c's denominator recorded among the conditions: c·e when c has no parameter in its denominator and there
// is no divisor, else (n·e)/(q·d·divisor) for c = (n/q)/d, n with integer coefficients; NULL for c = 0
static Expr* scaled_over(ParamAnswer* a, Scaled t) {
    PFrac c = t.coefficient;
    Expr* e = t.body, *divisor = t.divisor;
    if (pq_is_zero(&c)) { pq_free(&c); free_expr(e); if (divisor) free_expr(divisor); return NULL; }
    if (mv_is_const(&c.den) && !divisor) { mv_free(&c.den); return times(c.num, e); }   // c.den = 1: c is its numerator
    answer_nonzero(a, &c.den);
    Factored f = factored(a, &c, &(Basis){ NULL, 0 });
    Expr* over = f.over;
    if (divisor) over = over ? create_mul(over, divisor) : divisor;
    Expr* numerator = times(f.top, e);
    pq_free(&c);
    return over ? create_div(numerator, over) : numerator;
}

static Expr* scaled(ParamAnswer* a, PFrac c, Expr* e) { return scaled_over(a, (Scaled){ c, e, NULL }); }

Expr* param_scaled(ParamAnswer* a, PFrac c, Expr* e) { return scaled(a, c, e); }

// ln|p| for a polynomial p in x, its content in x dropped (a constant)
static Expr* ln_of(const MPoly* p) {
    MPoly content = mv_content(p, 'x'), q = quotient(p, &content);
    mv_free(&content);
    Rational unit;
    rat_init(&unit);
    MPoly prim = mv_primitive(&q, &unit);
    rat_clear(&unit);
    mv_free(&q);
    return create_ln(param_expr(pq_from_mp(prim)));
}

static void add_answer_term(ParamAnswer* a, Expr* term) { if (term) answer_add(a, term); }

// c/p1·ln|P| for P = p1·x + p0
static void linear_part(ParamAnswer* a, const MPoly* part, const PFrac* s) {
    PFrac p1 = pq_from_mp(mv_coeff(part, 'x', 1));
    add_answer_term(a, scaled(a, k_div(s, &p1), ln_of(part)));
    pq_free(&p1);
}

// κ·ln|P| when s = κ·P'; false otherwise
static bool log_derivative_part(ParamAnswer* a, const MPoly* part, const PFrac* s) {
    PFrac dp = pq_from_mp(mv_derivative(part, 'x')), kappa = k_div(s, &dp);
    bool ok = !pq_has_x(&kappa);
    if (ok) add_answer_term(a, scaled(a, kappa, ln_of(part)));
    else pq_free(&kappa);
    pq_free(&dp);
    return ok;
}

// --- quadratic parts ---

// sqrt(D) for D > 0 in Q[a, b, ...], D = u·R with R primitive: k·sqrt(m·R) as k and the radicand m·R
typedef struct {
    PFrac k;
    MPoly radicand;
    MPoly letters;                  // s, the letters' square part taken out (1 when none): sqrt(D) = k·s·sqrt(radicand)
} Root;

static Root root_of(const MPoly* positive) {
    Rational u, k;
    rat_init(&u); rat_init(&k);
    MPoly r = mv_primitive(positive, &u);
    if (rat_is_negative(&u)) { rat_neg(&u, &u); MPoly n = mv_zero(), neg = mv_add(&n, &r, -1); mv_free(&r); r = neg; }
    mpz_t m;
    mpz_init(m);
    rat_square_part(&u, &k, m);
    Rational mr;
    rat_init(&mr);
    mpq_set_z(mr.val, m);
    Root root = { pq_from_mp(mv_const(&k)), mv_scale(&r, &mr), mv_const_si(1) };
    rat_clear(&u); rat_clear(&k); rat_clear(&mr);
    mpz_clear(m);
    mv_free(&r);
    return root;
}

static void root_free(Root* r) { pq_free(&r->k); mv_free(&r->radicand); mv_free(&r->letters); }

// sqrt(D) with the letters' squares out too: D = k²·s²·R' as k, s and R'; only for forms even in sqrt(D) (s may be < 0)
static Root even_root_of(const MPoly* positive) {
    Root r = root_of(positive);
    MPoly s = mv_square_part(&r.radicand), s2 = mv_mul(&s, &s), less;
    if (!mv_is_const(&s) && mv_divexact(&r.radicand, &s2, &less)) {
        mv_free(&r.radicand); mv_free(&r.letters);
        r.radicand = less;
        r.letters = s;
    } else mv_free(&s);
    mv_free(&s2);
    return r;
}

static Expr* sqrt_of(const MPoly* radicand) { return create_sqrt(param_expr(pq_from_mp(mv_copy(radicand)))); }

// the quadratic's data: ∫ w/P dx remains, with L = 2·p2·x + p1 and Δ = p1² − 4·p2·p0
typedef struct {
    PFrac w;
    MPoly linear, discriminant;
    const MPoly* leading;           // p2: the log forms need it nonzero (at p2 = 0, L ∓ sqrt(Δ) is a constant, one of them 0)
} Quadratic;

// s·sqrt(R), sqrt(R) when s = 1
static Expr* letters_root(const Root* r) {
    Expr* root = sqrt_of(&r->radicand);
    return mv_is_const(&r->letters) ? root : create_mul(param_expr(pq_from_mp(mv_copy(&r->letters))), root);
}

// k·s
static PFrac whole_k(const Root* r) {
    PFrac s = pq_from_mp(mv_copy(&r->letters)), ks = pq_mul(&r->k, &s);
    pq_free(&s);
    return ks;
}

// w·(2/sqrt(−Δ))·atan(L/sqrt(−Δ)), −Δ = k²·s²·R: (2w/(k·s))·atan((L/k)/(s·sqrt(R)))/sqrt(R)
static Expr* atan_form(ParamAnswer* a, const Quadratic* q) {
    MPoly zero = mv_zero(), minus = mv_add(&zero, &q->discriminant, -1);
    Root r = even_root_of(&minus);
    PFrac two = pq_const_si(2), tw = pq_mul(&two, &q->w), ks = whole_k(&r), c = k_div(&tw, &ks), l = k_of(&q->linear), lk = k_div(&l, &r.k);
    Expr* out = scaled_over(a, (Scaled){ c, create_atan(create_div(param_expr(lk), letters_root(&r))), sqrt_of(&r.radicand) });
    pq_free(&two); pq_free(&tw); pq_free(&l); pq_free(&ks);
    root_free(&r); mv_free(&minus);
    return out;
}

// w·(1/sqrt(Δ))·ln|(L − sqrt(Δ))/(L + sqrt(Δ))|, Δ = k²·s²·R: (w/(k·s))·ln|(L/k − s·sqrt(R))/(L/k + s·sqrt(R))|/sqrt(R)
static Expr* log_ratio_form(ParamAnswer* a, const Quadratic* q) {
    Root r = even_root_of(&q->discriminant);
    PFrac ks = whole_k(&r), c = k_div(&q->w, &ks), l = k_of(&q->linear), lk = k_div(&l, &r.k);
    Expr* minus = create_sub(param_expr(pq_copy(&lk)), letters_root(&r));
    Expr* plus = create_add(param_expr(pq_copy(&lk)), letters_root(&r));
    Expr* out = scaled_over(a, (Scaled){ c, create_ln(create_div(minus, plus)), sqrt_of(&r.radicand) });
    pq_free(&l); pq_free(&lk); pq_free(&ks);
    root_free(&r);
    return out;
}

// (w/σ)·(ln|L − σ| − ln|L + σ|) for Δ = σ²
static void split_logs(ParamAnswer* a, const Quadratic* q, const MPoly* sigma) {
    PFrac s = k_of(sigma), c = k_div(&q->w, &s), zero = pq_const_si(0), minus_c = pq_add(&zero, &c, -1);
    MPoly lo = mv_add(&q->linear, sigma, -1), hi = mv_add(&q->linear, sigma, 1);
    add_answer_term(a, scaled(a, c, ln_of(&lo)));
    add_answer_term(a, scaled(a, minus_c, ln_of(&hi)));
    pq_free(&s); pq_free(&zero); mv_free(&lo); mv_free(&hi);
}

// (2w/τ)·atan(L/τ) for −Δ = τ² (either sign of τ gives the same function)
static Expr* atan_square(ParamAnswer* a, const Quadratic* q, const MPoly* tau) {
    PFrac t = k_of(tau), two = pq_const_si(2), tw = pq_mul(&two, &q->w), c = k_div(&tw, &t), l = k_of(&q->linear);
    Expr* out = scaled(a, c, create_atan(param_expr(k_div(&l, &t))));
    pq_free(&t); pq_free(&two); pq_free(&tw); pq_free(&l);
    return out;
}

// ∫ w/P dx by Δ: two logs or one atan when ±Δ is a square, else by its sign: decided, or two cases on R = Δ/u
static void inverse_quadratic(ParamAnswer* a, const Quadratic* q) {
    MPoly root = mv_zero(), zero = mv_zero(), minus = mv_add(&zero, &q->discriminant, -1);
    if (mv_sqrt(&q->discriminant, &root)) {
        answer_nonzero(a, q->leading);
        split_logs(a, q, &root);
        mv_free(&root); mv_free(&minus);
        return;
    }
    if (mv_sqrt(&minus, &root)) { add_answer_term(a, atan_square(a, q, &root)); mv_free(&root); mv_free(&minus); return; }
    mv_free(&minus);
    Rational u;
    rat_init(&u);
    MPoly key = mv_primitive(&q->discriminant, &u);
    int unit_sign = rat_is_negative(&u) ? -1 : 1;
    rat_clear(&u);
    answer_nonzero(a, &key);
    bool strict = false;
    int sign = param_sign(&key, a->assume, &strict) * unit_sign;       // Δ ≠ 0 recorded, so a weak sign suffices
    if (sign >= 0) answer_nonzero(a, q->leading);                      // the log-ratio form may be used
    if (sign > 0) add_answer_term(a, log_ratio_form(a, q));
    else if (sign < 0) add_answer_term(a, atan_form(a, q));
    else {
        Expr* ln = log_ratio_form(a, q), *at = atan_form(a, q);
        answer_split(a, unit_sign > 0 ? (SplitTerm){ key, ln, at } : (SplitTerm){ key, at, ln });
        return;
    }
    mv_free(&key);
}

// s/P for P = p2·x² + p1·x + p0, s = s1·x + s0: (s1/(2p2))·ln|P| + ∫ w/P, w = s0 − s1·p1/(2p2)
static void quadratic_part(ParamAnswer* a, const MPoly* part, const PFrac* s) {
    MPoly p2 = mv_coeff(part, 'x', 2), p1 = mv_coeff(part, 'x', 1), p0 = mv_coeff(part, 'x', 0);
    PFrac s1 = k_coeff(s, 1), s0 = k_coeff(s, 0), twice = pq_from_mp(mv_add(&p2, &p2, 1)), lnc = k_div(&s1, &twice);
    PFrac kp1 = k_of(&p1), shift = pq_mul(&lnc, &kp1);
    Quadratic q = { pq_add(&s0, &shift, -1), mv_zero(), mv_zero(), &p2 };
    add_answer_term(a, scaled(a, lnc, ln_of(part)));
    MPoly sq = mv_mul(&p1, &p1), pp = mv_mul(&p2, &p0), four = mv_const_si(4), four_pp = mv_mul(&four, &pp), lx = mv_times_power(&twice.num, 'x', 1);
    q.discriminant = mv_add(&sq, &four_pp, -1);
    q.linear = mv_add(&lx, &p1, 1);
    if (!pq_is_zero(&q.w)) inverse_quadratic(a, &q);
    pq_free(&q.w); mv_free(&q.linear); mv_free(&q.discriminant);
    mv_free(&sq); mv_free(&pp); mv_free(&four); mv_free(&four_pp); mv_free(&lx);
    mv_free(&p2); mv_free(&p1); mv_free(&p0);
    pq_free(&s1); pq_free(&s0); pq_free(&twice); pq_free(&kp1); pq_free(&shift);
}

// the terms of p with the parameter exponents of t (x's kept), the parameters removed: a polynomial in x
static Polynomial* x_part(const MPoly* p, const MTerm* t, bool* used) {
    Polynomial* out = create_polynomial();
    for (int i = 0; i < p->n; i++) {
        bool same = !used[i];
        for (int k = 0; k < MP_VARS && same; k++) if (k != 'x' - 'a') same = p->t[i].e[k] == t->e[k];
        if (!same) continue;
        used[i] = true;
        Polynomial* term = create_polynomial(), *sum;
        add_term(term, &p->t[i].c, p->t[i].e['x' - 'a']);
        sum = poly_add(out, term);
        free_polynomial(out); free_polynomial(term);
        out = sum;
    }
    return out;
}

// t's monomial in the parameters (coefficient 1, no x)
static MPoly parameter_monomial(const MTerm* t) {
    MPoly m = mv_const_si(1);
    for (int k = 0; k < MP_VARS; k++) m.t[0].e[k] = k == 'x' - 'a' ? 0 : t->e[k];
    return m;
}

// ∫ n/P dx for n in Q[x] and P without parameters, by the univariate integrator; NULL with *why
static Expr* univariate_log_part(Polynomial* n, const MPoly* part, const char** why) {
    Expr* f = create_rational_fn(n, mv_to_poly(part)), *g = canonicalize(f), *F = g ? integrate(g, "x") : NULL;
    free_expr(f);
    if (g) free_expr(g);
    if (!F) *why = integrate_error();
    return F;
}

// s/P for P without parameters (only s has them): s = Σ_m m·s_m(x)/d over the monomials m of the parameters, each
// ∫ s_m/P by the univariate integrator (radicals or a RootSum for any degree); NULL, or why not
static const char* plain_part(ParamAnswer* a, const MPoly* part, const PFrac* s) {
    bool* used = calloc((size_t)s->num.n, sizeof(bool));
    const char* why = NULL;
    for (int i = 0; i < s->num.n && !why; i++) {
        if (used[i]) continue;
        Expr* F = univariate_log_part(x_part(&s->num, &s->num.t[i], used), part, &why);
        PFrac c;
        if (F) { pq_make(parameter_monomial(&s->num.t[i]), mv_copy(&s->den), &c); add_answer_term(a, scaled(a, c, F)); }
    }
    free(used);
    return why;
}

// whether parts of degree >= 3 with parameters may be scaled to parameter-free ones: only once the direct route and
// u = (x + s)^n have refused, so that their simpler answers stay
static int scaling_allowed = 0;

// s/P in closed form, added to the answer; NULL, or why not
static const char* part_integral(ParamAnswer* a, const MPoly* part, const PFrac* s) {
    int deg = mv_degree(part, 'x');
    if (pq_is_zero(s)) return NULL;
    if (deg == 1) { linear_part(a, part, s); return NULL; }
    if (log_derivative_part(a, part, s)) return NULL;
    if (deg == 2) { quadratic_part(a, part, s); return NULL; }
    if (!mv_has_params(part)) return plain_part(a, part, s);
    if (scaling_allowed && param_scaled_part(a, part, s)) return NULL;   // x = ρ·w − σ (paramscale.c)
    if (scaling_allowed && param_trinomial_part(a, part, s)) return NULL;   // c·v⁴ + b·v² + a (paramtri.c)
    return "the denominator has a factor of degree 3 or more in x that the input does not split (factoring over the parameters is not supported yet)";
}

// the rational part Q + B/D⁻, the contents of the denominators recorded, B/D⁻ with its denominator factored
static void rational_part(ParamAnswer* a, const Decomposition* d) {
    const PFrac* pieces[2] = { &d->polynomial, &d->fraction };
    for (int i = 0; i < 2; i++) {
        if (pq_is_zero(pieces[i])) continue;
        MPoly content = mv_content(&pieces[i]->den, 'x');
        if (!mv_is_const(&content)) answer_nonzero(a, &content);
        mv_free(&content);
        if (i == 0) { answer_add(a, param_expr(pq_copy(pieces[0]))); continue; }
        Factored f = factored(a, pieces[1], &d->basis);
        Expr* top = param_expr(pq_from_mp(f.top));
        answer_add(a, f.over ? create_div(top, f.over) : top);
    }
}

// f without parameters left (they cancelled): the usual integral as the only case
static bool plain_integral(const PFrac* f, ParamIntegral* out) {
    Expr* e = param_expr(pq_copy(f)), *F = integrate(e, "x");
    free_expr(e);
    if (!F) { out->reason = integrate_error(); return false; }
    out->cases = malloc(sizeof(ParamCase));
    out->n_cases = 1;
    out->cases[0] = (ParamCase){ NULL, 0, F };
    return true;
}

// the integrand as a fraction, and as written (for the factors it shows)
typedef struct {
    const PFrac* f;
    const Expr* e;
} Integrand;

// the cases of the integral: the rational part and each part's closed form
const char* add_rational_integral(ParamAnswer* a, const PFrac* f, const Expr* e) {
    if (pq_is_zero(f)) return NULL;                    // nothing to add (and no 0 × 0 system)
    Decomposition d;
    const char* why = decompose(f, e, &d);
    if (why) return why;
    rational_part(a, &d);
    for (int j = 0; j < d.basis.n && !why; j++) why = part_integral(a, &d.basis.parts[j], &d.numerators[j]);
    decomposition_free(&d);
    return why;
}

const char* limited_integral(const LimitedProblem* in, PFrac* rational, PFrac* d) {
    *rational = pq_const_si(0);
    *d = pq_const_si(0);
    if (pq_is_zero(in->g)) return NULL;
    Decomposition dec;
    const char* why = decompose(in->g, in->e, &dec);
    if (why) return why;
    PFrac sum = pq_add(&dec.polynomial, &dec.fraction, 1), dr = pq_derivative(&sum, 'x'), h = pq_add(in->g, &dr, -1);
    decomposition_free(&dec);
    pq_free(rational); pq_free(d);
    *rational = sum;
    bool ok = pq_div(&h, in->eta, d) && !pq_has_x(d);      // the log part must be d·η
    pq_free(&dr); pq_free(&h);
    if (!ok) { pq_free(rational); pq_free(d); return "no elementary antiderivative for generic values of the parameters (a polylogarithm, as in ln(x)/(a + b*x)); values where it may exist are not determined"; }
    return NULL;
}

Expr* param_fraction_expr(ParamAnswer* a, const PFrac* r) {
    if (!pq_has_params(&(PFrac){ r->den, r->den }) && mv_is_const(&r->den)) return param_expr(pq_copy(r));   // a number below
    MPoly content = mv_content(&r->den, 'x');
    if (!mv_is_const(&content)) answer_nonzero(a, &content);
    mv_free(&content);
    Factored f = factored(a, r, &(Basis){ NULL, 0 });
    Expr* top = param_expr(pq_from_mp(f.top));
    return f.over ? create_div(top, f.over) : top;
}

static bool cases_of(const Integrand* in, const ParamAssumptions* assume, ParamIntegral* out) {
    ParamAnswer a = { .assume = assume };
    out->reason = add_rational_integral(&a, in->f, in->e);
    bool ok = !out->reason && answer_cases(&a, out);
    answer_free(&a);
    return ok;
}

// --- special values ---

enum { MAX_DEPTH = 2, MAX_SPECIALS = 4 };              // levels of special values, and how many per level

// the integral under the assumptions, with special values down to depth
typedef struct {
    const ParamAssumptions* assume;
    int depth;
} Level;

static bool integrate_at(const Expr* e, const Level* level, ParamIntegral* out);

// letter = value solving p = 0, p linear in letter with a constant coefficient k: value = −(p − k·letter)/k; false
// when no letter qualifies
static bool solved_for(const MPoly* p, char* letter, MPoly* value) {
    for (const char* l = "abcdfghjklmnopqrstuvwyz"; *l; l++) {
        if (mv_degree(p, *l) != 1) continue;
        MPoly k = mv_coeff(p, *l, 1);
        bool constant = mv_is_const(&k);
        if (constant) {
            MPoly rest = mv_coeff(p, *l, 0);
            Rational minus;
            rat_init(&minus);
            rat_neg(&minus, &k.t[0].c);
            mpq_inv(minus.val, minus.val);
            *value = mv_scale(&rest, &minus);
            *letter = *l;
            rat_clear(&minus); mv_free(&rest);
        }
        mv_free(&k);
        if (constant) return true;
    }
    return false;
}

// whether letter = value can hold under the assumptions (a constant value must have the letter's assumed sign)
static bool allowed(const ParamAssumptions* assume, char letter, const MPoly* value) {
    int s = assume ? assume->sign[letter - 'a'] : 0;
    if (!s || !mv_is_const(value)) return true;
    return !mv_is_zero(value) && (rat_is_negative(&value->t[0].c) ? -1 : 1) == s;
}

// the integrand, and the level it is integrated at
typedef struct {
    const Expr* e;
    const Level* level;
} Problem;

// the sign of a constant exponent (0 when it is not a number)
static int exponent_sign(const Expr* e) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e, &p, &why)) return 0;
    int sign = mv_is_const(&p.num) && mv_is_const(&p.den) && !mv_is_zero(&p.num) ? (rat_is_negative(&p.num.t[0].c) ? -1 : 1) : 0;
    pq_free(&p);
    return sign;
}

// whether e is surely zero: a fraction that is 0, a root or positive power of one, a product with such a factor
static bool surely_zero(const Expr* e) {
    PFrac p;
    const char* why = NULL;
    if (param_to_pfrac(e, &p, &why)) { bool zero = pq_is_zero(&p); pq_free(&p); return zero; }
    if (e->type == EXPR_SQRT) return surely_zero(e->fn_arg);
    if (e->type == EXPR_NEG) return surely_zero(e->operand);
    if (e->type != EXPR_BINOP) return false;
    if (e->binop.op == OP_POW) return exponent_sign(e->binop.right) > 0 && surely_zero(e->binop.left);
    if (e->binop.op == OP_MUL) return surely_zero(e->binop.left) || surely_zero(e->binop.right);
    return e->binop.op == OP_DIV && surely_zero(e->binop.left);
}

// whether e surely divides by zero somewhere: a zero divisor, zero to a negative power, ln(0) (an integrand at a
// special value can be undefined for every x: sqrt(d + e·x)/sqrt(c·(d² − e²x²)) at d = e = 0)
bool param_surely_undefined(const Expr* e) {
    switch (e->type) {
        case EXPR_BINOP:
            if (e->binop.op == OP_DIV && surely_zero(e->binop.right)) return true;
            if (e->binop.op == OP_POW && exponent_sign(e->binop.right) < 0 && surely_zero(e->binop.left)) return true;
            return param_surely_undefined(e->binop.left) || param_surely_undefined(e->binop.right);
        case EXPR_NEG: return param_surely_undefined(e->operand);
        case EXPR_LN: return surely_zero(e->ln_arg) || param_surely_undefined(e->ln_arg);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: return param_surely_undefined(e->fn_arg);
        default: return false;
    }
}

// the integral at letter = value, appended to out's specials when it exists (not where the integrand is undefined)
static void add_special(ParamIntegral* out, const Problem* pr, const ParamSpecial* at) {
    const Level* level = pr->level;
    Expr* f = param_substitute(pr->e, at->letter, &at->value);
    if (f && param_surely_undefined(f)) { free_expr(f); return; }
    ParamIntegral sub;
    Level next = { level->assume, level->depth + 1 };
    bool ok = f && integrate_at(f, &next, &sub);
    if (f) free_expr(f);
    if (!ok) { if (f) free_param_integral(&sub); return; }
    out->specials = realloc(out->specials, (size_t)(out->n_specials + 1) * sizeof(ParamSpecial));
    out->specials[out->n_specials++] = (ParamSpecial){ at->letter, mv_copy(&at->value), sub };
}

// the special values of out's conditions that can be solved for one letter
static void special_values(ParamIntegral* out, const Expr* e, const Level* level) {
    for (int i = 0; i < out->n_nonzero && out->n_specials < MAX_SPECIALS; i++) {
        ParamSpecial at = { 0, mv_zero(), { 0 } };
        if (solved_for(&out->nonzero[i], &at.letter, &at.value) && allowed(level->assume, at.letter, &at.value))
            add_special(out, &(Problem){ e, level }, &at);
        mv_free(&at.value);
    }
}

// an integrand with exp and no parameter left: the usual Risch integrator, its answer as the only case
// without parameters: Risch, and when it proves there is no elementary antiderivative, the special functions of
// paramexp.c (for the integrand as given)
static bool plain_exp_integral(const Expr* e, const Level* level, ParamIntegral* out) {
    RischResult r = integrate_exp(e);
    if (r.status != RISCH_OK) {
        out->reason = r.status == RISCH_NONELEMENTARY ? "no elementary antiderivative there" : r.reason;
        if (r.result) free_expr(r.result);
        bool special = r.status == RISCH_NONELEMENTARY && param_special_allowed() && !expr_has_ln(e);
        if (special && integrate_exp_params(e, level->assume, out)) return true;
        if (special) out->reason = "no elementary antiderivative there";
        return false;
    }
    out->cases = malloc(sizeof(ParamCase));
    out->n_cases = 1;
    out->cases[0] = (ParamCase){ NULL, 0, r.result };
    return true;
}

// ∫ f with proportional radicands merged (one radicand fewer), times the locally constant ratio; false (out's reason
// kept) when there are none
static bool merged_integral(const Expr* e, const Level* level, ParamIntegral* out) {
    ParamMerge m = { NULL, NULL };
    if (!param_merge_roots(e, &m)) return false;
    const char* why = out->reason;
    *out = (ParamIntegral){ 0 };
    bool ok = integrate_params_generic(m.rewritten, level->assume, out);
    if (ok) param_merge_apply(&m, out);
    else { *out = (ParamIntegral){ 0 }; out->reason = why; }
    param_merge_free(&m);
    return ok;
}

// ∫ f with its square roots normalized to one squarefree radicand (paramsqfree.c); false (out's reason kept) otherwise
static bool normalized_integral(const Expr* e, const Level* level, ParamIntegral* out) {
    const char* why = out->reason;
    *out = (ParamIntegral){ 0 };
    if (integrate_normalized_roots(e, level->assume, out)) return true;
    *out = (ParamIntegral){ 0 };
    out->reason = why;
    return false;
}

// ∫ f by Chebyshev's second case (paramcheb.c); false (out's reason kept) otherwise
static bool chebyshev_integral(const Expr* e, const Level* level, ParamIntegral* out) {
    const char* why = out->reason;
    *out = (ParamIntegral){ 0 };
    if (integrate_chebyshev(e, level->assume, out)) return true;
    free_param_integral(out);
    *out = (ParamIntegral){ 0 };
    out->reason = why;
    return false;
}

// rational functions, or sums of them times exponentials (paramexp.c), roots, logs and inverse functions
static bool integrate_any(const Expr* e, const Level* level, ParamIntegral* out) {
    if (expr_has_param(e) && (expr_has_inverse(e) || expr_has_atan(e))) return integrate_inverse_params(e, level->assume, out);
    if (param_has_root(e) && expr_has_param(e)) {
        if (integrate_roots(e, level->assume, out)) return true;
        const char* linear = out->reason;              // not one linear radicand: one square root of a quadratic?
        *out = (ParamIntegral){ 0 };
        if (integrate_quadratic_root(e, level->assume, out)) return true;
        if (strstr(out->reason, "roots other than") || strstr(out->reason, "no square root")) out->reason = linear;
        if (merged_integral(e, level, out)) return true;   // sqrt(c − c·a²x²) beside sqrt(1 − a²x²)
        if (normalized_integral(e, level, out)) return true;   // sqrt(a + b·x)·sqrt(c + d·x), x^(3/2)·sqrt(b·x + c·x²)
        if (chebyshev_integral(e, level, out)) return true;    // x^m·(a + b·x^n)^p, Chebyshev's second case
        if (expr_has_exp(e) || expr_has_trig(e)) {      // a root of an expression in exp, sin and cos: t = exp(H), tan(H)
            const char* why = out->reason;
            *out = (ParamIntegral){ 0 };
            if (integrate_substituted(e, level->assume, out)) return true;
            *out = (ParamIntegral){ 0 };                // sqrt(a + a·cos θ), ...: after the substitutions, which answer
            if (expr_has_trig(e) && integrate_half_angle(e, level->assume, out)) return true;   // odd ones more simply
            out->reason = why;
        }
        return false;
    }
    bool functions = expr_has_exp(e) || expr_has_ln(e) || expr_has_trig(e);
    if (functions && !expr_has_param(e)) return plain_exp_integral(e, level, out);
    if (expr_has_ln(e)) return integrate_log_params(e, level->assume, out);
    if (functions) {
        if (integrate_exp_params(e, level->assume, out)) return true;
        const char* why = out->reason;                  // a function in a denominator: try a substitution
        *out = (ParamIntegral){ 0 };
        if (integrate_substituted(e, level->assume, out)) return true;
        if (!strstr(why, "division by a sum")) out->reason = why;
        return false;
    }
    PFrac f;
    if (!param_to_pfrac(e, &f, &out->reason)) return false;
    bool ok = pq_has_params(&f) ? cases_of(&(Integrand){ &f, e }, level->assume, out) : plain_integral(&f, out);
    if (!ok && pq_has_params(&f) && out->reason && strstr(out->reason, "does not split")) {   // u = (x + s)^n
        const char* why = out->reason;                  // lowers the unsplit factor's degree (parampow.c)
        *out = (ParamIntegral){ 0 };
        ok = integrate_power_substituted(e, level->assume, out);
        if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; scaling_allowed++; ok = cases_of(&(Integrand){ &f, e }, level->assume, out); scaling_allowed--; }
        if (!ok) out->reason = why;
    }
    pq_free(&f);
    return ok;
}

// whether e is a rational function of x over K (u = x^n for those is parampow.c's rational route)
static bool is_rational(const Expr* e) {
    PFrac f;
    const char* why = NULL;
    if (!param_to_pfrac(e, &f, &why)) return false;
    pq_free(&f);
    return true;
}

// ∫ f again with every u^0 written 1 (Rubi's (c + d·x)^0 reads as x outside exp, sin and cos); false (out's reason
// kept) when there is none or it fails too
static bool without_zero_powers(const Expr* e, const Level* level, ParamIntegral* out) {
    bool changed = false;
    Expr* folded = param_without_zero_powers(e, &changed);
    const char* why = out->reason;
    bool ok = false;
    if (changed) {
        free_param_integral(out);
        ok = integrate_at(folded, level, out);
        if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; out->reason = why; }
    }
    free_expr(folded);
    return ok;
}

static bool integrate_at(const Expr* e, const Level* level, ParamIntegral* out) {
    *out = (ParamIntegral){ 0 };
    bool ok = integrate_any(e, level, out);
    if (!ok && without_zero_powers(e, level, out)) return true;
    if (!ok && !is_rational(e)) {                      // u = x^n when x·f = H(x^n): the refusal kept when it fails
        const char* why = out->reason;
        free_param_integral(out);
        *out = (ParamIntegral){ 0 };
        ok = integrate_any_power_substituted(e, level->assume, out);
        if (!ok) { *out = (ParamIntegral){ 0 }; ok = integrate_sum_termwise(e, level->assume, out); }   // linearity
        if (!ok && why && strstr(why, "x outside")) {  // (c + d·x)^m·F(exp, sin, cos): by parts, last
            free_param_integral(out);
            ok = integrate_x_by_parts(e, level->assume, out);
        }
        if (!ok) { free_param_integral(out); ok = integrate_moved_x(e, level->assume, out); }   // x = w − s or 1/w
        if (!ok) { free_param_integral(out); ok = integrate_letters_scaled(e, level->assume, out); }   // x = ρ·t + σ
        if (!ok) out->reason = why;
    }
    if (ok) merge_equal_cases(out);                     // b > 0 and b < 0 with one answer: one case
    if (ok && level->depth < MAX_DEPTH) special_values(out, e, level);
    return ok;
}

// integrals in progress through the entries below: special functions only for the first (the integrand as given),
// not inside a substitution or integration by parts, whose walkers and integrands do not take them
static int nesting = 0;

bool param_special_allowed(void) { return nesting == 1; }

// the nesting whose variable is known positive (u = L^(1/N), N even), 0 for none
static int positive_level = 0;

int param_positive_variable_begin(void) {
    int saved = positive_level;
    positive_level = nesting + 1;                       // the integral the caller starts next
    return saved;
}

void param_positive_variable_end(int saved) { positive_level = saved; }

bool param_variable_positive(void) { return positive_level == nesting; }

bool integrate_params_generic(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    nesting++;
    bool ok = integrate_at(e, &(Level){ assume, MAX_DEPTH }, out);
    nesting--;
    return ok;
}

bool integrate_params_top(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    nesting++;
    int r_keys = param_trinomial_r_keys();
    bool ok = integrate_at(e, &(Level){ assume, 0 }, out);
    if (!ok && nesting == 1 && param_trinomial_r_keys() > r_keys) {   // a quartic's key r may have left too many: again with sqrt(q)
        const char* why = out->reason;
        free_param_integral(out);
        param_trinomial_roots_of_q(false);
        ok = integrate_at(e, &(Level){ assume, 0 }, out);
        param_trinomial_roots_of_q(true);
        if (!ok) out->reason = why;
    }
    nesting--;
    return ok;
}

bool integrate_params(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    bool changed = false;
    Expr* plain = param_inverse_compositions(e, &changed);   // atanh(tanh(H)) = H first
    const Expr* f = changed ? plain : e;
    bool ok = param_has_symbolic_bases(f) ? integrate_symbolic_bases(f, assume, out)   // B^V = exp(V·ln B)
                                          : integrate_params_top(f, assume, out);
    if (ok) half_angle_param_integral(out);             // tan(H/2) parts in sin H, cos H when shorter
    free_expr(plain);
    return ok;
}
