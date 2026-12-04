// The reduction for one square root of a quadratic with parameters, run before Euler's substitutions:
//   ∫ (a + b·y) dx, y = sqrt(Q), b·Q = N/D over K = Q(a, b, ...), D = D⁻·D* with D* the squarefree part of D away
//   from Q's factors and D⁻ = D/D* (Q's factors whole: poles at branch points have half-integer orders, no logs):
//   ∫ N/(D·y) = (U/D⁻)·y + ∫ V/(D*·y)
// Differentiating, N = D*·Q·U' + (D*·Q'/2 − W)·U + D⁻·V with W = Q·D*·D⁻'/D⁻ (a polynomial, Q squarefree): one linear
// system over K for U (deg ≤ max(deg N − deg D* − 1, deg D⁻ − 1)) and V (deg ≤ deg D*), solved fraction-free and
// checked exactly. The rest a + V/(D*·y) has simple poles only, so Euler's substitution meets small fractions in t
// (multiple poles swelled there into systems in 6 or more letters). When the system has no solution, Euler takes
// the whole.
#include "paramquad.h"
#include "paramexpr.h"
#include <stdlib.h>

enum { MAX_POWER = 64 };                                // the largest |n| of an integer power of a sum with a root

// --- the integrand as a + b·y ---

static bool pair_of(const Expr* e, const PFrac* q, SqrtPair* out);

static SqrtPair pair_const(PFrac a) { return (SqrtPair){ a, pq_const_si(0) }; }

static SqrtPair pair_add(const SqrtPair* u, const SqrtPair* v, int sign) {
    return (SqrtPair){ pq_add(&u->a, &v->a, sign), pq_add(&u->b, &v->b, sign) };
}

// u/v = u·conj(v)/(v.a² − v.b²·q); false when the norm is 0
static bool pair_div(const SqrtPair* u, const SqrtPair* v, const PFrac* q, SqrtPair* out) {
    PFrac zero = pq_const_si(0), a2 = pq_mul(&v->a, &v->a), b2 = pq_mul(&v->b, &v->b), b2q = pq_mul(&b2, q), norm = pq_add(&a2, &b2q, -1);
    SqrtPair conj = { pq_copy(&v->a), pq_add(&zero, &v->b, -1) }, top = sqrt_pair_mul(u, &conj, q);
    bool ok = !pq_is_zero(&norm);
    if (ok) { pq_div(&top.a, &norm, &out->a); pq_div(&top.b, &norm, &out->b); }
    pq_free(&zero); pq_free(&a2); pq_free(&b2); pq_free(&b2q); pq_free(&norm);
    sqrt_pair_free(&conj); sqrt_pair_free(&top);
    return ok;
}

// u^n for an integer n (|n| ≤ MAX_POWER)
static bool pair_power(const SqrtPair* u, long n, const PFrac* q, SqrtPair* out) {
    if (labs(n) > MAX_POWER) return false;
    SqrtPair acc = pair_const(pq_const_si(1));
    for (long i = 0; i < labs(n); i++) { SqrtPair m = sqrt_pair_mul(&acc, u, q); sqrt_pair_free(&acc); acc = m; }
    if (n >= 0) { *out = acc; return true; }
    SqrtPair one = pair_const(pq_const_si(1));
    bool ok = pair_div(&one, &acc, q, out);
    sqrt_pair_free(&one); sqrt_pair_free(&acc);
    return ok;
}

// q^(k/2) for k odd, as q^((k − 1)/2)·y; false when the base is not q
static bool half_power_pair(const Expr* e, long k, const PFrac* q, SqrtPair* out) {
    PFrac base, b;
    const char* why = NULL;
    if (!param_to_pfrac(quad_root_base(e), &base, &why)) return false;
    bool same = pq_eq(&base, q);
    pq_free(&base);
    if (!same || !pq_pow(q, (k - 1) / 2, &b)) return false;
    *out = (SqrtPair){ pq_const_si(0), b };
    return true;
}

// an exponent that is an integer, into *n
static bool integer_exponent(const Expr* e, long* n) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e, &p, &why)) return false;
    bool ok = mv_is_const(&p.num) && mv_is_const(&p.den) && p.num.n == 1 && mpz_cmp_ui(mpq_denref(p.num.t[0].c.val), 1) == 0
           && mpz_fits_slong_p(mpq_numref(p.num.t[0].c.val));
    if (ok) *n = mpz_get_si(mpq_numref(p.num.t[0].c.val));
    pq_free(&p);
    return ok;
}

// a binary node: + − · / and integer powers
static bool binop_pair(const Expr* e, const PFrac* q, SqrtPair* out) {
    SqrtPair l, r;
    long n;
    if (e->binop.op == OP_POW) {
        if (!integer_exponent(e->binop.right, &n) || !pair_of(e->binop.left, q, &l)) return false;
        bool ok = pair_power(&l, n, q, out);
        sqrt_pair_free(&l);
        return ok;
    }
    if (!pair_of(e->binop.left, q, &l)) return false;
    if (!pair_of(e->binop.right, q, &r)) { sqrt_pair_free(&l); return false; }
    bool ok = true;
    switch (e->binop.op) {
        case OP_ADD: *out = pair_add(&l, &r, 1); break;
        case OP_SUB: *out = pair_add(&l, &r, -1); break;
        case OP_MUL: *out = sqrt_pair_mul(&l, &r, q); break;
        default: ok = pair_div(&l, &r, q, out); break;
    }
    sqrt_pair_free(&l); sqrt_pair_free(&r);
    return ok;
}

// e as a + b·y with y = sqrt(q); false for anything else
static bool pair_of(const Expr* e, const PFrac* q, SqrtPair* out) {
    long k;
    if (!param_has_root(e)) {                           // free of the root: one fraction in K(x)
        PFrac f;
        const char* why = NULL;
        if (!param_to_pfrac(e, &f, &why)) return false;
        *out = pair_const(f);
        return true;
    }
    if (quad_half_power(e, &k)) return half_power_pair(e, k, q, out);
    if (e->type == EXPR_BINOP) return binop_pair(e, q, out);
    if (e->type != EXPR_NEG) return false;
    SqrtPair u, zero = pair_const(pq_const_si(0));
    bool ok = pair_of(e->operand, q, &u);
    if (ok) { *out = pair_add(&zero, &u, -1); sqrt_pair_free(&u); }
    sqrt_pair_free(&zero);
    return ok;
}

// --- polynomials in x over K: fractions whose denominator is free of x ---

static int x_degree(const PFrac* p) { return mv_degree(&p->num, 'x'); }

static PFrac x_power(int j) {
    MPoly one = mv_const_si(1);
    PFrac p = pq_from_mp(mv_times_power(&one, 'x', j));
    mv_free(&one);
    return p;
}

// Σ c_j·x^j
static PFrac from_coefficients(const PFrac* c, int n) {
    PFrac sum = pq_const_si(0);
    for (int j = 0; j < n; j++) {
        PFrac xj = x_power(j), term = pq_mul(&c[j], &xj), s = pq_add(&sum, &term, 1);
        pq_free(&xj); pq_free(&term); pq_free(&sum);
        sum = s;
    }
    return sum;
}

// --- the shape: N, D⁻, D* and the polynomials multiplying U and U' ---

typedef struct {
    PFrac n;                    // N over K
    PFrac repeated;             // D⁻
    PFrac simple;               // D*
    PFrac with_derivative;      // D*·Q (times U')
    PFrac with_value;           // D*·Q'/2 − W, W = Q·D*·D⁻'/D⁻ (times U)
    int du, dv;                 // the degrees of U and V
} Shape;

static void shape_free(Shape* s) {
    PFrac* all[] = { &s->n, &s->repeated, &s->simple, &s->with_derivative, &s->with_value };
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) pq_free(all[i]);
}

// the part of d made of Q's factors (Q squarefree): branch points, where poles have half-integer orders
static MPoly branch_part(const MPoly* d, const MPoly* q_num) {
    MPoly part = mv_const_si(1), rest = mv_copy(d);
    for (;;) {                                          // peel gcd(rest, Q) off while it is not constant
        MPoly g = mv_gcd(&rest, q_num), next, grown;
        if (mv_degree(&g, 'x') <= 0 || !mv_divexact(&rest, &g, &next)) { mv_free(&g); break; }
        grown = mv_mul(&part, &g);
        mv_free(&rest); mv_free(&part); mv_free(&g);
        rest = next; part = grown;
    }
    mv_free(&rest);
    return part;
}

// D* = the squarefree part of d away from Q's factors, D⁻ = d/D* (Q's factors whole: (U/D⁻)·y takes those poles too)
static void split_denominator(const MPoly* d, const MPoly* q_num, MPoly* repeated, MPoly* simple) {
    MPoly branch = branch_part(d, q_num), away, da, common;
    if (!mv_divexact(d, &branch, &away)) away = mv_copy(d);             // never: branch divides d
    da = mv_derivative(&away, 'x');
    common = mv_degree(&away, 'x') > 0 ? mv_gcd(&away, &da) : mv_const_si(1);
    if (!mv_divexact(&away, &common, simple)) *simple = mv_copy(&away); // never: the gcd divides it
    if (!mv_divexact(d, simple, repeated)) *repeated = mv_const_si(1);  // never
    mv_free(&branch); mv_free(&away); mv_free(&da); mv_free(&common);
}

// W = Q·D*·D⁻'/D⁻, a polynomial: each factor of D⁻ divides D* or Q
static PFrac w_poly(const MPoly* repeated, const MPoly* simple, const PFrac* q) {
    MPoly dr = mv_derivative(repeated, 'x'), sd = mv_mul(simple, &dr), top = mv_mul(&sd, &q->num), w;
    if (!mv_divexact(&top, repeated, &w)) w = mv_zero();                // never, by the split
    PFrac out;
    pq_make(w, mv_copy(&q->den), &out);
    mv_free(&dr); mv_free(&sd); mv_free(&top);
    return out;
}

// the shape of N/D = b·q; false when there is nothing to reduce
static bool shape_of(const PFrac* nd, const PFrac* q, Shape* s) {
    MPoly content = mv_content(&nd->den, 'x'), d, repeated, simple;
    if (!mv_divexact(&nd->den, &content, &d)) d = mv_copy(&nd->den);
    pq_make(mv_copy(&nd->num), mv_copy(&content), &s->n);
    split_denominator(&d, &q->num, &repeated, &simple);
    int dn = x_degree(&s->n), drep = mv_degree(&repeated, 'x'), dsim = mv_degree(&simple, 'x');
    // multiple poles, or a polynomial part over at most one simple pole: with no multiple pole and D* of degree
    // >= 2, the rest V/(D*·y) carries the solution's determinants into Euler's fractions and costs more than the whole
    bool worth = drep > 0 || (dn > mv_degree(&d, 'x') && dsim <= 1);
    s->du = dn - dsim - 1 > drep - 1 ? dn - dsim - 1 : drep - 1;
    s->dv = dsim;
    PFrac w = w_poly(&repeated, &simple, q), two = pq_const_si(2), dq = pq_derivative(q, 'x'), dq_half, sdq;
    s->repeated = pq_from_mp(repeated);
    s->simple = pq_from_mp(simple);
    pq_div(&dq, &two, &dq_half);
    s->with_derivative = pq_mul(&s->simple, q);
    sdq = pq_mul(&s->simple, &dq_half);
    s->with_value = pq_add(&sdq, &w, -1);
    pq_free(&w); pq_free(&two); pq_free(&dq); pq_free(&dq_half); pq_free(&sdq);
    mv_free(&content); mv_free(&d);
    if (!worth || s->du < 0) { shape_free(s); return false; }
    return true;
}

// the column of U's x^j: j·D*·Q·x^(j−1) + (D*·Q'/2 − W)·x^j
static PFrac u_column(const Shape* s, int j) {
    PFrac xj = x_power(j), value = pq_mul(&s->with_value, &xj);
    pq_free(&xj);
    if (j == 0) return value;
    PFrac xd = x_power(j - 1), jj = pq_const_si(j), scaled = pq_mul(&s->with_derivative, &xd), deriv = pq_mul(&scaled, &jj), sum = pq_add(&value, &deriv, 1);
    pq_free(&xd); pq_free(&jj); pq_free(&scaled); pq_free(&deriv); pq_free(&value);
    return sum;
}

// the column of V's x^j: D⁻·x^j
static PFrac v_column(const Shape* s, int j) {
    PFrac xj = x_power(j), col = pq_mul(&s->repeated, &xj);
    pq_free(&xj);
    return col;
}

// --- the linear system over K: denominators cleared once, then fraction-free elimination (Bareiss) ---

typedef struct {
    MPoly* m;                   // rows × (cols + 1) over Q[a, b, ...], the right side last
    int rows, cols;
    int* pivot_col;             // the pivot column of each of the first rank rows
    int rank;
} System;

static MPoly* at(const System* s, int r, int c) { return &s->m[r * (s->cols + 1) + c]; }

static void system_free(System* s) {
    for (int i = 0; i < s->rows * (s->cols + 1); i++) mv_free(&s->m[i]);
    free(s->m); free(s->pivot_col);
}

// the least common multiple of the denominators of the fractions
static MPoly common_denominator(const PFrac* f, int n) {
    MPoly l = mv_const_si(1);
    for (int i = 0; i < n; i++) {
        MPoly g = mv_gcd(&l, &f[i].den), part, next;
        if (!mv_divexact(&f[i].den, &g, &part)) part = mv_copy(&f[i].den);
        next = mv_mul(&l, &part);
        mv_free(&g); mv_free(&part); mv_free(&l);
        l = next;
    }
    return l;
}

// the coefficient of x^r of f times scale (a multiple of f's denominator): a polynomial in the parameters
static MPoly scaled_coeff(const PFrac* f, int r, const MPoly* scale) {
    MPoly c = mv_coeff(&f->num, 'x', r), factor, out;
    if (!mv_divexact(scale, &f->den, &factor)) factor = mv_const_si(0);   // never: scale is a common multiple
    out = mv_mul(&c, &factor);
    mv_free(&c); mv_free(&factor);
    return out;
}

// the columns (and N last), each times the common denominator: rows are the coefficients of x^0 .. x^top
static System system_of(const PFrac* col, int cols) {
    int top = -1;
    for (int j = 0; j <= cols; j++) if (x_degree(&col[j]) > top) top = x_degree(&col[j]);
    MPoly scale = common_denominator(col, cols + 1);
    System sys = { malloc((size_t)(top + 1) * (size_t)(cols + 1) * sizeof(MPoly)), top + 1, cols, malloc((size_t)(top + 2) * sizeof(int)), 0 };
    for (int r = 0; r <= top; r++)
        for (int j = 0; j <= cols; j++) *at(&sys, r, j) = scaled_coeff(&col[j], r, &scale);
    mv_free(&scale);
    return sys;
}

static void swap_rows(System* s, int a, int b) {
    for (int c = 0; c <= s->cols; c++) { MPoly t = *at(s, a, c); *at(s, a, c) = *at(s, b, c); *at(s, b, c) = t; }
}

// row i ← (p·row i − m_ic·row k)/previous over the columns after c (Bareiss's exact step, pivot p = m_kc)
static bool bareiss_step(System* s, int i, int k, int c, const MPoly* previous) {
    bool ok = true;
    for (int j = c + 1; j <= s->cols && ok; j++) {
        MPoly l = mv_mul(at(s, k, c), at(s, i, j)), r = mv_mul(at(s, i, c), at(s, k, j)), d = mv_add(&l, &r, -1), q = mv_zero();
        ok = mv_divexact(&d, previous, &q);
        mv_free(at(s, i, j));
        *at(s, i, j) = q;
        mv_free(&l); mv_free(&r); mv_free(&d);
    }
    mv_free(at(s, i, c));
    *at(s, i, c) = mv_zero();
    return ok;
}

// fraction-free elimination; columns without a pivot are skipped (their unknowns free); false when inconsistent
static bool eliminate(System* s) {
    MPoly previous = mv_const_si(1);
    bool ok = true;
    for (int c = 0; c < s->cols && s->rank < s->rows && ok; c++) {
        int p = s->rank;
        while (p < s->rows && mv_is_zero(at(s, p, c))) p++;
        if (p == s->rows) continue;
        swap_rows(s, s->rank, p);
        for (int i = s->rank + 1; i < s->rows && ok; i++) ok = bareiss_step(s, i, s->rank, c, &previous);
        mv_free(&previous);
        previous = mv_copy(at(s, s->rank, c));
        s->pivot_col[s->rank++] = c;
    }
    mv_free(&previous);
    for (int r = s->rank; r < s->rows && ok; r++) ok = mv_is_zero(at(s, r, s->cols));
    return ok;
}

// the pivot unknowns from the bottom: ũ_i = (det·rhs_i − Σ_(j>i) m_i,c_j·ũ_j)/m_i,c_i, exact by Cramer's rule on the
// pivot columns; the free unknowns 0; x_j = ũ_j/det
static bool back_substitute(const System* s, PFrac* x) {
    MPoly det = s->rank ? mv_copy(at(s, s->rank - 1, s->pivot_col[s->rank - 1])) : mv_const_si(1);
    MPoly* u = malloc((size_t)(s->rank + 1) * sizeof(MPoly));
    bool ok = true;
    for (int j = 0; j < s->cols; j++) x[j] = pq_const_si(0);
    for (int i = s->rank - 1; i >= 0 && ok; i--) {
        MPoly acc = mv_mul(&det, at(s, i, s->cols));
        for (int j = i + 1; j < s->rank; j++) {
            MPoly t = mv_mul(at(s, i, s->pivot_col[j]), &u[j]), d = mv_add(&acc, &t, -1);
            mv_free(&t); mv_free(&acc);
            acc = d;
        }
        ok = mv_divexact(&acc, at(s, i, s->pivot_col[i]), &u[i]);
        mv_free(&acc);
        if (!ok) { for (int j = i + 1; j < s->rank; j++) mv_free(&u[j]); break; }
    }
    for (int i = 0; ok && i < s->rank; i++) {
        pq_free(&x[s->pivot_col[i]]);
        pq_make(u[i], mv_copy(&det), &x[s->pivot_col[i]]);
    }
    free(u); mv_free(&det);
    return ok;
}

// a solution of Σ x_j·col_j = col_cols (free unknowns 0) into x[cols]; false when there is none
static bool solve(const PFrac* col, int cols, PFrac* x) {
    System sys = system_of(col, cols);
    bool ok = eliminate(&sys) && back_substitute(&sys, x);
    if (!ok) for (int j = 0; j < cols; j++) x[j] = pq_const_si(0);     // freed by the caller either way
    system_free(&sys);
    return ok;
}

// --- U and V ---

typedef struct {
    PFrac u, v;
} Solution;

// N = D*·Q·U' + (D*·Q'/2 − W)·U + D⁻·V exactly
static bool identity_holds(const Shape* s, const Solution* sol) {
    PFrac du = pq_derivative(&sol->u, 'x'), t1 = pq_mul(&s->with_derivative, &du), t2 = pq_mul(&s->with_value, &sol->u), t3 = pq_mul(&s->repeated, &sol->v);
    PFrac s12 = pq_add(&t1, &t2, 1), sum = pq_add(&s12, &t3, 1);
    bool ok = pq_eq(&sum, &s->n);
    PFrac* all[] = { &du, &t1, &t2, &t3, &s12, &sum };
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) pq_free(all[i]);
    return ok;
}

// U and V for the shape; false when the system has no solution
static bool solve_shape(const Shape* s, Solution* out) {
    int cols = s->du + 1 + s->dv + 1;
    PFrac* col = malloc((size_t)(cols + 1) * sizeof(PFrac)), *x = malloc((size_t)cols * sizeof(PFrac));
    for (int j = 0; j <= s->du; j++) col[j] = u_column(s, j);
    for (int j = 0; j <= s->dv; j++) col[s->du + 1 + j] = v_column(s, j);
    col[cols] = pq_copy(&s->n);
    bool ok = solve(col, cols, x);
    if (ok) {
        out->u = from_coefficients(x, s->du + 1);
        out->v = from_coefficients(x + s->du + 1, s->dv + 1);
        ok = identity_holds(s, out);
        if (!ok) { pq_free(&out->u); pq_free(&out->v); }
    }
    for (int j = 0; j < cols; j++) pq_free(&x[j]);
    for (int j = 0; j <= cols; j++) pq_free(&col[j]);
    free(x); free(col);
    return ok;
}

// --- the result ---

static Expr* root_of(const PFrac* q) { return create_sqrt(param_expr(pq_copy(q))); }

// (U/D⁻)·sqrt(Q), its denominator factored (the content a condition); NULL for U = 0
static Expr* algebraic_part(const Shape* s, const Solution* sol, const PFrac* q, ParamAnswer* conditions) {
    if (pq_is_zero(&sol->u)) return NULL;
    PFrac over;
    pq_div(&sol->u, &s->repeated, &over);
    Expr* out = create_mul(param_fraction_expr(conditions, &over), root_of(q));
    pq_free(&over);
    return out;
}

// a + V/(D*·sqrt(Q)); NULL for 0
static Expr* rest_part(const PFrac* a, const Shape* s, const Solution* sol, const PFrac* q) {
    Expr* out = pq_is_zero(a) ? NULL : param_expr(pq_copy(a));
    if (pq_is_zero(&sol->v)) return out;
    PFrac over;
    pq_div(&sol->v, &s->simple, &over);
    Expr* term = create_div(param_expr(over), root_of(q));
    return out ? create_add(out, term) : term;
}

bool reduce_quadratic_root(const Expr* e, const PFrac* q, const ParamAssumptions* assume, QuadReduction* out) {
    SqrtPair f;
    if (!pair_of(e, q, &f)) return false;
    PFrac nd = pq_mul(&f.b, q);
    Shape s;
    Solution sol;
    bool ok = !pq_is_zero(&f.b) && shape_of(&nd, q, &s);
    if (ok) {
        ok = solve_shape(&s, &sol);
        if (ok) {
            *out = (QuadReduction){ NULL, NULL, { .assume = assume } };
            out->algebraic = algebraic_part(&s, &sol, q, &out->conditions);
            out->rest = rest_part(&f.a, &s, &sol, q);
            pq_free(&sol.u); pq_free(&sol.v);
        }
        shape_free(&s);
    }
    pq_free(&nd); sqrt_pair_free(&f);
    return ok;
}

void quad_reduction_free(QuadReduction* r) {
    if (r->algebraic) free_expr(r->algebraic);
    if (r->rest) free_expr(r->rest);
    answer_free(&r->conditions);
}
