// The algebraic part of a half-angle elliptic answer in the integrand's own roots. integrate_trig_elliptic integrates
// in t = tan(A/2), where the roots of sin A and cos A become a product ρ(t) of square roots of polynomials; its answer's
// algebraic terms are q_i(t)·ρ(t). With the integrand's roots sqrt(g_j(A)) written g_j(t) in t, ρ/Π sqrt(g_j(t)) is a
// rational k(t) up to sign where both are real (k² = Π r/Π g_j is a square), so Σ q_i·ρ = S·Π sqrt(g_j) with
// S = ±k·Σ q_i rational in t, written in sin A and cos A (its odd part through tan(A/2) when shorter) as --simplify's
// half-angle rule does:
//   ∫ cos(x)^(5/2): (6/5·t⁵ + 8/5·t³ + 2t)·sqrt(1 − t²)·sqrt(1 + t²)/(1 + t²)³
//                 →  tan(x/2)·(2/5·cos² x + 2/5·cos x + 6/5)·sqrt(cos x)
// The caller tries both signs and keeps the one that differentiates back.
#include "trigroots.h"
#include "answerrules.h"
#include "ellcollect.h"
#include "paramexpr.h"
#include "surdfold.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_ROOTS = 6 };

// one term q·Π sqrt(r) of the answer: q rational in t (the letter), the radicands by text
typedef struct {
    PFrac q;
    char* radicands[MAX_ROOTS];
    PFrac squares[MAX_ROOTS];
    int n;
    bool ok;
} Monomial;

static const char LETTER = 't';

// e (rational in x = t) as a fraction in the letter t; false for anything else
static bool in_letter(const Expr* e, PFrac* out) {
    Expr* t = create_var("t"), *e_t = expr_subst_x(e, t);
    const char* why = NULL;
    bool ok = param_to_pfrac(e_t, out, &why);
    free_expr(t); free_expr(e_t);
    return ok;
}

static void times_into(PFrac* q, const PFrac* r, bool inverse) {
    PFrac next;
    if (inverse) { if (!pq_div(q, r, &next)) return; }
    else next = pq_mul(q, r);
    pq_free(q);
    *q = next;
}

// sqrt(r)^(±1) into m: a radicand already there leaves as a factor r of q
static void add_root(Monomial* m, const Expr* r, bool inverse) {
    PFrac square;
    if (!in_letter(r, &square)) { m->ok = false; return; }
    if (inverse) times_into(&m->q, &square, true);          // 1/sqrt(r) = sqrt(r)/r
    char* text = expr_to_string(r);
    for (int i = 0; i < m->n; i++)
        if (strcmp(m->radicands[i], text) == 0) {           // sqrt(r)² = r
            times_into(&m->q, &square, false);
            free(text); free(m->radicands[i]); pq_free(&m->squares[i]); pq_free(&square);
            m->radicands[i] = m->radicands[--m->n]; m->squares[i] = m->squares[m->n];
            return;
        }
    if (m->n == MAX_ROOTS) { m->ok = false; free(text); pq_free(&square); return; }
    m->radicands[m->n] = text; m->squares[m->n++] = square;
}

static bool has_root_or_function(const Expr* e) {
    switch (e->type) {
        case EXPR_CONST: case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: return false;
        case EXPR_BINOP: return has_root_or_function(e->binop.left) || has_root_or_function(e->binop.right);
        case EXPR_NEG: return has_root_or_function(e->operand);
        default: return true;
    }
}

// whether e is an integer constant, into *k
static bool integer_const(const Expr* e, long* k) {
    if (e->type != EXPR_CONST || mpz_cmp_ui(mpq_denref(e->constant.val), 1) != 0 || !mpz_fits_slong_p(mpq_numref(e->constant.val))) return false;
    *k = mpz_get_si(mpq_numref(e->constant.val));
    return true;
}

static void split(const Expr* e, Monomial* m, bool inverse);

// sqrt(r)^k: r^(k div 2) into q and one root when k is odd
static void split_root_power(const Expr* r, long k, Monomial* m, bool inverse) {
    for (long i = 0; i < labs(k) && m->ok; i++) add_root(m, r, inverse != (k < 0));
}

// e into m: products, quotients and integer powers of rational parts and square roots
static void split(const Expr* e, Monomial* m, bool inverse) {
    long k;
    if (!m->ok) return;
    if (e->type == EXPR_SQRT) { add_root(m, e->fn_arg, inverse); return; }
    if (e->type == EXPR_NEG) { PFrac minus = pq_const_si(-1); times_into(&m->q, &minus, false); pq_free(&minus); split(e->operand, m, inverse); return; }
    if (e->type == EXPR_BINOP && e->binop.op == OP_MUL) { split(e->binop.left, m, inverse); split(e->binop.right, m, inverse); return; }
    if (e->type == EXPR_BINOP && e->binop.op == OP_DIV) { split(e->binop.left, m, inverse); split(e->binop.right, m, !inverse); return; }
    if (e->type == EXPR_BINOP && e->binop.op == OP_POW && e->binop.left->type == EXPR_SQRT && integer_const(e->binop.right, &k)) {
        split_root_power(e->binop.left->fn_arg, k, m, inverse);
        return;
    }
    PFrac r;
    if (has_root_or_function(e) || !in_letter(e, &r)) { m->ok = false; return; }
    times_into(&m->q, &r, inverse);
    pq_free(&r);
}

static void free_monomial(Monomial* m) {
    pq_free(&m->q);
    for (int i = 0; i < m->n; i++) { free(m->radicands[i]); pq_free(&m->squares[i]); }
}

// whether two monomials have the same radicands
static bool same_roots(const Monomial* a, const Monomial* b) {
    if (a->n != b->n) return false;
    for (int i = 0; i < a->n; i++) {
        bool found = false;
        for (int j = 0; j < b->n && !found; j++) found = strcmp(a->radicands[i], b->radicands[j]) == 0;
        if (!found) return false;
    }
    return true;
}

// k² = Π r/Π g_j(t), and k with its sign; false when k² is not a square in Q(t)
static bool root_ratio(const Monomial* m, const WrittenRoots* w, int sign, PFrac* k) {
    PFrac k2 = pq_const_si(1), g;
    bool ok = true;
    for (int i = 0; i < m->n; i++) times_into(&k2, &m->squares[i], false);
    for (int j = 0; j < w->n && ok; j++) {
        ok = in_letter(w->squares[j], &g);
        if (ok) { times_into(&k2, &g, true); pq_free(&g); }
    }
    MPoly top, bottom;
    bool top_ok = ok && mv_sqrt(&k2.num, &top), bottom_ok = top_ok && mv_sqrt(&k2.den, &bottom);
    pq_free(&k2);
    if (!bottom_ok) { if (top_ok) mv_free(&top); return false; }
    PFrac s = pq_const_si(sign);
    PFrac magnitude;
    pq_make(top, bottom, &magnitude);
    *k = pq_mul(&magnitude, &s);
    pq_free(&magnitude); pq_free(&s);
    return true;
}

// Π sqrt(g_j), the integrand's roots
static Expr* written_product(const WrittenRoots* w) {
    Expr* g = expr_copy(w->roots[0]);
    for (int j = 1; j < w->n; j++) g = create_mul(g, expr_copy(w->roots[j]));
    return g;
}

// the terms without elliptic nodes summed as Σ q_i (one product of roots), into *sum and *first; false otherwise
static bool algebraic_sum(const SumTerms* t, PFrac* sum, Monomial* first) {
    bool any = false;
    *sum = pq_const_si(0);
    for (int i = 0; i < t->n; i++) {
        if (expr_has_elliptic(t->term[i])) continue;
        Monomial m = { .q = pq_const_si(t->sign[i]), .n = 0, .ok = true };
        split(t->term[i], &m, false);
        bool fits = m.ok && m.n > 0 && (!any || same_roots(&m, first));
        if (fits) {
            PFrac next = pq_add(sum, &m.q, 1);
            pq_free(sum); *sum = next;
        }
        if (fits && !any) { *first = m; any = true; continue; }
        free_monomial(&m);
        if (!fits) { if (any) free_monomial(first); pq_free(sum); return false; }
    }
    if (!any) pq_free(sum);
    return any;
}

// the elliptic terms at t = tan(A/2)
static Expr* elliptic_terms(const SumTerms* t, const WrittenRoots* w) {
    Expr* out = NULL;
    for (int i = 0; i < t->n; i++) {
        if (!expr_has_elliptic(t->term[i])) continue;
        Expr* e = expr_subst_x(t->term[i], w->tangent);
        if (t->sign[i] < 0) e = create_neg(e);
        out = out ? create_add(out, e) : e;
    }
    return out;
}

Expr* answer_in_written_roots(const Expr* G, const WrittenRoots* w, int sign) {
    SumTerms t = { .n = 0, .ok = true };
    sum_terms_of(G, 1, &t);
    PFrac sum, k;
    Monomial first;
    if (!t.ok || w->n == 0 || !algebraic_sum(&t, &sum, &first)) return NULL;
    bool ok = root_ratio(&first, w, sign, &k);
    free_monomial(&first);
    if (!ok) { pq_free(&sum); return NULL; }
    PFrac S = pq_mul(&sum, &k);
    pq_free(&sum); pq_free(&k);
    Expr* form = pq_is_zero(&S) ? NULL : half_angle_rational(&S, LETTER, w->tangent);
    pq_free(&S);
    if (!form) return NULL;
    Expr* algebraic = create_mul(form, written_product(w)), *rest = elliptic_terms(&t, w);
    return fold_surd_products(rest ? create_add(algebraic, rest) : algebraic);
}
