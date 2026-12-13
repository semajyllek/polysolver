// A rational answer as one product of powers of two linear bases, as Rubi writes ∫ L1^m·L2^n with m + n = −2:
// F' = κ·L1^α·L2^β with α + β = −2 gives F = κ/((α + 1)·Δ)·L1^(α+1)·L2^(β+1) + C, Δ = q1·p2 − q2·p1 for
// L = p + q·x ((a + b·x)^3/x^5 → −(a + b·x)^4/(4·a·x^4)). F minus the product is checked free of x exactly. The form
// divides by Δ, so it is used only where Δ ≠ 0 is known (a number, or a product of the domain's conditions);
// otherwise answer_two_bases_condition names the Δ a condition would need (answersimp.c adds it with its special value).
#include "answerrules.h"
#include "answersimp.h"
#include "paramexpr.h"
#include "paramint.h"
#include <stdlib.h>

// how often p divides by the base b (degree 1 in x), p divided by it as often
static long times_divided(MPoly* p, const MPoly* b) {
    long times = 0;
    MPoly q;
    while (!mv_is_zero(p) && mv_divexact(p, b, &q)) { mv_free(p); *p = q; times++; }
    return times;
}

// q1·p2 − q2·p1 for L1 = p1 + q1·x and L2 = p2 + q2·x
static MPoly determinant(const MPoly* l1, const MPoly* l2) {
    MPoly p1 = mv_coeff(l1, 'x', 0), q1 = mv_coeff(l1, 'x', 1), p2 = mv_coeff(l2, 'x', 0), q2 = mv_coeff(l2, 'x', 1);
    MPoly a = mv_mul(&q1, &p2), b = mv_mul(&q2, &p1), d = mv_add(&a, &b, -1);
    mv_free(&p1); mv_free(&q1); mv_free(&p2); mv_free(&q2); mv_free(&a); mv_free(&b);
    return d;
}

// base^|k| (NULL for k = 0)
static Expr* base_power(const PFrac* base, long k) {
    if (k == 0) return NULL;
    Expr* b = param_expr(pq_copy(base));
    return labs(k) == 1 ? b : create_pow(b, create_const(labs(k)));
}

static Expr* times(Expr* a, Expr* b) { return !a ? b : !b ? a : create_mul(a, b); }

// −p
static MPoly negated(const MPoly* p) {
    MPoly minus = mv_const_si(-1), out = mv_mul(p, &minus);
    mv_free(&minus);
    return out;
}

// p as an expression, NULL for 1
static Expr* unless_one(MPoly p) {
    MPoly one = mv_const_si(1);
    bool is_one = mv_eq(&p, &one);
    mv_free(&one);
    if (is_one) { mv_free(&p); return NULL; }
    return param_expr(pq_from_mp(p));
}

// p times the lcm of its coefficients' denominators (into *scale)
static MPoly integral_scaled(const MPoly* p, Rational* scale) {
    mpz_t l;
    mpz_init_set_ui(l, 1);
    for (int i = 0; i < p->n; i++) mpz_lcm(l, l, mpq_denref(p->t[i].c.val));
    mpq_set_z(scale->val, l);
    mpz_clear(l);
    return mv_scale(p, scale);
}

// coefficient·L1^k1·L2^k2 printed as (num·positive powers) / (den·negative powers), the coefficient's sign in front
// and its numbers' denominators moved below (−(a + b·x)^4/(4·a·x^4), not −1/4·(a + b·x)^4/(a·x^4))
static Expr* power_form(const PFrac* coefficient, const PFrac* l1, long k1, const PFrac* l2, long k2) {
    bool negative = rat_is_negative(&coefficient->num.t[0].c);
    Rational scale;
    rat_init(&scale);
    MPoly num = integral_scaled(&coefficient->num, &scale), den = mv_scale(&coefficient->den, &scale);
    rat_clear(&scale);
    Expr* top = times(unless_one(negative ? negated(&num) : mv_copy(&num)),
                      times(base_power(l1, k1 > 0 ? k1 : 0), base_power(l2, k2 > 0 ? k2 : 0)));
    if (!top) top = create_const(1);
    Expr* bottom = times(unless_one(mv_copy(&den)), times(base_power(l1, k1 < 0 ? k1 : 0), base_power(l2, k2 < 0 ? k2 : 0)));
    Expr* out = bottom ? create_div(top, bottom) : top;
    mv_free(&num); mv_free(&den);
    return negative ? create_neg(out) : out;
}

// F as the product of powers of l1 and l2 plus a constant, with Δ in *det; NULL when F is not of that form
static Expr* two_bases(const PFrac* F, const PFrac* l1, const PFrac* l2, MPoly* det) {
    PFrac d = pq_derivative(F, 'x');
    long a = times_divided(&d.num, &l1->num) - times_divided(&d.den, &l1->num);
    long b = times_divided(&d.num, &l2->num) - times_divided(&d.den, &l2->num);
    bool shape = a + b == -2 && a != -1 && a != 0 && b != 0 && mv_degree(&d.num, 'x') <= 0 && mv_degree(&d.den, 'x') <= 0;
    *det = shape ? determinant(&l1->num, &l2->num) : mv_zero();
    Expr* out = NULL;
    if (shape && !mv_is_zero(det)) {
        MPoly scale = mv_const_si(a + 1), dd = mv_mul(&d.den, det), den = mv_mul(&dd, &scale);
        PFrac coefficient, g1, g2, product, form, rest;
        mv_free(&scale); mv_free(&dd);
        pq_make(mv_copy(&d.num), den, &coefficient);       // κ/((α + 1)·Δ)
        bool p1 = pq_pow(l1, a + 1, &g1), p2 = pq_pow(l2, b + 1, &g2);
        if (p1 && p2) {
            product = pq_mul(&g1, &g2);
            form = pq_mul(&coefficient, &product);
            rest = pq_add(F, &form, -1);
            if (!pq_has_x(&rest)) out = power_form(&coefficient, l1, a + 1, l2, b + 1);   // F − form is a constant
            pq_free(&product); pq_free(&form); pq_free(&rest);
        }
        if (p1) pq_free(&g1);
        if (p2) pq_free(&g2);
        pq_free(&coefficient);
    }
    pq_free(&d);
    if (!out) { mv_free(det); *det = mv_zero(); }
    return out;
}

// the exponents of two of c's bases in f (the rest free of x) into *a, *b; false unless exactly two occur
static bool two_base_exponents(const PFrac* f, const RuleContext* c, long* a, long* b) {
    MPoly num = mv_copy(&f->num), den = mv_copy(&f->den);
    int found = 0;
    for (int i = 0; i < c->n_bases; i++) {
        long k = times_divided(&num, &c->bases[i].num) - times_divided(&den, &c->bases[i].num);
        if (k == 0) continue;
        if (found < 2) *(found == 0 ? a : b) = k;
        found++;
    }
    bool shape = found == 2 && mv_degree(&num, 'x') <= 0 && mv_degree(&den, 'x') <= 0;
    mv_free(&num); mv_free(&den);
    return shape;
}

bool answer_two_base_integrand(const Expr* integrand, const RuleContext* c) {
    PFrac f;
    const char* why = NULL;
    if (c->n_bases < 2 || param_has_root(integrand) || !param_to_pfrac(integrand, &f, &why)) return false;
    long a = 0, b = 0;
    bool shape = two_base_exponents(&f, c, &a, &b) && a + b == -2;
    pq_free(&f);
    return shape;
}

bool answer_known_nonzero(const MPoly* p, const MPoly* nonzero, int n) {
    if (mv_is_zero(p)) return false;
    MPoly g = mv_copy(p);
    for (int i = 0; i < n && !mv_is_const(&g); i++) {
        for (;;) {                                      // every factor g shares with a condition divided out
            MPoly h = mv_gcd(&g, &nonzero[i]), q;
            bool done = mv_is_const(&h) || !mv_divexact(&g, &h, &q);
            mv_free(&h);
            if (done) break;
            mv_free(&g);
            g = q;
        }
    }
    bool known = mv_is_const(&g);
    mv_free(&g);
    return known;
}

Expr* answer_two_bases(const PFrac* F, const RuleContext* c) {
    if (!c->two_bases) return NULL;                     // F' = f must be of the shape
    Expr* best = NULL;
    int cost = 0;
    for (int i = 0; i < c->n_bases; i++)
        for (int j = i + 1; j < c->n_bases; j++) {
            MPoly det;
            Expr* t = two_bases(F, &c->bases[i], &c->bases[j], &det);
            bool known = t && answer_known_nonzero(&det, c->nonzero, c->n_nonzero);
            mv_free(&det);
            if (!known) { if (t) free_expr(t); continue; }
            int k = answer_cost(t);
            if (!best || k < cost) { if (best) free_expr(best); best = t; cost = k; }
            else free_expr(t);
        }
    return best;
}

// a rational node in x (a quotient or negation of them too) as the product, when shorter
static Expr* two_base_node(const Expr* e, const RuleContext* c) {
    PFrac f;
    const char* why = NULL;
    if (param_has_root(e) || !param_to_pfrac(e, &f, &why)) return NULL;
    Expr* t = pq_has_x(&f) ? answer_two_bases(&f, c) : NULL;
    pq_free(&f);
    if (t && answer_cost(t) >= answer_cost(e)) { free_expr(t); t = NULL; }
    return t;
}

Expr* rule_two_bases(const Expr* e, const RuleContext* c) {
    if (!c->two_bases) return NULL;
    bool changed = false;
    Expr* out = answer_map(e, two_base_node, c, &changed);
    if (!changed) { free_expr(out); return NULL; }
    return out;
}

bool answer_two_bases_condition(const Expr* F, const RuleContext* c, MPoly* det) {
    PFrac f;
    const char* why = NULL;
    *det = mv_zero();
    if (!c->two_bases || param_has_root(F) || !param_to_pfrac(F, &f, &why)) return false;
    int cost = answer_cost(F);
    for (int i = 0; i < c->n_bases && mv_is_zero(det); i++)
        for (int j = i + 1; j < c->n_bases && mv_is_zero(det); j++) {
            MPoly d;
            Expr* t = two_bases(&f, &c->bases[i], &c->bases[j], &d);
            bool wanted = t && !answer_known_nonzero(&d, c->nonzero, c->n_nonzero) && answer_cost(t) < cost;
            if (t) free_expr(t);
            if (wanted) { mv_free(det); *det = d; } else mv_free(&d);
        }
    pq_free(&f);
    return !mv_is_zero(det);
}
