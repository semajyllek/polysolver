// Letters' squares out of roots where the case decides their sign (answerrules.h): sqrt(g²·R) = |g|·sqrt(R) for any
// real R (principal roots), and |g| = ±g when g is a product of the case's sign keys (or a number) to powers. Only
// radicands free of x: their square part is taken over the letters alone (mv_square_part).
#include "answerrules.h"
#include "paramexpr.h"

// the sign of g from the case's signs: each key divided out as often as it divides, a number left; 0 when unknown
static int case_sign_of(const MPoly* g, const RuleContext* c) {
    MPoly rest = mv_copy(g), q;
    int sign = 1;
    for (int i = 0; i < c->n_signs && !mv_is_const(&rest); i++)
        while (!mv_is_const(&rest) && mv_divexact(&rest, &c->signs[i].poly, &q)) { mv_free(&rest); rest = q; sign *= c->signs[i].sign; }
    if (!mv_is_const(&rest) || mv_is_zero(&rest)) { mv_free(&rest); return 0; }
    if (rat_is_negative(&rest.t[0].c)) sign = -sign;
    mv_free(&rest);
    return sign;
}

// R = k²·R' with k > 0 a number (R's content's squares out): k into *k, R' returned (R taken)
static PFrac number_squares_out(PFrac r, PFrac* k) {
    Rational unit, abs, kk;
    rat_init(&unit); rat_init(&abs); rat_init(&kk);
    MPoly prim = mv_primitive(&r.num, &unit);
    mv_free(&prim);
    rat_abs(&abs, &unit);
    mpz_t m;
    mpz_init(m);
    rat_square_part(&abs, &kk, m);                     // |unit| = kk²·m (over unit's denominator, as sqrt(p/q) = sqrt(p·q)/q)
    *k = pq_from_mp(mv_const(&kk));
    PFrac k2 = pq_mul(k, k), out;
    pq_div(&r, &k2, &out);
    pq_free(&r); pq_free(&k2);
    rat_clear(&unit); rat_clear(&abs); rat_clear(&kk); mpz_clear(m);
    return out;
}

// ±g·k·sqrt(R) for a root sqrt(g²·k²·R) of an x-free fraction (k a number); NULL when g is 1 or of unknown sign
static Expr* known_square_node(const Expr* e, const RuleContext* c) {
    PFrac r, g, g2, rest, k;
    const char* why = NULL;
    if (e->type != EXPR_SQRT || param_has_root(e->fn_arg) || !param_to_pfrac(e->fn_arg, &r, &why)) return NULL;
    if (pq_has_x(&r)) { pq_free(&r); return NULL; }
    g = pq_square_part(&r);
    int sign = pq_has_params(&g) ? case_sign_of(&g.num, c) * case_sign_of(&g.den, c) : 0;
    if (!sign) { pq_free(&r); pq_free(&g); return NULL; }
    g2 = pq_mul(&g, &g);
    pq_div(&r, &g2, &rest);
    rest = number_squares_out(rest, &k);
    PFrac gk = pq_mul(&g, &k), zero = pq_const_si(0), signed_g = sign > 0 ? pq_copy(&gk) : pq_add(&zero, &gk, -1);
    Expr* out = create_mul(param_expr(signed_g), create_sqrt(param_expr(rest)));
    pq_free(&r); pq_free(&g); pq_free(&g2); pq_free(&zero); pq_free(&k); pq_free(&gk);
    return out;
}

Expr* rule_known_squares(const Expr* e, const RuleContext* c) {
    if (!c->n_signs) return NULL;
    bool changed = false;
    Expr* out = answer_map(e, known_square_node, c, &changed);
    if (!changed) { free_expr(out); return NULL; }
    return out;
}
