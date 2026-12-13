#ifndef ANSWERRULES_H
#define ANSWERRULES_H

// The rules of --simplify (answerrules.c, answertrig.c): each returns the whole answer rewritten, or NULL when it
// changes nothing. A rule only applies identities; the driver keeps the result when it is shorter and checks it.
#include "expression.h"
#include "pfrac.h"

enum { MAX_BASES = 8 };

// what the integrand suggests: its linear factors in x (primitive), Rubi's bases for polynomial parts
typedef struct {
    PFrac bases[MAX_BASES];
    int n_bases;
} RuleContext;

RuleContext rule_context(const Expr* integrand);
void        free_rule_context(RuleContext* c);

Expr* rule_constants(const Expr* e, const RuleContext* c);      // additive constants dropped, ln|c·u| → ln|u|
Expr* rule_products(const Expr* e, const RuleContext* c);       // rational factors joined and folded into roots
Expr* rule_linear_bases(const Expr* e, const RuleContext* c);   // polynomials in powers of a linear base
Expr* rule_half_angles(const Expr* e, const RuleContext* c);    // rational functions of tan(H/2) in sin H, cos H
bool  has_half_tangent(const Expr* e);                          // whether e's first tan(u) has a 2u printed shorter than u
Expr* rule_factored(const Expr* e, const RuleContext* c);       // fractions as products of squarefree powers

Expr* rule_join_rational(const Expr* e, const RuleContext* c);  // a sum's rational terms joined, then written shortest
Expr* rule_log_roots(const Expr* e, const RuleContext* c);      // (roots/sqrt(Q))·ln|sqrt(Q) + w| → ln|roots + w|
Expr* rule_join_nodes(const Expr* e, const RuleContext* c);     // like ln/atan terms joined, coefficients summed (answeratoms.c)

// shared helpers
Expr* answer_factored(const PFrac* f);                          // f as a product of squarefree powers (NULL: no change)
Expr* answer_in_powers(const PFrac* f, const PFrac* base);      // f = Σ c_k·L^k (NULL unless its x-denominator is L^m)
Expr* half_angle_rational(const PFrac* r, char letter, const Expr* tangent);   // r(tangent = tan(H/2)) in sin H, cos H (NULL: too large)
bool  answer_has_x(const Expr* e);                              // whether e depends on x
bool  answer_is_plain(const Expr* e);                           // no function, root or fractional power
Expr* answer_map(const Expr* e, Expr* (*node)(const Expr* rebuilt, const RuleContext* c), const RuleContext* c, bool* changed);

#endif
