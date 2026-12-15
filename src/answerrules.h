#ifndef ANSWERRULES_H
#define ANSWERRULES_H

// The rules of --simplify (answerrules.c, answertrig.c): each returns the whole answer rewritten, or NULL when it
// changes nothing. A rule only applies identities; the driver keeps the result when it is shorter and checks it.
#include "expression.h"
#include "pfrac.h"
#include "paramint.h"

enum { MAX_BASES = 8 };

typedef struct AnswerProduct AnswerProduct;    // the answer as one product of the integrand's factors (answerpower.c)

// what the integrand suggests: its linear factors in x (primitive), Rubi's bases for polynomial parts; and the
// conditions p ≠ 0 the answer holds under (a form may divide by them)
typedef struct {
    PFrac bases[MAX_BASES];
    int n_bases;
    const MPoly* nonzero;
    int n_nonzero;
    const AnswerProduct* product;   // NULL unless the integrand is κ·G' for G a product of its factors' powers
    const MPoly* divisors;          // the factors a coefficient is tried for first (rule_factored: the bases' determinants)
    int n_divisors;
    const ParamSign* signs;         // the case's signs (rule_known_squares)
    int n_signs;
} RuleContext;

RuleContext rule_context(const Expr* integrand);
void        free_rule_context(RuleContext* c);

Expr* rule_constants(const Expr* e, const RuleContext* c);      // additive constants dropped, ln|c·u| → ln|u|
Expr* rule_products(const Expr* e, const RuleContext* c);       // rational factors joined and folded into roots
Expr* rule_parameter_roots(const Expr* e, const RuleContext* c);   // the same for roots of the parameters (−c − d)/sqrt(c + d)
Expr* rule_linear_bases(const Expr* e, const RuleContext* c);   // polynomials in powers of a linear base
Expr* rule_half_angles(const Expr* e, const RuleContext* c);    // rational functions of tan(H/2) in sin H, cos H
bool  has_half_tangent(const Expr* e);                          // whether e's first tan(u) has a 2u printed shorter than u
Expr* rule_factored(const Expr* e, const RuleContext* c);       // fractions as products of squarefree powers

Expr* rule_join_rational(const Expr* e, const RuleContext* c);  // a sum's rational terms joined, then written shortest
Expr* rule_log_roots(const Expr* e, const RuleContext* c);      // (roots/sqrt(Q))·ln|sqrt(Q) + w| → ln|roots + w|
Expr* rule_join_nodes(const Expr* e, const RuleContext* c);     // like ln/atan terms joined, coefficients summed (answeratoms.c)
Expr* rule_one_product(const Expr* e, const RuleContext* c);    // a fraction as κ·Π B_i^k_i of the integrand's factors
Expr* rule_one_function(const Expr* e, const RuleContext* c);  // every x in one function H: the rules in u = H (answerfunc.c)
Expr* rule_known_squares(const Expr* e, const RuleContext* c);  // sqrt(g²·R) → ±g·sqrt(R), g's sign the case's (answersquares.c)

// shared helpers
Expr* answer_factored(const PFrac* f);                          // f as a product of squarefree powers (NULL: no change)
Expr* answer_factored_by(const PFrac* f, const RuleContext* c); // the same with c's divisors taken out first
void  answer_collect_bases(RuleContext* c, const Expr* e);     // e's linear factors in x added to c's bases
Expr* answer_in_powers(const PFrac* f, const PFrac* base);      // f = Σ c_k·L^k (NULL unless its x-denominator is L^m)
Expr* half_angle_rational(const PFrac* r, char letter, const Expr* tangent);   // r(tangent = tan(H/2)) in sin H, cos H (NULL: too large)
const AnswerProduct* answer_product(const Expr* integrand);    // the integrand's product form (NULL for none; kept, not freed)
Expr* answer_as_product(const PFrac* f, const RuleContext* c);   // f as the product (+ constant), its divisor known nonzero
// the divisor (κ's denominator) the shorter product form of the rational answer F would need: false for none
bool  answer_product_condition(const Expr* F, const RuleContext* c, MPoly* divisor);
int   answer_other_forms_cost(const PFrac* f, const RuleContext* c);   // the cost of f's shortest form but the product
bool  answer_slope_known(const PFrac* base, const RuleContext* c);   // the base's x coefficient a number or known nonzero
bool  answer_known_nonzero(const MPoly* p, const MPoly* nonzero, int n);   // p ≠ 0 wherever every condition is
bool  answer_has_x(const Expr* e);                              // whether e depends on x
bool  answer_is_plain(const Expr* e);                           // no function, root or fractional power
Expr* answer_map(const Expr* e, Expr* (*node)(const Expr* rebuilt, const RuleContext* c), const RuleContext* c, bool* changed);

#endif
