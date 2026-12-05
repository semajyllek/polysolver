// ∫ f dx by parts when f = Σ B_k·F(g)^k (k = 0 .. n, n <= MAX_POWER) for one inverse function F with every B_k
// algebraic (square roots and fractional powers allowed) and g in K(x), after the rational split and u = F(L) refuse:
//   ∫ f = G·F(g)^n + ∫ (Σ_{k<n} B_k·F(g)^k − n·G·F'(g)·F(g)^(n−1)),   G = ∫ B_n + C one case with no ln, atan or
// inverse function, the rest (one power lower) through every route, which comes back here. For atan and atanh, C in K
// is chosen when one exists so that the numerator D of 1 ± g² divides that of G + C: x·atan(c·x)² takes G =
// (1 + c²·x²)/(2c²), and G·F' = 1/(2c) leaves no new atan in the rest (pseudo-remainders by D with one multiplier,
// linear in G's numerator and denominator). (a + b·asin(c·x))/(d − c²·d·x²)^(3/2) has G = x/(d·sqrt(d − c²·d·x²))
// and a rest whose roots are proportional, merged by paramratio.c. F is read as a letter; the B_k are read off the
// tree (sums, products, quotients by letter-free trees, integer powers).
// Before that, for atan and atanh, "the derivative divides": f = F'(g)·h(F(g)) with h rational is ∫ h(u) du at
// u = F(g) (1/((1 − a²·x²)·atanh(a·x)²)).
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>

enum { MAX_POWER = 8 };

// whether the letter occurs in e
static bool mentions(const Expr* e, char letter) {
    switch (e->type) {
        case EXPR_PARAM: return e->var_name[0] == letter;
        case EXPR_PFRAC: return mv_degree(&e->pfrac->num, letter) > 0 || mv_degree(&e->pfrac->den, letter) > 0;
        case EXPR_NEG: return mentions(e->operand, letter);
        case EXPR_BINOP: return mentions(e->binop.left, letter) || mentions(e->binop.right, letter);
        case EXPR_LN: return mentions(e->ln_arg, letter);
        case EXPR_ATAN: case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: return mentions(e->fn_arg, letter);
        default: return false;
    }
}

// --- e as a polynomial in the letter: coefficients as trees, NULL for 0 ---

typedef struct {
    Expr* c[MAX_POWER + 1];
    int degree;                 // -1 for 0
} Coeffs;

static void coeffs_free(Coeffs* p) { for (int i = 0; i <= p->degree; i++) if (p->c[i]) free_expr(p->c[i]); }

static Coeffs coeffs_constant(Expr* e) { Coeffs p = { { NULL }, 0 }; p.c[0] = e; return p; }

// a + sign·b (NULLs as 0), both taken
static Expr* tree_add(Expr* a, Expr* b, int sign) {
    if (!b) return a;
    if (!a) return sign > 0 ? b : create_neg(b);
    return sign > 0 ? create_add(a, b) : create_sub(a, b);
}

// a·b (copies), the constant 1 left out
static Expr* tree_mul(const Expr* a, const Expr* b) {
    if (a->type == EXPR_CONST && rat_is_one(&a->constant)) return expr_copy(b);
    if (b->type == EXPR_CONST && rat_is_one(&b->constant)) return expr_copy(a);
    return create_mul(expr_copy(a), expr_copy(b));
}

// p ± q, both taken
static Coeffs coeffs_add(Coeffs p, Coeffs q, int sign) {
    Coeffs s = { { NULL }, p.degree > q.degree ? p.degree : q.degree };
    for (int i = 0; i <= s.degree; i++) s.c[i] = tree_add(i <= p.degree ? p.c[i] : NULL, i <= q.degree ? q.c[i] : NULL, sign);
    return s;
}

// p·q, both freed; false when the degree passes MAX_POWER
static bool coeffs_mul(Coeffs* p, Coeffs* q, Coeffs* out) {
    bool ok = p->degree + q->degree <= MAX_POWER;
    *out = (Coeffs){ { NULL }, ok ? p->degree + q->degree : -1 };
    for (int i = 0; ok && i <= p->degree; i++)
        for (int j = 0; j <= q->degree; j++)
            if (p->c[i] && q->c[j]) out->c[i + j] = tree_add(out->c[i + j], tree_mul(p->c[i], q->c[j]), 1);
    coeffs_free(p); coeffs_free(q);
    return ok;
}

// the exponent of a power node when it is a small non-negative integer, -1 otherwise
static int small_exponent(const Expr* power) {
    const Expr* k = power->binop.right;
    if (k->type != EXPR_CONST || mpz_cmp_ui(mpq_denref(k->constant.val), 1) != 0) return -1;
    const __mpz_struct* n = mpq_numref(k->constant.val);
    return mpz_sgn(n) >= 0 && mpz_cmp_ui(n, MAX_POWER) <= 0 ? (int)mpz_get_si(n) : -1;
}

static bool coeffs_of(const Expr* e, char letter, Coeffs* out);

// p^k into out (p freed)
static bool coeffs_power(Coeffs* p, int k, Coeffs* out) {
    Coeffs acc = coeffs_constant(create_const(1));
    bool ok = true;
    for (int i = 0; ok && i < k; i++) {
        Coeffs base = { { NULL }, p->degree }, next;
        for (int j = 0; j <= p->degree; j++) base.c[j] = p->c[j] ? expr_copy(p->c[j]) : NULL;
        ok = coeffs_mul(&acc, &base, &next);
        acc = next;
    }
    coeffs_free(p);
    *out = acc;
    return ok;
}

// a binary node with the letter in it
static bool coeffs_binop(const Expr* e, char letter, Coeffs* out) {
    Coeffs l, r;
    if (e->binop.op == OP_DIV) {                       // the letter above only
        if (mentions(e->binop.right, letter) || !coeffs_of(e->binop.left, letter, &l)) return false;
        for (int i = 0; i <= l.degree; i++) if (l.c[i]) l.c[i] = create_div(l.c[i], expr_copy(e->binop.right));
        *out = l;
        return true;
    }
    if (e->binop.op == OP_POW) {
        int k = small_exponent(e);
        return k >= 0 && coeffs_of(e->binop.left, letter, &l) && coeffs_power(&l, k, out);
    }
    if (!coeffs_of(e->binop.left, letter, &l)) return false;
    if (!coeffs_of(e->binop.right, letter, &r)) { coeffs_free(&l); return false; }
    if (e->binop.op == OP_MUL) return coeffs_mul(&l, &r, out);
    *out = coeffs_add(l, r, e->binop.op == OP_SUB ? -1 : 1);
    return true;
}

// e as Σ c_k·letter^k; false when the letter sits anywhere else (a denominator, a root, a function)
static bool coeffs_of(const Expr* e, char letter, Coeffs* out) {
    if (!mentions(e, letter)) { *out = coeffs_constant(expr_copy(e)); return true; }
    if (e->type == EXPR_PARAM) { *out = (Coeffs){ { NULL, create_const(1) }, 1 }; return true; }
    if (e->type == EXPR_NEG) {
        if (!coeffs_of(e->operand, letter, out)) return false;
        for (int i = 0; i <= out->degree; i++) if (out->c[i]) out->c[i] = create_neg(out->c[i]);
        return true;
    }
    return e->type == EXPR_BINOP && coeffs_binop(e, letter, out);
}

// c + sign·g²
static PFrac shifted_square(long c, const PFrac* g, int sign) {
    PFrac g2 = pq_mul(g, g), k = pq_const_si(c), out = pq_add(&k, &g2, sign);
    pq_free(&g2); pq_free(&k);
    return out;
}

// --- G = ∫ B_n ---

// whether e is algebraic: no ln, atan, inverse function, exp, sin or cos
static bool algebraic(const Expr* e) {
    return !expr_has_ln(e) && !expr_has_atan(e) && !expr_has_inverse(e) && !expr_has_exp(e) && !expr_has_trig(e);
}

// the pieces of f = Σ B_k·F(g)^k
typedef struct {
    Coeffs b;
    PFrac g;
    const Expr* node;
} Parts;

static void parts_free(Parts* p) { coeffs_free(&p->b); pq_free(&p->g); }

// G = ∫ B_n, its conditions, and for atan and atanh with B_n = G' + κ·F' the extra term κ·F^(n+1)/(n+1)
typedef struct {
    Expr* G;
    Expr* extra;                // NULL for none
    ParamIntegral conditions;   // only nonzero used
    const Expr* node_for_extra; // F(g) as written
} Cofactor;

static void cofactor_free(Cofactor* c) {
    if (c->G) free_expr(c->G);
    if (c->extra) free_expr(c->extra);
    free_param_integral(&c->conditions);
}

// whether e reads as the fraction p
static bool reads_as(const Expr* e, const PFrac* p) {
    PFrac q;
    const char* why = NULL;
    if (!param_to_pfrac(e, &q, &why)) return false;
    bool same = pq_eq(&q, p);
    pq_free(&q);
    return same;
}

// whether e is ln|sqrt(g² ± 1) + g|: asinh(g) (+), and acosh(g) (−) wherever acosh(g) is real (g ≥ 1)
static bool log_form_of(const Expr* e, const Expr* node, const PFrac* g) {
    if (e->type != EXPR_LN || (node->type != EXPR_ASINH && node->type != EXPR_ACOSH)) return false;
    const Expr* sum = e->ln_arg;
    if (sum->type != EXPR_BINOP || sum->binop.op != OP_ADD) return false;
    const Expr* root = sum->binop.left->type == EXPR_SQRT ? sum->binop.left : sum->binop.right;
    const Expr* other = root == sum->binop.left ? sum->binop.right : sum->binop.left;
    PFrac r = shifted_square(node->type == EXPR_ASINH ? 1 : -1, g, 1);
    bool ok = root->type == EXPR_SQRT && reads_as(root->fn_arg, &r) && reads_as(other, g);
    pq_free(&r);
    return ok;
}

// e with every F(g) of the given type and argument (read as a fraction), or its log form, replaced by the letter
static Expr* node_lettered(const Expr* e, const Expr* node, const PFrac* g, char letter) {
    if ((e->type == node->type && reads_as(e->fn_arg, g)) || log_form_of(e, node, g)) {
        char name[2] = { letter, 0 };
        return create_var(name);
    }
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, node_lettered(e->binop.left, node, g, letter), node_lettered(e->binop.right, node, g, letter));
        case EXPR_NEG: return create_neg(node_lettered(e->operand, node, g, letter));
        default: return expr_copy(e);
    }
}

// the answer A of ∫ B_n as G0 + κ·F(g), G0 algebraic and κ in K: c->G = G0, c->extra = κ·F^(n+1)/(n+1); false otherwise
static bool split_on_node(const Expr* answer, const Parts* p, Cofactor* c) {
    char letter = param_spare_letter(answer);
    if (!letter) return false;
    Expr* lettered = node_lettered(answer, p->node, &p->g, letter);
    Coeffs k;
    bool ok = algebraic(lettered) && coeffs_of(lettered, letter, &k);
    free_expr(lettered);
    if (!ok) return false;
    PFrac kappa;
    const char* why = NULL;
    ok = k.degree == 1 && k.c[1] && param_to_pfrac(k.c[1], &kappa, &why);
    if (ok && pq_has_x(&kappa)) { pq_free(&kappa); ok = false; }
    if (ok) {
        PFrac top = pq_const_si(p->b.degree + 1), scaled;
        pq_div(&kappa, &top, &scaled);
        pq_free(&top); pq_free(&kappa);
        c->G = k.c[0] ? expr_copy(k.c[0]) : create_const(0);
        c->extra = create_mul(param_expr(scaled), create_pow(expr_copy(p->node), create_const(p->b.degree + 1)));
    }
    coeffs_free(&k);
    return ok;
}

// G = ∫ B_n as one case: algebraic, or G0 + κ·F(g) (∫ sqrt(1 − c²x²)/x² beside asin(c·x)); false otherwise
static bool cofactor(const Parts* p, const ParamAssumptions* assume, Cofactor* c) {
    if (!integrate_params_generic(p->b.c[p->b.degree], assume, &c->conditions)) return false;
    if (c->conditions.n_cases != 1 || c->conditions.cases[0].n_signs != 0) return false;
    const Expr* answer = c->conditions.cases[0].answer;
    if (algebraic(answer)) { c->G = expr_copy(answer); return true; }
    ExprType t = p->node->type;                        // atan, atanh: limited integration instead (one form)
    return t != EXPR_ATAN && t != EXPR_ATANH && split_on_node(answer, p, c);
}

// the parameter content of p's denominator as conditions (letters split off, radical: answer_nonzero's form)
static void denominator_condition(ParamIntegral* conditions, const PFrac* p) {
    MPoly content = mv_content(&p->den, 'x');
    ParamAnswer a = { 0 };
    if (!mv_is_const(&content)) answer_nonzero(&a, &content);
    for (int i = 0; i < a.n_nonzero; i++) {
        conditions->nonzero = realloc(conditions->nonzero, (size_t)(conditions->n_nonzero + 1) * sizeof(MPoly));
        conditions->nonzero[conditions->n_nonzero++] = mv_copy(&a.nonzero[i]);
    }
    answer_free(&a);
    mv_free(&content);
}


// lc(d)^m·a mod d in x, m = top − deg d + 1 whatever a is (so linear in a); a polynomial of degree <= top
static MPoly pseudo_remainder(const MPoly* a, const MPoly* d, int top) {
    int dd = mv_degree(d, 'x');
    MPoly lead = mv_coeff(d, 'x', dd), r = mv_copy(a);
    for (int k = top; k >= dd; k--) {
        MPoly ck = mv_coeff(&r, 'x', k), scaled = mv_mul(&lead, &r), shifted = mv_times_power(d, 'x', k - dd);
        MPoly cut = mv_mul(&ck, &shifted);
        mv_free(&r);
        r = mv_add(&scaled, &cut, -1);
        mv_free(&ck); mv_free(&scaled); mv_free(&shifted); mv_free(&cut);
    }
    mv_free(&lead);
    return r;
}

// C in K with d | num(G + C) when one exists (and G is not already so), into *c; false otherwise
static bool cancelling_constant(const PFrac* G, const MPoly* d, PFrac* c) {
    int top = mv_degree(&G->num, 'x') > mv_degree(&G->den, 'x') ? mv_degree(&G->num, 'x') : mv_degree(&G->den, 'x');
    if (mv_degree(d, 'x') < 1 || top < mv_degree(d, 'x')) return false;
    MPoly rp = pseudo_remainder(&G->num, d, top), rq = pseudo_remainder(&G->den, d, top);
    int k = mv_degree(&rq, 'x');
    bool ok = !mv_is_zero(&rp) && k >= 0;
    if (ok) {                                          // C = −rp_k/rq_k, then rp + C·rq must vanish
        PFrac top_p = pq_from_mp(mv_coeff(&rp, 'x', k)), top_q = pq_from_mp(mv_coeff(&rq, 'x', k)), ratio, zero = pq_const_si(0);
        ok = pq_div(&top_p, &top_q, &ratio) && !pq_has_x(&ratio);
        if (ok) {
            *c = pq_add(&zero, &ratio, -1);
            PFrac p = pq_from_mp(mv_copy(&rp)), q = pq_from_mp(mv_copy(&rq)), cq = pq_mul(c, &q), sum = pq_add(&p, &cq, 1);
            ok = pq_is_zero(&sum);
            if (!ok) pq_free(c);
            pq_free(&p); pq_free(&q); pq_free(&cq); pq_free(&sum); pq_free(&ratio);
        }
        pq_free(&top_p); pq_free(&top_q); pq_free(&zero);
    }
    mv_free(&rp); mv_free(&rq);
    return ok;
}

// G + C for atan and atanh when a C cancels 1 ± g² (G replaced), G unchanged otherwise
static void with_constant(Expr** G, ExprType type, const PFrac* g) {
    if (type != EXPR_ATAN && type != EXPR_ATANH) return;
    PFrac rational, c;
    const char* why = NULL;
    if (!param_to_pfrac(*G, &rational, &why)) return;
    PFrac h = shifted_square(1, g, type == EXPR_ATAN ? 1 : -1);
    if (cancelling_constant(&rational, &h.num, &c)) {
        PFrac sum = pq_add(&rational, &c, 1);
        free_expr(*G);
        *G = param_expr(sum);
        pq_free(&c);
    }
    pq_free(&h); pq_free(&rational);
}

// --- the rest ---

// F'(g) as an expression: g'/(1 ± g²) for atan and atanh, ±g'/sqrt(...) for the others
static Expr* derivative_expr(ExprType type, const PFrac* g) {
    Expr* dg = param_expr(pq_derivative(g, 'x'));
    switch (type) {
        case EXPR_ATAN: return create_div(dg, param_expr(shifted_square(1, g, 1)));
        case EXPR_ATANH: return create_div(dg, param_expr(shifted_square(1, g, -1)));
        case EXPR_ASIN: return create_div(dg, create_sqrt(param_expr(shifted_square(1, g, -1))));
        case EXPR_ACOS: return create_neg(create_div(dg, create_sqrt(param_expr(shifted_square(1, g, -1)))));
        case EXPR_ASINH: return create_div(dg, create_sqrt(param_expr(shifted_square(1, g, 1))));
        default: return create_div(dg, create_sqrt(param_expr(shifted_square(-1, g, 1))));   // acosh: g² − 1
    }
}

// B_n rational, F atan or atanh: B_n = G' + κ·F'(g) with G rational and κ in K (limited integration), the extra term
// κ·F^(n+1)/(n+1); false otherwise
static bool limited_cofactor(const Expr* b, ExprType type, const PFrac* g, int n, Cofactor* c) {
    if (type != EXPR_ATAN && type != EXPR_ATANH) return false;
    PFrac f, eta, rational, kappa, dg = pq_derivative(g, 'x'), h = shifted_square(1, g, type == EXPR_ATAN ? 1 : -1);
    const char* why = NULL;
    bool ok = pq_div(&dg, &h, &eta);
    pq_free(&dg); pq_free(&h);
    if (!ok) return false;
    ok = param_to_pfrac(b, &f, &why);
    if (ok) { ok = !limited_integral(&(LimitedProblem){ &f, &eta, b }, &rational, &kappa); pq_free(&f); }
    pq_free(&eta);
    if (!ok) return false;
    denominator_condition(&c->conditions, &rational);
    denominator_condition(&c->conditions, &kappa);
    c->G = param_expr(rational);
    if (pq_is_zero(&kappa)) { pq_free(&kappa); return true; }
    PFrac top = pq_const_si(n + 1), scaled;
    pq_div(&kappa, &top, &scaled);
    pq_free(&top); pq_free(&kappa);
    c->extra = create_mul(param_expr(scaled), create_pow(expr_copy(c->node_for_extra), create_const(n + 1)));
    return true;
}


// F(g)^k (a copy of the node), NULL for k = 0
static Expr* node_power(const Expr* node, int k) {
    if (k == 0) return NULL;
    return k == 1 ? expr_copy(node) : create_pow(expr_copy(node), create_const(k));
}

// c·F^k (c taken, NULL for 0)
static Expr* times_power(Expr* c, const Expr* node, int k) {
    Expr* power = node_power(node, k);
    return !c || !power ? c : create_mul(c, power);
}

// f read as Σ B_k·F(g)^k with g rational and B_n ≠ 0; false otherwise
static bool parts_of(const Expr* e, Parts* p) {
    const Expr* node = param_single_inverse(e);
    char letter = node ? param_spare_letter(e) : 0, name[2] = { letter, 0 };
    if (!letter) return false;
    char* text = expr_to_string(node);
    Expr* lettered = param_with_letter(e, text, name);
    free(text);
    const char* why = NULL;
    bool ok = coeffs_of(lettered, letter, &p->b);
    free_expr(lettered);
    if (ok && (p->b.degree < 1 || !p->b.c[p->b.degree])) { coeffs_free(&p->b); ok = false; }
    if (ok && !param_to_pfrac(node->fn_arg, &p->g, &why)) { coeffs_free(&p->b); ok = false; }
    p->node = node;
    return ok;
}

// Σ_{k<n} B_k·F^k − n·G·F'·F^(n−1), NULL for 0
static Expr* rest_of(const Parts* p, const Expr* G) {
    int n = p->b.degree;
    Expr* rest = NULL;
    for (int k = 0; k < n; k++) if (p->b.c[k]) rest = tree_add(rest, times_power(expr_copy(p->b.c[k]), p->node, k), 1);
    Expr* term = create_mul(expr_copy(G), derivative_expr(p->node->type, &p->g));
    if (n > 1) term = create_mul(create_const(n), times_power(term, p->node, n - 1));
    return tree_add(rest, term, -1);
}

// out = ∫ rest, then G·F(g)^n (and the extra term) added to every case
static bool assembled(const Parts* p, const Cofactor* c, const ParamAssumptions* assume, ParamIntegral* out) {
    Expr* rest = rest_of(p, c->G);
    bool ok = integrate_params_generic(rest, assume, out);
    free_expr(rest);
    for (int i = 0; ok && i < out->n_cases; i++) {
        Expr* front = times_power(expr_copy(c->G), p->node, p->b.degree);
        if (c->extra) front = create_add(front, expr_copy(c->extra));
        out->cases[i].answer = create_add(front, out->cases[i].answer);
    }
    return ok;
}

// p's conditions added to out's (copied, unless there)
static void conditions_added(ParamIntegral* out, const ParamIntegral* from) {
    for (int i = 0; i < from->n_nonzero; i++) {
        bool known = false;
        for (int j = 0; j < out->n_nonzero && !known; j++) known = mv_eq(&out->nonzero[j], &from->nonzero[i]);
        if (known) continue;
        out->nonzero = realloc(out->nonzero, (size_t)(out->n_nonzero + 1) * sizeof(MPoly));
        out->nonzero[out->n_nonzero++] = mv_copy(&from->nonzero[i]);
    }
}

// --- the derivative divides ---

// f = F'(g)·h(F(g)) for atan or atanh with h rational: ∫ h(u) du, u = F(g) put back; false otherwise
static bool derivative_divides(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    const Expr* node = param_single_inverse(e);
    if (!node || (node->type != EXPR_ATAN && node->type != EXPR_ATANH)) return false;
    char letter = param_spare_letter(e), name[2] = { letter, 0 };
    PFrac g, h;
    const char* why = NULL;
    if (!letter || !param_to_pfrac(node->fn_arg, &g, &why)) return false;
    char* text = expr_to_string(node);
    Expr* quotient = create_div(param_with_letter(e, text, name), derivative_expr(node->type, &g));
    free(text); pq_free(&g);
    bool ok = param_to_pfrac(quotient, &h, &why);
    free_expr(quotient);
    if (!ok) return false;
    ok = !pq_has_x(&h);                                // h(u) alone
    MPoly x = mv_var('x');
    Expr* in_h = param_expr(h), *in_u = ok ? param_substitute(in_h, letter, &x) : NULL;   // h(x)
    free_expr(in_h);
    mv_free(&x);
    ok = ok && integrate_params_generic(in_u, assume, out);
    if (in_u) free_expr(in_u);
    for (int i = 0; ok && i < out->n_cases; i++) {
        Expr* back = param_subst_x(out->cases[i].answer, node);
        free_expr(out->cases[i].answer);
        out->cases[i].answer = back;
    }
    return ok;
}

// whether F(g) = 0: g = 0 and F one of atan, atanh, asin, asinh
static bool vanishing_node(const Parts* p) {
    ExprType t = p->node->type;
    return pq_is_zero(&p->g) && (t == EXPR_ATAN || t == EXPR_ATANH || t == EXPR_ASIN || t == EXPR_ASINH);
}

// ∫ f by parts, one power at a time
static bool by_powers(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    Parts p;
    if (!parts_of(e, &p)) return false;
    if (vanishing_node(&p)) {                          // F(0) = 0 (a special value): f = B_0
        Expr* b0 = p.b.c[0] ? expr_copy(p.b.c[0]) : create_const(0);
        bool done = integrate_params_generic(b0, assume, out);
        free_expr(b0); parts_free(&p);
        if (!done) { free_param_integral(out); *out = (ParamIntegral){ 0 }; }
        return done;
    }
    Cofactor c = { NULL, NULL, { 0 }, p.node };
    bool ok = cofactor(&p, assume, &c);                // ∫ B_n algebraic (or G0 + κ·F), else B_n = G' + κ·F'
    if (!ok) { cofactor_free(&c); c = (Cofactor){ NULL, NULL, { 0 }, p.node }; ok = limited_cofactor(p.b.c[p.b.degree], p.node->type, &p.g, p.b.degree, &c); }
    if (ok) with_constant(&c.G, p.node->type, &p.g);
    ok = ok && assembled(&p, &c, assume, out);
    if (ok) conditions_added(out, &c.conditions);
    cofactor_free(&c);
    if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; }
    parts_free(&p);
    return ok;
}

// F's radicand R (1 − g², 1 + g², g² − 1) for asin, acos, asinh, acosh; false for atan and atanh
static bool radicand_of(const Expr* node, PFrac* r) {
    PFrac g;
    const char* why = NULL;
    ExprType t = node->type;
    if (t == EXPR_ATAN || t == EXPR_ATANH || !param_to_pfrac(node->fn_arg, &g, &why)) return false;
    *r = t == EXPR_ASINH ? shifted_square(1, &g, 1) : t == EXPR_ACOSH ? shifted_square(-1, &g, 1) : shifted_square(1, &g, -1);
    pq_free(&g);
    return true;
}

// ∫ f with roots proportional to F's radicand merged onto it ((d − c²·d·x²)^(3/2) beside asin(c·x)), by parts
static bool merged_by_powers(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    const Expr* node = param_single_inverse(e);
    PFrac r;
    if (!node || !radicand_of(node, &r)) return false;
    ParamMerge m = { NULL, NULL };
    bool ok = param_merge_onto(e, &r, &m);
    pq_free(&r);
    ok = ok && by_powers(m.rewritten, assume, out);
    if (ok) param_merge_apply(&m, out);
    param_merge_free(&m);
    return ok;
}

bool param_inverse_algebraic_parts(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    if (derivative_divides(e, assume, out)) return true;
    free_param_integral(out);
    *out = (ParamIntegral){ 0 };
    if (by_powers(e, assume, out)) return true;
    free_param_integral(out);
    *out = (ParamIntegral){ 0 };
    return merged_by_powers(e, assume, out);
}
