// A rational answer as one product of powers of the integrand's written factors, as Rubi writes what the derivative
// divides: f = κ·G' for G = Π B_i^(e_i + 1) over some of f = c·Π B_j^e_j's factors gives F = κ·G + C
// ((b + 2c·x)·(a + b·x + c·x²)^13 → (a + b·x + c·x²)^14/14, (a + b·x)^3/x^5 → −(a + b·x)^4/(4·a·x^4)). With S the raised
// factors, κ = c·Π_{j∉S} B_j^e_j / Σ_{i∈S} (e_i + 1)·B_i'·Π_{k∈S, k≠i} B_k must be free of x; (κ·G)' = f is checked
// exactly. The integrand decides it once (answer_product). The form divides by κ's denominator, so it is used only where
// that is known nonzero; otherwise answer_product_condition names it (answercond.c adds it with its special value).
#include "answerrules.h"
#include "answersimp.h"
#include "paramexpr.h"
#include "paramint.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_FACTORS = 6, MAX_COFACTOR_POWER = 4 };

struct AnswerProduct {
    PFrac value;                // κ·G
    Expr* form;                 // printed as Rubi does
    MPoly divisor;              // κ's denominator: the form divides by it
};

// how often p divides by the base b, p divided by it as often
static long times_divided(MPoly* p, const MPoly* b) {
    long times = 0;
    MPoly q;
    while (!mv_is_zero(p) && mv_divexact(p, b, &q)) { mv_free(p); *p = q; times++; }
    return times;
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
    if (!mv_is_const(&p)) return param_expr(pq_from_mp(p));
    Expr* number = create_const_rat(&p.t[0].c);          // a plain number, not a parenthesized fraction node
    mv_free(&p);
    return number;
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

// the integrand's factors with their exponents in f, and the rest c free of x
typedef struct {
    PFrac base[MAX_FACTORS];
    long power[MAX_FACTORS];
    int n;
    PFrac rest;
} Factored;

// coefficient·Π base^power printed as (num·positive powers) / (den·negative powers), the coefficient's sign in front
// and its numbers' denominators moved below (−(a + b·x)^4/(4·a·x^4), not −1/4·(a + b·x)^4/(a·x^4)); only the raised
static Expr* power_form(const PFrac* coefficient, const Factored* f, unsigned raised) {
    bool negative = rat_is_negative(&coefficient->num.t[0].c);
    Rational scale;
    rat_init(&scale);
    MPoly num = integral_scaled(&coefficient->num, &scale), den = mv_scale(&coefficient->den, &scale);
    rat_clear(&scale);
    Expr* top = unless_one(negative ? negated(&num) : mv_copy(&num)), *bottom = unless_one(mv_copy(&den));
    for (int i = 0; i < f->n; i++) {
        if (!(raised >> i & 1)) continue;
        long k = f->power[i] + 1;
        if (k > 0) top = times(top, base_power(&f->base[i], k));
        else bottom = times(bottom, base_power(&f->base[i], k));
    }
    if (!top) top = create_const(1);
    Expr* out = bottom ? create_div(top, bottom) : top;
    mv_free(&num); mv_free(&den);
    return negative ? create_neg(out) : out;
}

// a polynomial in x of degree >= 1, primitive in x, added to f's bases when new
static void add_polynomial(Factored* f, const MPoly* p) {
    if (mv_degree(p, 'x') < 1) return;
    MPoly content = mv_content(p, 'x'), q;
    if (!mv_divexact(p, &content, &q)) q = mv_copy(p);
    mv_free(&content);
    PFrac b = pq_from_mp(q);
    bool known = f->n == MAX_FACTORS;
    for (int i = 0; i < f->n && !known; i++) known = pq_eq(&f->base[i], &b);
    if (known) { pq_free(&b); return; }
    f->base[f->n++] = b;
}

// a written sum's numerator and denominator in x (a + b/x gives a·x + b and x)
static void add_written(Factored* f, const Expr* e) {
    PFrac p;
    const char* why = NULL;
    if (param_has_root(e) || !param_to_pfrac(e, &p, &why)) return;
    add_polynomial(f, &p.num);
    add_polynomial(f, &p.den);
    pq_free(&p);
}

// the integrand's written polynomial factors: the outermost sums (and x), not their partial sums
static void collect_written(Factored* f, const Expr* e, bool in_sum) {
    bool sum = e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB);
    if ((sum && !in_sum) || e->type == EXPR_VAR || e->type == EXPR_POLY || e->type == EXPR_PFRAC) add_written(f, e);
    if (e->type == EXPR_BINOP) { collect_written(f, e->binop.left, sum); collect_written(f, e->binop.right, sum); }
    else if (e->type == EXPR_NEG) collect_written(f, e->operand, in_sum);
}

// each written factor divided by the smaller ones it contains, so they are coprime (P = (d + e·x)·R written whole beside
// d + e·x leaves R); one that becomes a number dropped
static void made_coprime(Factored* f) {
    for (int j = 0; j < f->n; j++)
        for (int i = 0; i < f->n; i++) {
            if (i == j || mv_degree(&f->base[i].num, 'x') > mv_degree(&f->base[j].num, 'x')) continue;
            times_divided(&f->base[j].num, &f->base[i].num);
            if (mv_degree(&f->base[j].num, 'x') > 0) continue;
            pq_free(&f->base[j]);                       // nothing left of it
            f->base[j] = f->base[--f->n];
            j--;
            break;
        }
}

// f as c·Π base^power over the written factors (c free of x); false when another factor is left
static bool factored(const PFrac* f, Factored* out) {
    MPoly num = mv_copy(&f->num), den = mv_copy(&f->den);
    for (int i = 0; i < out->n; i++)
        out->power[i] = times_divided(&num, &out->base[i].num) - times_divided(&den, &out->base[i].num);
    bool whole = mv_degree(&num, 'x') <= 0 && mv_degree(&den, 'x') <= 0;
    if (!whole) { mv_free(&num); mv_free(&den); return false; }
    pq_make(num, den, &out->rest);
    return true;
}

// Σ_{i∈S} (e_i + 1)·B_i'·Π_{k∈S, k≠i} B_k
static PFrac derivative_sum(const Factored* f, unsigned raised) {
    PFrac sum = pq_const_si(0);
    for (int i = 0; i < f->n; i++) {
        if (!(raised >> i & 1)) continue;
        PFrac term = pq_derivative(&f->base[i], 'x'), k = pq_const_si(f->power[i] + 1), t = pq_mul(&term, &k);
        pq_free(&term); pq_free(&k);
        for (int j = 0; j < f->n; j++) {
            if (j == i || !(raised >> j & 1)) continue;
            PFrac next = pq_mul(&t, &f->base[j]);
            pq_free(&t);
            t = next;
        }
        PFrac next = pq_add(&sum, &t, 1);
        pq_free(&sum); pq_free(&t);
        sum = next;
    }
    return sum;
}

// κ for the raised set S (false when it has x, or a factor outside S is not a small whole power)
static bool kappa_for(const Factored* f, unsigned raised, PFrac* kappa) {
    PFrac lhs = pq_copy(&f->rest);
    for (int j = 0; j < f->n; j++) {
        if (raised >> j & 1) { if (f->power[j] == -1) { pq_free(&lhs); return false; } continue; }
        if (f->power[j] < 0 || f->power[j] > MAX_COFACTOR_POWER) { pq_free(&lhs); return false; }
        PFrac p, next;
        pq_pow(&f->base[j], f->power[j], &p);
        next = pq_mul(&lhs, &p);
        pq_free(&lhs); pq_free(&p);
        lhs = next;
    }
    PFrac rhs = derivative_sum(f, raised);
    bool ok = !pq_is_zero(&rhs) && pq_div(&lhs, &rhs, kappa);
    pq_free(&lhs); pq_free(&rhs);
    if (ok && (pq_has_x(kappa) || pq_is_zero(kappa))) { pq_free(kappa); ok = false; }
    return ok;
}

// κ·Π_{i∈S} B_i^(e_i + 1)
static PFrac raised_value(const PFrac* kappa, const Factored* f, unsigned raised) {
    PFrac v = pq_copy(kappa);
    for (int i = 0; i < f->n; i++) {
        if (!(raised >> i & 1)) continue;
        PFrac p, next;
        long k = f->power[i] + 1;
        PFrac b = pq_copy(&f->base[i]), inv;
        if (k < 0) {                                    // B^k = (1/B)^(−k)
            PFrac one = pq_const_si(1);
            pq_div(&one, &b, &inv);
            pq_free(&one); pq_free(&b);
            b = inv;
            k = -k;
        }
        pq_pow(&b, k, &p);
        pq_free(&b);
        next = pq_mul(&v, &p);
        pq_free(&v); pq_free(&p);
        v = next;
    }
    return v;
}

static void free_factored(Factored* f, bool rest) {
    for (int i = 0; i < f->n; i++) pq_free(&f->base[i]);
    if (rest) pq_free(&f->rest);
}

// whether some raised factor is not linear to the first power (∫ (x − 2) stays x²/2 − 2·x, as Rubi expands it)
static bool beyond_first_powers(const Factored* f, unsigned raised) {
    for (int i = 0; i < f->n; i++)
        if (raised >> i & 1 && (f->power[i] != 1 || mv_degree(&f->base[i].num, 'x') > 1)) return true;
    return false;
}

// the first raised set whose κ·G differentiates back to f exactly
static AnswerProduct* product_of(const PFrac* f, const Factored* fs) {
    for (unsigned raised = 1; raised < 1u << fs->n; raised++) {
        PFrac kappa;
        if (!beyond_first_powers(fs, raised) || !kappa_for(fs, raised, &kappa)) continue;
        PFrac value = raised_value(&kappa, fs, raised), d = pq_derivative(&value, 'x');
        bool exact = pq_eq(&d, f);
        pq_free(&d);
        if (!exact) { pq_free(&value); pq_free(&kappa); continue; }
        AnswerProduct* p = malloc(sizeof *p);
        *p = (AnswerProduct){ value, power_form(&kappa, fs, raised), mv_copy(&kappa.den) };
        pq_free(&kappa);
        return p;
    }
    return NULL;
}

// the integrand's product form found afresh (NULL for none)
static AnswerProduct* product_found(const Expr* integrand) {
    PFrac f;
    const char* why = NULL;
    if (param_has_root(integrand) || !param_to_pfrac(integrand, &f, &why)) return NULL;
    Factored fs = { .n = 0 };
    collect_written(&fs, integrand, false);
    made_coprime(&fs);
    AnswerProduct* p = NULL;
    bool whole = fs.n > 0 && factored(&f, &fs);
    if (whole) p = product_of(&f, &fs);
    free_factored(&fs, whole);
    pq_free(&f);
    return p;
}

static void product_free(AnswerProduct* p) {
    if (!p) return;
    pq_free(&p->value);
    free_expr(p->form);
    mv_free(&p->divisor);
    free(p);
}

// the last integrand's answer, by printed text: each case and the condition search ask for the same one
static _Thread_local char* last_text;
static _Thread_local AnswerProduct* last_product;

const AnswerProduct* answer_product(const Expr* integrand) {
    char* text = expr_to_string(integrand);
    if (last_text && strcmp(text, last_text) == 0) { free(text); return last_product; }
    free(last_text);
    product_free(last_product);
    last_text = text;
    last_product = product_found(integrand);
    return last_product;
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

// whether F is the product plus a constant
static bool is_product_answer(const PFrac* F, const AnswerProduct* p) {
    PFrac rest = pq_add(F, &p->value, -1);
    bool constant = !pq_has_x(&rest);
    pq_free(&rest);
    return constant;
}

Expr* answer_as_product(const PFrac* F, const RuleContext* c) {
    const AnswerProduct* p = c->product;
    if (!p || !answer_known_nonzero(&p->divisor, c->nonzero, c->n_nonzero) || !is_product_answer(F, p)) return NULL;
    return expr_copy(p->form);
}

// a rational node in x (a quotient or negation of them too) as the product, when shorter
static Expr* product_node(const Expr* e, const RuleContext* c) {
    PFrac f;
    const char* why = NULL;
    if (param_has_root(e) || !param_to_pfrac(e, &f, &why)) return NULL;
    Expr* t = pq_has_x(&f) ? answer_as_product(&f, c) : NULL;
    int cost = t ? answer_cost(e) : 0, others = t ? answer_other_forms_cost(&f, c) : 0;   // run first: beat the later forms too
    pq_free(&f);
    if (t && answer_cost(t) >= (others < cost ? others : cost)) { free_expr(t); t = NULL; }
    return t;
}

Expr* rule_one_product(const Expr* e, const RuleContext* c) {
    if (!c->product) return NULL;
    bool changed = false;
    Expr* out = answer_map(e, product_node, c, &changed);
    if (!changed) { free_expr(out); return NULL; }
    return out;
}

bool answer_product_condition(const Expr* F, const RuleContext* c, MPoly* divisor) {
    const AnswerProduct* p = c->product;
    PFrac f;
    const char* why = NULL;
    *divisor = mv_zero();
    if (!p || answer_known_nonzero(&p->divisor, c->nonzero, c->n_nonzero)) return false;
    if (param_has_root(F) || !param_to_pfrac(F, &f, &why)) return false;
    bool wanted = is_product_answer(&f, p) && answer_cost(p->form) < answer_cost(F);
    pq_free(&f);
    if (wanted) { mv_free(divisor); *divisor = mv_copy(&p->divisor); }
    return wanted;
}
