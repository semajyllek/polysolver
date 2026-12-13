// The half-angle rule of --simplify: answers through t = tan(H/2) (paramsubst.c's tan(H/2) route) written back in
// sin H and cos H, as Rubi writes them. A part of the answer that is a rational function R(t) (t the only place x
// appears) becomes, with t = sin H/(1 + cos H) (wherever cos(H/2) ≠ 0):
//   R = N(t)/D(t) = Σ n_k·s^k·(1 + c)^(m−k) / Σ d_k·s^k·(1 + c)^(m−k),   s² = 1 − c²   →   (A_n + s·B_n)/(A_d + s·B_d)
// then the denominator rationalized by its conjugate, (P(c) + s·Q(c))/E(c), and the common gcd cancelled:
//   −2(t³ + t)/(f·(t² − 1)²)  →  −sin H/(f·cos² H)
// Polynomials in c use the x slot (x appears only inside tan(H/2), replaced by the letter t first); s is that letter.
#include "answerrules.h"
#include "answersimp.h"
#include "paramexpr.h"
#include "paramint.h"
#include <stdlib.h>
#include <string.h>

// the tangent being rewritten: u = H/2, its letter, and H
typedef struct {
    const Expr* u;
    char letter;
    Expr* h;                    // 2u
    const Expr* tangent;        // tan(u)
    const Expr* root;           // the whole answer being rewritten (NULL: forms measured alone)
    int* root_leaves;           // its size, measured when first needed
    const CostFrame* frame;     // where the form being built goes
} Half;

// whether e is sin(u)/cos(u) for one u; *u set to it
static bool tan_node(const Expr* e, const Expr** u) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_DIV) return false;
    const Expr *l = e->binop.left, *r = e->binop.right;
    if (l->type != EXPR_SIN || r->type != EXPR_COS) return false;
    char *a = expr_to_string(l->fn_arg), *b = expr_to_string(r->fn_arg);
    bool same = strcmp(a, b) == 0;
    free(a); free(b);
    *u = l->fn_arg;
    return same;
}

// the first tan(u) in e
static const Expr* first_tan(const Expr* e) {
    const Expr* u;
    if (tan_node(e, &u)) return u;
    const Expr* found = NULL;
    switch (e->type) {
        case EXPR_BINOP: found = first_tan(e->binop.left); return found ? found : first_tan(e->binop.right);
        case EXPR_NEG: return first_tan(e->operand);
        case EXPR_LN: return first_tan(e->ln_arg);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return first_tan(e->fn_arg);
        default: return NULL;
    }
}

static bool same_text(const Expr* a, const Expr* b) {
    char *s = expr_to_string(a), *t = expr_to_string(b);
    bool same = strcmp(s, t) == 0;
    free(s); free(t);
    return same;
}

// e with every tan(u) replaced by the letter
static Expr* lettered(const Expr* e, const Half* h) {
    const Expr* u;
    if (tan_node(e, &u) && same_text(u, h->u)) { char name[2] = { h->letter, 0 }; return create_var(name); }
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, lettered(e->binop.left, h), lettered(e->binop.right, h));
        case EXPR_NEG: return create_neg(lettered(e->operand, h));
        case EXPR_LN: return create_ln(lettered(e->ln_arg, h));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return create_function(e->type, lettered(e->fn_arg, h));
        default: return expr_copy(e);
    }
}

// --- the algebra in s (the letter) and c (the x slot) ---

// p(t) with t^k → s^k·(1 + c)^(m − k), then s² → 1 − c²: A + s·B
static void in_sin_cos(const MPoly* p, char s, int m, MPoly* a, MPoly* b) {
    MPoly one = mv_const_si(1), c = mv_times_power(&one, 'x', 1), one_c = mv_add(&one, &c, 1), c2 = mv_mul(&c, &c), w = mv_add(&one, &c2, -1);
    *a = mv_zero(); *b = mv_zero();
    for (int k = 0; k <= mv_degree(p, s); k++) {
        MPoly pk = mv_coeff(p, s, k);
        if (mv_is_zero(&pk)) { mv_free(&pk); continue; }
        MPoly up = mv_pow(&one_c, (unsigned)(m - k)), wk = mv_pow(&w, (unsigned)(k / 2)), t1 = mv_mul(&pk, &up), t2 = mv_mul(&t1, &wk);
        MPoly* side = k % 2 ? b : a, sum = mv_add(side, &t2, 1);
        mv_free(side);
        *side = sum;
        mv_free(&pk); mv_free(&up); mv_free(&wk); mv_free(&t1); mv_free(&t2);
    }
    mv_free(&one); mv_free(&c); mv_free(&one_c); mv_free(&c2); mv_free(&w);
}

// (A_n + s·B_n)/(A_d + s·B_d) times the conjugate: P = A_n·A_d − w·B_n·B_d, Q = B_n·A_d − A_n·B_d, E = A_d² − w·B_d²
static void rationalized(MPoly n[2], MPoly d[2], MPoly out[3]) {
    MPoly one = mv_const_si(1), c = mv_times_power(&one, 'x', 1), c2 = mv_mul(&c, &c), w = mv_add(&one, &c2, -1);
    MPoly nad = mv_mul(&n[0], &d[0]), nbd = mv_mul(&n[1], &d[1]), wnbd = mv_mul(&w, &nbd);
    MPoly bnad = mv_mul(&n[1], &d[0]), anbd = mv_mul(&n[0], &d[1]);
    MPoly ad2 = mv_mul(&d[0], &d[0]), bd2 = mv_mul(&d[1], &d[1]), wbd2 = mv_mul(&w, &bd2);
    out[0] = mv_add(&nad, &wnbd, -1);
    out[1] = mv_add(&bnad, &anbd, -1);
    out[2] = mv_add(&ad2, &wbd2, -1);
    mv_free(&one); mv_free(&c); mv_free(&c2); mv_free(&w); mv_free(&nad); mv_free(&nbd); mv_free(&wnbd);
    mv_free(&bnad); mv_free(&anbd); mv_free(&ad2); mv_free(&bd2); mv_free(&wbd2);
}

// P, Q and E divided by their common gcd
static void cancelled(MPoly pqe[3]) {
    MPoly g = mv_is_zero(&pqe[0]) ? mv_copy(&pqe[1]) : mv_is_zero(&pqe[1]) ? mv_copy(&pqe[0]) : mv_gcd(&pqe[0], &pqe[1]);
    MPoly g2 = mv_gcd(&g, &pqe[2]);
    mv_free(&g);
    for (int i = 0; i < 3 && !mv_is_const(&g2); i++) {
        MPoly q;
        if (!mv_is_zero(&pqe[i]) && mv_divexact(&pqe[i], &g2, &q)) { mv_free(&pqe[i]); pqe[i] = q; }
    }
    mv_free(&g2);
}

// a polynomial in cos H (the x slot substituted)
static Expr* poly_in_cos(MPoly p, const Expr* cos_h) {
    Expr* pe = param_expr(pq_from_mp(p)), *out = param_subst_x(pe, cos_h);
    free_expr(pe);
    return out;
}

// whether p's leading coefficient is negative
static bool leads_negative(const MPoly* p) { return p->n > 0 && rat_is_negative(&p->t[0].c); }

// how often p divides by w = 1 − c² (c in the x slot), p divided by it as often
static long sin_squares(MPoly* p) {
    MPoly one = mv_const_si(1), c = mv_times_power(&one, 'x', 1), c2 = mv_mul(&c, &c), w = mv_add(&one, &c2, -1), q;
    long k = 0;
    while (mv_degree(p, 'x') >= 2 && mv_divexact(p, &w, &q)) { mv_free(p); *p = q; k++; }
    mv_free(&one); mv_free(&c); mv_free(&c2); mv_free(&w);
    return k;
}

// sin H^k as an expression (NULL for k = 0)
static Expr* sin_power(const Expr* h, long k) {
    if (k == 0) return NULL;
    Expr* s = create_sin(expr_copy(h));
    return k == 1 ? s : create_pow(s, create_const(k));
}

static Expr* times(Expr* a, Expr* b) { return !a ? b : !b ? a : create_mul(a, b); }

// sin H^s·X/E in cos H, the powers of 1 − cos² H in X and E written as powers of sin H, the sign in front:
// −sin H/(f·cos² H), 1/(a·d·sin⁸ H); NULL for X = 0
static Expr* term_in_cos(const MPoly* x, const MPoly* e, int s, const Half* h, const Expr* cos_h) {
    if (mv_is_zero(x)) return NULL;
    PFrac reduced;                                      // X/E in lowest terms, numbers too
    pq_make(mv_copy(x), mv_copy(e), &reduced);
    MPoly top = mv_copy(&reduced.num), bottom = mv_copy(&reduced.den);
    long k = s + 2 * (sin_squares(&top) - sin_squares(&bottom));
    bool negative = leads_negative(&top) != leads_negative(&bottom);   // both written positive, the sign in front
    Rational minus = rat_from_si(-1, 1);
    if (leads_negative(&top)) { MPoly t = mv_scale(&top, &minus); mv_free(&top); top = t; }
    if (leads_negative(&bottom)) { MPoly t = mv_scale(&bottom, &minus); mv_free(&bottom); bottom = t; }
    rat_clear(&minus);
    bool unit_top = mv_is_const(&top) && rat_is_one(&top.t[0].c), unit_bottom = mv_is_const(&bottom) && rat_is_one(&bottom.t[0].c);
    Expr* up = times(unit_top ? NULL : poly_in_cos(mv_copy(&top), cos_h), sin_power(h->h, k > 0 ? k : 0));
    Expr* down = times(unit_bottom ? NULL : poly_in_cos(mv_copy(&bottom), cos_h), sin_power(h->h, k < 0 ? -k : 0));
    mv_free(&top); mv_free(&bottom); pq_free(&reduced);
    Expr* out = down ? create_div(up ? up : create_const(1), down) : (up ? up : create_const(1));
    return negative ? create_neg(out) : out;
}

// the factor·Q·(1 + sign·cos H)/E, factor = tan(H/2) for sign 1 and 1/tan(H/2) for −1 (both sin H/(1 + sign·cos H))
static Expr* by_half_tangent(const MPoly* q, const MPoly* e, int sign, const Half* h, const Expr* cos_h) {
    MPoly one = mv_const_si(1), c = mv_times_power(&one, 'x', 1), side = mv_add(&one, &c, sign), q1 = mv_mul(q, &side);
    const Expr* u = h->u;
    Expr* factor = sign > 0 ? expr_copy(h->tangent) : create_div(create_cos(expr_copy(u)), create_sin(expr_copy(u)));
    Expr* rest = term_in_cos(&q1, e, 0, h, cos_h), *out;
    bool minus = rest->type == EXPR_NEG, unit = (minus ? rest->operand : rest)->type == EXPR_CONST && rat_is_one(&(minus ? rest->operand : rest)->constant);
    if (unit) { free_expr(rest); out = minus ? create_neg(factor) : factor; }   // tan(u), not tan(u) * 1
    else out = sign > 0 ? create_mul(factor, rest) : create_mul(rest, factor);   // a / tan(u)
    mv_free(&one); mv_free(&c); mv_free(&side); mv_free(&q1);
    return out;
}

// the shorter of two forms (both taken), measured where they go
static Expr* shorter_of(Expr* a, Expr* b, const CostFrame* f) {
    bool first = answer_cost_difference(f, a, b) <= 0;
    free_expr(first ? b : a);
    return first ? a : b;
}

// the odd part sin H·Q/E, or through tan(H/2) or 1/tan(H/2) (sin H = tan(H/2)·(1 + cos H) = (1 − cos H)/tan(H/2))
static Expr* odd_term(const MPoly* q, const MPoly* e, const Half* h, const Expr* cos_h) {
    Expr* by_sin = term_in_cos(q, e, 1, h, cos_h);
    if (!by_sin) return NULL;
    Expr* best = shorter_of(by_sin, by_half_tangent(q, e, 1, h, cos_h), h->frame);
    return shorter_of(best, by_half_tangent(q, e, -1, h, cos_h), h->frame);
}

// R(t) = N/D in sin H and cos H: P/E + sin H·Q/E
static Expr* sin_cos_form(const PFrac* r, const Half* h) {
    int m = mv_degree(&r->num, h->letter), md = mv_degree(&r->den, h->letter);
    if (md > m) m = md;
    MPoly n[2], d[2], pqe[3];
    in_sin_cos(&r->num, h->letter, m, &n[0], &n[1]);
    in_sin_cos(&r->den, h->letter, m, &d[0], &d[1]);
    rationalized(n, d, pqe);
    for (int i = 0; i < 2; i++) { mv_free(&n[i]); mv_free(&d[i]); }
    cancelled(pqe);
    Expr* cos_h = create_cos(expr_copy(h->h)), *a = term_in_cos(&pqe[0], &pqe[2], 0, h, cos_h);
    CostFrame odd = h->frame ? *h->frame : (CostFrame){ NULL, NULL, NULL, NULL };   // the odd part goes beside the even one
    Expr* beside = h->frame && a && odd.rest ? create_add(expr_copy(a), expr_copy(odd.rest)) : NULL;
    if (h->frame && a) odd.rest = beside ? beside : a;
    Half in_place = *h;
    in_place.frame = h->frame ? &odd : NULL;            // without a frame (half_angle_rational) measured alone
    Expr* b = odd_term(&pqe[1], &pqe[2], &in_place, cos_h);
    if (beside) free_expr(beside);
    free_expr(cos_h);
    for (int i = 0; i < 3; i++) mv_free(&pqe[i]);
    if (!a) return b ? b : create_const(0);
    return b ? create_add(a, b) : a;
}

// --- the rule ---

// whether e (lettered) mentions the letter
static bool has_letter(const Expr* e, char letter) {
    if (e->type == EXPR_PARAM) return e->var_name[0] == letter;
    if (e->type == EXPR_PFRAC) return mv_degree(&e->pfrac->num, letter) > 0 || mv_degree(&e->pfrac->den, letter) > 0;
    switch (e->type) {
        case EXPR_BINOP: return has_letter(e->binop.left, letter) || has_letter(e->binop.right, letter);
        case EXPR_NEG: return has_letter(e->operand, letter);
        case EXPR_LN: return has_letter(e->ln_arg, letter);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return has_letter(e->fn_arg, letter);
        default: return false;
    }
}

enum { MAX_TERMS = 400, MAX_DEGREE = 40, MAX_LETTERS = 4 };   // past these the gcds in many letters take minutes

// how many letters besides t a polynomial mentions
static int letters_in(const MPoly* p, char t, bool seen[MP_VARS]) {
    int n = 0;
    for (int i = 0; i < p->n; i++)
        for (int v = 0; v < MP_VARS; v++)
            if (p->t[i].e[v] && v != t - 'a' && !seen[v]) { seen[v] = true; n++; }
    return n;
}

// whether R(t) is past the budget: many terms or letters, or a high degree in t
static bool too_large(const PFrac* r, char letter) {
    bool seen[MP_VARS] = { false };
    int letters = letters_in(&r->num, letter, seen) + letters_in(&r->den, letter, seen);
    return letters > MAX_LETTERS || r->num.n + r->den.n > MAX_TERMS || mv_degree(&r->num, letter) > MAX_DEGREE
           || mv_degree(&r->den, letter) > MAX_DEGREE;
}

static Expr* rewritten(const Expr* e, const Expr* original, const Half* h, bool* changed);

// whether a rewrite is shorter alone or where it goes (the answer around it still holds parts about to be rewritten,
// so neither measure alone is right)
static bool shorter_somewhere(const CostFrame* f, const Expr* form, const Expr* original) {
    return answer_cost(form) < answer_cost(original) || answer_cost_difference(f, form, original) < 0;
}

static bool is_sum(const Expr* e) { return e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB); }

enum { MAX_SUM_TERMS = 64 };

// a sum's terms, lettered and original side by side, with their signs
typedef struct {
    const Expr* lettered[MAX_SUM_TERMS];
    const Expr* original[MAX_SUM_TERMS];
    int sign[MAX_SUM_TERMS];
    int n;
} Terms;

static void sum_terms(Terms* t, const Expr* e, const Expr* o, int sign) {
    if (is_sum(e) && e->type == o->type && t->n < MAX_SUM_TERMS - 4) {
        sum_terms(t, e->binop.left, o->binop.left, sign);
        sum_terms(t, e->binop.right, o->binop.right, e->binop.op == OP_SUB ? -sign : sign);
        return;
    }
    if (t->n == MAX_SUM_TERMS) return;
    t->lettered[t->n] = e; t->original[t->n] = o; t->sign[t->n++] = sign;
}

// whether a lettered term is rational in t alone, into *r
static bool rational_in_t(const Expr* e, const Half* h, PFrac* r) {
    const char* why = NULL;
    return has_letter(e, h->letter) && !answer_has_x(e) && !param_has_root(e) && param_to_pfrac(e, r, &why);
}

// a sum with its terms rational in t joined into one fraction and rewritten, the other terms rewritten on their own;
// NULL when fewer than two terms are rational in t, or the joined form is not shorter
static Expr* sum_rewritten(const Expr* e, const Expr* original, const Half* h, bool* changed) {
    Terms t = { .n = 0 };
    sum_terms(&t, e, original, 1);
    PFrac total = pq_const_si(0);
    int rational = 0;
    Expr* rest = NULL, *plain = NULL;
    for (int i = 0; i < t.n; i++) {
        PFrac r;
        Expr* o = t.sign[i] > 0 ? expr_copy(t.original[i]) : create_neg(expr_copy(t.original[i]));
        plain = plain ? create_add(plain, o) : o;
        if (rational_in_t(t.lettered[i], h, &r)) {
            PFrac next = pq_add(&total, &r, t.sign[i]);
            pq_free(&total); pq_free(&r);
            total = next;
            rational++;
            continue;
        }
        bool inner = false;
        Expr* w = rewritten(t.lettered[i], t.original[i], h, &inner);
        if (t.sign[i] < 0) w = create_neg(w);
        rest = rest ? create_add(rest, w) : w;
    }
    Expr* out = NULL;
    if (rational >= 2 && !too_large(&total, h->letter)) {
        CostFrame there = { h->root, original, rest, h->root_leaves }, alone = { h->root, original, NULL, h->root_leaves };
        Half in_place = *h;
        in_place.frame = &there;
        Expr* form = sin_cos_form(&total, &in_place);
        out = rest ? create_add(form, rest) : form;
        rest = NULL;
        if (shorter_somewhere(&alone, out, plain)) *changed = true;
        else { free_expr(out); out = NULL; }
    }
    pq_free(&total);
    if (rest) free_expr(rest);
    free_expr(plain);
    return out;
}

// the lettered tree with its maximal parts rational in t (and free of x) written in sin H, cos H when shorter
static Expr* rewritten(const Expr* e, const Expr* original, const Half* h, bool* changed) {
    PFrac r;
    const char* why = NULL;
    if (has_letter(e, h->letter) && !answer_has_x(e) && !param_has_root(e) && param_to_pfrac(e, &r, &why)) {
        if (too_large(&r, h->letter)) { pq_free(&r); return expr_copy(original); }
        CostFrame there = { h->root, original, NULL, h->root_leaves };
        Half in_place = *h;
        in_place.frame = &there;
        Expr* form = sin_cos_form(&r, &in_place);
        pq_free(&r);
        if (shorter_somewhere(&there, form, original)) { *changed = true; return form; }
        free_expr(form);
        return expr_copy(original);
    }
    if (e->type != original->type) return expr_copy(original);   // a tan node: kept as it was
    if (is_sum(e)) {
        Expr* joined = sum_rewritten(e, original, h, changed);
        if (joined) return joined;
    }
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, rewritten(e->binop.left, original->binop.left, h, changed),
                                                  rewritten(e->binop.right, original->binop.right, h, changed));
        case EXPR_NEG: return create_neg(rewritten(e->operand, original->operand, h, changed));
        case EXPR_LN: return create_ln(rewritten(e->ln_arg, original->ln_arg, h, changed));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES:
            return create_function(e->type, rewritten(e->fn_arg, original->fn_arg, h, changed));
        default: return expr_copy(original);
    }
}

// 2u as an expression: a fraction doubled (u = H/2 is one in the answers), else 2·u
static Expr* doubled(const Expr* u) {
    PFrac p, two = pq_const_si(2);
    const char* why = NULL;
    if (!param_to_pfrac(u, &p, &why)) { pq_free(&two); return create_mul(create_const(2), expr_copy(u)); }
    PFrac twice = pq_mul(&p, &two);
    pq_free(&p); pq_free(&two);
    return param_expr(twice);
}

// whether some coefficient of u (a fraction over a constant) has an even denominator: 1/2*d*x + 1/2*c, 7/2*x + 5/2
static bool is_half(const Expr* u) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(u, &p, &why)) return false;
    bool half = false;
    for (int i = 0; mv_is_const(&p.den) && i < p.num.n && !half; i++) half = mpz_even_p(mpq_denref(p.num.t[i].c.val));
    pq_free(&p);
    return half;
}

bool has_half_tangent(const Expr* e) {
    const Expr* u = first_tan(e);
    return u && is_half(u);                             // not x or 7x + 5 (the t = tan(H) route's own tangent)
}

Expr* rule_half_angles(const Expr* e, const RuleContext* c) {
    (void)c;
    const Expr* u = first_tan(e);
    char letter = u ? param_spare_letter(e) : 0;
    if (!u || !letter) return NULL;
    Expr* tangent = create_div(create_sin(expr_copy(u)), create_cos(expr_copy(u)));
    int root_leaves = -1;
    Half h = { u, letter, doubled(u), tangent, e, &root_leaves, NULL };
    Expr* marked = lettered(e, &h);
    bool changed = false;
    Expr* out = rewritten(marked, e, &h, &changed);
    free_expr(marked); free_expr(h.h); free_expr(tangent);
    if (!changed) { free_expr(out); return NULL; }
    return out;
}

// r(t) in sin H and cos H (t = tangent = tan(H/2) the letter), or NULL past the budget
Expr* half_angle_rational(const PFrac* r, char letter, const Expr* tangent) {
    const Expr* u;
    if (too_large(r, letter) || !tan_node(tangent, &u)) return NULL;
    Half h = { u, letter, doubled(u), tangent, NULL, NULL, NULL };
    Expr* out = sin_cos_form(r, &h);
    free_expr(h.h);
    return out;
}
