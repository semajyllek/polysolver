// Quarter angles: answers of paramhalf.c's roots sqrt(κ·(1 ± sin H)), which come as (sqrt(B)/w)^k·G(tan(H/4)) with
// w = sin(H/2) ± cos(H/2) (or cos − sin), written back in sin H, cos H and sqrt(B), as Rubi writes them. Each term
// without functions is Π r_j^k·R(t), r_j the roots, t = tan(H/4) (sin(H/2) = 2t/(1 + t²), cos(H/2) = (1 − t²)/(1 + t²)).
// When R is unchanged by t → −1/t (H/2 → H/2 + π) it is a rational function of u = t − 1/t = −2/tan(H/2), found
// exactly through Laurent polynomials, and half_angle_rational writes it in sin H, cos H:
//   (sqrt(a + a·sin H)/(S + C))^(−3)·(−3t³ + t² + t + 1)/(d·(t² − 2t − 1)²)  →  cos H·…/sqrt(a + a·sin H)^3
// Terms with logs (or a part that is not invariant) stay as they are; the driver checks the whole numerically.
#include "answerrules.h"
#include "answersimp.h"
#include "paramexpr.h"
#include "paramint.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_QROOTS = 3, MAX_GROUPS = 8 };

typedef struct {
    char* u_text;               // H/4 printed
    char* h2_text;              // H/2 printed
    PFrac H;                    // H as a fraction (sin H's argument may print differently: c + d * x)
    bool has_H;
    Expr* h2;                   // H/2
    char t, S, C, u, T, sH, cH; // letters: tan(H/4), sin(H/2), cos(H/2), t − 1/t, tan(H/2), sin H, cos H
    char r[MAX_QROOTS];
    char* root_text[MAX_QROOTS];
    Expr* root[MAX_QROOTS];     // copies (the terms they were met in are freed first)
    PFrac w[MAX_QROOTS];        // each root's w = ±S ± C (σ = root/w)
    int n_roots;
    bool ok;
} Quarter;

static Expr* var(char l) { char name[2] = { l, 0 }; return create_var(name); }

static bool prints_as(const Expr* e, const char* text) {
    char* p = expr_to_string(e);
    bool same = strcmp(p, text) == 0;
    free(p);
    return same;
}

// k·u as an expression (u a fraction in x and the letters)
static Expr* times(const Expr* u, long k) {
    PFrac p, m = pq_const_si(k);
    const char* why = NULL;
    if (!param_to_pfrac(u, &p, &why)) { pq_free(&m); return NULL; }
    PFrac out = pq_mul(&p, &m);
    pq_free(&p); pq_free(&m);
    return param_expr(out);
}

// whether some coefficient of u has a denominator divisible by 4 (1/4·d·x + 1/4·c)
static bool is_quarter(const Expr* u) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(u, &p, &why)) return false;
    bool quarter = false;
    for (int i = 0; mv_is_const(&p.den) && i < p.num.n && !quarter; i++) quarter = mpz_divisible_ui_p(mpq_denref(p.num.t[i].c.val), 4);
    pq_free(&p);
    return quarter;
}

// the first tan(u) of e with u a quarter angle; NULL otherwise
static const Expr* quarter_tangent(const Expr* e) {
    if (expr_is_tan_ratio(e) && e->binop.left->type == EXPR_SIN) return answer_has_x(e) && is_quarter(e->binop.left->fn_arg) ? e->binop.left->fn_arg : NULL;
    const Expr* found = NULL;
    switch (e->type) {
        case EXPR_BINOP: found = quarter_tangent(e->binop.left); return found ? found : quarter_tangent(e->binop.right);
        case EXPR_NEG: return quarter_tangent(e->operand);
        case EXPR_LN: return quarter_tangent(e->ln_arg);
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return quarter_tangent(e->fn_arg);
        default: return NULL;
    }
}

// --- the letters ---

static Expr* lettered(const Expr* e, Quarter* Q);

// whether a lettered divisor is ±S ± C
static bool is_w(const Expr* d, const Quarter* Q) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(d, &p, &why)) return false;
    bool w = mv_is_const(&p.den) && p.num.n == 2;
    for (int i = 0; w && i < 2; i++) {
        const MTerm* t = &p.num.t[i];
        int degree = 0;
        for (int v = 0; v < MP_VARS; v++) degree += t->e[v];
        w = degree == 1 && (t->e[Q->S - 'a'] == 1 || t->e[Q->C - 'a'] == 1);
    }
    pq_free(&p);
    return w;
}

// the letter of root node e over w (a new one for a new text, w kept); 0 when they run out or w differs
static char root_letter(Quarter* Q, const Expr* e, const Expr* w) {
    char* text = expr_to_string(e);
    PFrac wf;
    const char* why = NULL;
    if (!param_to_pfrac(w, &wf, &why)) { free(text); return 0; }
    for (int i = 0; i < Q->n_roots; i++)
        if (strcmp(Q->root_text[i], text) == 0) { bool same = pq_eq(&Q->w[i], &wf); free(text); pq_free(&wf); return same ? Q->r[i] : 0; }
    if (Q->n_roots == MAX_QROOTS || !Q->r[Q->n_roots]) { free(text); pq_free(&wf); return 0; }
    Q->root_text[Q->n_roots] = text;
    Q->root[Q->n_roots] = expr_copy(e);
    Q->w[Q->n_roots] = wf;
    return Q->r[Q->n_roots++];
}

// sqrt(B)/w as r/w, w lettered; NULL when e is not one
static Expr* sign_factor(const Expr* e, Quarter* Q) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_DIV || e->binop.left->type != EXPR_SQRT) return NULL;
    Expr* d = lettered(e->binop.right, Q);
    if (!is_w(d, Q)) { free_expr(d); return NULL; }
    char r = root_letter(Q, e->binop.left, d);
    if (!r) { free_expr(d); Q->ok = false; return NULL; }
    return create_div(var(r), d);
}

// whether u is H
static bool is_H(const Expr* u, const Quarter* Q) {
    PFrac p;
    const char* why = NULL;
    if (!answer_has_x(u) || !param_to_pfrac(u, &p, &why)) return false;
    bool same = pq_eq(&p, &Q->H);
    pq_free(&p);
    return same;
}

// e with tan(H/4), sin(H/2), cos(H/2), sin H, cos H and the sign factors sqrt(B)/w as letters
static Expr* lettered(const Expr* e, Quarter* Q) {
    if (expr_is_tan_ratio(e) && e->binop.left->type == EXPR_SIN && prints_as(e->binop.left->fn_arg, Q->u_text)) return var(Q->t);
    if (e->type == EXPR_SIN && prints_as(e->fn_arg, Q->h2_text)) return var(Q->S);
    if (e->type == EXPR_COS && prints_as(e->fn_arg, Q->h2_text)) return var(Q->C);
    if ((e->type == EXPR_SIN || e->type == EXPR_COS) && Q->has_H && is_H(e->fn_arg, Q)) return var(e->type == EXPR_SIN ? Q->sH : Q->cH);
    Expr* sign = sign_factor(e, Q);
    if (sign) return sign;
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, lettered(e->binop.left, Q), lettered(e->binop.right, Q));
        case EXPR_NEG: return create_neg(lettered(e->operand, Q));
        case EXPR_LN: return create_ln(lettered(e->ln_arg, Q));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return create_function(e->type, lettered(e->fn_arg, Q));
        default: return expr_copy(e);
    }
}

// --- one term: Π r^k·R(t, S, C) ---

typedef struct {
    int power[MAX_QROOTS];
    PFrac sum;                  // Σ R over the terms with these powers
} Group;

// p = r^k·rest with one power of r throughout; k into *k, rest into *rest
static bool one_power(const MPoly* p, char r, int* k, MPoly* rest) {
    *k = mv_degree(p, r);
    if (*k < 0) *k = 0;
    *rest = mv_coeff(p, r, *k);
    MPoly back = mv_times_power(rest, r, *k);
    bool same = mv_eq(&back, p);
    mv_free(&back);
    if (!same) mv_free(rest);
    return same;
}

// the term as Π r_j^k (powers into k) times a fraction in t, S, C and the letters; false when it is not one
static bool term_fraction(const Expr* term, Quarter* Q, int k[MAX_QROOTS], PFrac* R) {
    Expr* m = lettered(term, Q);
    PFrac f;
    const char* why = NULL;
    bool ok = Q->ok && answer_is_plain(m) && param_to_pfrac(m, &f, &why);
    free_expr(m);
    if (!ok) return false;
    if (pq_has_x(&f)) { pq_free(&f); return false; }
    MPoly num = mv_copy(&f.num), den = mv_copy(&f.den);
    pq_free(&f);
    for (int j = 0; j < Q->n_roots && ok; j++) {
        int a, b;
        MPoly n2, d2;
        ok = one_power(&num, Q->r[j], &a, &n2);
        if (ok && !one_power(&den, Q->r[j], &b, &d2)) { mv_free(&n2); ok = false; }
        if (!ok) break;
        mv_free(&num); mv_free(&den);
        num = n2; den = d2;
        k[j] = a - b;
    }
    if (!ok) { mv_free(&num); mv_free(&den); return false; }
    return pq_make(num, den, R);
}

// f with the letter replaced by the fraction v
static bool substituted_letter(const PFrac* f, char letter, const PFrac* v, PFrac* out) {
    PFrac parts[2];
    const MPoly* polys[2] = { &f->num, &f->den };
    for (int side = 0; side < 2; side++) {
        parts[side] = pq_const_si(0);
        for (int k = 0; k <= mv_degree(polys[side], letter); k++) {
            PFrac c = pq_from_mp(mv_coeff(polys[side], letter, k)), vk, term, next;
            pq_pow(v, k, &vk);
            term = pq_mul(&c, &vk);
            next = pq_add(&parts[side], &term, 1);
            pq_free(&parts[side]); pq_free(&c); pq_free(&vk); pq_free(&term);
            parts[side] = next;
        }
    }
    bool ok = pq_div(&parts[0], &parts[1], out);
    pq_free(&parts[0]); pq_free(&parts[1]);
    return ok;
}

// (a·t² + b·t + c)/(1 + t²) as a fraction in t
static PFrac over_one_plus_t2(long a, long b, long c, char t) {
    MPoly tv = mv_var(t), t2 = mv_mul(&tv, &tv), one = mv_const_si(1);
    MPoly num = mv_const_si(c), den = mv_add(&one, &t2, 1);
    MPoly at2 = mv_times_power(&one, t, 2), bt = mv_times_power(&one, t, 1);
    Rational ra = rat_from_si(a, 1), rb = rat_from_si(b, 1);
    MPoly sa = mv_scale(&at2, &ra), sb = mv_scale(&bt, &rb), n1 = mv_add(&num, &sa, 1), n2 = mv_add(&n1, &sb, 1);
    PFrac out;
    pq_make(n2, den, &out);
    mv_free(&tv); mv_free(&t2); mv_free(&one); mv_free(&num); mv_free(&at2); mv_free(&bt); mv_free(&sa); mv_free(&sb); mv_free(&n1);
    rat_clear(&ra); rat_clear(&rb);
    return out;
}

// R(t, S, C) in t alone: S = 2t/(1 + t²), C = (1 − t²)/(1 + t²)
static bool in_t(const PFrac* R, const Quarter* Q, PFrac* out) {
    PFrac S = over_one_plus_t2(0, 2, 0, Q->t), C = over_one_plus_t2(-1, 0, 1, Q->t), mid;
    bool ok = substituted_letter(R, Q->S, &S, &mid);
    if (ok) { ok = substituted_letter(&mid, Q->C, &C, out); pq_free(&mid); }
    pq_free(&S); pq_free(&C);
    return ok;
}

// p*(t) = t^deg·p(−1/t)
static MPoly reversed(const MPoly* p, char t) {
    int n = mv_degree(p, t);
    MPoly out = mv_zero();
    for (int k = 0; k <= n; k++) {
        MPoly c = mv_coeff(p, t, k);
        if ((k % 2) == 1) { MPoly m = mv_const_si(-1), cc = mv_mul(&c, &m); mv_free(&c); mv_free(&m); c = cc; }
        MPoly term = mv_times_power(&c, t, n - k), sum = mv_add(&out, &term, 1);
        mv_free(&out); mv_free(&c); mv_free(&term);
        out = sum;
    }
    return out;
}

enum { MAX_STEPS = 64 };

// the Laurent polynomial A/t^m, unchanged by t → −1/t, as a polynomial in u = t − 1/t (the letter u); false when not one
static bool laurent_in_u(MPoly A, int m, char t, char u, MPoly* out) {
    *out = mv_zero();
    MPoly one = mv_const_si(1), t2 = mv_times_power(&one, t, 2), base = mv_add(&t2, &one, -1);   // t² − 1
    bool ok = true;
    for (int step = 0; step < MAX_STEPS && !mv_is_zero(&A); step++) {
        int d = mv_degree(&A, t), e = d - m;
        if (e < 0 || m - e < 0) { ok = false; break; }
        MPoly a = mv_coeff(&A, t, d), be = mv_pow(&base, (unsigned)e), ab = mv_mul(&a, &be), shift = mv_times_power(&ab, t, m - e);
        MPoly rest = mv_add(&A, &shift, -1), ue = mv_times_power(&a, u, e), sum = mv_add(out, &ue, 1);
        mv_free(&A); A = rest;
        mv_free(out); *out = sum;
        mv_free(&a); mv_free(&be); mv_free(&ab); mv_free(&shift); mv_free(&ue);
    }
    if (!mv_is_zero(&A)) ok = false;
    mv_free(&A); mv_free(&one); mv_free(&t2); mv_free(&base);
    if (!ok) mv_free(out);
    return ok;
}

// R(t) unchanged by t → −1/t as G(T), T = tan(H/2) = −2/u; false when R is not invariant
static bool in_half_tangent(const PFrac* R, const Quarter* Q, char T, PFrac* G) {
    int m = mv_degree(&R->den, Q->t);
    if (m < 0) m = 0;
    MPoly dstar = reversed(&R->den, Q->t);
    MPoly A = mv_mul(&R->num, &dstar), B = mv_mul(&R->den, &dstar);
    mv_free(&dstar);
    MPoly un, ud;
    if (!laurent_in_u(B, m, Q->t, Q->u, &ud)) { mv_free(&A); return false; }
    if (!laurent_in_u(A, m, Q->t, Q->u, &un)) { mv_free(&ud); return false; }
    PFrac Gu;
    if (!pq_make(un, ud, &Gu)) return false;
    MPoly two = mv_const_si(-2), Tv = mv_var(T), one = mv_const_si(1);
    PFrac uT;
    pq_make(mv_copy(&two), mv_copy(&Tv), &uT);         // u = −2/T
    bool ok = substituted_letter(&Gu, Q->u, &uT, G);
    pq_free(&Gu); pq_free(&uT); mv_free(&two); mv_free(&Tv); mv_free(&one);
    return ok;
}

// Π root_j^k·E
static Expr* group_written(const Group* g, Expr* E, const Quarter* Q) {
    Expr* up = E, *down = NULL;
    for (int j = 0; j < Q->n_roots; j++) {
        int k = g->power[j];
        if (!k) continue;
        Expr* r = abs(k) == 1 ? expr_copy(Q->root[j]) : create_pow(expr_copy(Q->root[j]), create_const(abs(k)));
        if (k > 0) up = create_mul(up, r);
        else down = down ? create_mul(down, r) : r;
    }
    return down ? create_div(up, down) : up;
}

// whether f has no t
static bool free_of_t(const PFrac* f, char t) { return mv_degree(&f->num, t) <= 0 && mv_degree(&f->den, t) <= 0; }

// Π w_j^(k_j) in t
static bool sign_divisor(const Group* g, const Quarter* Q, PFrac* W) {
    *W = pq_const_si(1);
    for (int j = 0; j < Q->n_roots; j++) {
        PFrac wt, wk, next;
        if (!g->power[j]) continue;
        if (!in_t(&Q->w[j], Q, &wt)) { pq_free(W); return false; }
        bool ok = pq_pow(&wt, abs(g->power[j]), &wk);
        pq_free(&wt);
        if (!ok) { pq_free(W); return false; }
        bool done = g->power[j] > 0 ? (next = pq_mul(W, &wk), true) : pq_div(W, &wk, &next);
        pq_free(&wk); pq_free(W);
        if (!done) return false;
        *W = next;
    }
    return true;
}

// R split into halves unchanged and negated by t → −1/t; the negated one must make a locally constant term,
// Π r^k·R_anti = κ·Π σ^k (R_anti·Π w^k free of t), dropped as a constant of integration; the other half into *even
static bool invariant_half(const Group* g, const Quarter* Q, PFrac* even) {
    MPoly minus = mv_const_si(-1), tv = mv_var(Q->t);
    PFrac turn, Rm, half = pq_const_si(1), two = pq_const_si(2), W;
    pq_make(mv_copy(&minus), mv_copy(&tv), &turn);       // −1/t
    mv_free(&minus); mv_free(&tv);
    bool ok = substituted_letter(&g->sum, Q->t, &turn, &Rm);
    pq_free(&turn);
    if (ok) {
        PFrac s = pq_add(&g->sum, &Rm, 1), d = pq_add(&g->sum, &Rm, -1), anti, constant;
        pq_div(&s, &two, even);
        pq_div(&d, &two, &anti);
        ok = sign_divisor(g, Q, &W);
        if (ok) { constant = pq_mul(&anti, &W); ok = free_of_t(&constant, Q->t); pq_free(&constant); pq_free(&W); }
        if (!ok) pq_free(even);
        pq_free(&s); pq_free(&d); pq_free(&anti); pq_free(&Rm);
    }
    pq_free(&half); pq_free(&two);
    return ok;
}

// the radicand of root j as a fraction in T = tan(H/2) (sin H = 2T/(1 + T²), cos H = (1 − T²)/(1 + T²)); false when it
// is not one
static bool radicand_in_T(Quarter* Q, int j, PFrac* out) {
    Expr* m = lettered(Q->root[j]->fn_arg, Q);
    PFrac f;
    const char* why = NULL;
    bool ok = answer_is_plain(m) && param_to_pfrac(m, &f, &why);
    free_expr(m);
    if (!ok) return false;
    char t = Q->t;
    Q->t = Q->T;                                         // over_one_plus_t2 in T
    PFrac s = over_one_plus_t2(0, 2, 0, Q->T), c = over_one_plus_t2(-1, 0, 1, Q->T), mid;
    Q->t = t;
    ok = substituted_letter(&f, Q->sH, &s, &mid);
    if (ok) { ok = substituted_letter(&mid, Q->cH, &c, out); pq_free(&mid); }
    pq_free(&f); pq_free(&s); pq_free(&c);
    return ok && !free_of_t(out, Q->T) ? true : (ok ? (pq_free(out), false) : false);
}

// G(T) written times root^k (the group's one root j), or with k − 2i and G·B^i for the shortest form (sqrt(B)^2 = B)
static Expr* shortest_with_root(const Group* g, const PFrac* G, Quarter* Q) {
    Expr* tangent = create_div(create_sin(expr_copy(Q->h2)), create_cos(expr_copy(Q->h2)));
    int roots = 0, j = -1;
    for (int i = 0; i < Q->n_roots; i++) if (g->power[i]) { roots++; j = i; }
    PFrac B;
    bool trade = roots == 1 && radicand_in_T(Q, j, &B);
    Expr* best = NULL;
    for (int i = trade ? -3 : 0; i <= (trade ? 3 : 0); i++) {
        PFrac Bi, Gi;
        bool ok = !trade || pq_pow(&B, abs(i), &Bi);
        if (!ok) continue;
        if (!trade || i == 0) Gi = pq_copy(G);
        else if (i > 0) Gi = pq_mul(G, &Bi);
        else ok = pq_div(G, &Bi, &Gi);
        if (trade) pq_free(&Bi);
        if (!ok) continue;
        Expr* E = half_angle_rational(&Gi, Q->T, tangent);
        pq_free(&Gi);
        if (!E) continue;
        Group h = *g;
        if (trade) h.power[j] = g->power[j] - 2 * i;
        Expr* w = group_written(&h, E, Q);
        if (!best || answer_cost(w) < answer_cost(best)) { if (best) free_expr(best); best = w; }
        else free_expr(w);
    }
    if (trade) pq_free(&B);
    free_expr(tangent);
    return best;
}

// a group's sum in sin H, cos H (through tan(H/2)), its locally constant half dropped; NULL when that does not hold
static Expr* group_in_whole_angle(const Group* g, Quarter* Q) {
    PFrac even, G;
    if (!invariant_half(g, Q, &even)) return NULL;
    bool ok = in_half_tangent(&even, Q, Q->T, &G);
    pq_free(&even);
    if (!ok) return NULL;
    if (pq_is_zero(&G)) { pq_free(&G); return create_const(0); }
    Expr* out = shortest_with_root(g, &G, Q);
    pq_free(&G);
    return out;
}

// --- the rule ---

// the group with these powers (a new one when none has them); NULL when full
static Group* group_of(Group* g, int* n, const int k[MAX_QROOTS]) {
    for (int i = 0; i < *n; i++) if (memcmp(g[i].power, k, sizeof g[i].power) == 0) return &g[i];
    if (*n == MAX_GROUPS) return NULL;
    memcpy(g[*n].power, k, sizeof g[*n].power);
    g[*n].sum = pq_const_si(0);
    return &g[(*n)++];
}

static bool is_sum(const Expr* e) { return e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB); }

// whether e has a sum among its factors (· / − at the top)
static bool has_sum_factor(const Expr* e) {
    if (is_sum(e)) return true;
    if (e->type == EXPR_NEG) return has_sum_factor(e->operand);
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) return has_sum_factor(e->binop.left) || has_sum_factor(e->binop.right);
    return false;
}

// the state of one rewrite: the groups and whether any term went into them
typedef struct {
    Quarter* Q;
    Group g[MAX_GROUPS];
    int n_groups;
    int taken;
} Split;

// context·e into its group when it is Π r^k·R(t, S, C); true when taken
static bool taken(Split* sp, const Expr* context, const Expr* e) {
    Expr* term = context ? create_mul(expr_copy(context), expr_copy(e)) : expr_copy(e);
    int k[MAX_QROOTS] = { 0 };
    PFrac R, q, next;
    bool ok = term_fraction(term, sp->Q, k, &R);
    free_expr(term);
    if (!ok) return false;
    Group* G = group_of(sp->g, &sp->n_groups, k);
    ok = G && in_t(&R, sp->Q, &q);
    pq_free(&R);
    if (!ok) return false;
    next = pq_add(&G->sum, &q, 1);
    pq_free(&G->sum); pq_free(&q);
    G->sum = next;
    sp->taken++;
    return true;
}

// e (times the context) with its terms taken into groups removed: sums term by term, a product with one sum factor
// through it (the other factors joining the context, kept once in what is left); NULL when all of e was taken
static Expr* left_over(Split* sp, const Expr* context, const Expr* e) {
    if (is_sum(e)) {
        Expr* l = left_over(sp, context, e->binop.left);
        Expr* neg = create_neg(create_const(1));
        Expr* minus = e->binop.op == OP_SUB ? (context ? create_mul(expr_copy(context), neg) : neg) : NULL;
        if (!minus) free_expr(neg);
        Expr* r = left_over(sp, minus ? minus : context, e->binop.right);
        if (minus) free_expr(minus);
        if (!l) return r ? (e->binop.op == OP_SUB ? create_neg(r) : r) : NULL;
        if (!r) return l;
        return create_binop_expr(e->binop.op, l, r);
    }
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) {
        const Expr *l = e->binop.left, *r = e->binop.right;
        bool through_right = e->binop.op == OP_MUL && has_sum_factor(r) && !has_sum_factor(l);
        bool through_left = has_sum_factor(l) && !has_sum_factor(r);
        if (through_right || through_left) {
            const Expr* fixed = through_right ? l : r, *inner = through_right ? r : l;
            Expr* f = e->binop.op == OP_DIV ? create_div(create_const(1), expr_copy(fixed)) : expr_copy(fixed);
            Expr* ctx = context ? create_mul(expr_copy(context), expr_copy(f)) : expr_copy(f);
            Expr* rest = left_over(sp, ctx, inner);
            free_expr(ctx);
            free_expr(f);
            if (!rest) return NULL;
            if (e->binop.op == OP_DIV) return create_div(rest, expr_copy(r));
            return through_right ? create_mul(expr_copy(l), rest) : create_mul(rest, expr_copy(r));
        }
    }
    if (e->type == EXPR_NEG) {
        Expr* neg = create_neg(create_const(1));
        Expr* ctx = context ? create_mul(expr_copy(context), neg) : neg;
        Expr* rest = left_over(sp, ctx, e->operand);
        free_expr(ctx);
        return rest ? create_neg(rest) : NULL;
    }
    return taken(sp, context, e) ? NULL : expr_copy(e);
}

// F's terms without functions joined per root powers and written in sin H, cos H; the rest left where it was
static Expr* rewritten(const Expr* F, Quarter* Q) {
    Split sp = { .Q = Q, .n_groups = 0, .taken = 0 };
    Expr* out = left_over(&sp, NULL, F);
    bool failed = sp.taken == 0;
    for (int i = 0; i < sp.n_groups; i++) {
        Expr* w = failed || pq_is_zero(&sp.g[i].sum) ? NULL : group_in_whole_angle(&sp.g[i], Q);
        if (w) out = out ? create_add(out, w) : w;
        else if (!pq_is_zero(&sp.g[i].sum)) failed = true;
        pq_free(&sp.g[i].sum);
    }
    if (failed) { if (out) free_expr(out); return NULL; }
    return out ? out : create_const(0);
}

// the letters for F: five for the angles and up to three roots, none of F's own
static bool spare_letters(const Expr* F, Quarter* Q) {
    bool used[MP_VARS] = { false };
    param_letters_in(F, used);
    char* slots[] = { &Q->t, &Q->S, &Q->C, &Q->u, &Q->T, &Q->sH, &Q->cH, &Q->r[0], &Q->r[1], &Q->r[2] };
    int k = 0;
    for (const char* l = "tvwuqpnmlkjhgfdcbazyrs"; *l && k < 10; l++) if (!used[*l - 'a']) { *slots[k++] = *l; used[*l - 'a'] = true; }
    return k == 10;
}

// F with its quarter-angle parts in sin H, cos H; NULL when there are none or nothing changes
static Expr* quarter_rewritten(const Expr* F) {
    const Expr* u = quarter_tangent(F);
    if (!u) return NULL;
    Quarter Q = { .ok = true };
    if (!spare_letters(F, &Q)) return NULL;
    Q.h2 = times(u, 2);
    if (!Q.h2) return NULL;
    Expr* H = times(u, 4);
    const char* why = NULL;
    Q.has_H = H && param_to_pfrac(H, &Q.H, &why);
    if (H) free_expr(H);
    Q.u_text = expr_to_string(u);
    Q.h2_text = expr_to_string(Q.h2);
    Expr* out = rewritten(F, &Q);
    for (int i = 0; i < Q.n_roots; i++) { free(Q.root_text[i]); pq_free(&Q.w[i]); free_expr(Q.root[i]); }
    free(Q.u_text); free(Q.h2_text); free_expr(Q.h2);
    if (Q.has_H) pq_free(&Q.H);
    return out;
}

Expr* quarter_angles_written(const Expr* F, const SimplifyDomain* d) {
    Expr* out = quarter_rewritten(F);
    if (!out) return NULL;
    Expr* printed = answer_cost(out) < answer_cost(F) ? answer_read_back(out) : NULL;
    bool same = printed && same_antiderivative(F, printed, d);
    if (printed) free_expr(printed);
    if (!same) { free_expr(out); return NULL; }
    return out;
}
