// The factoring rule of --simplify: a fraction in x and the parameters written as a product of squarefree powers, as
// Rubi writes its coefficients: a³b³d³ − 3a²b⁴cd² + 3ab⁵c²d − b⁶c³ is b³·(a·d − b·c)³. Each polynomial is taken
// apart by Yun's algorithm in one letter (x first), after its content in that letter, which is taken apart the same
// way in the letters left. Kept where it prints shorter. First the divisors the answer suggests are taken out: the
// determinants q1·r2 − q2·r1 of its and the integrand's linear factors q·x + r, which Yun in one letter cannot find
// ((b·d − a·e)⁴·(B·d − A·e) for ∫ (A + B·x)·(d + e·x)⁴/(a + b·x)²).
#include "answerrules.h"
#include "answersimp.h"
#include "paramexpr.h"
#include <stdlib.h>

enum { MAX_FACTORS = 24, MAX_TERMS = 120, MAX_LETTERS = 4, MAX_DIVISORS = 16, MAX_DIVIDED_TERMS = 400 };   // past these the gcds take too long for a rewrite

typedef struct {
    MPoly factor[MAX_FACTORS];
    long power[MAX_FACTORS];
    int n;
    bool failed;
} Squarefree;

static void add(Squarefree* s, MPoly f, long k) {
    if (mv_is_const(&f)) { mv_free(&f); return; }
    if (s->n == MAX_FACTORS) { s->failed = true; mv_free(&f); return; }
    s->factor[s->n] = f;
    s->power[s->n++] = k;
}

// the first letter p depends on, x first; 0 for a constant
static char main_letter(const MPoly* p) {
    if (mv_degree(p, 'x') > 0) return 'x';
    for (char v = 'a'; v <= 'z'; v++) if (v != 'x' && mv_degree(p, v) > 0) return v;
    return 0;
}

// a / b, exact
static MPoly over(const MPoly* a, const MPoly* b) {
    MPoly q;
    if (!mv_divexact(a, b, &q)) q = mv_copy(a);
    return q;
}

// Yun's algorithm in letter v for p primitive in v: p = Π a_i^i
static void yun(Squarefree* s, const MPoly* p, char v) {
    MPoly dp = mv_derivative(p, v), g = mv_gcd(p, &dp);
    if (mv_is_const(&g)) { add(s, mv_copy(p), 1); mv_free(&dp); mv_free(&g); return; }
    MPoly c = over(p, &g), dpg = over(&dp, &g), dc = mv_derivative(&c, v), d = mv_add(&dpg, &dc, -1);
    mv_free(&dp); mv_free(&g); mv_free(&dpg); mv_free(&dc);
    for (long i = 1; mv_degree(&c, v) > 0 && !s->failed; i++) {
        MPoly a = mv_gcd(&c, &d), c2 = over(&c, &a), da = over(&d, &a), dc2 = mv_derivative(&c2, v), d2 = mv_add(&da, &dc2, -1);
        add(s, a, i);
        mv_free(&c); mv_free(&d); mv_free(&da); mv_free(&dc2);
        c = c2; d = d2;
    }
    mv_free(&c); mv_free(&d);
}

// p's squarefree powers: its content in the main letter taken apart again, in the letters left
static void squarefree(Squarefree* s, const MPoly* p) {
    char v = main_letter(p);
    if (!v || s->failed) return;
    MPoly content = mv_content(p, v), primitive = over(p, &content);
    yun(s, &primitive, v);
    squarefree(s, &content);
    mv_free(&content); mv_free(&primitive);
}

// p with each divisor taken out as often as it divides, recorded with its power (p replaced)
static void take_divisors(Squarefree* s, MPoly* p, const RuleContext* c) {
    for (int i = 0; c && i < c->n_divisors && !s->failed; i++) {
        long k = 0;
        MPoly q;
        while (mv_degree(p, main_letter(&c->divisors[i])) > 0 && mv_divexact(p, &c->divisors[i], &q)) { mv_free(p); *p = q; k++; }
        if (k) add(s, mv_copy(&c->divisors[i]), k);
    }
}

static bool too_large(const MPoly* p);

// p past the budget as its monomial content's letters (each letter's lowest power) and the rest, whole
static void monomial_out(Squarefree* s, const MPoly* p) {
    MPoly rest = mv_copy(p), q;
    for (char v = 'a'; v <= 'z' && !s->failed; v++) {
        if (!mv_is_letter(v) || mv_degree(p, v) <= 0) continue;
        int low = mv_degree(p, v);
        for (int i = 0; i < p->n; i++) if (p->t[i].e[v - 'a'] < low) low = p->t[i].e[v - 'a'];
        if (!low) continue;
        MPoly one = mv_const_si(1), power = mv_times_power(&one, v, low);
        if (mv_divexact(&rest, &power, &q)) { mv_free(&rest); rest = q; add(s, mv_times_power(&one, v, 1), low); }
        mv_free(&one); mv_free(&power);
    }
    Rational unit;                                      // its number goes to the leftover unit
    rat_init(&unit);
    add(s, mv_primitive(&rest, &unit), 1);
    rat_clear(&unit); mv_free(&rest);
}

// p's factors: the divisors first, then the squarefree powers of what is left (left whole past the budget)
static void factors_of(Squarefree* s, const MPoly* p, const RuleContext* c) {
    MPoly rest = mv_copy(p);
    if (p->n <= MAX_DIVIDED_TERMS) take_divisors(s, &rest, c);
    if (!too_large(&rest)) squarefree(s, &rest);
    else monomial_out(s, &rest);
    mv_free(&rest);
}

// whether p is past the budget
static bool too_large(const MPoly* p) {
    int letters = 0;
    for (char v = 'a'; v <= 'z'; v++) if (mv_degree(p, v) > 0) letters++;
    return p->n > MAX_TERMS || letters > MAX_LETTERS;
}

// the factors as an expression Π f^k (NULL for none)
static Expr* factors_expr(const Squarefree* s) {
    Expr* out = NULL;
    for (int i = 0; i < s->n; i++) {
        Expr* f = param_expr(pq_from_mp(mv_copy(&s->factor[i])));
        if (s->power[i] > 1) f = create_pow(f, create_const(s->power[i]));
        out = out ? create_mul(out, f) : f;
    }
    return out;
}

// the number p/Π f^k left over (the units the normalizations took)
static void leftover(const MPoly* p, const Squarefree* s, Rational* unit) {
    MPoly product = mv_const_si(1);
    for (int i = 0; i < s->n; i++) {
        MPoly fk = mv_pow(&s->factor[i], (unsigned)s->power[i]), t = mv_mul(&product, &fk);
        mv_free(&product); mv_free(&fk);
        product = t;
    }
    MPoly q;
    if (mv_divexact(p, &product, &q) && mv_is_const(&q) && !mv_is_zero(&q)) rat_set(unit, &q.t[0].c);
    else rat_set_si(unit, 0, 1);                        // not a product of them: no rewrite
    if (!mv_is_zero(&q)) mv_free(&q);
    mv_free(&product);
}

static void free_squarefree(Squarefree* s) {
    for (int i = 0; i < s->n; i++) mv_free(&s->factor[i]);
}

Expr* answer_factored(const PFrac* f) { return answer_factored_by(f, NULL); }

// num/den as (unit·Π f^k)/(Π g^j), c's divisors first; NULL when either side is past the budget or nothing factors
Expr* answer_factored_by(const PFrac* f, const RuleContext* c) {
    if (f->num.n <= 1 && f->den.n <= 1) return NULL;   // monomials: already products of powers
    bool divisors = c && c->n_divisors > 0;
    if (!divisors && (too_large(&f->num) || too_large(&f->den))) return NULL;
    Squarefree up = { .n = 0 }, down = { .n = 0 };
    factors_of(&up, &f->num, c);
    factors_of(&down, &f->den, c);
    Rational u_up, u_down, unit;
    rat_init(&u_up); rat_init(&u_down); rat_init(&unit);
    leftover(&f->num, &up, &u_up);
    leftover(&f->den, &down, &u_down);
    Expr* out = NULL;
    bool trivial = up.n + down.n <= 1 && (up.n == 0 || up.power[0] == 1) && (down.n == 0 || down.power[0] == 1);
    if (!up.failed && !down.failed && !rat_is_zero(&u_up) && !rat_is_zero(&u_down) && !trivial) {
        rat_div(&unit, &u_up, &u_down);
        bool negative = rat_is_negative(&unit);
        if (negative) rat_neg(&unit, &unit);
        Expr* top = factors_expr(&up), *bottom = factors_expr(&down);
        if (!rat_is_one(&unit)) top = top ? create_mul(create_const_rat(&unit), top) : create_const_rat(&unit);
        out = bottom ? create_div(top ? top : create_const(1), bottom) : (top ? top : create_const(1));
        if (negative) out = create_neg(out);
    }
    free_squarefree(&up); free_squarefree(&down);
    rat_clear(&u_up); rat_clear(&u_down); rat_clear(&unit);
    return out;
}

// a fraction node written factored when that is shorter
static Expr* factored_node(const Expr* e, const RuleContext* c) {
    PFrac r;
    const char* why = NULL;
    bool node = e->type == EXPR_PFRAC || e->type == EXPR_POLY || e->type == EXPR_RATIONAL_FN;
    if (!node || !param_to_pfrac(e, &r, &why)) return NULL;
    Expr* f = answer_factored_by(&r, c);
    pq_free(&r);
    if (f && answer_cost(f) >= answer_cost(e)) { free_expr(f); f = NULL; }
    return f;
}

// d added (taken) unless it is a monomial (Yun finds those), there already, or there is no room
static void add_divisor(MPoly* all, int* n, MPoly d) {
    bool skip = d.n <= 1 || *n == MAX_DIVISORS;
    for (int i = 0; i < *n && !skip; i++) skip = mv_eq(&all[i], &d);
    if (skip) { mv_free(&d); return; }
    all[(*n)++] = d;
}

// q1·r2 − q2·r1 for bases q·x + r, primitive
static MPoly determinant(const PFrac* one, const PFrac* two) {
    MPoly q1 = mv_coeff(&one->num, 'x', 1), r1 = mv_coeff(&one->num, 'x', 0), q2 = mv_coeff(&two->num, 'x', 1), r2 = mv_coeff(&two->num, 'x', 0);
    MPoly a = mv_mul(&q1, &r2), b = mv_mul(&q2, &r1), d = mv_add(&a, &b, -1);
    Rational unit;
    rat_init(&unit);
    MPoly out = mv_is_zero(&d) ? mv_zero() : mv_primitive(&d, &unit);
    rat_clear(&unit);
    MPoly* all[] = { &q1, &r1, &q2, &r2, &a, &b, &d };
    for (int i = 0; i < 7; i++) mv_free(all[i]);
    return out;
}

// the determinants of every pair of the integrand's and e's linear factors, into all (their count)
static int divisors_of(const Expr* e, const RuleContext* c, MPoly* all) {
    RuleContext bases = { .n_bases = 0 };
    for (int i = 0; i < c->n_bases; i++) bases.bases[bases.n_bases++] = pq_copy(&c->bases[i]);
    answer_collect_bases(&bases, e);
    int n = 0;
    for (int i = 0; i < bases.n_bases; i++)
        for (int j = i + 1; j < bases.n_bases; j++) add_divisor(all, &n, determinant(&bases.bases[i], &bases.bases[j]));
    free_rule_context(&bases);
    return n;
}

Expr* rule_factored(const Expr* e, const RuleContext* c) {
    MPoly divisors[MAX_DIVISORS];
    RuleContext with = *c;                              // shallow: c's bases read only
    with.n_divisors = divisors_of(e, c, divisors);
    with.divisors = divisors;
    bool changed = false;
    Expr* out = answer_map(e, factored_node, &with, &changed);
    for (int i = 0; i < with.n_divisors; i++) mv_free(&divisors[i]);
    if (!changed) { free_expr(out); return NULL; }
    return out;
}
