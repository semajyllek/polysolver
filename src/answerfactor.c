// The factoring rule of --simplify: a fraction in x and the parameters written as a product of squarefree powers, as
// Rubi writes its coefficients: a³b³d³ − 3a²b⁴cd² + 3ab⁵c²d − b⁶c³ is b³·(a·d − b·c)³. Each polynomial is taken
// apart by Yun's algorithm in one letter (x first), after its content in that letter, which is taken apart the same
// way in the letters left. Kept where it prints shorter.
#include "answerrules.h"
#include "answersimp.h"
#include "paramexpr.h"
#include <stdlib.h>

enum { MAX_FACTORS = 24, MAX_TERMS = 120, MAX_LETTERS = 4 };   // past these the gcds take too long for a rewrite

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

// num/den as (unit·Π f^k)/(Π g^j); NULL when either side is past the budget or nothing factors
Expr* answer_factored(const PFrac* f) {
    if (f->num.n <= 1 && f->den.n <= 1) return NULL;   // monomials: already products of powers
    if (too_large(&f->num) || too_large(&f->den)) return NULL;
    Squarefree up = { .n = 0 }, down = { .n = 0 };
    squarefree(&up, &f->num);
    squarefree(&down, &f->den);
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
    (void)c;
    PFrac r;
    const char* why = NULL;
    bool node = e->type == EXPR_PFRAC || e->type == EXPR_POLY || e->type == EXPR_RATIONAL_FN;
    if (!node || !param_to_pfrac(e, &r, &why)) return NULL;
    Expr* f = answer_factored(&r);
    pq_free(&r);
    if (f && answer_cost(f) >= answer_cost(e)) { free_expr(f); f = NULL; }
    return f;
}

Expr* rule_factored(const Expr* e, const RuleContext* c) {
    bool changed = false;
    Expr* out = answer_map(e, factored_node, c, &changed);
    if (!changed) { free_expr(out); return NULL; }
    return out;
}
