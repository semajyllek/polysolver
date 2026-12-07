// Gruntz's algorithm for the limits the series refuse (limit.h): essential singularities exp(pole) and log terms.
// The limit at a point or side is moved to x → +∞. The most rapidly varying subexpressions Ω of f are found by
// comparing ln|·| of the candidates (x and the exp(g) with g → ±∞) through recursive limits. When x is among them
// every x becomes exp(x) (moving up a level, ln(exp(g)) folded to g); otherwise one exp(g) of Ω whose argument
// holds no other is ω = exp(±g) → 0+, every exp(a) of Ω is exp(a − k·G)·ω^k with k = lim a/G rational, and f is
// expanded in ω with slower functions as coefficients (limlower.c). The leading term c0·ω^e gives 0, ±∞ by the
// sign of c0, or the limit of c0 (one class lower), each sign and limit again recursive. Every coefficient used as
// the leading term or as a divisor is proved nonzero by its sign, so a zero function never gives an answer: it is
// refused. Budgets on depth and calls keep it finite.
#include "limit.h"
#include "paramexpr.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_DEPTH = 30, MAX_CALLS = 3000 };

static const char* const BUDGET = "Gruntz's recursion went past its budget";

typedef struct {
    int kind;                   // ±1: ±∞; 0: finite
    bool zero;
    Expr* value;                // finite: a constant expression
} LimVal;

// a computed limit or sign, by the expression's printed form (failures too, with their reason)
typedef struct {
    char* key;
    bool is_sign;
    bool ok;
    LimVal v;
    int sign;
    const char* why;
} Memo;

typedef struct {
    int depth;
    int calls;
    Memo* memo;
    int n;
} Budget;

static bool limitinf(Budget* b, const Expr* e, LimVal* out, const char** why);
static int sign_inf(Budget* b, const Expr* e, const char** why);

static void limval_free(LimVal* v) { if (v->value) free_expr(v->value); v->value = NULL; }

static LimVal limval_copy(const LimVal* v) { return (LimVal){ v->kind, v->zero, v->value ? expr_copy(v->value) : NULL }; }

static const Memo* recalled(const Budget* b, const char* key, bool is_sign) {
    for (int k = 0; k < b->n; k++) if (b->memo[k].is_sign == is_sign && !strcmp(b->memo[k].key, key)) return &b->memo[k];
    return NULL;
}

// remembers a result (key taken)
static void remember(Budget* b, char* key, const Memo* m) {
    b->memo = realloc(b->memo, sizeof(Memo) * (size_t)(b->n + 1));
    b->memo[b->n] = *m;
    b->memo[b->n].key = key;
    b->memo[b->n].v = m->ok && !m->is_sign ? limval_copy(&m->v) : (LimVal){ 0, false, NULL };
    b->n++;
}

static void budget_free(Budget* b) {
    for (int k = 0; k < b->n; k++) { free(b->memo[k].key); limval_free(&b->memo[k].v); }
    free(b->memo);
}

// --- expressions ---

static bool has_x(const Expr* e) {
    switch (e->type) {
        case EXPR_VAR: return true;
        case EXPR_POLY: return polynomial_degree(e->poly) > 0;
        case EXPR_RATIONAL_FN: return polynomial_degree(e->ratfn.num) > 0 || polynomial_degree(e->ratfn.den) > 0;
        case EXPR_PFRAC: return pq_has_x(e->pfrac);
        case EXPR_BINOP: return has_x(e->binop.left) || has_x(e->binop.right);
        case EXPR_NEG: return has_x(e->operand);
        case EXPR_LN: return has_x(e->ln_arg);
        case EXPR_EXP: case EXPR_SQRT: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return has_x(e->fn_arg);
        default: return false;
    }
}

static bool is_function(const Expr* e) {
    switch (e->type) {
        case EXPR_EXP: case EXPR_SQRT: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: return true;
        default: return false;
    }
}

// a copy with ln(exp(g)) written g (after moving up, ln x is x again)
static Expr* folded(const Expr* e) {
    if (e->type == EXPR_LN && e->ln_arg->type == EXPR_EXP) return folded(e->ln_arg->fn_arg);
    if (e->type == EXPR_LN) return create_ln(folded(e->ln_arg));
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, folded(e->binop.left), folded(e->binop.right));
    if (e->type == EXPR_NEG) return create_neg(folded(e->operand));
    if (is_function(e)) return create_function(e->type, folded(e->fn_arg));
    return expr_copy(e);
}

// x → exp(x): the same limit at +∞, one level up
static Expr* moved_up(const Expr* e) {
    Expr* X = create_exp(create_var("x"));
    Expr* s = expr_subst_x(e, X);
    Expr* out = folded(s);
    free_expr(X); free_expr(s);
    return out;
}

// a constant expression as a rational; false otherwise
static bool rational_of(const Expr* e, Rational* out) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e, &p, &why)) return false;
    bool ok = mv_is_const(&p.num) && mv_is_const(&p.den);
    if (ok && mv_is_zero(&p.num)) rat_set_si(out, 0, 1);
    else if (ok) rat_div(out, &p.num.t[0].c, &p.den.t[0].c);
    pq_free(&p);
    return ok;
}

// --- rational functions of x: degrees and leading coefficients ---

static bool lc_of(const MPoly* p, Rational* lc, int* degree) {
    *degree = mv_degree(p, 'x');
    MPoly c = mv_coeff(p, 'x', *degree);
    bool ok = mv_is_const(&c) && !mv_is_zero(&c);
    if (ok) rat_set(lc, &c.t[0].c);
    mv_free(&c);
    return ok;
}

// f free of functions and letters: its limit (and sign) at +∞ from the degrees; false when it is not one
static bool rational_limit(const Expr* e, LimVal* out, int* sign) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e, &p, &why)) return false;
    Rational a, b;
    rat_init(&a); rat_init(&b);
    int da, db;
    bool ok = !pq_has_params(&p) && !pq_is_zero(&p) && lc_of(&p.num, &a, &da) && lc_of(&p.den, &b, &db);
    if (ok) {
        *sign = mpq_sgn(a.val) * mpq_sgn(b.val);
        out->kind = da > db ? *sign : 0;
        out->zero = da < db;
        rat_div(&a, &a, &b);
        out->value = da == db ? create_const_rat(&a) : da < db ? create_const(0) : NULL;
    }
    if (!ok && pq_is_zero(&p) && !pq_has_params(&p)) { ok = true; *sign = 0; out->kind = 0; out->zero = true; out->value = create_const(0); }
    rat_clear(&a); rat_clear(&b);
    pq_free(&p);
    return ok;
}

// --- most rapidly varying subexpressions ---

typedef struct {
    char* key;                  // the printed form
    const Expr* node;           // an exp node; NULL for x
} MrvItem;

typedef struct {
    MrvItem* item;
    int n;
} Mrv;

static void mrv_free(Mrv* m) {
    for (int k = 0; k < m->n; k++) free(m->item[k].key);
    free(m->item);
    m->item = NULL; m->n = 0;
}

static bool mrv_has(const Mrv* m, const char* key) {
    for (int k = 0; k < m->n; k++) if (!strcmp(m->item[k].key, key)) return true;
    return false;
}

static bool mrv_has_x(const Mrv* m) { return mrv_has(m, "x"); }

// adds key (taken) unless present
static void mrv_add(Mrv* m, char* key, const Expr* node) {
    if (mrv_has(m, key)) { free(key); return; }
    m->item = realloc(m->item, sizeof(MrvItem) * (size_t)(m->n + 1));
    m->item[m->n++] = (MrvItem){ key, node };
}

// into ∪ from, from emptied
static void mrv_union(Mrv* into, Mrv* from) {
    for (int k = 0; k < from->n; k++) mrv_add(into, from->item[k].key, from->item[k].node);
    free(from->item);
    from->item = NULL; from->n = 0;
}

// ln of an element: ln x, or g for exp(g)
static Expr* log_of(const MrvItem* it) { return it->node ? expr_copy(it->node->fn_arg) : create_ln(create_var("x")); }

// the faster of two classes, or both when they are one class (lim ln|a| / ln|b| finite and nonzero)
static bool mrv_max(Budget* b, Mrv* a, Mrv* c, const char** why) {
    if (!c->n) return true;
    if (!a->n) { mrv_union(a, c); return true; }
    for (int k = 0; k < c->n; k++) if (mrv_has(a, c->item[k].key)) { mrv_union(a, c); return true; }
    Expr* ratio = create_div(log_of(&a->item[0]), log_of(&c->item[0]));
    LimVal v = { 0 };
    bool ok = limitinf(b, ratio, &v, why);
    free_expr(ratio);
    if (!ok) return false;
    if (v.kind) mrv_free(c);                            // a faster
    else if (v.zero) { mrv_free(a); *a = *c; c->item = NULL; c->n = 0; }
    else mrv_union(a, c);
    limval_free(&v);
    return true;
}

static bool mrv(Budget* b, const Expr* e, Mrv* out, const char** why);

static bool mrv_pair(Budget* b, const Expr* l, const Expr* r, Mrv* out, const char** why) {
    Mrv right = { 0 };
    if (!mrv(b, l, out, why)) return false;
    bool ok = mrv(b, r, &right, why) && mrv_max(b, out, &right, why);
    mrv_free(&right);
    return ok;
}

// exp(g): in the set when g → ±∞, against the set of g
static bool mrv_exp(Budget* b, const Expr* e, Mrv* out, const char** why) {
    LimVal v = { 0 };
    if (!limitinf(b, e->fn_arg, &v, why)) return false;
    bool infinite = v.kind != 0;
    limval_free(&v);
    if (!mrv(b, e->fn_arg, out, why)) return false;
    if (!infinite) return true;
    Mrv self = { 0 };
    mrv_add(&self, expr_to_string(e), e);
    bool ok = mrv_max(b, out, &self, why);
    mrv_free(&self);
    return ok;
}

static bool mrv(Budget* b, const Expr* e, Mrv* out, const char** why) {
    out->item = NULL; out->n = 0;
    if (!has_x(e)) return true;
    switch (e->type) {
        case EXPR_VAR: case EXPR_POLY: case EXPR_RATIONAL_FN: case EXPR_PFRAC: { char* x = malloc(2); strcpy(x, "x"); mrv_add(out, x, NULL); return true; }
        case EXPR_BINOP:
            if (e->binop.op == OP_POW) return mrv(b, e->binop.left, out, why);   // constant exponents (normalized)
            return mrv_pair(b, e->binop.left, e->binop.right, out, why);
        case EXPR_NEG: return mrv(b, e->operand, out, why);
        case EXPR_LN: return mrv(b, e->ln_arg, out, why);
        case EXPR_EXP: return mrv_exp(b, e, out, why);
        default: return mrv(b, e->fn_arg, out, why);
    }
}

// --- the rewrite in ω ---

// whether e holds a node printed as key
static bool holds(const Expr* e, const char* key) {
    if (e->type == EXPR_EXP) { char* s = expr_to_string(e); bool same = !strcmp(s, key); free(s); if (same) return true; }
    if (e->type == EXPR_BINOP) return holds(e->binop.left, key) || holds(e->binop.right, key);
    if (e->type == EXPR_NEG) return holds(e->operand, key);
    if (e->type == EXPR_LN) return holds(e->ln_arg, key);
    return is_function(e) && holds(e->fn_arg, key);
}

// an element whose argument holds no other element (one exists: nesting is a tree)
static const MrvItem* innermost(const Mrv* m) {
    for (int k = 0; k < m->n; k++) {
        bool free_of_others = true;
        for (int j = 0; j < m->n && free_of_others; j++) if (j != k && holds(m->item[k].node->fn_arg, m->item[j].key)) free_of_others = false;
        if (free_of_others) return &m->item[k];
    }
    return NULL;
}

typedef struct {
    Expr** k;                   // per element of the set: k as a constant expression
    const Mrv* set;
    Omega* w;
} Rewrite;

// every occurrence of an element of the set in e, with its k
static void collect(const Expr* e, Rewrite* r) {
    if (e->type == EXPR_EXP) {
        char* s = expr_to_string(e);
        for (int j = 0; j < r->set->n; j++)
            if (!strcmp(s, r->set->item[j].key)) {
                r->w->terms = realloc(r->w->terms, sizeof(OmegaTerm) * (size_t)(r->w->n + 1));
                OmegaTerm* t = &r->w->terms[r->w->n++];
                t->node = e;
                rat_init(&t->k);
                if (!rational_of(r->k[j], &t->k)) r->w->general = true;
                t->k_value = expr_copy(r->k[j]);
            }
        free(s);
    }
    if (e->type == EXPR_BINOP) { collect(e->binop.left, r); collect(e->binop.right, r); }
    else if (e->type == EXPR_NEG) collect(e->operand, r);
    else if (e->type == EXPR_LN) collect(e->ln_arg, r);
    else if (is_function(e)) collect(e->fn_arg, r);
}

static void omega_free(Omega* w) {
    for (int k = 0; k < w->n; k++) { rat_clear(&w->terms[k].k); free_expr(w->terms[k].k_value); }
    free(w->terms);
}

// k = lim a/G for an element exp(a), G = g_sign·g: a finite nonzero constant (irrational ones take the sparse series)
static bool ratio_of(Budget* b, const MrvItem* it, const Omega* w, Expr** k, const char** why) {
    Expr* G = w->g_sign > 0 ? expr_copy(w->g) : create_neg(expr_copy(w->g));
    Expr* q = create_div(expr_copy(it->node->fn_arg), G);
    LimVal v = { 0 };
    bool ok = limitinf(b, q, &v, why);
    free_expr(q);
    if (ok && (v.kind || v.zero)) { ok = false; *why = "two elements of the fastest class that do not compare"; }
    if (ok) { *k = v.value; v.value = NULL; }
    limval_free(&v);
    return ok;
}

static int sign_hook(void* ctx, const Expr* e) {
    const char* why = NULL;
    return sign_inf((Budget*)ctx, e, &why);
}

// ω and the rewrite of the set's elements; false with *why
static bool build_omega(Budget* b, const Expr* e, const Mrv* set, Omega* w, const char** why) {
    *w = (Omega){ NULL, 0, NULL, 1, { sign_hook, b }, false };
    if (!set->n) return true;
    const MrvItem* inner = innermost(set);
    if (!inner) { *why = "no element of the fastest class free of the others"; return false; }
    LimVal v = { 0 };
    if (!limitinf(b, inner->node->fn_arg, &v, why)) return false;
    w->g = inner->node->fn_arg;
    w->g_sign = -v.kind;                               // ω = exp(G), G → −∞
    limval_free(&v);
    Expr** k = calloc((size_t)set->n, sizeof(Expr*));
    bool ok = true;
    for (int j = 0; j < set->n && ok; j++) ok = ratio_of(b, &set->item[j], w, &k[j], why);
    if (ok) { Rewrite r = { k, set, w }; collect(e, &r); }
    for (int j = 0; j < set->n; j++) if (k[j]) free_expr(k[j]);
    free(k);
    return ok;
}

// the leading term c0·ω^e0 of e (x not in its fastest class) and the proved sign of c0
static bool leading(Budget* b, const Expr* e, const Mrv* set, Lead* lead, int* sign, const char** why) {
    Omega w;
    if (!build_omega(b, e, set, &w, why)) { omega_free(&w); return false; }
    bool ok = omega_lead(e, &w, lead, why);
    if (ok) {
        *sign = cf_sign(&lead->f, &lead->c0);
        ok = *sign == 1 || *sign == -1;
        if (!ok) { *why = "the sign of a leading coefficient could not be decided"; pq_free(&lead->c0); cf_free(&lead->f); }
    }
    omega_free(&w);
    return ok;
}

// --- limits and signs at +∞ ---

static bool enter(Budget* b, const char** why) {
    if (b->depth >= MAX_DEPTH || b->calls >= MAX_CALLS) { *why = BUDGET; return false; }
    b->depth++; b->calls++;
    return true;
}

// the node of e printed as key, or NULL
static const Expr* find_node(const Expr* e, const char* key) {
    if (e->type == EXPR_EXP) { char* s = expr_to_string(e); bool same = !strcmp(s, key); free(s); if (same) return e; }
    const Expr* found = NULL;
    if (e->type == EXPR_BINOP) { found = find_node(e->binop.left, key); if (!found) found = find_node(e->binop.right, key); }
    else if (e->type == EXPR_NEG) found = find_node(e->operand, key);
    else if (e->type == EXPR_LN) found = find_node(e->ln_arg, key);
    else if (is_function(e)) found = find_node(e->fn_arg, key);
    return found;
}

// the set moved up with e (x → exp(x)), not computed again: comparing x with exp(x) would come back here; false
// when an element is gone from the moved expression (ln(exp(·)) folded), and the set is then found anew
static bool set_moved_up(const Mrv* set, const Expr* up, Mrv* out) {
    *out = (Mrv){ NULL, 0 };
    for (int k = 0; k < set->n; k++) {
        Expr* e = set->item[k].node ? moved_up(set->item[k].node) : create_exp(create_var("x"));
        char* key = expr_to_string(e);
        free_expr(e);
        const Expr* node = find_node(up, key);
        if (!node) { free(key); mrv_free(out); return false; }
        mrv_add(out, key, node);
    }
    return true;
}

// e moved up until x is not in its fastest set: *owned the expression (freed by the caller), *set its set
static bool fastest(Budget* b, const Expr* e, Expr** owned, Mrv* set, const char** why) {
    *owned = expr_copy(e);
    if (!mrv(b, *owned, set, why)) { mrv_free(set); free_expr(*owned); return false; }
    for (int level = 0; mrv_has_x(set); level++) {
        if (level == MAX_DEPTH) { *why = BUDGET; mrv_free(set); free_expr(*owned); return false; }
        Expr* up = moved_up(*owned);
        Mrv next;
        bool kept = set_moved_up(set, up, &next);
        mrv_free(set);
        free_expr(*owned);
        *owned = up;
        if (kept) *set = next;
        else if (!mrv(b, up, set, why)) { mrv_free(set); free_expr(up); return false; }
    }
    return true;
}

// the limit read off a leading term
static bool from_lead(Budget* b, Lead* lead, int sign, LimVal* out, const char** why) {
    bool ok = true;
    *out = (LimVal){ 0, false, NULL };
    if (lead->power_sign > 0) { out->zero = true; out->value = create_const(0); }
    else if (lead->power_sign < 0) out->kind = sign;
    else {
        Expr* c0 = cf_expr(&lead->f, &lead->c0);
        if (!has_x(c0)) out->value = c0;              // a constant: the limit
        else { ok = limitinf(b, c0, out, why); free_expr(c0); }   // the limit of c0, one class lower
    }
    return ok;
}

static bool limit_body(Budget* b, const Expr* e, LimVal* out, const char** why) {
    int sign;
    if (rational_limit(e, out, &sign)) return true;
    Mrv set = { 0 };
    Expr* m;
    if (!fastest(b, e, &m, &set, why)) return false;
    Lead lead;
    bool ok = leading(b, m, &set, &lead, &sign, why);
    if (ok) { ok = from_lead(b, &lead, sign, out, why); pq_free(&lead.c0); cf_free(&lead.f); }
    mrv_free(&set);
    free_expr(m);
    return ok;
}

static bool limitinf(Budget* b, const Expr* e, LimVal* out, const char** why) {
    *out = (LimVal){ 0, false, NULL };
    char* key = expr_to_string(e);
    const Memo* m = recalled(b, key, false);
    if (m) { free(key); if (m->ok) *out = limval_copy(&m->v); else *why = m->why; return m->ok; }
    if (!enter(b, why)) { free(key); return false; }
    bool ok = limit_body(b, e, out, why);
    b->depth--;
    if (*why == BUDGET && !ok) { free(key); return false; }   // a budget refusal is not the expression's
    Memo r = { NULL, false, ok, *out, 0, ok ? NULL : *why };
    remember(b, key, &r);
    return ok;
}

// a sign read off the form: exp is positive, as are x and sums, products and quotients of positive terms; 0 when
// the form does not say
static int structural_sign(const Expr* e) {
    switch (e->type) {
        case EXPR_EXP: case EXPR_VAR: return 1;
        case EXPR_CONST: return mpq_sgn(e->constant.val);
        case EXPR_NEG: return -structural_sign(e->operand);
        case EXPR_BINOP: {
            int l = structural_sign(e->binop.left), r = structural_sign(e->binop.right);
            if (e->binop.op == OP_MUL || e->binop.op == OP_DIV) return l * r;
            if (e->binop.op == OP_ADD) return l == r ? l : 0;
            if (e->binop.op == OP_SUB) return l == -r ? l : 0;
            return e->binop.op == OP_POW && l == 1 ? 1 : 0;   // a positive base: a positive power
        }
        default: return 0;
    }
}

static int sign_body(Budget* b, const Expr* e, const char** why) {
    LimVal v = { 0 };
    int sign = structural_sign(e);
    if (sign) return sign;
    if (rational_limit(e, &v, &sign)) { limval_free(&v); return sign ? sign : 2; }
    Mrv set = { 0 };
    Expr* m;
    if (!fastest(b, e, &m, &set, why)) return 2;
    Lead lead;
    if (leading(b, m, &set, &lead, &sign, why)) { pq_free(&lead.c0); cf_free(&lead.f); }
    else sign = 2;
    mrv_free(&set);
    free_expr(m);
    return sign;
}

// the eventual sign of e as x → +∞: ±1, or 2 when it is not proved (a zero function is never signed)
static int sign_inf(Budget* b, const Expr* e, const char** why) {
    char* key = expr_to_string(e);
    const Memo* m = recalled(b, key, true);
    if (m) { free(key); if (m->sign == 2) *why = m->why; return m->sign; }
    if (!enter(b, why)) { free(key); return 2; }
    const char* local = NULL;
    int s = sign_body(b, e, &local);
    b->depth--;
    if (s == 2 && local) *why = local;
    if (s == 2 && local == BUDGET) { free(key); return s; }
    Memo r = { NULL, true, s != 2, { 0, false, NULL }, s, local };
    remember(b, key, &r);
    return s;
}

// --- normalization: powers with x in the exponent as exp(v·ln b) ---

static bool normalized(Budget* b, const Expr* e, Expr** out, const char** why);

// a rational exponent stays a power (its series are exact); x or an irrational constant makes b^v = exp(v·ln b)
static bool constant_exponent(const Expr* v) {
    Rational r;
    rat_init(&r);
    bool rational = !has_x(v) && rational_of(v, &r);
    rat_clear(&r);
    return rational;
}

static bool power_normalized(Budget* b, const Expr* e, Expr** out, const char** why) {
    Expr *base, *exponent;
    if (!normalized(b, e->binop.left, &base, why)) return false;
    if (!normalized(b, e->binop.right, &exponent, why)) { free_expr(base); return false; }
    if (constant_exponent(e->binop.right)) { *out = create_pow(base, exponent); return true; }
    int sign = sign_inf(b, base, why);                 // b^v = exp(v·ln b) needs b > 0
    if (sign != 1) {
        if (sign == -1) *why = "a negative base with x or an irrational number in the exponent (not real)";
        else if (*why != BUDGET) *why = "a base with x in the exponent that could not be proved positive";
        free_expr(base); free_expr(exponent);
        return false;
    }
    *out = create_exp(create_mul(exponent, create_ln(base)));
    return true;
}

// ln(u^c) = c·ln u for a constant c (ln|·| on both sides), ln(sqrt(u)) = ln(u)/2, ln(exp(g)) = g; NULL otherwise
static Expr* log_of_power(const Expr* a) {
    if (a->type == EXPR_EXP) return expr_copy(a->fn_arg);
    if (a->type == EXPR_SQRT) return create_div(create_ln(expr_copy(a->fn_arg)), create_const(2));
    if (a->type == EXPR_BINOP && a->binop.op == OP_POW && !has_x(a->binop.right))
        return create_mul(expr_copy(a->binop.right), create_ln(expr_copy(a->binop.left)));
    return NULL;
}

// asinh and acosh of an argument tending to ±∞ as logarithms (their series refuse poles): asinh u = ±ln(±u +
// sqrt(u² + 1)) by the sign of the limit (no cancellation), acosh u = ln(u + sqrt(u² − 1)) at +∞; NULL otherwise
static Expr* inverse_as_log(Budget* b, const Expr* e, const char** why) {
    if (e->type != EXPR_ASINH && e->type != EXPR_ACOSH) return NULL;
    LimVal v = { 0 };
    if (!limitinf(b, e->fn_arg, &v, why)) return NULL;
    int kind = v.kind;
    limval_free(&v);
    if (!kind || (e->type == EXPR_ACOSH && kind < 0)) return NULL;
    Expr* u = kind > 0 ? expr_copy(e->fn_arg) : create_neg(expr_copy(e->fn_arg));
    Expr* square = create_pow(expr_copy(u), create_const(2));
    Expr* root = create_sqrt(e->type == EXPR_ASINH ? create_add(square, create_const(1)) : create_sub(square, create_const(1)));
    Expr* log = create_ln(create_add(u, root));
    return kind > 0 ? log : create_neg(log);
}

static bool normalized(Budget* b, const Expr* e, Expr** out, const char** why) {
    if (e->type == EXPR_BINOP && e->binop.op == OP_POW) return power_normalized(b, e, out, why);
    Expr* rewritten = e->type == EXPR_LN ? log_of_power(e->ln_arg) : inverse_as_log(b, e, why);
    if (rewritten) { bool ok = normalized(b, rewritten, out, why); free_expr(rewritten); return ok; }
    if (e->type == EXPR_BINOP) {
        Expr *l, *r;
        if (!normalized(b, e->binop.left, &l, why)) return false;
        if (!normalized(b, e->binop.right, &r, why)) { free_expr(l); return false; }
        *out = create_binop_expr(e->binop.op, l, r);
        return true;
    }
    const Expr* arg = e->type == EXPR_NEG ? e->operand : e->type == EXPR_LN ? e->ln_arg : is_function(e) ? e->fn_arg : NULL;
    if (!arg) { *out = expr_copy(e); return true; }
    Expr* a;
    if (!normalized(b, arg, &a, why)) return false;
    *out = e->type == EXPR_NEG ? create_neg(a) : e->type == EXPR_LN ? create_ln(a) : create_function(e->type, a);
    return true;
}

// --- the entry ---

// f at x → p from a side as a limit at +∞: x = a ± 1/x, or −x at −∞
static Expr* at_infinity(const Expr* f, const LimitPoint* p, int side) {
    Expr* X;
    if (p->inf > 0) return expr_copy(f);
    if (p->inf < 0) X = create_neg(create_var("x"));
    else {
        Expr* a = create_const_rat(&p->a);
        if (p->pi) a = create_mul(a, create_pi());
        Expr* step = create_div(create_const(1), create_var("x"));
        X = side > 0 ? create_add(a, step) : create_sub(a, step);
    }
    Expr* out = expr_subst_x(f, X);
    free_expr(X);
    return out;
}

// 1/exp(−a) written exp(a) (atoms keep one sign of their argument)
static Expr* tidied(const Expr* e) {
    bool reciprocal = e->type == EXPR_BINOP && e->binop.op == OP_DIV && e->binop.left->type == EXPR_CONST &&
                      rat_is_one(&e->binop.left->constant) && e->binop.right->type == EXPR_EXP;
    const Expr* arg = reciprocal ? e->binop.right->fn_arg : NULL;
    if (arg && arg->type == EXPR_NEG) return create_exp(tidied(arg->operand));
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, tidied(e->binop.left), tidied(e->binop.right));
    if (e->type == EXPR_NEG) return create_neg(tidied(e->operand));
    if (e->type == EXPR_LN) return create_ln(tidied(e->ln_arg));
    if (is_function(e)) return create_function(e->type, tidied(e->fn_arg));
    return expr_copy(e);
}

static char* value_string(const Expr* value) {
    Rational r;
    rat_init(&r);
    Expr* v = tidied(value);
    char* s = rational_of(v, &r) ? rat_to_string(&r) : expr_to_string(v);
    free_expr(v);
    rat_clear(&r);
    return s;
}

bool gruntz_side(const Expr* f, const LimitPoint* p, int side, int* kind, char** value, const char** why) {
    Budget b = { 0, 0, NULL, 0 };
    Expr* g = at_infinity(f, p, side), *n;
    bool ok = normalized(&b, g, &n, why);
    free_expr(g);
    if (!ok) { budget_free(&b); return false; }
    LimVal v = { 0 };
    ok = limitinf(&b, n, &v, why);
    free_expr(n);
    if (ok) { *kind = v.kind; *value = v.kind ? NULL : value_string(v.value); }
    limval_free(&v);
    budget_free(&b);
    return ok;
}
