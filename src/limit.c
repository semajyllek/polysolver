// Series and limits from truncated series (limit.h). An expression is expanded bottom-up at a working precision W
// (each leaf known to W terms); when leading terms cancel and too few terms survive, W doubles, and when a constant
// needs a finer base (limconst.c) the expansion restarts. A limit is the leading term c·t^e: 0 for e > 0, c for
// e = 0, ±∞ by the sign of c for e < 0 (t → 0+ on each side).
#include "limit.h"
#include "series.h"
#include "paramexpr.h"
#include "strbuf.h"
#include "risch.h"
#include "algsqrt.h"
#include <stdlib.h>
#include <string.h>

enum { FIRST_WORK = 8, MAX_WORK = 256, MAX_RESTARTS = 6 };

typedef struct {
    ConstField f;
    Series x;                   // x as a series in t
    int work;                   // W
} Ctx;

static bool to_series(Ctx* c, const Expr* e, Series* out);

// --- leaves ---

static Series constant_series(const Ctx* c, const PFrac* v) { return ser_constant(v, c->work); }

static PFrac rational_pfrac(const Rational* r) { return pq_from_mp(mv_const(r)); }

// a polynomial in x: Σ a_k·x^k by Horner over the terms (descending exponents)
static Series poly_series(Ctx* c, const Polynomial* p) {
    Rational zero;
    rat_init(&zero);
    PFrac z = rational_pfrac(&zero);
    Series sum = constant_series(c, &z);
    pq_free(&z);
    rat_clear(&zero);
    int prev = p->head ? p->head->exponent : 0;
    for (const Term* t = p->head; t; t = t->next) {
        for (int k = t->exponent; k < prev; k++) { Series s = ser_mul(&sum, &c->x); ser_free(&sum); sum = s; }
        prev = t->exponent;
        PFrac a = rational_pfrac(&t->coeff);
        Series ca = constant_series(c, &a), s = ser_add(&sum, &ca, 1);
        ser_free(&sum); ser_free(&ca); pq_free(&a);
        sum = s;
    }
    for (int k = 0; k < prev; k++) { Series s = ser_mul(&sum, &c->x); ser_free(&sum); sum = s; }
    return sum;
}

// num/den, both series
static bool quotient(Ctx* c, Series* num, Series* den, Series* out) {
    Series inv;
    bool ok = ser_inverse(den, &inv);
    if (ok) { *out = ser_mul(num, &inv); ser_free(&inv); }
    else c->f.why = SER_MORE_TERMS;
    ser_free(num); ser_free(den);
    return ok;
}

static bool fraction_series(Ctx* c, const Polynomial* num, const Polynomial* den, Series* out) {
    Series n = poly_series(c, num), d = poly_series(c, den);
    return quotient(c, &n, &d, out);
}

// a fraction node free of parameters
static bool pfrac_series(Ctx* c, const PFrac* f, Series* out) {
    if (pq_has_params(f)) { c->f.why = "parameters (letters other than x) are not supported in series and limits yet"; return false; }
    Polynomial* num = mv_to_poly(&f->num), *den = mv_to_poly(&f->den);
    bool ok = fraction_series(c, num, den, out);
    free_polynomial(num); free_polynomial(den);
    return ok;
}

// trig(angle·π) constants and π itself
static bool trig_series(Ctx* c, const Expr* e, Series* out) {
    PFrac pi = cf_pi(&c->f), r = rational_pfrac(&e->trig.angle), arg = pq_mul(&pi, &r), s, co, v;
    bool ok = true;
    if (e->trig.kind == TRIG_NONE) v = pq_copy(&arg);
    else {
        ok = cf_sin_cos(&c->f, &arg, &s, &co);
        if (ok) {
            if (e->trig.kind == TRIG_SIN) v = pq_copy(&s);
            else if (e->trig.kind == TRIG_COS) v = pq_copy(&co);
            else if (e->trig.kind == TRIG_COT) ok = pq_div(&co, &s, &v);
            else { PFrac one = pq_const_si(1); ok = pq_div(&one, &s, &v); pq_free(&one); }
            pq_free(&s); pq_free(&co);
        }
    }
    if (ok) { *out = constant_series(c, &v); pq_free(&v); }
    pq_free(&pi); pq_free(&r); pq_free(&arg);
    return ok;
}

// --- operations ---

// a constant exponent as a rational; false when it depends on x
static bool constant_exponent(const Expr* e, Rational* k) {
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e, &p, &why)) return false;
    bool ok = !pq_has_x(&p) && !pq_has_params(&p);
    if (ok) { if (mv_is_zero(&p.num)) rat_set_si(k, 0, 1); else rat_div(k, &p.num.t[0].c, &p.den.t[0].c); }
    pq_free(&p);
    return ok;
}

// b^v: a constant v by ser_power, else exp(v·ln b)
static bool power_series(Ctx* c, const Expr* e, Series* out) {
    Rational k;
    rat_init(&k);
    Series b, v = { 0 }, l, p;                          // v set only when the exponent is expanded
    bool ok = to_series(c, e->binop.left, &b);
    if (ok && constant_exponent(e->binop.right, &k)) {
        ok = ser_power(&c->f, &b, &k, out);
        ser_free(&b);
    } else if (ok) {
        ok = to_series(c, e->binop.right, &v) && ser_ln(&c->f, &b, &l);
        if (ok) { p = ser_mul(&v, &l); ok = ser_exp(&c->f, &p, out); ser_free(&p); ser_free(&l); }
        ser_free(&b);
        if (v.c) ser_free(&v);
    }
    rat_clear(&k);
    return ok;
}

static bool binop_series(Ctx* c, const Expr* e, Series* out) {
    if (e->binop.op == OP_POW) return power_series(c, e, out);
    Series a, b;
    if (!to_series(c, e->binop.left, &a)) return false;
    if (!to_series(c, e->binop.right, &b)) { ser_free(&a); return false; }
    if (e->binop.op == OP_DIV) return quotient(c, &a, &b, out);
    *out = e->binop.op == OP_MUL ? ser_mul(&a, &b) : ser_add(&a, &b, e->binop.op == OP_ADD ? 1 : -1);
    ser_free(&a); ser_free(&b);
    return true;
}

static bool function_series(Ctx* c, const Expr* e, Series* out) {
    Series a, s, co;
    const Expr* arg = e->type == EXPR_LN ? e->ln_arg : e->fn_arg;
    if (!to_series(c, arg, &a)) return false;
    bool ok;
    Rational half = rat_from_si(1, 2);
    switch (e->type) {
        case EXPR_EXP: ok = ser_exp(&c->f, &a, out); break;
        case EXPR_LN: ok = ser_ln(&c->f, &a, out); break;
        case EXPR_SQRT: ok = ser_power(&c->f, &a, &half, out); break;
        case EXPR_SIN: case EXPR_COS:
            ok = ser_sin_cos(&c->f, &a, &s, &co);
            if (ok) { *out = e->type == EXPR_SIN ? s : co; ser_free(e->type == EXPR_SIN ? &co : &s); }
            break;
        default: ok = ser_inverse_function(&c->f, &a, e->type, out); break;
    }
    rat_clear(&half);
    ser_free(&a);
    return ok;
}

static bool to_series(Ctx* c, const Expr* e, Series* out) {
    switch (e->type) {
        case EXPR_CONST: { PFrac v = rational_pfrac(&e->constant); *out = constant_series(c, &v); pq_free(&v); return true; }
        case EXPR_VAR: *out = ser_copy(&c->x); return true;
        case EXPR_POLY: *out = poly_series(c, e->poly); return true;
        case EXPR_RATIONAL_FN: return fraction_series(c, e->ratfn.num, e->ratfn.den, out);
        case EXPR_PFRAC: return pfrac_series(c, e->pfrac, out);
        case EXPR_TRIG: return trig_series(c, e, out);
        case EXPR_BINOP: return binop_series(c, e, out);
        case EXPR_NEG: {                                // each coefficient negated
            if (!to_series(c, e->operand, out)) return false;
            PFrac m = pq_const_si(-1);
            for (int k = 0; k < out->count; k++) { PFrac t = pq_mul(&out->c[k], &m); pq_free(&out->c[k]); out->c[k] = t; }
            pq_free(&m);
            return true;
        }
        case EXPR_EXP: case EXPR_LN: case EXPR_SQRT: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN:
        case EXPR_ACOS: case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH:
            return function_series(c, e, out);
        case EXPR_PARAM: c->f.why = "parameters (letters other than x) are not supported in series and limits yet"; return false;
        default: c->f.why = "an expression series and limits do not take yet"; return false;
    }
}

// --- the driver ---

// x as a series in t: a + side·t at a point, side/t at ±∞
static Series x_series(Ctx* c, const LimitPoint* p, int side) {
    if (p->inf) { Series s = ser_monomial(-1, 1, c->work); if (p->inf < 0) { PFrac m = pq_const_si(-1); pq_free(&s.c[0]); s.c[0] = m; } return s; }
    PFrac a = rational_pfrac(&p->a);
    if (p->pi) { PFrac pi = cf_pi(&c->f), t = pq_mul(&a, &pi); pq_free(&a); pq_free(&pi); a = t; }
    Series ca = ser_constant(&a, c->work), t = ser_monomial(1, 1, c->work);
    if (side < 0) { PFrac m = pq_const_si(-1); pq_free(&t.c[0]); t.c[0] = m; }
    Series x = ser_add(&ca, &t, 1);
    ser_free(&ca); ser_free(&t); pq_free(&a);
    return x;
}

// the expansion with enough terms: done(s, data) says when; false with *why
typedef bool (*Enough)(const Series* s, const void* data);

static bool expanded_as_is(Ctx* c, const Expr* f, const LimitPoint* p, int side, Enough enough, const void* data, Series* out, const char** why) {
    cf_init(&c->f);
    int restarts = 0;
    for (c->work = FIRST_WORK; c->work <= MAX_WORK; ) {
        cf_clear_symbols(&c->f);
        c->x = x_series(c, p, side);
        bool ok = to_series(c, f, out);
        ser_free(&c->x);
        if (ok) ser_normalize(out);
        if (ok && enough(out, data)) return true;
        if (ok) { ser_free(out); c->work *= 2; continue; }
        if (c->f.restart && restarts++ < MAX_RESTARTS) continue;   // a finer base: the same precision again
        if (c->f.why == SER_MORE_TERMS) { c->work *= 2; continue; }
        *why = c->f.why ? c->f.why : "the expansion failed";
        return false;
    }
    *why = "the leading terms cancel past the precision budget (256 terms)";
    return false;
}

// f's canonical form when it is free of functions (sin² + cos² − 1 is 0: an identically zero part never ends the
// retries); NULL otherwise
static Expr* canonical_form(const Expr* f) {
    if (!expr_has_exp(f) && !expr_has_trig(f)) return NULL;
    const char* why = NULL;
    Expr* s = simplify_exp(f, &why);
    if (s && (expr_has_exp(s) || expr_has_trig(s) || expr_has_ln(s))) { free_expr(s); s = NULL; }
    return s;
}

static bool expanded(Ctx* c, const Expr* f, const LimitPoint* p, int side, Enough enough, const void* data, Series* out, const char** why) {
    Expr* canonical = canonical_form(f);
    if (canonical) f = canonical;
    bool ok = expanded_as_is(c, f, p, side, enough, data, out, why);
    if (canonical) free_expr(canonical);
    return ok;
}

// whether f is identically 0: its rational form, or exp/sin/cos's canonical form, is 0 (such a part's series never
// gets a leading term)
static bool identically_zero(const Expr* f) {
    PFrac p;
    const char* why = NULL;
    if (!expr_has_exp(f) && !expr_has_trig(f) && !expr_has_ln(f) && param_to_pfrac(f, &p, &why)) {
        bool zero = pq_is_zero(&p);
        pq_free(&p);
        return zero;
    }
    Expr* c = canonical_form(f);
    bool zero = false;
    if (c && param_to_pfrac(c, &p, &why)) { zero = pq_is_zero(&p); pq_free(&p); }
    if (c) free_expr(c);
    return zero;
}

// --- limits ---

static bool has_leading_term(const Series* s, const void* data) { (void)data; return s->count > 0; }

// one side's limit: kind 0 (a finite value in *value), +1 or −1 (±∞); false with *why
static bool one_side(Ctx* c, const Expr* f, const LimitPoint* p, int side, int* kind, PFrac* value, const char** why) {
    Series s;
    if (!expanded(c, f, p, side, has_leading_term, NULL, &s, why)) return false;
    bool ok = true;
    if (s.val > 0) { *kind = 0; *value = pq_const_si(0); }
    else if (s.val == 0) { *kind = 0; *value = pq_copy(&s.c[0]); }
    else {
        int sign = cf_sign(&c->f, &s.c[0]);
        ok = sign == 1 || sign == -1;
        if (ok) *kind = sign;
        else *why = "the sign of the leading coefficient is undecided";
    }
    ser_free(&s);
    return ok;
}

static char* value_text(const ConstField* f, int kind, const PFrac* value) {
    if (kind) { char* s = malloc(5); strcpy(s, kind > 0 ? "inf" : "-inf"); return s; }
    if (mv_is_const(&value->num) && mv_is_const(&value->den)) {   // a number: "-1/6", not "-(1/6)"
        Rational r;
        rat_init(&r);
        if (!mv_is_zero(&value->num)) rat_div(&r, &value->num.t[0].c, &value->den.t[0].c);
        char* s = rat_to_string(&r);
        rat_clear(&r);
        return s;
    }
    Expr* e = cf_expr(f, value);
    char* s = expr_to_string(e);
    free_expr(e);
    return s;
}

char* limit_text(const Expr* f, const LimitPoint* p, int side, const char** why) {
    if (identically_zero(f)) { char* z = malloc(2); strcpy(z, "0"); return z; }
    Ctx right = { 0 }, left = { 0 };
    int kr = 0, kl = 0;
    PFrac vr, vl;
    int first = p->inf ? 1 : side ? side : 1;          // at ±∞ there is one side
    Ctx* c1 = first > 0 ? &right : &left;
    if (!one_side(c1, f, p, first, first > 0 ? &kr : &kl, first > 0 ? &vr : &vl, why)) { cf_free(&c1->f); return NULL; }
    if (p->inf || side) {
        char* s = value_text(&c1->f, first > 0 ? kr : kl, first > 0 ? &vr : &vl);
        if ((first > 0 ? kr : kl) == 0) pq_free(first > 0 ? &vr : &vl);
        cf_free(&c1->f);
        return s;
    }
    const char* left_why = NULL;
    if (!one_side(&left, f, p, -1, &kl, &vl, &left_why)) {
        char* out = NULL;
        if (left_why == CF_NOT_REAL) {                  // real on the right only: that side's limit, said so
            char* r = value_text(&right.f, kr, &vr);
            StrBuf sb = sb_new();
            sb_appendf(&sb, "%s (from the right; not real on the left)", r);
            out = sb_finish(&sb);
            free(r);
        } else *why = left_why;
        if (!kr) pq_free(&vr);
        cf_free(&right.f); cf_free(&left.f);
        return out;
    }
    char* r = value_text(&right.f, kr, &vr), *l = value_text(&left.f, kl, &vl);
    bool same = strcmp(r, l) == 0;
    char* out;
    if (same) { out = r; free(l); }
    else {
        StrBuf sb = sb_new();
        sb_appendf(&sb, "no limit: %s from the left, %s from the right", l, r);
        out = sb_finish(&sb);
        free(l); free(r);
    }
    if (!kr) pq_free(&vr);
    if (!kl) pq_free(&vl);
    cf_free(&right.f); cf_free(&left.f);
    return out;
}

// --- series text ---

static bool reaches_order(const Series* s, const void* data) {
    const int* order = data;
    return s->val + s->count >= (long)*order * s->n;
}

// the base of the powers as text: "x", or "(x - a)" (with pi)
static char* base_text(const LimitPoint* p) {
    StrBuf sb = sb_new();
    if (p->inf || rat_is_zero(&p->a)) sb_append(&sb, "x");
    else {
        Rational m;
        rat_init(&m);
        rat_abs(&m, &p->a);
        sb_appendf(&sb, "(x %s ", rat_is_negative(&p->a) ? "+" : "-");
        if (!p->pi || !rat_is_one(&m)) sb_append_owned(&sb, rat_to_string(&m));
        if (p->pi) sb_append(&sb, rat_is_one(&m) ? "pi" : "*pi");
        sb_append(&sb, ")");
        rat_clear(&m);
    }
    return sb_finish(&sb);
}

// base^e for e > 0: "x", "x^3", "x^(3/2)"
static void append_power(StrBuf* sb, const char* base, const Rational* e) {
    sb_append(sb, base);
    if (rat_is_one(e)) return;
    bool whole = mpz_cmp_ui(mpq_denref(e->val), 1) == 0;
    sb_append(sb, whole ? "^" : "^(");
    sb_append_owned(sb, rat_to_string(e));
    if (!whole) sb_append(sb, ")");
}

// a coefficient: its sign apart, and its magnitude's text ("" for 1); *rational when it is a number p/q (num, den)
typedef struct { bool negative, unit, rational; char* text; mpz_t num, den; } Coef;

static Coef coefficient(const ConstField* f, const PFrac* c) {
    Coef k;
    k.negative = k.unit = k.rational = false;
    k.text = NULL;
    mpz_inits(k.num, k.den, NULL);
    if (mv_is_const(&c->num) && mv_is_const(&c->den)) {
        Rational r;
        rat_init(&r);
        rat_div(&r, &c->num.t[0].c, &c->den.t[0].c);
        k.negative = rat_is_negative(&r);
        rat_abs(&r, &r);
        k.rational = true;
        k.unit = rat_is_one(&r);
        mpz_set(k.num, mpq_numref(r.val)); mpz_set(k.den, mpq_denref(r.val));
        k.text = rat_to_string(&r);
        rat_clear(&r);
        return k;
    }
    Expr* e = cf_expr(f, c);
    char* t = expr_to_string(e);
    free_expr(e);
    k.negative = t[0] == '-';
    bool sum = strchr(t + 1, '+') || strstr(t + 1, " - ");
    StrBuf sb = sb_new();
    if (sum) sb_appendf(&sb, "(%s)", t); else sb_append(&sb, k.negative ? t + 1 : t);
    if (sum) k.negative = false;
    free(t);
    k.text = sb_finish(&sb);
    return k;
}

static void free_coef(Coef* k) { free(k->text); mpz_clears(k->num, k->den, NULL); }

// one term's magnitude: c·base^e near a point; c/x^e at ∞ (e > 0), c·x^(−e) there for e < 0
static void append_term(StrBuf* sb, const Coef* k, const LimitPoint* p, const char* base, const Rational* e) {
    if (rat_is_zero(e)) { sb_append(sb, k->text); return; }
    Rational m;
    rat_init(&m);
    rat_abs(&m, e);
    bool below = p->inf ? !rat_is_negative(e) : rat_is_negative(e);
    if (!below) {
        if (!k->unit) { sb_append(sb, k->text); sb_append(sb, "*"); }
        append_power(sb, base, &m);
    } else if (k->rational) {                           // p/(q*x^e)
        char* n = mpz_get_str(NULL, 10, k->num);
        sb_appendf(sb, "%s/", n);
        free(n);
        bool one = mpz_cmp_ui(k->den, 1) == 0;
        if (!one) { char* d = mpz_get_str(NULL, 10, k->den); sb_appendf(sb, "(%s*", d); free(d); }
        append_power(sb, base, &m);
        if (!one) sb_append(sb, ")");
    } else {
        sb_appendf(sb, "%s/", k->text);
        append_power(sb, base, &m);
    }
    rat_clear(&m);
}

char* series_text(const Expr* f, const LimitPoint* p, int order, const char** why) {
    if (identically_zero(f)) { char* z = malloc(2); strcpy(z, "0"); return z; }
    Ctx c = { 0 };
    Series s;
    if (!expanded(&c, f, p, 1, reaches_order, &order, &s, why)) { cf_free(&c.f); return NULL; }
    StrBuf sb = sb_new();
    char* base = base_text(p);
    bool first = true;
    for (int k = 0; k < s.count && s.val + k < (long)order * s.n; k++) {
        if (pq_is_zero(&s.c[k])) continue;
        Rational e = rat_from_si(s.val + k, s.n);
        Coef co = coefficient(&c.f, &s.c[k]);
        if (first) { if (co.negative) sb_append(&sb, "-"); }
        else sb_append(&sb, co.negative ? " - " : " + ");
        append_term(&sb, &co, p, base, &e);
        free_coef(&co);
        rat_clear(&e);
        first = false;
    }
    if (!first) sb_append(&sb, " + ");
    if (p->inf) sb_appendf(&sb, "O(1/x^%d)", order);
    else sb_appendf(&sb, "O(%s^%d)", base, order);
    free(base);
    ser_free(&s);
    cf_free(&c.f);
    return sb_finish(&sb);
}

bool expand_at(const Expr* f, const LimitPoint* p, int order, Series* out, ConstField* field, const char** why) {
    Ctx c = { 0 };
    bool ok = expanded(&c, f, p, 1, reaches_order, &order, out, why);
    *field = c.f;
    return ok;
}
