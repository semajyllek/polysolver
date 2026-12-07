// Gruntz's coefficients (limconst.h): fractions in x, the constants' letters and atoms, letters for functions of a
// slower class than ω. The rules keep the obvious identities exact so that fewer zero coefficients look nonzero:
// exp of a sum is a product, exp(k·ln u) = u^k, ln of a product a sum, ln(exp(a)) = a, sin and cos through one
// tan(c/2). A coefficient that still looks nonzero when it is not cannot give a wrong answer: every sign and every
// limit taken from it is a recursive limit (the hook), which refuses a zero function.
#include "limconst.h"
#include <stdlib.h>

static const char* const UNDECIDED = "the sign of a coefficient could not be decided";

// a letter is x or an atom
static bool lower_letter(const ConstField* f, int v) {
    if ('a' + v == 'x') return true;
    const ConstSymbol* s = cf_symbol(f, (char)('a' + v));
    return s && s->kind == CF_ATOM;
}

static bool poly_has_lower(const ConstField* f, const MPoly* p) {
    for (int t = 0; t < p->n; t++)
        for (int v = 0; v < MP_VARS; v++) if (p->t[t].e[v] && lower_letter(f, v)) return true;
    return false;
}

bool cf_has_lower(const ConstField* f, const PFrac* c) { return poly_has_lower(f, &c->num) || poly_has_lower(f, &c->den); }

static bool term_has_lower(const ConstField* f, const MTerm* m) {
    for (int v = 0; v < MP_VARS; v++) if (m->e[v] && lower_letter(f, v)) return true;
    return false;
}

// one term of a numerator over the denominator
static PFrac term_fraction(const MTerm* m, const MPoly* den) {
    MPoly t = mv_const(&m->c);
    for (int v = 0; v < MP_VARS; v++) if (m->e[v]) { MPoly s = mv_times_power(&t, (char)('a' + v), m->e[v]); mv_free(&t); t = s; }
    PFrac out;
    pq_make(t, mv_copy(den), &out);
    return out;
}

// the atom of an argument up to sign: exp(−R) = 1/exp(R), so the argument kept has a positive first coefficient
static PFrac signed_atom(ConstField* f, AtomKind kind, const PFrac* arg) {
    bool negative = arg->num.n && rat_is_negative(&arg->num.t[0].c);
    if (!negative) return cf_atom(f, kind, arg, 0);
    PFrac m = pq_const_si(-1), pos = pq_mul(arg, &m), a = cf_atom(f, kind, &pos, 0), one = pq_const_si(1), out;
    if (!pq_div(&one, &a, &out)) out = pq_const_si(0);
    pq_free(&m); pq_free(&pos); pq_free(&a); pq_free(&one);
    return out;
}

// --- exp ---

// one term k·L with L an ln atom and k rational: the atom, else NULL
static const ConstSymbol* ln_atom_term(const ConstField* f, const MTerm* m) {
    const ConstSymbol* found = NULL;
    for (int v = 0; v < MP_VARS; v++) {
        if (!m->e[v]) continue;
        const ConstSymbol* s = cf_symbol(f, (char)('a' + v));
        if (found || m->e[v] != 1 || !s || s->kind != CF_ATOM || s->atom != ATOM_LN) return NULL;
        found = s;
    }
    return found;
}

// out *= factor
static void times(PFrac* out, const PFrac* factor) { PFrac t = pq_mul(out, factor); pq_free(out); *out = t; }

// exp(k·ln u) = u^k
static bool exp_of_log(ConstField* f, const ConstSymbol* s, const Rational* k, PFrac* out) {
    PFrac p;
    bool ok = cf_power(f, s->arg, k, &p);
    if (ok) { times(out, &p); pq_free(&p); }
    return ok;
}

// exp(c) = exp(constant part)·Π u^k·exp(rest), when the denominator is a number; else one atom
bool lower_exp(ConstField* f, const PFrac* c, PFrac* out) {
    if (poly_has_lower(f, &c->den)) { *out = signed_atom(f, ATOM_EXP, c); return !f->why; }
    PFrac constant = pq_const_si(0), rest = pq_const_si(0);
    *out = pq_const_si(1);
    bool ok = true;
    for (int t = 0; t < c->num.n && ok; t++) {
        const MTerm* m = &c->num.t[t];
        const ConstSymbol* log = ln_atom_term(f, m);
        if (log) {                                      // k·ln u with k = m.c / den
            Rational k;
            rat_init(&k);
            rat_div(&k, &m->c, &c->den.t[0].c);
            ok = exp_of_log(f, log, &k, out);
            rat_clear(&k);
            continue;
        }
        PFrac piece = term_fraction(m, &c->den), *into = term_has_lower(f, m) ? &rest : &constant;
        PFrac sum = pq_add(into, &piece, 1);
        pq_free(into); pq_free(&piece);
        *into = sum;
    }
    if (ok && !pq_is_zero(&constant)) { PFrac e; ok = cf_exp(f, &constant, &e); if (ok) { times(out, &e); pq_free(&e); } }
    if (ok && !pq_is_zero(&rest)) { PFrac a = signed_atom(f, ATOM_EXP, &rest); times(out, &a); pq_free(&a); ok = !f->why; }
    pq_free(&constant); pq_free(&rest);
    if (!ok) pq_free(out);
    return ok;
}

// --- ln ---

// ln of one letter to the first power: ln x an atom, ln(exp(a)) = a, ln(u^(1/q)) = ln(u)/q, a constant's own ln
static bool ln_letter(ConstField* f, char letter, PFrac* out) {
    const ConstSymbol* s = cf_symbol(f, letter);
    PFrac l = cf_letter_power(letter, 1);
    bool ok = true;
    if (!s || s->kind != CF_ATOM) {
        if (letter == 'x') *out = cf_atom(f, ATOM_LN, &l, 0);
        else ok = cf_ln(f, &l, out);
    } else if (s->atom == ATOM_EXP) *out = pq_copy(s->arg);
    else if (s->atom == ATOM_ROOT) {
        PFrac inner, q = pq_const_si(s->prime);
        ok = lower_ln(f, s->arg, &inner);
        if (ok) { ok = pq_div(&inner, &q, out); pq_free(&inner); }
        pq_free(&q);
    } else *out = cf_atom(f, ATOM_LN, &l, 0);
    pq_free(&l);
    return ok && !f->why;
}

// sum += k·term
static void add_scaled(PFrac* sum, const PFrac* term, long k) {
    PFrac kk = pq_const_si(k), t = pq_mul(term, &kk), s = pq_add(sum, &t, 1);
    pq_free(&kk); pq_free(&t); pq_free(sum);
    *sum = s;
}

// ln|p| for a polynomial: ln of its content, of its monomial factor letter by letter, and one atom for the rest
static bool ln_poly(ConstField* f, const MPoly* p, PFrac* out) {
    int low[MP_VARS];
    for (int v = 0; v < MP_VARS; v++) {                // the monomial dividing every term
        low[v] = p->t[0].e[v];
        for (int t = 1; t < p->n; t++) if (p->t[t].e[v] < low[v]) low[v] = p->t[t].e[v];
    }
    MPoly rest = mv_copy(p);
    for (int t = 0; t < rest.n; t++) for (int v = 0; v < MP_VARS; v++) rest.t[t].e[v] -= low[v];
    Rational unit;
    rat_init(&unit);
    MPoly prim = mv_primitive(&rest, &unit);           // rest = unit·prim
    mv_free(&rest);
    PFrac u = pq_from_mp(mv_const(&unit));
    bool ok = cf_ln(f, &u, out);
    pq_free(&u);
    rat_clear(&unit);
    for (int v = 0; v < MP_VARS && ok; v++) {
        if (!low[v]) continue;
        PFrac l;
        ok = ln_letter(f, (char)('a' + v), &l);
        if (ok) { add_scaled(out, &l, low[v]); pq_free(&l); }
    }
    if (ok && !mv_is_const(&prim)) {                    // ln|prim|, prim with a positive first coefficient
        bool negative = rat_is_negative(&prim.t[0].c);
        if (negative) { Rational m = rat_from_si(-1, 1); MPoly n = mv_scale(&prim, &m); mv_free(&prim); prim = n; rat_clear(&m); }
        PFrac arg = pq_from_mp(mv_copy(&prim));
        if (!poly_has_lower(f, &prim)) { f->why = "ln of a constant outside the field"; ok = false; }
        else { PFrac a = cf_atom(f, ATOM_LN, &arg, 0); add_scaled(out, &a, 1); pq_free(&a); ok = !f->why; }
        pq_free(&arg);
    }
    mv_free(&prim);
    if (!ok) pq_free(out);
    return ok;
}

bool lower_ln(ConstField* f, const PFrac* c, PFrac* out) {
    int sign = pq_is_zero(c) ? 0 : lower_sign(f, c);   // proved nonzero: ln of a hidden zero is refused
    if (sign != 1 && sign != -1) { f->why = sign ? UNDECIDED : "ln of 0"; return false; }
    PFrac den;
    if (!ln_poly(f, &c->num, out)) return false;
    if (!ln_poly(f, &c->den, &den)) { pq_free(out); return false; }
    PFrac s = pq_add(out, &den, -1);
    pq_free(out); pq_free(&den);
    *out = s;
    return true;
}

// --- sin, cos, atan ---

// sin and cos of c through T = tan(c/2): sin c = 2T/(1 + T²), cos c = (1 − T²)/(1 + T²), so sin² + cos² = 1
bool lower_sin_cos(ConstField* f, const PFrac* c, PFrac* s, PFrac* co) {
    PFrac t = cf_atom(f, ATOM_TAN_HALF, c, 0);
    if (f->why) { pq_free(&t); return false; }
    PFrac one = pq_const_si(1), two = pq_const_si(2), t2 = pq_mul(&t, &t), den = pq_add(&one, &t2, 1);
    PFrac num_c = pq_add(&one, &t2, -1), num_s = pq_mul(&two, &t);
    bool ok = pq_div(&num_s, &den, s) && pq_div(&num_c, &den, co);
    pq_free(&t); pq_free(&one); pq_free(&two); pq_free(&t2); pq_free(&den); pq_free(&num_c); pq_free(&num_s);
    return ok;
}

bool lower_atan(ConstField* f, const PFrac* c, PFrac* out) {
    *out = signed_atom(f, ATOM_ATAN, c);               // atan(−u) is −atan(u): kept as two letters, only exactness lost
    return !f->why;
}

// --- powers ---

// c^(p/q), q > 1, c eventually positive: exp atoms by their arguments, whole powers of letters exact, the rest one
// root atom of degree q
bool lower_power(ConstField* f, const PFrac* c, const Rational* r, PFrac* out) {
    int sign = lower_sign(f, c);
    if (sign != 1) { f->why = sign == -1 ? CF_NOT_REAL : UNDECIDED; return false; }
    long q = mpz_get_si(mpq_denref(r->val)), p = mpz_get_si(mpq_numref(r->val));
    bool monomial = c->num.n == 1 && c->den.n == 1;
    if (monomial) {                                     // Π letter^e: exp atoms exactly, the rest in a root
        bool all_exp = rat_is_one(&c->num.t[0].c) && rat_is_one(&c->den.t[0].c);
        for (int v = 0; v < MP_VARS && all_exp; v++) {
            int e = c->num.t[0].e[v] - c->den.t[0].e[v];
            const ConstSymbol* s = e ? cf_symbol(f, (char)('a' + v)) : NULL;
            if (e && (!s || s->kind != CF_ATOM || s->atom != ATOM_EXP)) all_exp = false;
        }
        if (all_exp) {                                  // exp(Σ e·a)^r = exp(r·Σ e·a)
            PFrac sum = pq_const_si(0);
            for (int v = 0; v < MP_VARS; v++) {
                int e = c->num.t[0].e[v] - c->den.t[0].e[v];
                if (e) add_scaled(&sum, cf_symbol(f, (char)('a' + v))->arg, e);
            }
            PFrac rr = pq_from_mp(mv_const(r)), arg = pq_mul(&sum, &rr);
            bool ok = lower_exp(f, &arg, out);
            pq_free(&sum); pq_free(&rr); pq_free(&arg);
            return ok;
        }
    }
    PFrac root = cf_atom(f, ATOM_ROOT, c, q);
    bool ok = !f->why;
    if (ok) {
        Rational pp = rat_from_si(p, 1);
        ok = cf_power(f, &root, &pp, out);
        rat_clear(&pp);
    }
    pq_free(&root);
    return ok;
}

// --- signs ---

// a polynomial in x with constant coefficients: the sign of its leading coefficient (x → +∞)
static int eventual_sign(const ConstField* f, const MPoly* p) {
    int d = mv_degree(p, 'x');
    MPoly lc = mv_coeff(p, 'x', d);
    PFrac c = pq_from_mp(lc);
    int s = cf_sign(f, &c);
    pq_free(&c);
    return s;
}

int lower_sign(const ConstField* f, const PFrac* c) {
    bool atoms = false;
    for (int v = 0; v < MP_VARS; v++)
        if ('a' + v != 'x') {
            const ConstSymbol* s = cf_symbol(f, (char)('a' + v));
            if (s && s->kind == CF_ATOM) for (int t = 0; t < c->num.n; t++) atoms |= c->num.t[t].e[v] != 0;
            if (s && s->kind == CF_ATOM) for (int t = 0; t < c->den.n; t++) atoms |= c->den.t[t].e[v] != 0;
        }
    if (!atoms) {                                       // rational in x: the leading coefficients' signs
        int a = eventual_sign(f, &c->num), b = eventual_sign(f, &c->den);
        return (a == 1 || a == -1) && (b == 1 || b == -1) ? a * b : 2;
    }
    Expr* e = cf_expr(f, c);
    int s = f->lower->sign(f->lower->ctx, e);
    free_expr(e);
    return s;
}

// --- back to expressions ---

Expr* lower_atom_expr(const ConstField* f, const ConstSymbol* s) {
    Expr* a = cf_expr(f, s->arg);
    switch (s->atom) {
        case ATOM_EXP: return create_exp(a);
        case ATOM_LN: return create_ln(a);
        case ATOM_ATAN: return create_atan(a);
        case ATOM_ROOT: { Rational r = rat_from_si(1, s->prime); Expr* out = create_pow(a, create_const_rat(&r)); rat_clear(&r); return out; }
        case ATOM_TAN_HALF: {
            Expr* b = expr_copy(a);
            return create_div(create_sin(create_div(a, create_const(2))), create_cos(create_div(b, create_const(2))));
        }
    }
    return a;
}
