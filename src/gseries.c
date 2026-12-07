// Sparse series with exact constant exponents (gseries.h). Products collect every pair of terms and sort them by
// exponent (exact signs of differences, rationals compared directly); functions split a = c0·ω^e0·(1 + u) and sum a
// Taylor series in u, whose exponents are positive, until its powers fall past the precision.
#include "gseries.h"
#include <stdlib.h>

static const char* const UNDECIDED_ORDER = "the order of two exponents could not be decided";
static const char* const NOT_PROVED = "a coefficient that could not be proved nonzero";

static bool rational_value(const PFrac* c, Rational* r) {
    if (!mv_is_const(&c->num) || !mv_is_const(&c->den)) return false;
    if (mv_is_zero(&c->num)) rat_set_si(r, 0, 1);
    else rat_div(r, &c->num.t[0].c, &c->den.t[0].c);
    return true;
}

// a − b as −1, 0, 1; 2 when undecided (ctx->f->why set)
static int compare(GCtx* ctx, const PFrac* a, const PFrac* b) {
    if (pq_eq(a, b)) return 0;
    Rational x, y;
    rat_init(&x); rat_init(&y);
    int s = 2;
    if (rational_value(a, &x) && rational_value(b, &y)) s = rat_cmp(&x, &y) < 0 ? -1 : rat_cmp(&x, &y) > 0;
    rat_clear(&x); rat_clear(&y);
    if (s != 2) return s;
    PFrac d = pq_add(a, b, -1);
    s = cf_sign(ctx->f, &d);
    pq_free(&d);
    if (s != 1 && s != -1 && s != 0) { ctx->f->why = UNDECIDED_ORDER; return 2; }
    return s;
}

// --- construction ---

static GSeries empty_series(bool exact, const PFrac* order) {
    GSeries s = { NULL, 0, exact, exact ? pq_const_si(0) : pq_copy(order) };
    return s;
}

static void push(GSeries* s, const PFrac* e, const PFrac* c) {
    s->t = realloc(s->t, sizeof(GTerm) * (size_t)(s->n + 1));
    s->t[s->n++] = (GTerm){ pq_copy(e), pq_copy(c) };
}

GSeries gs_monomial(const PFrac* c, const PFrac* e) {
    GSeries s = empty_series(true, NULL);
    if (!pq_is_zero(c)) push(&s, e, c);
    return s;
}

GSeries gs_constant(const PFrac* c) {
    PFrac zero = pq_const_si(0);
    GSeries s = gs_monomial(c, &zero);
    pq_free(&zero);
    return s;
}

GSeries gs_copy(const GSeries* a) {
    GSeries s = empty_series(a->exact, &a->order);
    for (int k = 0; k < a->n; k++) push(&s, &a->t[k].e, &a->t[k].c);
    return s;
}

void gs_free(GSeries* a) {
    for (int k = 0; k < a->n; k++) { pq_free(&a->t[k].e); pq_free(&a->t[k].c); }
    free(a->t);
    pq_free(&a->order);
    a->t = NULL; a->n = 0;
}

void gs_scale(GSeries* a, const PFrac* k) {
    for (int j = 0; j < a->n; j++) { PFrac t = pq_mul(&a->t[j].c, k); pq_free(&a->t[j].c); a->t[j].c = t; }
}

// --- normal form: sorted, like exponents joined, zeros and terms past the order dropped ---

static bool sorted(GCtx* ctx, GSeries* s) {
    for (int i = 1; i < s->n; i++)                       // insertion sort by exponent
        for (int j = i; j > 0; j--) {
            int c = compare(ctx, &s->t[j - 1].e, &s->t[j].e);
            if (c == 2) return false;
            if (c <= 0) break;
            GTerm t = s->t[j]; s->t[j] = s->t[j - 1]; s->t[j - 1] = t;
        }
    return true;
}

static bool normalized(GCtx* ctx, GSeries* s) {
    if (!sorted(ctx, s)) return false;
    int w = 0;
    for (int r = 0; r < s->n; r++) {
        if (w > 0 && pq_eq(&s->t[w - 1].e, &s->t[r].e)) {   // like exponents (sorted: equal ones adjacent)
            PFrac sum = pq_add(&s->t[w - 1].c, &s->t[r].c, 1);
            pq_free(&s->t[w - 1].c); s->t[w - 1].c = sum;
            pq_free(&s->t[r].e); pq_free(&s->t[r].c);
            continue;
        }
        s->t[w++] = s->t[r];
    }
    s->n = w;
    int keep = 0;
    for (int r = 0; r < s->n; r++) {
        bool past = false;
        if (!s->exact) { int c = compare(ctx, &s->t[r].e, &s->order); if (c == 2) return false; past = c >= 0; }
        if (past || pq_is_zero(&s->t[r].c)) { pq_free(&s->t[r].e); pq_free(&s->t[r].c); continue; }
        s->t[keep++] = s->t[r];
    }
    s->n = keep;
    return true;
}

// the smaller of two orders into *order (exact: none)
static bool min_order(GCtx* ctx, bool* exact, PFrac* order, bool b_exact, const PFrac* b) {
    if (b_exact) return true;
    if (*exact) { *exact = false; pq_free(order); *order = pq_copy(b); return true; }
    int c = compare(ctx, b, order);
    if (c == 2) return false;
    if (c < 0) { pq_free(order); *order = pq_copy(b); }
    return true;
}

// --- arithmetic ---

bool gs_add(GCtx* ctx, const GSeries* a, const GSeries* b, GSeries* out) {
    *out = gs_copy(a);
    for (int k = 0; k < b->n; k++) push(out, &b->t[k].e, &b->t[k].c);
    bool ok = min_order(ctx, &out->exact, &out->order, b->exact, &b->order) && normalized(ctx, out);
    if (!ok) gs_free(out);
    return ok;
}

// the leading exponent, 0 for an empty series
static PFrac lead_exponent(const GSeries* a) { return a->n ? pq_copy(&a->t[0].e) : pq_const_si(0); }

bool gs_mul(GCtx* ctx, const GSeries* a, const GSeries* b, GSeries* out) {
    *out = empty_series(true, NULL);
    PFrac la = lead_exponent(a), lb = lead_exponent(b);
    bool ok = true;
    if (!a->exact) { PFrac o = pq_add(&a->order, &lb, 1); ok = min_order(ctx, &out->exact, &out->order, false, &o); pq_free(&o); }
    if (ok && !b->exact) { PFrac o = pq_add(&b->order, &la, 1); ok = min_order(ctx, &out->exact, &out->order, false, &o); pq_free(&o); }
    pq_free(&la); pq_free(&lb);
    for (int i = 0; i < a->n && ok; i++)
        for (int j = 0; j < b->n; j++) {
            PFrac e = pq_add(&a->t[i].e, &b->t[j].e, 1), c = pq_mul(&a->t[i].c, &b->t[j].c);
            push(out, &e, &c);
            pq_free(&e); pq_free(&c);
        }
    ok = ok && normalized(ctx, out);
    if (!ok) gs_free(out);
    return ok;
}

// --- a = c0·ω^e0·(1 + u) ---

typedef struct {
    PFrac c0, e0;
    GSeries u;                  // exponents positive
} Split;

static void split_free(Split* s) { pq_free(&s->c0); pq_free(&s->e0); gs_free(&s->u); }

// false when a has no known term or c0 (with slower letters) is not proved nonzero
static bool split_lead(GCtx* ctx, const GSeries* a, Split* s) {
    if (!a->n) { ctx->f->why = "the leading terms cancel past the precision (irrational exponents)"; return false; }
    if (cf_has_lower(ctx->f, &a->t[0].c)) {
        int sign = cf_sign(ctx->f, &a->t[0].c);
        if (sign != 1 && sign != -1) { ctx->f->why = NOT_PROVED; return false; }
    }
    s->c0 = pq_copy(&a->t[0].c);
    s->e0 = pq_copy(&a->t[0].e);
    PFrac rel_order = a->exact ? pq_const_si(0) : pq_add(&a->order, &s->e0, -1);
    s->u = empty_series(a->exact, &rel_order);
    pq_free(&rel_order);
    for (int k = 1; k < a->n; k++) {
        PFrac e = pq_add(&a->t[k].e, &s->e0, -1), c;
        pq_div(&a->t[k].c, &s->c0, &c);
        push(&s->u, &e, &c);
        pq_free(&e); pq_free(&c);
    }
    return true;
}

typedef PFrac (*GCoef)(long k, const void* data);

enum { MAX_TAYLOR = 200 };

// Σ d_k·u^k for u with positive exponents, to the order min(u's, rel)
static bool taylor(GCtx* ctx, const GSeries* u, GCoef d, const void* data, GSeries* out) {
    bool exact = u->exact;
    PFrac order = exact ? pq_const_si(0) : pq_copy(&u->order);
    bool ok = min_order(ctx, &exact, &order, false, &ctx->rel);
    PFrac one = pq_const_si(1);
    GSeries power = gs_constant(&one);
    *out = empty_series(false, &order);
    for (long k = 0; ok && power.n; k++) {
        if (k == MAX_TAYLOR) { ctx->f->why = "too many terms in a series with irrational exponents"; ok = false; break; }
        GSeries term = gs_copy(&power), sum, next;
        PFrac dk = d(k, data);
        gs_scale(&term, &dk);
        pq_free(&dk);
        ok = gs_add(ctx, out, &term, &sum);
        gs_free(&term);
        if (ok) { gs_free(out); *out = sum; }
        if (ok) ok = gs_mul(ctx, &power, u, &next);
        if (ok) {                                       // truncated to the order
            gs_free(&power);
            power = next;
            power.exact = false; pq_free(&power.order); power.order = pq_copy(&order);
            ok = normalized(ctx, &power);
        }
    }
    gs_free(&power); pq_free(&order); pq_free(&one);
    if (!ok) gs_free(out);
    return ok;
}

// out = c·ω^e·s
static bool times_monomial(GCtx* ctx, GSeries* s, const PFrac* c, const PFrac* e) {
    GSeries m = gs_monomial(c, e), r;
    bool ok = gs_mul(ctx, &m, s, &r);
    gs_free(&m);
    if (ok) { gs_free(s); *s = r; }
    return ok;
}

static PFrac rational_term(long num, long den) { Rational r = rat_from_si(num, den); PFrac p = pq_from_mp(mv_const(&r)); rat_clear(&r); return p; }

static PFrac geometric(long k, const void* data) { (void)data; return pq_const_si(k % 2 ? -1 : 1); }

bool gs_inverse(GCtx* ctx, const GSeries* a, GSeries* out) {
    Split s;
    if (!split_lead(ctx, a, &s)) return false;
    bool ok = taylor(ctx, &s.u, geometric, NULL, out);
    if (ok) {
        PFrac one = pq_const_si(1), inv, zero = pq_const_si(0), ne = pq_add(&zero, &s.e0, -1);
        pq_div(&one, &s.c0, &inv);
        ok = times_monomial(ctx, out, &inv, &ne);
        if (!ok) gs_free(out);
        pq_free(&one); pq_free(&inv); pq_free(&zero); pq_free(&ne);
    }
    split_free(&s);
    return ok;
}

// --- functions ---

// a = c0 + u with c0 the ω^0 coefficient and u's exponents positive; false for a negative exponent (a pole)
static bool split_constant(GCtx* ctx, const GSeries* a, PFrac* c0, GSeries* u) {
    PFrac zero = pq_const_si(0);
    *c0 = pq_const_si(0);
    *u = empty_series(a->exact, &a->order);
    bool ok = true;
    for (int k = 0; k < a->n && ok; k++) {
        int c = compare(ctx, &a->t[k].e, &zero);
        if (c == 2) ok = false;
        else if (c < 0) { ok = false; ctx->f->why = "an essential singularity (a pole inside exp, sin or cos)"; }
        else if (c == 0) { pq_free(c0); *c0 = pq_copy(&a->t[k].c); }
        else push(u, &a->t[k].e, &a->t[k].c);
    }
    pq_free(&zero);
    if (!ok) { pq_free(c0); gs_free(u); }
    return ok;
}

static PFrac factorial_term(long k, const void* data) {
    (void)data;
    Rational r = rat_from_si(1, 1);
    for (long j = 2; j <= k; j++) { Rational jj = rat_from_si(j, 1); rat_div(&r, &r, &jj); rat_clear(&jj); }
    PFrac p = pq_from_mp(mv_const(&r));
    rat_clear(&r);
    return p;
}

bool gs_exp(GCtx* ctx, const GSeries* a, GSeries* out) {
    PFrac c0, e;
    GSeries u;
    if (!split_constant(ctx, a, &c0, &u)) return false;
    bool ok = cf_exp(ctx->f, &c0, &e);
    if (ok) {
        ok = taylor(ctx, &u, factorial_term, NULL, out);
        if (ok) gs_scale(out, &e);
        pq_free(&e);
    }
    pq_free(&c0); gs_free(&u);
    return ok;
}

static PFrac log_term(long k, const void* data) { (void)data; return k ? rational_term(k % 2 ? 1 : -1, k) : pq_const_si(0); }

bool gs_ln(GCtx* ctx, const GSeries* a, const PFrac* log_omega, GSeries* out) {
    Split s;
    if (!split_lead(ctx, a, &s)) return false;
    PFrac l;
    bool ok = cf_ln(ctx->f, &s.c0, &l);
    if (ok) {
        ok = taylor(ctx, &s.u, log_term, NULL, out);
        if (ok) {                                       // + ln c0 + e0·ln ω
            PFrac shift = pq_mul(&s.e0, log_omega), c = pq_add(&l, &shift, 1);
            GSeries k = gs_constant(&c), sum;
            ok = gs_add(ctx, out, &k, &sum);
            gs_free(out);
            if (ok) *out = sum;
            gs_free(&k); pq_free(&shift); pq_free(&c);
        }
        pq_free(&l);
    }
    split_free(&s);
    return ok;
}

static PFrac binomial_term(long k, const void* data) {
    const Rational* r = data;
    Rational b = rat_from_si(1, 1), t;
    rat_init(&t);
    for (long j = 0; j < k; j++) {
        Rational jj = rat_from_si(j, 1), kk = rat_from_si(j + 1, 1);
        rat_sub(&t, r, &jj);
        rat_mul(&b, &b, &t);
        rat_div(&b, &b, &kk);
        rat_clear(&jj); rat_clear(&kk);
    }
    PFrac out = pq_from_mp(mv_const(&b));
    rat_clear(&b); rat_clear(&t);
    return out;
}

bool gs_power(GCtx* ctx, const GSeries* a, const Rational* r, GSeries* out) {
    Split s;
    if (!split_lead(ctx, a, &s)) return false;
    PFrac cr;
    bool ok = cf_power(ctx->f, &s.c0, r, &cr) && taylor(ctx, &s.u, binomial_term, r, out);
    if (ok) {
        PFrac rr = pq_from_mp(mv_const(r)), e = pq_mul(&s.e0, &rr);
        ok = times_monomial(ctx, out, &cr, &e);
        if (!ok) gs_free(out);
        pq_free(&rr); pq_free(&e); pq_free(&cr);
    }
    split_free(&s);
    return ok;
}

static PFrac cos_term(long k, const void* data) {
    PFrac f = factorial_term(k, data), s = pq_const_si(k % 2 ? 0 : (k / 2) % 2 ? -1 : 1), out = pq_mul(&f, &s);
    pq_free(&f); pq_free(&s);
    return out;
}

static PFrac sin_term(long k, const void* data) {
    PFrac f = factorial_term(k, data), s = pq_const_si(k % 2 ? ((k / 2) % 2 ? -1 : 1) : 0), out = pq_mul(&f, &s);
    pq_free(&f); pq_free(&s);
    return out;
}

// x·p + y·q into *out
static bool combination(GCtx* ctx, const GSeries* p, const PFrac* x, const GSeries* q, const PFrac* y, GSeries* out) {
    GSeries a = gs_copy(p), b = gs_copy(q);
    gs_scale(&a, x); gs_scale(&b, y);
    bool ok = gs_add(ctx, &a, &b, out);
    gs_free(&a); gs_free(&b);
    return ok;
}

// sin(c0 + u) = sin c0·cos u + cos c0·sin u, cos(c0 + u) = cos c0·cos u − sin c0·sin u
bool gs_sin_cos(GCtx* ctx, const GSeries* a, GSeries* s, GSeries* c) {
    PFrac c0, sc, cc;
    GSeries u, su, cu;
    if (!split_constant(ctx, a, &c0, &u)) return false;
    bool ok = cf_sin_cos(ctx->f, &c0, &sc, &cc);
    if (ok) {
        ok = taylor(ctx, &u, sin_term, NULL, &su);
        if (ok) { ok = taylor(ctx, &u, cos_term, NULL, &cu); if (!ok) gs_free(&su); }
        if (ok) {
            ok = combination(ctx, &cu, &sc, &su, &cc, s);
            if (ok) { PFrac m = pq_const_si(-1), ns = pq_mul(&sc, &m); ok = combination(ctx, &cu, &cc, &su, &ns, c); pq_free(&m); pq_free(&ns); if (!ok) gs_free(s); }
            gs_free(&su); gs_free(&cu);
        }
        pq_free(&sc); pq_free(&cc);
    }
    pq_free(&c0); gs_free(&u);
    return ok;
}
