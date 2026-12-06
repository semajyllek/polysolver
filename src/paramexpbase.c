// Powers B^V of a base B in the parameters (no x) with x in the exponent V (Rubi's F^(c·(a + b·x))): B^V = exp(V·L)
// with L a spare letter standing for ln B, integrated by the other routes (paramexp.c, paramsubst.c), then put back:
//   exp(W0 + Σ Lᵢ·Vᵢ) as exp(W0)·Π Bᵢ^Vᵢ, every other Lᵢ as ln(Bᵢ),
//   a condition or key Σ kᵢ·Lᵢ (rational kᵢ, scaled to integers) as Π_{k>0} Bᵢ^kᵢ − Π_{k<0} Bᵢ^(−kᵢ): the same sign
//   for Bᵢ > 0, ln being increasing (L ≠ 0 is B ≠ 1, L_a + L_b ≠ 0 is a·b ≠ 1),
//   a special value Lᵢ = 0 as b = 1 for a base that is one letter b (other special values in L dropped).
// B^V is real for B > 0 only: a base letter is assumed positive, and every case states B > 0 unless the user assumed
// it. Anything else in L (a key such as 1 + L·a) refuses the whole integral.
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_BASES = 4, MAX_KEY_POWER = 12 };

typedef struct {
    MPoly base[MAX_BASES];          // each base as a polynomial in the parameters
    char* text[MAX_BASES];          // as printed, to find it again
    char letter[MAX_BASES];         // the letter standing for its ln
    int n;
    bool failed;                    // a base that is not a polynomial in the parameters, or too many bases
} Bases;

static void bases_free(Bases* b) {
    for (int i = 0; i < b->n; i++) { mv_free(&b->base[i]); free(b->text[i]); }
}

// --- finding the powers ---

// e as a fraction over K(x), or false
static bool fraction_of(const Expr* e, PFrac* out) {
    const char* why = NULL;
    return param_to_pfrac(e, out, &why);
}

static bool fraction_has_x(const PFrac* f) { return mv_degree(&f->num, 'x') > 0 || mv_degree(&f->den, 'x') > 0; }

// whether e is B^V with B free of x and with a parameter, and V a fraction in x
static bool is_symbolic_power(const Expr* e) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW || !expr_has_param(e->binop.left)) return false;
    PFrac base, exponent;
    if (!fraction_of(e->binop.left, &base)) return false;
    bool ok = !fraction_has_x(&base);
    pq_free(&base);
    if (!ok || !fraction_of(e->binop.right, &exponent)) return false;
    ok = fraction_has_x(&exponent);
    pq_free(&exponent);
    return ok;
}

// the index of e's base among b's, added when new; -1 when it cannot be
static int base_index(const Expr* base, Bases* b) {
    char* text = expr_to_string(base);
    for (int i = 0; i < b->n; i++) if (strcmp(b->text[i], text) == 0) { free(text); return i; }
    PFrac f;                                            // a polynomial: its denominator is the constant 1
    bool polynomial = b->n < MAX_BASES && fraction_of(base, &f);
    if (polynomial && !mv_is_const(&f.den)) { pq_free(&f); polynomial = false; }
    if (!polynomial) { free(text); b->failed = true; return -1; }
    b->base[b->n] = mv_copy(&f.num);
    pq_free(&f);
    b->text[b->n] = text;
    return b->n++;
}

// every symbolic power's base collected in b
static void collect(const Expr* e, Bases* b) {
    if (b->failed) return;
    if (is_symbolic_power(e)) { base_index(e->binop.left, b); return; }
    switch (e->type) {
        case EXPR_BINOP: collect(e->binop.left, b); collect(e->binop.right, b); return;
        case EXPR_NEG: collect(e->operand, b); return;
        case EXPR_LN: collect(e->ln_arg, b); return;
        case EXPR_SQRT: case EXPR_ATAN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: collect(e->fn_arg, b); return;
        default: if (is_inverse_function(e->type)) collect(e->fn_arg, b); return;
    }
}

bool param_has_symbolic_bases(const Expr* e) {
    Bases b = { .n = 0, .failed = false };
    collect(e, &b);
    bool found = b.n > 0 && !b.failed;
    bases_free(&b);
    return found;
}

// spare letters for the logs, none of them in e
static bool choose_letters(const Expr* e, Bases* b) {
    bool used[MP_VARS] = { false };
    param_letters_in(e, used);
    const char* l = "zywvutsrqponmlkjhgfdcba";
    for (int i = 0; i < b->n; i++) {
        while (*l && used[*l - 'a']) l++;
        if (!*l) return false;
        b->letter[i] = *l++;
    }
    return true;
}

// --- the rewrite B^V -> exp(V·L) ---

static Expr* letter_expr(char letter) {
    char name[2] = { letter, 0 };
    return create_var(name);
}

// a constant exponent q of e as a fraction, or false
static bool constant_exponent(const Expr* e, PFrac* q) {
    if (!fraction_of(e, q)) return false;
    if (mv_is_const(&q->num) && mv_is_const(&q->den)) return true;
    pq_free(q);
    return false;
}

// exp(w)^q = exp(q·w), exp(w) taken (B^V > 0: exact)
static Expr* exp_power(Expr* exponential, Expr* q) {
    Expr* out = create_exp(create_mul(q, expr_copy(exponential->fn_arg)));
    free_expr(exponential);
    return out;
}

static Expr* rewritten(const Expr* e, Bases* b);

// a power with its base rewritten: exp(w)^q folded when q is a constant, u^0 = 1
static Expr* rewritten_power(const Expr* e, Bases* b) {
    PFrac q;
    bool constant = constant_exponent(e->binop.right, &q), zero = constant && mv_is_zero(&q.num);
    if (constant) pq_free(&q);
    if (zero) return create_const(1);                   // x^0
    Expr* base = rewritten(e->binop.left, b);
    if (base->type == EXPR_EXP && constant) return exp_power(base, expr_copy(e->binop.right));
    return create_pow(base, rewritten(e->binop.right, b));
}

static Expr* rewritten(const Expr* e, Bases* b) {
    if (is_symbolic_power(e)) {                         // B^V = exp(V·L)
        int i = base_index(e->binop.left, b);
        return create_exp(create_mul(expr_copy(e->binop.right), letter_expr(b->letter[i])));
    }
    switch (e->type) {
        case EXPR_BINOP:
            if (e->binop.op == OP_POW) return rewritten_power(e, b);
            return create_binop_expr(e->binop.op, rewritten(e->binop.left, b), rewritten(e->binop.right, b));
        case EXPR_NEG: return create_neg(rewritten(e->operand, b));
        case EXPR_LN: return create_ln(rewritten(e->ln_arg, b));
        case EXPR_SQRT: {                               // sqrt(exp(w)) = exp(w/2)
            Expr* inner = rewritten(e->fn_arg, b);
            return inner->type == EXPR_EXP ? exp_power(inner, create_div(create_const(1), create_const(2))) : create_sqrt(inner);
        }
        case EXPR_ATAN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: return create_function(e->type, rewritten(e->fn_arg, b));
        default: return is_inverse_function(e->type) ? create_function(e->type, rewritten(e->fn_arg, b)) : expr_copy(e);
    }
}

// --- putting the logs back ---

typedef struct {
    const Bases* b;
    bool present[MAX_BASES];        // the bases still in the integrand (not fixed by a special value)
    const ParamAssumptions* assume; // the user's
} Back;

static bool poly_has_logs(const MPoly* p, const Bases* b) {
    for (int i = 0; i < b->n; i++) if (mv_degree(p, b->letter[i]) > 0) return true;
    return false;
}

static bool fraction_has_logs(const PFrac* f, const Bases* b) { return poly_has_logs(&f->num, b) || poly_has_logs(&f->den, b); }

static Expr* base_expr(const Bases* b, int i) { return param_expr(pq_from_mp(mv_copy(&b->base[i]))); }

static Expr* ln_power(const Bases* b, int i, int k) {
    Expr* ln = create_ln(base_expr(b, i));
    return k == 1 ? ln : create_pow(ln, create_const(k));
}

// ±1 for a constant e = ±1, else 0
static int unit_sign(const Expr* e) {
    PFrac f;
    if (!fraction_of(e, &f)) return 0;
    const MPoly* n = &f.num;
    bool unit = mv_is_const(&f.den) && n->n == 1 && mv_is_const(n) && mpz_cmpabs_ui(mpq_numref(n->t[0].c.val), 1) == 0
                && mpz_cmp_ui(mpq_denref(n->t[0].c.val), 1) == 0;
    int sign = unit ? mpq_sgn(n->t[0].c.val) : 0;
    pq_free(&f);
    return sign;
}

// c·logs, without a factor ±1 (both taken)
static Expr* times_logs(Expr* c, Expr* logs) {
    int sign = unit_sign(c);
    if (!sign) return create_mul(c, logs);
    free_expr(c);
    return sign > 0 ? logs : create_neg(logs);
}

// Σ (c/divisor)·Π ln(Bᵢ)^kᵢ for p = Σ c·Π Lᵢ^kᵢ, the letters from i on
static Expr* logs_written(const MPoly* p, const Bases* b, int i, const MPoly* divisor) {
    if (i == b->n) {
        PFrac c;
        pq_make(mv_copy(p), mv_copy(divisor), &c);
        return param_expr(c);
    }
    Expr* sum = NULL;
    for (int k = 0; k <= mv_degree(p, b->letter[i]); k++) {
        MPoly c = mv_coeff(p, b->letter[i], k);
        if (!mv_is_zero(&c)) {
            Expr* term = logs_written(&c, b, i + 1, divisor);
            if (k > 0) term = times_logs(term, ln_power(b, i, k));
            sum = sum ? create_add(sum, term) : term;
        }
        mv_free(&c);
    }
    return sum ? sum : create_const(0);
}

// a fraction with logs: its numerator over its denominator, each written in ln(Bᵢ)
static Expr* fraction_written(const PFrac* f, const Bases* b) {
    MPoly one = mv_const_si(1);
    Expr* out;
    if (!poly_has_logs(&f->den, b)) out = logs_written(&f->num, b, 0, &f->den);
    else out = create_div(logs_written(&f->num, b, 0, &one), logs_written(&f->den, b, 0, &one));
    mv_free(&one);
    return out;
}

// p with every log letter set to 0
static MPoly without_logs(const MPoly* p, const Bases* b) {
    MPoly out = mv_copy(p);
    for (int i = 0; i < b->n; i++) { MPoly c = mv_coeff(&out, b->letter[i], 0); mv_free(&out); out = c; }
    return out;
}

// exp(W0 + Σ Lᵢ·Vᵢ) as exp(W0)·Π Bᵢ^Vᵢ; NULL when W is not of that form
static Expr* powers_back(const PFrac* w, const Bases* b) {
    if (poly_has_logs(&w->den, b)) return NULL;
    Expr* out = NULL;
    for (int i = 0; i < b->n; i++) {
        if (mv_degree(&w->num, b->letter[i]) > 1) { if (out) free_expr(out); return NULL; }
        MPoly v = mv_coeff(&w->num, b->letter[i], 1);
        bool cross = poly_has_logs(&v, b);
        PFrac exponent;
        if (!cross && !mv_is_zero(&v)) {
            pq_make(mv_copy(&v), mv_copy(&w->den), &exponent);
            Expr* power = create_pow(base_expr(b, i), param_expr(exponent));
            out = out ? create_mul(out, power) : power;
        }
        mv_free(&v);
        if (cross) { if (out) free_expr(out); return NULL; }
    }
    MPoly rest = without_logs(&w->num, b);
    if (!mv_is_zero(&rest)) {
        PFrac w0;
        pq_make(mv_copy(&rest), mv_copy(&w->den), &w0);
        Expr* exponential = create_exp(param_expr(w0));
        out = out ? create_mul(exponential, out) : exponential;
    }
    mv_free(&rest);
    return out ? out : create_const(1);
}

static Expr* answer_back(const Expr* e, const Bases* b);

// a one-argument function with its argument put back
static Expr* function_back(const Expr* e, const Bases* b) {
    Expr* inner = answer_back(e->type == EXPR_LN ? e->ln_arg : e->fn_arg, b);
    if (!inner) return NULL;
    return e->type == EXPR_LN ? create_ln(inner) : create_function(e->type, inner);
}

// exp(W): powers when W has logs
static Expr* exp_back(const Expr* e, const Bases* b) {
    PFrac w;
    if (!fraction_of(e->fn_arg, &w)) return function_back(e, b);
    Expr* out = fraction_has_logs(&w, b) ? powers_back(&w, b) : function_back(e, b);
    pq_free(&w);
    return out;
}

// e with the logs written ln(Bᵢ) and exp(… Lᵢ …) as powers; NULL when it cannot be
static Expr* answer_back(const Expr* e, const Bases* b) {
    switch (e->type) {
        case EXPR_PARAM:
            for (int i = 0; i < b->n; i++) if (e->var_name[0] == b->letter[i]) return ln_power(b, i, 1);
            return expr_copy(e);
        case EXPR_PFRAC: return fraction_has_logs(e->pfrac, b) ? fraction_written(e->pfrac, b) : expr_copy(e);
        case EXPR_EXP: return exp_back(e, b);
        case EXPR_BINOP: {
            Expr *l = answer_back(e->binop.left, b), *r = l ? answer_back(e->binop.right, b) : NULL;
            if (l && r) return create_binop_expr(e->binop.op, l, r);
            if (l) free_expr(l);
            return NULL;
        }
        case EXPR_NEG: { Expr* inner = answer_back(e->operand, b); return inner ? create_neg(inner) : NULL; }
        case EXPR_LN: case EXPR_SQRT: case EXPR_ATAN: case EXPR_SIN: case EXPR_COS: return function_back(e, b);
        default: return is_inverse_function(e->type) ? function_back(e, b) : expr_copy(e);
    }
}

// --- conditions and keys ---

// the base whose log is letter, or -1
static int letter_base(const Bases* b, char letter) {
    for (int i = 0; i < b->n; i++) if (b->letter[i] == letter) return i;
    return -1;
}


// the integer multiple of p's coefficients (rational kᵢ of Σ kᵢ·Lᵢ) in ks, scaled by the lcm of their denominators;
// false when p is not of that form or a kᵢ is too large
static bool log_coefficients(const MPoly* p, const Bases* b, long ks[MAX_BASES]) {
    mpz_t lcm;
    mpz_init_set_ui(lcm, 1);
    for (int t = 0; t < p->n; t++) mpz_lcm(lcm, lcm, mpq_denref(p->t[t].c.val));
    bool ok = true;
    for (int i = 0; i < b->n; i++) ks[i] = 0;
    for (int t = 0; t < p->n && ok; t++) {
        int degree = 0, at = -1;                        // one log letter to the first power, nothing else
        for (int k = 0; k < MP_VARS; k++) if (p->t[t].e[k]) { degree += p->t[t].e[k]; at = k; }
        int i = degree == 1 ? letter_base(b, (char)('a' + at)) : -1;
        ok = i >= 0;
        if (!ok) break;
        mpq_t k;
        mpq_init(k);
        mpq_set_z(k, lcm);
        mpq_mul(k, k, p->t[t].c.val);                   // an integer: lcm is a multiple of the denominator
        ok = mpz_cmpabs_ui(mpq_numref(k), MAX_KEY_POWER) <= 0;
        if (ok) ks[i] = mpz_get_si(mpq_numref(k));
        mpq_clear(k);
    }
    mpz_clear(lcm);
    return ok;
}

// Π Bᵢ^|kᵢ| over the kᵢ of one sign
static MPoly signed_product(const Bases* b, const long ks[MAX_BASES], int sign) {
    MPoly out = mv_const_si(1);
    for (int i = 0; i < b->n; i++) {
        if (ks[i] * sign <= 0) continue;
        MPoly power = mv_pow(&b->base[i], (unsigned)labs(ks[i])), next = mv_mul(&out, &power);
        mv_free(&power); mv_free(&out);
        out = next;
    }
    return out;
}

// p without logs, with the sign of p for positive bases; false when it has logs in another form
static bool key_back(const MPoly* p, const Bases* b, MPoly* out) {
    if (!poly_has_logs(p, b)) { *out = mv_copy(p); return true; }
    long ks[MAX_BASES];
    if (!log_coefficients(p, b, ks)) return false;
    MPoly up = signed_product(b, ks, 1), down = signed_product(b, ks, -1);
    *out = mv_add(&up, &down, -1);
    mv_free(&up); mv_free(&down);
    return true;
}

// --- the whole integral ---

static bool integral_back(ParamIntegral* r, const Back* back);

// whether the user assumed base i positive
static bool assumed_positive(const Back* back, int i) {
    const MPoly* p = &back->b->base[i];
    for (int k = 0; k < MP_VARS; k++) {
        MPoly v = mv_var((char)('a' + k));
        bool letter = mv_is_letter((char)('a' + k)) && mv_eq(p, &v);
        mv_free(&v);
        if (letter) return back->assume->sign[k] > 0;
    }
    return false;
}

// a case's answer and keys put back, with B > 0 for each base still present
static bool case_back(ParamCase* c, const Back* back) {
    const Bases* b = back->b;
    Expr* answer = answer_back(c->answer, b);
    if (!answer) return false;
    free_expr(c->answer);
    c->answer = answer;
    for (int k = 0; k < c->n_signs; k++) {              // a key in the logs: one without them, the same sign
        if (!poly_has_logs(&c->signs[k].poly, b)) continue;
        MPoly p;
        if (!key_back(&c->signs[k].poly, b, &p)) return false;
        bool constant = mv_is_const(&p);
        if (constant) { mv_free(&p); return false; }
        mv_free(&c->signs[k].poly);
        c->signs[k].poly = p;
    }
    for (int i = 0; i < b->n; i++) {
        if (!back->present[i] || assumed_positive(back, i)) continue;
        c->signs = realloc(c->signs, (size_t)(c->n_signs + 1) * sizeof(ParamSign));
        c->signs[c->n_signs++] = (ParamSign){ mv_copy(&b->base[i]), 1 };
    }
    return true;
}

// the conditions put back: a nonzero constant dropped, a zero one or another form fails
static bool conditions_back(ParamIntegral* r, const Bases* b) {
    int kept = 0;
    bool ok = true;
    for (int i = 0; i < r->n_nonzero; i++) {
        MPoly p = mv_zero();
        bool had = poly_has_logs(&r->nonzero[i], b);
        if (ok && !key_back(&r->nonzero[i], b, &p)) ok = false;
        if (ok && had && mv_is_zero(&p)) ok = false;
        mv_free(&r->nonzero[i]);
        if (ok && !(had && mv_is_const(&p))) r->nonzero[kept++] = p;
        else mv_free(&p);
    }
    r->n_nonzero = kept;
    return ok;
}

// the letter that base i is, or 0
static char base_letter(const Bases* b, int i) {
    for (char l = 'a'; l <= 'z'; l++) {
        if (!mv_is_letter(l)) continue;
        MPoly v = mv_var(l);
        bool same = mv_eq(&b->base[i], &v);
        mv_free(&v);
        if (same) return l;
    }
    return 0;
}

static bool is_base_letter(const Bases* b, char letter) {
    for (int i = 0; i < b->n; i++) if (base_letter(b, i) == letter) return true;
    return false;
}

// one special value put back (L = 0 as b = 1); false when it is dropped
static bool special_back(ParamSpecial* s, const Back* back) {
    const Bases* b = back->b;
    Back inner = *back;
    int i = letter_base(b, s->letter);
    if (i >= 0) {                                       // ln B = 0: B = 1 for a letter base
        char l = base_letter(b, i);
        if (!l || !mv_is_zero(&s->value)) return false;
        s->letter = l;
        mv_free(&s->value);
        s->value = mv_const_si(1);
        inner.present[i] = false;
    } else if (is_base_letter(b, s->letter) || poly_has_logs(&s->value, b)) return false;
    return integral_back(&s->integral, &inner);
}

static void specials_back(ParamIntegral* r, const Back* back) {
    int kept = 0;
    for (int i = 0; i < r->n_specials; i++) {
        ParamSpecial* s = &r->specials[i];
        if (special_back(s, back)) { r->specials[kept++] = *s; continue; }
        mv_free(&s->value);
        free_param_integral(&s->integral);
    }
    r->n_specials = kept;
}

static bool integral_back(ParamIntegral* r, const Back* back) {
    for (int i = 0; i < r->n_cases; i++) if (!case_back(&r->cases[i], back)) return false;
    if (!conditions_back(r, back->b)) return false;
    specials_back(r, back);
    return true;
}

// the assumptions with each letter base positive; false when one is assumed negative
static bool with_positive_bases(const ParamAssumptions* assume, const Bases* b, ParamAssumptions* out) {
    *out = *assume;
    for (int i = 0; i < b->n; i++) {
        char l = base_letter(b, i);
        if (!l) continue;
        if (assume->sign[l - 'a'] < 0) return false;
        out->sign[l - 'a'] = 1;
    }
    return true;
}

bool integrate_symbolic_bases(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    *out = (ParamIntegral){ 0 };
    Bases b = { .n = 0, .failed = false };
    collect(e, &b);
    ParamAssumptions positive;
    if (b.failed || !choose_letters(e, &b)) out->reason = "a power whose base is not a polynomial in the parameters, or too many bases";
    else if (!with_positive_bases(assume, &b, &positive)) out->reason = "a power of x-dependent exponent with a negative base";
    if (out->reason) { bases_free(&b); return false; }
    Expr* exponentials = rewritten(e, &b);
    bool ok = integrate_params_top(exponentials, &positive, out);
    free_expr(exponentials);
    Back back = { &b, { true, true, true, true }, assume };
    if (ok && !integral_back(out, &back)) {
        free_param_integral(out);
        out->reason = "a power with a symbolic base whose answer has its logarithm in a condition";
        ok = false;
    }
    bases_free(&b);
    return ok;
}
