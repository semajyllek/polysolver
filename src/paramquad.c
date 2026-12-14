// ∫ f dx with parameters when f is rational in x and sqrt(Q), Q = α·x² + β·x + γ (one radicand, powers Q^(k/2)), by
// Euler's substitutions:
//   E1 (α > 0): sqrt(Q) = t − s·x, s² = α: x = (t² − γ)/(β + 2s·t), sqrt(Q) = (s·t² + β·t + s·γ)/(β + 2s·t),
//               dx = 2·(s·t² + β·t + s·γ)/(β + 2s·t)² dt, and t = sqrt(Q) + s·x back;
//   E2 (γ > 0): sqrt(Q) = x·t + r, r² = γ: x = (2r·t − β)/(α − t²), sqrt(Q) = (r·t² − β·t + α·r)/(α − t²),
//               dx = 2·(r·t² − β·t + α·r)/(α − t²)² dt, and t = (sqrt(Q) − r)/x back.
// When α (γ) is a square in K, s (r) is in K. Otherwise it is a new letter, assumed positive, with only Q's coefficient
// written s² (so the identity holds for every s, and s = sqrt(α) may be put in at the end): each fraction in s becomes
// A + B·sqrt(α) through the conjugate, and the conditions in s become conditions in α (the even part, or the norm).
// The cases: α > 0 by E1, α < 0 by E2 for γ > 0 (with β = 0 and γ < 0 the integrand is real nowhere); anything else
// is refused, so no case is left out silently.
#include "paramquad.h"
#include "paramexpr.h"
#include <stdlib.h>
#include <string.h>

// the radicand: its coefficients, and the powers seen
typedef struct {
    PFrac q, alpha, beta, gamma;
    bool has_q;
    const char* why;
} Radicand;

typedef enum { EULER_1, EULER_2 } Euler;

// one substitution: E1 with root² = α or E2 with root² = γ; root a letter (letter != 0) or an element of K
typedef struct {
    const Radicand* R;
    Euler kind;
    char letter;                    // the new letter, 0 when root is in K
    PFrac root;
    bool tie;                       // value = c·l written root² in the integrand (tied)
    const PFrac* value;             // the letter's square when root = m·letter (NULL: α for E1, γ for E2, root = letter)
} Substitution;

// s² for the new letter s
static const PFrac* letter_value(const Substitution* S) {
    return S->value ? S->value : S->kind == EULER_1 ? &S->R->alpha : &S->R->gamma;
}

// --- the radicand ---

// a square root's exponent k/2 for sqrt or a power with exponent k/2 (k odd); false for other nodes
bool quad_half_power(const Expr* e, long* k) {
    if (e->type == EXPR_SQRT) { *k = 1; return true; }
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW) return false;
    PFrac p;
    const char* why = NULL;
    if (!param_to_pfrac(e->binop.right, &p, &why)) return false;
    bool ok = mv_is_const(&p.num) && mv_is_const(&p.den) && p.num.n == 1;
    if (ok) {
        Rational r;
        rat_init(&r);
        rat_div(&r, &p.num.t[0].c, &p.den.t[0].c);
        ok = mpz_cmp_ui(mpq_denref(r.val), 2) == 0;
        if (ok) *k = mpz_get_si(mpq_numref(r.val));
        rat_clear(&r);
    }
    pq_free(&p);
    return ok;
}

const Expr* quad_root_base(const Expr* e) { return e->type == EXPR_SQRT ? e->fn_arg : e->binop.left; }

// the coefficient of x^k, as an element of K
static PFrac coefficient(const PFrac* q, int k) {
    PFrac c;
    pq_make(mv_coeff(&q->num, 'x', k), mv_copy(&q->den), &c);
    return c;
}

static void add_radicand(Radicand* R, const Expr* base) {
    PFrac q;
    const char* why = NULL;
    if (!param_to_pfrac(base, &q, &why)) { R->why = why; return; }
    bool quadratic = mv_degree(&q.num, 'x') == 2 && mv_degree(&q.den, 'x') <= 0;
    if (!quadratic || (R->has_q && !pq_eq(&q, &R->q))) { pq_free(&q); R->why = "roots other than one square root of a quadratic"; return; }
    if (R->has_q) { pq_free(&q); return; }
    R->q = q;
    R->has_q = true;
    R->alpha = coefficient(&q, 2); R->beta = coefficient(&q, 1); R->gamma = coefficient(&q, 0);
}

// every square root collected; other roots or functions end it
static void collect(Radicand* R, const Expr* e) {
    long k;
    if (R->why) return;
    if (quad_half_power(e, &k)) { add_radicand(R, quad_root_base(e)); return; }
    switch (e->type) {
        case EXPR_BINOP: collect(R, e->binop.left); collect(R, e->binop.right); return;
        case EXPR_NEG: collect(R, e->operand); return;
        case EXPR_CONST: case EXPR_VAR: case EXPR_PARAM: case EXPR_PFRAC: case EXPR_POLY: case EXPR_RATIONAL_FN: return;
        default: R->why = "functions together with the square root of a quadratic (with parameters)"; return;
    }
}

static void radicand_free(Radicand* R) {
    if (!R->has_q) return;
    pq_free(&R->q); pq_free(&R->alpha); pq_free(&R->beta); pq_free(&R->gamma);
}

// --- the substitution's fractions in t (the x slot) ---

static PFrac t_power(int k) {
    MPoly one = mv_const_si(1);
    PFrac p = pq_from_mp(mv_times_power(&one, 'x', k));
    mv_free(&one);
    return p;
}

// a·t² + b·t + c
static PFrac quadratic_in_t(const PFrac* coeffs[3]) {
    PFrac sum = pq_const_si(0);
    for (int k = 0; k < 3; k++) {
        PFrac tk = t_power(2 - k), term = pq_mul(coeffs[k], &tk), s = pq_add(&sum, &term, 1);
        pq_free(&tk); pq_free(&term); pq_free(&sum);
        sum = s;
    }
    return sum;
}

// the pieces of a substitution: x, sqrt(Q) and dx/dt as fractions in t
typedef struct {
    PFrac x, y, dx;
} Pieces;

static void pieces_free(Pieces* p) { pq_free(&p->x); pq_free(&p->y); pq_free(&p->dx); }

// E1: x = (t² − γ)/(β + 2s·t), y = (s·t² + β·t + s·γ)/(β + 2s·t), dx = 2y/(β + 2s·t)
// E2: x = (2r·t − β)/(α − t²), y = (r·t² − β·t + α·r)/(α − t²), dx = 2y/(α − t²)
static Pieces pieces_of(const Substitution* S) {
    const Radicand* R = S->R;
    PFrac zero = pq_const_si(0), one = pq_const_si(1), two = pq_const_si(2), minus = pq_const_si(-1);
    PFrac m_beta = pq_add(&zero, &R->beta, -1), m_gamma = pq_add(&zero, &R->gamma, -1), two_root = pq_mul(&two, &S->root);
    PFrac rg = pq_mul(&S->root, S->kind == EULER_1 ? &R->gamma : &R->alpha);
    PFrac top, ytop, bottom;
    if (S->kind == EULER_1) {
        top = quadratic_in_t((const PFrac*[3]){ &one, &zero, &m_gamma });
        ytop = quadratic_in_t((const PFrac*[3]){ &S->root, &R->beta, &rg });
        bottom = quadratic_in_t((const PFrac*[3]){ &zero, &two_root, &R->beta });
    } else {
        top = quadratic_in_t((const PFrac*[3]){ &zero, &two_root, &m_beta });
        ytop = quadratic_in_t((const PFrac*[3]){ &S->root, &m_beta, &rg });
        bottom = quadratic_in_t((const PFrac*[3]){ &minus, &zero, &R->alpha });
    }
    Pieces p;
    PFrac twice_y;
    pq_div(&top, &bottom, &p.x);
    pq_div(&ytop, &bottom, &p.y);
    twice_y = pq_mul(&two, &p.y);
    pq_div(&twice_y, &bottom, &p.dx);
    PFrac* all[] = { &zero, &one, &two, &minus, &m_beta, &m_gamma, &two_root, &rg, &top, &ytop, &bottom, &twice_y };
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) pq_free(all[i]);
    return p;
}

// --- the integrand in t ---

typedef struct {
    const Radicand* R;
    Expr* x;                        // x(t)
    PFrac y;                        // sqrt(Q)(t)
} InT;

static Expr* in_t(const InT* s, const Expr* e) {
    long k;
    if (quad_half_power(e, &k)) {                             // Q^(k/2) = y^k
        PFrac yk;
        if (!pq_pow(&s->y, k, &yk)) return create_div(create_const(1), create_const(0));   // never: y ≠ 0 for γ ≠ 0
        return param_expr(yk);
    }
    switch (e->type) {
        case EXPR_VAR: return expr_copy(s->x);
        case EXPR_PFRAC: case EXPR_POLY: case EXPR_RATIONAL_FN: return param_subst_x(e, s->x);
        case EXPR_BINOP: return create_binop_expr(e->binop.op, in_t(s, e->binop.left), in_t(s, e->binop.right));
        case EXPR_NEG: return create_neg(in_t(s, e->operand));
        default: return expr_copy(e);
    }
}

// --- the letter put back: s = sqrt(value) ---

typedef struct {
    char letter;
    const PFrac* value;             // s² = value, free of x
} LetterRoot;

// p with each s^(2k + parity) written value^k (the other powers dropped), as a fraction
static PFrac letter_part(const MPoly* p, const LetterRoot* L, int parity);

// the same as a polynomial over value's denominator d to the power top = ⌊deg/2⌋: Σ c·n^j·d^(top − j) for value = n/d
// (polynomial arithmetic only: no gcd until the caller's one reduction)
typedef struct {
    MPoly num;
    int top;                        // the result is num/d^top
    const PFrac* value;             // n/d
} OverPower;

static OverPower letter_part_poly(const MPoly* p, const LetterRoot* L, int parity) {
    int top = mv_degree(p, L->letter) / 2;
    OverPower out = { mv_zero(), top < 0 ? 0 : top, L->value };
    for (int k = parity; k <= mv_degree(p, L->letter); k += 2) {
        MPoly c = mv_coeff(p, L->letter, k), nj = mv_pow(&L->value->num, (unsigned)(k / 2)), dj = mv_pow(&L->value->den, (unsigned)(out.top - k / 2));
        MPoly t1 = mv_mul(&c, &nj), t2 = mv_mul(&t1, &dj), sum = mv_add(&out.num, &t2, 1);
        mv_free(&c); mv_free(&nj); mv_free(&dj); mv_free(&t1); mv_free(&t2); mv_free(&out.num);
        out.num = sum;
    }
    return out;
}

// x/y for parts over powers of d: x.num·d^(y.top − x.top)/y.num, reduced once
static bool over_power_div(const OverPower* x, const OverPower* y, PFrac* out) {
    const PFrac* value = x->value;
    int shift = y->top - x->top;
    MPoly dpow = mv_pow(&value->den, (unsigned)(shift > 0 ? shift : -shift));
    MPoly num = shift >= 0 ? mv_mul(&x->num, &dpow) : mv_copy(&x->num), den = shift < 0 ? mv_mul(&y->num, &dpow) : mv_copy(&y->num);
    mv_free(&dpow);
    return pq_make(num, den, out);
}

static PFrac letter_part(const MPoly* p, const LetterRoot* L, int parity) {
    OverPower op = letter_part_poly(p, L, parity), one = { mv_const_si(1), 0, L->value };
    PFrac out;
    over_power_div(&op, &one, &out);
    mv_free(&op.num); mv_free(&one.num);
    return out;
}

// p(−s)
static MPoly letter_reflected(const MPoly* p, char letter) {
    MPoly out = mv_copy(p);
    for (int i = 0; i < out.n; i++) if (out.t[i].e[letter - 'a'] % 2) rat_neg(&out.t[i].c, &out.t[i].c);
    return out;
}

// A + B·s
typedef struct {
    PFrac a, b;
    bool ok;                        // false when the conjugate's norm is 0 at s² = value (a pole there)
} Split;

// n(s)/d(s) as A + B·s, A and B free of s (through the conjugate d(−s))
static Split letter_split(const PFrac* r, const LetterRoot* L) {
    MPoly dr = letter_reflected(&r->den, L->letter), num = mv_mul(&r->num, &dr), den = mv_mul(&r->den, &dr);
    OverPower e = letter_part_poly(&num, L, 0), o = letter_part_poly(&num, L, 1), d = letter_part_poly(&den, L, 0);
    Split out = { .ok = !mv_is_zero(&d.num) };
    if (out.ok) {                                         // the odd part carries one more s: o/d·s
        over_power_div(&e, &d, &out.a);
        over_power_div(&o, &d, &out.b);
    }
    mv_free(&dr); mv_free(&num); mv_free(&den);
    mv_free(&e.num); mv_free(&o.num); mv_free(&d.num);
    return out;
}

static Expr* root_of(const LetterRoot* L) { return create_sqrt(param_expr(pq_copy(L->value))); }

// op(l, r) when both exist, NULL otherwise (both taken)
static Expr* both_or_null(BinOp op, Expr* l, Expr* r) {
    if (l && r) return create_binop_expr(op, l, r);
    if (l) free_expr(l);
    if (r) free_expr(r);
    return NULL;
}

// e with the letter written sqrt(value) everywhere; NULL when a fraction has a pole at s² = value
static Expr* without_letter(const Expr* e, const LetterRoot* L) {
    if (e->type == EXPR_PFRAC) {
        Split sp = letter_split(e->pfrac, L);
        if (!sp.ok) return NULL;
        PFrac one = pq_const_si(1);
        bool unit = pq_eq(&sp.b, &one);
        pq_free(&one);
        Expr* out = pq_is_zero(&sp.b) ? NULL : unit ? root_of(L) : create_mul(param_expr(pq_copy(&sp.b)), root_of(L));
        if (!pq_is_zero(&sp.a)) out = out ? create_add(param_expr(pq_copy(&sp.a)), out) : param_expr(pq_copy(&sp.a));
        pq_free(&sp.a); pq_free(&sp.b);
        return out ? out : create_const(0);
    }
    if (e->type == EXPR_PARAM && e->var_name[0] == L->letter) return root_of(L);
    if (e->type == EXPR_BINOP) return both_or_null(e->binop.op, without_letter(e->binop.left, L), without_letter(e->binop.right, L));
    Expr* inner = NULL;
    switch (e->type) {
        case EXPR_NEG: return (inner = without_letter(e->operand, L)) ? create_neg(inner) : NULL;
        case EXPR_LN: return (inner = without_letter(e->ln_arg, L)) ? create_ln(inner) : NULL;
        case EXPR_ATAN: case EXPR_ATANH: case EXPR_SQRT: case EXPR_ASIN:
            return (inner = without_letter(e->fn_arg, L)) ? create_function(e->type, inner) : NULL;
        default: return expr_copy(e);
    }
}

// num·den of a fraction, primitive with a positive sign kept: its sign and zeros as one polynomial (f taken)
static MPoly sign_polynomial(PFrac f) {
    MPoly prod = mv_mul(&f.num, &f.den), out;
    Rational unit;
    rat_init(&unit);
    out = mv_primitive(&prod, &unit);
    if (rat_is_negative(&unit)) { MPoly z = mv_zero(), neg = mv_add(&z, &out, -1); mv_free(&out); out = neg; }
    rat_clear(&unit); mv_free(&prod); pq_free(&f);
    return out;
}

// a key p(s) without s: the even part when there is no odd one, the odd one when there is no even one (s > 0);
// false when it has both
static bool letter_free_key(const MPoly* p, const LetterRoot* L, MPoly* out) {
    PFrac e = letter_part(p, L, 0), o = letter_part(p, L, 1);
    bool ok = pq_is_zero(&o) || pq_is_zero(&e);
    if (ok) *out = sign_polynomial(pq_is_zero(&o) ? pq_copy(&e) : pq_copy(&o));
    pq_free(&e); pq_free(&o);
    return ok;
}

// a condition p(s) ≠ 0 without s: as a key when it can be, else the norm E² − value·O² (nonzero implies p's)
static MPoly letter_free_condition(const MPoly* p, const LetterRoot* L) {
    MPoly out;
    if (letter_free_key(p, L, &out)) return out;
    PFrac e = letter_part(p, L, 0), o = letter_part(p, L, 1), e2 = pq_mul(&e, &e), o2 = pq_mul(&o, &o), vo = pq_mul(L->value, &o2);
    out = sign_polynomial(pq_add(&e2, &vo, -1));
    pq_free(&e); pq_free(&o); pq_free(&e2); pq_free(&o2); pq_free(&vo);
    return out;
}

// every answer, sign and condition of r with the letter put back; false when a sign cannot be (a key in s and α)
static bool put_letter_back(ParamIntegral* r, const LetterRoot* L) {
    for (int i = 0; i < r->n_cases; i++) {
        Expr* back = without_letter(r->cases[i].answer, L);
        if (!back) return false;
        free_expr(r->cases[i].answer);
        r->cases[i].answer = back;
        for (int k = 0; k < r->cases[i].n_signs; k++) {
            MPoly p;
            if (!letter_free_key(&r->cases[i].signs[k].poly, L, &p)) return false;
            mv_free(&r->cases[i].signs[k].poly);
            r->cases[i].signs[k].poly = p;
        }
    }
    int kept = 0;
    for (int i = 0; i < r->n_nonzero; i++) {
        MPoly p = letter_free_condition(&r->nonzero[i], L);
        mv_free(&r->nonzero[i]);
        if (mv_is_zero(&p)) { for (int k = i + 1; k < r->n_nonzero; k++) mv_free(&r->nonzero[k]); r->n_nonzero = kept; return false; }
        if (mv_is_const(&p)) mv_free(&p);
        else r->nonzero[kept++] = p;
    }
    r->n_nonzero = kept;
    return true;
}

// --- one substitution ---

// the signs a branch's cases add (α > 0, γ > 0, ...)
typedef struct {
    ParamSign s[2];
    int n;
} Extras;

// the integrand, what is assumed (the new letter is assumed positive on top), and the branch's signs
typedef struct {
    const Expr* e;
    const ParamAssumptions* assume;
    Extras extras;
} Problem;

// the root as an expression: the new letter, or its value in K
static Expr* root_expr(const Substitution* S) {
    if (!S->letter || S->value) return param_expr(pq_copy(&S->root));
    char name[2] = { S->letter, 0 };
    return create_var(name);
}

// t in x: sqrt(Q) + s·x (E1) or (sqrt(Q) − r)/x (E2)
static Expr* t_back(const Substitution* S) {
    Expr* y = create_sqrt(param_expr(pq_copy(&S->R->q)));
    bool one = !S->letter && mv_is_const(&S->root.num) && mv_is_const(&S->root.den) && pq_eq(&S->root, &(PFrac){ S->root.den, S->root.den });
    if (S->kind == EULER_1) return create_add(y, one ? create_var("x") : create_mul(root_expr(S), create_var("x")));
    return create_div(create_sub(y, root_expr(S)), create_var("x"));
}

// --- tidying: the algebraic part as A + B·sqrt(Q), E2's atan(t/sqrt(−α)) as asin ---

void sqrt_pair_free(SqrtPair* p) { pq_free(&p->a); pq_free(&p->b); }

// u·v with y² = Q: (ac + bd·Q) + (ad + bc)·y
SqrtPair sqrt_pair_mul(const SqrtPair* u, const SqrtPair* v, const PFrac* q) {
    PFrac ac = pq_mul(&u->a, &v->a), bd = pq_mul(&u->b, &v->b), bdq = pq_mul(&bd, q), ad = pq_mul(&u->a, &v->b), bc = pq_mul(&u->b, &v->a);
    SqrtPair out = { pq_add(&ac, &bdq, 1), pq_add(&ad, &bc, 1) };
    pq_free(&ac); pq_free(&bd); pq_free(&bdq); pq_free(&ad); pq_free(&bc);
    return out;
}

// t as a + b·y: s·x + y (E1) or −r/x + y/x (E2)
static SqrtPair t_pair(const Substitution* S) {
    PFrac x = pq_from_mp(mv_var('x'));
    SqrtPair t;
    if (S->kind == EULER_1) t = (SqrtPair){ pq_mul(&S->root, &x), pq_const_si(1) };
    else {
        PFrac one = pq_const_si(1), zero = pq_const_si(0), inv, r_over, minus;
        pq_div(&one, &x, &inv);
        r_over = pq_mul(&S->root, &inv);
        minus = pq_add(&zero, &r_over, -1);
        t = (SqrtPair){ minus, pq_copy(&inv) };
        pq_free(&one); pq_free(&zero); pq_free(&inv); pq_free(&r_over);
    }
    pq_free(&x);
    return t;
}

// p(t) for p a polynomial in t (the x slot) with coefficients in K, by Horner over the pairs
static SqrtPair pair_at(const MPoly* p, const SqrtPair* t, const PFrac* q) {
    SqrtPair acc = { pq_const_si(0), pq_const_si(0) };
    for (int k = mv_degree(p, 'x'); k >= 0; k--) {
        SqrtPair m = sqrt_pair_mul(&acc, t, q);
        PFrac c = pq_from_mp(mv_coeff(p, 'x', k)), sum = pq_add(&m.a, &c, 1);
        sqrt_pair_free(&acc);
        acc = (SqrtPair){ sum, pq_copy(&m.b) };
        sqrt_pair_free(&m); pq_free(&c);
    }
    return acc;
}

// R(t) = N/D as A + B·y: N·conj(D)/(D.a² − D.b²·Q)
static SqrtPair rational_in_x(const PFrac* r, const Substitution* S) {
    SqrtPair t = t_pair(S), n = pair_at(&r->num, &t, &S->R->q), d = pair_at(&r->den, &t, &S->R->q);
    PFrac zero = pq_const_si(0), mb = pq_add(&zero, &d.b, -1), a2 = pq_mul(&d.a, &d.a), b2 = pq_mul(&d.b, &d.b), b2q = pq_mul(&b2, &S->R->q), norm = pq_add(&a2, &b2q, -1);
    SqrtPair conj = { pq_copy(&d.a), mb }, top = sqrt_pair_mul(&n, &conj, &S->R->q), out;
    pq_div(&top.a, &norm, &out.a);
    pq_div(&top.b, &norm, &out.b);
    sqrt_pair_free(&t); sqrt_pair_free(&n); sqrt_pair_free(&d); sqrt_pair_free(&conj); sqrt_pair_free(&top);
    pq_free(&zero); pq_free(&a2); pq_free(&b2); pq_free(&b2q); pq_free(&norm);
    return out;
}

// c·e, c in K(x) (1 elided); NULL for c = 0
static Expr* coefficient_times(const PFrac* c, Expr* e) {
    if (pq_is_zero(c)) { free_expr(e); return NULL; }
    PFrac one = pq_const_si(1);
    bool unit = pq_eq(c, &one);
    pq_free(&one);
    return unit ? e : create_mul(param_expr(pq_copy(c)), e);
}

// a sum with NULL terms skipped
static Expr* plus(Expr* acc, Expr* e) { return !e ? acc : acc ? create_add(acc, e) : e; }

// --- with a new letter: c0 + c1·s + c2·y + c3·s·y, s² = value, y² = Q (degrees in s stay at most 1) ---

typedef struct {
    PFrac c[4];
} Quad;

static void quad_free(Quad* q) { for (int k = 0; k < 4; k++) pq_free(&q->c[k]); }

// the two squares the products reduce by
typedef struct {
    const PFrac* value;             // s²
    const PFrac* q;                 // y²
    char letter;                    // s
} Squares;

// Σ f·g·w over the pairs (f, g) given, w a weight (NULL for 1)
static PFrac products(const PFrac* pairs[][2], int n, const PFrac* w) {
    PFrac sum = pq_const_si(0);
    for (int i = 0; i < n; i++) {
        PFrac t = pq_mul(pairs[i][0], pairs[i][1]), s2;
        if (w) { PFrac tw = pq_mul(&t, w); pq_free(&t); t = tw; }
        s2 = pq_add(&sum, &t, 1);
        pq_free(&t); pq_free(&sum);
        sum = s2;
    }
    return sum;
}

// a·b in the basis 1, s, y, s·y
static Quad quad_mul(const Quad* a, const Quad* b, const Squares* sq) {
    const PFrac* A = a->c, *B = b->c;
    PFrac vq = pq_mul(sq->value, sq->q), t1, t2, t3, t4;
    Quad out;
    t1 = products((const PFrac*[][2]){ { &A[0], &B[0] } }, 1, NULL);
    t2 = products((const PFrac*[][2]){ { &A[1], &B[1] } }, 1, sq->value);
    t3 = products((const PFrac*[][2]){ { &A[2], &B[2] } }, 1, sq->q);
    t4 = products((const PFrac*[][2]){ { &A[3], &B[3] } }, 1, &vq);
    PFrac s12 = pq_add(&t1, &t2, 1), s34 = pq_add(&t3, &t4, 1);
    out.c[0] = pq_add(&s12, &s34, 1);
    pq_free(&t1); pq_free(&t2); pq_free(&t3); pq_free(&t4); pq_free(&s12); pq_free(&s34);
    PFrac u1 = products((const PFrac*[][2]){ { &A[0], &B[1] }, { &A[1], &B[0] } }, 2, NULL);
    PFrac u2 = products((const PFrac*[][2]){ { &A[2], &B[3] }, { &A[3], &B[2] } }, 2, sq->q);
    out.c[1] = pq_add(&u1, &u2, 1);
    PFrac v1 = products((const PFrac*[][2]){ { &A[0], &B[2] }, { &A[2], &B[0] } }, 2, NULL);
    PFrac v2 = products((const PFrac*[][2]){ { &A[1], &B[3] }, { &A[3], &B[1] } }, 2, sq->value);
    out.c[2] = pq_add(&v1, &v2, 1);
    out.c[3] = products((const PFrac*[][2]){ { &A[0], &B[3] }, { &A[3], &B[0] }, { &A[1], &B[2] }, { &A[2], &B[1] } }, 4, NULL);
    pq_free(&u1); pq_free(&u2); pq_free(&v1); pq_free(&v2); pq_free(&vq);
    return out;
}

// the conjugate in y (sign −1 on y, s·y) or in s (on s, s·y)
static Quad quad_conjugate(const Quad* a, bool in_y) {
    Quad out;
    PFrac zero = pq_const_si(0);
    for (int k = 0; k < 4; k++) {
        bool flip = in_y ? k >= 2 : k % 2 == 1;
        out.c[k] = flip ? pq_add(&zero, &a->c[k], -1) : pq_copy(&a->c[k]);
    }
    pq_free(&zero);
    return out;
}

// p(t) for p a polynomial in t with coefficients in K(s), by Horner (each coefficient c + d·s by the letter's parts)
static Quad quad_at(const MPoly* p, const Quad* t, const Squares* sq) {
    char letter = sq->letter;
    Quad acc = { { pq_const_si(0), pq_const_si(0), pq_const_si(0), pq_const_si(0) } };
    for (int k = mv_degree(p, 'x'); k >= 0; k--) {
        Quad m = quad_mul(&acc, t, sq);
        MPoly c = mv_coeff(p, 'x', k);
        LetterRoot L = { letter, sq->value };
        PFrac even = letter_part(&c, &L, 0), odd = letter_part(&c, &L, 1), s0 = pq_add(&m.c[0], &even, 1), s1 = pq_add(&m.c[1], &odd, 1);
        quad_free(&acc);
        acc = (Quad){ { s0, s1, pq_copy(&m.c[2]), pq_copy(&m.c[3]) } };
        quad_free(&m); mv_free(&c); pq_free(&even); pq_free(&odd);
    }
    return acc;
}

// m = root/s (1 when the root is the letter itself)
static PFrac root_over_letter(const Substitution* S) {
    if (!S->value) return pq_const_si(1);
    PFrac s = pq_from_mp(mv_var(S->letter)), m;
    pq_div(&S->root, &s, &m);
    pq_free(&s);
    return m;
}

// t in the basis: m·s·x + y (E1) or −m·s/x + y/x (E2)
static Quad t_quad(const Substitution* S) {
    PFrac x = pq_from_mp(mv_var('x')), one = pq_const_si(1), zero = pq_const_si(0), inv, m = root_over_letter(S);
    pq_div(&one, &x, &inv);
    PFrac minus_inv = pq_add(&zero, &inv, -1), mx = pq_mul(&m, &x), m_minus_inv = pq_mul(&m, &minus_inv);
    Quad t = S->kind == EULER_1 ? (Quad){ { pq_const_si(0), pq_copy(&mx), pq_const_si(1), pq_const_si(0) } }
                               : (Quad){ { pq_const_si(0), pq_copy(&m_minus_inv), pq_copy(&inv), pq_const_si(0) } };
    pq_free(&x); pq_free(&one); pq_free(&zero); pq_free(&inv); pq_free(&minus_inv); pq_free(&m); pq_free(&mx); pq_free(&m_minus_inv);
    return t;
}

// R(t) = N/D in the basis: N·conj_y(D)·conj_s(D·conj_y(D)) over the norm in K(x); false when the norm is 0
static bool quad_rational(const PFrac* r, const Substitution* S, Quad* out) {
    Squares sq = { letter_value(S), &S->R->q, S->letter };
    Quad t = t_quad(S), n = quad_at(&r->num, &t, &sq), d = quad_at(&r->den, &t, &sq);
    Quad dy = quad_conjugate(&d, true), e = quad_mul(&d, &dy, &sq), es = quad_conjugate(&e, false), norm = quad_mul(&e, &es, &sq);
    Quad top1 = quad_mul(&n, &dy, &sq), top = quad_mul(&top1, &es, &sq);
    bool ok = !pq_is_zero(&norm.c[0]);
    for (int k = 0; k < 4 && ok; k++) pq_div(&top.c[k], &norm.c[0], &out->c[k]);
    Quad* all[] = { &t, &n, &d, &dy, &e, &es, &norm, &top1, &top };
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) quad_free(all[i]);
    return ok;
}

// A + B·sqrt(Q) from the basis: A = c0 + c1·sqrt(value) (c1 dropped when free of x), B = c2 + c3·sqrt(value)
static Expr* quad_expr(const Quad* q, const Substitution* S) {
    LetterRoot L = { S->letter, letter_value(S) };
    Expr* y = create_sqrt(param_expr(pq_copy(&S->R->q)));
    Expr* out = pq_is_zero(&q->c[0]) ? NULL : param_expr(pq_copy(&q->c[0]));
    if (pq_has_x(&q->c[1])) out = plus(out, coefficient_times(&q->c[1], root_of(&L)));
    out = plus(out, coefficient_times(&q->c[2], expr_copy(y)));
    out = plus(out, coefficient_times(&q->c[3], create_mul(root_of(&L), expr_copy(y))));
    free_expr(y);
    return out ? out : create_const(0);
}

// A + B·sqrt(Q) with the letter put in: A = A1 + A2·s (A2·s dropped when free of x: a constant), B = B1 + B2·s
static Expr* algebraic_expr(const SqrtPair* p, const Substitution* S) {
    Expr* y = create_sqrt(param_expr(pq_copy(&S->R->q)));
    if (!S->letter) { Expr* out = plus(pq_is_zero(&p->a) ? NULL : param_expr(pq_copy(&p->a)), coefficient_times(&p->b, y)); return out ? out : create_const(0); }
    LetterRoot L = { S->letter, letter_value(S) };
    Split a = letter_split(&p->a, &L), b = letter_split(&p->b, &L);
    if (!a.ok || !b.ok) {
        if (a.ok) { pq_free(&a.a); pq_free(&a.b); }
        if (b.ok) { pq_free(&b.a); pq_free(&b.b); }
        free_expr(y);
        return NULL;
    }
    Expr* out = pq_is_zero(&a.a) ? NULL : param_expr(pq_copy(&a.a));
    if (pq_has_x(&a.b)) out = plus(out, coefficient_times(&a.b, root_of(&L)));
    out = plus(out, coefficient_times(&b.a, expr_copy(y)));
    out = plus(out, coefficient_times(&b.b, create_mul(root_of(&L), expr_copy(y))));
    pq_free(&a.a); pq_free(&a.b); pq_free(&b.a); pq_free(&b.b); free_expr(y);
    return out ? out : create_const(0);
}

// the additive terms of e with their signs
typedef struct {
    const Expr** e;
    int* sign;
    int n;
} Terms;

static void collect_terms(const Expr* e, int sign, Terms* T) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB)) {
        collect_terms(e->binop.left, sign, T);
        collect_terms(e->binop.right, e->binop.op == OP_ADD ? sign : -sign, T);
        return;
    }
    if (e->type == EXPR_NEG) { collect_terms(e->operand, -sign, T); return; }
    T->e = realloc(T->e, (size_t)(T->n + 1) * sizeof(Expr*));
    T->sign = realloc(T->sign, (size_t)(T->n + 1) * sizeof(int));
    T->e[T->n] = e;
    T->sign[T->n++] = sign;
}

// whether the root is a plain number (no letter, no parameter)
static bool number_root(const Substitution* S) {
    return !S->letter && mv_is_const(&S->root.num) && mv_is_const(&S->root.den);
}

// e/r for a number r, as (1/r)·e (2·sqrt(c)·x, not sqrt(c)·x / (1/2))
static Expr* over_number(Expr* e, const PFrac* r) {
    PFrac one = pq_const_si(1), inv;
    pq_div(&one, r, &inv);
    pq_free(&one);
    if (pq_eq(&inv, &(PFrac){ inv.den, inv.den })) { pq_free(&inv); return e; }
    PFrac* boxed = malloc(sizeof(PFrac));
    *boxed = inv;
    return create_mul(create_pfrac(boxed), e);
}

// whether E2's root of γ is known positive: the new letter (assumed so) or a positive number. The identity needs it:
// with r < 0, t = (sqrt(Q) − r)/x lies on the other branch (γ = a² with a < 0 gave 21 wrong answers)
static bool positive_root(const Substitution* S) {
    if (S->letter) return !S->value;
    return number_root(S) && !rat_is_negative(&S->root.num.t[0].c) == !rat_is_negative(&S->root.den.t[0].c);
}

static bool square_root_in_k(const PFrac* c, PFrac* root);

// asin(arg) times −sign/2
static Expr* half_asin_of(Expr* arg, int sign) {
    Rational half = rat_from_si(-sign, 2);
    Expr* out = create_mul(create_const_rat(&half), create_function(EXPR_ASIN, arg));
    rat_clear(&half);
    return out;
}

// asin(r·x/sqrt(γ)) times −sign/2: r·x over the root of γ (folded when that is a number)
static Expr* half_asin(Expr* rx, const Substitution* S, int sign) {
    return half_asin_of(number_root(S) ? over_number(rx, &S->root) : create_div(rx, root_expr(S)), sign);
}

// sqrt(R)/sqrt(γ) as a positive number q when R/γ = q² (both roots positive), into *q
static bool root_ratio(const Substitution* S, const PFrac* rad, PFrac* q) {
    PFrac ratio;
    pq_div(rad, &S->R->gamma, &ratio);
    bool number = !pq_has_params(&ratio) && !pq_has_x(&ratio) && square_root_in_k(&ratio, q);
    pq_free(&ratio);
    return number;
}

// e/κ: e itself for κ = 1, −e for κ = −1, else (1/κ)·e
static Expr* over_kappa(Expr* e, const PFrac* kappa) {
    PFrac one = pq_const_si(1), inv;
    pq_div(&one, kappa, &inv);
    pq_free(&one);
    Expr* out = coefficient_times(&inv, e);
    pq_free(&inv);
    return out;
}

// e as a fraction times t, when that factor is free of t and nonzero (into *k)
static bool times_t(const Expr* e, PFrac* k) {
    PFrac p, t = pq_from_mp(mv_var('x'));
    const char* why = NULL;
    bool ok = param_to_pfrac(e, &p, &why);
    if (ok) { pq_div(&p, &t, k); pq_free(&p); ok = !pq_has_x(k) && !pq_is_zero(k); if (!ok) pq_free(k); }
    pq_free(&t);
    return ok;
}

// e = κ·t/sqrt(R), or κ'·t/(s·sqrt(R)) with κ = κ'/s: R and κ into *rad and *kappa
static bool root_quotient(const Expr* e, PFrac* rad, PFrac* kappa) {
    if (e->type != EXPR_BINOP || e->binop.op != OP_DIV) return false;
    const Expr *bottom = e->binop.right, *factor = NULL;
    if (bottom->type == EXPR_BINOP && bottom->binop.op == OP_MUL) { factor = bottom->binop.left; bottom = bottom->binop.right; }
    PFrac k, s;
    const char* why = NULL;
    if (bottom->type != EXPR_SQRT || !times_t(e->binop.left, &k)) return false;
    if (factor && !param_to_pfrac(factor, &s, &why)) { pq_free(&k); return false; }
    if (!param_to_pfrac(bottom->fn_arg, rad, &why)) { pq_free(&k); if (factor) pq_free(&s); return false; }
    if (!factor) { *kappa = k; return true; }
    pq_div(&k, &s, kappa);
    pq_free(&k); pq_free(&s);
    return true;
}

// atan(κ·t/sqrt(R)) (or over s·sqrt(R): κ/s) with κ in K and R/κ² = c: r = sqrt(R)/κ, r² = c (asin is odd: κ's sign carries through); NULL otherwise
static Expr* asin_of_root(const Expr* e, const Substitution* S, const PFrac* c) {
    PFrac rad, kappa;
    if (!root_quotient(e->fn_arg, &rad, &kappa)) return NULL;
    PFrac k2 = pq_mul(&kappa, &kappa), ratio, q;
    pq_div(&rad, &k2, &ratio);
    Expr* out = NULL;
    if (!pq_eq(&ratio, c)) {}
    else if (S->letter && root_ratio(S, &rad, &q)) {      // sqrt(R)·x/(κ·sqrt(γ)) = (q/κ)·x
        out = half_asin_of(over_kappa(coefficient_times(&q, create_var("x")), &kappa), 1);
        pq_free(&q);
    } else out = half_asin(over_kappa(create_mul(create_sqrt(param_expr(pq_copy(&rad))), create_var("x")), &kappa), S, 1);
    pq_free(&rad); pq_free(&kappa); pq_free(&k2); pq_free(&ratio);
    return out;
}

// atan(t/r) with r in K and r² = c (c a square there): asin is odd, so r's sign carries through; NULL otherwise
static Expr* asin_in_k(const Expr* e, const Substitution* S, const PFrac* c) {
    PFrac p, t = pq_from_mp(mv_var('x')), k, k2, k2c, one = pq_const_si(1), r;
    const char* why = NULL;
    if (!param_to_pfrac(e->fn_arg, &p, &why)) { pq_free(&t); pq_free(&one); return NULL; }
    pq_div(&p, &t, &k);
    k2 = pq_mul(&k, &k);
    k2c = pq_mul(&k2, c);
    bool match = !pq_has_x(&k) && !pq_is_zero(&k) && pq_eq(&k2c, &one);
    Expr* out = NULL;
    if (match) { pq_div(&one, &k, &r); out = half_asin(create_mul(param_expr(r), create_var("x")), S, 1); }
    PFrac* all[] = { &p, &t, &k, &k2, &k2c, &one };
    for (size_t i = 0; i < sizeof all / sizeof all[0]; i++) pq_free(all[i]);
    return out;
}

// for E2 (Q = γ − c·x², c = −α): atan(±t/sqrt(c)) = ∓(1/2)·asin(sqrt(c)·x/sqrt(γ)), exact (x = sqrt(γ/c)·sin θ gives
// t/sqrt(c) = −tan(θ/2)); NULL when e is not that
static Expr* asin_form(const Expr* e, const Substitution* S) {
    if (S->kind != EULER_2 || e->type != EXPR_ATAN || !positive_root(S)) return NULL;
    PFrac zero = pq_const_si(0), c = pq_add(&zero, &S->R->alpha, -1);
    Expr* out = asin_of_root(e, S, &c);
    if (!out) out = asin_in_k(e, S, &c);
    pq_free(&zero); pq_free(&c);
    return out;
}

// k·(c·F) with k free of x and c a number, as (k·c)·F (k taken, inner taken); otherwise k·inner
static Expr* folded_product(Expr* k, Expr* inner) {
    PFrac pk, pc;
    const char* why = NULL;
    bool fold = inner->type == EXPR_BINOP && inner->binop.op == OP_MUL && inner->binop.left->type == EXPR_CONST
             && param_to_pfrac(k, &pk, &why);
    if (fold && pq_has_x(&pk)) { pq_free(&pk); fold = false; }
    if (!fold) return create_mul(k, inner);
    pc = pq_from_mp(mv_const(&inner->binop.left->constant));
    PFrac prod = pq_mul(&pk, &pc);
    Expr* f = inner->binop.right;
    inner->binop.right = NULL;
    free_expr(inner->binop.left);
    free(inner);
    free_expr(k);
    Expr* out = coefficient_times(&prod, f);
    pq_free(&pk); pq_free(&pc); pq_free(&prod);
    return out;
}

// a term with t put back (and E2's atan as asin)
static Expr* term_back(const Expr* e, const Substitution* S, const Expr* t) {
    Expr* asin = asin_form(e, S);
    if (asin) return asin;
    if (e->type == EXPR_BINOP && e->binop.op == OP_MUL) return folded_product(term_back(e->binop.left, S, t), term_back(e->binop.right, S, t));
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, term_back(e->binop.left, S, t), term_back(e->binop.right, S, t));
    if (e->type == EXPR_NEG) return create_neg(term_back(e->operand, S, t));
    if (e->type == EXPR_LN) return create_ln(term_back(e->ln_arg, S, t));
    if (e->type == EXPR_ATAN || e->type == EXPR_ATANH || e->type == EXPR_SQRT) return create_function(e->type, term_back(e->fn_arg, S, t));
    return param_subst_x(e, t);
}

enum { TIDY_DEGREE = 16, TIDY_TERMS = 120 };              // the largest deg num + deg den in t, and terms, rewritten A + B·sqrt(Q)

// a term free of ln and atan (its fraction in t into *p)
static bool small_rational(const Expr* e, PFrac* p) {
    const char* why = NULL;
    return param_to_pfrac(e, p, &why);
}

// whether the rational part is small enough to rewrite as A + B·sqrt(Q) (cost grows fast with the degree in t and
// with the letters: past either limit it takes seconds)
static bool small_enough(const PFrac* r) {
    return mv_degree(&r->num, 'x') + mv_degree(&r->den, 'x') <= TIDY_DEGREE && r->num.n + r->den.n <= TIDY_TERMS;
}

// the answer in x: the terms free of ln and atan summed in t and written A + B·sqrt(Q), the others put back term by term
static Expr* tidy_answer(const Expr* answer, const Substitution* S) {
    Terms T = { NULL, NULL, 0 };
    collect_terms(answer, 1, &T);
    PFrac rational = pq_const_si(0);
    Expr* t = t_back(S), *rest = NULL;
    for (int i = 0; i < T.n; i++) {
        PFrac p, sum, zero = pq_const_si(0), signed_p;
        if (small_rational(T.e[i], &p)) {
            signed_p = T.sign[i] > 0 ? pq_copy(&p) : pq_add(&zero, &p, -1);
            sum = pq_add(&rational, &signed_p, 1);
            pq_free(&rational); pq_free(&p); pq_free(&signed_p);
            rational = sum;
        } else {
            Expr* back = term_back(T.e[i], S, t);
            rest = plus(rest, T.sign[i] > 0 ? back : create_neg(back));
        }
        pq_free(&zero);
    }
    Expr* out = rest;
    bool failed = false;
    if (!pq_is_zero(&rational) && !small_enough(&rational)) {   // too large: put back as it is
        Expr* raw = param_subst_x(&(Expr){ .type = EXPR_PFRAC, .pfrac = &rational }, t);
        out = out ? create_add(raw, out) : raw;
    } else if (!pq_is_zero(&rational) && S->letter) {      // modulo s² = value: degrees in s stay at most 1
        Quad q;
        failed = !quad_rational(&rational, S, &q);
        if (!failed) { Expr* alg = quad_expr(&q, S); out = out ? create_add(alg, out) : alg; quad_free(&q); }
    } else if (!pq_is_zero(&rational)) {
        SqrtPair p = rational_in_x(&rational, S);
        Expr* alg = algebraic_expr(&p, S);
        failed = !alg;
        if (alg) out = out ? create_add(alg, out) : alg;
        sqrt_pair_free(&p);
    }
    free(T.e); free(T.sign); free_expr(t); pq_free(&rational);
    if (failed) { if (out) free_expr(out); return NULL; }
    return out ? out : create_const(0);
}

// f with value = c·l (one letter l) written root²: l := root²/c, so that root² = value holds exactly in the integral
// (else its denominators may vanish at root = sqrt(value)); NULL when value is not of that form
static Expr* tied(const Substitution* S, const Expr* f) {
    const PFrac* v = letter_value(S);
    if (!S->tie || !S->letter || !mv_is_const(&v->den) || v->num.n != 1) return NULL;
    int letter = -1, letters = 0;
    for (int k = 0; k < MP_VARS; k++) if (v->num.t[0].e[k]) { letters++; if (v->num.t[0].e[k] == 1) letter = k; }
    if (letters != 1 || letter < 0) return NULL;
    Rational inv;
    rat_init(&inv);
    rat_div(&inv, &v->den.t[0].c, &v->num.t[0].c);       // l = root²·den/c
    MPoly root = mv_var(S->letter), sq = mv_mul(&root, &root), value = mv_scale(&sq, &inv);
    Expr* out = param_substitute(f, (char)('a' + letter), &value);
    mv_free(&root); mv_free(&sq); mv_free(&value); rat_clear(&inv);
    return out;
}

// the failures that tying the letter to the value avoids
static const char* const POLE_TIDY = "the square root of the leading coefficient meets a pole of the answer";
static const char* const POLE_LETTER = "a sign or a pole that depends on a square root of a parameter";

static bool run_once(const Substitution* S, const Problem* pr, ParamIntegral* out);

// ∫ f by the substitution; when the new letter meets a pole of the answer (its denominators may vanish at
// s = sqrt(value) when s and value are independent), again with value = c·l tied to s² (slower: degrees double)
static bool run(const Substitution* S, const Problem* pr, ParamIntegral* out) {
    if (run_once(S, pr, out)) return true;
    if (!S->letter || S->tie || (out->reason != POLE_TIDY && out->reason != POLE_LETTER)) return false;
    Substitution tied_s = *S;
    tied_s.tie = true;
    *out = (ParamIntegral){ 0 };
    return run_once(&tied_s, pr, out);
}

// ∫ f by the substitution, with t (and the letter) put back; false with out->reason
static bool run_once(const Substitution* S, const Problem* pr, ParamIntegral* out) {
    Pieces p = pieces_of(S);
    InT s = { S->R, param_expr(pq_copy(&p.x)), pq_copy(&p.y) };
    PFrac* dx = malloc(sizeof(PFrac));
    *dx = pq_copy(&p.dx);
    Expr* f = create_mul(in_t(&s, pr->e), create_pfrac(dx)), *g = tied(S, f);
    if (g) { free_expr(f); f = g; }
    ParamAssumptions assume = pr->assume ? *pr->assume : (ParamAssumptions){ { 0 } };
    if (S->letter) assume.sign[S->letter - 'a'] = 1;
    bool ok = integrate_params_generic(f, &assume, out);
    if (ok) {
        for (int i = 0; i < out->n_cases && ok; i++) {
            Expr* back = tidy_answer(out->cases[i].answer, S);
            ok = back != NULL;
            if (ok) { free_expr(out->cases[i].answer); out->cases[i].answer = back; }
        }
        if (!ok) { free_param_integral(out); out->reason = POLE_TIDY; }
        LetterRoot L = { S->letter, letter_value(S) };
        if (ok && S->letter && !put_letter_back(out, &L)) { free_param_integral(out); out->reason = POLE_LETTER; ok = false; }
    }
    free_expr(f); free_expr(s.x); pq_free(&s.y); pieces_free(&p);
    return ok;
}

// --- the cases ---

// the letters of p marked in used
static void letters_of_poly(const MPoly* p, bool* used) {
    for (int i = 0; i < p->n; i++)
        for (int k = 0; k < MP_VARS; k++) if (p->t[i].e[k]) used[k] = true;
}

// the parameters of e marked in used
void param_letters_in(const Expr* e, bool* used) {
    switch (e->type) {
        case EXPR_PARAM: used[e->var_name[0] - 'a'] = true; return;
        case EXPR_PFRAC: letters_of_poly(&e->pfrac->num, used); letters_of_poly(&e->pfrac->den, used); return;
        case EXPR_BINOP: param_letters_in(e->binop.left, used); param_letters_in(e->binop.right, used); return;
        case EXPR_NEG: param_letters_in(e->operand, used); return;
        case EXPR_LN: param_letters_in(e->ln_arg, used); return;
        case EXPR_SQRT: case EXPR_ATAN: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: param_letters_in(e->fn_arg, used); return;
        default: if ((is_inverse_function(e->type) || is_special_function(e->type))) param_letters_in(e->fn_arg, used); return;
    }
}

char param_spare_letter(const Expr* e) {
    bool used[MP_VARS] = { false };
    param_letters_in(e, used);
    for (const char* l = "zywvutsrqponmlkjhgfdcba"; *l; l++) if (!used[*l - 'a']) return *l;
    return 0;
}

// the root of c in K when c is a square there
static bool square_root_in_k(const PFrac* c, PFrac* root) {
    MPoly n, d;
    if (!mv_sqrt(&c->num, &n)) return false;
    if (!mv_sqrt(&c->den, &d)) { mv_free(&n); return false; }
    pq_make(n, d, root);
    return true;
}

// the sign of c in K under the assumptions (0 when undecided), its key (num·den, primitive) and the key's sign for c > 0
typedef struct {
    int sign;
    MPoly key;
    int positive;
} Signed;

static Signed sign_of(const PFrac* c, const ParamAssumptions* assume) {
    MPoly prod = mv_mul(&c->num, &c->den);
    Rational unit;
    rat_init(&unit);
    Signed out = { 0, mv_primitive(&prod, &unit), rat_is_negative(&unit) ? -1 : 1 };
    rat_clear(&unit); mv_free(&prod);
    bool strict = false;
    out.sign = param_sign(&out.key, assume, &strict) * out.positive;
    return out;
}

// from's cases moved into into, each with the extra signs added; the conditions joined
static void append_cases(ParamIntegral* into, ParamIntegral* from, const Extras* extras) {
    into->cases = realloc(into->cases, (size_t)(into->n_cases + from->n_cases + 1) * sizeof(ParamCase));
    for (int i = 0; i < from->n_cases; i++) {
        ParamCase c = from->cases[i];
        ParamSign* signs = malloc((size_t)(c.n_signs + extras->n + 1) * sizeof(ParamSign));
        int n = 0;
        for (int k = 0; k < extras->n; k++) signs[n++] = (ParamSign){ mv_copy(&extras->s[k].poly), extras->s[k].sign };
        for (int k = 0; k < c.n_signs; k++) signs[n++] = c.signs[k];
        free(c.signs);
        into->cases[into->n_cases++] = (ParamCase){ signs, n, c.answer };
    }
    for (int i = 0; i < from->n_nonzero; i++) {
        bool known = false;
        for (int k = 0; k < into->n_nonzero && !known; k++) known = mv_eq(&into->nonzero[k], &from->nonzero[i]);
        if (known) { mv_free(&from->nonzero[i]); continue; }
        into->nonzero = realloc(into->nonzero, (size_t)(into->n_nonzero + 1) * sizeof(MPoly));
        into->nonzero[into->n_nonzero++] = from->nonzero[i];
    }
    free(from->cases); free(from->nonzero);
    *from = (ParamIntegral){ 0 };
}

// the assumptions with c's sign given, when c's key is one letter (c = k·l): l's sign set
static ParamAssumptions assuming(const Problem* pr, const MPoly* key, int sign) {
    ParamAssumptions a = pr->assume ? *pr->assume : (ParamAssumptions){ { 0 } };
    if (key->n != 1) return a;
    int letter = -1, letters = 0;
    for (int k = 0; k < MP_VARS; k++) if (key->t[0].e[k]) { letters++; if (key->t[0].e[k] == 1) letter = k; }
    if (letters == 1 && letter >= 0) a.sign[letter] = (signed char)(sign * (rat_is_negative(&key->t[0].c) ? -1 : 1));
    return a;
}

// one branch: E1 or E2 with a new letter (or the root in K), into out under the problem's extra signs
static bool branch(const Substitution* S0, const Problem* pr, ParamIntegral* out) {
    ParamIntegral part = { 0 };
    bool ok = run(S0, pr, &part);
    if (ok) append_cases(out, &part, &pr->extras);
    else out->reason = part.reason;
    return ok;
}

// the problem with one more sign (key·sign) in its extras and, for a one-letter key, in its assumptions
typedef struct {
    Problem pr;
    ParamAssumptions assume;
} Narrowed;

static Narrowed narrowed(const Problem* pr, const MPoly* key, int sign) {
    Narrowed n = { *pr, assuming(pr, key, sign) };
    n.pr.extras.s[n.pr.extras.n++] = (ParamSign){ *key, sign };    // borrowed: append_cases copies it
    n.pr.assume = NULL;
    return n;
}

// a radicand and the substitution to use on it
typedef struct {
    const Radicand* R;
    Euler kind;
} Choice;

// E1 or E2 with the new letter s; for E1 with α = m²·v' (m in the letters), s² = v' and the root m·s: the Euler
// substitution holds for either sign of the root, and s > 0 keeps every sign decided in t right
static bool letter_branch(Choice c, const Problem* pr, ParamIntegral* out) {
    char letter = param_spare_letter(pr->e);
    if (!letter) { out->reason = "no letter left for the square root"; return false; }
    Substitution S = { c.R, c.kind, letter, pq_from_mp(mv_var(letter)), false, NULL };
    PFrac m = pq_square_part(&c.R->alpha), m2 = pq_mul(&m, &m), rest = pq_const_si(0);
    bool scaled = c.kind == EULER_1 && pq_has_params(&m);
    if (scaled) {
        PFrac root = pq_mul(&m, &S.root);
        pq_free(&S.root); pq_free(&rest);
        S.root = root;
        pq_div(&c.R->alpha, &m2, &rest);
        S.value = &rest;
    }
    bool ok = branch(&S, pr, out);
    pq_free(&S.root); pq_free(&m); pq_free(&m2); pq_free(&rest);
    return ok;
}

// α < 0 (or the whole when α is negative): E2 for γ > 0; γ < 0 with β = 0 is real nowhere; else refused
static bool gamma_plan(const Radicand* R, const Problem* pr, ParamIntegral* out) {
    if (pq_is_zero(&R->gamma)) return true;             // Q = α·x² with α < 0: real nowhere (and E2 degenerate)
    Signed g = sign_of(&R->gamma, pr->assume);
    int sg = g.sign, positive = g.positive;
    MPoly key = g.key;
    bool ok = true, nowhere = pq_is_zero(&R->beta);
    if (sg > 0) ok = letter_branch((Choice){ R, EULER_2 }, pr, out);
    else if (sg < 0) { ok = nowhere; if (!ok) out->reason = "a quadratic with negative leading and constant coefficients (with parameters)"; }
    else {
        Narrowed up = narrowed(pr, &key, positive);
        up.pr.assume = &up.assume;
        ok = letter_branch((Choice){ R, EULER_2 }, &up.pr, out);
        if (ok && !nowhere) { ok = false; out->reason = "a quadratic whose leading and constant coefficients may both be negative (with parameters)"; }
    }
    mv_free(&key);
    return ok;
}

// the cases by the sign of α
static bool plan(const Radicand* R, const Problem* pr, ParamIntegral* out) {
    PFrac root;
    if (square_root_in_k(&R->alpha, &root)) { Substitution S = { R, EULER_1, 0, root, false, NULL }; bool ok = branch(&S, pr, out); pq_free(&root); return ok; }
    if (!pq_is_zero(&R->gamma) && square_root_in_k(&R->gamma, &root)) { Substitution S = { R, EULER_2, 0, root, false, NULL }; bool ok = branch(&S, pr, out); pq_free(&root); return ok; }
    Signed al = sign_of(&R->alpha, pr->assume);
    int sa = al.sign, positive = al.positive;
    MPoly key = al.key;
    bool ok;
    if (sa > 0) ok = letter_branch((Choice){ R, EULER_1 }, pr, out);
    else if (sa < 0) ok = gamma_plan(R, pr, out);
    else {
        Narrowed up = narrowed(pr, &key, positive), down = narrowed(pr, &key, -positive);
        up.pr.assume = &up.assume;
        down.pr.assume = &down.assume;
        ok = letter_branch((Choice){ R, EULER_1 }, &up.pr, out) && gamma_plan(R, &down.pr, out);
    }
    mv_free(&key);
    return ok;
}

// e with every square root's and asin's argument in canonical form (after the shift: sqrt(c*x^2 + b*x + a))
static Expr* canonical_roots(const Expr* e) {
    PFrac p;
    const char* why = NULL;
    if ((e->type == EXPR_SQRT || e->type == EXPR_ASIN) && param_to_pfrac(e->fn_arg, &p, &why)) return create_function(e->type, param_expr(p));
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, canonical_roots(e->binop.left), canonical_roots(e->binop.right));
    if (e->type == EXPR_NEG) return create_neg(canonical_roots(e->operand));
    if (e->type == EXPR_LN) return create_ln(canonical_roots(e->ln_arg));
    if (e->type == EXPR_ATAN || e->type == EXPR_ATANH || e->type == EXPR_SQRT) return create_function(e->type, canonical_roots(e->fn_arg));
    return expr_copy(e);
}

// x + c as an expression, c in K
static Expr* shifted_x(const PFrac* c) {
    PFrac x = pq_from_mp(mv_var('x')), xc = pq_add(&x, c, 1);
    pq_free(&x);
    return param_expr(xc);
}

// with β ≠ 0: x = y − β/(2α) makes Q = α·y² + δ; the integral in y, then y = x + β/(2α)
static bool completed_square(const Radicand* R, const Problem* pr, ParamIntegral* out) {
    const Expr* e = pr->e;
    const ParamAssumptions* assume = pr->assume;
    PFrac two = pq_const_si(2), ta = pq_mul(&two, &R->alpha), h, zero = pq_const_si(0), mh;
    pq_div(&R->beta, &ta, &h);
    mh = pq_add(&zero, &h, -1);
    Expr* down = shifted_x(&mh), *up = shifted_x(&h), *f = param_subst_x(e, down);
    bool ok = integrate_quadratic_root(f, assume, out);
    for (int i = 0; ok && i < out->n_cases; i++) {
        Expr* back = param_subst_x(out->cases[i].answer, up), *tidy = canonical_roots(back);
        free_expr(out->cases[i].answer); free_expr(back);
        out->cases[i].answer = tidy;
    }
    free_expr(down); free_expr(up); free_expr(f);
    pq_free(&two); pq_free(&ta); pq_free(&h); pq_free(&zero); pq_free(&mh);
    return ok;
}

// Δ = β² − 4αγ as a condition: num·den, primitive (Δ = 0 makes Q a constant times a square: sqrt(Q) has |..|)
static MPoly discriminant_key(const Radicand* R) {
    PFrac b2 = pq_mul(&R->beta, &R->beta), ag = pq_mul(&R->alpha, &R->gamma), four = pq_const_si(4), fag = pq_mul(&four, &ag), d = pq_add(&b2, &fag, -1);
    MPoly prod = mv_mul(&d.num, &d.den), key;
    Rational unit;
    rat_init(&unit);
    key = mv_primitive(&prod, &unit);
    rat_clear(&unit); mv_free(&prod);
    pq_free(&b2); pq_free(&ag); pq_free(&four); pq_free(&fag); pq_free(&d);
    MPoly root;
    while (!mv_is_const(&key) && mv_sqrt(&key, &root)) { mv_free(&key); key = root; }   // b² ≠ 0 is b ≠ 0
    return key;
}

// the condition Δ ≠ 0 added to out (unless already there or constant)
static void add_discriminant(ParamIntegral* out, MPoly key) {
    for (int i = 0; i < out->n_nonzero; i++) if (mv_eq(&out->nonzero[i], &key)) { mv_free(&key); return; }
    if (mv_is_const(&key)) { mv_free(&key); return; }
    out->nonzero = realloc(out->nonzero, (size_t)(out->n_nonzero + 1) * sizeof(MPoly));
    out->nonzero[out->n_nonzero++] = key;
}

// p ≠ 0 added to out's conditions (copied, unless already there)
static void add_condition(ParamIntegral* out, const MPoly* p) {
    for (int i = 0; i < out->n_nonzero; i++) if (mv_eq(&out->nonzero[i], p)) return;
    out->nonzero = realloc(out->nonzero, (size_t)(out->n_nonzero + 1) * sizeof(MPoly));
    out->nonzero[out->n_nonzero++] = mv_copy(p);
}

// ∫ f = algebraic + ∫ rational + ∫ rest: each integrated (rationally, by Euler's substitution) and joined, the
// algebraic part added to every case and its conditions to out's
static bool reduced_integral(const QuadReduction* red, const ParamAssumptions* assume, ParamIntegral* out) {
    const Expr* pieces[2] = { red->rational, red->rest };   // integrated apart and joined (one of them a single case)
    bool have = false;
    for (int i = 0; i < 2; i++) {
        if (!pieces[i]) continue;
        ParamIntegral part = { 0 };
        if (!integrate_params_generic(pieces[i], assume, have ? &part : out)) { if (have) free_param_integral(out); return false; }
        if (have && !param_join(out, &part)) { free_param_integral(&part); free_param_integral(out); return false; }
        have = true;
    }
    if (!have) {                                        // purely algebraic: one case
        out->cases = malloc(sizeof(ParamCase));
        out->cases[0] = (ParamCase){ NULL, 0, red->algebraic ? expr_copy(red->algebraic) : create_const(0) };
        out->n_cases = 1;
    } else if (red->algebraic) {
        for (int i = 0; i < out->n_cases; i++) out->cases[i].answer = create_add(expr_copy(red->algebraic), out->cases[i].answer);
    }
    for (int i = 0; i < red->conditions.n_nonzero; i++) add_condition(out, &red->conditions.nonzero[i]);
    return true;
}

// whether some other condition is a multiple of out's i-th (then p ≠ 0 follows from it)
static bool implied(const ParamIntegral* out, int i) {
    for (int k = 0; k < out->n_nonzero; k++) {
        MPoly q;
        if (k == i || mv_is_zero(&out->nonzero[k]) || mv_eq(&out->nonzero[k], &out->nonzero[i]) || !mv_divexact(&out->nonzero[k], &out->nonzero[i], &q)) continue;
        mv_free(&q);
        return true;
    }
    return false;
}

// the conditions that another one implies dropped (b ≠ 0 beside a·b ≠ 0)
static void drop_implied(ParamIntegral* out) {
    int kept = 0;
    for (int i = 0; i < out->n_nonzero; i++)               // dropped ones become 0, skipped by implied
        if (implied(out, i)) { mv_free(&out->nonzero[i]); out->nonzero[i] = mv_zero(); }
    for (int i = 0; i < out->n_nonzero; i++) if (!mv_is_zero(&out->nonzero[i])) out->nonzero[kept++] = out->nonzero[i];
    out->n_nonzero = kept;
}

// ∫ e by the reduction to simple poles first (paramquadred.c), when it applies and the rest integrates
static bool by_reduction(const Expr* e, const Radicand* R, const ParamAssumptions* assume, ParamIntegral* out) {
    QuadReduction red;
    if (!reduce_quadratic_root(e, &R->q, assume, &red)) return false;
    bool ok = reduced_integral(&red, assume, out);
    if (!ok) { free_param_integral(out); *out = (ParamIntegral){ 0 }; }
    quad_reduction_free(&red);
    return ok;
}

// whether a root-free factor written in e (a product, quotient or integer power of them) has a denominator sharing a
// factor with q's numerator
static bool writes_shared_divisor(const Expr* e, const PFrac* q) {
    PFrac f;
    const char* why = NULL;
    long k;
    if (quad_half_power(e, &k)) return false;          // the root itself, not a factor beside it
    if (!param_has_root(e) && param_to_pfrac(e, &f, &why)) {
        bool shared = false;
        for (int side = 0; side < 2 && !shared; side++) {   // in a quotient's divisor the numerator is the denominator
            MPoly g = mv_gcd(side ? &f.num : &f.den, &q->num);
            shared = mv_degree(&g, 'x') > 0;
            mv_free(&g);
        }
        pq_free(&f);
        return shared;
    }
    if (e->type == EXPR_NEG) return writes_shared_divisor(e->operand, q);
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV || e->binop.op == OP_POW))
        return writes_shared_divisor(e->binop.left, q) || (e->binop.op != OP_POW && writes_shared_divisor(e->binop.right, q));
    return false;
}

// e with b·sqrt(q) written (b·q)/sqrt(q) when a factor written beside the root shares a factor with q, so it cancels in
// K(x) before any substitution (sqrt(b − b·x²)/(1 − x²) = b/sqrt(b − b·x²): under Euler the factor met a quartic);
// NULL otherwise (q's own powers, (a + b·x + c·x²)^(5/2), are not rewritten: that would merge the written divisors)
static Expr* cancelled_divisor(const Expr* e, const PFrac* q) {
    SqrtPair p;
    if (!writes_shared_divisor(e, q) || !sqrt_pair_of(e, q, &p)) return NULL;
    MPoly g = mv_gcd(&p.b.den, &q->num);
    bool shared = mv_degree(&g, 'x') > 0;
    mv_free(&g);
    Expr* out = NULL;
    if (shared) {
        out = create_div(param_expr(pq_mul(&p.b, q)), create_sqrt(param_expr(pq_copy(q))));
        if (!pq_is_zero(&p.a)) out = create_add(param_expr(pq_copy(&p.a)), out);
    }
    sqrt_pair_free(&p);
    return out;
}

static bool quadratic_root(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out);

bool integrate_quadratic_root(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    Radicand R = { .has_q = false, .why = NULL };
    collect(&R, e);
    Expr* simpler = R.why || !R.has_q ? NULL : cancelled_divisor(e, &R.q);
    radicand_free(&R);
    if (!simpler) return quadratic_root(e, assume, out);
    bool ok = quadratic_root(simpler, assume, out);   // the same pair a + b·y, its tree without the shared factor
    free_expr(simpler);
    return ok;
}

static bool quadratic_root(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    Radicand R = { .has_q = false, .why = NULL };
    collect(&R, e);
    if (R.why || !R.has_q) { out->reason = R.why ? R.why : "no square root of a quadratic"; radicand_free(&R); return false; }
    MPoly delta = discriminant_key(&R);
    if (mv_is_zero(&delta)) { mv_free(&delta); radicand_free(&R); out->reason = "the square root of a constant times a square (it needs |...|)"; return false; }
    bool done = integrate_even_root(e, &R.q, assume, out);   // other quadratics in the denominator: s or w
    if (!done) { *out = (ParamIntegral){ 0 }; done = by_reduction(e, &R, assume, out); }
    if (done) {
        add_discriminant(out, delta);
        drop_implied(out);
        radicand_free(&R);
        if (out->n_cases > 0) return true;
        free_param_integral(out);
        out->reason = "the integrand is real nowhere";
        return false;
    }
    if (!pq_is_zero(&R.beta)) {
        bool ok = completed_square(&R, &(Problem){ e, assume, { .n = 0 } }, out);
        if (ok) add_discriminant(out, delta); else mv_free(&delta);
        radicand_free(&R);
        return ok;
    }
    Problem pr = { e, assume, { .n = 0 } };
    bool ok = plan(&R, &pr, out);
    if (ok) add_discriminant(out, delta); else mv_free(&delta);
    if (ok && out->n_cases == 0) { ok = false; out->reason = "the integrand is real nowhere"; }
    if (!ok) { const char* why = out->reason; free_param_integral(out); out->reason = why; }
    radicand_free(&R);
    return ok;
}
