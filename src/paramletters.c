// ∫ f dx with letters when a change x = ρ·t + σ splits f into letter-free integrals (the last route of the router,
// for the integrand as given): sin and cos of multiples of one linear H = d·x + c take t = H (ρ = 1/d, σ = −c/d);
// otherwise a binomial base c1·x^n1 + c0·x^n0 takes ρ = |c0/c1|^(1/n), n = n1 − n0, so that it becomes
// c0·x^n0·(1 ± t^n). Then f(ρ·t + σ)·ρ = Σ C_k·g_k(t) with C_k in the letters and g_k letter-free: letters come out of
// a root only when positive, (C·g)^q = (s·C)^q·(s·g)^q with s the sign of C, one sign case per key (at most 3).
// Each g_k is integrated without letters (elliptic integrals included), t = (x − σ)/ρ is put back, and each case's
// answer is checked numerically at letters with its signs. A case where every g_k is real nowhere is left out.
//   sqrt(a + b·x^4): x = (a/b)^(1/4)·t for a·b > 0, sqrt(a)·sqrt(1 + t^4) for a > 0
#include "paramint.h"
#include "paramexpr.h"
#include "pfrac.h"
#include "elliptic.h"
#include "algcollect.h"
#include "ellcollect.h"
#include "tputback.h"
#include "algsqrt.h"
#include "answersimp.h"
#include <stdlib.h>

enum { MAX_SURDS = 6, MAX_PIECES = 256, MAX_POWER = 12, REAL_SAMPLES = 64 };

typedef struct {
    PFrac base;                                         // positive in the case
    Rational power;                                     // −1 < power < 1, not 0
} Surd;

// coef·Π surds·rest(t), rest NULL for 1
typedef struct {
    PFrac coef;
    Surd surds[MAX_SURDS];
    int n_surds;
    Expr* rest;
} Piece;

typedef struct {
    Piece* p;
    int n;
} Pieces;

// the sign cases: the keys asked so far and the signs taken (bit i set: keys[i] < 0)
typedef struct {
    MPoly keys[JOINT_KEYS];
    int n_keys;
    unsigned mask;
    bool overflow;
    const ParamAssumptions* assume;
} Signs;

// x = ρ·t + σ; sin and cos arguments k·H with H = slope·x + offset become k·t (slope 0: no trig)
typedef struct {
    Piece rho;                                          // rest NULL
    PFrac sigma, slope, offset;
} Scaling;

typedef struct {
    Signs* signs;
    const Scaling* scaling;
} Walk;

// --- numbers and signs ---

// q as a number; false when it has letters or x
static bool pq_number(const PFrac* q, Rational* out) {
    if (pq_has_params(q) || pq_has_x(q)) return false;
    if (q->num.n == 0) rat_set_si(out, 0, 1);
    else rat_div(out, &q->num.t[0].c, &q->den.t[0].c);
    return true;
}

static bool is_number(const PFrac* q) { return !pq_has_params(q) && !pq_has_x(q); }

// the sign of q (no x) in the case: a number's own, else its key's (added when new); 0 for zero or too many keys
static int sign_of(Signs* s, const PFrac* q) {
    Rational v;
    rat_init(&v);
    bool number = pq_number(q, &v);
    int known = rat_is_zero(&v) ? 0 : rat_is_negative(&v) ? -1 : 1;
    rat_clear(&v);
    if (number) return known;
    int unit;
    bool strict;
    MPoly key = param_sign_key(q, &unit);
    int assumed = param_sign(&key, s->assume, &strict);
    int i = 0;
    while (i < s->n_keys && !mv_eq(&s->keys[i], &key)) i++;
    if ((assumed && strict) || i < s->n_keys) mv_free(&key);
    if (assumed && strict) return assumed * unit;
    if (i == s->n_keys) {
        if (i == JOINT_KEYS) { s->overflow = true; mv_free(&key); return 0; }
        s->keys[s->n_keys++] = key;
    }
    return ((s->mask >> i) & 1u ? -1 : 1) * unit;
}

// the integer part of r (toward 0)
static long whole_part(const Rational* r) {
    mpz_t q;
    mpz_init(q);
    mpz_tdiv_q(q, mpq_numref(r->val), mpq_denref(r->val));
    long k = mpz_get_si(q);
    mpz_clear(q);
    return k;
}

// f^k for an integer k (through 1/f below 0); false for 0^k, k < 0
static bool pq_power_si(const PFrac* f, long k, PFrac* out) {
    PFrac pos;
    if (!pq_pow(f, labs(k), &pos)) return false;
    if (k >= 0) { *out = pos; return true; }
    PFrac one = pq_const_si(1);
    bool ok = pq_div(&one, &pos, out);
    pq_free(&one); pq_free(&pos);
    return ok;
}

// --- pieces ---

static Piece piece_of(PFrac coef, Expr* rest) {
    Piece p = { 0 };
    p.coef = coef;
    p.rest = rest;
    return p;
}

static void piece_free(Piece* p) {
    pq_free(&p->coef);
    for (int i = 0; i < p->n_surds; i++) { pq_free(&p->surds[i].base); rat_clear(&p->surds[i].power); }
    if (p->rest) free_expr(p->rest);
    p->n_surds = 0;
    p->rest = NULL;
}

static void pieces_free(Pieces* P) {
    for (int i = 0; i < P->n; i++) piece_free(&P->p[i]);
    free(P->p);
    *P = (Pieces){ NULL, 0 };
}

static void pieces_push(Pieces* P, Piece p) {
    P->p = realloc(P->p, (size_t)(P->n + 1) * sizeof(Piece));
    P->p[P->n++] = p;
}

// p's surd i with its integer part moved into the coefficient (removed when none is left); false when that fails
static bool surd_normalized(Piece* p, int i) {
    Surd* s = &p->surds[i];
    long k = whole_part(&s->power);
    if (k != 0) {
        PFrac power, product;
        if (!pq_power_si(&s->base, k, &power)) return false;
        product = pq_mul(&p->coef, &power);
        pq_free(&p->coef); pq_free(&power);
        p->coef = product;
        Rational whole = rat_from_si(k, 1), left;
        rat_init(&left);
        rat_sub(&left, &s->power, &whole);
        rat_set(&s->power, &left);
        rat_clear(&whole); rat_clear(&left);
    }
    if (!rat_is_zero(&s->power)) return true;
    pq_free(&s->base); rat_clear(&s->power);
    p->surds[i] = p->surds[--p->n_surds];
    return true;
}

// t² when q = t⁴ (t² ≥ 0 whichever sign mv_sqrt gives t²), into *out; false otherwise
static bool square_of_square(const MPoly* q, MPoly* out) {
    MPoly s, t;
    if (!mv_sqrt(q, &s)) return false;
    bool ok = mv_sqrt(&s, &t);
    if (!ok) {
        Rational minus = rat_from_si(-1, 1);
        MPoly negated = mv_scale(&s, &minus);
        ok = mv_sqrt(&negated, &t);
        mv_free(&negated); rat_clear(&minus);
    }
    mv_free(&s);
    if (!ok) return false;
    *out = mv_mul(&t, &t);
    mv_free(&t);
    return true;
}

// base^power with base = t⁴ as (t²)^(2·power), exact since t² ≥ 0 (1/c⁴ to the 3/4 is 1/c² to the 3/2), while it applies
static void fourth_powers_halved(PFrac* base, Rational* power) {
    MPoly num, den;
    while (square_of_square(&base->num, &num)) {
        if (!square_of_square(&base->den, &den)) { mv_free(&num); return; }
        PFrac smaller;
        bool same = !pq_make(num, den, &smaller) || pq_eq(&smaller, base);   // 1 = 1⁴: done
        if (same) { pq_free(&smaller); return; }
        pq_free(base);
        *base = smaller;
        Rational two = rat_from_si(2, 1);
        rat_mul(power, power, &two);
        rat_clear(&two);
    }
}

// p times base^power (base positive); false when there are too many surds
static bool surd_times(Piece* p, const PFrac* base_in, const Rational* power_in) {
    PFrac base = pq_copy(base_in);
    Rational power;
    rat_init_set(&power, power_in);
    fourth_powers_halved(&base, &power);
    int i = 0;
    while (i < p->n_surds && !pq_eq(&p->surds[i].base, &base)) i++;
    if (i == p->n_surds && i == MAX_SURDS) { pq_free(&base); rat_clear(&power); return false; }
    if (i == p->n_surds) {
        p->surds[i].base = pq_copy(&base);
        rat_init(&p->surds[i].power);
        p->n_surds++;
    }
    Rational sum;
    rat_init(&sum);
    rat_add(&sum, &p->surds[i].power, &power);
    rat_set(&p->surds[i].power, &sum);
    rat_clear(&sum); rat_clear(&power); pq_free(&base);
    return surd_normalized(p, i);
}

// a·b of two letter-free rests (NULL is 1)
static Expr* rest_product(const Expr* a, const Expr* b) {
    if (!a) return b ? expr_copy(b) : NULL;
    if (!b) return expr_copy(a);
    return create_mul(expr_copy(a), expr_copy(b));
}

// a·b; false when the surds overflow
static bool piece_product(const Piece* a, const Piece* b, Piece* out) {
    *out = piece_of(pq_mul(&a->coef, &b->coef), rest_product(a->rest, b->rest));
    bool ok = true;
    for (int i = 0; i < a->n_surds && ok; i++) ok = surd_times(out, &a->surds[i].base, &a->surds[i].power);
    for (int i = 0; i < b->n_surds && ok; i++) ok = surd_times(out, &b->surds[i].base, &b->surds[i].power);
    if (!ok) piece_free(out);
    return ok;
}

// A·B, every pair; false past MAX_PIECES
static bool pieces_product(const Pieces* A, const Pieces* B, Pieces* out) {
    *out = (Pieces){ NULL, 0 };
    if (A->n * B->n > MAX_PIECES) return false;
    for (int i = 0; i < A->n; i++)
        for (int j = 0; j < B->n; j++) {
            Piece p;
            if (!piece_product(&A->p[i], &B->p[j], &p)) { pieces_free(out); return false; }
            pieces_push(out, p);
        }
    return true;
}

// A + sign·B (B's pieces moved)
static void pieces_append(Pieces* A, Pieces* B, int sign) {
    for (int i = 0; i < B->n; i++) {
        if (sign < 0) { PFrac minus = pq_const_si(-1), c = pq_mul(&B->p[i].coef, &minus); pq_free(&B->p[i].coef); pq_free(&minus); B->p[i].coef = c; }
        pieces_push(A, B->p[i]);
    }
    free(B->p);
    *B = (Pieces){ NULL, 0 };
}

// whether a and b have the same surds
static bool same_surds(const Piece* a, const Piece* b) {
    if (a->n_surds != b->n_surds) return false;
    for (int i = 0; i < a->n_surds; i++) {
        int j = 0;
        while (j < b->n_surds && !pq_eq(&a->surds[i].base, &b->surds[j].base)) j++;
        if (j == b->n_surds || !rat_eq(&a->surds[i].power, &b->surds[j].power)) return false;
    }
    return true;
}

// b = r·a up to the rest, r a number (into *r); false otherwise
static bool rational_multiple(const Piece* a, const Piece* b, Rational* r) {
    PFrac q;
    if (!same_surds(a, b) || !pq_div(&b->coef, &a->coef, &q)) return false;
    bool ok = pq_number(&q, r);
    pq_free(&q);
    return ok;
}

// r·rest as an expression (rest NULL: r)
static Expr* scaled_rest(const Rational* r, const Expr* rest) {
    if (!rest) return create_const_rat(r);
    return rat_is_one(r) ? expr_copy(rest) : create_mul(create_const_rat(r), expr_copy(rest));
}

// a letter-free sum made canonical when it is a rational function
static Expr* tidied(Expr* g) {
    Expr* c = expr_has_sqrt(g) || expr_has_trig(g) ? NULL : canonicalize(g);
    if (!c) return g;
    free_expr(g);
    return c;
}

// A = lead·g with g letter-free (every piece a rational multiple of A's first, up to its rest): g into *g
static bool proportional(const Pieces* A, Expr** g) {
    if (A->n == 0) return false;
    Expr* sum = NULL;
    Rational r;
    rat_init(&r);
    bool ok = true;
    for (int i = 0; i < A->n && ok; i++)
        if ((ok = rational_multiple(&A->p[0], &A->p[i], &r))) sum = expr_append_sum(sum, scaled_rest(&r, A->p[i].rest));
    rat_clear(&r);
    if (!ok) { if (sum) free_expr(sum); return false; }
    *g = tidied(sum);
    return true;
}

// g^q (1/2 as a square root)
static Expr* rest_power(Expr* g, const Rational* q) {
    Rational half = rat_from_si(1, 2);
    bool root = rat_eq(q, &half);
    rat_clear(&half);
    return root ? create_sqrt(g) : create_pow(g, create_const_rat(q));
}

// g's value when it is a number (no x)
static bool constant_value(const Expr* g, Rational* r) {
    if (g->type == EXPR_CONST) { rat_set(r, &g->constant); return true; }
    if (g->type != EXPR_POLY || polynomial_degree(g->poly) > 0) return false;
    if (g->poly->head) rat_set(r, &g->poly->head->coeff);
    else rat_set_si(r, 0, 1);
    return true;
}

// lead·g to the power q: an integer, or (C·g)^q = (s·C)^q·(s·g)^q with s the sign of C (a number C stays inside g;
// a number g joins C, so that no root of a number is integrated)
static bool proportional_power(Walk* w, const Piece* lead, Expr* g, const Rational* q, Piece* out) {
    Rational r;
    rat_init(&r);
    PFrac coef;
    if (constant_value(g, &r)) { PFrac c = pq_from_mp(mv_const(&r)); coef = pq_mul(&lead->coef, &c); pq_free(&c); free_expr(g); g = NULL; }
    else coef = pq_copy(&lead->coef);
    rat_clear(&r);
    bool whole = mpz_cmp_ui(mpq_denref(q->val), 1) == 0, number = g && is_number(&coef);
    int s = whole || number ? 1 : sign_of(w->signs, &coef);
    bool lone_negative = !g && s < 0 && !whole;          // (−1)^q alone: a root of a number in the integrand
    if (s == 0 || lone_negative || (whole && !mpz_fits_slong_p(mpq_numref(q->val)))) { if (g) free_expr(g); pq_free(&coef); return false; }
    if (number && !whole) g = create_mul(param_expr(pq_copy(&coef)), g);
    else if (s < 0) g = create_neg(g);
    *out = piece_of(pq_const_si(1), g ? rest_power(g, q) : NULL);
    bool ok = true;
    if (whole) { pq_free(&out->coef); ok = pq_power_si(&coef, mpz_get_si(mpq_numref(q->val)), &out->coef); }
    else if (!number) {
        PFrac sign = pq_const_si(s), positive = pq_mul(&coef, &sign);
        ok = surd_times(out, &positive, q);
        pq_free(&sign); pq_free(&positive);
    }
    pq_free(&coef);
    for (int i = 0; i < lead->n_surds && ok; i++) {
        Rational p;
        rat_init(&p);
        rat_mul(&p, &lead->surds[i].power, q);
        ok = surd_times(out, &lead->surds[i].base, &p);
        rat_clear(&p);
    }
    if (!ok) piece_free(out);
    return ok;
}

// a copy of p
static Piece piece_copy(const Piece* p) {
    Piece c = piece_of(pq_copy(&p->coef), p->rest ? expr_copy(p->rest) : NULL);
    for (int i = 0; i < p->n_surds; i++) { c.surds[i].base = pq_copy(&p->surds[i].base); rat_init_set(&c.surds[i].power, &p->surds[i].power); }
    c.n_surds = p->n_surds;
    return c;
}

static Pieces pieces_copy(const Pieces* A) {
    Pieces c = { NULL, 0 };
    for (int i = 0; i < A->n; i++) pieces_push(&c, piece_copy(&A->p[i]));
    return c;
}

// A^k for 1 <= k <= MAX_POWER by repeated products
static bool pieces_integer_power(const Pieces* A, long k, Pieces* out) {
    *out = pieces_copy(A);
    for (long j = 1; j < k; j++) {
        Pieces next;
        bool ok = pieces_product(out, A, &next);
        pieces_free(out);
        if (!ok) return false;
        *out = next;
    }
    return true;
}

// A^q: repeated products for a small positive integer q, else A must be proportional to one letter-free g
static bool pieces_power(Walk* w, const Pieces* A, const Rational* q, Pieces* out) {
    *out = (Pieces){ NULL, 0 };
    bool whole = mpz_cmp_ui(mpq_denref(q->val), 1) == 0;
    long k = whole && mpz_fits_slong_p(mpq_numref(q->val)) ? mpz_get_si(mpq_numref(q->val)) : 0;
    if (k >= 1 && k <= MAX_POWER && A->n > 1) return pieces_integer_power(A, k, out);
    Expr* g;
    Piece p;
    if (!proportional(A, &g) || !proportional_power(w, &A->p[0], g, q, &p)) return false;
    pieces_push(out, p);
    return true;
}

// --- the integrand as pieces ---

// t^k as a letter-free rest (NULL for k = 0)
static Expr* t_power(int k) {
    if (k == 0) return NULL;
    Polynomial* p = create_polynomial();
    Rational one = rat_one_val();
    add_term(p, &one, k);
    rat_clear(&one);
    return create_poly_expr(p);
}

// x = ρ·t + σ as pieces
static Pieces x_pieces(const Scaling* sc) {
    Pieces X = { NULL, 0 };
    Piece rho = piece_copy(&sc->rho);
    rho.rest = t_power(1);
    pieces_push(&X, rho);
    if (!pq_is_zero(&sc->sigma)) pieces_push(&X, piece_of(pq_copy(&sc->sigma), NULL));
    return X;
}

// a polynomial in x over K at x = ρ·t + σ, by Horner's rule
static bool polynomial_pieces(const MPoly* p, const Scaling* sc, Pieces* out) {
    Pieces X = x_pieces(sc), acc = { NULL, 0 };
    bool ok = true;
    for (int k = mv_degree(p, 'x'); k >= 0 && ok; k--) {
        Pieces next = { NULL, 0 };
        ok = acc.n == 0 || pieces_product(&acc, &X, &next);
        pieces_free(&acc);
        acc = next;
        MPoly c = mv_coeff(p, 'x', k);
        if (ok && !mv_is_zero(&c)) pieces_push(&acc, piece_of(pq_from_mp(c), NULL));
        else mv_free(&c);
    }
    pieces_free(&X);
    if (ok) *out = acc;
    else pieces_free(&acc);
    return ok;
}

// N/D over K at x = ρ·t + σ: N's pieces times D's to the power −1
static bool fraction_pieces(Walk* w, const PFrac* f, Pieces* out) {
    Pieces num, den = { NULL, 0 }, inverse = { NULL, 0 };
    if (!polynomial_pieces(&f->num, w->scaling, &num)) return false;
    if (!pq_has_x(f) || mv_degree(&f->den, 'x') <= 0) {
        PFrac one = pq_const_si(1);
        MPoly den_copy = mv_copy(&f->den);
        PFrac d = pq_from_mp(den_copy), inv;
        bool ok = pq_div(&one, &d, &inv);
        pq_free(&one); pq_free(&d);
        if (!ok) { pieces_free(&num); return false; }
        for (int i = 0; i < num.n; i++) { PFrac c = pq_mul(&num.p[i].coef, &inv); pq_free(&num.p[i].coef); num.p[i].coef = c; }
        pq_free(&inv);
        *out = num;
        return true;
    }
    Rational minus = rat_from_si(-1, 1);
    bool ok = polynomial_pieces(&f->den, w->scaling, &den) && pieces_power(w, &den, &minus, &inverse);
    rat_clear(&minus);
    pieces_free(&den);
    ok = ok && pieces_product(&num, &inverse, out);
    pieces_free(&num);
    pieces_free(&inverse);
    return ok;
}

static bool walk(Walk* w, const Expr* e, Pieces* out);

// sin or cos of k·H as the letter-free sin or cos of k·t
static bool trig_pieces(Walk* w, const Expr* e, Pieces* out) {
    const Scaling* sc = w->scaling;
    PFrac g, kH;
    const char* why = NULL;
    if (pq_is_zero(&sc->slope) || !param_to_pfrac(e->fn_arg, &g, &why)) return false;
    Rational k;
    rat_init(&k);
    PFrac top = param_coefficient(&g, 1), ratio;
    bool ok = pq_div(&top, &sc->slope, &ratio) && pq_number(&ratio, &k);
    if (ok) {
        MPoly xm = mv_var('x');
        PFrac x = pq_from_mp(xm), sx = pq_mul(&sc->slope, &x), H = pq_add(&sx, &sc->offset, 1), kk = pq_from_mp(mv_const(&k));
        kH = pq_mul(&H, &kk);
        ok = pq_eq(&kH, &g);
        pq_free(&x); pq_free(&sx); pq_free(&H); pq_free(&kk); pq_free(&kH);
        pq_free(&ratio);
    }
    pq_free(&top); pq_free(&g);
    if (ok) {
        Polynomial* kt = create_polynomial();
        add_term(kt, &k, 1);
        Expr* arg = create_poly_expr(kt);
        *out = (Pieces){ NULL, 0 };
        pieces_push(out, piece_of(pq_const_si(1), e->type == EXPR_SIN ? create_sin(arg) : create_cos(arg)));
    }
    rat_clear(&k);
    return ok;
}

// the constant exponent of a power node (false for x or letters in it)
static bool constant_exponent(const Expr* e, Rational* q) {
    PFrac f;
    const char* why = NULL;
    if (!param_to_pfrac(e, &f, &why)) return false;
    bool ok = pq_number(&f, q);
    pq_free(&f);
    return ok;
}

// base^q from the walk of base
static bool power_pieces(Walk* w, const Expr* base, const Rational* q, Pieces* out) {
    Pieces B;
    if (!walk(w, base, &B)) return false;
    bool ok = pieces_power(w, &B, q, out);
    pieces_free(&B);
    return ok;
}

// a + b, a − b, a·b, a/b, a^q
static bool binop_pieces(Walk* w, const Expr* e, Pieces* out) {
    const Expr *l = e->binop.left, *r = e->binop.right;
    Pieces A, B;
    if (e->binop.op == OP_POW) {
        Rational q;
        rat_init(&q);
        bool ok = constant_exponent(r, &q) && power_pieces(w, l, &q, out);
        rat_clear(&q);
        return ok;
    }
    if (!walk(w, l, &A)) return false;
    bool ok;
    if (e->binop.op == OP_DIV) {
        Rational minus = rat_from_si(-1, 1);
        ok = power_pieces(w, r, &minus, &B);
        rat_clear(&minus);
    } else ok = walk(w, r, &B);
    if (!ok) { pieces_free(&A); return false; }
    if (e->binop.op == OP_ADD || e->binop.op == OP_SUB) { pieces_append(&A, &B, e->binop.op == OP_ADD ? 1 : -1); *out = A; return true; }
    ok = pieces_product(&A, &B, out);
    pieces_free(&A); pieces_free(&B);
    return ok;
}

// e at x = ρ·t + σ as Σ coef·surds·rest(t); false for anything else (letters that do not come out)
static bool walk(Walk* w, const Expr* e, Pieces* out) {
    *out = (Pieces){ NULL, 0 };
    PFrac f;
    const char* why = NULL;
    if (!param_has_root(e) && !expr_has_trig(e) && param_to_pfrac(e, &f, &why)) {
        bool ok = fraction_pieces(w, &f, out);
        pq_free(&f);
        return ok;
    }
    switch (e->type) {
        case EXPR_BINOP: return binop_pieces(w, e, out);
        case EXPR_NEG: {
            Pieces A;
            if (!walk(w, e->operand, &A)) return false;
            pieces_append(out, &A, -1);
            return true;
        }
        case EXPR_SQRT: { Rational half = rat_from_si(1, 2); bool ok = power_pieces(w, e->fn_arg, &half, out); rat_clear(&half); return ok; }
        case EXPR_SIN: case EXPR_COS: return trig_pieces(w, e, out);
        default: return false;
    }
}

// --- the change of variable ---

// the first sin or cos argument of e, NULL for none
static const Expr* trig_argument(const Expr* e) {
    switch (e->type) {
        case EXPR_SIN: case EXPR_COS: return e->fn_arg;
        case EXPR_BINOP: { const Expr* a = trig_argument(e->binop.left); return a ? a : trig_argument(e->binop.right); }
        case EXPR_NEG: return trig_argument(e->operand);
        case EXPR_SQRT: return trig_argument(e->fn_arg);
        default: return NULL;
    }
}

// whether q is a small positive integer (a power the walk expands)
static bool expanded_power(const Expr* exponent) {
    Rational q;
    rat_init(&q);
    bool ok = constant_exponent(exponent, &q) && mpz_cmp_ui(mpq_denref(q.val), 1) == 0 && mpz_sgn(mpq_numref(q.val)) > 0;
    rat_clear(&q);
    return ok;
}

// how many powers of x p has
static int x_degrees(const MPoly* p) {
    int n = 0;
    for (int k = mv_degree(p, 'x'); k >= 0; k--) {
        MPoly c = mv_coeff(p, 'x', k);
        n += !mv_is_zero(&c);
        mv_free(&c);
    }
    return n;
}

// the first base with x and letters under a root, a negative or fractional power, or a division: *base its numerator
static bool root_base(const Expr* e, PFrac* base) {
    const char* why = NULL;
    const Expr* b = e->type == EXPR_SQRT ? e->fn_arg
                  : e->type == EXPR_BINOP && e->binop.op == OP_POW && !expanded_power(e->binop.right) ? e->binop.left
                  : e->type == EXPR_BINOP && e->binop.op == OP_DIV ? e->binop.right : NULL;
    if (b && !param_has_root(b) && !expr_has_trig(b) && param_to_pfrac(b, base, &why)) {
        if (pq_has_params(base) && x_degrees(&base->num) >= 2) return true;
        pq_free(base);
    }
    switch (e->type) {
        case EXPR_BINOP: return root_base(e->binop.left, base) || root_base(e->binop.right, base);
        case EXPR_NEG: return root_base(e->operand, base);
        case EXPR_SQRT: return root_base(e->fn_arg, base);
        default: return false;
    }
}

static void scaling_free(Scaling* sc) {
    piece_free(&sc->rho);
    pq_free(&sc->sigma); pq_free(&sc->slope); pq_free(&sc->offset);
}

// t = H = slope·x + offset: x = (t − offset)/slope
static bool trig_scaling(const Expr* arg, Scaling* sc) {
    PFrac H;
    const char* why = NULL;
    if (!param_to_pfrac(arg, &H, &why)) return false;
    bool ok = mv_degree(&H.num, 'x') == 1 && mv_degree(&H.den, 'x') <= 0;
    if (ok) {
        sc->slope = param_coefficient(&H, 1);   // degree 1: the slope is not 0
        sc->offset = param_coefficient(&H, 0);
        PFrac one = pq_const_si(1), inverse, minus;
        ok = pq_div(&one, &sc->slope, &inverse);
        if (ok) {
            sc->rho = piece_of(inverse, NULL);
            pq_div(&sc->offset, &sc->slope, &minus);
            PFrac zero = pq_const_si(0);
            sc->sigma = pq_add(&zero, &minus, -1);
            pq_free(&zero); pq_free(&minus);
        }
        pq_free(&one);
    }
    pq_free(&H);
    return ok;
}

// the two degrees and coefficients of a binomial in x, false for other numerators
static bool binomial_terms(const PFrac* base, int* n1, int* n0, PFrac* c1, PFrac* c0) {
    int found = 0;
    for (int k = mv_degree(&base->num, 'x'); k >= 0; k--) {
        MPoly c = mv_coeff(&base->num, 'x', k);
        if (mv_is_zero(&c)) { mv_free(&c); continue; }
        if (++found > 2) { mv_free(&c); pq_free(c1); pq_free(c0); return false; }
        if (found == 1) { *n1 = k; *c1 = pq_from_mp(c); }
        else { *n0 = k; *c0 = pq_from_mp(c); }
    }
    if (found == 1) pq_free(c1);
    return found == 2;
}

// x = ρ·t with ρ = (s·c0/c1)^(1/n) for the binomial c1·x^n1 + c0·x^n0 (s its sign); ρ = 1 when the ratio is a number
static bool binomial_scaling(Walk* w, const PFrac* base, Scaling* sc) {
    int n1, n0;
    PFrac c1, c0, ratio;
    if (!binomial_terms(base, &n1, &n0, &c1, &c0)) return false;
    bool ok = pq_div(&c0, &c1, &ratio);
    pq_free(&c1); pq_free(&c0);
    if (!ok) return false;
    sc->rho = piece_of(pq_const_si(1), NULL);
    int s = is_number(&ratio) ? 1 : sign_of(w->signs, &ratio);
    if (s != 0 && !is_number(&ratio)) {
        PFrac sign = pq_const_si(s), positive = pq_mul(&ratio, &sign);
        Rational power = rat_from_si(1, n1 - n0);
        ok = surd_times(&sc->rho, &positive, &power);
        pq_free(&sign); pq_free(&positive); rat_clear(&power);
    }
    pq_free(&ratio);
    if (s == 0 || !ok) { piece_free(&sc->rho); return false; }
    return true;
}

// the change of variable for e in the case: by sin and cos arguments, else by a binomial base, else none; false
// (nothing kept) when the one it needs does not apply
static bool scaling_of(Walk* w, const Expr* e, Scaling* sc) {
    *sc = (Scaling){ .sigma = pq_const_si(0), .slope = pq_const_si(0), .offset = pq_const_si(0) };
    const Expr* arg = trig_argument(e);
    PFrac base;
    if (arg) {
        pq_free(&sc->sigma); pq_free(&sc->slope); pq_free(&sc->offset);
        return trig_scaling(arg, sc);
    }
    if (!root_base(e, &base)) { sc->rho = piece_of(pq_const_si(1), NULL); return true; }
    bool ok = binomial_scaling(w, &base, sc);
    pq_free(&base);
    if (!ok) { pq_free(&sc->sigma); pq_free(&sc->slope); pq_free(&sc->offset); }
    return ok;
}

// --- the cases ---

// f·dx at x = ρ·t + σ as pieces in t
static bool integrand_pieces(Walk* w, const Expr* e, Pieces* out) {
    Pieces f, rho = { NULL, 0 };
    if (!walk(w, e, &f)) return false;
    pieces_push(&rho, piece_copy(&w->scaling->rho));
    bool ok = pieces_product(&f, &rho, out);
    pieces_free(&f); pieces_free(&rho);
    return ok;
}

// one letter coefficient and the letter-free integrand it multiplies
typedef struct {
    const Piece* lead;
    Expr* g;
} Group;

// the pieces grouped by coefficient (rational multiples of one lead): their count, the groups in out (P long)
static int grouped(const Pieces* P, Group* out) {
    bool* used = calloc((size_t)P->n, sizeof(bool));
    int n = 0;
    Rational r;
    rat_init(&r);
    for (int i = 0; i < P->n; i++) {
        if (used[i]) continue;
        Expr* sum = NULL;
        for (int j = i; j < P->n; j++)
            if (!used[j] && rational_multiple(&P->p[i], &P->p[j], &r)) { used[j] = true; sum = expr_append_sum(sum, scaled_rest(&r, P->p[j].rest)); }
        out[n++] = (Group){ &P->p[i], tidied(sum) };
    }
    rat_clear(&r);
    free(used);
    return n;
}

// whether a letter-free g is real at some sample point
static bool real_somewhere(const Expr* g) {
    for (int k = 0; k < REAL_SAMPLES; k++) if (sqrt_real_at(g, -9.83 + 0.3121 * k)) return true;
    return false;
}

// e·f with NULL as 1 (both taken)
static Expr* times(Expr* e, Expr* f) { return !e ? f : !f ? e : create_mul(e, f); }

// a polynomial in the letters as a factor, NULL for 1
static Expr* letter_factor(const MPoly* p) {
    MPoly one = mv_const_si(1);
    bool unit = mv_eq(p, &one);
    mv_free(&one);
    if (unit) return NULL;
    if (mv_is_const(p)) return create_const_rat(&p->t[0].c);       // a number prints as one (-1 * s as -s)
    return param_expr(pq_from_mp(mv_copy(p)));
}

// coef·Π surds as one fraction (negative powers in the denominator), NULL for 1
static Expr* coefficient_expr(const Piece* p) {
    Expr *num = letter_factor(&p->coef.num), *den = letter_factor(&p->coef.den);
    for (int i = 0; i < p->n_surds; i++) {
        Rational size;
        rat_init(&size);
        rat_abs(&size, &p->surds[i].power);
        Expr* s = rest_power(param_expr(pq_copy(&p->surds[i].base)), &size);
        if (rat_is_negative(&p->surds[i].power)) den = times(den, s);
        else num = times(num, s);
        rat_clear(&size);
    }
    if (!den) return num;
    return create_div(num ? num : create_const(1), den);
}

// 1/p for a piece without a rest: the coefficient and the surds' bases inverted
static Piece inverse_piece(const Piece* p) {
    PFrac one = pq_const_si(1), inverse;
    pq_div(&one, &p->coef, &inverse);
    Piece q = piece_of(inverse, NULL);
    for (int i = 0; i < p->n_surds; i++) {
        pq_div(&one, &p->surds[i].base, &q.surds[i].base);
        rat_init_set(&q.surds[i].power, &p->surds[i].power);
    }
    q.n_surds = p->n_surds;
    pq_free(&one);
    return q;
}

// t in x: H itself for sin and cos, else x/ρ
static Expr* t_of_x(const Scaling* sc) {
    if (!pq_is_zero(&sc->slope)) {
        MPoly xm = mv_var('x');
        PFrac x = pq_from_mp(xm), sx = pq_mul(&sc->slope, &x), H = pq_add(&sx, &sc->offset, 1);
        pq_free(&x); pq_free(&sx);
        return param_expr(H);
    }
    Piece inverse = inverse_piece(&sc->rho);
    Expr* factor = coefficient_expr(&inverse);
    piece_free(&inverse);
    return factor ? create_mul(factor, create_var("x")) : create_var("x");
}

// the conditions of a coefficient: its denominator ≠ 0 (letters only)
static void coefficient_conditions(ParamAnswer* a, const Piece* p) {
    if (mv_has_params(&p->coef.den)) answer_nonzero(a, &p->coef.den);
    for (int i = 0; i < p->n_surds; i++) {
        if (mv_has_params(&p->surds[i].base.num)) answer_nonzero(a, &p->surds[i].base.num);
        if (mv_has_params(&p->surds[i].base.den)) answer_nonzero(a, &p->surds[i].base.den);
    }
}

// e with the groups' algebraic parts as one fraction when that is shorter (algcollect.c); e taken
static Expr* with_algebraic_collected(Expr* e) {
    Expr* algebraic = algebraic_collected(e);
    if (!algebraic) return e;
    free_expr(e);
    return algebraic;
}

// the shorter of a and b (both taken; b may be NULL)
static Expr* shorter_answer(Expr* a, Expr* b) {
    if (!b) return a;
    bool first = elliptic_answer_cost(a) <= elliptic_answer_cost(b);
    free_expr(first ? b : a);
    return first ? a : b;
}

// Σ coefs[k]·answers[k], the plain sum or with the elliptic terms collected, each then with its algebraic parts as one
// fraction, the shorter of the two finished forms (collecting can cost a node that the algebraic step then repays
// many times over); all taken
static Expr* joined_groups(Expr** coefs, Expr** answers, int n) {
    Expr* collected = elliptic_collected(coefs, answers, n), *sum = NULL;
    for (int k = 0; k < n; k++) {
        sum = expr_append_sum(sum, coefs[k] ? create_mul(expr_copy(coefs[k]), expr_copy(answers[k])) : expr_copy(answers[k]));
        if (coefs[k]) free_expr(coefs[k]);
        free_expr(answers[k]);
    }
    return shorter_answer(with_algebraic_collected(sum), collected ? with_algebraic_collected(collected) : NULL);
}

// Σ coef·G(t(x)) over the groups, G = ∫ g dt without letters; *form NULL when every g is real nowhere
static bool groups_integrated(const Group* G, int n, const Scaling* sc, ParamAnswer* a, Expr** form, const char** why) {
    int real = 0;
    for (int i = 0; i < n; i++) real += real_somewhere(G[i].g);
    *form = NULL;
    if (real == 0) return true;
    if (real < n) { *why = "a letter-free part that is real nowhere beside one that is real (with parameters)"; return false; }
    Expr* t = t_of_x(sc), **coefs = malloc((size_t)n * sizeof(Expr*)), **answers = malloc((size_t)n * sizeof(Expr*));
    int done = 0;
    for (; done < n; done++) {
        const Expr* before = elliptic_cost_put_back(pq_is_zero(&sc->slope) ? t : NULL);   // x = ρ·t: forms measured in x
        Expr* F = integrate_letter_free(G[done].g, why);
        elliptic_cost_put_back(before);
        if (!F) break;
        answers[done] = pq_is_zero(&sc->slope) ? scaled_put_back(F, t) : expr_subst_x(F, t);   // t = x/ρ, ρ > 0: signs in x
        coefs[done] = coefficient_expr(G[done].lead);
        free_expr(F);
        coefficient_conditions(a, G[done].lead);
    }
    free_expr(t);
    if (done == n) *form = joined_groups(coefs, answers, n);
    else for (int k = 0; k < done; k++) { if (coefs[k]) free_expr(coefs[k]); free_expr(answers[k]); }
    free(coefs); free(answers);
    return done == n;
}

// the answer of the case s->mask into *form (NULL: real nowhere); false with *why when it is not found
static bool case_form(const Expr* e, Signs* s, ParamAnswer* a, Expr** form, const char** why) {
    Walk w = { s, NULL };
    Scaling sc;
    Pieces P;
    *why = "letters that no scaling of x separates from it (with parameters)";
    if (!scaling_of(&w, e, &sc)) return false;
    w.scaling = &sc;
    bool ok = integrand_pieces(&w, e, &P);
    if (ok && s->overflow) { pieces_free(&P); ok = false; }
    if (ok) {
        Group* G = malloc((size_t)P.n * sizeof(Group));
        int n = grouped(&P, G);
        ok = groups_integrated(G, n, &sc, a, form, why);
        for (int i = 0; i < n; i++) free_expr(G[i].g);
        free(G);
        pieces_free(&P);
    }
    if (ok && !pq_is_zero(&sc.slope) && mv_has_params(&sc.slope.num)) answer_nonzero(a, &sc.slope.num);
    scaling_free(&sc);
    return ok;
}

// --- the driver ---

// the case's signs as a domain for the check
static int case_signs(const Signs* s, ParamSign* out) {
    for (int i = 0; i < s->n_keys; i++) out[i] = (ParamSign){ s->keys[i], (s->mask >> i) & 1u ? -1 : 1 };
    return s->n_keys;
}

// the answer of a case checked against e: 1 agrees, 0 the signs are impossible, −1 otherwise
static int checked(const Expr* form, const Expr* e, const Signs* s, const ParamAnswer* a) {
    ParamSign signs[JOINT_KEYS];
    SimplifyDomain d = { signs, case_signs(s, signs), a->nonzero, a->n_nonzero };
    return integral_agrees(form, e, &d);
}

typedef struct {
    Signs signs;
    Expr* forms[1 << JOINT_KEYS];
    ParamAnswer answer;
} Enumeration;

static void forms_free(Enumeration* en) {
    for (int m = 0; m < (1 << JOINT_KEYS); m++) if (en->forms[m]) { free_expr(en->forms[m]); en->forms[m] = NULL; }
}

// every sign case's form, restarted when a case asks a new key; false with *why
static bool all_forms(const Expr* e, Enumeration* en, const char** why) {
    unsigned mask = 0;
    while (mask < (1u << en->signs.n_keys)) {
        int before = en->signs.n_keys;
        en->signs.mask = mask;
        if (!case_form(e, &en->signs, &en->answer, &en->forms[mask], why)) return false;
        if (en->signs.n_keys > before) { forms_free(en); mask = 0; continue; }   // a new key: every case again
        int verdict = en->forms[mask] ? checked(en->forms[mask], e, &en->signs, &en->answer) : 0;
        if (verdict < 0) { *why = "an answer with parameters that did not check numerically"; return false; }
        if (verdict == 0 && en->forms[mask]) { free_expr(en->forms[mask]); en->forms[mask] = NULL; }   // impossible signs
        mask++;
    }
    return true;
}

// whether the route applies: letters, and roots or sin/cos, nothing else (exp, ln, inverse functions)
static bool applies(const Expr* e) {
    return param_special_allowed() && expr_has_param(e) && (param_has_root(e) || expr_has_trig(e)) && !expr_has_exp(e) &&
           !expr_has_ln(e) && !expr_has_inverse(e) && !expr_has_atan(e);
}

// the forms as the answer's terms: one joint term over the keys, or the only form
static bool answer_of(Enumeration* en, ParamIntegral* out, const char** why) {
    Signs* s = &en->signs;
    bool any = false;
    for (int m = 0; m < (1 << s->n_keys); m++) any = any || en->forms[m];
    if (!any) { *why = "the integrand is real nowhere (with parameters)"; return false; }
    for (int i = 0; i < s->n_keys; i++) answer_nonzero(&en->answer, &s->keys[i]);
    if (s->n_keys == 0) answer_add(&en->answer, en->forms[0]);
    else {
        JointTerm j = { .n_keys = s->n_keys };
        for (int i = 0; i < s->n_keys; i++) j.keys[i] = mv_copy(&s->keys[i]);
        for (int m = 0; m < (1 << s->n_keys); m++) j.forms[m] = en->forms[m];
        answer_joint(&en->answer, j);
    }
    for (int m = 0; m < (1 << JOINT_KEYS); m++) en->forms[m] = NULL;   // moved into the answer
    return answer_cases(&en->answer, out);
}

bool integrate_letters_scaled(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    *out = (ParamIntegral){ 0 };
    out->reason = "letters that no scaling of x separates from it (with parameters)";
    if (!applies(e)) return false;
    Enumeration en = { .signs = { .assume = assume }, .answer = { .assume = assume } };
    const char* why = out->reason;
    bool ok = all_forms(e, &en, &why) && answer_of(&en, out, &why);
    if (!ok && !out->cases) out->reason = why;
    forms_free(&en);
    answer_free(&en.answer);
    for (int i = 0; i < en.signs.n_keys; i++) mv_free(&en.signs.keys[i]);
    return ok;
}
