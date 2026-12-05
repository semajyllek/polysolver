// Square roots normalized to one squarefree radicand (parameters): when every square root of f is a factor of a
// product (effective exponent e: k for B^(k/2) times the integer powers and quotient signs above it),
//   sqrt(N/D) = ρ·sqrt(N·D)/D,   N·D = c·s²·r (c its content in the parameters, r squarefree over K[x]),
//   sqrt(r_1)^e_1 ··· = r_i^((e_i − ε_i)/2) ··· times sqrt(T), T = Π r_i with e_i odd, again T = s_T²·r_T,
// so f = ratio · g with g = f with the roots written s^e/D^e · r^((e − ε)/2) · s_T·sqrt(r_T), and ratio = (the roots
// as written)/(their replacement), whose square is a constant: locally constant. ∫ f = ratio · ∫ g. Taken when the
// radicand left has degree at most 2 in x (sqrt(a + b·x)·sqrt(c + d·x) → sqrt((a + b·x)(c + d·x)),
// x^(3/2)·sqrt(b·x + c·x²) → x²·sqrt(b + c·x), (a + b·x³)²^(3/2) → (a + b·x³)³) and something changed.
#include "paramquad.h"
#include "paramexpr.h"
#include <stdlib.h>

enum { MAX_FACTORS = 12 };

typedef struct {
    const Expr* node;           // B^(k/2) as written
    long exponent;              // sqrt(B)'s effective exponent in f
    PFrac base;
    MPoly square, free;         // N·D = square²·free (the content and sign in free)
    MPoly den;                  // D
} RootFactor;

typedef struct {
    RootFactor f[MAX_FACTORS];
    int n;
    bool failed;
} RootFactors;

// an integer exponent of a power node, into *n
static bool integer_power(const Expr* e, long* n) {
    PFrac p;
    const char* why = NULL;
    if (e->type != EXPR_BINOP || e->binop.op != OP_POW || !param_to_pfrac(e->binop.right, &p, &why)) return false;
    bool ok = mv_is_const(&p.num) && mv_is_const(&p.den) && p.num.n == 1 && rat_is_one(&p.den.t[0].c)
           && mpz_cmp_ui(mpq_denref(p.num.t[0].c.val), 1) == 0 && mpz_fits_slong_p(mpq_numref(p.num.t[0].c.val));
    if (ok) *n = mpz_get_si(mpq_numref(p.num.t[0].c.val));
    pq_free(&p);
    return ok;
}

// --- squarefree splitting over K[x] ---

// q ← q·a^k
static void times_power(MPoly* q, const MPoly* a, int k) {
    for (int i = 0; i < k; i++) { MPoly t = mv_mul(q, a); mv_free(q); *q = t; }
}

// a/b exactly (1 when it is not: never, the gcd divides)
static MPoly quotient(const MPoly* a, const MPoly* b) {
    MPoly q;
    return mv_divexact(a, b, &q) ? q : mv_const_si(1);
}

// p = square²·free with free squarefree in x (p's content and sign in it), by Yun's decomposition: w = a/gcd(a, a'), y = a'/gcd, z = y − w',
// then a_i = gcd(w, z) of multiplicity i, w ← w/a_i, y ← z/a_i (odd multiplicities to free, halves to square)
static void split_square(const MPoly* p, MPoly* square, MPoly* free_part) {
    MPoly content = mv_content(p, 'x'), a = quotient(p, &content);
    *square = mv_const_si(1);
    *free_part = mv_const_si(1);
    if (mv_degree(&a, 'x') <= 0) { mv_free(&content); mv_free(&a); mv_free(free_part); *free_part = mv_copy(p); return; }
    MPoly da = mv_derivative(&a, 'x'), g = mv_gcd(&a, &da), w = quotient(&a, &g), y = quotient(&da, &g);
    for (int i = 1; mv_degree(&w, 'x') > 0 && i < 64; i++) {
        MPoly dw = mv_derivative(&w, 'x'), z = mv_add(&y, &dw, -1), ai = mv_gcd(&w, &z);
        if (i % 2) times_power(free_part, &ai, 1);
        times_power(square, &ai, i / 2);
        MPoly nw = quotient(&w, &ai), ny = quotient(&z, &ai);
        mv_free(&dw); mv_free(&z); mv_free(&ai); mv_free(&w); mv_free(&y);
        w = nw; y = ny;
    }
    mv_free(&content); mv_free(&a); mv_free(&da); mv_free(&g); mv_free(&w); mv_free(&y);
    MPoly s2 = mv_mul(square, square);                  // free = p/square², its content and sign kept under the root:
    mv_free(free_part);                                 // (1 + x)(1 − x) stays 1 − x², real where f is
    *free_part = quotient(p, &s2);
    mv_free(&s2);
}

// --- the roots of f ---

static void collect(const Expr* e, long power, RootFactors* R) {
    long k, n;
    if (R->failed || !param_has_root(e)) return;
    if (quad_half_power(e, &k)) {
        RootFactor* f = &R->f[R->n];
        const char* why = NULL;
        if (R->n == MAX_FACTORS || !param_to_pfrac(quad_root_base(e), &f->base, &why)) { R->failed = true; return; }
        MPoly nd = mv_mul(&f->base.num, &f->base.den);
        split_square(&nd, &f->square, &f->free);
        mv_free(&nd);
        f->den = mv_copy(&f->base.den);
        f->node = e;
        f->exponent = k * power;
        R->n++;
        return;
    }
    if (integer_power(e, &n)) { collect(e->binop.left, power * n, R); return; }
    if (e->type == EXPR_NEG) { collect(e->operand, power, R); return; }
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV)) {
        collect(e->binop.left, power, R);
        collect(e->binop.right, e->binop.op == OP_DIV ? -power : power, R);
        return;
    }
    R->failed = true;                                   // a root in a sum, a function or a fractional power: not ours
}

static void factors_free(RootFactors* R) {
    for (int i = 0; i < R->n; i++) { pq_free(&R->f[i].base); mv_free(&R->f[i].square); mv_free(&R->f[i].free); mv_free(&R->f[i].den); }
    R->n = 0;
}

// --- the replacement ---

typedef struct {
    PFrac rational;             // s^e/D^e · r^((e − ε)/2) · s_T
    MPoly radicand;             // r_T
} Replacement;

// --- the rational part as a product over pairwise coprime bases (no gcd of the large powers) ---

typedef struct {
    MPoly* base;
    long* exponent;
    int n, cap;
    PFrac constant;             // the numbers, apart
} Bases;

static void bases_append(Bases* B, MPoly p, long k) {
    if (B->n == B->cap) {
        B->cap = B->cap ? 2 * B->cap : 8;
        B->base = realloc(B->base, (size_t)B->cap * sizeof(MPoly));
        B->exponent = realloc(B->exponent, (size_t)B->cap * sizeof(long));
    }
    B->base[B->n] = p;
    B->exponent[B->n++] = k;
}

// B ← B·p^k (p taken), keeping the bases pairwise coprime: a common factor g with a base q^j splits it into
// g^(j + k), (q/g)^j and (p/g)^k, each added again
static void bases_add(Bases* B, MPoly p, long k) {
    if (k == 0 || mv_is_zero(&p)) { mv_free(&p); return; }
    if (mv_is_const(&p)) {                              // a number: into the constant
        PFrac c = pq_from_mp(p), ck, t;
        if (pq_pow(&c, k, &ck)) { t = pq_mul(&B->constant, &ck); pq_free(&B->constant); B->constant = t; pq_free(&ck); }
        pq_free(&c);
        return;
    }
    for (int i = 0; i < B->n; i++) {
        MPoly g = mv_gcd(&p, &B->base[i]);
        if (mv_is_const(&g)) { mv_free(&g); continue; }
        MPoly q = B->base[i];
        long j = B->exponent[i];
        B->base[i] = B->base[--B->n];                   // q leaves the list
        B->exponent[i] = B->exponent[B->n];
        MPoly q_rest = quotient(&q, &g), p_rest = quotient(&p, &g);
        mv_free(&q); mv_free(&p);
        bases_add(B, g, j + k);
        bases_add(B, q_rest, j);
        bases_add(B, p_rest, k);
        return;
    }
    bases_append(B, p, k);
}

// Π base^exponent as a fraction: numerator and denominator coprime by construction
static PFrac bases_product(Bases* B) {
    MPoly num = mv_const_si(1), den = mv_const_si(1);
    for (int i = 0; i < B->n; i++) {
        MPoly power = mv_pow(&B->base[i], (unsigned)labs(B->exponent[i])), *side = B->exponent[i] > 0 ? &num : &den;
        MPoly t = mv_mul(side, &power);
        mv_free(side); mv_free(&power); mv_free(&B->base[i]);
        *side = t;
    }
    free(B->base); free(B->exponent);
    PFrac product = pq_coprime(num, den), out = pq_mul(&product, &B->constant);
    pq_free(&product); pq_free(&B->constant);
    return out;
}

// T = Π r_i over the odd exponents, split as s_T²·r_T: the radicand left, computed before any rational arithmetic
static void odd_product(const RootFactors* R, MPoly* square, MPoly* radicand) {
    MPoly total = mv_const_si(1);
    for (int i = 0; i < R->n; i++) {
        if (R->f[i].exponent % 2 == 0) continue;
        MPoly t = mv_mul(&total, &R->f[i].free);
        mv_free(&total);
        total = t;
    }
    split_square(&total, square, radicand);
    mv_free(&total);
}

// the replacement, when its radicand has degree at most 2 in x (false otherwise: the rational part is not built for
// nothing). The rational part s_T·Π s^e·D^(−e)·r^((e − ε)/2) over coprime bases: (c + d·sin)^(−9/2) under tan(H/2)
// made powers of quartics in four letters whose gcds took minutes
static bool replacement_of(const RootFactors* R, Replacement* out) {
    MPoly square;
    odd_product(R, &square, &out->radicand);
    if (mv_degree(&out->radicand, 'x') > 2) { mv_free(&square); mv_free(&out->radicand); return false; }
    Bases B = { NULL, NULL, 0, 0, pq_const_si(1) };
    bases_add(&B, square, 1);
    for (int i = 0; i < R->n; i++) {
        const RootFactor* f = &R->f[i];
        long e = f->exponent, half = (e - (e % 2 != 0 ? 1 : 0)) / 2;
        bases_add(&B, mv_copy(&f->square), e);
        bases_add(&B, mv_copy(&f->den), -e);
        bases_add(&B, mv_copy(&f->free), half);
    }
    out->rational = bases_product(&B);
    return true;
}

// whether the rewriting changes anything: several roots, a square part, a denominator, or content taken out
static bool changes(const RootFactors* R, const Replacement* r) {
    if (R->n > 1) return true;
    const RootFactor* f = &R->f[0];
    return mv_degree(&f->square, 'x') > 0 || mv_degree(&f->den, 'x') > 0 || mv_degree(&r->radicand, 'x') < mv_degree(&f->base.num, 'x');
}

// e with every collected root replaced by 1
static Expr* without_roots(const Expr* e, const RootFactors* R) {
    for (int i = 0; i < R->n; i++) if (R->f[i].node == e) return create_const(1);
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, without_roots(e->binop.left, R), without_roots(e->binop.right, R));
        case EXPR_NEG: return create_neg(without_roots(e->operand, R));
        default: return expr_copy(e);
    }
}

// the replacement as an expression
static Expr* replacement_expr(const Replacement* r) {
    Expr* rational = param_expr(pq_copy(&r->rational));
    if (mv_degree(&r->radicand, 'x') <= 0) return rational;           // a constant radicand goes into the ratio
    return create_mul(rational, create_sqrt(param_expr(pq_from_mp(mv_copy(&r->radicand)))));
}

// (the roots as written)/(their replacement): Π sqrt(B)^e / replacement
static Expr* ratio_expr(const RootFactors* R, const Replacement* r) {
    Expr* roots = NULL;
    for (int i = 0; i < R->n; i++) {
        Expr* root = create_sqrt(param_expr(pq_copy(&R->f[i].base)));
        if (R->f[i].exponent != 1) root = create_binop_expr(OP_POW, root, create_const(R->f[i].exponent));
        roots = roots ? create_mul(roots, root) : root;
    }
    return create_div(roots, replacement_expr(r));
}

// whether p's squarefree part has degree >= 2 in x (x^k and (d + e·x)^k do not)
static bool squarefree_quadratic(const MPoly* p) {
    MPoly square, free_part;
    split_square(p, &square, &free_part);
    bool found = mv_degree(&free_part, 'x') >= 2;
    mv_free(&square); mv_free(&free_part);
    return found;
}

// whether e's root-free factors have a quadratic divisor: one written with parameters (a + c·x² in a denominator), or a
// fraction's parameter-free denominator (dx/dt = 2/(1 + t²); with parameters it is a product of the written factors,
// x·(1 + a·x) after exp(2·atanh(a·x)) is rewritten, which split)
static bool quadratic_divisor(const Expr* e, long power) {
    PFrac p;
    const char* why = NULL;
    long n;
    if (!param_has_root(e) && param_to_pfrac(e, &p, &why)) {
        bool written = power < 0 && mv_degree(&p.den, 'x') <= 0 && mv_has_params(&p.num) && squarefree_quadratic(&p.num);
        const MPoly* below = power < 0 ? &p.num : &p.den;
        MPoly content = mv_content(below, 'x'), primitive = quotient(below, &content);   // 2/((1 + t²)·f): 1 + t²
        bool fraction = mv_degree(&primitive, 'x') >= 2 && !mv_has_params(&primitive) && squarefree_quadratic(&primitive);
        mv_free(&content); mv_free(&primitive);
        pq_free(&p);
        return written || fraction;
    }
    if (e->type == EXPR_NEG) return quadratic_divisor(e->operand, power);
    if (integer_power(e, &n)) return quadratic_divisor(e->binop.left, power * n);
    if (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV))
        return quadratic_divisor(e->binop.left, power) || quadratic_divisor(e->binop.right, e->binop.op == OP_DIV ? -power : power);
    return false;
}

// a radicand with parameters and an x term beside a quadratic divisor: after the shift the divisor is not even and
// Euler's substitution meets a quartic it does not split, through slow gcds (these were refused at once before)
static bool euler_quartic(const Expr* e, const MPoly* radicand) {
    if (mv_degree(radicand, 'x') != 2 || !mv_has_params(radicand)) return false;
    MPoly mid = mv_coeff(radicand, 'x', 1);
    bool odd = !mv_is_zero(&mid);
    mv_free(&mid);
    return odd && quadratic_divisor(e, 1);
}

bool integrate_normalized_roots(const Expr* e, const ParamAssumptions* assume, ParamIntegral* out) {
    RootFactors R = { .n = 0, .failed = false };
    collect(e, 1, &R);
    bool ok = !R.failed && R.n > 0;
    Replacement r = { { 0 }, { 0 } };
    bool built = ok && replacement_of(&R, &r);
    ok = built && changes(&R, &r) && !euler_quartic(e, &r.radicand);
    if (ok) {
        Expr* g = create_mul(without_roots(e, &R), replacement_expr(&r));
        ok = integrate_params_generic(g, assume, out);
        free_expr(g);
        if (ok) {
            Expr* ratio = ratio_expr(&R, &r);
            for (int i = 0; i < out->n_cases; i++) out->cases[i].answer = create_mul(expr_copy(ratio), out->cases[i].answer);
            free_expr(ratio);
        }
    }
    if (built) { pq_free(&r.rational); mv_free(&r.radicand); }
    factors_free(&R);
    if (!ok && !out->reason) out->reason = "roots that do not reduce to one square root of degree 2 or less (with parameters)";
    return ok;
}
