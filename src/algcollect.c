// The non-elliptic terms of a letter answer as one fraction. Atoms (roots, functions, tan(u)) become spare letters, so
// the sum is rational in x and the letters and param_to_pfrac makes it one fraction N/D; it is written back with each
// atom monomial once, Σ_m m·N_m / Σ_m m·D_m, or Σ_m m·(N_m/D) when D has no atom, and kept only when shorter. Treating
// the atoms as independent letters is exact (no identity between them is used), so the value is unchanged everywhere.
#include "algcollect.h"
#include "ellcollect.h"
#include "paramexpr.h"
#include "paramint.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_ATOMS = 8, MAX_COLLECTED_TERMS = 400 };

typedef struct {
    const Expr* atom[MAX_ATOMS];
    char* text[MAX_ATOMS];
    char letter[MAX_ATOMS];
    int n;
    bool used[MP_VARS];                                 // letters taken (the expression's and the atoms')
    bool ok;
} Atoms;

// whether e is rational in x and the letters at its top (recursion goes into sums, products and integer powers)
static bool is_atom(const Expr* e) {
    switch (e->type) {
        case EXPR_CONST: case EXPR_VAR: case EXPR_PARAM: case EXPR_PFRAC: case EXPR_POLY: case EXPR_RATIONAL_FN: case EXPR_NEG: return false;
        case EXPR_BINOP:
            if (expr_is_tan_ratio(e)) return true;
            if (e->binop.op != OP_POW) return false;
            return e->binop.right->type != EXPR_CONST || mpz_cmp_ui(mpq_denref(e->binop.right->constant.val), 1) != 0;
        default: return true;
    }
}

// the letter standing for atom e (a new one when its text is new); 0 when the letters run out
static char atom_letter(Atoms* a, const Expr* e) {
    char* text = expr_to_string(e);
    for (int i = 0; i < a->n; i++) if (strcmp(a->text[i], text) == 0) { free(text); return a->letter[i]; }
    char letter = 0;
    for (const char* l = "zywvutsrqponmlkjhgfdcba"; *l && !letter; l++) if (!a->used[*l - 'a']) letter = *l;
    if (!letter || a->n == MAX_ATOMS) { free(text); a->ok = false; return 0; }
    a->used[letter - 'a'] = true;
    a->atom[a->n] = e; a->text[a->n] = text; a->letter[a->n++] = letter;
    return letter;
}

// e with its atoms replaced by their letters
static Expr* lettered(const Expr* e, Atoms* a) {
    if (is_atom(e)) {
        char name[2] = { atom_letter(a, e), 0 };
        return name[0] ? create_var(name) : create_const(0);
    }
    if (e->type == EXPR_BINOP) return create_binop_expr(e->binop.op, lettered(e->binop.left, a), lettered(e->binop.right, a));
    if (e->type == EXPR_NEG) return create_neg(lettered(e->operand, a));
    return expr_copy(e);
}

// atom i to the k
static Expr* atom_power(const Atoms* a, int i, int k) {
    Expr* base = expr_copy(a->atom[i]);
    return k == 1 ? base : create_pow(base, create_const(k));
}

// r = N/D with N in the atoms from atom i on, nested: Σ_k atom_i^k·(the same for N's coefficient of it), the last
// level N_m/D reduced (D free of these atoms); NULL for 0
static Expr* in_atoms(const PFrac* r, const Atoms* a, int i) {
    if (mv_is_zero(&r->num)) return NULL;
    if (i == a->n) {
        PFrac part;
        return pq_make(mv_copy(&r->num), mv_copy(&r->den), &part) ? param_expr(part) : NULL;
    }
    Expr* sum = NULL;
    for (int k = 0; k <= mv_degree(&r->num, a->letter[i]); k++) {
        PFrac part = { mv_coeff(&r->num, a->letter[i], k), mv_copy(&r->den) };
        Expr* inner = in_atoms(&part, a, i + 1);
        pq_free(&part);
        if (inner) sum = expr_append_sum(sum, k == 0 ? inner : create_mul(atom_power(a, i, k), inner));
    }
    return sum;
}

// p (no denominator) in the atoms
static Expr* poly_in_atoms(const MPoly* p, const Atoms* a) {
    PFrac r = { mv_copy(p), mv_const_si(1) };
    Expr* out = in_atoms(&r, a, 0);
    pq_free(&r);
    return out;
}

// whether p mentions an atom letter
static bool has_atom(const MPoly* p, const Atoms* a) {
    for (int i = 0; i < a->n; i++) if (mv_degree(p, a->letter[i]) > 0) return true;
    return false;
}

// the atoms ordered by their degree in r, lowest (a root to the first power) outermost
static void order_atoms(Atoms* a, const PFrac* r) {
    for (int i = 0; i < a->n; i++)
        for (int j = i + 1; j < a->n; j++) {
            int di = mv_degree(&r->num, a->letter[i]) + mv_degree(&r->den, a->letter[i]);
            int dj = mv_degree(&r->num, a->letter[j]) + mv_degree(&r->den, a->letter[j]);
            if (dj >= di) continue;
            const Expr* e = a->atom[i]; a->atom[i] = a->atom[j]; a->atom[j] = e;
            char* t = a->text[i]; a->text[i] = a->text[j]; a->text[j] = t;
            char l = a->letter[i]; a->letter[i] = a->letter[j]; a->letter[j] = l;
        }
}

// the shorter of best and candidate (both taken; candidate may be NULL)
static Expr* shorter(Expr* best, Expr* candidate) {
    if (!candidate) return best;
    if (elliptic_answer_cost(candidate) < elliptic_answer_cost(best)) { free_expr(best); return candidate; }
    free_expr(candidate);
    return best;
}

// the non-elliptic terms of t as one sum (signs applied), NULL when fewer than two
static Expr* algebraic_terms(const SumTerms* t) {
    Expr* sum = NULL;
    int count = 0;
    for (int i = 0; i < t->n; i++) {
        if (expr_has_elliptic(t->term[i])) continue;
        Expr* e = expr_copy(t->term[i]);
        sum = expr_append_sum(sum, t->sign[i] < 0 ? create_neg(e) : e);
        count++;
    }
    if (count < 2 && sum) { free_expr(sum); return NULL; }
    return sum;
}

// A (the algebraic terms) written once over the atoms (0 when it cancels), or NULL
static Expr* collected_form(const Expr* A) {
    Atoms a = { .n = 0, .ok = true };
    memset(a.used, 0, sizeof a.used);
    param_letters_in(A, a.used);
    Expr* marked = lettered(A, &a);
    PFrac r;
    const char* why = NULL;
    bool ok = a.ok && param_to_pfrac(marked, &r, &why);
    free_expr(marked);
    Expr* out = NULL;
    if (ok && mv_is_zero(&r.num)) out = create_const(0);                 // it cancels
    else if (ok && r.num.n + r.den.n <= MAX_COLLECTED_TERMS) {
        order_atoms(&a, &r);
        Expr* num = poly_in_atoms(&r.num, &a), *den = poly_in_atoms(&r.den, &a);
        out = num && den ? create_div(num, den) : NULL;
        if (!out) { if (num) free_expr(num); if (den) free_expr(den); }
        if (!has_atom(&r.den, &a)) out = out ? shorter(out, in_atoms(&r, &a, 0)) : in_atoms(&r, &a, 0);
    }
    if (ok) pq_free(&r);
    for (int i = 0; i < a.n; i++) free(a.text[i]);
    return out;
}

Expr* algebraic_exact_sum(const Expr* A) { return collected_form(A); }

Expr* algebraic_collected(const Expr* e) {
    SumTerms t = { .n = 0, .ok = true };
    sum_terms_of(e, 1, &t);
    Expr* A = t.ok ? algebraic_terms(&t) : NULL;
    Expr* form = A ? collected_form(A) : NULL;
    if (A) free_expr(A);
    if (!form) return NULL;
    for (int i = 0; i < t.n; i++) {
        if (!expr_has_elliptic(t.term[i])) continue;
        Expr* term = expr_copy(t.term[i]);
        form = expr_append_sum(form, t.sign[i] < 0 ? create_neg(term) : term);
    }
    if (elliptic_answer_cost(form) < elliptic_answer_cost(e)) return form;     // shorter (the cost follows SymPy's count)
    free_expr(form);
    return NULL;
}
