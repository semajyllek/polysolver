// Text in and out for Gröbner bases: a comma-separated list of polynomials (optionally in [ ]) read by the usual
// parser into fractions over Q, their letters the ring's variables (x first, then a .. z), denominators cleared;
// polynomials printed with their terms in the ring's order.
#include "groebner.h"
#include "parser.h"
#include "paramexpr.h"
#include "pfrac.h"
#include "strbuf.h"
#include <stdlib.h>
#include <string.h>

enum { MAX_INPUTS = 64 };

// the pieces of "f1, f2, ..." at depth 0 of parentheses, brackets stripped
static int split_list(const char* text, char** out) {
    const char* s = text;
    while (*s == ' ') s++;
    size_t len = strlen(s);
    while (len && s[len - 1] == ' ') len--;
    if (len >= 2 && s[0] == '[' && s[len - 1] == ']') { s++; len -= 2; }
    int n = 0, depth = 0;
    size_t start = 0;
    for (size_t i = 0; i <= len && n < MAX_INPUTS; i++) {
        if (i < len && (s[i] == '(' || s[i] == '[')) depth++;
        if (i < len && (s[i] == ')' || s[i] == ']')) depth--;
        if (i == len || (s[i] == ',' && depth == 0)) {
            out[n] = malloc(i - start + 1);
            memcpy(out[n], s + start, i - start);
            out[n++][i - start] = '\0';
            start = i + 1;
        }
    }
    return n;
}

// the letters of p marked in seen ('a' + k)
static void mark_letters(const MPoly* p, bool* seen) {
    for (int i = 0; i < p->n; i++) for (int v = 0; v < MP_VARS; v++) if (p->t[i].e[v]) seen[v] = true;
}

// the ring of the marked letters: x first, then alphabetical
static bool ring_of(const bool* seen, MonoOrder order, GRing* r) {
    r->nvars = 0;
    r->order = order;
    if (seen['x' - 'a']) r->letters[r->nvars++] = 'x';
    for (int v = 0; v < MP_VARS; v++) {
        if (!seen[v] || v == 'x' - 'a') continue;
        if (r->nvars == GB_MAX_VARS) return false;
        r->letters[r->nvars++] = (char)('a' + v);
    }
    return true;
}

// p as a GPoly in the ring
static GPoly to_gpoly(const GRing* r, const MPoly* p) {
    GPoly f = gp_zero();
    for (int i = 0; i < p->n; i++) {
        int e[GB_MAX_VARS] = { 0 };
        for (int k = 0; k < r->nvars; k++) e[k] = p->t[i].e[r->letters[k] - 'a'];
        gp_append(&f, p->t[i].c.val, e, r->nvars);
    }
    gp_sort(r, &f);
    return f;
}

bool gb_parse(const char* text, MonoOrder order, GRing* r, GPoly** polys, int* n, const char** why) {
    char* piece[MAX_INPUTS];
    int count = split_list(text, piece);
    MPoly* nums = malloc((size_t)(count ? count : 1) * sizeof(MPoly));
    bool seen[MP_VARS] = { false }, ok = count > 0;
    int parsed = 0;
    *why = count ? NULL : "no polynomials";
    for (int k = 0; k < count && ok; k++) {
        Expr* e = parse_input(piece[k]);
        PFrac f;
        const char* w = NULL;
        ok = e && param_to_pfrac(e, &f, &w);
        if (e) free_expr(e);
        if (!ok) { *why = w ? w : "a polynomial that does not parse"; break; }
        ok = mv_is_const(&f.den);                       // a number below: cleared with the other denominators
        if (!ok) { *why = "a variable in a denominator"; pq_free(&f); break; }
        nums[parsed] = mv_copy(&f.num);
        mark_letters(&nums[parsed++], seen);
        pq_free(&f);
    }
    for (int k = 0; k < count; k++) free(piece[k]);
    if (ok && !ring_of(seen, order, r)) { ok = false; *why = "more than 24 variables"; }
    if (ok) {
        *polys = malloc((size_t)parsed * sizeof(GPoly));
        for (int k = 0; k < parsed; k++) (*polys)[k] = to_gpoly(r, &nums[k]);
        *n = parsed;
    }
    for (int k = 0; k < parsed; k++) mv_free(&nums[k]);
    free(nums);
    return ok;
}

// "x^2*y" for a monomial; "" for 1
static void append_monomial(StrBuf* sb, const GRing* r, const int* e) {
    bool first = true;
    for (int k = 0; k < r->nvars; k++) {
        if (!e[k]) continue;
        if (!first) sb_append(sb, "*");
        if (e[k] == 1) sb_appendf(sb, "%c", r->letters[k]);
        else sb_appendf(sb, "%c^%d", r->letters[k], e[k]);
        first = false;
    }
}

// f printed primitive over Z with a positive leading coefficient, its terms in the ring's order
char* gb_poly_to_string(const GRing* r, const GPoly* p) {
    if (p->n == 0) { char* z = malloc(2); strcpy(z, "0"); return z; }
    GPoly f = gp_copy(p);
    gp_primitive_integers(&f);
    StrBuf sb = sb_new();
    for (int i = 0; i < f.n; i++) {
        const GTerm* t = &f.t[i];
        bool negative = mpq_sgn(t->c) < 0, constant = t->deg == 0;
        if (i == 0) { if (negative) sb_append(&sb, "-"); }
        else sb_append(&sb, negative ? " - " : " + ");
        bool unit = mpz_cmpabs_ui(mpq_numref(t->c), 1) == 0;
        if (!unit || constant) {
            char* c = mpz_get_str(NULL, 10, mpq_numref(t->c));
            sb_append(&sb, negative ? c + 1 : c);
            free(c);
            if (!constant) sb_append(&sb, "*");
        }
        append_monomial(&sb, r, t->e);
    }
    gp_free(&f);
    return sb_finish(&sb);
}

char* gb_basis_to_string(const GRing* r, const GBasis* g) {
    StrBuf sb = sb_new();
    sb_append(&sb, "[");
    for (int k = 0; k < g->n; k++) {
        if (k) sb_append(&sb, ", ");
        sb_append_owned(&sb, gb_poly_to_string(r, &g->polys[k]));
    }
    sb_append(&sb, "]");
    return sb_finish(&sb);
}
