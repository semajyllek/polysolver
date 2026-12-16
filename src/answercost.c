// The size of an answer as the benchmark measures it: the printed answer read back and its nodes counted the way
// SymPy counts the tree it parses (sums and products flattened, a/b as a·b^(−1), −a as −1·a, sqrt(u) as u^(1/2),
// sqrt(u)^k as u^(k/2), rational constants one node). The tree is the printed one, so the cost follows the printer:
// a form that prints shorter costs less.
#include "answersimp.h"
#include "parser.h"
#include "strbuf.h"
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <stdint.h>

enum { UNREADABLE = 1 << 26, TIE_SCALE = 64 };         // an answer the parser cannot read: never preferred (10× fits an int); the cost is
                                                        // TIE_SCALE·(SymPy's nodes) + tie-break nodes (< TIE_SCALE)
static _Thread_local int tie_nodes;                     // the tie-break nodes met by the counted products, summed beside the count

// whether e is a rational number: constants under + − · / and integer powers
static bool is_number(const Expr* e) {
    switch (e->type) {
        case EXPR_CONST: return true;
        case EXPR_NEG: return is_number(e->operand);
        case EXPR_BINOP:
            if (e->binop.op == OP_POW) return is_number(e->binop.left) && e->binop.right->type == EXPR_CONST
                                              && mpz_cmp_ui(mpq_denref(e->binop.right->constant.val), 1) == 0;
            return is_number(e->binop.left) && is_number(e->binop.right);
        default: return false;
    }
}

// the value of a number (is_number); false for a division by zero
static bool number_value(const Expr* e, Rational* out) {
    if (e->type == EXPR_CONST) { rat_set(out, &e->constant); return true; }
    if (e->type == EXPR_NEG) { bool ok = number_value(e->operand, out); rat_neg(out, out); return ok; }
    Rational l, r;
    rat_init(&l); rat_init(&r);
    bool ok = number_value(e->binop.left, &l) && (e->binop.op == OP_POW || number_value(e->binop.right, &r));
    switch (e->binop.op) {
        case OP_ADD: rat_add(out, &l, &r); break;
        case OP_SUB: rat_sub(out, &l, &r); break;
        case OP_MUL: rat_mul(out, &l, &r); break;
        case OP_DIV: ok = ok && !rat_is_zero(&r); if (ok) rat_div(out, &l, &r); break;
        case OP_POW: {
            long k = mpz_get_si(mpq_numref(e->binop.right->constant.val));
            ok = ok && (k >= 0 || !rat_is_zero(&l)) && labs(k) <= 64;
            rat_set_si(out, 1, 1);
            for (long i = 0; ok && i < labs(k); i++) rat_mul(out, out, &l);
            if (ok && k < 0) { Rational one = rat_from_si(1, 1); rat_div(out, &one, out); rat_clear(&one); }
            break;
        }
    }
    rat_clear(&l); rat_clear(&r);
    return ok;
}

static int count(const Expr* e);

enum { MAX_BASES = 32 };

// the factors of a product (· and /), as SymPy's Mul holds them: numbers merged into one coefficient, and equal bases
// merged with their exponents added (x·x^(−1) = 1, sqrt(u)·u = u^(3/2), sqrt(u)^2 = u), each base u^k counted as
// u (k = 1) or Pow(u, k)
typedef struct {
    const Expr* base[MAX_BASES];
    char* text[MAX_BASES];
    Rational power[MAX_BASES];
    bool stripped[MAX_BASES];   // a product under a root, its number pulled out (counted without it)
    Rational pulled[MAX_BASES]; // exponents of irrational numbers pulled out of roots: one Pow each (sqrt(2)·sqrt(3) = sqrt(6))
    int n_pulled;
    int n;
    int extra;                  // nodes of factors past the table, counted as they are
    int extra_factors;
    int numbers;                // numbers among the factors
    bool divided_number;        // a number inside a divisor product (u/(2·b)): with another number (2·u/(2·b)) one more
                                // node, a tie-break SymPy lacks (not (u·2)/5, our print of u·2/5)
    bool merged;                // a base written in two factors (u^(−1)·u^(3/4)): one more node, the same tie-break
    Rational coefficient;       // the numbers multiplied: a node unless 1
} Product;

static Product product_with(long c) {
    Product p = { .n = 0 };
    p.coefficient = rat_from_si(c, 1);
    return p;
}

// e as base^k: sqrt(u) = u^(1/2), sqrt(u)^m = u^(m/2), u^q for a number q, else e^1
// the exponent of u^q when q is a number (written 2, 1/3 or −1), into *k
static bool numeric_power(const Expr* e, Rational* k) {
    return e->type == EXPR_BINOP && e->binop.op == OP_POW && is_number(e->binop.right) && number_value(e->binop.right, k);
}

static const Expr* as_power(const Expr* e, Rational* k) {
    if (e->type == EXPR_SQRT) { rat_set_si(k, 1, 2); return e->fn_arg; }
    if (!numeric_power(e, k)) { rat_set_si(k, 1, 1); return e; }
    const Expr* b = e->binop.left;
    Rational inner;
    rat_init(&inner);
    bool whole = mpz_cmp_ui(mpq_denref(k->val), 1) == 0;
    if (b->type == EXPR_SQRT || (whole && numeric_power(b, &inner))) {   // sqrt(u)^n, (u^q)^n = u^(q·n), n whole
        b = as_power(b, &inner);
        rat_mul(k, k, &inner);
    }
    rat_clear(&inner);
    return b;
}

static bool is_sum(const Expr* e) { return e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB); }
static void add_factor(Product* p, const Expr* e, long k);
static int product_nodes(Product* p);

// a number times a sum as written (c·S, S·c, S/c, −S), which SymPy distributes when it parses: c·S = Σ c·t; the number
// into *c, the sum into *sum
static bool distributes(const Expr* e, Rational* c, const Expr** sum) {
    if (e->type == EXPR_NEG && is_sum(e->operand)) { rat_set_si(c, -1, 1); *sum = e->operand; return true; }
    if (e->type != EXPR_BINOP || (e->binop.op != OP_MUL && e->binop.op != OP_DIV)) return false;
    const Expr *l = e->binop.left, *r = e->binop.right;
    if (e->binop.op == OP_MUL && is_number(l) && is_sum(r) && number_value(l, c) && !rat_is_zero(c)) { *sum = r; return true; }
    if (!is_sum(l) || !is_number(r) || !number_value(r, c) || rat_is_zero(c)) return false;
    if (e->binop.op == OP_DIV) { Rational one = rat_from_si(1, 1); rat_div(c, &one, c); rat_clear(&one); }
    *sum = l;
    return true;
}

// the terms of c·S counted, each its own product with c (and −1 for a subtracted one) in front
static int distributed_terms(const Rational* c, const Expr* e, bool minus, int* terms) {
    if (is_sum(e))
        return distributed_terms(c, e->binop.left, minus, terms) + distributed_terms(c, e->binop.right, e->binop.op == OP_SUB ? !minus : minus, terms);
    (*terms)++;
    Product p = product_with(1);
    rat_set(&p.coefficient, c);
    if (minus) rat_neg(&p.coefficient, &p.coefficient);
    add_factor(&p, e, 1);
    return product_nodes(&p);
}

// the nodes of c·S distributed (the Add once there are two terms)
static int distributed_nodes(const Expr* e) {
    Rational c;
    rat_init(&c);
    const Expr* sum = NULL;
    distributes(e, &c, &sum);
    int terms = 0, n = distributed_terms(&c, sum, false, &terms);
    rat_clear(&c);
    return n + (terms > 1 ? 1 : 0);
}

// whether e is c·S as written
static bool is_distributed(const Expr* e) {
    Rational c;
    rat_init(&c);
    const Expr* sum;
    bool yes = distributes(e, &c, &sum);
    rat_clear(&c);
    return yes;
}

// whether a product as written has a number among its factors
static bool has_number_factor(const Expr* e) {
    if (is_number(e)) return true;
    if (e->type != EXPR_BINOP || (e->binop.op != OP_MUL && e->binop.op != OP_DIV)) return false;
    return has_number_factor(e->binop.left) || has_number_factor(e->binop.right);
}

static bool is_distributed(const Expr* e);

// whether e is a product as written (· / or −)
static bool is_product(const Expr* e) {
    return e->type == EXPR_NEG || (e->type == EXPR_BINOP && (e->binop.op == OP_MUL || e->binop.op == OP_DIV));
}

// whether z is a perfect n-th power
static bool perfect_power(const mpz_t z, unsigned long n) {
    mpz_t r;
    mpz_init(r);
    bool exact = mpz_sgn(z) >= 0 && mpz_root(r, z, n) != 0;
    mpz_clear(r);
    return exact;
}

// the nodes SymPy adds for a product's number c (other than ±1) under a power q it takes out of: 0 when c^q is rational
// (one coefficient node), else Pow(|c|, q) and, for a fraction, a rational coefficient; −1 when nothing is taken out
static int pulled_number_nodes(const Expr* b, const Rational* q) {
    Product p = product_with(1);
    add_factor(&p, b, 1);
    Rational c;
    rat_init(&c);
    rat_abs(&c, &p.coefficient);
    int ties = tie_nodes;
    product_nodes(&p);                                  // frees the table (its tie-breaks not counted)
    tie_nodes = ties;
    int nodes = -1;
    if (!rat_is_one(&c)) {
        unsigned long n = mpz_get_ui(mpq_denref(q->val));
        bool rational = perfect_power(mpq_numref(c.val), n) && perfect_power(mpq_denref(c.val), n);
        nodes = rational ? 1 : 3 + (mpz_cmp_ui(mpq_denref(c.val), 1) != 0 ? 1 : 0);   // a rational: one coefficient node
    }
    rat_clear(&c);
    return nodes;
}

// the nodes of a product without its number (its sign kept)
static int stripped_nodes(const Expr* b) {
    Product p = product_with(1);
    add_factor(&p, b, 1);
    int sign = rat_is_negative(&p.coefficient) ? -1 : 1;
    rat_set_si(&p.coefficient, sign, 1);
    p.numbers = 0;
    return product_nodes(&p);
}

// e^k (k whole) joins the product's bases: a product to a whole power spread over its factors, as SymPy's Pow does
// ((u·v)^2 = u^2·v^2, sqrt(c/t)^2 = c·t^(−1)), else merged with an equal base, exponents added
// b^q (q taken) into the table: merged with an equal base, exponents added
static void insert_base(Product* p, const Expr* b, Rational q, bool stripped) {
    char* text = expr_to_string(b);
    for (int i = 0; i < p->n; i++)
        if (strcmp(p->text[i], text) == 0) { rat_add(&p->power[i], &p->power[i], &q); p->merged = true; free(text); rat_clear(&q); return; }
    if (p->n == MAX_BASES) {                            // past the table: as it stands
        p->extra += count(b) + (rat_is_one(&q) ? 0 : 2);
        p->extra_factors++;
        free(text); rat_clear(&q);
        return;
    }
    p->stripped[p->n] = stripped;
    p->base[p->n] = b; p->text[p->n] = text;
    p->power[p->n++] = q;
}

// whether a number was already pulled out of a root with exponent q (they join: sqrt(2)·sqrt(3) = sqrt(6)); else noted
static bool pulled_before(Product* p, const Rational* q) {
    for (int i = 0; i < p->n_pulled; i++) if (rat_eq(&p->pulled[i], q)) return true;
    if (p->n_pulled < MAX_BASES) { rat_init(&p->pulled[p->n_pulled]); rat_set(&p->pulled[p->n_pulled++], q); }
    return false;
}

// the one base of a product besides its numbers (its power into *r); NULL for none or several
static const Expr* single_base(const Expr* b, Rational* r) {
    Product t = product_with(1);
    add_factor(&t, b, 1);
    const Expr* u = t.n == 1 && t.extra_factors == 0 && rat_is_one(&t.power[0]) ? t.base[0] : NULL;   // (u^(−1))^(1/2) stays
    if (u) rat_set(r, &t.power[0]);
    int ties = tie_nodes;
    product_nodes(&t);                                  // frees the table (its tie-breaks not counted)
    tie_nodes = ties;
    return u;
}

static void add_base(Product* p, const Expr* e, long k) {
    Rational q, kk = rat_from_si(k, 1);
    rat_init(&q);
    const Expr* b = as_power(e, &q);
    rat_mul(&q, &q, &kk);
    rat_clear(&kk);
    if (b != e && is_product(b) && !is_distributed(b) && mpz_cmp_ui(mpq_denref(q.val), 1) == 0 && mpz_fits_slong_p(mpq_numref(q.val))) {
        long whole = mpz_get_si(mpq_numref(q.val));
        rat_clear(&q);
        add_factor(p, b, whole);
        return;
    }
    int pulled = is_product(b) && mpz_cmp_ui(mpq_denref(q.val), 1) != 0 ? pulled_number_nodes(b, &q) : -1;
    if (pulled > 0 && !pulled_before(p, &q)) { p->extra += pulled; p->extra_factors++; }   // sqrt(11·u) = sqrt(11)·sqrt(u)
    Rational r;
    rat_init(&r);
    const Expr* u = pulled >= 0 ? single_base(b, &r) : NULL;
    if (u) { rat_mul(&q, &q, &r); insert_base(p, u, q, false); }    // the rest one factor: u^(r·q), merged with u's
    else insert_base(p, b, q, pulled >= 0);
    rat_clear(&r);
}

// the coefficient times v^k
static void scale_coefficient(Product* p, const Rational* v, long k) {
    for (long i = 0; i < labs(k); i++) {
        if (k > 0) rat_mul(&p->coefficient, &p->coefficient, v);
        else rat_div(&p->coefficient, &p->coefficient, v);
    }
}

// e^k (k whole: ±1 as written, or a power spread over a product) joins the product
static void add_factor(Product* p, const Expr* e, long k) {
    Rational v;
    rat_init(&v);
    bool number = is_number(e) && number_value(e, &v) && !rat_is_zero(&v);
    if (number) { p->numbers += !rat_is_one(&v); scale_coefficient(p, &v, k); }   // 1/(2·u): the 1 is no number to join
    rat_clear(&v);
    if (is_number(e)) { if (!number) p->extra++; return; }
    if (is_distributed(e)) { add_base(p, e, k); return; }   // one factor: the distributed sum
    if (e->type == EXPR_BINOP && e->binop.op == OP_MUL) { add_factor(p, e->binop.left, k); add_factor(p, e->binop.right, k); return; }
    if (e->type == EXPR_BINOP && e->binop.op == OP_DIV) {
        const Expr* d = e->binop.right;
        if (d->type == EXPR_BINOP && d->binop.op == OP_MUL && has_number_factor(d)) p->divided_number = true;
        add_factor(p, e->binop.left, k); add_factor(p, d, -k);
        return;
    }
    if (e->type == EXPR_NEG) { if (k % 2) rat_neg(&p->coefficient, &p->coefficient); add_factor(p, e->operand, k); return; }
    add_base(p, e, k);
}

// the nodes of k·u as SymPy holds it: distributed over a sum, else one product
static int scaled_nodes(const Rational* k, const Expr* u) {
    int terms = 0;
    if (is_sum(u)) { int n = distributed_terms(k, u, false, &terms); return n + (terms > 1 ? 1 : 0); }
    Product p = product_with(1);
    rat_set(&p.coefficient, k);
    add_factor(&p, u, 1);
    return product_nodes(&p);
}

// a product's nodes: the Mul node (when more than one part), its parts and the coefficient; the table freed
static int product_nodes(Product* p) {
    int nodes = p->extra, factors = p->extra_factors;
    for (int i = 0; i < p->n; i++) {
        if (!rat_is_zero(&p->power[i])) {
            const Expr* b = p->base[i];
            int nb = p->stripped[i] ? stripped_nodes(b) : count(b);
            if (rat_is_one(&p->power[i])) nodes += nb;
            else if (b->type == EXPR_EXP && mpz_cmp_ui(mpq_denref(p->power[i].val), 1) == 0)   // exp(u)^k = exp(k·u), k whole
                nodes += 1 + scaled_nodes(&p->power[i], b->fn_arg);
            else nodes += nb + 2;                       // Pow(u, k): the Pow and k
            factors++;
        }
        free(p->text[i]);
        rat_clear(&p->power[i]);
    }
    bool coefficient = !rat_is_one(&p->coefficient) || factors == 0;   // 1 alone is still a node
    rat_clear(&p->coefficient);
    int parts = factors + (coefficient ? 1 : 0);
    for (int i = 0; i < p->n_pulled; i++) rat_clear(&p->pulled[i]);
    tie_nodes += (p->divided_number && p->numbers > 1 ? 1 : 0) + (p->merged ? 1 : 0);
    return nodes + (coefficient ? 1 : 0) + (parts > 1 ? 1 : 0);
}

// the terms of a sum (+ and −) counted: a subtracted term is −1 times it
static int sum_terms(const Expr* e, bool minus, int* terms) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB))
        return sum_terms(e->binop.left, minus, terms) + sum_terms(e->binop.right, e->binop.op == OP_SUB ? !minus : minus, terms);
    Rational c;
    rat_init(&c);
    const Expr* inner = NULL;
    if (distributes(e, &c, &inner)) {                   // c·S distributed joins the outer sum: one Add, not two
        int n = distributed_terms(&c, inner, minus, terms);
        rat_clear(&c);
        return n;
    }
    rat_clear(&c);
    (*terms)++;
    if (!minus || is_number(e)) return count(e);
    Product p = product_with(-1);                       // −1 joins the term's own product
    add_factor(&p, e, 1);
    return product_nodes(&p);
}

static int count(const Expr* e) {
    if (is_number(e)) return 1;
    if (is_distributed(e)) return distributed_nodes(e);
    switch (e->type) {
        case EXPR_BINOP:
            switch (e->binop.op) {
                case OP_ADD: case OP_SUB: { int terms = 0, n = sum_terms(e, false, &terms); return n + 1; }
                case OP_MUL: case OP_DIV: case OP_POW: break;
            }
            if (e->binop.op == OP_POW && !is_number(e->binop.right)) return 1 + count(e->binop.left) + count(e->binop.right);
            { Product p = product_with(1); add_factor(&p, e, 1); return product_nodes(&p); }   // u^k as a product too
        case EXPR_NEG: { Product p = product_with(-1); add_factor(&p, e->operand, 1); return product_nodes(&p); }
        case EXPR_SQRT: { Product p = product_with(1); add_factor(&p, e, 1); return product_nodes(&p); }
        case EXPR_LN: return 1 + count(e->ln_arg);
        case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH:
        case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return 1 + count(e->fn_arg);
        default: return 1;
    }
}

// text with "abs(" dropped (one node each outside ln(abs(u)), counted in *abs; ln(u) means ln|u| to the parser) and, when counting,
// "tan(" read as a one-argument function and "pi" as a letter
static char* countable_text(const char* text, int* abs, bool counting) {
    StrBuf sb = sb_new();
    *abs = 0;
    for (const char* p = text; *p; ) {
        if (strncmp(p, "abs(", 4) == 0) {                // ln(abs(u)) is log(u) to the benchmark: no Abs node there
            if (p - text < 3 || strncmp(p - 3, "ln(", 3) != 0) (*abs)++;
            sb_append(&sb, "("); p += 4; continue;
        }
        bool tan = counting && strncmp(p, "tan(", 4) == 0 && (p == text || p[-1] != 'a');
        if (tan) { sb_append(&sb, "sin("); p += 4; continue; }   // sin(u): one node and its argument, like tan(u) (not exp: exp(u)^k folds)
        bool pi = counting && strncmp(p, "pi", 2) == 0 && (p == text || !isalpha((unsigned char)p[-1])) && !isalpha((unsigned char)p[2]);
        if (pi) { sb_append(&sb, "p"); p += 2; continue; }      // π: one node, like a letter
        char one[2] = { *p, 0 };
        sb_append(&sb, one);
        p++;
    }
    return sb_finish(&sb);
}

Expr* answer_read_back(const Expr* e) {
    char* text = expr_to_string(e);
    int abs;
    char* readable = countable_text(text, &abs, false);
    free(text);
    const char* p = readable;
    Expr* tree = parse_expression(&p);
    bool whole = tree && *p == '\0';
    free(readable);
    if (!whole && tree) { free_expr(tree); tree = NULL; }
    return tree;
}

// --- a cache of costs by printed text: the rules cost the same answers and subtrees many times ---

enum { CACHE_SLOTS = 4096 };                             // direct-mapped; a collision replaces the slot
typedef struct { char* text; int cost; } CostSlot;
static _Thread_local CostSlot cost_cache[CACHE_SLOTS];

static uint64_t text_hash(const char* s) {              // FNV-1a, 64 bits everywhere (long is 32 in wasm)
    uint64_t h = 1469598103934665603ULL;
    for (; *s; s++) h = (h ^ (unsigned char)*s) * 1099511628211ULL;
    return h;
}

static int counted_text(const char* text);

void answer_cost_forget(void) {
    for (int i = 0; i < CACHE_SLOTS; i++) { free(cost_cache[i].text); cost_cache[i].text = NULL; }
}

int answer_cost_text(const char* text) {
    CostSlot* slot = &cost_cache[text_hash(text) % CACHE_SLOTS];
    if (slot->text && strcmp(slot->text, text) == 0) return slot->cost;
    int cost = counted_text(text);
    free(slot->text);
    slot->text = strdup(text);
    slot->cost = cost;
    return cost;
}

// the cost of a printed answer: read back and counted (SymPy's nodes, then the tie-breaks)
static int counted_text(const char* text) {
    int abs;
    char* readable = countable_text(text, &abs, true);
    const char* p = readable;
    Expr* tree = parse_expression(&p);                  // quietly: no message for an answer it cannot read
    bool whole = tree && *p == '\0';
    free(readable);
    if (!whole) { if (tree) free_expr(tree); return UNREADABLE; }
    tie_nodes = 0;
    int n = count(tree) + abs;                          // SymPy's count
    int ties = tie_nodes;                               // the tie-break nodes, which only order answers of equal count
    free_expr(tree);
    return TIE_SCALE * n + (ties < TIE_SCALE ? ties : TIE_SCALE - 1);
}

int answer_leaves(int cost) { return cost / TIE_SCALE; }

int answer_cost(const Expr* e) {
    char* text = expr_to_string(e);
    int n = answer_cost_text(text);
    free(text);
    return n;
}

// root copied with the node hole (by address) replaced by a copy of with (+ rest)
static Expr* with_hole_filled(const Expr* e, const CostFrame* f, const Expr* with) {
    if (e == f->hole) return f->rest ? create_add(expr_copy(with), expr_copy(f->rest)) : expr_copy(with);
    switch (e->type) {
        case EXPR_BINOP: return create_binop_expr(e->binop.op, with_hole_filled(e->binop.left, f, with),
                                                  with_hole_filled(e->binop.right, f, with));
        case EXPR_NEG: return create_neg(with_hole_filled(e->operand, f, with));
        case EXPR_LN: return create_ln(with_hole_filled(e->ln_arg, f, with));
        case EXPR_SQRT: case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS:
        case EXPR_ASINH: case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES:
            return create_function(e->type, with_hole_filled(e->fn_arg, f, with));
        default: return expr_copy(e);
    }
}

enum { CONTEXT_MARGIN = 2, CONTEXT_MAX_LEAVES = 250 };   // merges in place change a count by a node or two; past the size, alone

int answer_cost_difference(const CostFrame* f, const Expr* a, const Expr* b) {
    int alone = answer_cost(a) - answer_cost(b);
    bool close = abs(answer_leaves(alone)) <= CONTEXT_MARGIN;
    if (!f || !close) return alone;
    if (f->root && f->root_leaves && *f->root_leaves < 0) *f->root_leaves = answer_leaves(answer_cost(f->root));
    if (f->root && f->root_leaves && *f->root_leaves > CONTEXT_MAX_LEAVES) return alone;
    return answer_cost_framed(f, a) - answer_cost_framed(f, b);
}

int answer_cost_framed(const CostFrame* f, const Expr* candidate) {
    if (!f || !f->root) {
        if (!f || !f->rest) return answer_cost(candidate);
        Expr* sum = create_add(expr_copy(candidate), expr_copy(f->rest));
        int n = answer_cost(sum);
        free_expr(sum);
        return n;
    }
    Expr* whole = with_hole_filled(f->root, f, candidate);
    int n = answer_cost(whole);
    free_expr(whole);
    return n;
}
