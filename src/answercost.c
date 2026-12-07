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

enum { UNREADABLE = 1000000 };                          // an answer the parser cannot read: never preferred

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

static int count(const Expr* e);

// the factors of a product (· and /), counted: numbers merged into one coefficient, a divisor d as d^(−1)
typedef struct {
    int nodes;                  // the factors' nodes
    int factors;                // how many non-numeric factors
    bool coefficient;           // a number other than 1 among them
} Product;

static void add_factor(Product* p, const Expr* e, bool divisor) {
    if (is_number(e)) { p->coefficient = true; return; }
    if (e->type == EXPR_BINOP && e->binop.op == OP_MUL) { add_factor(p, e->binop.left, divisor); add_factor(p, e->binop.right, divisor); return; }
    if (e->type == EXPR_BINOP && e->binop.op == OP_DIV) { add_factor(p, e->binop.left, divisor); add_factor(p, e->binop.right, !divisor); return; }
    if (e->type == EXPR_NEG) { p->coefficient = true; add_factor(p, e->operand, divisor); return; }
    bool power = e->type == EXPR_BINOP && e->binop.op == OP_POW && is_number(e->binop.right);
    p->nodes += count(e) + (divisor && !power && e->type != EXPR_SQRT ? 2 : 0);   // d^(−1); u^k and sqrt(u) only negate
    p->factors++;
}

// a product's nodes: the Mul node (when more than one part), its parts and the coefficient
static int product_nodes(const Product* p) {
    int parts = p->factors + (p->coefficient ? 1 : 0);
    return p->nodes + (p->coefficient ? 1 : 0) + (parts > 1 ? 1 : 0);
}

// the terms of a sum (+ and −) counted: a subtracted term is −1 times it
static int sum_terms(const Expr* e, bool minus, int* terms) {
    if (e->type == EXPR_BINOP && (e->binop.op == OP_ADD || e->binop.op == OP_SUB))
        return sum_terms(e->binop.left, minus, terms) + sum_terms(e->binop.right, e->binop.op == OP_SUB ? !minus : minus, terms);
    (*terms)++;
    if (!minus || is_number(e)) return count(e);
    Product p = { 0, 0, true };                         // −1 joins the term's own product
    add_factor(&p, e, false);
    return product_nodes(&p);
}

static int count(const Expr* e) {
    if (is_number(e)) return 1;
    switch (e->type) {
        case EXPR_BINOP:
            switch (e->binop.op) {
                case OP_ADD: case OP_SUB: { int terms = 0, n = sum_terms(e, false, &terms); return n + 1; }
                case OP_MUL: case OP_DIV: case OP_POW: break;
            }
            if (e->binop.op == OP_POW) {
                if (e->binop.left->type == EXPR_SQRT && is_number(e->binop.right)) return 2 + count(e->binop.left->fn_arg);   // u^(k/2)
                return 1 + count(e->binop.left) + count(e->binop.right);
            }
            { Product p = { 0, 0, false }; add_factor(&p, e, false); return product_nodes(&p); }
        case EXPR_NEG: { Product p = { 0, 0, true }; add_factor(&p, e->operand, false); return product_nodes(&p); }
        case EXPR_SQRT: return 2 + count(e->fn_arg);
        case EXPR_LN: return 1 + count(e->ln_arg);
        case EXPR_EXP: case EXPR_SIN: case EXPR_COS: case EXPR_ATAN: case EXPR_ASIN: case EXPR_ACOS: case EXPR_ASINH:
        case EXPR_ACOSH: case EXPR_ATANH: EXPR_SPECIAL_CASES: return 1 + count(e->fn_arg);
        default: return 1;
    }
}

// text with "abs(" dropped (one node each, counted in *abs; ln(u) means ln|u| to the parser) and, when counting,
// "tan(" read as a one-argument function and "pi" as a letter
static char* countable_text(const char* text, int* abs, bool counting) {
    StrBuf sb = sb_new();
    *abs = 0;
    for (const char* p = text; *p; ) {
        if (strncmp(p, "abs(", 4) == 0) { (*abs)++; sb_append(&sb, "("); p += 4; continue; }
        bool tan = counting && strncmp(p, "tan(", 4) == 0 && (p == text || p[-1] != 'a');
        if (tan) { sb_append(&sb, "exp("); p += 4; continue; }   // exp(u): one node and its argument, like tan(u)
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

int answer_cost_text(const char* text) {
    int abs;
    char* readable = countable_text(text, &abs, true);
    const char* p = readable;
    Expr* tree = parse_expression(&p);                  // quietly: no message for an answer it cannot read
    bool whole = tree && *p == '\0';
    free(readable);
    if (!whole) { if (tree) free_expr(tree); return UNREADABLE; }
    int n = count(tree) + abs;
    free_expr(tree);
    return n;
}

int answer_cost(const Expr* e) {
    char* text = expr_to_string(e);
    int n = answer_cost_text(text);
    free(text);
    return n;
}
