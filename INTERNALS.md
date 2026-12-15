# polysolver Internals

A comprehensive guide to how every algorithm, data structure, and module in polysolver works, illustrated with toy examples.

---

## Table of Contents

1. [System Overview](#1-system-overview)
2. [Module Dependency Graph](#2-module-dependency-graph)
3. [Memory Ownership Model](#3-memory-ownership-model)
4. [Rational Arithmetic](#4-rational-arithmetic)
5. [Polynomial Algebra](#5-polynomial-algebra)
6. [Expression Trees](#6-expression-trees)
7. [The Shunting-Yard Parser](#7-the-shunting-yard-parser)
8. [Canonicalization](#8-canonicalization)
9. [Polynomial Factoring](#9-polynomial-factoring)
10. [Equation Solving](#10-equation-solving)
11. [Symbolic Calculus](#11-symbolic-calculus) (Gröbner bases: §10.4, polynomial systems: §10.5, series and limits: §10.6, Gruntz's algorithm: §10.7)
12. [CLI Pipeline](#12-cli-pipeline)

---

## 1. System Overview

polysolver is a symbolic algebra engine written in C. It takes a string like `"x^2 - 5x + 6"`, parses it into an internal tree representation, reduces it to a canonical polynomial form, and then applies operations—simplification, factoring, differentiation, integration, or equation solving.

The data flows through a pipeline:

```
Input string
    │
    ▼
┌──────────┐
│  Lexer   │  token.c — breaks string into tokens (numbers, variables, operators)
└──────────┘
    │  stream of Token*
    ▼
┌──────────────────┐
│ Shunting-Yard    │  parser.c — converts token stream to expression tree
│ Parser           │
└──────────────────┘
    │  Expr* (tree of BINOP, VAR, CONST, NEG nodes)
    ▼
┌──────────────────┐
│ Canonicalization  │  expression.c — reduces tree to EXPR_POLY or EXPR_RATIONAL_FN
└──────────────────┘
    │  Expr* (containing Polynomial* or num/den Polynomial* pair)
    ▼
┌──────────────────┐
│ Operation        │  factor.c / solver.c / expression.c
│ (factor, solve,  │  — operates on the canonical polynomial form
│  diff, integrate)│
└──────────────────┘
    │
    ▼
  Output string
```

---

## 2. Module Dependency Graph

```
strbuf.c/h                ← growable strings; every printer uses it (no fixed buffers)
rational_num.c/h          ← GMP mpq_t wrapper, exact literal parsing, decimal output
    │
    ▼
polynomial.c/h            ← sparse Q[x]: arithmetic, gcd, xgcd, pow, exact evaluation
    │
    ├──► poly_zp.c/h      ← dense F_p[x]: arithmetic, distinct/equal-degree factoring
    ├──► poly_zx.c/h      ← dense Z[x] (mpz_t): exact division, primitive part, mod p^k
    │        │
    │        ▼
    │    zx_factor.c      ← Berlekamp–Zassenhaus: prime choice, Hensel lifting, recombination
    │    modgcd.c/h       ← gcd and inverse over Q by CRT + rational reconstruction, checked exactly
    │        │
    ▼        ▼
factor.c/h                ← content, Yun square-free decomposition, full factorization
    │
    ├──► roots.c/h        ← Descartes/VCA real-root isolation, exact bisection refinement
    │        │
    │        ▼
    ├──► solver.c/h       ← exact rational roots, radicals for quadratics, certified intervals
    │
expression.c/h            ← Expr tree, canonicalization, printing, numeric evaluation
    │
    ├──► integrate.c      ← Hermite reduction + per-factor log/atan terms
    │        └──► logpart.c, subres.c ← Lazard–Rioboo–Trager for factors of degree >= 3
    ├──► partial_frac.c/h ← partial fractions over Q-irreducible factors (uses matrix)
    │
token.c, parser.c         ← lexer (exact literal text) and shunting-yard parser
matrix.c/h                ← exact Gaussian elimination (rational_num, strbuf)
cli/main.c                ← CLI wiring (the library sources are in src/)
```

---

## 3. Memory Ownership Model

The entire codebase follows one rule:

> **Caller owns inputs. Every function returns new allocations. No function mutates or frees its inputs.**

This means:

```c
Polynomial* a = create_polynomial();
add_term(a, rat_from_int(3), 2);  // 3x^2

Polynomial* b = create_polynomial();
add_term(b, rat_from_int(1), 2);  // x^2

Polynomial* sum = poly_add(a, b); // returns NEW polynomial 4x^2
// a and b are untouched — caller must free all three
free_polynomial(a);
free_polynomial(b);
free_polynomial(sum);
```

Ownership transfer happens in only one place: the `extract_poly` and `extract_ratfn` helpers inside canonicalization, which null out pointers in the source `Expr` to transfer ownership of the inner `Polynomial*` without copying.

The `Rational` type wraps a GMP `mpq_t`. It must be initialized (`rat_init`, or a constructor like `rat_from_int`) and cleared (`rat_clear`); arithmetic writes into a pre-initialized result. `rat_to_string()` and `rat_to_decimal()` return heap strings the caller frees.

---

## 4. Rational Arithmetic

### 4.1 Why exact rationals?

Floating-point arithmetic accumulates rounding errors. Consider computing `1/3 + 1/3 + 1/3`:

```
With doubles:  0.333333... + 0.333333... + 0.333333... = 0.999999...  (≠ 1)
With rationals: 1/3 + 1/3 + 1/3 = 3/3 = 1  (exact)
```

Exact arithmetic is essential for polynomial GCD (where a single rounding error can change the degree of the result) and for the rational root theorem (where we need to know if a polynomial evaluates to *exactly* zero at a candidate root).

### 4.2 The `Rational` struct

```c
typedef struct {
    mpq_t val;   // GMP arbitrary-precision rational, always canonical
} Rational;
```

GMP keeps every value in lowest terms with a positive denominator, so equality is structural and there is no overflow: `rat_add`, `rat_mul` and friends are thin wrappers over `mpq_add`, `mpq_mul`, etc.

### 4.3 Exact literals in, exact text out

Numbers never pass through `double`. The lexer finds a literal's extent with `rat_parse_literal`, which accepts `digits[.digits][(e|E)[+-]digits]` and builds the value exactly:

```
"1.25"   → 125 · 10^-2 = 5/4
"2e-2"   → 2 · 10^-2   = 1/50
"10000000000000000000000" → stays exact (it used to saturate to 2^63 - 1)
"2e"     → 2, then the variable e   (an exponent needs digits)
```

Matrix entries use the same parser, so `[[1/3, 0.5]]` is exact too. On output, `rat_to_decimal(r, d)` prints a truncated decimal with `d` places using only integer arithmetic, and all printers append into a growable `StrBuf`, so coefficients of any size print in full.

### 4.4 Square roots of rationals

`rat_sqrt_split(q, &r, m)` writes `sqrt(q) = r · sqrt(m)` with `m` an integer stripped of square factors (trial division up to 10^4, then a perfect-square test on what is left). The solver and integrator use it to print radicals such as `1/2*sqrt(3)`.

### 4.5 Exponentiation by squaring

`rat_pow_int` uses the binary exponentiation algorithm (also called "exponentiation by squaring"). To compute `base^exp`:

```
(2/3)^5:
    exp = 5 = 101 in binary
    
    result = 1/1, base = 2/3
    
    bit 0 (1): result = 1 * 2/3 = 2/3,     base = 2/3 * 2/3 = 4/9
    bit 1 (0): result unchanged,             base = 4/9 * 4/9 = 16/81
    bit 2 (1): result = 2/3 * 16/81 = 32/243
    
    Answer: 32/243
```

This computes the result in O(log n) multiplications instead of O(n).

### 4.6 Comparison

Two normalized rationals `a/b` and `c/d` (where `b, d > 0`) are compared by cross-multiplying: compare `a*d` versus `c*b`. Since denominators are positive, this preserves the ordering.

---

## 5. Polynomial Algebra

### 5.1 Data structure: sorted sparse linked list

A polynomial is represented as a singly-linked list of `Term` nodes, sorted in **descending order by exponent**:

```c
typedef struct Term {
    Rational coeff;    // coefficient (exact rational)
    int exponent;      // degree of this term
    int var_id;        // 0 = "x" (placeholder for future multivariate)
    struct Term* next; // pointer to next term (lower degree)
} Term;

typedef struct Polynomial {
    Term* head;        // highest-degree term (or NULL for zero polynomial)
} Polynomial;
```

This is a **sparse** representation: only terms with nonzero coefficients are stored. The polynomial `x^100 + 1` has just two nodes, not 101.

**Example:** The polynomial `3x^2 - 4x + 5` is stored as:

```
Polynomial { head ──► }

    ┌─────────────┐     ┌─────────────┐     ┌─────────────┐
    │ coeff: 3/1  │     │ coeff: -4/1 │     │ coeff: 5/1  │
    │ exp:   2    │────►│ exp:   1    │────►│ exp:   0    │────► NULL
    └─────────────┘     └─────────────┘     └─────────────┘
```

The zero polynomial is simply `Polynomial { head: NULL }`.

### 5.2 The `add_term` insertion algorithm

`add_term` is the fundamental building block. It inserts a term into a polynomial while maintaining sorted order and combining like terms. Here's a step-by-step trace:

**Example:** Adding `2x` to the polynomial `3x^2 + 5`:

```
Starting state:
    head ──► [3, exp=2] ──► [5, exp=0] ──► NULL

add_term(poly, 2/1, 1):
    1. Create new_term: [2, exp=1]
    2. Walk the list to find position:
       - current = [3, exp=2], exp=2 > 1 → advance
         previous = [3, exp=2], current = [5, exp=0]
       - current = [5, exp=0], exp=0 < 1 → stop (insert here)
    3. No existing term with exp=1, so insert between:
       previous→next = new_term
       new_term→next = current

Result:
    head ──► [3, exp=2] ──► [2, exp=1] ──► [5, exp=0] ──► NULL
```

**Example:** Adding `-3x^2` to the above (like-term combination):

```
add_term(poly, -3/1, 2):
    1. Walk the list:
       - current = [3, exp=2], exp=2 == 2 → match found!
    2. Add coefficients: 3 + (-3) = 0
    3. Coefficient is zero → remove the node entirely

Result:
    head ──► [2, exp=1] ──► [5, exp=0] ──► NULL
```

This automatic cancellation means the list never contains zero-coefficient terms.

### 5.3 Polynomial addition

`add_term` scans from the head, so building a polynomial with it costs O(n²). The core operations avoid it: they build their result with an appender (a tail pointer) in descending order, O(1) per term. `poly_add` and `poly_subtract` merge the two sorted lists, combining equal exponents and dropping zeros:

```
(3x^2 + 4x) + (5x^2 + 1):
    exp 2 in both → 3 + 5 = 8   → [8, exp=2]
    exp 1 only in the first      → [8, exp=2] → [4, exp=1]
    exp 0 only in the second     → [8, exp=2] → [4, exp=1] → [1, exp=0]

Result: 8x^2 + 4x + 1
```

`poly_copy`, `poly_scale`, `poly_derivative` and `poly_integral` append in the same way.

### 5.4 Polynomial multiplication

Every term of poly1 times every term of poly2, accumulated in a dense window of `mpq_t` over the exponents `lo1 + lo2 .. deg1 + deg2`, then read back from the top:

```
(2x + 3) * (x + 1):
    window[2] += 2·1   window[1] += 2·1   window[1] += 3·1   window[0] += 3·1

Result: 2x^2 + 5x + 3
```

Time complexity: O(n*m) coefficient operations, with no list walks. Very sparse factors (a window more than 64·n·m + 1024 wide, like `x^100000·y`) insert term by term instead.

### 5.5 Polynomial long division (`poly_divmod`)

This implements the classical polynomial long division algorithm, returning both quotient and remainder. The algorithm repeatedly divides the leading term of the remainder by the leading term of the divisor:

**Example:** `(x^3 + 2x^2 + 3x + 4) ÷ (x + 1)`:

```
dividend: x^3 + 2x^2 + 3x + 4
divisor:  x + 1

Step 1: leading terms: x^3 / x = x^2
    quotient so far: x^2
    subtract x^2 * (x + 1) = x^3 + x^2 from remainder:
    remainder: (x^3 + 2x^2 + 3x + 4) - (x^3 + x^2) = x^2 + 3x + 4

Step 2: leading terms: x^2 / x = x
    quotient so far: x^2 + x
    subtract x * (x + 1) = x^2 + x from remainder:
    remainder: (x^2 + 3x + 4) - (x^2 + x) = 2x + 4

Step 3: leading terms: 2x / x = 2
    quotient so far: x^2 + x + 2
    subtract 2 * (x + 1) = 2x + 2 from remainder:
    remainder: (2x + 4) - (2x + 2) = 2

Step 4: degree(remainder) = 0 < degree(divisor) = 1 → stop

Result: quotient = x^2 + x + 2, remainder = 2
```

The implementation works in place: the dividend goes into a dense window of `mpq_t`, and each step computes the quotient coefficient `top · lc(divisor)⁻¹` and subtracts it times the divisor's lower terms from the window, so no intermediate polynomial is built. The convenience wrappers `poly_divide` and `poly_mod` call `poly_divmod` and discard the unwanted part.

### 5.6 Polynomial GCD (Euclidean algorithm)

The polynomial GCD uses the same Euclidean algorithm as integer GCD, but with polynomial remainder instead of integer remainder:

```c
Polynomial* poly_gcd(poly1, poly2) {
    r0 = copy of poly1
    r1 = copy of poly2
    while r1 ≠ 0:
        r2 = r0 mod r1
        r0 = r1
        r1 = r2
    make r0 monic (divide by leading coefficient)
    return r0
}
```

The implementation also makes each remainder monic as it goes. That leaves the gcd unchanged and keeps the rationals smaller. `poly_gcd_fast` (§9.3) uses the modular algorithm instead once both inputs have degree 6 or more.

**Example:** `gcd(x^2 - 1, x^2 - 2x + 1)`:

We know `x^2 - 1 = (x-1)(x+1)` and `x^2 - 2x + 1 = (x-1)^2`, so the GCD should be `(x-1)`.

```
r0 = x^2 - 1
r1 = x^2 - 2x + 1

Iteration 1:
    r2 = (x^2 - 1) mod (x^2 - 2x + 1)
    Long division: (x^2 - 1) ÷ (x^2 - 2x + 1)
        leading: x^2/x^2 = 1
        subtract 1*(x^2 - 2x + 1) from (x^2 - 1):
        = (x^2 - 1) - (x^2 - 2x + 1) = 2x - 2
    r2 = 2x - 2
    r0 = x^2 - 2x + 1
    r1 = 2x - 2

Iteration 2:
    r2 = (x^2 - 2x + 1) mod (2x - 2)
    Long division: (x^2 - 2x + 1) ÷ (2x - 2)
        leading: x^2/(2x) = x/2
        subtract (x/2)*(2x-2) = x^2 - x:
        remainder = -x + 1
        leading: -x/(2x) = -1/2
        subtract (-1/2)*(2x-2) = -x + 1:
        remainder = 0
    r2 = 0
    r0 = 2x - 2
    r1 = 0

Loop ends. Make monic: (2x - 2) / 2 = x - 1.
Result: gcd = x - 1  ✓
```

Key design: the function **copies** its inputs before the Euclidean loop. The original `poly_gcd` had a bug where it freed `poly1` during the loop, destroying the caller's data.

### 5.7 Horner's method for evaluation

The naive approach to evaluating `3x^2 + 4x + 5` at `x = 2` computes each power independently: `3*(2^2) + 4*(2) + 5 = 12 + 8 + 5 = 25`. This requires computing `x^k` for each term.

Horner's method rewrites the polynomial as nested multiplications:

```
3x^2 + 4x + 5 = ((3)*x + 4)*x + 5
```

The algorithm walks the sorted linked list from highest to lowest degree. For each gap between consecutive exponents, it multiplies by `x`:

```
Evaluating 3x^2 + 4x + 5 at x = 2:

    Start: result = 3 (coefficient of x^2)
    
    Gap from exp=2 to exp=1: 1 step
        result = 3 * 2 = 6
    Add coefficient of x^1:
        result = 6 + 4 = 10
    
    Gap from exp=1 to exp=0: 1 step
        result = 10 * 2 = 20
    Add coefficient of x^0:
        result = 20 + 5 = 25
```

For sparse polynomials like `x^100 + 1`, Horner handles the gap efficiently—it multiplies by `x` 99 times between the two terms, then once more for the trailing gap to degree 0.

### 5.8 Calculus operations on polynomials

**Derivative** applies the power rule to each term: `d/dx(a*x^n) = a*n*x^(n-1)`. Constant terms (exponent = 0) are dropped.

```
d/dx(3x^2 + 4x + 5):
    3x^2 → 3*2 * x^1 = 6x
    4x   → 4*1 * x^0 = 4
    5    → dropped (exponent = 0)
Result: 6x + 4
```

**Integral** applies the reverse power rule: `∫a*x^n dx = (a/(n+1))*x^(n+1)`. The constant of integration is not tracked.

```
∫(6x + 4) dx:
    6x → (6/2)*x^2 = 3x^2
    4  → (4/1)*x^1 = 4x
Result: 3x^2 + 4x
```

The exact rational arithmetic is critical here: integrating `x^2` gives `(1/3)*x^3`, which is represented exactly as coefficient `{1, 3}`.

---

## 6. Expression Trees

### 6.1 The `Expr` tagged union

Before canonicalization, parsed expressions are represented as trees of `Expr` nodes. The `Expr` struct uses a **tagged union** — a type tag (`ExprType`) determines which member of the union is active:

```c
typedef struct Expr {
    ExprType type;       // discriminant tag
    union {
        Rational constant;          // EXPR_CONST: a number like 3 or 1/2
        char* var_name;             // EXPR_VAR: "x"
        struct {                    // EXPR_BINOP: binary operation
            BinOp op;               //   which operation (+, -, *, /, ^)
            struct Expr* left;      //   left operand
            struct Expr* right;     //   right operand
        } binop;
        struct Expr* operand;       // EXPR_NEG: unary negation
        Polynomial* poly;           // EXPR_POLY: canonical polynomial
        struct {                    // EXPR_RATIONAL_FN: canonical rational function
            Polynomial* num;
            Polynomial* den;
        } ratfn;
    };
} Expr;
```

### 6.2 Tree structure example

The expression `(x + 2) * x^3` is represented as:

```
        MUL
       /   \
     ADD    POW
    /   \   / \
  VAR  CONST VAR CONST
  "x"   2   "x"   3
```

In memory:

```
Expr{EXPR_BINOP, .binop = {
    op: OP_MUL,
    left:  Expr{EXPR_BINOP, .binop = {
        op: OP_ADD,
        left:  Expr{EXPR_VAR, .var_name = "x"},
        right: Expr{EXPR_CONST, .constant = {2, 1}}
    }},
    right: Expr{EXPR_BINOP, .binop = {
        op: OP_POW,
        left:  Expr{EXPR_VAR, .var_name = "x"},
        right: Expr{EXPR_CONST, .constant = {3, 1}}
    }}
}}
```

### 6.3 Unified binary operations

All five binary operations (ADD, SUB, MUL, DIV, POW) share the same struct layout—just a `BinOp` discriminant and two child pointers. This replaces an earlier design that had five separate structs (`add.left/add.right`, `mul.left/mul.right`, etc.), reducing boilerplate in every switch statement from 5 cases to 1.

### 6.4 Memory management via `free_expr`

`free_expr` recursively walks the tree by tag:

```c
free_expr(MUL node):
    → free_expr(left child)   // recurse
    → free_expr(right child)  // recurse
    → free(node itself)

free_expr(VAR node):
    → free(var_name string)   // strdup'd at creation
    → free(node itself)

free_expr(POLY node):
    → free_polynomial(poly)   // frees linked list
    → free(node itself)

free_expr(NULL):
    → no-op (safe to call on NULL)
```

### 6.5 Parameters (`mpoly.c`, `pfrac.c`, `paramexpr.c`, `paramint.c`, `paramcase.c`, `paramexp.c`, `paramlog.c`, `paramsubst.c`, `paramroot.c`, `paramquad.c`, `paramquadred.c`, `paraminv.c`, `paraminvsub.c`, `paraminvalg.c`, `paraminvdiv.c`, `paramexpbase.c`, `paramxparts.c`, `paramxmove.c`, `paramcheb.c`, `paramquadeven.c`, `paramhalf.c`, `paramratio.c`, `paramsqfree.c`, `paramletters.c`)

Every letter other than x is a parameter. The tokenizer takes one letter (not `e` or `i`) that is not followed by another letter, so `ax` is an error that says to write `a*x`, and `pi` and `sqr(` stay errors rather than products. `create_var` makes `EXPR_VAR` only for `x`, and `EXPR_PARAM` for any other name. That matters because every existing routine reads `EXPR_VAR` as x, so a parameter must never be one.

**Representation.** `MPoly` is a sparse polynomial over Q in up to 26 letters. Its terms are sorted in lex order with x first, then a, b, c, ..., so a polynomial reads as Σ c_k(a, b, ...)·x^k from the top. `PFrac` is num/den in lowest terms, with den having integer coefficients of gcd 1 and a positive leading coefficient. Equal functions therefore have equal forms, and zero is num = 0. Both are values with caller-owned storage, the shape of the coefficient types in `kpoly_tmpl.h`, and an element of the field K = Q(a, b, ...) is a `PFrac` without x. `EXPR_PFRAC` carries one in an expression.

**gcd.** It is recursive over the letters. For the first letter v present in either polynomial, the contents in v (gcds of the coefficients of the powers of v) are split off. The primitive parts then go through a primitive pseudo-remainder sequence in v. Before the sequence, a degree bound is computed by evaluation: every other letter is set to an integer at a point where neither leading coefficient in v vanishes, and the univariate gcd (`poly_gcd`) is taken. The gcd of the images is a multiple of the image of the gcd, so its degree is an upper bound. A bound of 0 settles the case exactly: only the contents meet. That is the common case, and it is also the worst case for the sequence, which used to take minutes proving that coefficients have no common factor. If the bound equals one polynomial's degree and that polynomial divides the other, it is the gcd.

Three shortcuts come first. (1) When both polynomials have the same single letter, the univariate modular gcd (`poly_gcd_fast`) is used. (2) When one polynomial's letters are a subset of the other's, the gcd must divide the smaller one. So it is the gcd of the smaller one with the coefficients of the larger one viewed as a polynomial in the extra letters. This is the case of a numerator over a determinant in the parameters only. The fold, and every content, tests exact division before each gcd, since the gcd so far usually divides the next coefficient. The smaller polynomial goes first when it has fewer terms than an average coefficient, and last otherwise: a large determinant then meets the small gcd of the coefficients. That took some quadratic-root integrands with 6 letters from 20 s to 0.15 s. Sorting the coefficients smallest first was tried and rejected: it picked pairs whose sequence swelled, which took one case from 0.3 s to 30 s. (3) For at most 3 letters, the heuristic gcd of Char, Geddes and Gonnet runs: the main letter is set to an integer ξ = 2·min(‖a‖∞, ‖b‖∞) + 29, the gcd of the images is taken recursively, and the result is rebuilt from the symmetric ξ-adic digits of that gcd. The candidate is kept only when its primitive part divides both inputs, and then it is the gcd. Each level returns the gcd over Z, including the gcd of the integer contents: dropping it once accepted a proper divisor of the true gcd. With more letters, ξ grows at every level until evaluation dominates; a 7-letter case went from a 10 s timeout to 0.4 s once the cap sent it to the sequence. The pseudo-remainder sequence remains the fallback.

**Brown's modular gcd (`mpolymod.c`).** Where the PRS swells, Brown's dense modular gcd runs before it.
- **Over Z:** both inputs are made primitive with integer coefficients, and γ is the gcd of their leading coefficients. For word-size primes from a fixed list, skipping those that divide a leading coefficient, the gcd mod p is scaled to γ mod p. An image whose leading monomial is higher comes from an unlucky prime and is dropped; a lower one restarts the accumulation. The images are joined by the CRT. When the symmetric reconstruction is the same for two primes, its primitive part must divide both inputs over Q, which is the only certificate.
- **Mod p:** the last letter v is evaluated at α = 1, 2, ... after the contents in v are removed. The images' monic gcds, computed recursively, are scaled to γ_v(α), where γ_v is the gcd of the univariate leading coefficients. They are checked by leading monomial in the same way and interpolated by Newton up to deg γ_v + min deg_v + 1 points. The interpolant's primitive part times the contents' gcd is the gcd. With one variable it is `zp_gcd`.
- **When it runs:** only from `primitive_gcd`, after the degree bound and the division shortcut, when the main letter's degree is at least 10. Every PRS over 0.1 s in Rubi's timeouts had degree 10 or more; below that the PRS took milliseconds and the modular gcd 0.05 s. It also needs at most 6 letters, and Π (min deg + 1) over the other letters of at most 20,000 points, or 60,000 when the main degree is at least 20. From degree 6 it also runs when those points are at most 1,000: the PRS's integers can still swell below degree 10 (D and D′ of degree 8 in x over a, b, z after Euler's substitution took minutes, in nested contents with FFT-size coefficients), while so few images cost milliseconds.
- **Why the limits:** sparse inputs of high degree in many letters (81 terms of degree 16 in 6 letters) took 47 s against the PRS's 0.13 s, which is Zippel's case.
- **The PRS's own contents** also stay on the PRS, since modular gcds there, thousands of them, made one integrand 1.8 s → 10 s.
- **Testing:** a differential test asserts `mv_eq` with the PRS (`mv_gcd_prs`) on random inputs in 4–6 letters, because a gcd too small would pass the divisibility test. In the benchmark, every answer solved before printed identically, as a unique gcd should. `test_prop_mpoly_gcd` checks that for a = g·u and b = g·v, g divides gcd(a, b), which divides both.

`mv_add` merges the two sorted term lists, a product by one term keeps the order, and `mv_divexact` subtracts each step's multiple in place. It moves the remainder's terms and allocates only the new products, instead of copying the whole remainder at each step.

**Arithmetic (Henrici).** All inputs are reduced, so only small gcds are needed.
- **Products:** (p/q)·(r/s) needs only gcd(p, s) and gcd(r, q).
- **Sums:** with g = gcd(b, d), a/b ± c/d = (a·(d/g) ± c·(b/g)) / (b·(d/g)), and only the numerator's gcd with g remains.
- **Powers:** a power of a reduced fraction needs no gcd at all.

With 5–6 letters, the gcd of whole expanded numerators and denominators fell back to the slow pseudo-remainder sequence. On Rubi's trig integrands with parameters, building the integrand in t took 12–20 s, and now takes 0.01 s.

**Derivative.** For reduced n/d with g = gcd(d, d'), the derivative is (n'·(d/g) − n·(d'/g)) / (d·(d/g)). This is already reduced: each factor p^k of d becomes p^(k+1), and the numerator is −n·(d'/g), which is not 0 mod p. So only the small gcd(d, d') is computed, not the gcd of the expanded numerator with d².

**Printing** groups by powers of x: `(a + 2*b)*x^2 + d*x - c`, `x / (a*x + b)`. Every product carries `*`, so the output reads back to itself. That is tested.

**Where they are accepted.** `simplify` and `differentiate` route a tree with a parameter to `simplify_params`/`differentiate_params`, and the CLI's `integrate` routes it to `integrate_params` (below). All of these accept rational functions in x and the parameters. Functions, non-integer exponents and division by zero are refused with a reason. When every parameter cancels, the result is the usual polynomial or rational function (`a*x/a` is `x`). Every other entry point refuses parameters with `PARAMS_NOT_YET`. This covers `integrate` (which returns one `Expr*` and so cannot carry cases), `integrate_exp` and `integrate_sqrt` with their simplify and differentiate siblings, and both definite paths; `canonicalize` returns NULL, and `expr_eval` has no value. Division by an expression in the parameters assumes it is nonzero, as `x/x` is 1.

**Integration (`paramint.c`).** f = A/(c·D) is split into A, D ∈ Q[a, b, ...][x], with D primitive in x and c its content. Then D⁻ = gcd(D, D') and D* = D/D⁻. D* is split into pairwise coprime parts P_j along the polynomials the input writes (`param_hints`: operands of products and quotients, bases of powers). This is how `(x+a)*(x+b)` keeps its factors without factoring over K. Horowitz–Ostrogradsky's ansatz is

    A/D = Q' + (B/D⁻)' + Σ s_j/P_j,      Q a polynomial, deg B < deg D⁻, deg s_j < deg P_j.

Times D it is linear in the unknown coefficients: A = Q'·D + B'·D* − B·H + Σ s_j·(D/P_j) with H = D*·D⁻'/D⁻. This gives one square system over Q[a, b, ...], with no Bezout over K. Fraction-free elimination (Bareiss, every division exact) and fraction-free back-substitution leave every unknown as ũ/det, with one shared determinant. So Q + B/D⁻ = (Q̃·D⁻ + B̃)/(det·c·D⁻) and each s_j = S̃_j/(det·c) is a single fraction reduced once. Summing per-unknown fractions instead made one gcd per addition on numbers with thousands of digits. The check is the ansatz times D·D⁻·det as a polynomial identity: A·D⁻·det = Q̃'·D·D⁻ + (B̃'·D⁻ − B̃·D⁻')·D* + Σ S̃_j·(D/P_j)·D⁻. It needs no gcd and is independent of the columns. Each s_j/P_j then has a closed form:
- deg P = 1 gives (s/p1)·ln|P|.
- s = κ·P' with κ in K gives κ·ln|P|, at any degree.
- deg P = 2 gives (s1/(2p2))·ln|P| + w·∫ 1/P. With Δ = p1² − 4·p2·p0, ∫ 1/P is two logs when Δ = σ² (an exact multivariate square root, `mv_sqrt`), and (2/τ)·atan(L/τ) when −Δ = τ² (L = 2·p2·x + p1; both forms are even in the root, so its sign does not matter). Otherwise it is the atan form for Δ < 0 or the log-ratio form for Δ > 0, with the integer square part of Δ's content taken out of the root, and the letters' square part s too (`mv_square_part`, Yun over the letters): both forms are even in sqrt(Δ), so s may have either sign. s is written beside the root, not divided into L: `ln|(L/k − s·sqrt(R))/(L/k + s·sqrt(R))|/(k·s·sqrt(R))`. Dividing L by s first gave `(a^2 + 1/2*b^2) / a` where Rubi has `a^2 + b^2/2` (26 answers longer). The two log forms need p2 ≠ 0, which is recorded whenever they may be used: at p2 = 0, one of L ∓ sqrt(Δ) is identically 0, even where the integrand is fine (`1/(a*x^2+b*x+c)` at a = 0). The atan form needs nothing, since Δ < 0 forces p2 ≠ 0. A property test with a vanishing leading coefficient catches the missing condition on 3 of 7 seeds.
- deg P ≥ 3 without parameters: s = Σ_m m·s_m(x)/d over the monomials m of the parameters, each ∫ s_m/P by the usual `integrate` (radicals or a RootSum).
- Anything else is refused.

Pure-number integrands (all parameters cancelled) go to the usual `integrate`.

**Unsplit denominators by u = (x + s)^n (`parampow.c`).** When a part of degree >= 3 is refused because the input does not split it, f is shifted by v = x + s, with s = 0 or Tschirnhaus's s = c_(m−1)/(m·c_m) from the denominator, and v·f(v − s) is tested for H(v^n), n the gcd of v's exponents (v·f reduced first, so 1/(v·Q(v²)) qualifies). Then ∫ f dx = ∫ H(u)/(n·u) du with u = (x + s)^n put back and nested powers folded ((x²)² → x⁴):
- x³/(a + b·x² + c·x⁴)² is (1/2)·∫ u/(a + b·u + c·u²)² du; 1/((d + z·x)·(a + b·(d + z·x)² + c·(d + z·x)⁴)) shifts by d/z first.
- **Hints:** H(u)'s divisors and n·u are written apart, and each factor the input writes, P(x) with P(v − s) = P_u(v^n), becomes a hint in u: (d + z·u)·(a + b·u + c·u²) splits along them. Without that, x⁷/((d + z·x²)·(a + b·x² + c·x⁴)) met an unsplit cubic.
- Even integrands without the x (1/(a + c·x⁴), x²/(a + b·x² + c·x⁴)) are not of this form: they need the quartic's factors over an extension (sqrt(b² − 4ac), a^(1/4)), not done.
- **Benchmark (targeted judge, 2,526 refused rows, 500 solved):** 449 newly solved, 0 wrong.

**Inverse functions beside roots by parts (`paraminvalg.c`) and sums term by term (`paramsum.c`).** When the rational split and u = F(L) refuse f = A + B·F(g), F is replaced by a spare letter that must occur linearly: not in a denominator, a root, a power or a function. B is its coefficient and A the free part, both read off the tree, and g must be rational. G = ∫ B must be one case with no ln, atan, inverse function, exp, sin or cos. Then ∫ f = G·F(g) + ∫ (A − G·F'(g)), the rest through every route with G's conditions added.
- (a + b·asin(c·x))/(d − c²·d·x²)^(3/2): G = x/(d·sqrt(d − c²·d·x²)), and G·F' has proportional roots that paramratio.c merges. acos(a·x)/(c + d·x²)^(3/2): G·F' is x·sqrt(c + d·x²)/sqrt(1 − a²x²) over a quadratic, a quadratic root in u = x².
- A rest A − G·F' is a sum, which the router may refuse whole. `integrate_at` then integrates a non-rational sum of 2 to 8 terms term by term (after u = x^n). The cases are the cross product of the terms' cases with their signs joined; `merge_equal_cases` drops contradictory ones and joins equal answers. This can exceed 3 keys, unlike one answer's own splits.
- u = x^n takes x^k out of PFrac, polynomial and rational-function nodes as well (an answer's x/(c·d·x² + c²)).
- G with asin (∫ (d − c²·d·x²)^(5/2)/x²) is refused: the answer needs asin².

**Inverse functions to powers (`paraminvalg.c`).** The same route reads f as Σ B_k·F(g)^k, k ≤ 8: the letter may sit in sums, products, quotients by letter-free trees and integer powers, so (a + b·atan(c·x))² expands. Each step integrates the top power by parts and sends the rest, one power lower, back through the router, which returns here:
  ∫ B_n·F^n = G·F^n − n·∫ G·F'·F^(n−1) (+ the lower terms).
- G = ∫ B_n as one algebraic case. For atan and atanh, G may take a constant C in K so that the numerator D of 1 ± g² divides that of G + C. Then G·F' is rational with no new atan: x·atan(c·x)² takes G = (1 + c²x²)/(2c²), and G·F' = 1/(2c). C comes from pseudo-remainders of G's numerator and denominator by D with the same multiplier, so linear in C: rp + C·rq = 0 must hold as polynomials. No such C (x⁴·atan²) leaves a rest needing a polylogarithm, which is refused.
- When ∫ B_n is not algebraic, for atan and atanh with B_n rational: B_n = G' + κ·F'(g) by limited integration (κ in K). Then ∫ B_n·F^n = G·F^n + κ·F^(n+1)/(n+1) − n·∫ G·F'·F^(n−1). ∫ x/(1 − a²x²)² beside atanh² is one.
- Before that, for atan and atanh, the derivative divides: f/F'(g) free of x is h(F), and ∫ h(u) du is put back at u = F(g) (1/((1 − a²x²)·atanh(a·x)²) = −1/(a·atanh(a·x))).
- F(0) = 0 (a special value: g = 0 for atan, atanh, asin, asinh) integrates B_0 alone, instead of printing atan(0·x).
- For asin, acos, asinh and acosh, ∫ B_n may come back as G0 + κ·F(g), with G0 algebraic and κ in K: ∫ sqrt(1 − c²x²)/x² has −c·asin(c·x). Then ∫ B_n·F^n = G0·F^n + κ·F^(n+1)/(n+1) − n·∫ G0·F'·F^(n−1). F is matched by type and argument read as a fraction, and also through its log form ln|sqrt(g² ± 1) + g|. That is asinh(g), and acosh(g) wherever acosh(g) is real (g ≥ 1). atan and atanh keep limited integration, which gives the same terms in one form.
- When that fails, roots proportional to F's radicand are merged onto it (`param_merge_onto`): (d − c²·d·x²)^(3/2) beside asin(c·x) is (sqrt(d − c²·d·x²)/sqrt(1 − c²x²))³·(1 − c²x²)^(3/2). The ratio is locally constant and multiplies the answer.
- Before routing, `integrate_params` writes atanh(tanh(H)) as H. Here tanh is written (exp(H) − exp(−H))/(exp(H) + exp(−H)), as Rubi's ArcTanh[Tanh[a + b x]] reads, and the identity holds for every real H. atanh(coth(H)) is not real, and is left alone.
- **The derivative divides (`paraminvdiv.c`), with fractional powers:** f = F'(g)·h(F(g)), with h rational in F^(1/q), where q is the lcm of the denominators of F's exponents (at most 6; sqrt(F) counts as F^(1/2)). F is read as w^q, and for asin, acos, asinh and acosh the root of F's radicand R as a letter s; roots proportional to R are merged onto it first. f/F' must be free of x and s, giving h(w). Then ∫ f = H(F^(1/q)) with H = ∫ h(w^q)·q·w^(q−1) dw, and (F^(1/q))^k is folded to F^(k/q). This holds for principal powers, so wherever f is real. asin(a·x)^(3/2)/sqrt(c − a²·c·x²) is (sqrt(c − a²·c·x²)/sqrt(1 − a²·x²))^(−1)·2/(5a)·asin(a·x)^(5/2). With q = 1 it is the earlier atan/atanh route, unchanged.
- **Benchmark (targeted judge, the 7,458 rows of the last section and the 601 with fractional exponents and elementary answers):** 362 newly solved, 0 wrong, no new timeout, earlier answers unchanged apart from added special-value lines.

**Symbolic bases (`paramexpbase.c`).** Before routing, `integrate_params` rewrites each power B^V whose base B is a polynomial in the parameters (no x) and whose exponent V is a fraction in x as exp(V·L). L is a spare letter standing for ln B; there is one per distinct base (by text), and at most 4. (B^V)^q and sqrt(B^V) are folded to exp(q·V·L), which is exact because B^V > 0. A base that is one letter is assumed positive for the inner integral, and refused when the user assumed it negative. After the usual routes (`paramexp.c`, `paramsubst.c`) the answer is put back:
- exp(W0 + Σ Lᵢ·Vᵢ) becomes exp(W0)·Π Bᵢ^Vᵢ; anything nonlinear in the Lᵢ refuses. Every other Lᵢ becomes ln(Bᵢ): a fraction's numerator and denominator are expanded in the Lᵢ.
- A condition or key Σ kᵢ·Lᵢ (rational kᵢ, scaled to integers of size at most 12) becomes Π_{k>0} Bᵢ^kᵢ − Π_{k<0} Bᵢ^(−kᵢ). For Bᵢ > 0 that has the same sign, since ln is increasing: ln a ≠ 0 is a − 1 ≠ 0, and ln a + ln b ≠ 0 is a·b − 1 ≠ 0. A key or condition in the Lᵢ of any other form refuses the whole integral; a nonzero constant condition is dropped.
- A special value Lᵢ = 0 becomes b = 1 for a base that is one letter b. Other special values in the Lᵢ, or of a base letter, are dropped: specials only add answers.
- Every case states Bᵢ > 0 for each base still present, unless the user assumed it. The judge's second specialization (a < 0) then skips the case, where B^x is not real.
- **Benchmark (targeted judge, the 53 rows with such powers):** 31 solved, 0 wrong. The rest are non-elementary (Ei, polylogarithms) or x·R(f^x), which is x outside exp.

**x outside exp, sin and cos, by parts (`paramxparts.c`).** When `integrate_at` has run every route on f, including u = x^n and the sum term by term, and the refusal is still "x outside exp, sin and cos", it tries parts in the polynomial factor:
- **The split:** function-free summands of f go to the rational route; the rest has its top-level monomial factors x^k cancelled (`param_without_monomials`: a substitution's x/x), then x outside every function is written as a spare letter X.
- **The identity:** h(X, x) must be a polynomial in X of degree at most 4. G = ∫ h dx with X a parameter (one more letter), and d/dx G(x, x) = h(x, x) + G_X(x, x), so ∫ f = G(x, x) − ∫ G_X(x, x) dx.
- **The rest:** G_X is taken on the answer tree (fractions by `pq_derivative`, products, quotients by an X-free divisor, constant powers; X inside a function refuses), constant polynomial nodes are made numbers (else they read as x outside), and the rest goes back to the router. That is one degree lower in X, the next round here, at most 6 deep.
- **Cases:** X in a key or condition of G refuses. Each case of G is joined with the rest's cases (`param_cases_added`), and G's conditions are kept.
- **Not inside u = F(L):** `paraminvsub.c` sets `param_parts_blocked` around its integral in u, where u is outside sin and cos. There the algebraic parts routes answered before, and still do.
- **Small fixes on the way:** u^0 is written 1 and retried after a refusal (`param_without_zero_powers`). u = x^n retries with x^((m+1)/n − 1) written at once, where the earlier tree's x/x read as x outside exp.
- **Benchmark (targeted judge, the 1,394 rows refused as x outside):** 181 solved, 0 wrong. Of the rows with elementary Rubi answers, the ones still refused have a·x·cos(a·x) − sin(a·x) in a denominator (a factor to guess) or tan of a quadratic.

**x moved: a shift or an inversion (`paramxmove.c`).** Last in `integrate_at`'s fallbacks, after parts, x is moved once and the integrand tried again:
- **The shift:** the first function argument (exp, sin, cos, the inverses; not sqrt) that is a polynomial of degree n >= 2 with an x^(n−1) term gives s = c_(n−1)/(n·c_n) (`param_shift_of`, Tschirnhaus), x = w − s. The argument is then a polynomial in w with no w^(n−1) term, so u = w^n can apply: (2c·x + b)·tan(a + b·x + c·x²) is 2c·w·tan(c·w² + a − b²/(4c)).
- **The inversion:** when every function argument is N/x^k with deg N <= k (at least one k >= 1), x = 1/w, dx = −dw/w², and each argument is a polynomial in w: sin(a + b/x²)/x³ is −w·sin(a + b·w²).
- **The moved integrand:** f(T(w))·T'(w) with every rational subtree one fraction (`param_to_pfrac`) and like terms joined: each term split into a rational coefficient (times the slope T') and the rest, the rests compared as printed, coefficients added. Rubi's x·tan(Q) + b·tan(Q)/(2c) is one term w·tan(...) only after that.
- **Back:** w = T⁻¹(x) substituted in every answer and the rational subtrees joined again, so arguments read c·x² + b·x + a and (a·x + b)/x. Parameter-free fractions are written N / D (a rational-function node prints (-1/2) / (x)).
- **No second move:** a static counter keeps the moved integrand from moving again; the router runs on it at `MAX_DEPTH` (no special values inside, the outer call adds them).
- **A zero divisor:** a factor that is zero (d + z·x at the special value d = z = 0) fails the move (skipping it would integrate the rest as if the divisor were 1).
- **Benchmark (full run: 43 newly solved, 0 wrong; targeted judge, 734 refused rows with a function of a nonlinear argument: 25 of them):** sin, cos, exp of a + b/x and a + b/x² over powers of x, and the tan of a quadratic. The others of that group need Fresnel, erf or Ei, or are (c·sin(a + b·x²)³)^(1/3)-type roots of functions.

**Letters scaled out of elliptic integrals (`paramletters.c`).** The last fallback of `integrate_at`, for the integrand as given only (`param_special_allowed`), when the integrand has letters and roots or sin/cos and nothing else (no exp, ln or inverse functions). A change x = ρ·t + σ is chosen so that what is left is letter-free, and the letter-free integrals go to the same routes the CLI uses, elliptic ones included (`integrate_letter_free` in `anyint.c`).
- **The change:** sin and cos of multiples k·H of one linear H = d·x + c take t = H (ρ = 1/d, σ = −c/d); otherwise the first binomial base c1·x^n1 + c0·x^n0 under a root, a negative power or a division takes ρ = (s·c0/c1)^(1/n), n = n1 − n0, s the sign of c0/c1, so the base becomes c0·x^n0·(1 ± tⁿ); with neither, ρ = 1.
- **Pieces:** the tree walk writes f(ρ·t + σ)·ρ as Σ coef·Π surds·rest(t): coef in K, surds b^p with b > 0 in the case and −1 < p < 1 (whole parts moved into coef), rest letter-free. Rational subtrees go through `param_to_pfrac` and Horner's rule in x = ρ·t + σ; a sum under a root, a negative power or a division must have every piece a rational multiple of the first (same surds), and (C·g)^q = (s·C)^q·(s·g)^q with s the sign of C. A number C stays inside g; a number g joins C; a lone negative coefficient under a fractional power is refused, since (−1)^q would reach the integrator as the root of a number (whose fractional-power path hangs on a constant base).
- **Sign cases:** each sign asked is a key (`param_sign_key`, decided at once by `--assume` when it can be). The cases are enumerated, and the enumeration restarts when a case asks a new key; at most 3 keys, one `JointTerm` over them. The keys and the coefficients' denominators are conditions.
- **Groups and answers:** pieces with coefficients rational multiples of each other are one letter-free integral (Rubi's split by coefficient). A case where every group is real nowhere is left out (sqrt(a + b·x⁴) with a, b < 0); real and real-nowhere groups together refuse. t goes back as x times the inverse surds ((b/a)^(1/4)·x), or as H itself.
- **The check:** each case's answer is differentiated numerically against the integrand at letters with the case's signs (`integral_agrees` in `answercheck.c`: 3 letter sets, 41 points, at least 6 agreeing). The answer must be real wherever the integrand is: an elliptic amplitude off the real line there (asin of more than 1 in a letter-free answer valid on another interval) refuses the whole integral. Elliptic nodes are evaluated by `elliptic_numeric` at real arguments. A case no letter values satisfy is impossible and dropped.
- **Algebraic terms (`algcollect.c`):** after the elliptic terms are collected, the remaining terms (each group's own algebraic part, the same roots repeated per letter coefficient) are summed as one fraction: every atom (a square or fractional root, sin, cos, tan(u), any function) becomes a spare letter, `param_to_pfrac` makes N/D, and N (and D) are written back nested, Σ_k atom^k·(…), atoms of lowest degree outermost, or Σ_m m·(N_m/D) when D has no atom. Treating atoms as independent letters uses no identity between them, so the value is the same everywhere. Kept only when the leaf count drops by 10% (the C proxy and SymPy's count differ by a few percent; a looser gate made 19 answers larger). The many-group rows gain most: `(a + b*cos(c + d*x))^3*(z + y*cos + w*cos^2)*sqrt(sec)` writes sqrt(1/cos) twice instead of once per group.
- **Fourth powers under a surd:** a letter base t⁴ is written (t²) with the power doubled, exact since t² ≥ 0; (1/c⁴)^(3/4) and (1/c⁴)^(1/4) become (1/c²)^(1/2) times 1/c² and 1, so (1 + c²x²)/sqrt(1 − c⁴x⁴) is one group with E alone.
- **Put back (`tputback.c`):** for a scaling x = ρ·t (ρ > 0, no sin or cos) the elliptic routes' sign factors t/sqrt(t²) (an even part signed by `radicalbase.c`) are written x/sqrt(x²), the same value, rather than (ρ·x)/sqrt((ρ·x)²) with ρ a surd of the letters: (a − b·x²)^(3/4) has `6/5 * elliptic_f(…) * x / sqrt(x^2)`. Everything else is substituted as before.
- **Collected (`ellcollect.c`):** each group's answer comes back with its own elliptic_f and elliptic_e, so the same node would print once per coefficient. The terms of every group's answer are split into a constant factor and a rest; terms whose rest holds an elliptic node are keyed by the rest's text and their coefficients summed (one polynomial in the letters when `param_to_pfrac` reads the sum, as Rubi's (3a²b − b³)·E), the other terms kept per coefficient. The collected form is kept only when its leaf count is smaller (`elliptic_answer_cost`: `answer_cost` with each elliptic node read as exp(φ + m)): surd coefficients repeated in every sum can cost more than the repeated node.
- **Walkers:** `param_specialize` and `param_substitute` now replace letters inside elliptic nodes (special values and the tests specialize answers).
- **Benchmark:** see the CHANGELOG entry; `crosscheck_elliptic.py --letters` specializes every case of 25 shapes and looks for letter values with no case where the integrand is real (0 expected).

**u = x^n for any integrand (`parampow.c`).** When every route has refused a non-rational f, `integrate_at` tries f = x^(n−1)·G(x^n) with G any expression. The monomial factors x^k of f's top-level product give m (divisors negative), and n is the gcd of m + 1 with every exponent of x elsewhere: inside sums, roots, fractional powers and functions, and in PFrac nodes. A node it cannot read (a RootSum) or a bare x inside a sum gives n = 1. Then ∫ f dx = ∫ u^((m+1)/n)·G(u)/(n·u) du through every route, u = x^n put back and nested powers folded.
- 1/(x⁷·sqrt(a + b·x³)) is a linear root in u = x³; x⁵/((d + z·x²)·sqrt(a + b·x² + c·x⁴)) a quadratic root in u = x²; x³·asin(c + d·x²) asin of a line.
- Rational f are left to the rational route's own u = (x + s)^n.
- **Benchmark (targeted judge, all 3,937 rows refused for a non-linear root, 2,000 other refusals, 1,500 solved):** 742 newly solved, 0 wrong, earlier answers unchanged. One new timeout: (a + b·x² + c·x⁴)^(3/2)/(x³·(d + z·x²)) becomes a double and a simple pole beside sqrt(Q) in u, which the reduction declines, and Euler's rational part then spends minutes in gcd(D, D') over six letters.

**Unsplit parts scaled to parameter-free ones (`paramscale.c`).** When the direct route and u = (x + s)^n have both refused, the rational integral is run once more with scaling allowed (a counter in `paramint.c`, so their simpler answers stay: `x/(a + b·x⁴)` keeps u = x²). A part P of degree n >= 3 with numerator s is written in v = x + σ (σ = 0 first, then Tschirnhaus's shift), and x = ρ·w − σ is sought with P(v − σ) = c·ρ^n·Q(w), Q in Q[w]:
- ∫ s/P dx = Σ_k (s_k·ρ^(k+1−n)/c)·∫ w^k/Q(w) dw, each by the univariate integrator (radicals for binomials and cyclotomic types, a RootSum otherwise), w = (x + σ)/ρ put back.
- **ρ in K:** a monomial (n − k)-th root of the highest lower ratio q_k = p_k/c, kept when every q_k/ρ^(n−k) is a number. x³ − 6a·x² + 11a²·x − 6a³ and x⁴ − a⁴ have ρ = a, no cases, a ≠ 0 a condition.
- **Binomials c·v^n + c0 otherwise:** ρ = (±c0/c)^(1/n) and Q = w^n ± 1 by the sign of q0 = c0/c, decided or two cases on its key (N·D of q0 with even letter powers dropped: a/(b·d³) gives a·b·d). The root is taken of the whole quotient, positive in its case, so principal branches agree: (b/a)^(1/3), never b^(1/3)/a^(1/3).
- Trinomials (a + b·x² + c·x⁴ over sqrt(b² − 4ac)), general cubics and dense quartics are not scaled.
- **Monomial gcds:** `mv_gcd` with a one-term side is the lowest power of each letter at once; the special value b·x³ of a part made the recursive contents take minutes before.
- **Benchmark (targeted judge, 4,826 rows: the 2,014 still refused, the last section's 449 and 1,500 other solved rows, 800 other refusals):** 994 newly solved, 0 wrong, 0 timeouts, earlier answers unchanged.

**Even quartics (`paramtri.c`).** After scaling refuses, a part P of degree 4 that is even in v = x + σ (σ = 0, else Tschirnhaus's shift) is P/c = v⁴ + p·v² + q, and s/c = E(v²) + v·O(v²) with E(u) = e2·u + e0, O(u) = o3·u + o1:
- **Odd part:** (1/2)·∫ O(u)/(u² + p·u + q) du by the quadratic route, u = v² put back and (v²)² folded.
- **Even part, Δ = p² − 4q > 0:** v⁴ + p·v² + q = (v² − r1)(v² − r2), r1,2 = (−p ± d)/2, d = sqrt(Δ). The integral is (E(r1)·I(r1) − E(r2)·I(r2))/d, with I(r) = ln|(v − √r)/(v + √r)|/(2√r) for r > 0 and atan(v/√(−r))/√(−r) for r < 0. q < 0 gives r1 > 0 > r2, else both have the sign of −p. d is written k·sqrt(Δ') with k² the squares of Δ's number (sqrt(36·a/b) = 6·sqrt(a/b)), so r1,2 = −p/2 ± (k/2)·sqrt(Δ') and the coefficients E(r)/d = e2/2 ± α/sqrt(Δ'), α = (e0 − e2·p/2)/k: `sqrt(1 + sqrt(b/a))` where it used to be `sqrt((2 + sqrt(4*b / a)) / 2)`. When both roots have one sign (q > 0) the form is symmetric in r1 ↔ r2 with d → −d, so the letters' square part s of Δ (Yun in several letters: gcds with every partial derivative, A_k = G_(k−1)/G_k, s = Π A_k for even k; at most 30 terms) comes out too, with the sign of s free: `sqrt(a + b * sqrt(c))` for `sqrt(a + sqrt(b^2*c))`. With q < 0 the roots take different forms (ln and atan) and s's sign would decide which, so sqrt(s²·Δ') stays.
- **Even part, Δ a square in K** (Δ = w², numerator and denominator squares): r1,2 = (−p ± w)/2 are in K, so E(u)/((u − r1)(u − r2)) = (E(r1)/(u − r1) − E(r2)/(u − r2))/w and each ∫ dv/(v² − r) goes through the quadratic route, with the sign of r its own key (w ≠ 0 a condition). Under u = sqrt(c + d·x), 1/(1 − x²) has Δ = 4d²: the roots c ± d give `sqrt(c + d)` and `atan(sqrt(d*x + c) / sqrt(d - c))`, Rubi's forms, not `sqrt((2*c + sqrt(4*d^2)) / 2)`.
- **Even part, Δ < 0** (then q > 0): m = sqrt(q), t = sqrt(2m − p), k = sqrt(2m + p), and v⁴ + p·v² + q = (v² + t·v + m)(v² − t·v + m). With E = A·(v² + m) + B·(v² − m): ∫ (v² + m)/P = (atan((2v + t)/k) + atan((2v − t)/k))/k and ∫ (v² − m)/P = ln|(v² − t·v + m)/(v² + t·v + m)|/(2t). When q is the square of a number, m, 2m ± p and A, B stay in K. The log is written as Rubi does, −atanh(t·v/(v² + m))/t: (v² + m)² − t²·v² = P > 0, so the argument stays in (−1, 1) and the form holds everywhere, each factor written once (v² built as one polynomial, so that sqrt(L)² does not stay when paramroot puts u = sqrt(L) back). Where v is known positive, the atans are one: atan(P) + atan(Q) = π/2 − atan((1 − P·Q)/(P + Q)) with P + Q = 4v/k and k² + t² = 4m, so ∫ (v² + m)/P = atan((v² − m)/(k·v))/k. On all of the line no single atan can be continuous (the two atans rise by 2π), so this needs v > 0: `paramroot.c` marks the integral it starts in u = L^(1/N), N even, as having a positive variable (`param_positive_variable_begin`, by `nesting` level, so a substitution inside it, with another variable, does not see it), and paramtri uses it only with no shift. `1/(sqrt(d+z*x)*(a-c*x^2))`'s complex case goes from two atans and a log ratio to one atan and one atanh. The put-back walkers (paramroot, paramquad's `without_letter` and `term_back`, paramcheb, paraminvsub, paraminvdiv, parampow) now walk atanh like atan: Euler's letter had stayed inside one (`(z+y*x)/((a+c*x^2)*sqrt(d+f*x^2))`, found by the line judge).
- **Even part, q = r² in K:** the key r takes q's place (q > 0 always) and m = ±r by r's sign in each case with Δ < 0 (m must be positive there), so m, 2m ± p and A, B stay in K: `(d-z*x^2)/(d^2-f*x^2+z^2*x^4)` writes `d / z` and `sqrt((2*d*z + f) / z^2)` where it wrote `sqrt(d^2 / z^2)` nested inside every root. When also 2m − p = w² in K for m = r or −r, P = (v² − w·v + m)(v² + w·v + m) over K whatever the signs, and E/P = α/(v² − w·v + m) + β/(v² + w·v + m) with α, β = ±(e2 − e0/m)·v/(2w) + e0/(2m), each through the quadratic route (m and w recorded nonzero): `(a-b*x^2)/(a^2+(2*a*b-1)*x^2+b^2*x^4)` is Rubi's `-1/2 * ln(abs(b*x^2 - x + a)) + 1/2 * ln(abs(b*x^2 + x + a))`, where it had three cases of nested roots. The key r can leave a nested integral (Euler's substitution beside its own cases) with more than 3 keys; `integrate_params_top` then retries once with sqrt(q) as before (only when a quartic took such a key).
- **Joint terms:** the even part depends on the signs of Δ, q and p together, which a split on one key cannot hold. `JointTerm` stores up to 3 keys and one form per sign combination, NULL where the combination is impossible (Δ < 0 with q < 0); `answer_cases` leaves those cases out. Every square root's radicand is positive in its case. The keys are conditions too, so b = 0 gets its own special value.
- **Fixes:** `paramroot.c` put a line (p + q·x)/den back as x = (u^N − p)·den/q instead of (u^N·den − p)/q, wrong whenever den had a parameter. It went unseen because the integral in u was refused. `consistent_signs` freed a repeated sign before finding a clash, and `drop_case` freed it again.
- **Benchmark (targeted judge, the same 4,826 rows):** 563 newly solved, 0 wrong, 0 timeouts, earlier answers unchanged.

**Cases and conditions (`paramcase.c`).** A term that depends on the sign of Δ is stored with its normalized key R (Δ = u·R, R primitive), with one form for R > 0 and one for R < 0. Up to 3 distinct keys give up to 8 cases; more are refused. `param_sign` decides a key when every term has the same sign: an even power is ≥ 0, and an assumed letter has its sign. Δ ≠ 0 is a stated condition, so a weak sign is enough to pick the case. The conditions are the denominators of the answer's coefficients in K, the content in x of the rational part's denominator, and each key. A letter dividing every term is a condition of its own, repeated factors are dropped (p/gcd(p, ∂p/∂l for each letter l)), and a condition the assumptions make strictly signed is left out. The answer holds wherever these are nonzero and the integrand is defined. Differentiation commutes with specialization, so a specialization where no coefficient's denominator vanishes keeps F' = f. `--assume "a > 0, b < 0"` gives letters signs.

**Special values.** A condition linear in one letter with a constant coefficient (`a`, `a - b`, `a + 1`) is solved for that letter (`solved_for`), and the value is substituted into the integrand (`param_substitute`, which uses `mv_substitute` inside fractions). The result is integrated again, at most 2 levels deep and 4 values per level. A value that the assumptions rule out (a constant of the wrong sign) is skipped, and so is an integrand that becomes undefined there. `4*a*c - b^2 = 0` has no letter with a constant coefficient, so it is left as a condition. The output is the answer alone, or one `if <signs>: <answer>` line per case. Then comes `provided p != 0, ...`, which applies to those lines, then one line per answer at a special value with its full condition (`if a = 0 and b != 0: x / b`). `param_lines` flattens all of it into answers that each have a complete condition. A case's own strict sign makes the same polynomial's `!= 0` redundant, so that is dropped. That flattened list is what the public `ps_integrate_cases` returns: `ps_cases_count`, `ps_cases_condition`, `ps_cases_answer`, `ps_cases_to_string`, `ps_cases_free`, defined in `api.c`.

**Printing.** The rational part keeps Q and B/D⁻ apart. The denominator of B/D⁻ and of each coefficient is divided by the known factors (the conditions recorded so far, which have no x, and the parts of D*): monomials go into the front coefficient, the others become powers. So `-1/(2*b*(b*x + a)^2)` replaces `-1/2 / (b^3*x^2 + 2*a*b^2*x + a^2*b)`. A power of a fraction in the parameters, or a single letter's power, needs no parentheses as a divisor.

**exp, sin and cos (`paramexp.c`).** The tree is read into Σ r_j·exp(w_j), with r_j in K(i)(x) and w_j in K(i)[x]. Each element of K(i)(x) is a pair re + i·im of `PFrac`s, and division multiplies by the conjugate, since c² + d² ≠ 0 over a real field. Here sin F = −(i/2)·e^(iF) + (i/2)·e^(−iF), cos F = ½·e^(iF) + ½·e^(−iF), products merge exponents, and terms whose coefficients cancel are dropped.
- **The w = 0 part** is a rational integral (`add_rational_integral`).
- **A w free of x** is a constant factor: exp(E)·(cos F·∫ 2·Re r − sin F·∫ 2·Im r), each integral with its cases, merged through `answer_times`/`answer_merge`.
- **Any other w** needs y with y′ + w′·y = r over K(i)(x), solved as in `risch.c`. The pole orders of y are those of r plus one, so a simple pole means no solution. Otherwise y = q/h with h = gcd(D, D′), and q is solved from the top of h·q′ + (w′·h − h′)·q = N·h²/D. Each y is checked exactly.
- **Conjugate pairs:** the input is real, so terms come in pairs. Only the representative (F's leading coefficient positive) is solved, and the pair is written as 2·exp(E)·(Re y·cos F − Im y·sin F).
- **When it holds:** d/dx(y·e^w) = (y′ + w′·y)·e^w for every value of the parameters, so the answer holds wherever y's coefficients are defined, even where w′ = 0.
- **No solution:** that holds only for generic parameters, since special values can be elementary. So it is not reported as a proof. For the integrand as given (`param_special_allowed`), the special functions below are tried first; otherwise it is a refusal.
- **Special functions, linear w = α·x + w0 (Ei, or Ci and Si).**
  - The real denominator D splits into linear factors L = p·x + q: Yun's squarefree parts, each linear. Without parameters, a part of higher degree is factored over Q, and every factor must be linear.
  - At each root ρ = −q/p, the Laurent coefficients c_k of r come from the Taylor coefficients of g = r·(x − ρ)^m at ρ (`pq_at` evaluates in K). Moving the poles down by parts gives the residue β = Σ_k c_k·α^(k−1)/(k−1)!.
  - The rest, r − Σ β/(x − ρ), keeps each higher pole, and its simple poles cancel. It goes through the same Risch differential equation, checked exactly.
  - Each pole gives β·e^(w(ρ))·Ei(α·(x − ρ)). For w = e0 + i·(γ·x + f0), the pair is 2·Re(β·e^(w(ρ))·(Ci + i·Si)(γ·(x − ρ))), since Ei(i·t) and Ci(t) + i·Si(t) have the same derivative e^(it)/t.
  - The slopes p and α are recorded as nonzero, so the special values (a = 0, d = 0) are integrated again.
  - Refused: a factor that is not linear (`exp(a*x)/(x^2+1)`), and E and F both linear (Ei of a complex argument).
- **Special functions, quadratic w (erf, erfi, Fresnel).** r must be a polynomial.
  - r = Q′ + w′·Q + c, with Q solved from the top and c checked to be a constant. This gives Q·e^w + c·∫ e^w.
  - After completing the square, w = q·(x + h)² + k. For real q: √π/(2√(−q))·erf(√(−q)·(x + h)) when q < 0, and erfi with √q when q > 0, as a sign split on q.
  - For w = e0 + i·(γ2·x² + γ1·x + γ0): √π/√(2|γ2|)·(2·Re B·C(z) ∓ 2·Im B·S(z)), with B = c·e^(iψ) and z = √(2|γ2|/π)·(x + h). The sign of the S term is split on γ2.
  - Exact square roots are taken where they exist (`root_expr`).
- **Containment.** Only the first entry into the router answers in special functions (a nesting counter in `integrate_params_top`/`_generic`). Substitutions and integration by parts would carry such an answer through their walkers and back in as an integrand. The walkers that rebuild answers take the eight nodes anyway (`EXPR_SPECIAL_CASES`: `paramexpr.c`'s replacement, `paramexpbase.c`'s put-back of ln B, the `--simplify` rules), so `a^x/x` gives Ei(x·ln a).
- **Without parameters**, Risch's proof stands, and `plain_exp_integral` then asks this code for the special-function form. The CLI prints it with the proof as a `note:` line.
- **Checks.** `treediff.c` differentiates any tree, special functions included (and asin .. atanh, and elliptic_f and elliptic_e in φ) (erf(u)′ = 2/√π·e^(−u²)·u′, fresnels(u)′ = sin(π·u²/2)·u′, ...). The test differentiates 60 random answers per seed (Ei with multiple poles and two roots, Si and Ci with shifts, erf and erfi of shifted quadratics, Fresnel) and compares them with the integrand at 6 points each, and it confirms that erfi in place of erf fails.

**Elliptic integrals (`elliptic.c`).** The CLI calls this after a proof (Risch's Trager part, or Chebyshev's) for an integrand with square roots and no functions.
- **The integrand.** `sqf_form` gives Σ c_S·y_S. Only c_∅ and c_full may be nonzero, ρ = y_full is the product of the written roots (each up to a positive rational), and U = ρ² must be a cubic with three distinct rational roots, or a biquadratic C·(x² − p)·(x² − q) with p > q rational and nonzero (Δ a square).
- **Legendre's data** is a rational function w and m, with 4·w·(1 − w)·(1 − m·w)/(w′²·U) = K a positive constant (`radicand_identity`, exact). For a cubic, w = (x − a)/(b − a) on the bounded interval where U > 0. For a biquadratic, by the signs (U > 0 nowhere is refused):
  - C > 0, 0 < q: w = x²/q, m = q/p.
  - C < 0, 0 < q: w = (p − x²)/(p − q), m = (p − q)/p.
  - C < 0, q < 0 < p: w = x²/p, m = p/q.
  - C > 0, q < 0 < p: w = p/x², m = q/p (negative: the amplitude asin(√p/x), shorter than (x² − p)/x²'s asin(√(x² − p)/x) with m = q/(q − p); 1/sqrt(x⁴ − 1) is −F(asin(1/x) | −1)).
  - C > 0, p < 0: w = x²/(x² − q), m = (p − q)/p.
  
  A wrong case would fail the identity and be refused, not answered. φ = asin(s) with s² = w, even powers of x taken out of w (s = x/√q, √(x² − p)/x, x/√(x² + 2)).
- **Complex roots in x² (the atan form).** A + B·x² + C·x⁴ with B² < 4AC, A, C > 0 and C/A a rational square, so q² = √(C/A) is rational. With φ = 2·atan(q·x), m = 1/2 − B·q²/(4C) and w = sin²φ = 4q²x²/(1 + q²x²)²:
  - 1 − m·w = U/(A·(1 + q²x²)²), checked exactly. So F′ = 2q·√A/√U on the whole line, with no R; the sign of ρ is read at x = 0.
  - The kinds are 1, g = 1 − m·w, x, and two third kinds whose poles reduce: (U − x·U′/2)/(U ± c²x²) with U + c²x² = A·(1 + q²x²)² (c² = 2Aq² − B) and U − c′²x² = A·(1 − q²x²)² (c′² = 2Aq² + B).
  - These are the derivatives over ρ of atan(c·x/ρ)/c and atanh(c′·x/ρ)/c′, and give Rubi's ArcTan terms (`x^2/((1 + x^2)*sqrt(1 + x^4))`).
  - `expr_eval` takes F and E past |φ| = π/2 by F(φ + kπ) = F(φ) + 2k·K(m), since 2·atan(q·x) runs over (−π, π).
  - In Rubi's suite: 66 more solved (7,433), all within twice Rubi's size, with a median ratio of 0.44.
- **C/A not a square (`quartic_q`).** Then q² is irrational, and so are w and m. The same form holds for B > 0 with real roots in x² (all negative), since U > 0 on the line and 1 − m·w = U/(A·(1 + q²x²)²) is an identity in k = B/√(AC). The reduction stays over Q with the kinds 1, x² and x, and the two that are not elementary are put back with n = A·C, σ the sign of ρ at 0:
  - ∫ 1/ρ = σ·F/(2·n^(1/4)), from F′ = 2q·√A/√U and q·√A = n^(1/4).
  - ∫ x²/ρ = x·ρ/(C·x² + √n) + σ·n^(1/4)·(F − 2E)/(2C). This comes from d/dx (x·ρ/(1 + q²x²)) = A·(q²x² − 1)/ρ + 2U/((1 + q²x²)²·ρ), whose last term is σ·(√A/q)·E′, and A·q²·(1 + q²x²) = √n + C·x².
  - m = 1/2 − B·√n/(4n), φ = 2·atan((C/A)^(1/4)·x); the constants are `surd.c` monomials (`6^(3/4)`, `24^(1/4)`).
  - These two identities hold for every A, B, C, so they are not re-checked per integrand; the reduction is, exactly. The tests differentiate the answers (C/A = 3), and `crosscheck_elliptic.py` checks them at 25 digits.
  - The third kinds at x² = ∓1/q² have irrational poles here and are not tried.
- **One rational root (`elliptic_in_root`).** A cubic U = (x − r)·Q with Q of negative discriminant is real only where L = ±(x − r) > 0 (the sign making Q·(U/L) > 0), and there ρ = σ·√L·√(U/L), σ read at L = 1. With x = (u² − b)/a (L = a·x + b, the written factor kept primitive), dx = (2u/a)·du gives σ·(2/a)·u²·B(X(u))·√(Q(X(u))): an even quartic positive on the line, so the form above. The answer goes back with u^(2k) = L^k: each fraction as A/D + (B/D)·√L, reduced, and roots of multiples of Q written over its primitive part (√(605x² + 242) = 11·√(5x² + 2)). Then `sqrt_agrees` checks it, fail closed. This covers √x beside a + b·x², √(linear) beside a positive quadratic and binomials x³ + c³ with c rational (`1/sqrt(x^3+1)`). In Rubi's suite: 66 more solved without parameters (7,564) and 501 with them specialized (36,824), at a median of about 0.4 of Rubi's size.
  - In Rubi's suite: 65 more solved (7,498), all within twice Rubi's size, with a median ratio of 0.44; the 793 elliptic answers at a median of 0.63.
- **Binomials with irrational roots (`elliptic_scaled`).** For U = a + b·xⁿ, n = 3 or 4, with |a/b| not an n-th power, x = k·t with kⁿ = |a/b| gives U(k·t) = a·(1 ± tⁿ), whose roots are rational, so the routes above apply in t. The constant k is irrational, so the integrand is split by exponent classes mod n to stay over Q:
  - B = N/D with D's exponents all ≡ j (mod n) (x^j·D̃(xⁿ); otherwise refused). An exponent e ≡ r carries k^e = k^r·(kⁿ)^((e − r)/n), so N(k·t) = Σ_r k^r·N_r(t) and D(k·t) = k^j·D_t(t), all over Q.
  - B·ρ·dx = Σ_r k^(r − j + 1)·σ·(N_r/D_t)·√(U(k·t)) dt, with σ the sign of ρ/√U where the integrand is real. Each class is integrated by `integrate_elliptic` in t, or, when that refuses, by `integrate_sqrt`: a class in Chebyshev's elementary cases, such as 1/(t·√(1 + t³)), is a log. Binomials are scaled after any refusal of the direct path, not only an unhandled radicand, so a + b·x⁴ with odd powers and poles at 0 splits too.
  - Each t-answer is folded first (`surdfold.c`): √(t + 1)·√(t² − t + 1) becomes √(t³ + 1), so the algebraic part comes back as a multiple of √(a + b·x³), as Rubi writes it.
  - Then t = x/k: a polynomial in one class r is k^(−r)·p_r(x), otherwise one exact monomial per term; a fraction whose denominator is one class j is k^j·num(x/k)/den_j(x).
  - The sum is folded again and checked by `sqrt_agrees`, fail closed.
  - In Rubi's suite: 5 more solved without parameters (7,569) and 254 with them specialized (37,078); the 200 new elliptic answers at a median of 0.36 of Rubi's size.
- **Square factors (`elliptic_square_part`).** When U = h²·V with h not constant (Yun), ρ = ε·h·√V with ε = ±1 on each interval where ρ is real. ∫ B·h·√V goes through `integrate_elliptic` again (V square-free), the rational part apart.
  - ε is read exactly at sample points of U's square-free part (`uniform_sign`; the isolation needs simple roots, so not U itself). The same sign everywhere: G or −G.
  - Otherwise term by term: a term whose square-root factors multiply to r·√V, also as values where ρ is real (√(−x)·√(x + 1) is −√(−x² − x) for x < −1, so their quotient's sign is checked the same way), becomes r·ρ/h with h taken into a polynomial factor or divisor; any other term is multiplied by ρ/(h·√V).
  - `sqrt_agrees` checks the sum, fail closed. Of the 126 misses with a square factor in Rubi's suite (all with parameters specialized), 116 are answered, all within twice Rubi's size at a median of 0.34 (37,196 solved); the other 10 leave a quartic x·(a + b·x³) with two rational roots.
- **Quartics with a rational root (`elliptic_root_shift`).** U(r + 1/s) = C(s)/s⁴ with C a cubic, so √U = √C/s² and B·√U·dx = −B(r + 1/s)·√C(s)/s⁴ ds, integrated over Q by the cubic routes (three rational roots, one, or a binomial scaled; `class_integral`, so an elementary piece is a log).
  - s = 1/(x − r) goes back by `back_in_x`, a walker over the node types elliptic answers hold that refuses any other: fractions p(s)/q(s) reduced in x; √P(s) = √(P̃(x)/(x − r)^k) written √P̃/(x − r)^(k/2) when k/2 is even (√C(s) = √U/(x − r)², no sign to read), else kept as the root of the fraction, which is exact on both sides of r.
  - ρ/√U is then put back as for a square factor (h = 1), and each elliptic term's x-dependent factor K, when K² is a rational constant and K one sign wherever ρ is real, becomes ±√(K²) (`fold_term_constant`).
  - `surdfold.c` now multiplies a product's polynomial and fraction factors into one reduced fraction, and writes k·1/D as k/D.
  - In Rubi's suite: all 81 misses with a quartic radicand and a rational root are answered, 80 within twice Rubi's size at a median of 0.41. With four rational roots, x/ρ stays a proof (the third kind, Mazur).
- **Cube and fourth roots (`radicalbase.c`, tried first by `integrate_elliptic`).** One base B with exponents of denominator 3, 4 or 6 (N their lcm, at most 6):
  - B linear (a·x + b): w = B^(1/N), x = (w^N − b)/a, dx = (N/a)·w^(N − 1) dw. The tree is rebuilt in w (`in_w`: B^k as w^(N·k) when whole, other polynomials composed with x(w), square roots kept, any other node refused), integrated by `integrate_elliptic` or `integrate_sqrt`, and put back with w^k = B^(k div N)·B^((k mod N)/N) through `expr_map_fractions`; a square root of a polynomial in w^N comes back as the root of a polynomial in x. w > 0 covers every x where the integrand is real, so there is no sign to read.
  - B in x²: f = h0(x²) + x·h1(x²) (`in_u`, the parts carried through sums, products, quotients by one parity and powers of even bases; rational subtrees canonicalized first so their parity is read whole). ∫ x·h1(x²) = ½·G(x²) exactly; ∫ h0(x²) = sign(x)·½·∫ h0(u)/√u du at u = x², the sign taken into a term's odd power of |x| ((c·x^(2j))^q with 2j·q odd: c^q·x^(2jq); also inside the odd functions asin, atan, F, E and Π of an amplitude, so sign(x)·F(asin(|x|·h)) = F(asin(x·h))), the other terms under one x/√(x²), √(c²·x^(4j)) written c·x^(2j). Bases in x⁴ recurse.
  - B quadratic: x = t − c1/(2·c2) makes it even.
  - Two linear bases (`two_base_route`): f read as R(x)·B1^α1·B2^α2 (`product_form`: R rational, proportional bases merged with c^α as a constant), α1 + α2 = n + 1/2. t⁴ = B2/B1 gives x = (c1·t⁴ − c2)/(a2 − a1·t⁴) and B1(x(t)) = E/q(t) with q a binomial quartic, so B1^α1·B2^α2 = (E/q)^n·√(E·q)/(sgn E·q)·t^(4·α2), and f·dx is rational times √(E·q): the biquadratic routes. Back with t^k = T^(k div 4)·T^((k mod 4)/4), T^(r/4) written (c2/c1)^(r/4)·B̂2^(r/4)/B̂1^(r/4) (B̂ = B/content), and √(n/d) as √|n|/√(±d).
  - Two bases that are not a half-integer pair but have α2 − α1 whole (two cube roots, p ≡ q mod 3) are joined: R·B2^(α2 − α1)·(B1·B2)^α1, one quadratic base (`joined_bases`), tried only after the half-integer route. A denominator of both parities in u = x² is made even by its conjugate b0 − x·b1.
  - Cube roots in Rubi's suite: 165 of the 285 misses with Elliptic answers, all within twice Rubi's size at a median of 0.32; the rest are poles beside a cube root of a quadratic (the third kind) and cube roots beside sixth ones.
  - In u = x², a fractional power of an odd base (c·x)^q is ((c·x)²)^(q/2) = (c²·u)^(q/2), exact where c·x > 0; such a factor (c > 0) makes the integrand real for x > 0 only, so the even part skips the sign and writes (c·x^(2j))^q as c^q·x^(2jq) (`positive_x_powers`).
  - `sqrt_agrees` checks the result, fail closed. In Rubi's suite: 240 of the 427 fourth-root misses with Elliptic answers at first (7,640 and 37,489 solved, a median of 0.77 of Rubi's size, 230 within twice), 396 with two bases; the rest are radicands negative everywhere and two bases beside a third root.
- **Chebyshev's reduction (`binomreduce.c`, around every `integrate_elliptic`).** An integrand c·x^m·(a + b·x^n)^p (m whole, p not, read through products, quotients, powers and negations, rational subtrees canonicalized) is also written G + c0·∫ x^m0·B^p0 for the six members m0 ∈ {r, r − n} (r = m mod n), p0 ∈ {p̄, p̄ − 1, p̄ − 2} (p̄ = p mod 1) of its class: G = x^(m0+1)·Q(xⁿ)·B^e, e = min(p, p0) + 1, and G′ + c0·x^m0·B^p0 = c·x^m·B^p divided by x^m0·B^(e−1) is a polynomial identity in X = xⁿ, one square system for Q's coefficients and c0 (`linsys_solve`, unique or skipped). The class is one-dimensional modulo derivatives (xⁿ's roots of unity act on it), so one member suffices. Each member is integrated by the elliptic routes (not reduced again), G written R(x)·B^q with q the shorter of e's two fractional parts, and the shortest whole kept when shorter than the direct answer, checked by `sqrt_agrees`. Rubi reduces the same way: ∫ x²·(1 + x⁴)^(3/4) = (x⁷/6 + 5x³/12)/(1 + x⁴)^(1/4) − ¼·(E − F)(asin(x/(1 + x⁴)^(1/4)) | −1); the direct route's algebraic part held (x⁴)^(3/4)/(√(x⁶ + x²)·(x⁴ + 1)^(3/4)), and with letters four times that.  In Rubi's tables 677 elliptic answers shorter, none longer: symbolic ones over twice Rubi's size 89 → 78 of 2,144 (median 1.03 → 0.99), specialized 58 → 54 of 4,970; the x⁴ family with letters (x²·(a + b·x⁴)^(3/4) and its siblings) from 3.4–3.9× to 1.6–2.2×.
- **Roots of sin and cos (`integrate_trig_elliptic`, sqrttrig.c; from the CLI after the square-root and trig paths refuse or prove).** Every sin/cos argument an integer multiple m·A of one linear A = c + d·x (the finer one kept; x anywhere else refuses): sin and cos of m·A are rational in t = tan(A/2) (`half_angle_value`), dx = 2/(d·(1 + t²)) dt, the integral in t by `integrate_elliptic`, and t = sin(A/2)/cos(A/2) back. The algebraic terms are then written in sin A, cos A and the integrand's own roots (`trigroots.c`): in t they are q_i(t)·ρ(t), ρ the product of the roots of t's radicands, and the integrand's roots sqrt(g_j(A)) are sqrt(g_j(t)) there, so k = ρ/Π sqrt(g_j(t)) is rational up to sign when k² (exact in Q(t)) is a square (`mv_sqrt`). S = ±k·Σ q_i goes to sin and cos through `answertrig.c`'s `half_angle_rational` (the same algebra as --simplify's half-angle rule), its odd part sin A·Q(cos A) written instead as tan(A/2)·Q·(1 + cos A) or (1 − cos A)·Q/tan(A/2) when shorter (sin A = tan(A/2)·(1 + cos A)), and the sign that passes both checks is kept when the leaf count is smaller (terms rational in t go back the same way, summed apart from the root terms; an atan or ln is put back as written, atan(tan(u)) as u, which is continuous where atan(tan) jumps; constants are dropped): ∫ sqrt(cos x) is 2·tan(x/2)·sqrt(cos x) − 2F + 2E, not 2·sin(x/2)·sqrt(1 − tan²(x/2))·sqrt(1 + tan²(x/2))/(cos(x/2)·(1 + tan²(x/2))). The term in tan(x/2)·sqrt(cos x) stays: it belongs to the amplitude asin(tan(x/2)), real on every period where cos x ≥ 0, where Rubi's E(x/2 | 2) is real on one period only. Checked by `sqrt_agrees` and at A = (2k + 1)·π/8 over two periods, where every point at which f is real must be one where F was compared: an amplitude off the real line is not evaluated, and would otherwise hide a wrong interval.
  - That gap was also in the direct elliptic path for roots of quotients: √(N/D) split as √N/√D is wrong where both are negative, and the answer there has a complex amplitude, so the fixed-point check skipped it (`sqrt(3*(1+x^2)/(1-x^2))/sqrt(4*x/(1+x^2))` for x < −1). `integrate_elliptic` now checks every answer, the direct path's too, by `sqrt_agrees`, and at each sample point where f is real only through an imaginary root of a quotient the answer must have been compared (`checked_at_imaginary_quotients`): where its amplitude leaves the real line it cannot be evaluated, so it is refused. This costs one problem without parameters that was right (`sqrt(-1 + 1/x)*sqrt(1/x)*sqrt(x)/sqrt(1 + x)`, 7,653 solved); evaluating F and E at complex amplitudes would recover it.
  - In Rubi's suite (a sample of 400 of the 3,366 trig misses with Elliptic answers): 259 answered, 0 wrong, a median of 0.78 of Rubi's size; refused mostly √(a + b·sin) with irrational roots of the half-angle quadratic.
- **The third kind (`EXPR_ELLIPTIC_PI`, elliptic.c).** `elliptic_pi(n, phi, m)` = ∫_0^φ dθ/((1 − n·sin²θ)·√(1 − m·sin²θ)), SymPy's argument order; evaluated by Carlson's Π = sin φ·R_F(c², Δ², 1) + (n/3)·sin³φ·R_J(c², Δ², 1, 1 − n·sin²φ) for |φ| <= π/2, with R_J for a negative last argument by Carlson's principal-value transformation (a pole inside the interval, n > 1); differentiated by `treediff.c` as φ'/((1 − n·sin²φ)·√(1 − m·sin²φ)).
  - In the reduction each factor d of D off U's roots on which the Legendre variable w is a constant c (`w_on_factor`: w's numerator and denominator proportional mod d; a rational pole, or a rational x² for even w) adds the kind 1/(1 − n·w), n = 1/c (c ≠ 0, n ≠ 1, m: not a branch point), up to 4; the same R as F and E multiplies Π, since Π' = F'/(1 − n·w). The identity is checked exactly as before, and the answer by `sqrt_agrees`. Through t = tan(A/2) the poles of sin and cos land at rational t² for the biquadratic of √cos.
  - Not for `quartic_q` (w irrational) or when w is not constant on a pole's factor; those stay the proof.
  - In Rubi's suite: 131 of the 452 non-trig misses with EllipticPi answers and about 45% of the trig ones (a sample of 400), at medians of 0.39 and 0.36 of Rubi's size.
- **`surdfold.c`.** It multiplies the constant factors of each product into one `surd.c` monomial, using c·N^(1/D) as the common form. It also joins like terms of a sum by their printed body, distributes a one-monomial constant over a sum, and moves a rational into a lone polynomial factor. It joins √A·√B to √(A·B) when one of them is positive on the whole line, which holds on the same side as the other. `surd.c` prints a radical of several primes as their product when each prime's root is smaller: 20155392^(1/12) becomes 2^(5/6)·3^(3/4).
- **Also after "unsupported".** The CLI tries this code after a refusal that is not a proof too, for algebraic integrands. This covers an odd term beside an elliptic part, which Trager refuses rather than proves.
- **Kinds.** The reduction is now N/(D·ρ) = (P/W·ρ)′ + Σ c_i·K_i/ρ with K = 1 and g = 1 − m·w (a rational function), plus x for a biquadratic. That last one is elementary through u = x², and is integrated by `integrate_sqrt`. One system multiplied through by den(g); W also holds den(g)'s poles.
- **R's sign.** R is ±√K on each interval where the integrand is real. Its sign there is found exactly: each factor at a rational point inside the interval (between the isolated real roots of U) is a power of i, with √ of a negative rational being i. When the sign is the same on every interval where ρ is real, R is replaced by that constant σ·√K, as Rubi writes it (`elliptic_e(asin(x), -1)` for `(1+x^2)/sqrt(1-x^4)`).
- **The reduction.** B·ρ = N/(D·ρ) with N = num(B)·U. N/(D·ρ) = (P/W·ρ)′ + (α + β·x)/ρ, where W holds D's factors that divide U to their power and the others to one less. This is one linear system for P's coefficients, α and β (`linsys_solve`), and the identity 2·N·W² = D·(2·(P′W − PW′)·U + P·U′·W) + 2·D·W²·(α + β·x) is re-checked exactly. No solution means a simple pole off the branch points (the third kind): the proof is kept.
- **Legendre.** k > 0 takes the interval (e3, e2), k < 0 takes (e2, e1); a, b are its ends and c the third root. Then w = (x − a)/(b − a), m = (b − a)/(c − a) and φ = asin(√w), so that F′ = w′/(2√w·√(1 − w)·√(1 − m·w)) and E′ = F′·(1 − m·w). With R = 2·(b − a)·√w·√(1 − w)·√(1 − m·w)/ρ, R·F′ = 1/ρ and R·E′ = (1 − m·w)/ρ hold identically, on any branch. R² = 4/(k·(c − a)) is checked to be a positive constant (`radicand_identity`), so R is locally constant and d/dx (R·F) = R·F′ wherever the integrand is real and φ is too. Past (a, b), asin(√w) is on its cut and F complex, its derivative there a matter of convention (with asin's standard branch it is −f on the half-line past c). So the interval is chosen: the half-line past c, with w = (c − a)/(x − a) and the same m, when the written roots are real only there (`prefers_half_line`; through x = r + 1/s, the image of such a point, `interval_hint`), and biquadratics with C > 0, 0 < q < p take w = p/x² for x² > p the same way. Every elliptic answer must be real at a point where f and every written root are (`covers_principal_domain`). `tools/audit_branches.py` found 723 of 6,026 answers of the Rubi runs wrong past their own interval, 237 of them where every root is real (`1/(sqrt(1+x)*sqrt(2+x)*sqrt(3+x))` was right on (−3, −2) only, not x > −1); Rubi's own answers fail the same way on 342 of the 424 intervals reached only through imaginary roots. R is built from ρ, not √U: where two written radicands are negative, the integrand is −1/√U. Then ∫ (α + β·x)/ρ = R·(A·F + B·E) with B = −β·(c − a) and A = α + β·c (`kinds_identity` checks A + B·(1 − m·w) ≡ α + β·x).
- **Short forms.** A written √U_i = √(c·ℓ) with c > 0, for ℓ one of w, 1 − w, 1 − m·w, cancels √ℓ to 1/√c exactly. What R cancels to is folded into κ·√s (s squarefree) and multiplied into the coefficients of F and E. (Size figures are in the Rubi bullet below.)
- **Evaluation.** `expr_eval` evaluates F and E for |φ| ≤ π/2 through Carlson's R_F and R_D (duplication, to double precision), which the tests use on the principal interval.
- **Checks.**
  - `test_prop_elliptic`: random cubics with distinct integer roots, written joined or apart, with numerators up to x², poles at branch points and mixed half-integer powers. Each answer is differentiated and compared on its principal interval, and its negative must fail.
  - `tools/crosscheck_elliptic.py`: SymPy's derivative at 25 digits on every interval where the integrand is real. Over 180 answers and about 4,960 points, 0 are wrong.
- **Rubi's suite, without parameters:** 662 more solved (7,367): every cubic with three rational roots (481) and every real biquadratic with rational roots in x² (181) whose answer Rubi gives in F and E. Six of the latter are real nowhere, and refused. Of the 662, 653 are within twice Rubi's leaf count, with a median ratio of 0.66. Those that need EllipticPi keep their proofs.

**ln (`paramlog.c`).** One argument u in K(x); f = Σ a_k·θ^k with θ = ln(u). By Liouville, ∫ f = Σ_{k=1}^{n+1} b_k·θ^k + ∫ (a_0 − b_1·η), where η = u′/u and a_k = b_k′ + (k+1)·b_{k+1}·η.
- **The levels**, from the top, are limited integrations (`limited_integral` in `paramint.c`). The rational part R of ∫ g comes from the decomposition, and g − R′ must be d·η with d free of x. That d fixes the constant of the level above: b_{k+1} = R_{k+1} + d/(k+1).
- **The last level** is a rational integral with its cases.
- **Checks:** the levels are checked exactly.
- **A log of something free of x** is a constant: θ^k times ∫ a_k.
- **Printing:** θ is printed as ln of u in canonical form.
- **When the log part is not d·η,** ∫ ln(x)/(a + b*x) for example, it is a refusal for generic parameters, as above.

**Functions in denominators (`paramsubst.c`).** When the sum route refuses (a division by a sum with exp, sin or cos), and every exp/sin/cos argument is an integer multiple of one H = g·(p + q·x) with x nowhere else, a substitution makes the integrand a rational function of t over K:
- **exp:** t = exp(H).
- **sin, cos, unchanged by H → H + π:** t = tan(H). The cosine is carried as a spare parameter letter z = cos H, so sin(nH) and cos(nH) come from (1 + i·t)^n·z^n. The integrand must be even in z, and then z² = 1/(1 + t²).
- **sin, cos otherwise:** t = tan(H/2), with (1 + i·t)^(2n)/(1 + t²)^n.
- **First, for sin and cos without roots, the derivative dividing:** an integrand odd in sin H or cos H is R(u)·du for u = cos H or sin H (`odd_in_u`, Rubi's rule), a rational integral of half the degree in tan(H/2). Both u are tried when both apply (sin·cos) and the t route as well, and the answer whose largest case is shortest is kept. In putting u back, a rational subtree or log argument with a factor u² − 1 has it written −sin² H (u = cos H) or −cos² H (u = sin H): `1/cos(f*x)*(1-2/cos(f*x)^2)` is `-sin(f*x) / (f * cos(f*x)^2)`, `cos(x)/(a^2 - b^2*sin(x)^2)` two logs of b·sin x ± a (400 leaves through tan(x/2), Rubi's atanh 15), `1/tan(a+b*x)` ln|sin|/b. Other subtrees keep the integrator's factored form. In Rubi's suite with letters 1,488 answers shorter, 718 of them now within twice Rubi's size (78% → 80% of the table, median 1.36 → 1.31), 0 wrong. Without letters the CLI's sin/cos path asks the same route (`integrate_trig_odd_in_u`, over Q) and keeps its answer when shorter than Risch's in tan(x/2): 143 plain and 1,077 specialized answers shorter, none longer.

Then:
- **dx/dt** is 1/(t·g·q), 1/((1 + t²)·g·q) or 2/((1 + t²)·g·q).
- **Factor hints:** the images in t of the input's divisors, and 1 + t², are attached to the integrand so that the rational integrator splits along them.
- **Integration:** the rational integral in t (no special values: the caller computes them on the original integrand) has t put back as exp(H), tan(H) or tan(H/2) (`param_subst_x`).
- **Tidying:** ln(exp(u)) and atan(tan(u)) are written as u. Both are antiderivatives, differing by a piecewise constant, and u is continuous.
- **Validity:** like the univariate tan answers, an answer holds between the poles of tan.

**Roots of a linear expression (`paramroot.c`).** When every root (`sqrt`, or a power with a fractional exponent) is a power of one linear L = p + q·x, the substitution is u = L^(1/N), with N the lcm of the exponents' denominators (at most 12).
- **The change of variable:** x = (u^N − p)/q and dx = (N/q)·u^(N−1) du. In the tree, roots become u^(k·N), and x elsewhere, inside exp/sin/cos/ln arguments too, becomes X(u). So the whole parameter integrator applies in u, and `sin(a + b*sqrt(x))` is sin(a + b·u).
- **Putting u back:** u becomes L^(1/N), with u^k written as L^⌊k/N⌋·(L^(1/N))^(k mod N).
- **Square roots:** each fraction n(u)/d(u) is written A + B·sqrt(L), with A and B rational in x, by multiplying with d(−u) and setting u² = L in the even parts.
- **When it holds:** wherever L ≥ 0, or for every L when N is odd, since there the substitution is a bijection.
- **Test fix:** the property test skips points where the integrand is not finite. `pow` returns NaN for a negative base without an error, while `sqrt` in the answer reports one.
- **Outer roots:** a root whose base has roots in it, such as sqrt(a + b·x^(1/3)) or (c·(a + b·x)^(2/3))^(3/2), is not one of the powers of L. It is kept as a root, with its base rewritten in u, and only the roots inside it count towards L and N. After the substitution it is a root of a polynomial in u, sqrt(a + b·u), for the rest of the integrator. Putting u back folds powers of u inside the kept roots as well.

**Inverse functions by parts (`paraminv.c`).** For f = A + B·F(g) with F one of asin, acos, atan, asinh, acosh, atanh (the same node may be written several times), the node is replaced by a spare letter p. Then f must read as a fraction linear in p, which gives A, B and g in K(x). G = ∫ B must be one case and a fraction (no ln or atan), and then ∫ f = G·F(g) + ∫ (A − G·F'(g)):
- **atan and atanh:** F' = g'/(1 ± g²) makes the rest rational. For atanh, 1 − g² is written (1 − g)·(1 + g), so the rational integrator's factor hints split it.
- **asin, acos and asinh:** F' is g'/sqrt(1 − g²) (negated for acos) or g'/sqrt(g² + 1), one square root of a quadratic when g is linear.
- **acosh:** F' is g'/sqrt(g² − 1). That equals the textbook g'/(sqrt(g − 1)·sqrt(g + 1)) on its whole real domain g ≥ 1.

The rest goes through the router, so its cases and conditions are the answer's, with G's conditions added. F(g) is written from g's reduced form and dropped when g = 0 and F(0) = 0.

**Powers of inverse functions (`paraminvsub.c`).** When by parts declines, asin, acos, asinh and acosh of a linear L = a + b·x go through u = F(L). L becomes sin, cos, sinh or cosh of u. sqrt(R), with R = 1 − L², 1 + L² or L² − 1, becomes cos, sin, cosh or sinh of u, each nonnegative on F's range, and dx = ±sqrt(R)/b du (− for acos):
- **The integrand:** F(L) is replaced by a spare letter p, and f·sqrt(R) is written A + B·sqrt(R) over K(x, p). The root's negative powers therefore cancel against dx: `asin(c*x)^2/sqrt(1-c^2*x^2)` is u²/c, not u²·cos u/(c·cos u), which the exp path would refuse. Then x = (s(u) − a)/b and p = u, with sinh and cosh written through exp(±u).
- **The integral in u:** it goes to the router, which takes it down the exp/sin/cos path (`paramexp.c`).
- **Back:** sin(k·u) and cos(k·u) come from (cos u + i·sin u)^k, and exp(k·u) from (L + sqrt(R))^k, where exp(−u) = 1/(L + sqrt(R)). All are pairs over sqrt(R).
- **The answer collected:** the answer is mapped to a pair over K(x, w), with w standing for u, and printed as Σ_j (A_j + B_j·sqrt(R))·F^j from the highest power down. Answers with ln or atan go back term by term instead.
- **atan:** L = tan u, R = 1 + L² = 1/cos² u, sqrt(R) = 1/cos u > 0 on (−π/2, π/2), dx = R/b du. With f·sqrt(R) = A + B·sqrt(R), f·dx = (A·sqrt(R) + B·R)/b, each part read in L as P(L)/(1 + L²)^m and written Σ P_k·sin^k u·cos^(2m − k − ε) u (ε = 1 for the root part): a polynomial in sin and cos for the exp path, or declined when a power of cos would be negative (atan(x)² needs polylogarithms). Back, cos u = sqrt(R)/R and sin u = L·sqrt(R)/R.
- **exp(c·F(L)) factors** (c in K, a letter too: exp(n·atan(a·x))) are taken out of the product, the rest substituted as above, and exp(c·u) multiplied back in u; an exp(c·u) that is not a pair over sqrt(R) goes back as exp(c·F(L)). Not for acosh (below).

**exp of inverse functions and proportional radicands (`paraminv.c`, `paramratio.c`).** exp(k·F(L)) with k an integer is written algebraically before anything else, then routed like any root integrand:
- **atanh:** ((1 + L)/(1 − L))^(k/2). For odd k and L a polynomial, the odd half is sqrt(1 − L²)/(1 − L), since 1 − L > 0 on the domain. For other L (1/(a·x)) it is sqrt(1 + L)/sqrt(1 − L), exactly exp(atanh L) under principal branches (atanh L = (Log(1 + L) − Log(1 − L))/2), normalized by `paramsqfree.c`; sqrt((1 + L)/(1 − L)) differs across the cut where the integrand is still real (the judge caught 121 rows).
- **asinh:** (L + sqrt(L² + 1))^k for any rational L; for k < 0 the conjugate (sqrt(L² + 1) − L)^|k|.
- **acosh:** (L + sqrt(L − 1)·sqrt(L + 1))^k, written with the two roots apart. With principal branches that is exactly exp(acosh L): for L ≤ −1 both roots are imaginary and their product is −sqrt(L² − 1), where the integrand is still real (the judge had caught L + sqrt(L² − 1), with one root, wrong there). For k < 0 the conjugate (L − sqrt(L − 1)·sqrt(L + 1))^|k|, since the roots' product squared is L² − 1. L may be rational (1/(a·x)).
- **Sums distributed:** when the rewritten integrand refuses as a whole, products, quotients and powers up to 4 are distributed over the sums the rewriting made (`distributed`), so x^3·(L + r) goes term by term. The undistributed form is tried first, because products such as sqrt(1 + L)/sqrt(1 − L)·(c − a·c·x)^4 need to stay whole.
- **Benchmark (targeted judge, 489 refused and 1,980 solved rows with exp of an inverse hyperbolic function):** 94 newly solved, 0 wrong, earlier answers unchanged.

A root of κ·Q, with κ in K, beside Q is merged when it is a factor of a product. The rewritten integrand has sqrt(Q) in its place, and the answer is multiplied by (sqrt(κQ)/sqrt(Q))^e, which is locally constant, with e the effective exponent as for half-angle squares. The router merges onto the radicand with the fewest letters. The u = F(L) substitution merges onto F's R first, so (d − c²d·x²)^(k/2) cofactors fit.

**Several square roots normalized (`paramsqfree.c`).** When every square root of f is a factor of the product, each one is rewritten as follows:
1. sqrt(N/D) = ρ·sqrt(N·D)/D.
2. N·D = s²·r, by Yun's decomposition over K[x], with r keeping N·D's content and sign. Taking the content out made (1 + x)(1 − x) into x² − 1, which is negative exactly where f is real.
3. The odd-exponent parts r are multiplied, and the product is split again into s_T²·r_T.

With deg r_T ≤ 2 and something changed, f = ratio·g, where g has the roots written as s^e/D^e·r^((e − ε)/2)·s_T·sqrt(r_T). The ratio is (roots as written)/(replacement), and its square is a constant. A constant r_T goes into the ratio.

**Keys without letters' squares (`paramcase.c`).** A sign key s²·k has k's sign wherever s ≠ 0, so when every factor of s shares a factor with a recorded condition, the key is k: in `answer_cases` (two keys a⁴·c and a²·c then count once against the limit of 3) and in `merge_equal_cases`, before the impossible cases are found. Keys from Euler's own split (a⁴·c, the sign of α) and from the integral in t (a²·c) were apart: `exp(atanh(a*x))/sqrt(c - c/(a*x))` had four cases, two of them impossible (a²·c < 0 and −c < 0), and now has c < 0 and c > 0.

**Impossible cases (`paramcase.c`).** `consistent_signs` drops a case whose signs no values satisfy: one key both positive and negative, a key and its negative with the same sign (b > 0 and −b > 0, which keys substituted at a special value produce), or a number with the wrong sign; a number with the right sign is dropped from the signs.

**Special values where the integrand is undefined (`paramint.c`).** `add_special` substitutes the value and skips it when the integrand then surely divides by zero (`surely_undefined`: a divisor that is surely zero, zero to a negative power, ln(0); `surely_zero` reads fractions, roots and positive powers of them, and products). Before, sqrt(d + e·x)/sqrt(c·(d² − e²x²)) at d = e = 0 printed sqrt(0)/sqrt(0)·x.

**The ratio, written through the roots.** ratio·sqrt(r_T) is (roots as written)/ρ, ρ the replacement's rational part. So a term of the answer with sqrt(r_T) (or an odd power of it) as a factor takes the roots in its place, and only the other terms (logs, atans) keep the ratio, printed as roots/sqrt(r_T) (`times_ratio`). The roots are folded first (`folded_roots`): equal bases joined, roots of 1 dropped, and each base's powers in 1/ρ taken into its root, sqrt(B)^e·B^k = sqrt(B)^(e + 2k), for polynomial bases and for N/D bases when N^k and D^k divide together. These identities hold for principal square roots everywhere they are defined (B/sqrt(B) = sqrt(B) for every B ≠ 0). `sqrt(c+d*x)/sqrt(a+b*x)` went from `sqrt(d*x + c) * 1/(sqrt(b*x + a)) / (1 / (b*x + a) * sqrt(Q)) * (1/b * sqrt(Q) + ...)` to `1/b * sqrt(d*x + c) * sqrt(b*x + a) + ...`.

It is declined when r_T has an x-term and f writes a quadratic divisor with parameters. After the shift that divisor is not even, and Euler's substitution meets a quartic. A first version also declined quadratic multipliers, which cost 93 solves.

The targeted judge found 1 wrong answer, which was the printer: `/ (1) / (x)` for division by a rational function. It also found 8 timeouts, the quartic case. While testing at b = 0, the linear path turned out to lack b ≠ 0 (`slope_condition` in `paramroot.c`). The benchmark's values never set b = 0.

**The reduction's rational part.** After the reduction to simple poles (`paramquadred.c`), the rational part a is integrated apart from V/(D*·sqrt(Q)) and the two are joined, when one is a single case. Through Euler's substitution, a polynomial a had become powers of 11 in t, and double-precision checks then lost to cancellation.

**Letters' squares in E1's root.** For α = m²·v with m in the letters (`pq_square_part`), the new letter is s = sqrt(v), assumed positive, and the root m·s: Euler's t = y + m·s·x holds for either sign of the root, and s > 0 keeps every sign decided in t right. The letter's square is then v (`letter_value`) wherever it is reduced or put back. `1/(sqrt(a+b*x)*sqrt(-a*d+b*d*x))` writes `b * sqrt(d) * x` where it wrote `sqrt(b^2*d) * x`. E2 keeps the plain letter: its asin form needs a positive root (below). E2's atan(κ·t/sqrt(R)) or atan(κ·t/(s·sqrt(R))) is matched for any κ with R/κ² = −α, and sqrt(R)/sqrt(γ) folds to a number when R/γ is a rational square: `asin(a * x)` for `sqrt(c - a^2*c*x^2)`, where it was `asin(sqrt(a^2*c) * x / sqrt(c))`.

**asin forms and the sign of sqrt(γ).** E2's atan(t/r), with r² = −α, becomes −½·asin(r·x/sqrt(γ)). This holds for either sign of r, because asin is odd. It needs sqrt(γ) > 0, though: with t = (y − r_γ)/x, tan(−½·asin(s)) = t/r_c only when r_γ > 0. So the rewrite is used only when the root of γ is the new letter (assumed positive) or a positive number. For γ = a², the root a may be negative, and the benchmark found 21 wrong answers before the check was added. The property test's radicand `(a^2-b^2*x^2)` now fails on 4 of 6 seeds without it.

**Half-angle squares (`paramhalf.c`).** A root base B is matched by replacing its one trig function T(θ) with a spare letter τ and comparing coefficients over K. It must be κ·(1 ± τ) or κ·(1 − τ²), which is a constant times w²:

| B | w |
|---|---|
| κ·(1 + cos θ) | cos(θ/2) |
| κ·(1 − cos θ) | sin(θ/2) |
| κ·(1 + sin θ) | sin(θ/2) + cos(θ/2) |
| κ·(1 − sin θ) | cos(θ/2) − sin(θ/2) |
| κ·(1 − sin² θ) | cos θ |
| κ·(1 − cos² θ) | sin θ |

Since (sqrt(B)/w)² is constant, sqrt(B)/w is locally constant. Write each root as w^k and integrate g on the exp/sin/cos paths, where the arguments are multiples of θ/2. The answer is then Π (sqrt(B)/w)^e·G, where e is the root's effective exponent in f: k times the integer powers and quotient signs above it. Its derivative is f on every interval, with no |cos(θ/2)| and no sign cases on κ. f must be a product: under a sum no constant factors out.

The first version took the node's own k, so 1/sqrt(B) came out as twice its integral. The benchmark's judge, run on just the affected rows (1,494 half-angle rows and 300 solved ones, under 2 minutes on 2 cores), found 463 wrong answers before release. The route runs after t = tan and u = sin or cos, which solve the odd cases in plainer form; run first, it had intercepted two of them.

**u = cos H or sin H with roots (`paramsubst.c`).** When t = tan(H) does not apply to an integrand with a root, u = cos H and then u = sin H are tried. The other function is a spare letter z with z² = 1 − u², and dx = ∓du/(z·H').
- **Products only:** the integrand is taken apart as a product. Rational factors and dx multiply into one fraction in (u, z), and z is eliminated there with z² = 1 − u². So cos⁵ and dx's 1/z, each odd, are even together.
- **Roots:** each root's base must be even in z on its own.
- **The result:** a rational function times roots of fractions in u, which goes to the root paths.

**u = cosh H or sinh H with roots (`paramsubst.c`).** The same route for hyperbolic functions, which Rubi's problems write with exp. When t = exp(H) refuses an integrand with a root, u = cosh H (z = sinh H, z² = u² − 1) and then u = sinh H (z = cosh H, z² = u² + 1) are tried:
- **The functions:** exp(±nH) = (cosh H ± sinh H)^n, a polynomial in u and z (`hyperbolic_power`); du = z·H' dx.
- **The rest as for cos and sin:** every radicand must be even in z, and the rational part times dx/du as well (`without_z_square`, with z² from the kind). sinh H·sqrt(a + b·sinh² H) is sqrt(b·u² + a − b) in u = cosh H, cosh H/(a + b·sinh² H)^(3/2) is 1/(a + b·u²)^(3/2) in u = sinh H.
- **Back:** u = (exp(H) ± exp(−H))/2. The exp route's reason is kept when both refuse.
- **Benchmark (targeted judge, 878 refused rows with exp and a root):** 116 solved, 0 wrong, the slowest 0.05 s.

**Möbius roots and two linear bases (`paramroot.c`, `paraminv.c`).**
- **Möbius radicands:** a root of L = (p + q·x)/(r + s·x) of order N >= 3 is taken like a linear one: u = L^(1/N), x = (p − r·U)/(s·U − q) and dx/du = N·u^(N−1)·(r·q − s·p)/(s·U − q)², U = u^N; r·q − s·p ≠ 0 is the condition. Square roots of such fractions stay with `paramsqfree.c` and the quadratic routes, whose answers are simpler.
- **Back:** every function-free part of the answer is joined into one fraction in u and reduced mod u^N − L (`mobius_grouped`): Σ A_e(x)·L^(e/N) when its denominator leaves one power of u.
- **Two linear bases:** when the roots have two linear bases A and B, the integrand is read as rest·A^α·B^β (`read_two`; a non-linear base equal to A^i·B^j exactly, such as 1 − a²x², is split onto them), and with α + β an integer it becomes rest·B^(α+β)·(A/B)^α, one Möbius root (`two_bases`). This holds where A and B are positive.
- **exp(k·atanh L), k fractional:** written (1 + L)^(k/2)·(1 − L)^(−k/2) for a polynomial L (`exp_atanh_fraction`), both bases positive on atanh's domain, so the two-base rule joins them into ((1 + L)/(1 − L))^(k/2).
- **Benchmark (full run):** 231 solved, 0 wrong, the slowest 0.20 s; their 29 special-value lines checked numerically.

**u = cos H or sin H without roots (`paramsubst.c`).** When t = tan(H), tan(H/2) or exp(H) refuses a rational integrand in sin and cos (or exp), usually over a denominator of degree >= 3 in t, the u routes are tried last (`rational_in_u`): u = cos H, then u = sin H (u = cosh H, sinh H for exp), for integrands odd in the other function. sin⁵/(a − b·sin⁴) is −(1 − u²)²/(a − b·(1 − u²)²) du, an even quartic for `paramtri.c`; cos⁵/(a + b·sin³) is (1 − u²)²/(a + b·u³), a binomial for `paramscale.c`.
- **Hints:** each factor of the input's divisors that is even in z is a hint in u (`hinted_in_u`, `divisor_hints`), so csc/(a − b·sin⁴) splits into 1 − u² and a − b·(1 − u²)². This also applies to the u routes with roots.
- **Reason:** when every u route refuses, the first route's reason is kept.
- **Benchmark (targeted judge, 4,923 refused rows with exp, sin or cos and no roots):** 68 solved, 0 wrong, the slowest 0.10 s.

**Chebyshev's second case (`paramcheb.c`).** For C·x^m·(a + b·x^n)^p with p = j/N not an integer, n >= 2, and (m + 1)/n + p = k an integer while (m + 1)/n is not (that is the first case, u = x^n in `parampow.c`). Tried in `integrate_any`'s root branch after the square-root routes:
- **Reading:** the integrand's products, quotients and constant powers are split into a coefficient free of x, powers of x, roots (c·x)^r of one monomial c·x, and powers of one binomial B (`read_factors`); anything else declines. Integrands that u = x^g (g = gcd(n, m + 1)) brings to a linear or quadratic root are left to that route (`power_route`), which answers them more simply.
- **Scale:** with roots (c·x)^r, w = c·x first: B(w/c) = a + (b/c^n)·w^n, and powers of x a whole number of times c (the factor c^(−m−1) taken out).
- **The substitution:** t = (B/w^n)^(1/N), t^N = b' + a·v for v = w^(−n): w^m·B^p dw = −(1/n)·v^(−k−1)·t^(N·p) dv and dv = (N/a)·t^(N−1) dt. That rational function of t goes to `integrate_params_generic`.
- **Back:** each fraction of t in the answer is reduced mod t^N − L, L = b' + a·w^(−n) (`residues`). When its denominator leaves one power of t, it is Σ A_e(w)·t^e with t^e = B^(e/N)·w^(−⌊n·e/N⌋)·w^(−frac), w = c·x substituted into A_e's polynomials. Otherwise, as inside logs of polynomials in t over K(b^(1/N)), t is written B^(1/N)/w^(n/N). a ≠ 0 (and c ≠ 0) join the conditions.
- **Domain:** the identity x^m·B^p = x^(m + n·p)·t^(N·p) holds for x > 0, and wherever every power is integral or the roots are odd.
- **Benchmark (targeted judge, 3,562 refused rows with nonlinear or different roots):** 168 solved, 0 wrong, the slowest 0.43 s.

**Tidier case lists (`paramcase.c`).**
- **Equal cases:** two sign cases whose answers print alike and whose signs differ in one key only merge into one. key ≠ 0 joins the conditions unless one of them is a multiple of it.
- **Repeated lines:** a line with the same answer as an earlier one, under the same set of conditions in any order, is dropped. Special values are reached in two orders (b = 0 then d = 0, d = 0 then b = 0). The special values' lines are therefore collected into one list.

**Even radicands (`paramquadeven.c`).** For Q = α·x² + γ and f = b·sqrt(Q), when b·Q's denominator has a factor besides x and Q that is even (d + f·x²) or free of parameters, b is split into its odd part x·O(x²) and its even part E(x²):
- **The odd part:** s = sqrt(Q), so x² = (s² − γ)/α and x dx = s ds/α, giving ∫ O((s² − γ)/α)·s²/α ds.
- **The even part:** w = x/sqrt(Q), so x² = γ·w²/(1 − α·w²), Q = γ/(1 − α·w²) and dx/sqrt(Q) = dw/(1 − α·w²), giving ∫ E(x²(w))·γ/(1 − α·w²)² dw.

Both integrals are rational, and their denominators are even quadratics where Euler's substitution produced quartics. The images of the other factor, and 1 − α·w², are passed as hints so the rational integrator splits along them. The two parts are joined when one of them is a single case. This route runs before the reduction. A linear factor with parameters is left to the reduction, because taking it here cost two solves to timeouts.

**Roots under t = tan(H), exp(H) and tan(H/2) (`paramsubst.c`).** A root of an expression in the functions is kept as a root of its image in t, and the algebraic integral in t goes to the router.

- **tan(H/2):** it makes radicands ratios of quadratics, which `paramsqfree.c` normalizes to one root: a + a·sec H = 2a/(1 − t²) gives sqrt(2a·(1 − t²))/(1 − t²). A radicand left of degree 4 (sqrt(a + b·cos H), elliptic) is declined.
- **Half-angle squares** (every root κ·(1 ± cos), κ·(1 ± sin), ...) are left to `paramhalf.c`, which answers them without Euler's substitution: under tan(H/2), (a + a·sin)^(5/2)/(c + d·sin) swelled there.
- **The spare letter** z for cos H is chosen by `param_spare_letter`, which looks inside roots: the old copy did not, and sqrt(z² + y²·sin² x)/sin x lost its z.
- **Benchmark:** 1,683 newly solved of the refused root rows, 0 wrong; one secant row, 1/((a + a·sec)^(5/2)·(c + d·sec)³), now times out in the reduction (its algebraic integral in t is slow typed directly too).

On the tan route, a root with parameters over 1 + t² left in the rational part's denominator meets a quartic over K(sqrt(a² + b²)): sqrt(a + b·tan) becomes s = sqrt(a + b·t), and the rational part in s is over (s² − a)² + b², an even quartic that `paramtri.c` integrates with sqrt(2·sqrt(a² + b²) ± 2a) (Rubi writes it with sqrt(a ± i·b)). Such roots used to be refused at once; now `hopeless` refuses only the shapes that run for minutes:
- **General radicands:** a radicand outside N/D, with N linear, a monomial or an even quadratic and D a monomial or an even quadratic other than a multiple of 1 + t² (a + b·tan, b·tan³, a + b·cot², c·tan·tan(2H) = 2c·t²/(1 − t²) pass; a + b·tan + c·tan² does not). κ/(1 + t²) is cos², left to `paramhalf.c` as before.
- **Heavy and many letters:** a denominator of degree >= 3 beside 1 + t² (a root below counted as one more) with 8 or more parameters: Rubi's (c + d·tan)^(1/2)·(A + B·tan + C·tan²)/(a + b·tan)³. The same shapes with 4 letters finish in a tenth of a second.
- **Benchmark (targeted judge, 8,121 refused rows with a root and sin, cos or tan):** 427 solved, 0 wrong, the slowest 0.21 s; with no guard at all the same 427 plus 9 timeouts. Without parameters, such as sqrt(tan x), the quartics split over Q and no guard applies.

**In `paramsqfree.c`** the same quartic is declined when the normalized radicand has parameters and an x term beside a quadratic divisor: a written factor with parameters whose squarefree part has degree 2 (a + c·x²; not x² or (d + e·x)²), or a fraction's parameter-free primitive denominator (dx/dt = 2/((1 + t²)·f)). Counting every fraction's denominator cost 269 solves (x·(1 + a·x) after exp(2·atanh(a·x)) is rewritten splits). The rational part is built over pairwise coprime bases (a common factor g of p^k and q^j splits them into g^(j+k), (q/g)^j, (p/g)^k), so no gcd of the large powers is taken: (c + d·sin)^(−9/2) under tan(H/2) made powers of quartics in four letters whose gcds took minutes; a size bound in its place cost 670 solves.

**A divisor sharing a factor with Q (`paramquad.c`).** When a root-free factor written beside the root shares a factor with Q, b·y is written (b·Q)/y first, so the factor cancels in K(x): sqrt(b − b·x²)/(1 − x²) = b/sqrt(b − b·x²). Under Euler the factor met a quartic. Q's own powers ((a + b·x + c·x²)^(5/2)) are not rewritten, which would merge the written divisors into one fraction and lose their hints.

**The reduction to simple poles first (`paramquadred.c`).** Euler's substitution turns a pole of order k at a linear factor into a fraction in t of degree about 2k. With 5 or 6 letters, the multivariate gcds of that fraction took more than 10 s. So the integrand is first written a + b·y, y = sqrt(Q), and b·Q = N/D over K. Then D splits as D⁻·D*:
- **D\*:** the squarefree part of D away from Q's factors.
- **D⁻:** D/D\*. It keeps Q's factors whole, because poles at branch points have half-integer orders and no log terms.

Then ∫ N/(D·y) = (U/D⁻)·y + ∫ V/(D*·y). Differentiating gives N = D*·Q·U' + (D*·Q'/2 − W)·U + D⁻·V, with W = Q·D*·D⁻'/D⁻. W is a polynomial because each factor of D⁻ divides D* or Q, and Q is squarefree.
- **The system:** one linear system over K for the coefficients of U (degree at most max(deg N − deg D* − 1, deg D⁻ − 1)) and V (degree at most deg D*). It may be rectangular and singular.
- **Solving:** denominators are cleared once and the system is solved fraction-free by Bareiss, skipping columns with no pivot (their unknowns are 0). The result is checked as an identity. Gauss–Jordan over fractions swelled: one case took 10 s or more; Bareiss takes 0.05 s.
- **The rest:** a + V/(D*·y) goes through the router, so Euler meets simple poles only. A purely algebraic answer (`x^3*sqrt(a+b*x^2)`, `sqrt(b*x+c*x^2)/x^6`) is one case with no signs.
- **When it runs:** only for a multiple pole, or a polynomial part over at most one simple pole. With no multiple pole and D* of degree 2 or more, the rest carries the solution's determinants into Euler's fractions. That made 9 quick refusals time out.
- **No solution:** Euler takes the whole integrand. A refused rest falls back to Euler too.
- **Conditions:** the content of U/D⁻'s denominator becomes a condition. A condition dividing another one is dropped, and the discriminant key is reduced by square roots (b² ≠ 0 is b ≠ 0).

**Square roots of a quadratic (`paramquad.c`).** For f rational in x and sqrt(Q), Q = α·x² + β·x + γ, β ≠ 0 is removed first by x = y − β/(2α), and sqrt's arguments are made canonical again afterwards. Then Euler's substitutions apply:
- **E1, for α > 0:** sqrt(Q) = t − s·x with s² = α. Then x = (t² − γ)/(β + 2s·t), and t = sqrt(Q) + s·x afterwards.
- **E2, for γ > 0:** sqrt(Q) = x·t + r with r² = γ. Then x = (2r·t − β)/(α − t²), and t = (sqrt(Q) − r)/x afterwards.

**The root as a symbol.** When α or γ is a square in K, the root lies in K. Otherwise it is a new letter, assumed positive. Only Q's coefficient is written as its square, so g(t, s) is a valid integrand for every s, and s = sqrt(α) can be put in at the end:
- **Answers:** each fraction in s becomes A + B·sqrt(α), through the conjugate in s.
- **Keys:** a key becomes its even part, or its odd part, since s > 0. A key with both parts is refused.
- **Conditions:** a condition becomes its even part, its odd part, or the norm E² − α·O², which is nonzero only when p is.

**The cases:**
- **By sign:** α > 0 uses E1. α < 0 uses E2 when δ > 0, and when δ < 0 the integrand is real nowhere. With β = 0 nothing is left out.
- **Degenerate radicands:** Δ = β² − 4αγ ≠ 0 is a condition, and Δ ≡ 0 (Q a constant times a square, so sqrt(Q) has |..|) is refused. The substitution degenerates there: for sqrt(b·x²), t = 0 for x < 0. γ = 0 has only E1.
- **Bug found by the property test:** a special value (a = 0 in sqrt(a + b·x²)) gave γ = 0, and E2's sqrt(Q)(t) was then identically 0.

**Tidying the answer.** The terms of the integral in t that have no ln or atan are summed into one fraction R(t). It is rewritten in x as A + B·sqrt(Q) by substituting t = y + s·x (E1) or t = (y − r)/x (E2), with y = sqrt(Q), and clearing the denominator by conjugates.
- **With a new letter,** the computation runs in the basis 1, s, y, s·y, reduced by s² = value and y² = Q. This keeps the degrees in s at most 1. With s treated as an independent symbol, the products made a single test take up to 5 s.
- **Constants:** a part of the form (constant)·sqrt(value) is dropped.
- **asin:** for E2 (Q = γ − c·x², c = −α), atan(±t/sqrt(c)) is exactly ∓(1/2)·asin(sqrt(c)·x/sqrt(γ)), because x = sqrt(γ/c)·sin θ gives t/sqrt(c) = −tan(θ/2). Coefficients around it are folded.
- **Size limit:** a rational part of degree above 16 in t is put back without tidying.

**A latent bug, found while tidying.** The answer in t, computed with s and α independent, may have denominators like s² − α, which vanish at s = sqrt(α). The old letter elimination ignored the failed division. Now such a failure retries the integral with α = c·l written c·l := s² throughout, when α has that form, which makes s² = α hold exactly. When α does not have that form, the integral is refused. The retry is not run first, because doubling the degrees in s costs more.

**Bug found by the benchmark:** a zero rational integrand used to build a 0 × 0 system whose back-substitution read the pivot at index −1. The cancelled e⁰ terms of cosh·sinh reached it, and so did ln(a·x)/x. The benchmark counted those crashes as timeouts. Zero integrands now return at once.

**Tests.** `test_reg_params` pins forms, round trips, the cubed-denominator derivative and the refusals. `test_prop_params` builds random expressions in x, a and b. It replaces a and b by random integers in the same tree and checks that the parametric result, specialized, equals the univariate engine's result on the specialized input, exactly, for both simplify and d/dx. `test_reg_param_integrals` pins answers, cases, assumptions and refusals; `test_reg_param_exp`, `test_reg_param_log` and `test_reg_param_trig` do the same for the functions. `test_prop_param_exp`, `test_prop_param_log` and `test_prop_param_trig` build integrands known to be elementary and check each answer's derivative at random values of a and b: r·exp(w) with r = y′ + w′·y, the levels a_k = b_k′ + (k+1)·b_{k+1}·η, and the derivative of exp(E)·(P·sin F + Q·cos F). `test_prop_param_integrals` integrates random products of linear and quadratic factors with coefficients in a and b. It specializes the answer at random a, b, picks the case whose signs hold, and checks F' = f numerically away from poles. `tools/bench_rubi.py --symbolic` runs Rubi's problems with their parameters kept ([bench/RUBI-SYMBOLIC.md](bench/RUBI-SYMBOLIC.md)), judged the same way at two specializations.

---

### 6.6 Shorter answers, by default (`answersimp.c`, `answercost.c`, `answercheck.c`, `answerrules.c`, `answertrig.c`, `answerroots.c`, `answerquarter.c`, `answeratoms.c`, `answerfunc.c`, `answerfactor.c`, `answerpower.c`, `answercond.c`, `answerdrop.c`, `answersquares.c`)

`integrate` rewrites each case's answer, and each special value's, into a shorter equivalent antiderivative, then merges equal cases again; `--no-simplify` keeps the answers as found, after only the half-angle, root-sign, quarter-angle and like-term rules below (the library's `integrate_params` applies just those). The rest became the CLI's default once it cost about 1.5× the time of the answers as found: against main's `--simplify` the driver retries a rule only after another one changed the answer, the default rules are not retried on the answer they made, the half-angle rule needs a half-angle tangent, a product is folded only when two of its factors could join, and the cost is remembered by printed text.

- **Cost (`answercost.c`).** The size the benchmark measures: the printed answer is read back by our parser, and its nodes are counted the way SymPy counts the tree it builds when it parses. Sums and products are flattened, a/b is a·b^(−1), −a is −1·a, and rational constants are one node. As SymPy's Mul does, a product's numbers are multiplied into one coefficient (none when it is 1: `1 / x` is Pow(x, −1)), and its equal bases are merged with their exponents added (x·x^(−1) = 1, sqrt(u)·u = u^(3/2), (u^(1/3))^2 = u^(2/3)). A whole power of a product is spread over its factors ((u·v)^2 = u^2·v^2, sqrt(c/t)^2 = c·t^(−1)), and a root of a product gives up its number (sqrt(11·u) = sqrt(11)·sqrt(u), sqrt(4·u) = 2·sqrt(u)), roots of numbers with one exponent joining (sqrt(2)·sqrt(3) = sqrt(6)) and a single factor u left (to the power 1: (1/u)^(1/2) stays) merging with the product's other powers of u. A number times a sum as written (2·(b + d), (x + 1)/2, −(x + 1)) is distributed, and inside a sum its terms join the outer sum; exp(u)^k for whole k is exp(k·u). `abs(` is one node except in ln(abs(u)), which the benchmark reads as log(u); `pi` is one node, and `tan(` one function (counted as sin, which does not fold like exp). The cost is 64 × that count plus tie-breaks below 64: one node for a product writing a number in a divisor product beside another number (2·u/(2·b)), one for a base written in two factors, so the merged form prints when SymPy's counts are equal (`answer_leaves` gives the count). On 2,992 answer lines of the Rubi runs it equals SymPy's count on 2,349 (was 758) and is more than 5% off on 330 (was 804); the rest are mostly ±1, such as 1/sqrt(3), which SymPy writes sqrt(3)/3. Callers compare costs only relatively; comparisons that run before a later rewrite measure the rewritten form: the u = cos/sin route against Risch's tan(x/2) answer with its half angles written (`shorter_in_u`, `shorter_t_route`), letter groups collected or not after each has its algebraic parts joined (`joined_groups`), and algcollect.c keeps a shorter form at all (its old 10% margin was for a rough proxy). A choice made on a subexpression alone can still miss by one node in context (a product's own Mul node joins its parent's). Costs are remembered by printed text (a direct-mapped cache of 4,096 slots, cleared at the end of each simplification), and the tie-break nodes are summed in the same pass as the count.
- **Forms where they go (`answer_cost_difference`, `CostFrame`).** Two forms that tie alone can differ inside the answer, where SymPy merges numbers and equal bases across them: `tan(u)·1/3·z·sin²/(a·d·cos²)` and `−(1/3·z·cos − 1/3·z)·sin/(a·d·cos²)` both cost 34, but beside `2·a·sqrt(cos)/…` the first loses a node more (1/3·2, a/a). When two forms are within 2 nodes alone, they are measured with the whole answer, the node replaced by each in turn (answers up to 250 leaves, the answer's size measured once and only when needed). The half-angle rule chooses among its odd forms this way, and rewrites a node when the new form is shorter alone or in place. Neither measure alone is right: the answer around the node still holds the other tan(H/2) parts that are about to be rewritten, and against them the old form can look shorter (equal bases merge), which kept `(a*sin(x)^4)^(1/2)` 6 nodes longer when only the measure in place decided. Measured on the letters table: in place only, 324 answers shorter (1,450 nodes) and 12 longer (30); either measure, the same 324 and 8 longer (14). The letters route integrates each letter-free part with x = ρ·t set as the put-back (`elliptic_cost_put_back`), so its elliptic answer forms (Chebyshev's reduction, the algebraic terms joined) are measured as they will read: one t, not three, when each costs `sqrt(-b / a) * x`. Not done: a factored fraction on a tie in the root-sign rule gains where a factor merges with a root ((a² − 1)·a² beside sqrt(a² − 1)) but loses where the expanded sum would flatten into the enclosing sum (ln|a²·x + a + …|), more often.
- **Check (`answercheck.c`).** Every rule is an exact identity, and each accepted rewrite is also checked: d/dx(new − old) must vanish at sample points where the old answer is real. Parameter values are chosen to satisfy the case's signs and nonzero conditions, over three value sets and ten x values. The derivative of the difference is taken by a five-point stencil, so a correct rewrite leaves only rounding. Complex doubles are used, with principal branches and ln(abs(u)) as ln|u|. Every function argument and power base whose imaginary part is rounding-sized (at most 1e-12 of its real part) or a signed zero is taken as +0 first (`on_principal_side`), so a radicand on the cut gives one root however it was reached. Without that, −(3 + 0i) = −3 − 0i, (−2)·(a + 0i) for a < 0, and tan(x/2)² through complex sin/cos (−1e-31i) gave csqrt the other root. Correct rewrites and case answers were rejected, and a tree could disagree with its own print. It fails closed: new not real where old is, or a disagreement, rejects the rewrite. A disagreement is retested at x ± 0.37, because next to a pole of order ten the answers' terms cancel from about 1e20, and doubles alone exceed the tolerance; 80-digit values agree there. One agreeing neighbour excuses the point. The root signs below ask for both (`same_antiderivative_strict`): with one, a rewrite wrong on a whole side of a sign change (x/sqrt(x²) at x = 0, where the domain ended near −0.6) passed, its other neighbour wrong or not real. The half-angle rule, an exact identity, keeps the lenient check: under the strict one 76 of its rewrites next to poles were refused. Six agreeing points are needed.
- **Driver (`answersimp.c`).** Each rule returns the whole answer rewritten. The driver keeps a candidate that costs less and passes the check (or, when both answers are plain and the check fails, whose difference from the answer is exactly free of x as fractions in x and the letters: the check loses a degree-28 polynomial's derivative to cancellation in doubles), for up to six rounds, and starts no new rule after one CPU second per answer. The check runs on the candidate as printed and read back by the parser (`answer_read_back`), not on its tree: the user gets the text, and a printer ambiguity (a negated divisor printed `x / -2 * y`, read as (x/(−2))·y; now parenthesized) is then caught like any wrong rewrite.
- **Constants (`rule_constants`).** Additive terms free of x are dropped, and ln|c·u| with c free of x becomes ln|u|.
- **Products (`rule_products`).** Each product's rational factors are joined, equal root bases combined, and the rational part's powers of a polynomial root base folded into the root: B^k·B^q = B^(k+q) for principal powers. `(a+b*x^2)^(9/2)/x^12` goes from `(-b^5*x^10 - ... - a^5) / (11*a*x^11) * sqrt(b*x^2 + a)` to `-1/11 / (a*x^11) * (b*x^2 + a)^(11/2)`, Rubi's form. Roots of the parameters fold too (`(-c - d) / (2*sqrt(c + d))` is `-1/2 * sqrt(c + d)`), the check deciding where the case's signs hold; roots of numbers stay surds (`2^(2/3)`).
- **Joined sums (`rule_join_rational`).** A sum's rational terms are added into one fraction, which is then written in its shortest form: as it is, factored, or in powers of a linear factor of the integrand, N/(κ·L^m) = Σ c_k·L^(k−m), each coefficient factored where that is shorter. `(c+d*x)^10/(a+b*x)^4` goes from cost 862 to 257, against Rubi's 252.
- **Linear bases (`rule_linear_bases`).** A polynomial part alone, in powers of a linear factor of the integrand: `(a+b*x)*(c+d*x)^3` as `1/5*b / d^2 * (d*x + c)^5 + ...`. The form divides by the base's slope, so it (and the joined sums' form) is used only where the slope is a number or known nonzero: a condition of the domain, or a sign key of the case (`answer_slope_known`). Before, `(c+d*x)^5` printed `1/6 / d * (d*x + c)^6` with no condition, undefined at d = 0 where the integral is c⁵·x; the benchmark never sets d = 0.
- **One product (`answerpower.c`).** Rubi writes what the derivative divides as one product of the integrand's factors: `(b+2*c*x)*(a+b*x+c*x^2)^13` as `(a + b*x + c*x^2)^14/14`, `(a+b*x)^3/x^5` as `-(b*x + a)^4/(4*a*x^4)`. The integrand's written polynomial factors (outermost sums and x, each divided by the smaller ones it contains so they are coprime) give f = c·Π B_j^e_j, or nothing when another factor is left. For a set S of factors to raise, f = κ·G' with G = Π_{i∈S} B_i^(e_i+1) needs κ = c·Π_{j∉S} B_j^e_j / Σ_{i∈S} (e_i + 1)·B_i'·Π_{k∈S, k≠i} B_k free of x (the factors outside S small whole powers); the first S whose (κ·G)' = f exactly is kept, once per integrand (remembered by its printed text). It is tried first among the rules: a node of the answer rational in x is replaced when it minus κ·G is free of x. A linear factor to the first power alone is left expanded (∫ (x − 2) stays x²/2 − 2·x, as Rubi writes it). The form divides by κ's denominator, so like the linear bases it needs that known nonzero (`answer_known_nonzero`: every factor shared with a condition).
- **Conditions bought (`answercond.c`).** Rubi's forms divide by slopes and Δ freely; ours may only where they are known nonzero. A case is simplified once with every unknown slope of the integrand's bases taken as nonzero (a monomial slope letter by letter), and Δ when one product of two bases' powers would be shorter. The conditions that answer needs are those where it is undefined at the solved value (`param_surely_undefined` after `param_substitute`; one that solves for no letter is kept). With none needed, it holds as it is. Otherwise it is kept only when shorter than the case simplified without them, and the conditions are added with their special values (the integrand at the solved letter integrated by `integrate_params_top` and written like the others), as `integrate_params` states its own: none when the condition solves for no letter (a·d − b·c) or the integral there is not found, nothing when the assumptions exclude the value. `(a+b*x)^3/x^5` prints `-(b*x + a)^4 / (4*a * x^4)`, `provided a != 0`, `if a = 0: -b^3 / x`. Each special value is now simplified with its own integrand's bases (the integrand at the special value), not none.
- **Conditions no longer needed (`answerdrop.c`).** After the cases are simplified, an integrator condition p ≠ 0 goes when every case's answer stays continuous where p = 0 (no denominator, log argument or negative power sharing a factor with p; a sum with a root or function in such a place, or any function the walk cannot read, counts as vanishing) and no case's sign key shares a factor with p. F' = f holds for p ≠ 0 nearby, so with F continuous in p the limit F(x, 0) − F(x0, 0) = ∫ f(t, 0) dt holds too. The special value at p = 0 stays: still true, and its own cases may cover points no other line does (`(c+d*x)^3/(a+b*x)^5` drops `b != 0`, but `if b = 0 and d = 0` is covered only by that special value's own line).
- **Half angles (`answertrig.c`).** Parts rational in tan(H/2) (x nowhere else) go back to sin H and cos H. t = sin H/(1 + cos H) (wherever cos(H/2) ≠ 0), s² = 1 − c², the denominator rationalized by its conjugate, and the common gcd cancelled: (P + sin H·Q)/E in cos H. Powers of 1 − cos² H are written as powers of sin H, and signs go in front. The rational terms of a sum are joined first. Fractions with more than 4 letters besides t, 400 terms or degree 40 in t are left alone, because the gcds in many letters take minutes. sec·(1 − 2sec²) goes from a quotient of tan(x/2) polynomials to `-sin(f*x) / (f * cos(f*x)^2)`. This rule alone also runs by default, without `--simplify` (`half_angle_param_integral` at the end of `integrate_params`, `half_angle_answer` on the CLI's Risch answers), with the same cost test and check, and only when the first tangent is a true half angle: some coefficient of u in tan(u) has an even denominator (`has_half_tangent`: 1/2·d·x + 1/2·c, 7/2·x + 5/2). The t = tan(H) route's own tan(x) or tan(7x + 5) is left: rewritten in sin 2x and cos 2x it measured shorter here but longer in SymPy's count, which cancels the old form's repeated factors when it parses (12 answers grew).
- **Root signs (`answerroots.c`).** Two square roots of an answer whose radicands A and B (rational in x, the letters and one trig atom W: tan(u), sin(u) or cos(u), each a spare letter) have A/B = R² or A·B = R² for a fraction R. Then σ = sqrt(A)/(R·sqrt(B)) (or sqrt(A)·sqrt(B)/R) is ±1 and locally constant, and the integrators leave terms σ·T(sqrt(B)) with T odd in sqrt(B): `paramhalf.c`'s and `paramsqfree.c`'s ratios, such as −(t² − 1)·sqrt(−2a/(t² − 1))/sqrt(2a − 2a·t²) after t = tan(H/2). For such a term σ·T(σ·sqrt(A)/R) = T(sqrt(A)/R), so sqrt(B) is replaced by sqrt(A)/R (or R/sqrt(A)) everywhere, with each sign of R. Every plain part (no function or root) is then a fraction in W, s = sqrt(A) and the letters, reduced by s² = A to P + s·Q (the denominator rationalized by its conjugate) and written back: a half angle's tan(u) through `half_angle_rational`, another W by x = W (`param_subst_x`), each coefficient expanded or factored (`answer_factored`), the shorter. Oddness is not proved, but the direction is gated: σ holds one of each root, so T must hold more of sqrt(B) than of sqrt(A), and a pair is tried only toward the root that occurs more often. Without that gate, 26 letter answers were swapped the wrong way (T in sqrt(A) only, σ then dropped as if it were 1), and the lenient check let them through; this rule uses the strict one (above). Then F must be even in sqrt(B): F with every sqrt(B) negated is checked to be the same antiderivative. That is an identity in the letters, and it is what makes the swap exact: sqrt(B) = ±sqrt(A)/R, whichever sign holds at a point, leaves F unchanged up to a locally constant term, so one sign of R is tried. The candidate is checked too. Without the evenness test, σ's sign could depend on the letters inside one case: in `sqrt((a + b*x)/(c + d*x))`, σ = (d·x + c)·sqrt((b·x + a)/(d·x + c))/sqrt(Q) is constant on the real interval but its sign follows the letters, the asin term holds neither root, and the three value sets of the check all had σ = 1. Every such pair is tried, and the shortest candidate that checks is kept. Candidates are compared by cost before they are checked, and half angles are written once, on the one kept, so the cost stays near the half-angle rule's (symbolic table CPU 712 → 741 s). `sin(a + b*x)*(d/cos(a + b*x))^(3/2)` goes from `cos(b*x + a) * sqrt(d / cos(b*x + a)) / sqrt(d * cos(b*x + a)) * 2*d^2 / (b * sqrt(d * cos(b*x + a)))` to `2*d / b * sqrt(d / cos(b*x + a))`, Rubi's. This rule runs by default before the half angles (`root_signs_written`, from `half_angles_written`); it is not among `--simplify`'s rules, whose driver uses the lenient check. On a tie in cost it keeps the rewrite, the form with one root fewer. Parameters symbolic: 597 answers shorter, 193 newly within twice Rubi's size (27,547 of 33,529, 82%; median 1.25), 0 wrong, every verdict unchanged; 13 longer by SymPy's count (by 3 to 29 leaves), where SymPy merges `x * 1/x` across a ratio that our cost counts whole. The other two tables are unchanged row for row (their answers have no such pair).
- **Quarter angles (`answerquarter.c`).** `paramhalf.c`'s roots sqrt(κ·(1 ± sin H)) leave answers (sqrt(B)/w)^k·G(t), w = sin(H/2) ± cos(H/2) (or cos − sin), t = tan(H/4). The tree is walked with the multiplying factor as context (σ^k·(sum) gives each term of the sum σ^k as context, and what is not rewritten keeps σ^k once). Each term without functions is read with t, sin(H/2) = 2t/(1 + t²), cos(H/2) = (1 − t²)/(1 + t²) and the sign factors as r_j/w_j, giving Π r_j^k·R(t); the R of equal root powers are summed. R splits into halves unchanged and negated by t → −1/t (H/2 → H/2 + π). The negated half must make a locally constant term, R_anti·Π w_j^k free of t, so Π r^k·R_anti = κ·Π σ^k, and it is dropped as a constant of integration. The unchanged half is a rational function of u = t − 1/t = −2/tan(H/2), found exactly from the Laurent polynomials N·D*/t^m and D·D*/t^m (D* = t^m·D(−1/t)) by peeling the top power with (t² − 1)^e·t^(m−e). `half_angle_rational` then writes it in sin H and cos H. With one root, its power k is traded against its radicand, k − 2i with G·B^i for i in −3..3, and the shortest is kept. `sin(c+d*x)/(a+a*sin(c+d*x))^(3/2)` gets `1/2 * cos(d*x + c) / d / (sqrt(a + a * sin(c + d * x))^3)`, Rubi's, beside its log term. Log terms keep their sign factor: Rubi's ArcTanh[√a·cos H/sqrt(a + a·sin H)] would need ln|g| as 2·atanh((g − 1)/(g + 1)), real only where that is below 1. It runs by default after the root signs (`quarter_angles_written`), kept when shorter and checked.
- **One function as x (`answerfunc.c`).** When every x of an answer is inside one function H (exp, sin, cos or tan of the same argument, `tan(13x + 11)`), the answer is an answer in u = H. H is replaced by x, `rule_products` and `rule_join_rational` run on it with an empty context (the integrand's bases are in x, not u), and H is put back. Roots of polynomials in u then fold like roots in x: the conic's t = sqrt(3u + 2)·sqrt(7u + 5)/(u + 2/3) becomes 3·sqrt(7u + 5)/sqrt(3u + 2). It is one of the driver's rules, kept when shorter and checked.
- **Like log and arctangent terms (`answeratoms.c`).** The t = tan(H) route repeats the same ln|…| and atan(…) once per coefficient group: the quartic's four terms for sqrt(d·tan(H)) come back under each of a, b, …. Only when some ln or atan node with x occurs twice in the answer's sums and products (a cheap gate), the answer is expanded into terms (products distributed over sums, quotients over their numerators, at most 160). A term that is one such node times a coefficient free of x joins the others with the same node. Their coefficients are summed exactly over their atoms (`algebraic_exact_sum` in algcollect.c, sqrt(2) and (d²)^(1/4) as letters, no identity between atoms), so terms that cancel go. The other terms are joined into one fraction when that is shorter. Both exact sums are tried only within 200 leaves and 5 letters: a row of 0.03 s took over a minute in gcds of six letters. It runs by default after the quarter angles (`rule_join_nodes` through the driver's `rule_applied`, shorter and checked) and among `--simplify`'s rules. (d²)^(1/4) and (d²)^(3/4) stay separate atoms, so the atan pair of (a + a·tan)·sqrt(d·tan) does not cancel. It cancels only for d > 0, a case split the answer does not have.
- **Factored fractions (`answerfactor.c`).** Numerator and denominator by Yun's squarefree algorithm in one letter (x first), after their content in it, which is taken apart again in the letters left. This prints Rubi's (b·c − a·d)^k. The budget is 120 terms and 4 letters, after two rows took over 10 s. First the divisors the answer suggests are tried by exact division: the determinants q1·r2 − q2·r1 of every pair of linear factors q·x + r of the integrand and of the answer (a square quadratic factor gives its root: a² + 2ab·x + b²·x² gives a + b·x), which Yun in one letter cannot find. `(A+B*x)*(d+e*x)^4/(a+b*x)^2`'s log coefficient prints `(a*w - b*d)^3 * (a*w*z - 5*b*d*z + 4*b*w*y)`, Rubi's form. Division needs no gcd, so it runs past the budget (up to 400 terms); what is left past it is only split into its monomial content and a primitive rest.
- **Logs with a root ratio (`rule_log_roots`).** `paramsqfree.c` leaves (roots/sqrt(Q))·ln|sqrt(Q) + w| where the ratio is ±1 and locally constant. Where it is −1, −ln|w − R| = ln|w + R| − ln|w² − Q|, and w² − Q is constant for Euler's logs, so ln|R + w| differs from the original by a constant on both branches. The check confirms each one.
- **Without parameters.** The CLI applies the same driver to the rational, square-root and exp/ln/sin/cos integrators' answers, with an empty domain and the integrand as written (before canonicalization, so its linear factors are the bases): `(1+2*x)*(3+5*x)^3` gives `1/500 * (40x + 19) * (5x + 3)^4`. The rules read POLY and RATIONAL_FN nodes as fractions too. A coefficient of ±1 in powers of a base is not printed.
- **Known squares (`answersquares.c`).** sqrt(g²·R) is |g|·sqrt(R) for any real R, and |g| = ±g when g is a product of the case's sign keys to powers (each key divided out while it divides), or a number: `sqrt(4*a*c^2)` is `2*c * sqrt(a)` in a case with c > 0. Only radicands free of x (the square part is over the letters alone); the number's squares come out with it (`rat_square_part`). Where integrals in t leave Δ(s) with s² = c unreduced, the square appears only after s is put back, so no route sees it. It runs once before the rules and once after, not among them: there a change reran every rule (+11% CPU on large answers for 8 more answers within twice Rubi's size).
- **Not done (traps).** ln|(u − r)/(u + r)| as atanh, which Rubi writes, is complex where |u| > |r| and the ln form is real, so it is left. exp(H) is not written as cosh or sinh, which the input language lacks.
- **Benchmark (targeted judge, 9,245 rows: the 7,245 answers over twice Rubi's size and 2,000 others):** 2,345 of the 7,245 brought within twice Rubi's size, none moved out, 0 wrong, CPU 76 s → 171 s, the slowest 2.1 s. 320 special-value lines of changed rows checked numerically: 312 agree, and 8 have conditions no values satisfy (b > 0 and −b > 0), which were there before. Full run (`--symbolic --simplify`): 25,865 of 30,770 answers within twice Rubi's size (84%, was 76%), median ratio 1.40 → 1.19, 22,714 answers rewritten, every verdict unchanged, CPU 625 s → 786 s.

## 7. The Shunting-Yard Parser

### 7.1 Why shunting-yard?

Dijkstra's shunting-yard algorithm converts an infix expression (like `2 + 3 * x`) into a structured form that respects operator precedence, in a single left-to-right pass. It uses two stacks: one for operands and one for operators.

The name comes from a railroad switchyard analogy: tokens arrive on one track, get routed through a switching area (the operator stack), and come out on another track in the correct order.

### 7.2 Data structures

The parser uses two type-safe stacks:

```c
// Operand stack — holds expression tree nodes
typedef struct { Expr** items; int top; int cap; } ExprStack;

// Operator stack — holds operator metadata
typedef struct {
    TokenType type;    // TOKEN_PLUS, TOKEN_MULTIPLY, etc.
    bool is_unary;     // distinguishes unary minus from binary minus
} OpEntry;
typedef struct { OpEntry* items; int top; int cap; } OpStack;
```

### 7.3 Precedence and associativity table

```
Level 3: power (^), unary minus   right-associative
Level 2: multiply (*), divide (/) left-associative
Level 1: add (+), subtract (-)    left-associative
Level 0: parentheses, sentinel
```

Power is right-associative so `x^2^3` parses as `x^(2^3)`, not `(x^2)^3`.

Unary minus shares the level of `^` and is also right-associative, so `-x^2` is `-(x^2)` and `x^-2` is `x^(-2)`, while `-2*3` still applies the sign first. An earlier version gave unary minus a higher level, so `-x^2` parsed as `(-x)^2`.

After parsing, `parse_and_simplify` rejects any unconsumed input (`x^2 = 4`, `2x $ 3`). A missing operand (`2 +`) or an unbalanced parenthesis is also an error, never a shortened expression.

### 7.4 The algorithm, step by step

Here's a detailed trace of parsing `2x^3 + 5x - 1`:

The lexer produces tokens: `2`, `x`, `^`, `3`, `+`, `5`, `x`, `-`, `1`

```
Processing token: 2 (NUMBER)
    prev_was_operand = false → no implicit mul
    Push CONST(2) onto expr stack
    prev_was_operand = true

    Expr stack:  [CONST(2)]
    Op stack:    []

Processing token: x (VARIABLE)
    prev_was_operand = true, x is operand-start → insert implicit *
        push_operator(*, prec=2): op stack empty → just push
    Push VAR("x") onto expr stack
    prev_was_operand = true

    Expr stack:  [CONST(2), VAR(x)]
    Op stack:    [* (prec 2)]

Processing token: ^ (POWER)
    prev_was_operand = true, ^ is not operand-start → no implicit mul
    push_operator(^, prec=3, right-assoc):
        top of op stack: * (prec 2), 2 < 3 → don't pop. Push ^.
    prev_was_operand = false

    Expr stack:  [CONST(2), VAR(x)]
    Op stack:    [*, ^]

Processing token: 3 (NUMBER)
    prev_was_operand = false → no implicit mul
    Push CONST(3) onto expr stack
    prev_was_operand = true

    Expr stack:  [CONST(2), VAR(x), CONST(3)]
    Op stack:    [*, ^]

Processing token: + (PLUS)
    prev_was_operand = true, + is not operand-start → no implicit mul
    push_operator(+, prec=1):
        top of op stack: ^ (prec 3), 3 > 1 → pop and apply:
            pop CONST(3), VAR(x) → create POW(VAR(x), CONST(3))
            push result
        top of op stack: * (prec 2), 2 > 1 → pop and apply:
            pop POW(x,3), CONST(2) → create MUL(CONST(2), POW(x,3))
            push result
        op stack empty → push +
    prev_was_operand = false

    Expr stack:  [MUL(2, x^3)]
    Op stack:    [+]

Processing token: 5 (NUMBER)
    prev_was_operand = false → no implicit mul
    Push CONST(5) onto expr stack
    prev_was_operand = true

    Expr stack:  [MUL(2, x^3), CONST(5)]
    Op stack:    [+]

Processing token: x (VARIABLE)
    prev_was_operand = true, x is operand-start → insert implicit *
        push_operator(*, prec=2):
            top: + (prec 1), 1 < 2 → don't pop. Push *.
    Push VAR("x") onto expr stack
    prev_was_operand = true

    Expr stack:  [MUL(2, x^3), CONST(5), VAR(x)]
    Op stack:    [+, *]

Processing token: - (MINUS)
    prev_was_operand = true → binary minus (not unary)
    push_operator(-, prec=1):
        top: * (prec 2), 2 > 1 → pop and apply:
            pop VAR(x), CONST(5) → create MUL(CONST(5), VAR(x))
            push result
        top: + (prec 1), 1 == 1 and left-assoc → pop and apply:
            pop MUL(5,x), MUL(2,x^3) → create ADD(MUL(2,x^3), MUL(5,x))
            push result
        op stack empty → push -

    Expr stack:  [ADD(2x^3, 5x)]
    Op stack:    [-]

Processing token: 1 (NUMBER)
    prev_was_operand = false → no implicit mul
    Push CONST(1) onto expr stack
    prev_was_operand = true

    Expr stack:  [ADD(2x^3, 5x), CONST(1)]
    Op stack:    [-]

End of input — pop remaining operators:
    pop - and apply:
        pop CONST(1), ADD(2x^3, 5x) → create SUB(ADD(2x^3, 5x), CONST(1))

Final expr stack: [SUB(ADD(2x^3, 5x), CONST(1))]
```

The result is the tree:

```
        SUB
       /    \
     ADD    CONST(1)
    /    \
  MUL    MUL
  / \    / \
 2  POW 5   x
    / \
   x   3
```

### 7.5 Implicit multiplication

The parser detects implicit multiplication by tracking whether the previous token was an operand. If it was, and the current token could start a new operand (number, variable, or left paren), a synthetic `TOKEN_MULTIPLY` is injected into the operator processing.

This handles cases like:

| Input | Interpretation |
|-------|---------------|
| `5x` | `5 * x` |
| `2x^3` | `2 * x^3` |
| `xy` | `x * y` |
| `(x+1)(x-1)` | `(x+1) * (x-1)` |
| `3(x+1)` | `3 * (x+1)` |

### 7.6 Unary minus detection

A minus token is **unary** if the previous token was not an operand — i.e., at the start of input, after an operator, or after an opening paren. Unary minus gets precedence level 4 (highest) and right-associativity.

```
Input: "-(x + 2)"

Token -: prev_was_operand = false → unary minus
    Push OpEntry{MINUS, is_unary=true} at precedence 4

Token (: push LEFT_PAREN on op stack

Token x: push VAR(x)

Token +: push_operator(+, prec=1)

Token 2: push CONST(2)

Token ): pop until LEFT_PAREN:
    pop + → apply: ADD(VAR(x), CONST(2))

End of input: pop remaining:
    pop unary - → apply: NEG(ADD(VAR(x), CONST(2)))
```

---

## 8. Canonicalization

### 8.1 What is canonicalization?

Canonicalization converts an arbitrary expression tree into one of two **canonical forms**:

1. **`EXPR_POLY`**: A single `Polynomial*` — the fully expanded, like-terms-combined form.
2. **`EXPR_RATIONAL_FN`**: A numerator and denominator, both `Polynomial*`, reduced by their GCD.

After canonicalization, `simplify()` is literally just `return canonicalize(expr)`.

### 8.2 The recursive algorithm

`canonicalize` processes the expression tree bottom-up:

**Base cases:**
- `EXPR_CONST` with value `c` → polynomial with single term: `c*x^0`
- `EXPR_VAR` → polynomial with single term: `1*x^1`

**Recursive cases:**
- `EXPR_NEG` → canonicalize the operand, then negate all coefficients
- `EXPR_BINOP` → canonicalize both children, then apply the operation on the resulting polynomials

### 8.3 Worked example

Canonicalizing `(x + 1)^2`:

```
Input tree:
    POW
    / \
  ADD  CONST(2)
  / \
VAR  CONST(1)
"x"

Step 1: Canonicalize left child (ADD):
    Canonicalize VAR("x") → poly: [1*x^1]
    Canonicalize CONST(1) → poly: [1*x^0]
    Apply OP_ADD:
        poly_add([1*x^1], [1*x^0]) → [1*x^1, 1*x^0]
    Result: EXPR_POLY representing (x + 1)

Step 2: Canonicalize right child (CONST(2)):
    → poly: [2*x^0]

Step 3: Apply OP_POW with integer exponent 2:
    lp = x + 1 (the polynomial)
    exp = 2

    result = copy of lp = x + 1
    iteration 1 (i=1, i < 2):
        result = poly_multiply(result, lp)
        = (x + 1) * (x + 1)
        = x^2 + 2x + 1

Result: EXPR_POLY representing x^2 + 2x + 1
```

### 8.4 Rational function handling

When a division appears, canonicalization produces an `EXPR_RATIONAL_FN`. The `wrap_ratfn` helper tries to simplify:

1. If the denominator is the constant polynomial `1`, return just the numerator as `EXPR_POLY`.
2. Otherwise, compute `gcd(numerator, denominator)` and divide both by it.
3. If the GCD-reduced denominator is now `1`, return as `EXPR_POLY`.

**Example:** Canonicalizing `(x^2 - 1) / (x - 1)`:

```
Numerator poly: x^2 - 1
Denominator poly: x - 1

wrap_ratfn:
    gcd(x^2 - 1, x - 1) = x - 1 (degree > 0, so reduce)
    numerator / gcd = (x^2 - 1) / (x - 1) = x + 1
    denominator / gcd = (x - 1) / (x - 1) = 1
    Denominator is now 1 → return EXPR_POLY: x + 1
```

### 8.5 Mixed rational function arithmetic

When one operand is `EXPR_POLY` and the other is `EXPR_RATIONAL_FN` (or both are rational functions), the `EXPR_POLY` is lifted to a rational function with denominator `1`, then standard fraction arithmetic is applied:

```
a/b + c/d = (a*d + c*b) / (b*d)
a/b * c/d = (a*c) / (b*d)
a/b ÷ c/d = (a*d) / (b*c)
```

The result is then passed through `wrap_ratfn` for GCD reduction.

---

## 9. Polynomial Factoring

### 9.1 Pipeline

```
f ∈ Q[x]
  │  Yun square-free decomposition (gcds over Q)
  ▼
f = lc · a_1 · a_2^2 · … · a_k^k        a_i square-free, pairwise coprime
  │  per a_i: primitive integer part, then Berlekamp–Zassenhaus
  ▼
irreducible primitive integer factors with multiplicities, sorted
  │  content = lc(f) / Π lc(factor)^mult
  ▼
f = content · Π factor^mult   (exactly)
```

The convention is the standard one: factors are primitive integer polynomials with positive leading coefficient, and all scaling lives in `content`. So `2x^2 - 3x + 1` prints as `(2x - 1)(x - 1)`, and `x^2/2 - 1/8` as `1/8(2x + 1)(2x - 1)`.

### 9.2 Yun's square-free decomposition

With `a0 = gcd(f, f')`, `b = f/a0`, `d = f'/a0 - b'`, each pass computes `a_i = gcd(b, d)`, then `b ← b/a_i` and `d ← (d/a_i) - b'`. Part `i` collects exactly the factors of multiplicity `i`. The gcds use `poly_gcd_fast` (§9.3):

```
f = (x - 1)(x^2 - 2)^2
parts: [x - 1, x^2 - 2]   → multiplicities 1 and 2
```

### 9.3 Modular gcd and inverse (`modgcd.c`)

Euclid over Q has coefficient blow-up: the intermediate remainders' numerators and denominators grow far beyond the answer's. For a dense degree-30 denominator, that made the gcds in Yun's algorithm and the inverse in `reduce_monic` take over 80% of the time. `modgcd.c` computes images in F_p for word-size primes, from `2³¹ − 1` downward, and combines them by CRT.
- **Unlucky primes.** For a gcd, only images of the least degree are kept. A prime that divides the resultant of the cofactors gives a longer image: it is dropped, or it restarts the accumulation when it came first. For an inverse, a prime where `a` is not a unit modulo `M` is skipped, as is any prime that divides a leading coefficient.
- **Reconstruction.** Rational reconstruction (half-extended Euclid, `|n|, d ≤ √(m/2)`) is tried each time the prime count has grown by a quarter, which keeps its total cost proportional to the last try.
- **Check.** When two tries agree, the candidate is checked exactly over Q. A gcd candidate must divide both inputs: a monic common divisor has degree ≤ deg gcd, and no image has smaller degree than the true gcd, so this proves equality. An inverse candidate must satisfy `s·a mod M = 1`.

A NULL result after 4000 primes falls back to Euclid, so results are always exact. `poly_gcd_fast` uses the modular route when both degrees are ≥ 6. Tests exercise both kinds of unlucky prime: `x` with `x − p₁p₂` (stable but wrong until the check), and a run of many primes in which the fifth is unlucky.

Measured CPU time, main → this, on dense random denominators (outputs byte-identical): degree 15: 0.12 → 0.03 s; degree 20: 0.65 → 0.12 s; degree 25: 3.9 → 0.45 s; degree 30: 14.3/10.1 → 1.1/0.66 s (13–15×).

### 9.4 Berlekamp–Zassenhaus (`zx_factor.c`)

For a primitive, square-free `f ∈ Z[x]`:

1. **Choose a prime.** Try odd primes until five are usable (p does not divide lc(f), and f stays square-free mod p). Factor f mod each one and keep the prime giving the fewest factors. One factor mod p proves f irreducible.
2. **Factor mod p** (`poly_zp.c`). Distinct-degree factorization isolates the product of all degree-d factors as `gcd(x^(p^d) - x, f)`. Cantor–Zassenhaus then splits each product with `gcd(a^((p^d-1)/2) - 1, g)` for pseudo-random `a`. The generator has a fixed seed, so output is deterministic.
3. **Hensel lift** to `P = p^k > 2·|lc|·(n+1)·2^n·max|a_i|`, a loosened Mignotte bound. The target is `f / lc(f) mod P`. Factors are split into two halves recursively; each pair `g·h` is lifted linearly with Bézout coefficients `s·g + t·h ≡ 1 (mod p)`:
   ```
   e  = (target - g·h) / M  mod p
   g += M · (e·t mod g)      h += M · (e·s mod h)      M ← M·p
   ```
4. **Recombine.** For subset sizes 1, 2, …, form `lc(f) · Π u_i mod P` in the symmetric range and take its primitive part. Accept it **only if it divides f exactly in Z[x]**. A lifting bug can therefore only under-factor; it can never return a wrong factor.

Examples that exercise recombination: `x^4 + 1` and `x^4 - 10x^2 + 1` are irreducible over Q but split modulo every prime. `x^8 + 98x^4 + 1` splits into two quartics.

---

## 10. Equation Solving

### 10.1 Strategy

`solve_polynomial` factors first. Linear factors give exact rational roots. Every irreducible factor of degree ≥ 2 becomes an `IrrationalFactor`, holding its certified real-root intervals.

### 10.2 Real-root isolation (`roots.c`)

The method is Vincent–Collins–Akritas bisection driven by Descartes' rule of signs. Everything is exact integer arithmetic:

- A power-of-two Cauchy bound `B` maps the positive roots of `f(Bt)` and of `f(-Bt)` into `(0, 1)`.
- The number of roots in `(0, 1)` is bounded by the sign variations of `(t+1)^n · g(1/(t+1))`, computed with a reversal and a Taylor shift. A count of 0 drops the interval, 1 isolates it, and more bisects via `2^n·g(t/2)` and its shift by 1.
- An exact root at a bisection point is recorded as a degenerate interval.

`refine_root` then bisects an isolating interval with exact evaluation (`poly_eval_rat`) until it is narrower than 10^-12. The printed decimal is the truncated midpoint. A root below 10^-4 in size (`x³ − 10³⁰·x + 1` has one near 10^-30) is bisected further, until the interval keeps one sign and is 2^-40 of the root wide, and is printed with 10 significant digits in scientific form (`1.000000000e-30`, through GMP's `mpf`); tiny complex roots print their decimals the same way.

### 10.3 Output

- Rational roots: `x = 3/2`.
- Quadratic factors print exact radicals: `x = 1/2 - 1/2*sqrt(5) ~ -0.6180339887`, or `x = -1/2 +/- 1/2*sqrt(3)*i` for complex roots.
- Binomial and rescaled-cyclotomic factors (`known_roots`, §11.4) print every root exactly: real ones as `x = 2^(1/3) ~ 1.2599210498`, conjugate pairs as `x = ρcosθ +/- ρsinθ * i ~ (a +/- bi)`, e.g. `x = cos(2*pi/5) +/- sin(2*pi/5) * i` for `x^5 - 1`. The real approximations come from the certified intervals; the complex ones are evaluated in double precision, for display only.
- Other higher-degree factors print their real roots as `x ~ -0.6823278038` and the number of non-real roots: `2 non-real roots of (x^3 + x + 1)`.
- Isolation can return an interval whose endpoint is a neighbouring exact root (`(0, 4)` beside `[0, 0]` for `x(x-1)(x+1)`). `refine_root` then takes the sign just right of `lo` from `f'(lo)`, which is nonzero because `f` is square-free.

For compatibility, `Solutions` still exposes `irrational_roots` (doubles from the certified intervals) and `irreducible_factors` (factors that have non-real roots).

### 10.4 Gröbner bases (`groebner.h`, `gpoly.c`, `groebner.c`, `gbio.c`)

`groebner "f1, f2, ..." [--order lex|grlex|grevlex]` gives the reduced Gröbner basis over Q. This is the first step of solving polynomial systems; turning a lex basis into solutions is the next.

- **Terms (`gpoly.c`).** `GTerm` is an `mpq` coefficient with an exponent vector over the variables in use (at most 24) and its total degree. `GPoly` keeps its terms in descending order. `MPoly`, with its 26 slots and fixed lex order, is used only to parse the input.
- **Orders.** For x > y > z, lex compares exponents from the first variable; grlex compares total degree first; grevlex compares total degree, then the last variable that differs, the smaller exponent being larger. The test tells them apart on x·z against y²: lex and grlex put x·z first, grevlex y².
- **Buchberger (`groebner.c`).** Polynomials are kept monic over Q, so S-polynomials are m_i·f_i − m_j·f_j and reductions are f − c·m·g. A first version stayed fraction-free over Z, scaling f by the reducer's leading coefficient at every step; in lex its coefficients reached 237,000 bits where SymPy's basis has 190. Each new polynomial is fully reduced before joining the basis.
- **Pairs.** Pairs are taken by sugar, then the least lcm, in the degree orders, and by the least lcm (the normal strategy) in lex, where sugar picked pairs whose reductions swelled past the budget while SymPy finished in 0.1 s. Gebauer–Möller's update keeps a new pair only if no other new pair's lcm properly divides its own (the first of equal lcms is kept) and the leading monomials are not coprime. It drops an old pair (i, j) when lt(h) divides its lcm and the lcms with h differ from it (the chain criterion), and retires basis elements whose leading monomial lt(h) divides. At the end the basis is interreduced and sorted.
- **Budget.** Deterministic counts: 20,000 S-pairs, 20,000 terms and 200,000 coefficient bits. Past them the answer is a refusal with the reason, never a partial basis.
- **Text (`gbio.c`).** Each piece is read by the usual parser into a fraction over Q; a variable in a denominator is refused, and a number below is cleared. Every letter is a variable, ordered x first, then a to z (e and i are reserved by the parser). Output polynomials are primitive over Z with a positive leading coefficient, their terms in the chosen order.
- **Certificate (`groebner_certified`).** Every input reduces to 0, every S-pair of the result reduces to 0 with no criterion, and no term of one basis polynomial is divisible by another's leading monomial. The property test certifies about 180 random bases per seed in all three orders. For systems with finitely many solutions, it also checks that the number of monomials under the staircase is the same in lex and grevlex.
- **Benchmark (`tools/bench_groebner.py`, `bench/GROEBNER.md`).** Katsura-2..7 and Cyclic-3..6, generated from their definitions, and 20 seeded random systems, in grevlex (and lex up to 4 variables). Every basis is the same as SymPy's, compared exactly after both are written primitive. Katsura-6 takes 0.20 s against SymPy's 11.2 s, Cyclic-6 4.5 s against 46 s. Cyclic-7 is past the budget after 90 s; it needs F4 or modular methods.

### 10.5 Polynomial systems (`polysys.h`, `polysys.c`, `gquot.h`, `gquot.c`)

`solve "f1, f2, ..."` (a top-level comma, or any letter other than x) solves a system with finitely many solutions over C:

1. **The grevlex basis** (§10.4). `[1]` means no solution; a variable with no pure power among the leading monomials means infinitely many, refused with that reason.
2. **The quotient (`gquot.c`).** The standard monomials are found breadth first from 1 and sorted, D of them (at most 256). Normal forms become vectors of D rationals (`gp_normal_form`, which does not rescale, so it is linear). The multiplication matrices M_v hold NF(x_v·b_j) in column j and are built once.
3. **A separating element.** The candidates are each variable, the last first, then Σ m^i·x_i for m = 2, 3, .... A candidate's minimal polynomial comes from the Krylov sequence M_t^k·e_1, by incremental Gaussian elimination that keeps each row's combination of powers. When it has degree D and is squarefree, Q[x]/I ≅ Q[t]/(q) is reduced, so I is radical, and each x_v = h_v(t) is M_v·e_1 expressed in the powers of t. x + y does not separate x² = y² = 2, while x + 2y does.
4. **The radical,** only when no candidate works. Each variable's minimal polynomial is made squarefree and added (Seidenberg's lemma), and step 3 runs again. Multiplicities are dropped: `x^2, x*y, y^2` gives one point.
5. **Components.** q is factored over Q (`factorize`).
   - A linear factor gives a rational point.
   - A quadratic gives two points: t = P ± R·√M and h_v mod p = a + b·t, so x_v = (a + b·P) ± b·R·√M, or complex ones with `i`.
   - Degree 3 or more prints the h_v mod p and q in t, where t is named by its variable when it is one. Each real root's coordinates follow to 10 digits, the isolating interval refined 20 digits at a time until every h_v agrees at both ends to 10⁻¹⁴ relative (a degree-27 component's h_v carry thousand-digit coefficients). Then comes a count of the non-real roots.
6. **Certificate.** For every factor p: each input f(h(t)) ≡ 0 and ℓ(h(t)) ≡ t mod p, by products reduced mod p one at a time (raising the unreduced h_v to powers first took 35 of Katsura-6's 39 s). The factors' degrees must also add up to D. A failure refuses the whole answer.

Tests: rational points without shape position (`x^2-1, y^2-1`), a non-separating x + y, a triple point, infinitely many solutions, none, Cyclic-3's six complex points, and a quartic component. A property test builds systems from up to 4 known rational points (Π (x − a_k), y − L(x) with Lagrange's L) and checks that exactly those points come back. `tools/bench_polysys.py` (`bench/POLYSYS.md`) checks the counts against Katsura-n's 2^n, Cyclic-5's 70 and Bézout's bound for dense systems, and substitutes every printed point back at 50 digits (or 10 for decimals). All counts are right and all points satisfy their equations; Katsura-6 takes 16 s, Cyclic-5 0.16 s. SymPy's `solve_poly_system` runs past 60 s from Katsura-5 on, and returns too few solutions for many of the others.

### 10.6 Series and limits (`limconst.h/c`, `series.h/c`, `limit.h/c`)

`series "f" [point [order]]` and `limit "f" point [left|right]` expand f in t → 0+, with x = a + t (the right side), x = a − t (the left side), or x = ±1/t at ±∞.

- **Exact constants (`limconst.c`).** A coefficient is a fraction in letters (a `PFrac`), each letter one constant:
  - E = exp(g), where g is the gcd of the exp constants met;
  - P = π;
  - L_p = ln p for each prime p;
  - T = tan(θ/2), where θ is the gcd angle of the trig constants met, so that sin kθ and cos kθ are rational in T and sin² + cos² is 1 exactly.

  ln of a rational is factored into primes, so ln 4 is 2·L_2. sin and cos of q + r·π take r·π from the half-integer table. A constant that a base does not divide asks for a restart with the gcd (`multiple_of`), so sin 1 and sin 2 share T = tan(1/2) and the double angle holds. The letters are assumed algebraically independent; e and π are not known to be, and every CAS assumes the same. Signs come from exact rational interval bounds on the letters, refined from 64 to 4,096 bits: exp by Taylor with its rest bounded, π by Machin's formula, ln p by atanh series, and tan from sin and cos bounds. No double decides anything.
- **Series (`series.c`).** Σ c_k·t^((val + k)/n) for k < count, with an O(t^((val + count)/n)) order kept exact through every operation (`ser_add` and `ser_mul` take the smaller order, `ser_inverse` keeps the relative precision).
  - **exp, ln, sin and cos** go by Taylor series at the constant term c0, with u = a − c0 of positive valuation (`taylor`). The constants exp(c0), ln|c0|, sin c0 and cos c0 come from the field.
  - **Powers (1 + w)^r** are binomial, with c0^r from the field. A negative c0 with a fractional r is not real on that side (`CF_NOT_REAL`).
  - **Inverse functions** use f(a) = f(c0) + ∫ f'(a)·a' dt, which gives Puiseux exponents at branch points (asin near 1). atan of a pole is sign·π/2 − atan(1/a).
  - **Refusals:** a pole inside exp, sin or cos (an essential singularity), and ln of a non-zero valuation (a log term) are refused here. Those inside exp and ln go to Gruntz's algorithm (§10.7); sin and cos of a pole oscillate.
- **Driver (`limit.c`).** It expands bottom-up at a working precision of W terms per leaf. W doubles, up to 256, when leading terms cancel and too few terms survive (`SER_MORE_TERMS`), and the expansion restarts when a constant needs a finer base. An identically zero part would never end the retries, so f is first tested for zero: its rational form, or for exp/sin/cos the canonical form of `simplify_exp`.
- **Limits.** The leading term c·t^e gives 0, c, or ±∞ by the sign of c. Both sides are computed unless one is asked for. Different sides print "no limit: L from the left, R from the right", which is a proof. A side that is not real is reported with the other side's value.
- **Series text.** Terms ascend with signs apart: `x - 1/6*x^3`, `1/(3*x^3)` at ∞, `(x - pi)^2`.

Tests: the cases that tell designs apart (depth with a retry, an identically zero part, the sides at 0, constants at 1, e at ∞ through 1/x, the refusals), and series of f′ against the derivative of f's series for random compositions (48 per seed, exact).

### 10.7 Gruntz's algorithm (`gruntz.c`, `limlower.c`)

When a side's series refuses, `side_text` in `limit.c` calls `gruntz_side`. It does not do so for a side that is not real, or for parameters. The steps:

- **To +∞.** x = a ± 1/x at a point, x = −x at −∞.
- **Normalization.**
  - b^v with x or an irrational constant in v becomes exp(v·ln b). The base must be proved eventually positive; a negative one is refused as not real.
  - ln(u^c) becomes c·ln u, and ln(exp(g)) becomes g.
  - asinh and acosh of an argument tending to ±∞ become logarithms, ±ln(±u + sqrt(u² ± 1)), signed so that nothing cancels.
- **The most rapidly varying set (`mrv`).**
  - x is a candidate, and so is exp(g) when g → ±∞ (a recursive limit).
  - Two sets compare by lim ln|a| / ln|b|: ∞ keeps a, 0 keeps b, and a finite nonzero value joins them.
  - When x is in the set, the expression moves up (x → exp(x), ln(exp(g)) folded to g), and the set moves with it. Computing the set again would compare x with exp(x) through ln(x)/x, which comes straight back here.
- **The rewrite.**
  - ω = exp(±g) → 0+, for an element whose argument holds no other element.
  - Each element exp(a) becomes exp(a − k·G)·ω^k, where k = lim a/G is a constant. A rational k keeps the dense series. An irrational k (3^x against exp(x): k = ln 3) switches the whole expansion to the sparse series below.
  - In `limit.c` (`omega_lead`), x is then the fraction's own x, a constant in ω. ln of t^e·b is e·G + ln b, and an irrational power of a series with a nonzero leading power of ω is refused (it would be an irrational power of ω).
- **Irrational exponents (`gseries.c`).** When some k is irrational, f is expanded as Σ c_i·ω^(e_i) + O(ω^order), sparse, with each exponent a constant of the field (ln 3/ln 2 is L_3/L_2).
  - Terms are sorted by exponent: rationals are compared directly, others by the exact sign of the difference. An undecided order is refused.
  - Products collect all pairs and keep the smaller of the two orders, order(a) + lead(b) and order(b) + lead(a).
  - Inverse, ln, powers, exp, sin and cos split a = c0·ω^e0·(1 + u) (or c0 + u) and sum Taylor series in u, whose exponents are positive. The sum stops when a power of u has no term below the order, which is min(u's, rel); rel, the relative precision past the leading term, runs 2, 4, 8, 16.
  - A subexpression free of ω's class is a constant in ω. It goes through the dense machinery (`constant_of`), with all its atoms and constants.
  - The proofs are the same as on the dense path: c0 with slower letters is proved nonzero before an inverse, ln or power, and the leading coefficient before it is read.
  - Inverse functions of an expression in ω are refused on this path.
- **Coefficients (`limlower.c`).** Slower functions are letters (atoms) for exp, ln, tan(c/2), atan or a q-th root of a coefficient, kept exact where cheap:
  - exp of a sum is a product, with the constant part through the field, exp(k·ln u) = u^k, and one sign per argument;
  - ln of a polynomial splits into its content, its monomial letter by letter (ln(exp(a)) = a), and one atom for the rest;
  - sin and cos share tan(c/2), so sin² + cos² = 1;
  - exp of a constant outside the field (exp(e)) is an atom, positive by form.
- **Signs.** `cf_sign` on a coefficient with atoms calls back into the algorithm (`sign_inf`). A rational function of x is signed by its leading coefficients. A positive form (exp, x, and sums, products and quotients of positive terms) is signed at once.
- **Soundness.** Letters for functions that are not independent (ln(2x) beside ln x, sqrt(x)² beside x) can make a zero coefficient look nonzero. So every coefficient with slower letters is proved nonzero by its recursive sign before it is used as the leading term, divided by (`quotient`, negative powers in `cf_power`, the binomial and ln series, the inverse functions' 1 ± a²), or put under ln or a fractional power. A zero function never gets a sign, so it is always refused. The test spells hidden zeros four ways (a quotient, a power −1, ln, sqrt) and requires the limit without the zero, or a refusal. That test found the one unguarded path: the power −1.
- **Budgets.** Results are memoized by printed form within one limit, failures included. Calls are capped at 3,000 and depth at 30, the series in ω at 32 terms, and its coefficients at a weight of 100,000 (terms × degree in x, roughly what their gcds cost). Past that cap the limit is refused: `x^1000/((x + 1)^1000 + exp(-x))` takes 0.8 s to refuse instead of 20 s to answer. Neither terms nor degree alone is the right measure: a deep test_gruntz case passes through coefficients of more than 800 terms in 0.3 s, and another through x^300. The deepest benchmark cases take about 40 calls.

Tests: essential singularities, log terms, three levels of nested exponentials, exp(e) as a value, ln of powers, asinh at −∞, irrational ratios (x^ln 3/x, (2^(x+1) + 3^(x+1))/(2^x + 3^x), (3^(1/x) + 5^(1/x))^x at 0+, a triple exponential with ratio e), and the refusals: oscillation, a negative base, and hidden zeros (0 or refused; on the sparse path too). `tools/crosscheck_limits.py` compares random exp/ln/power expressions at +∞ and 0+ with SymPy. Over 600 cases in four seeds, 519 agree, 0 disagree and 73 are refused. With 2^x, 3^x and 5^x added as leaves, 504 agree and 0 disagree.

`tools/bench_limits.py` (`bench/LIMITS.md`) runs every `assert limit(...) == value` and `gruntz(...)` in SymPy's test_limits.py, test_demidovich.py and test_gruntz.py that is in our language: 259 limits, 197 right, 0 wrong, 62 refused (102 right before Gruntz's algorithm, 184 before irrational exponents). The refusals are mostly oscillation (bounded sin and cos at ∞, for which SymPy's own answers are AccumBounds), complex values, and √2-type constants. SymPy's `zoo` is counted equal to "no limit" only when both sides are infinite.

An earlier version of the benchmark tested whether a function was allowed with `type(a).func`, a property object, so every limit containing a function was silently left out. Its table (51 limits) covered only expressions without functions.

---

## 11. Symbolic Calculus

### 11.1 Differentiation

`differentiate()` first canonicalizes the input expression, then dispatches:

**Polynomial case:** Delegates to `poly_derivative`, which applies the power rule term-by-term.

**Rational function case:** Applies the quotient rule:

```
d/dx(f/g) = (f'g - fg') / g^2
```

**Example:** Differentiating `(x^2 + 1) / (x - 1)`:

```
f  = x^2 + 1     f' = 2x
g  = x - 1       g' = 1

Numerator: f'g - fg' = 2x(x-1) - (x^2+1)(1)
         = 2x^2 - 2x - x^2 - 1
         = x^2 - 2x - 1

Denominator: g^2 = (x-1)^2 = x^2 - 2x + 1

Result: (x^2 - 2x - 1) / (x^2 - 2x + 1)
```

The result is then passed through `wrap_ratfn` which attempts GCD reduction. In this case, the GCD of the numerator and denominator is 1, so no simplification occurs.

### 11.2 Integration (`integrate.c`)

For `N/D`:

1. **Polynomial part.** Divide: `N = q·D + r`, and integrate `q` term by term.
2. **Rational part: Hermite reduction** (Mack's linear version; Bronstein, *Symbolic Integration I*, §2.2). This needs only gcds and the extended Euclidean algorithm, no factoring:
   ```
   Dm ← gcd(D, D'), Ds ← D/Dm
   while deg Dm > 0:
       Dm2 ← gcd(Dm, Dm'), Dms ← Dm/Dm2
       solve B·(-Ds·Dm'/Dm) + C·Dms = A
       A ← C - B'·Ds/Dms,  g ← g + B/Dm,  Dm ← Dm2
   ```
   The result is `∫ r/D = g + ∫ a/Ds` with `Ds` square-free. **The identity `g' + a/Ds = r/D` is checked exactly before use.**
3. **Logarithmic part.** Factor `Ds` into irreducibles `P_i`. Then `a/Ds = Σ A_i/P_i`, where `A_i` comes from `s·Q_i + t·P_i = a` and `Q_i = Ds/P_i`. Per factor:
   - `deg P = 1`: `k/(αx+β)` → `(k/α)·ln|αx+β|`
   - `deg P = 2`, numerator `Bx + C`: `B/(2a)·ln|P|` plus `K·∫1/P` with `K = C − B·b/(2a)` and `D = b² − 4ac`:
     - `D < 0`: `(2/√−D)·atan((2ax+b)/√−D)`
     - `D > 0`: `(1/√D)·ln|(2ax+b−√D)/(2ax+b+√D)|`
   - `deg P ≥ 3`: Lazard–Rioboo–Trager (`logpart.c`, `subres.c`); see §11.3.

```
∫ 1/((x-1)(x^2+1)) = 1/2 * ln(abs(x - 1)) - 1/4 * ln(abs(x^2 + 1)) - 1/2 * atan(x)
∫ 1/(x^2+1)^2      = 1/2x / (x^2 + 1) + 1/2 * atan(x)
∫ 1/(x^2-2)        = 1/4 * sqrt(2) * ln(abs((x - sqrt(2)) / (x + sqrt(2))))
```

The formulas here write `ln|u|`; the program prints it as `ln(abs(u))`, which nests and is easy for other tools to parse.

```
∫ 1/(x^3-2)        = RootSum(108t^3 - 1, t -> t * ln(x - 6t))
∫ x/(x^4+1)        = 1/2 * atan(x^2)
```

### 11.3 Lazard–Rioboo–Trager (`logpart.c`, `subres.c`)

For `∫ a/d` with `d` square-free, `deg a < deg d` (Bronstein, *Symbolic Integration I*, §2.5–2.8):

1. **Resultant.** `R(t) = res_x(d, a − t·d')`. Its roots are exactly the coefficients of the logarithms.
2. **Square-free split.** `R = Π Q_i^i`. Each nonconstant `Q_i` contributes `Σ_{Q_i(α)=0} α·log S_i(α, x)`. Here `S_i` is `d` when `i = deg d`, and otherwise the subresultant of degree `i` of `(d, a − t·d')`.
3. **Lazard–Rioboo normalization.** For the square-free parts `A_j` of `lc_x(S_i)`, divide `S_i` by `gcd(A_j, Q_i)^j`. This guarantees `S_i(α, x)` has the right degree at every root `α`.
4. **Per irreducible factor `M` of `Q_i`**, reduce `S_i` mod `M` and make it monic in x:
   - `deg M = 1`: `α·ln|S(α, x)|` with `α` rational.
   - `deg M = 2`, `α = p ± r√m` real: `p·ln|U² − mW²| + r√m·ln|(U + √m·W)/(U − √m·W)|`, with `S = S0 + t·S1`, `U = S0 + p·S1`, `W = r·S1`.
   - `deg M = 2`, `α = p ± r√m·i`: `p·ln|U² + mW²|` plus the arctangent part. For `m = 1` that part is `r·LogToAtan(U, W)`. Rioboo's recursion turns `i·log((A+iB)/(A−iB))` into a sum of `atan(poly)` terms that are continuous on the real line. Otherwise it is `−2r√m·atan(√m·W/U)`.
   - `deg M ≥ 3`: an exact `RootSum(M, t -> t * ln(S(t, x)))`.

**Subresultant chain.** `rt_chain` (`subres.c`) computes every `S_j` of `d` and `g = a − t·d'` over Q[t] in one subresultant pseudo-remainder sequence (Ducos 2000). With `A = S_d` regular (principal coefficient `s`) and `B = S_{d−1}` of degree `e`, δ = d − e: Lazard's shortcut gives `S_e = (lc(B)/s)^(δ−1)·B` (the `S_j` in between are zero), and `S_{e−1} = prem(A, −B) / (s^δ·lc(A))`. Every division is exact in Q[t] and asserted. The resultant is `S_0`. `test_subres_ref.c` keeps the definition (Sylvester-submatrix determinants evaluated at integer `t` and interpolated) as a test oracle, and `test_prop_subres_chain` checks the two agree exactly, including defective chains such as `1/(x^6+2)`. The chain is 6–90× faster than the determinants on degrees 8–25. For dense denominators, `reduce_monic`'s inverse of `lc(S)` modulo `M(t)` and the square-free gcds were the remaining cost. They are now modular (§9.3), for a 13–15× speedup at degree 30.

A final pass merges like terms (`c1·f + c2·f`), so cancelling arctangents disappear: `∫ x^2/(x^6+1) = 1/3 * atan(x^3)`.

**How it is verified.**
- When there is no `RootSum`, the test suite differentiates every antiderivative symbolically and compares it exactly with the integrand.
- A `RootSum`'s derivative at a rational point `x0` is `Σ α·S_x(α,x0)/S(α,x0)`. That equals the trace `Tr(t·S_x·S⁻¹ mod M)`, computed exactly from Newton power sums, so `RootSum` answers are also compared exactly at six rational points.
- `crosscheck_sympy.py` rechecks every `RootSum` answer at 60 digits.

### 11.4 Expanding RootSum when the roots are known (`rootform.c`, `surd.c`)

`RootSum` is exact but unfamiliar, so `integrate()` rewrites it into real `ln`/`atan` terms with radicals whenever the roots of the denominator factor `P` are known exactly. `integrate_rootsum()` skips this step and is what the exact tests use.

**When.** After LRT, only for a factor whose result contains a `RootSum`, so compact LRT answers such as `∫ x/(x^4+1) = 1/2 * atan(x^2)` are kept. `P` must be one of two shapes:
- **binomial** `p·x^n + q`: the roots are `ρ·e^(iπj/n)` with `ρ = |q/p|^(1/n)`, and `j` even or odd by the sign of `−q/p`;
- **rescaled cyclotomic in `x^s`**: `P(x) = Q(x^s)` with `Q = q_m·b^m·Φ_N(y/b)` and `b` rational. The roots are every `s`-th root of every `b·ζ_N^k` with `gcd(k, N) = 1`. Examples: `x^5 − 1`, `x^6 + 1`, `x^4 + 2x^2 + 4 = 4Φ_3(x^2/2)` (from `x^6 − 8`), and `x^6 + 3x^3 + 9`.

Anything else stays `RootSum`. For example, `x^5 + x + 3` has Galois group S5, so its roots have no radical form, and the Capelli factors `x^4 ± 2x^2 + 2` of `x^8 + 4` hold only some of the roots of a binomial.

**How.** For `h = a·(P')⁻¹ mod P`, `∫ a/P = Σ_r h(r)·ln(x − r)`:
- **Real root `r = ±ρ`:** gives `h(r)·ln|x − r|`.
- **Conjugate pair `r = ρe^(±iθ)`, `0 < θ < π`:** with `h(r) = H_re + i·H_im`, gives `H_re·ln(x² − 2ρcosθ·x + ρ²) − 2·H_im·atan(cscθ/ρ·x − cotθ)`. The atan argument is a polynomial in `x`, so it is continuous and needs no Rioboo step.
- **`H_re` and `H_im`:** both are `Σ_k h_k·ρ^k·cos/sin(kθ)`, sums of exact monomials.

**Exact constants (`surd.c`).** A `Mono` is `c · m^e · sqrt(s) · trig(angle·π)`:
- `R^e` is put in canonical form by extracting perfect powers, so `(1/1492992)^(1/6) = 2^(1/6)/12`.
- Trig values at multiples of π/6 and π/4 come from a table, so `cos(π/6) = sqrt(3)/2`. Other angles stay symbolic, folded into `(0, π/2)`, and print as `cos(2*pi/5)`. They are an `EXPR_TRIG` node. Values such as `cos(π/5) = (1 + √5)/4` are kept as `cos(pi/5)` on purpose, because it shows where the value comes from: the roots of `x^5 + 1` lie at angles kπ/5.
- **Square roots merge.** A square root goes into the radical slot when it is empty or already a square root, and squares move into `c`: `sqrt(2)·sqrt(3) = sqrt(6)`, and `sqrt(6)·sqrt(3) = 3·sqrt(2)` (for `x^6 + 216`). Beside a radical that is not a square root it stays separate, as `2^(1/12)·sqrt(3)`, unless it has the same base: `2^(1/4)·sqrt(2) = 2^(3/4)`.
- Like monomials are merged.

**How it is verified.**
- The C tests can't recognize radical and trig forms exactly, so they check these answers in double precision instead. The derivative is a 5-point stencil, taken only at points where two step sizes agree, which skips points near poles.
- `test_reg_integrate_radicals` pins five outputs.
- `test_prop_integrate_radicals` draws random `c·x^n ± e` and `x^(sN) ± b^N` denominators.
- `test_prop_integrate_derivative` checks `integrate_rootsum` exactly and `integrate` numerically.
- `crosscheck_sympy.py` adds a stream of binomial and cyclotomic integrands and checks them at 60 digits.

### 11.5 Definite integrals (`definite.c`, `constfold.c`)

`./polysolver integrate "f" a b` with rational bounds, or `inf`/`-inf` (also `oo`/`-oo`):

1. **Divergence.** If the denominator has a root in `[a, b]`, the integral diverges (every pole of a rational function has order ≥ 1). This is decided exactly: zero tests at `a` and `b`, then isolating intervals refined until each root is clearly inside or outside. An infinite side imposes no condition on the roots there. With an infinite bound, the integral converges only when `deg den ≥ deg num + 2`, since `f ~ c·x^(deg num − deg den)` far out.
2. **Antiderivative.** `F = integrate(f)`. If it contains a `RootSum`, only the numeric value is given: its complex logarithms have branch cuts, so `F(b) − F(a)` would not be trustworthy.
3. **Evaluation.** `expr_at` substitutes `x = a` and `x = b` and folds the constants exactly (`constfold.c`):
   - products collect their rational factor, and integer square roots multiply into one, with squares pulled out: `sqrt(2)·sqrt(6) = 2·sqrt(3)`;
   - sums collect their rational part and merge like terms;
   - `ln|c·m^e·…|` splits into logs of rationals, which merge when their coefficients are integer multiples (`-ln(3) + 2ln(2) = ln(4/3)`);
   - `atan` takes its exact values at `0`, `±1`, `±sqrt(3)`, `±1/sqrt(3)`, `±(sqrt(2) ∓ 1)` (π/8, 3π/8) and `±(2 ∓ sqrt(3))` (π/12, 5π/12), and `atan(−u) = −atan(u)`;
   - **Q(√m) arithmetic** (`qsurd.c`): a constant `p + q·sqrt(m)` with rational `p`, `q` is parsed into a `QSurd`, which supports `+ − · /`, an exact sign, and integer square roots in Z[√m]. In a folded sum, ln and atan terms whose arguments lie in one Q(√m) and whose coefficients share the same non-rational factor combine pairwise:
     - Coefficients in a ratio `p/q`, with `|p|, q ≤ 64`, merge as `(c/q)·(q·fn(u) + p·fn(v))`.
     - Logs: `q·ln|u| + p·ln|v| = ln|u^q·v^p|`. Surd logs merge only at integer ratios (`q = 1`). A fractional ratio would give arguments like `(1+√2)³ = 7+5√2`, whose cube root is not detected.
     - Atans add one at a time, tracked exactly as an angle `atan(w) + n·π/2`: `atan(w) + atan(v) = atan((w + v)/(1 − wv))`. This adds `sign(w)·π` when `1 − wv < 0`, and gives exactly `sign(w)·π/2` when `1 − wv = 0`. So `atan(1+√2) − atan(1−√2) = π/2` and `2·atan(1/3) = atan(3/4)`. The total angle fixes `w` and `n`, so a merged sum prints one way.
   - **Canonical log arguments.** Every `ln|g|` with `g` in Q(√m) is rewritten so that `g > 1` and has coprime integer parts, then reduced further:
     - a factor `√m` is split off while `m` divides `p`: `2+√2 = √2·(1+√2)`;
     - when `p` or `q` is negative, the conjugate is used instead: `ln g = ln|N| − ln|ḡ|`, with `N = p² − q²m`. So `ln(−1+3√2)` becomes `ln(17) − ln(1+3√2)`, and conjugate arguments print alike;
     - a square root is taken while `g` is a perfect square in Z[√m]: `3+2√2 = (1+√2)²`;
     - rational logs are written with `v > 1` and with perfect powers taken out: `ln(1/17) = −ln(17)`, `ln(485809) = 2·ln(697)`.

     Each rewrite splits off rational logs. Then terms are sorted: logs, atans, the rest, then multiples of π, ordered by printed form within each group. So `∫₀¹ 1/(x⁴+1) = 1/4·√2·ln(1+√2) + 1/8·√2·π`, and the integral over `[−1, 0]` prints the same.

     Check: for even integrands, `[a, b]` and `[−b, −a]` print identically in all 452 tested pairs.

     Surd logs are merged only with surd logs, and rational logs only with rational ones, since a merged surd log splits off rational logs and mixing the kinds would cycle. Merging ends because:
     - nothing creates an unnormalized log or a new surd log;
     - each surd merge removes a surd log;
     - each rational-log or atan merge removes a term of its own kind and adds no other.

     Pairs are tried in both orders, since a surd-log merge needs `c_j/c_i` to be an integer. The printer drops `abs` for a constant argument it can prove positive.

     Values in two radicals at once, such as `cos(π/12) = (√6+√2)/4`, or in a radical other than a square root, such as `2^(1/4)`, are left unmerged.
4. **atan jumps.** LRT can produce `atan(N/(c·W))`, for example `∫ (x²+1)/(x⁴+3x²+1) = 1/5·sqrt(5)·atan((x² − 1)/(sqrt(5)·x))`. This jumps by `±π` where `W` crosses zero. Each root of `W` inside `(a, b)` is isolated exactly, and the jump's direction is read from the sign of the argument on either side. The correction is `∓π` times the term's coefficient. A root of `W` at a bound uses the one-sided limit `±π/2`.
5. **Infinite bounds.** A term's limit comes from the leading behaviour of its argument, `u ~ L·x^d`. `expr_lead` in `constfold.c` finds it structurally: it handles `+ − · /` and integer powers, folds x-free subtrees as constants, and fails if the leading terms cancel. Then:
   - `c·atan(u)`: tends to `±c·π/2` when `d > 0`, with sign `sign(L)·(±1)^d`. It tends to `c·atan(L)` when `d = 0`, and to 0 when `d < 0`.
   - `c·ln|u|`: tends to `c·ln|L| + c·d·ln|x|`. The `ln|x|` parts sum to `(Σ cᵢdᵢ)·ln|x|`, which must vanish because the integral converges. So each log contributes `c·ln|L|`, and the logs of `1/(x²−1)` on `[2, ∞)` leave `1/2·ln(3)`.
   - A rational term from Hermite reduction is proper, so it tends to 0.
   - The atan jump count uses every root of `W` on the infinite side.
6. **Check.** The exact value is evaluated in double precision and compared with adaptive Simpson quadrature of `f`. The range is first cut at the real critical points of the denominator, the roots of `den'` isolated exactly. A complex pole close to the real axis makes a narrow peak at such a point. Without the cut, uniform pieces could step over the peak, or the half-line map could squeeze it to nothing: `1/((x−1000)²+1)` on the whole line was the failing case. Each piece is integrated in two halves, and each half has `f` Taylor-shifted exactly, in rationals, to its own end, so `f(o + u)` is evaluated with `u` small. Near the peak of `1/((x−50)² + 10⁻⁴)`, the expanded `x² − 100x + 2500.0001` would cancel catastrophically in double precision. Shifted, it becomes `u² + 1/10000`. A half-line beyond the outermost cut is mapped onto `t ∈ [0, 1]` by `u = ±(1−t)/t`, `du = dt/t²`. This is smooth because `|den|` is monotone there. It is bounded because `f = O(1/x²)`, and its value at `t = 0` is `lim x²f(x)`. With no cut, the whole line is split at 0. Every window starts from 64 pieces. The tolerance is relative 1e-10 of the summed rough estimate over all windows, not of each window, so a window where `f` is tiny is not driven into round-off. One budget of 4,000,000 evaluations is shared by all windows. Each window converts its numerator and denominator to doubles once (`DPoly`, Horner with the same rounding as `poly_evaluate`), not on every evaluation. The shift is not always the better basis: x^100 shifted to 1 is (1 + u)^100, whose binomial coefficients cancel catastrophically. So each polynomial is evaluated either shifted or in its own coefficients at o + u, whichever has the smaller Horner error bound `Σ|c_i|·|t|^i` at the window's far end (`Near`), and the shift is computed only up to degree 32 (it costs O(deg²) big rationals; x^99999 on [0, 1] used to hang). A finite window wider than 64 peak scales is cut geometrically from its origin, [0, s], [s, 2s], [2s, 4s], …, where s is half the least `|c_0/c_k|^(1/k)` of the denominator expanded at the origin, a lower bound on the distance to its nearest root: `1/(x²+1)` on [0, 1e40] and `1/(x²+1e-300)` on [0, 1] were lost among uniform pieces. When the exact value itself is beyond double range (`x²` on [0, 1e200]), there is nothing to compare, and the value is given with a note. If the exact and numeric values disagree by more than 1e-8 (relative), only the number is reported, with a note. The test suite asserts that this never happens on generated inputs.

   Roots at a finite end of the range are divided out before isolation (`roots_in`). Bisection mids are dyadic, so a root such as `−2/3` sitting exactly on a bound would never be separated from it.

Example: `∫_{-1}^{1} (x²+1)/(x⁴+3x²+1) dx = 1/5 * sqrt(5) * pi`. The naive `F(1) − F(−1)` would be 0, because the atan jump at `x = 0` would be missed.

Infinite examples: `∫_{-∞}^{∞} 1/(x⁴+1) = 1/2 * sqrt(2) * pi`, `∫_0^∞ x/(x³+1) = 2/9 * sqrt(3) * pi`, `∫_{-∞}^{∞} 1/(x⁶+2) = 1/3 * 2^(1/6) * pi`.

**Exponential sums and bounds q·π** (`definite_exp`). The same steps apply when f has exp, sin or cos, or a bound is a rational multiple of π (`pi`, `-pi/2`, `3pi/4`, parsed by `parse_endpoint`). f must be an exponential sum `c_0 + Σ c_w·e^w` (§11.7: no `ln`, no sum in a denominator). `expsum_shape` reports c_0, the product of the coefficient denominators, and, at each end, whether every `w ≠ 0` has `Re w → −∞`. The differences from the rational case:
1. **Poles.** A root of a coefficient denominator in `[a, b]` is not necessarily a pole, because the terms can cancel: `sin(x)/x` and `(x·cos(x) − sin(x))/x²` are finite at 0. Such a range is reported as unsupported. When f = c_0 is a rational function, the root is a real pole, and divergence is reported as before.
2. **Infinite ends.** An end at ±∞ is accepted only when every `w ≠ 0` has `Re w → −∞` there.
   - Then each term `y_w·e^w` of F tends to 0, since its coefficients are rational and `y_w ≠ 0` only for those w.
   - c_0 must decay like `1/x²`, as in step 1. Otherwise F's rational part is unbounded while the rest tends to 0, so the integral diverges.
   - An oscillating term with a decaying coefficient, such as `cos(x)/x` on `[1, ∞)`, gives a conditionally convergent integral. Quadrature cannot confirm it, so it is reported as unsupported. So is a growing term (`exp(x)` on `[0, ∞)`): no divergence is claimed there.
3. **q·π.**
   - In the span, q·π is replaced by `q·PI_50`, where `|π − PI_50| < 10⁻⁵⁰`. A polynomial with rational coefficients never vanishes at q·π, since π is transcendental.
   - So it is enough that the band `q·PI_50 ± (|q| + 1)·10⁻⁴⁹` holds no root of the pole polynomial, of an atan argument's denominator (for jumps), or of the other bound (for the order). `clear_of_bands` checks this exactly, and the result is reported as undecided otherwise.
4. **Evaluation.** `expr_at_pi` evaluates F at q·π exactly (`constfold.c`):
   - a polynomial p becomes `Σ c_k·q^k·π^k`, so π lands in the multiple-of-π slot and `π^k` becomes a factor;
   - `sin/cos(r·π)` takes `surd.c`'s table value (`trig_value`: `cos(π/3) = 1/2`, `sin(3π/4) = sqrt(2)/2`), and stays symbolic off the table (`sin(pi/5)`);
   - `sin/cos(a + r·π)` with 2r an integer is a quarter-turn shift: `sin(a + π) = −sin(a)`, `cos(a + π/2) = −sin(a)`;
   - other arguments stay symbolic (`cos(pi^2)`, `exp(pi)`);
   - at rational points, `exp(0) = 1`, `sin(0) = 0`, `cos(0) = 1`, `sin(−r) = −sin(r)` and `cos(−r) = cos(r)`.
5. **Antiderivative.** F comes from `integrate_exp`, or from the rational integrator when f = c_0. Without an elementary antiderivative, or when the integrator does not reach f, only the number is given: `∫₀¹ exp(−x²) ~ 0.7468241328`.
6. **Check.** Quadrature runs on `expr_eval(f)`: one window for a finite range, or half-lines mapped onto `[0, 1]` from the finite end (from 0 for the whole line). The value at `t = 0` is 0 because f decays exponentially. The exact value must agree to 10⁻⁸, relative to the larger of the value and the rough `∫|f|`. F(b) − F(a) can cancel to 0 while f reaches hundreds: D(Σ r·e^{−x}·sin/cos) on `[−π, ∞)` was the failing case.

Examples: `∫₀^π x·sin(x) = pi`, `∫₀^π x²·sin(x) = pi^2 − 4`, `∫₀¹ x·exp(x) = 1`, `∫₀^∞ x·exp(−x)·sin(x) = 1/2`, `∫₀^π cos(x + 1) = −2·sin(1)`, `∫₀^π 1/(x − 4) = ln|4 − π| − 2·ln(2)`.

Tests:
- `test_reg_definite_exp` pins 19 values, 2 numeric-only values and 6 refusals.
- `test_prop_definite_exp` integrates `D(Σ r(x)·exp(−x)·sin/cos(kx))` over random bounds `q·π` (q a multiple of 1/4) and `[q·π, ∞)`. It checks that each value equals `F(b) − F(a)` numerically and that every sin/cos is folded away.
- The SymPy `check_definite_exp` stream compares with `mpmath.quad` to 28 digits on rational, q·π and infinite bounds, and also checks the refusals at infinity. In 300 cases (seeds 100–399) there were 0 failures: 201 exact values, 42 numeric-only (with `exp(−x²)`), and 57 refusals at a non-decaying infinite end.

**A sum of exp or sin/cos in a denominator** (`definite_tower`, `deftower.c`). When `expsum` rejects a divisor with several terms, f is converted to `N/D` in one tower, θ = exp(v) or θ = tan(H) (§11.6, §11.8). Only finite ranges are taken: F may have infinitely many crossings on an infinite one, and terms such as `x − ln(exp(x) + 1)` cancel there. Then:
1. **Supported shape.** The coefficients of D must be constants, and the coefficients of N must have x-denominators with no root in `[a, b]`.
2. **tan(H).** H must be linear, `h1·x + h0`. All special points are of the form `α + β·π`, with `α = −h0/h1`.
   - **θ = ∞** at `H = π/2 + kπ`. f has a pole there when `deg N > deg D`. Otherwise these are the crossings where F may jump.
   - **θ = 0**, when `D(0) = 0`, at `H = kπ`. For k ≠ 0 the point is transcendental, so it is a pole (see the argument below). For k = 0 the point α is rational. There N is evaluated exactly: if it is nonzero, the point is a pole; if it is zero, the case is unsupported. `(x+1)/sin(x+1)` on `[−2, 0]` is finite.
   - These points are compared with the bounds exactly when their π parts agree, and otherwise with π to 50 digits. That leaves no tie at bounds such as π.
   - **Other real roots r of D** are at `H = atan(r) + kπ`. They are located in double precision from isolating intervals of width 10⁻¹⁵. A point within a relative 10⁻⁹ of a bound is reported as undecided.
3. **exp(v).** Only positive roots r of D matter, since `exp(v) > 0`.
   - r = 1 gives the rational point `−v0/v1`, tested exactly as above: `x/(exp(x) − 1)` on `[−1, 1]` is unsupported, not divergent.
   - Other roots are at `(ln r − v0)/v1`, located in doubles.
   - A nonlinear v with any positive root is unsupported.
4. **Why a root of D is a pole.** For algebraic r ∉ {0, 1}, `atan(r) + kπ` and `ln(r)` are transcendental by Lindemann–Weierstrass: `e^{2i·atan r} = (1 + ir)/(1 − ir)` and `e^{ln r} = r` are algebraic. So the point x is transcendental.
   - `N(·, r)` is a nonzero rational function with algebraic coefficients. If it vanished identically, the minimal polynomial of r over Q(x), which is its minimal polynomial over Q, would divide both N and D, but they are coprime.
   - So `N(x, r) ≠ 0`, and f has a pole of order at least 1, which is not integrable. The same holds for θ = 0 with k ≠ 0 (x is a nonzero rational multiple of π plus α), and for θ = ∞ with `deg N > deg D` (there `lc(N)` is a nonzero rational function at a transcendental x).
   - Quadrature cannot catch a wrong divergence verdict, so this argument is what such a verdict rests on.
5. **Jumps.**
   - Only `atan(P(tan H))` terms of F jump at a crossing. Where f is finite, the logs' `n·ln|θ|` parts cancel with `ln|cos H|`, so they do not jump.
   - Each crossing inside the range adds the jump read from the argument's sign on either side, as for the atan poles in step 4.
   - At a bound that is a crossing, atan terms take `±π/2` from the inside, and proper fractions in tan(H) tend to 0. A log of tan(H) or of cos(H) there leaves only the number.
   - Example: `∫₀^{2π} 1/(2 + cos x) = 2/3·√3·π`, because `2/√3·atan(tan(x/2)/√3)` drops by `2π/√3` at π. Over `[0, π]` the value is the one-sided limit, `√3/3·π`.
6. The quadrature check compares as before.

Tests:
- `test_reg_definite_tower` has 12 values, 8 poles (2 of them at a bound or with an offset argument), and 9 unsupported cases that must not be called divergent: `x/sin(x)`, `(x+1)/sin(x+1)` and `x/(exp(x)−1)` around their finite points, `(x+cos(x)−1)/sin(x)`, an infinite range, an x-dependent D, a nonlinear argument, a coefficient's pole, and a bound 10⁻¹³ below the pole of `1/(1 − tan x)` at π/4, which is undecided.
- `test_prop_definite_tan` checks `∫` of `1/(a + b·cos x + c·sin x)` over k full periods against `2πk/√(a² − b² − c²)`, and random `[q1·π, q2·π]` against quadrature.
- The SymPy `check_definite_tower` stream checks that 'diverges' is reported exactly when a numerically found real pole lies in the range, and checks the values against `mpmath.quad` to 28 digits. A double root such as `3 − 3·sin(x)` touches 0 without a sign change, so the checker confirms such minima with `findroot`. In 300 cases (seeds 100–399) there were 0 failures: 189 exact values, 35 numeric-only, and 55 poles, with 21 cases skipped where the denominator is near 0 at a bound.

### 11.6 Integration with exp and ln: the Risch algorithm (`expfield.c`, `risch.c`)

**Setting.** The field is Q(x)(θ), with θ = exp(v) and v a nonconstant polynomial, so θ' = v'·θ and θ is transcendental over Q(x). The integrands are Laurent polynomials `f = Σ a_k·θ^k` with `a_k ∈ Q(x)`.

`exp_form` builds the setting from the parse tree:
- It collects every `exp(u)` and canonicalizes each `u`, which must be a polynomial.
- It checks that all the `u` are rational multiples of the first argument w, and sets `v = w/l`, where l is the lcm of the ratios' denominators. Every `u` is then an integer multiple `k·v`, and v is oriented so that `lc(v) > 0`.
- It converts the tree into a fraction `f/den` over `K[θ]`, K = Q(x) (`kpoly.c`): `+ − · /`, integer powers capped at 256, and `exp(k·v) → θ^k`. The fraction is reduced by a gcd in K[θ] and `den` is made monic. For exp, θ is a unit of `K[θ, 1/θ]`, so θ powers move into the numerator and `θ ∤ den`. Sums and products of reduced fractions use Henrici's formulas:
- `a/b ± c/d = (a·d' ± c·b')/(b·d')`, with `g = gcd(b, d)`, `b' = b/g` and `d' = d/g`. It is reduced only by `gcd(numerator, g)`.
- A product cancels `gcd(a, d)` and `gcd(c, b)` before multiplying.
- Inversion needs no gcd.

So only small pieces ever meet a gcd. Re-reducing each result with one big Euclid over Q(x) has the same coefficient growth as over Q: on a degree-12 integrand it took 8.6 s, against 0.05 s now. When `den = 1`, f is a Laurent polynomial and the paths below apply directly. Otherwise the denominator steps further down run first.

Anything else is reported as unsupported, with a reason: independent exponentials, and `exp` of a constant or a non-polynomial. One exception comes first (`integrate_inverted` in `sqrtsubst.c`): when every exp/sin/cos argument is a polynomial in u = 1/(x − c) for one rational c (N/(x − c)^k with deg N ≤ k, or a constant), x = c + 1/u and dx = −du/u² give an integrand with polynomial arguments. Q(x) ≅ Q(u) as differential fields up to the factor du/dx, so the answer in u comes back with u = 1/(x − c) and a proof's part p(u) becomes −p(u)·u², proving the integral in x. Arguments are written back as c₀ + Σ c_k·a^k/(a·x + b)^k (`exp(2 + 3/(7x + 5))`), rational pieces as one rational function, and the answer is checked numerically.

**Powers of numbers** (`numbase.c`). b^v with b a positive rational and v a polynomial is exp(L_b·v) with L_b = ln b. When every base is a rational power of one β > 1 (4 = 2², 1/8 = 2⁻³), b^v = β^(e·v); reading each as exp(e·v) gives `exp_form` the same Laurent polynomial Σ a_k·θ^k in θ = β^w, but θ' = L·w'·θ with L = ln β, a new transcendental constant. Over Q(L)(x) the Risch equation is y' + k·L·w'·y = a_k with a_k ∈ Q(x). Its unique solution is q/h with h as in `solve_rde` and deg q ≤ N, and the triangular solve from the top divides by k·L·lc(w'h) once per step, so q's coefficients are polynomials in 1/L of degree at most N + 1. Writing y = Σ_{j≥1} y_j·L^(−j) and matching powers of L gives k·w'·y₁ = a_k and y_{j+1} = −y_j'/(k·w'); the partial sum up to J solves the equation exactly when y_J is constant. So the iteration either stops by J = N + 1 with the answer Σ (y_j/ln(β)^j)·β^(k·w), or proves ∫ non-elementary (`13^x/x`: y_j = (j−1)!/(k^j·x^j) never stops). Exponents that are polynomials in 1/(x − c) go through the inversion first.

**Theorem.** By Liouville's theorem, ∫ f is elementary iff `∫ f = ∫ a₀ + Σ_{k≠0} y_k·θ^k` with `y_k ∈ Q(x)` satisfying the Risch differential equation `y' + k·v'·y = a_k`. The solution is unique, because `y = C·θ^(−k)` is not rational. ∫ a₀ is the rational integration of §11.2–11.4.

**Solving the equation.** Here f = k·v' is a polynomial.
- **Poles.** Since `f` has no poles, at a pole p of y the term y' dominates, so `ν_p(y) = ν_p(a) + 1`. A simple pole of `a` therefore has no solution. This is the classic case: `∫ exp(x)/x` is not elementary.
- **Denominator.** Otherwise, with `D = den(a)`, the denominator of y is `h = gcd(D, D')`, which is `Π p^(e−1)` over `D = Π p^e`. `D | h²` is checked by an exact remainder.
- **Numerator.** `y = q/h`, where q is a polynomial with `h·q' + (f·h − h')·q = N·h²/D`. B = f·h − h' has degree `deg f + deg h`, which exceeds `deg(h·q') − deg q`. So the equation is triangular from the top: q is found term by term, and a nonzero remainder means there is no solution.

**Outcomes.**
- If every equation is solvable, the exp part is checked exactly: `d/dx Σ y_k θ^k = Σ_{k≠0} a_k θ^k`.
- If one equation is not, the result is a proof that no elementary antiderivative exists, and the failing term `a_k·exp(k·v)` is printed.
- Input outside the setting is "unsupported". It is never called non-elementary.

**Examples.**
- `∫ (x−1)·exp(x)/x² = exp(x)/x`: the denominator is h = x and q = 1.
- `∫ (2x²+1)·exp(x²) = x·exp(x²)`.
- `∫ exp(x²)`: here a = 1, h = 1 and B = 2x. The equation 2x·q + q' = 1 needs deg q = −1, so there is no solution.

**The ln (primitive) case.** Here θ = ln(u) with u ∈ Q(x) nonconstant, θ' = L = u'/u, and the integrand is a polynomial `Σ_{k=0}^{n} a_k θ^k`. Every `ln` argument must be `u^k` exactly for an integer k: `ln(x^2) = 2·θ` and `ln(1/x) = −θ`. The base is oriented so that `deg num ≥ deg den`. `ln(2x)` together with `ln(x)` would bring in the constant `ln 2`, so it is unsupported. Two independent logarithms, such as `ln(x)·ln(x+1)`, go to the two-level integrator (§11.9).

By Liouville's theorem, `∫ f = Σ_{k=1}^{n+1} b_k θ^k + (an integral over Q(x))`, with `b_{n+1}` constant and `b_k ∈ Q(x)`. Matching θ^k gives `a_k = b_k' + (k+1)·b_{k+1}·L`.
- **Top-down.** Write `b_k = r_k + d_k` with `d_k` constant. From k = n down to 1, `g_k = a_k − (k+1)·r_{k+1}·L` must satisfy `∫ g_k = r_k + (k+1)·d_{k+1}·θ`. This is *limited integration*: `hermite_split` gives `∫ g = R + ∫ A/D` with D square-free, and then `A/D = c·L` must hold exactly for a rational c. Any other log or atan at a level k ≥ 1 proves that ∫ f is not elementary.
- **Level 0** is free: `∫ (a_0 − r_1·L)` is an ordinary rational integral, with ln, atan or RootSum.
- **Check.** `d/dx Σ b_k θ^k + g_0 = f` exactly.

**ln examples.**
- `∫ ln(x)/x`: g = 1/x = 1·L, so `d_2 = 1/2` and the answer is `1/2·ln(x)^2`.
- `∫ ln(x)/(x+1)`: `A/D = 1/(x+1)` is not a multiple of `1/x`, so the integral is non-elementary (the dilogarithm).
- `∫ ln(x²+1)^2`: level 1 needs `atan(x)`, which is not a multiple of `ln(x²+1)`, so it is non-elementary.

**Denominators in θ** (`integrate_fraction` in `risch.c`). These cover `1/(1+exp(x))`, `1/(x·ln(x))` and `1/ln(x)`. For f = N/E, with E monic in θ and θ ∤ E for exp, the steps are:
- **Proper part.** For exp, write the numerator as `N·θ^(−m)`. Bezout gives `s·θ^m + t·E = N`, so `f = s/E + t·θ^(−m)`. In the exp case θ itself is *special* (`θ | θ'`), which is why it is split off first. The ln case has m = 0.
- **Hermite reduction over K[θ].** This is Bronstein's quadratic HermiteReduce:
  - The square-free parts V of E come from `d/dθ`.
  - Each step solves `B·U·D(V) + C·V = −A/j`, where D is the derivation: `D(θ) = v'θ` or `D(θ) = u'/u`.
  - Every factor of E is *normal*: gcd(V, D(V)) = 1, because the only special irreducible is θ for exp, and there are none for ln.
  - The result is `∫ b/E = g + ∫ h/d`, with d square-free and `deg h < deg d`.
- **Residue test (Rothstein–Trager).**
  - **The residues.** They are the roots of `res_θ(d, h − z·D(d))`, which up to a factor in K is the characteristic polynomial of `s = h·D(d)⁻¹ mod d`.
  - **The criterion.** ∫ f is elementary only if these roots are constants (Bronstein, *Symbolic Integration I*, Thm 5.6.1).
  - **Exact, without randomness.** That holds iff every power sum `Tr(s^k)`, `k = 1..deg d`, lies in Q. The traces use `Tr(θ^j)` from d's coefficients by Newton's identities.
  - **The proof.** A nonconstant power sum proves the integral is non-elementary, and the part `h/d` is printed.
  - **Otherwise** Newton's identities give `R(z) ∈ Q[z]`, which is factored over Q (`residue.c`).
  - **Rational roots.** For each rational root c, `g_c = gcd(d, h − c·D(d))`, scaled to a primitive polynomial `G_c` in `Z[x][θ]`, contributes `c·ln(G_c)`.
  - **Quadratic factors.** The roots are `α = a ± b·√m` (real) or `a ± b·√m·i` (complex). Write `M = m` or `M = −m`.
    - `g_α = gcd(d, h − α·D(d))` is taken over K(√M), where a polynomial is a pair `P + √M·Q` (`logpair_tmpl.h`). The x-denominators of P and Q are cleared together.
    - The pair `α·ln g_α + ᾱ·ln g_ᾱ` becomes `a·ln|P² − M·Q²|` plus:
      - for real α, `b·√m·(ln|P + √m·Q| − ln|P − √m·Q|)`;
      - for complex α, `−b·√m·LogToAtan(√m·Q, P)`.
  - **Rioboo with a scalar.** The complex case runs Rioboo's LogToAtan in K[θ] on states `2·atan(κ·A/B)`, with `κ = ρ·√m`:
    - if `B | A`, the term is `2·atan(κ·A/B)`;
    - if `deg A < deg B`, the state becomes `(−B, A)` with `κ' = 1/κ = √m/(ρ·m)`;
    - otherwise, with `B·D − A·C' = G`, the term is `2·atan(κ·(A·D + B·C'/κ²)/G)` and the state becomes `(D, C')` with the same κ.
    - So the arguments stay polynomial in θ, which means no jumps where P vanishes, and √m never enters the coefficient field.
    - The arctangents are checked exactly: `Σ 2ρ_i·D(T_i)/(1 + ρ_i²·m·T_i²) = 2(P·D(Q) − Q·D(P))/(P² + m·Q²)` in K(θ).
  - **Signs.** Both atan and the log ratio are odd, so arguments are written with a positive leading coefficient: `atan(exp(x))`, not `−atan(−exp(x))`.
  - **Degree 3 to 6** (`rootsum_tmpl.h`): for an irreducible factor f of degree n, the answer is `RootSum(f, t -> t·ln(g_t))`.
    - K(α) = K[t]/(f) holds polynomials in t over K of degree < n; f stays irreducible over K because its coefficients are constants. Products reduce mod f and the inverse comes from Bezout against f. `kpoly_tmpl.h` is instantiated over these elements for K(α)[θ].
    - The gcd runs against `e = gcd(d, Σ_j f_j·h^j·D(d)^(n−j) mod d)` (homogeneous Horner, all over K). It is the product of the n conjugate gcds, so each `g_α` has degree `deg e / n`. Both degrees are checked.
    - `g_α` is printed as `Σ t^i·L_i` with `L_i ∈ K[θ]` (the expression form of `EXPR_ROOTSUM`, `create_rootsum_terms`), monic in θ and uncleared like the pairs over K1.
    - **Exact derivative.** `Σ_α α·D(g_α)/g_α = Tr(α·D(g_α)·(e/g_α))/e`. `D` acts on each slice `L_i` (α is a constant), `e/g_α` is an exact division over K(α)[θ], and the trace is `Σ_i c_i·Tr(α^i)` coefficientwise, with the power sums of f's roots from Newton's identities. A wrong `g_α` leaves a denominator in the remainder, which is reported as an internal failure, never as an answer.
    - Degree 7 or more is unsupported (`exp(x)/(exp(7x)+2)`): the arithmetic over K(α) grows with n.
    - Example: `∫ exp(x)/(exp(3x)+2) = RootSum(108t³ − 1, t -> t·ln(exp(x) + 6t))`: the residues are `1/(3β²)` at the roots β of θ³ + 2, so `t³ = 1/108`, and `β = −6t`.
  - **Exact derivative.** Each term carries its derivative in K(θ). For a pair that is `a·D(N)/N + 2b·M·(P·D(Q) − Q·D(P))/(P² − M·Q²)`. These derivatives feed the remainder below.
- **Remainder.** `f − D(g) − D(log part)` is computed exactly and must be a polynomial (Laurent for exp) in θ. A failure here is an internal error. The remainder carries the exp correction `−Σ c·deg(G_c)·v'` and the `ln(content)` terms automatically. It is then integrated by the paths above, which check themselves.
- **Examples.**
  - `∫ 1/(1+exp(x)) = x − ln(exp(x) + 1)`: the residue is −1, and the remainder is `0 − (−1)·1·v' = 1`.
  - `∫ 1/(x·ln(x)) = ln(ln(x))`: s = 1.
  - `∫ 1/ln(x)`: here `s = 1/L = x` is not constant (this is the logarithmic integral).
  - `∫ x/(1+exp(x))`: the residue is −x (this is a dilogarithm).
  - `∫ exp(x)/(1+exp(2x)) = atan(exp(x))`: residues ±i/2, `g = θ + i`, and LogToAtan(1, θ) gives `2·atan(θ)` after one swap.
  - `∫ 1/(1+exp(x)+exp(2x)) = x − 1/2·ln(exp(2x) + exp(x) + 1) − 1/3·sqrt(3)·atan(1/3·sqrt(3)·(2·exp(x) + 1))`: residues `−1/2 ± i·√3/6`.
  - With θ = exp(x²), `x/(θ − 3)` has the constant residue 1/6 and *is* elementary, while `1/(θ − 3)` is not.

**Verification.**
- **Pinned cases** in `test_reg_integrate_exp`: 12 exact results, 5 proofs, 7 unsupported inputs, and parser cases.
- **Round trips** in `test_prop_integrate_exp`: integrating `d/dx F` returns F in canonical form. Each is also checked by a 5-point numeric derivative against the original input, which does not share the tower.
- **Non-elementary by construction:** `c·exp(v)/(x − r)` is added to a solvable integrand, including with r on an existing double pole, so that the remainder test decides.
- **SymPy:** the cross-check stream compares verdicts with SymPy's `risch_integrate`. For example, seed 20261113 gives 23 elementary results, which differentiate back exactly, and 16 proofs that SymPy confirms.
- **ln tests.**
  - `test_reg_integrate_log` pins 11 answers, 5 proofs and 5 unsupported inputs.
  - `test_prop_integrate_log` checks round trips with the numeric derivative, and that adding `c·ln(x)/(x − r)` is always rejected.
  - A separate SymPy stream for ln matched on all 400 integrands over 10 seeds: 257 elementary results and 143 proofs.
- **Denominator tests.**
  - `test_reg_integrate_tower_fractions` pins 22 answers (10 with irrational residues: atan, √3, and real √2 logs), 6 RootSums of degree 3 to 6 (each also checked by the numeric derivative), 6 proofs and 2 degree-7 cases.
  - `test_reg_integrate_tan` adds two RootSums in tan(x/2), of degree 4 and 6.
  - `test_prop_integrate_tower_fractions` integrates `(A/B^m + c·ln(G) + a·θ)'`, on 2 of 3 trials plus `D(U)/(U² + e)` (irrational residues), over five towers. B and G are linear or quadratic in θ, with coefficients in Q[x]. On 1 of 4 trials it also adds `D(θ)·(c1·θ + c0)/(θ³ + a·θ + b)`, whose residues are constants (11 of 60 trials give a RootSum). Each result is checked by the numeric derivative.
  - That test also adds a term with a nonconstant residue, which must be rejected.
  - The SymPy `check_frac` stream also adds `atan(U/√e)/√e` terms to half of its derivatives. It matched on all 400 integrands, seeds 100–499: 223 elementary results that differentiate back exactly, including the arctangent cases, and 177 proofs that SymPy confirms. None were unsupported.

### 11.7 sin and cos: exponential sums (`cfield.c`, `expsum.c`)

**Setting.**
- `sin u = (e^{iu} − e^{−iu})/2i` and `cos u = (e^{iu} + e^{−iu})/2`, for polynomial u.
- A product of exponentials is the exponential of the sum of the exponents.
- So every integrand built from `+ − ·`, integer powers, division by a single term, and exp, sin and cos of polynomials is a finite sum `Σ c_w·e^w`, with:
  - exponents `w = E + i·F` (E and F in Q[x]),
  - coefficients `c_w ∈ Q(i)(x)`, kept as `(re + i·im)/den` with a real monic `den`.
- `exp(x)·exp(x²)` is the single term `e^{x²+x}`. The same path takes exp-only integrands that are outside one tower, so `exp(x) + exp(x²)` is two terms.

**Theorem.**
- `D(c·e^w) = (c' + w'·c)·e^w` acts on each term on its own.
- Choose a basis of the Q-span of the exponents. The exponentials of the basis are algebraically independent (Risch structure theorem), and the terms are distinct monomials in them.
- So Liouville's theorem gives: ∫ is elementary iff `y' + w'·y = c_w` has a solution in Q(i)(x) for every w ≠ 0. The `w = 0` part is a rational integral.
- Exponents that differ by a constant c are not independent (`e^{i(x+1)} = e^i·e^{ix}`), but proofs stay exact:
  - e^c is transcendental (Lindemann–Weierstrass);
  - the image of `y ↦ y' + w'·y` is a subspace defined over Q(i);
  - so `c₁ + e^c·c₂` lies in it only if `c₁` and `c₂` both do. (Apply an automorphism of C that fixes Q(i) and moves e^c, then subtract.)
- Nonzero constant exponents (`exp(3)`, `cos(1)` alone) are reported as unsupported.

**Solving the equation over Q(i)** (`c_solve_rde`). This is the algorithm of §11.6 with complex leading coefficients:
- The denominator is `h = gcd(D, D')`, and `D | h²` is required (a simple pole has no solution).
- Then `h·q' + (w'·h − h')·q = N·h²/D` is solved term by term from the top. `lc(w'·h)` is a nonzero element of Q(i).
- Example: `∫ sin(x)/x` gives `c = ∓i/(2x)`, a simple pole, so there is no solution: it is the sine integral Si.

**Real output.**
- Terms are grouped as `E ± i·F`, with `lc(F) > 0`.
- The pair `c·e^{E+iF} + d·e^{E−iF}` is written as `e^E·(i(c − d)·sin F + (c + d)·cos F)`.
- Both coefficients must be real; a failure there is an internal error.
- Groups are ordered by F, then E. The rational part comes first: `∫ sin(x)^2 = 1/2x − 1/4 * sin(2x)`.

**Checks.**
- The answer is checked exactly: `D(Σ y_w·e^w) = f − c_0`.
- `simplify` prints the canonical form, which proves identities such as `sin(x)^2 + cos(x)^2 = 1`.

**Tests.**
- `test_reg_integrate_trig` pins 16 answers, 6 proofs, 6 unsupported inputs and 7 identities.
- `test_prop_integrate_trig` integrates `d/dx` of random `r(x)·exp(±x)·sin/cos(k·x or x²)` sums back to the same canonical form. The answer is unique because there is no `e^0` part. It also checks that adding `sin(x)/(x − 5)` is always rejected.
- The SymPy `check_trig` stream passes f rewritten in exponentials to `risch_integrate`. In 300 cases (seeds 100–399) there were 0 disagreements: 172 answers differentiate back to f exactly, 47 proofs of non-elementarity agree with SymPy, and in 81 more cases we prove non-elementarity where SymPy's Risch raises internally (these are unconfirmed).

### 11.8 sin and cos in a denominator: θ = tan(H) (`tanfield.c`, `risch.c`)

**Setting.** `expsum.c` divides only by single terms. When a divisor is a sum (`1/(1 + cos(x))`, `tan(x)`), `integrate_exp` switches to the hypertangent tower of Bronstein (*Symbolic Integration I*, §5.10):
- θ = tan(H) for a nonconstant polynomial H, with `θ' = H'·(1 + θ²)`. The base field stays K = Q(x), so `kpoly.c` and `residue.c` work unchanged.
- Every sin/cos argument must be an integer multiple k·B of one polynomial B.
- `cos(jH) + i·sin(jH) = (1 + iθ)^j·cos(H)^j`, and `cos(H)² = 1/(1 + θ²)`. So an odd j leaves one factor cos(H). `tanfield.c` computes with pairs `a + cos(H)·b`, a and b in K(θ). The integrand lies in K(θ) exactly when b = 0.
- **Choice of H (Bioche's rule).**
  - A parity pass gives sin(kB) and cos(kB) the parity k mod 2. Sums must agree, and products add parities.
  - Even parity means the integrand is unchanged by B → B + π, so H = B (`tan(x)` stays `tan(x)`).
  - Otherwise H = B/2. Then every j is even, so b = 0 always.
  - `Tower.half` records the choice.

**The special factor.** `1 + θ²` divides its own derivative. So the denominator is split as `D = (1 + θ²)^m·E` with `gcd(E, 1 + θ²) = 1`. Then, by Bezout, `f = P + S/(1 + θ²)^m + A/E`:
1. **Normal part A/E.** Hermite reduction and the Rothstein–Trager residue test, exactly as in §11.6.
2. **Remainder.** `r = f − D(g) − D(logs)` must lie in `K[θ, 1/(1 + θ²)]`, which is checked exactly. Its polynomial part is reduced from the top by `D(c·θ^(n−1)) = c'·θ^(n−1) + (n−1)·c·H'·(θ^(n−2) + θ^n)`, down to `p1·θ + p0`.
3. **Polynomial part.**
   - `p1·θ = c·D(ln(1 + θ²))` with `c = p1/(2H')`.
   - If c is not a constant, f is not elementary.
   - When it is, the answer gets `c·ln(1 + θ²) = −2c·ln|cos H|`.
4. **Special part.**
   - `p0 + S/(1 + θ²)^m`, with `θ^a/(1 + θ²)^m = sin(H)^a·cos(H)^(2m−a)`.
   - This is a trig polynomial, integrated by `expsum.c`: one RDE per exponent, and `∫ p0` by the rational integrator.

**Why the parts are independent.** Put `z = e^{2iH}`, so `θ = −i(z − 1)/(z + 1)`, an exponential tower over Q(i)(x):
- The special part is a Laurent polynomial in z.
- The polynomial part has its poles at z = −1. Its residue there is `−p1/H'`, which is the test in step 3.
- A proper fraction in z (z ∤ den) differentiates to a proper fraction.
- So only the special part contributes nonzero powers of z, and §11.7's theorem applies to them. Each non-elementary verdict is a theorem about one part.

**Output.**
- θ prints as `tan(H)`: the tree is `sin(H)/cos(H)`, and the printer shows it as tan.
- Logs of polynomials G(θ) of degree n can be rewritten: `ln|G(tan H)| = ln|Ĝ| − n·ln|cos H|`, where `Ĝ = cos(H)^n·G(tan H)` is a trig polynomial.
  - The rewrite is used only when all the ln|cos H| coefficients cancel. Then Ĝ is put in canonical form by `simplify_expsum`.
  - When H = B/2 and n is odd, Ĝ is squared first, with half the coefficient, so that it is written in B.
  - Example: `∫ cos(x)/(1 + sin(x)) = 2·ln|cos(x/2)| + 2·ln|tan(x/2) + 1| = ln|1 + sin(x)|`.
  - When the coefficients do not cancel, the tan form stays: `∫ 1/sin(x) = ln|tan(x/2)|`.
- This rewrite runs after the exact checks, so it is covered by numeric derivative checks of the printed answer (tests and SymPy).

**differentiate** uses the same tower only when H = B: d/dx tan(x) = `tan(x)^2 + 1`. In tan(x/2) the exact derivative of `1/(1 + cos(x))` is `1/2·tan(x/2)^3 + 1/2·tan(x/2)`, which is correct but unreadable, so that case is reported as unsupported.

**Tests.**
- `test_reg_integrate_tan` pins 19 answers, each also checked numerically in its printed form. It also has 5 proofs:
  - `x·tan(x)`, `x·sin(x)/(1 + cos(x))` and `x²/(1 + cos(x))` by p1;
  - `1/(x + sin(x))` by residues;
  - `sin(x)/x + tan(x)` by the special part.
- It also has 3 unsupported inputs and the derivatives.
- `test_prop_integrate_tan` builds `D(N/E) + c·D(G)/G + D(P)/(1 + P²)` from random trig polynomials, using the quotient rule by hand, so the input is in sin/cos of x. It checks the printed answer's derivative numerically, and that adding `x·sin(x)/(1 + cos(x))` is always rejected.
- The SymPy `check_tan` stream compares with `risch_integrate` on f in exponential form. SymPy is given 20 CPU seconds per case, and answers are checked numerically to 35 digits. In 300 cases (seeds 100–399) there were 0 disagreements: 204 answers differentiate back to f, and 96 proofs of non-elementarity agree with SymPy (none unconfirmed, none unsupported).

### 11.9 Two levels: ln over an exp or ln tower (`risch2.c`)

**Setting.** θ2 = ln(u) over K1 = Q(x)(θ1), where θ1 = exp(v) or ln(u1) as in §11.6, u ∈ K1, and f is a polynomial in θ2 with coefficients in K1.
- Examples: `exp(x)·ln(x)` (K1 = Q(x)(eˣ), u = x), `ln(ln(x))/x` (K1 = Q(x)(ln x), u = ln x) and `ln(x)·ln(x+1)` (K1 = Q(x)(ln x), u = x + 1).
- The path is entered only when the one-tower conversion fails on an integrand with ln. So no earlier answer changes. It serves `integrate` only: `differentiate` and `simplify` still refuse two towers.
- **Conversion.**
  - The outer argument is chosen among the ln arguments: nested ones (containing exp or ln) first, then the others from the last.
  - K1 is the tower of the rest of f, with each outer ln replaced by x (argument collection is syntactic), together with u. This matters because in `ln(ln(x))/x` the tower appears only inside u.
  - f is then converted coefficientwise in that fixed tower (`exp_form_in`).

**Levels** (Bronstein, *Symbolic Integration I*, §5.8; Liouville's theorem as for one ln, §11.6).
- `∫ f = Σ_{k=1}^{n+1} b_k·θ2^k + ∫ g_0`, with b_{n+1} constant, b_k ∈ K1, and `a_k = D(b_k) + (k+1)·b_{k+1}·η`, where η = D(u)/u.
- From the top, g_k = a_k − (k+1)·r_{k+1}·η must equal D(r_k) + c·η with r_k ∈ K1 and c ∈ Q. This is limited integration over K1 (Bronstein §7.2), and then b_{k+1} = r_{k+1} + c/(k+1).
- Level 0, `g_0 = a_0 − b_1·η`, is any integral over K1 and goes to the one-tower integrator.

**Limited integration over K1, by Hermite reduction alone.** Write g = D(R) + h/d + P, with d square-free and P a polynomial in θ1 (Laurent for exp).
- R′ ∈ K1 with only simple normal poles in D(R′) has no normal poles at all, so it is a polynomial. Hence the simple part of an element of D(K1) + Q·η is c times η's.
- η's polynomial part p_η lies in Q(x):
  - for exp, `D(G)/G` has only a θ1⁰ Laurent part;
  - for ln, it is proper in θ1.
- So g = D(r) + c·η exactly when:
  1. `h_g/d_g = c·h_η/d_η`, which fixes c when η has a simple part;
  2. the θ1^k parts of P_g with k ≠ 0 integrate in K1: for exp, an RDE per k (`exp_part`); for ln, the levels of §11.6 (`solve_log_levels`), which leave the θ1⁰ remainder q = p_0 − b_1·L1;
  3. at θ1⁰, `q − c·p_η` has an integral in Q(x), up to `d·L1 = D(d·θ1)` for a ln base. In Hermite simple parts over Q(x) this reads `s(q) = c·s(p_η) + d·L1`, solved for constants over Q (`linsys_solve`).
- Then `r = R_g − c·R_η + Y + d·θ1 + ∫(q − c·p_η − d·L1)`, and `g − D(r) − c·η = 0` is checked exactly.
- The residue test is not needed here. Cubic residues therefore cannot make a level "unsupported": either a level fails, which is a proof, or it is solved exactly.

**Transcendence.** θ2 is a new transcendental only if η ∉ D(K1), meaning not both h_η = 0 and s(p_η) ∈ Q·L1. The case `ln(x)·ln(2x)` (ln 2 is new) and `exp(x)·ln(exp(x))` (= x) is reported as unsupported.

**Verdicts.** For a polynomial in θ2, non-elementary is claimed in exactly three cases:
- a level's c-free part fails (step 2);
- no (c, d) exists (steps 1 and 3);
- level 0 is non-elementary over K1 (its own proof, §11.6).

Denominators in θ2 add two more cases, given below. Everything else is unsupported: shapes outside this setting, internal check failures, θ2 in K1, and residues of degree 7 or more. The final answer is checked exactly: `D(Σ b_k θ2^k) + g_0 = f`.

Examples:
- `∫ exp(x)·(ln x + 1/x) = exp(x)·ln|x|`, with c = 0.
- `∫ ln(ln x)/(x·ln x) = 1/2·ln|ln|x||²`, with c from the simple part.
- `∫ (eˣ + 1/x)·ln x + eˣ/x = 1/2·ln|x|² + eˣ·ln|x|`, with c from the θ1⁰ part.
- `∫ (1/x + 1/(x+1))·ln(x+1) + ln(x)/(x+1) = ln|x+1|·ln|x| + 1/2·ln|x+1|²`, which uses the d·L1 freedom.
- `∫ exp(x)·ln(x)` is non-elementary: level 0 is `−eˣ/x`, the exponential integral. So is `∫ ln(x)·ln(x+1)`, which leads to the dilogarithm.

**Denominators in θ2** (`integrate_frac2`). Every factor of a denominator is normal, because θ2 is a primitive monomial with η ∉ D(K1), and that is checked first. So the method of §11.6 carries over to K1[θ2]:
- Bezout splits off the polynomial part.
- Bronstein's quadratic Hermite reduction runs with the derivation `D(Σ b_k θ2^k) = Σ (D(b_k)·θ2^k + k·b_k·η·θ2^(k−1))`.
- The residues of the square-free part h/d must be constants. Their power sums `Tr(s^k)`, with `s = h·D(d)⁻¹ mod d`, are computed from Newton's power sums of d's roots over K1, and each must lie in Q.
- `R(z)` then follows over Q by Newton's identities (`from_power_sums`, shared with `residue.c`). It is factored with `factor.c`, and each rational root c gives `c·ln(gcd(d, h − c·D(d)))`.
- A quadratic factor gives the conjugate pair exactly as over Q(x): `g_α = P + √M·Q` over K1(√M)[θ2], then `a·ln|P² − M·Q²|` plus real logs `b·√m·ln|(P + √m·Q)/(P − √m·Q)|` or Rioboo's arctangents of polynomials in θ2, whose derivative is checked exactly. g_α stays monic in θ2, so P and Q may have coefficients that are fractions in θ1 (`atan(ln|x+1|/ln|x|)`); clearing them would put `2a·D(c)/c` into the remainder for no gain. Arctangents of a constant are dropped (derivative 0). Residues of degree 3 to 6 give a RootSum through `rootsum_tmpl.h` over K1, exactly as over Q(x); `g_α` may have coefficients in K1, as in `RootSum(108t³ − 1, t -> t·ln(ln|x+1| − 6·ln|x|·t))`.
- `f − D(g) − D(logs)` must be a polynomial in θ2. This is checked exactly, and the polynomial goes to the levels above.
- Verdicts:
  - Non-elementary is claimed when a power sum is not in Q (Bronstein Thm 5.6.1 for a primitive monomial), or when the polynomial remainder's levels fail.
  - Residues of degree 7 or more are reported as unsupported, as are denominators of degree above 6 and internal failures. Cubic ones, such as those of `1/(x·ln(x)·(ln(ln(x))³ − 2))`, give a RootSum.
- Examples:
  - `∫ 1/(x·ln x·ln ln x) = ln|ln|ln x||`, with residue 1;
  - `∫ 1/(x·ln x·(ln ln x + 1)²) = −1/(ln|ln|x|| + 1)`, by Hermite;
  - `∫ (1/x + eˣ)/(ln x + eˣ) = ln|ln|x| + eˣ|`;
  - `∫ 1/(x·ln x·((ln ln x)² + 1)) = atan(ln|ln|x||)`, with residues ±i/2, and `∫ ln ln x/(x·ln x·((ln ln x)⁴ + 1)) = 1/2·atan(ln|ln|x||²)`, where LogToAtan takes more than one step;
  - `1/(ln x·ln(x + 1))` is non-elementary with either ln on top.

**The pair layer.** `logpair_tmpl.h` holds the algebra of a conjugate pair once: the gcd over K(√M), `P² − M·Q²`, the pair's derivative, Rioboo's LogToAtan steps and the exact check of the arctangents. `residue.c` instantiates it over Q(x) (its output is byte-identical to the earlier `ksurd.c` version on the whole suite) and `risch2.c` over K1; only the printing differs. `rootsum_tmpl.h` uses the same macros (plus `LT_C_COPY`, `LT_C_IS_ZERO`) for residues of degree 3 to 6, and `logterm_undef.h` undefines them after both.

**The polynomial layer.** `kpoly_tmpl.h` holds divmod, gcd, Bezout, Yun's square-free decomposition, monic and d/dθ. They are written once over macros for the coefficient operations.
- `kpoly.c` instantiates them over QFn (K = Q(x)), and the output is unchanged, which the whole suite checks.
- `k2poly.c` instantiates them over KFrac (K1) for θ2. `test_prop_k2poly` checks the identities there: a = q·b + r, gcd·cofactor = input, s·a + t·b = 1, and that Yun's parts multiply back.
- Euclid over K1 reduces fractions in θ1 at every step, and its coefficients swell, which is why the degree cap exists. The cap is applied while f is converted, too: a sum or product whose denominator in θ2 would exceed it is refused before any gcd (a sum of four fractions of degree 2 used to take minutes there).
- `k2frac_add` uses Henrici's addition: with `g = gcd(d_a, d_b)`, the numerator `t = n_a·(d_b/g) ± n_b·(d_a/g)` can share factors only with g, so only `gcd(t, g)` is taken, which is trivial when the denominators are coprime.
- **Speed.** The template's `divmod` works in place on a coefficient window, and `gcd` and `inverse` keep every remainder monic, so the dividing step needs no inverse. QFn uses Henrici's formulas too: `qfn_add` takes `gcd(d_a, d_b)` and then only `gcd(t, g)`, and `qfn_mul` cancels `gcd(n_a, d_b)` and `gcd(n_b, d_a)` before multiplying. Both need no gcd at all when the operands are polynomials (denominator 1). Together with §5's list-free core this took the suite from 15.7 s to 1.9 s of CPU time, with byte-identical CLI output on the golden corpus.
- The pair gcd over K1(√M) runs against `gcd(d, (h − a·D(d))² − M·b²·D(d)²)`, the product `g_α·g_ᾱ` found over K1 without surds, rather than against all of d.

**Tests.**
- `test_reg_integrate_tower2` pins 25 answers, each also checked numerically (three with a Hermite part or a negative power in θ1, fifteen with θ2 in a denominator: two residues, a non-monic denominator, a zero residue after Hermite, and eight with quadratic residues: real and complex pairs, a ≠ 0, Q with a coefficient in K1, a two-step LogToAtan, and pairs beside rational residues), 4 RootSums (two with a coefficient in K1), 15 proofs (both orientations of `1/(ln(x)·ln(x+1))`, nonconstant residues over quadratics) and 5 unsupported inputs (one with residues of degree 7).
- `test_prop_integrate_tower2` integrates the derivative of random `Σ c_k(x)·{θ1, θ1², θ1/(θ1 + 2)}·θ2^k`, sometimes with `c·θ2²/(θ2 + 3)`, and sometimes plus `D(atan(r·θ2))` or `D(ln(θ2² + r))` (quadratic residues), and on 1 of 4 trials without another θ2 denominator `D(θ2)·(c1·θ2 + c0)/(θ2³ + a·θ2 + b)` (a RootSum over K1), in four tower pairs. It adds a non-elementary integrand of the same towers, and checks that the sum is always rejected.
- The SymPy `check_tower2` stream gives these towers to `risch_integrate` unchanged. Coefficients include `1/(θ1 + 2)`; 40% of the integrands have a term `c/(θ2 + c')`, 30% a term `c/(θ2² + c')`, and a fifth of the derivatives an atan or ln of a quadratic in θ2. In 300 cases (seeds 0–299) there were 0 disagreements: 155 answers check numerically, 134 proofs of non-elementarity agree with SymPy, 3 proofs remain unconfirmed because SymPy's Risch raised or timed out, and 8 are refused by the degree cap.

---

### 11.10 One square root (`algsqrt.c`)

**The field.** Conversion is done in `sqrtfield.c` (§11.11). An expression with square roots of one polynomial U is an element `a + b·y` of Q(x)(y), y² = U, with a, b ∈ Q(x):
- Products use y² = U, and inverses use the conjugate: `1/(a + b·y) = (a − b·y)/(a² − b²·U)`. The norm is zero only for 0, because U is not a square.
- `sqrt(g)` normalizes g = c·w (w primitive, positive leading coefficient) to `r·sqrt(±m·w)` with |c| = r²·m, so `sqrt(4x+4) = 2·sqrt(x+1)`.
- Expressions with several radicands are elements of a larger field (§11.11). Definite integrals need one.
- A constant square (`sqrt(4/9)`) is rational. A negative constant is refused; a perfect square (`sqrt(x^2) = |x|`) becomes a sign root (§11.16).
- Half-integer powers `g^(n/2)` are `sqrt(g)^n`.

The derivative is `D(a + b·y) = a' + (b' + b·U'/(2U))·y`.

**Integration**, for deg U ≤ 2. `∫ a` goes to the rational integrator. For `∫ b·y`, the conic y² = U gets a rational parametrization x = X(t), y = Y(t), with its inverse t = T(x, y):

| U | t | X(t), Y(t) |
|---|---|---|
| b₁x + c | y | X = (t² − c)/b₁, Y = t |
| s²x² + bx + c | y + s·x (Euler) | X = (t² − c)/(2st + b), Y = (st² + bt + sc)/(2st + b) |
| a rational point (x₀, y₀) | (y − y₀)/(x − x₀) | X = (x₀t² − 2y₀t + u₁ − a·x₀)/(t² − a), Y = (−y₀t² + u₁t − a·y₀)/(t² − a), u₁ = U'(x₀) |

- **The rational point.** The search tries x₀ = p/q by increasing |p| + q, up to 40, with x₀ = 0 first, and needs U(x₀) to be a rational square. When U(0) is not a square but U has a rational root r, the point is (r, 0) instead (`conic_point`): t² = U/(x − r)² is then a Möbius function of x, so x is rational in t² and the integrand in t is even. Two roots of linear bases A, B in a product take this line, t = κ·sqrt(A)·sqrt(B)/A = κ·sqrt(B)/sqrt(A), Rubi's variable for ∫ dx/(sqrt(a + b·tan)·sqrt(c + d·tan)). The even quartic in t then gets `rootreal.c`'s one ln and one atan, and `sqrt(5+7*tan(x))/sqrt(2+3*tan(x))` came down from 749 leaves to 284 with this alone. x₀ = 0 stays first when it is on the conic: for `sqrt(1+tan(x)^2)` the line through (1, 0) printed two logs where (0, 1) gave one.
- **No point.** A conic with no rational point, such as x² + y² = 3, has no parametrization over Q. It goes to the reduction below.
- **The exact check.** `X(T) = x` and `Y(T) = y` must hold in Q(x)(y). Then, for `F'(t) = R(t) = b(X)·Y·X'`, the chain rule gives `d/dx F(T) = R(T)·T' = b(x)·y`, because `X'(T)·T' = 1`.
- **Back-substitution.** R is integrated by `integrate()`. The answer's terms that are rational in t are summed in Q(t) and substituted once, so they come back as one normal form `a + b·y`, written over one denominator, with an additive constant dropped. The ln, atan and RootSum terms are substituted node by node; a RootSum in t becomes the expression form `Σ αⁱ·cᵢ(x, y)`.

**Examples.**
- `∫ 1/sqrt(x²+1)`: here t = x + y, X = (t² − 1)/(2t), Y = (t² + 1)/(2t), and R(t) = 1/t, so the answer is `ln|x + sqrt(x² + 1)|`.
- `∫ sqrt(1−x²)`: the point (0, 1) gives t = (y − 1)/x, and the answer is `x/2·y − atan((y − 1)/x)`. The argument tends to 0 as x → 0, so there is no jump.

**Conics without a rational point.** Write `b·y = R/y` with R = b·U and take R's partial fractions over Q. U is irreducible here (a rational root would be a rational point), so every other factor d is coprime to U.
- **Powers of U** (and the polynomial part) form `N/(U^m·y)`, reduced as below.
- **Other poles d^j, j ≥ 2: Hermite steps.** `d/dx(Q·y/d^(j−1)) = (Q'U·d + Q·U'·d/2 − (j−1)·Q·d'·U)/(d^j·y)`, so `Q ≡ −p/((j−1)·d'·U) mod d` lowers the power by one. The quotient of the last step goes to the polynomial part.
- **Simple poles r/(d·y)** give the logarithmic part (`sqrtlog.c`). Each root ρ of d contributes `c·∫ dx/((x−ρ)·y)` with `c = r(ρ)/d'(ρ)`, and for any w with w² = U(ρ)
  `∫ dx/((x − ρ)·y) = −(1/w)·ln((2U(ρ) + U'(ρ)(x − ρ) + 2w·y)/(x − ρ))`.
  With t = −c/(2w), the term is 2t·ln G, and s = t² = c²/(4U(ρ)) lies in Q(ρ):
  - **s rational** (always for linear d; also `1/((x²+1)·sqrt(3−x²))`): w = c/(2√s) at every root, so the terms combine through the norm `E = Π_ρ (L(ρ) + B(ρ)·ν)`, ν = y/√s, L = 2U(ρ) + U'(ρ)(x − ρ). E is computed by interpolation: determinants of multiplication matrices in Q[ρ]/d on an (n+1)² grid of (x, ν). With ν² = U/s, `E = P0 + P1·ν`, and the answer is `−2√s·(ln|P0 + P1·y/√s| − ln|d|)` for s > 0, or `2√|s|·atan(√|s|·P0/(P1·y))` for s < 0.
  - **s generating Q(ρ)**: R = minpoly(s), found from the powers of s in Q[ρ]/d by linear algebra, which also gives ρ, U(ρ) and c as polynomials in s. The answer is `Σ_t t·ln(L(ρ) + 2w·y)` over the roots t of R(t²), one RootSum per irreducible factor. The ln(x − ρ) parts cancel between t and −t.
  - **s generating a proper subfield** (`1/((x⁴+1)·sqrt(3−x²))`): unsupported.
- **Steps for m ≥ 1.** Use `d/dx(Q·y/U^m) = (Q'U + (½ − m)·Q·U')/(U^m·y)` and choose `Q ≡ N·U'^{-1}/(½ − m) mod U`. U is square-free, so U′ is invertible mod U. Then U divides the difference, and m drops by one.
- **Base case m = 0.** Write `N = Q'U + Q·U'/2 + λ`. Q is solved from its top coefficient down: x^j in Q puts `a·(j + 1)` on x^(j+1).
- **The last integral** is `∫ 1/y`:
  - `(1/√A)·atan(√A·(x + b/2a)/y)` with A = −a > 0, continuous inside the domain;
  - `(1/√a)·ln|2ax + b + 2√a·y|` when a > 0.
- **The exact check.** The algebraic part is verified in Q(x)(y): `D(G·y) + λ/y + Σ r_i/(d_i·y) = b·y`, G holding every Hermite step. The ln/atan/RootSum terms of the simple poles have surd coefficients outside Q(x)(y), so the whole answer is also checked by central differences at sample points inside the domain; a mismatch is reported as an internal failure, never returned.
- **Examples.**
  - `∫ 1/sqrt(3 − x²) = atan(x/sqrt(3 − x²))`.
  - `∫ x²·sqrt(5 − 2x²)` comes out as `(1/4x³ − 5/16x)·sqrt(5 − 2x²) + 25/32·√2·atan(√2·x/sqrt(5 − 2x²))`.
  - `∫ 1/((x − 2)·sqrt(3 − x²)) = atan((3 − 2x)/sqrt(3 − x²))` (U(2) < 0), and `∫ 1/(x·sqrt(3 − x²))` is a ln with √3.
  - `∫ 1/((x² + x + 1)·sqrt(3 − x²))` is a RootSum over t⁴ + 7/156·t² + 1/1872.

**Definite integrals** (`sqrtdef.c`), for rational and infinite bounds.
- **Exact range checks.**
  - U ≥ 0 on [a, b]: no root of U strictly inside (from refined isolating intervals), and U > 0 at the middle.
  - No pole of a or b strictly inside.
  - At each end e, the exact order of f = a + b·y must exceed −1. It is the smaller of the orders of a and b·y (half-integers at a root of U), unless their leading terms cancel (α = −β·sqrt(U(e)), checked exactly as α² = β²·U(e) with opposite signs). Then it is `ord(a² − b²U) − ord(a)`.
- **Evaluating F(b) − F(a)**, term by term.
  - Constant factors stay as they are.
  - ln and atan take their arguments' values.
  - Algebraic pieces, and those arguments, go through Q(x)(y) (`sqrt_value_at`).
  - **0/0 at an end.** Where the common denominator D vanishes at the end, `(A + B·y)/D = (A² − B²U)/(D·(A − B·y))`. The factor (x − e)^k is cancelled from `A² − B²U`, which handles cases like `(sqrt(1 − x²) − 1)/x` at 0.
  - **Mixed arguments.** An argument that is not in Q(x)(y) as a whole (it mixes `sqrt(3)` with y) is evaluated side by side through + − · /, each side through Q(x)(y) with its limit, and folded by `expr_at`, merging `sqrt(3)·sqrt(5)`. A quotient whose sides are both infinite is rescaled by (x − e)^k, k ≤ 4, distributed over the sums. Otherwise x is substituted everywhere, inside roots too.
  - **Algebraic terms together.** All summands without ln or atan are evaluated as one element of Q(x)(y), since each may be infinite at an end while the sum has a limit.
  - **atan jumps.** Where an atan argument `c·N/(W·y)` has a pole inside (a zero of W, isolated exactly), the jump ±π is subtracted, with the signs read just beside it.
  - **Infinite atan arguments.** An atan whose argument tends to ±∞ at an end (`atan(y/x)` at 0) takes ±π/2. The sign comes from the argument just inside the range, which must grow toward the end.
  - The constants are summed by `const_fold_sum`.
- **The numeric check.** The value is compared with tanh-sinh quadrature, done on each half from its own end. The polynomials of `a + b·sqrt(U)` are shifted exactly there, so u near 0, a singular end, keeps its precision: sampling `1 − d` near 1 would round away a √d-sized sliver. Without an exact value, the number is given with the reason.
- **The conjugate in quadrature.** Where `a` and `b·y` nearly cancel, the integrand is evaluated as `(a² − b²U)/(a − b·y)`, with the exact powers of u divided out of every shifted polynomial so that u^12/u^12 does not underflow.
- **Infinite bounds.** x = 1/u maps [c, ∞) to (0, 1/c], with `sqrt(U(1/u)) = sqrt(V(u))/u^k`, V = u^(2k)·U(1/u), k = ⌈deg U/2⌉. A −∞ end is mirrored by x → −x first, and (−∞, ∞) is split at 0.
  - Convergence is the exact order test at u = 0 for G(u) = f(1/u)/u², so `(sqrt(x² + 1) − x)²` converges and `sqrt(x² + 1) − x` is refused.
  - The number is the quadrature of G on [0, 1/c] (plus [c, 1] when c ≤ 0).
  - The exact value is `lim F − F(c)` for one antiderivative F: the limit is F(1/u) at u → 0⁺ with the evaluation above, minus the atan jumps on (c, ∞) (roots isolated up to Cauchy's bound). Before the limit, ln terms with opposite equal coefficients are merged into one ln of a quotient, and products are split into their x-free factors and one element of Q(x)(y), so that ∞·0 inside a rescaled quotient still has its limit.
- **Results.**
  - `∫₀^∞ 1/(1 + x²)^(3/2) = 1`, `∫₀^∞ (sqrt(x² + 1) − x)² = 2/3`, `∫₀^∞ 1/((x + 1)·sqrt(x)) = π`.
  - `∫₋₁^½ 1/((x² + 1)·sqrt(3 − x²))` crosses the atan jump at 0.
  - `∫₀¹ sqrt(1 − x²) = π/4`, `∫₀¹ 1/sqrt(x(1 − x)) = π` and `∫₀¹ 1/sqrt(1 + x²) = ln(1 + √2)`.
  - `∫₀¹ 1/sqrt(x³ + 1) ≈ 0.9096042426`, given as a number because the integral is not elementary (§11.12).

**Not supported:**
- deg U ≥ 3 once square factors are taken out, except binomials and powers of x (§11.12, §11.13; elliptic and beyond; definite integrals give the number);
- on conics without a rational point, residues generating a proper subfield of Q(ρ);
- two radicands in a definite integral;
- roots of roots, and of rational functions whose denominator has a square factor (sqrt(x²) = |x|);
- roots together with exp, ln, sin or cos beyond the maps and substitutions of §11.14–11.17 (`ln(x − sqrt(x² − 1))`);
- definite integrals with roots at multiples of π, or over a RootSum (the number only).

**Tests.**
- `test_reg_integrate_sqrt` pins 31 answers (14 by the reduction: powers of U, linear and quadratic poles, a RootSum), each checked by its numeric derivative, plus 7 unsupported inputs and 4 simplify/differentiate forms.
- `test_prop_integrate_sqrt` integrates `r(x)·y + s(x)/y`, `D(p·y + q)`, and on conics without a point `p·y + q/y + k/((x + e)·y)` (sometimes `+ (x + c)/((x² + g)^j·y)`), over four kinds of U, each checked numerically.
- `test_reg_definite_sqrt` pins 25 exact values (9 on infinite ranges), 6 errors (not real, a pole, a non-integrable end, not real on a half-line, two divergent at infinity) and 3 numbers (elliptic on [0, 1] and [0, ∞), a RootSum). `test_prop_definite_sqrt` integrates 60 random integrands on [0, 1/2] (on [−1, 1/2] with a pole (x − h)² + g centred on U for conics without a point, five radicands: c − x², 7 − (x − 1)², 2·(7 − x²)), all exact, and 30 on [0, ∞), at least a third exact (26 of 30 at the default seed; the rest are RootSums from x² + g).
- The SymPy stream `check_definite_sqrt` compares exact values with `mpmath.quad` to 30 digits. On its original 120 cases all are now exact and match; with `1/((x² + g)·y)` terms and shifted or scaled radicands without a point (`6 + 2x − x²`, `14 − 2x²`) added, 85 of 120 are exact; the rest are numeric only, all but 3 from RootSums (those 3 are nested 0/0 atan arguments at a rational point, numeric on `main` too).
- `check_infinite_sqrt` does the same on [c, ∞) and (−∞, ∞), with the reference computed through x = c + 1/v² (and the conjugate form for `(y − √k·x)²`, which loses digits at large x): 115 of 150 exact and matching, 35 numeric (RootSums), 0 failures. Before ln pairs were merged for the limit at ∞ (`−c·ln|A| + c·ln|B|` → `c·ln|A/B|`, each infinite alone), 17 of these were numeric.
- `check_sqrt` differentiates every answer back to 35 digits, or 60 for RootSums at points inside the domain: of 400, 316 elementary, 78 RootSum, and 6 perfect-square radicands correctly refused.

### 11.11 Several square roots (`sqrtfield.c`)

**The field.** With radicands U_1 .. U_n (n ≤ 4, each normalized as in §11.10), an expression is an element `Σ_S c_S·y_S` of Q(x)(y_1, .., y_n), S running over the subsets of the roots (bit masks) and y_S the product of the y_i in S, with c_S ∈ Q(x).
- **Products.** `y_S·y_T = y_(S xor T)·Π_(i ∈ S and T) U_i`.
- **Inverses.** Multiply by the conjugate in each root in turn (y_k → −y_k). Each step clears root k from the norm, so after n steps it lies in Q(x), where it is not 0.
- **Independence.** The norm is not 0 because no product of the radicands is a square in Q(x). A new radicand U is checked against every product of the existing ones: U·U_S a square (`sqrt(x^2+x)` beside `sqrt(x)` and `sqrt(x+1)`) is refused, since rewriting it as y_S changes its sign where the roots are imaginary; minus a square (`sqrt(x)` and `sqrt(-x)`) is refused as never real together.
- **Derivative.** `D(c_S·y_S) = (c_S' + c_S·Σ_(i ∈ S) U_i'/(2U_i))·y_S`.
- **Output.** `Σ A_S·y_S / D` over the lcm D of the denominators, y_S printed as `sqrt(U_i)·sqrt(U_j)`. With one root, `algsqrt.c` keeps its own form `a + b·y`.

**Integration** (`algsqrt.c`). `∫ f = Σ_S ∫ c_S·y_S`, and y_S² = W_S, the product of the U_i in S.
- **One root per piece** (a single root too, when its radicand has a square factor). Write W_S = (q·h)²·N: h² the square part of W_S's square-free decomposition, q² a constant square, N normalized. Then y_S = ±q·h·sqrt(N), and `∫ (q·h·c_S)·sqrt(N)` is a one-root integral (§11.10), so a piece needs deg N ≤ 2 or a binomial N (§11.12): `sqrt(x^2-1)/sqrt(x^4-1)` has W = (x² − 1)²·(x² + 1).
- **The roots put back.** Every sqrt(N) in that answer becomes y_S/(q·h), with 1/(q·h) folded into a constant or polynomial coefficient. This is exact: the antiderivative identities of §11.10 hold for any w with w² = N and w' = N'/(2w), and y_S/(q·h) is one (only the other direction, writing a root as a product, changes signs, and that is refused above). The merged root would be wrong where the roots are imaginary: sqrt(x)·sqrt(x − 1) = −sqrt(x² − x) for x < 0.
- **Canonical form.** The swap is textual, so it can leave folds such as `sqrt(3)·sqrt(x)/sqrt(3)` or `/(x + 1)/(x + 1)`. Each maximal algebraic subtree with a root (a coefficient, a summand, an ln or atan argument) is then converted back through the field and printed canonically, unless that is longer: rationalizing through conjugates can grow an ln argument such as (A − √3)/(A + √3). The pass is idempotent, because the canonical form of a canonical form is itself. `∫ sqrt(3)·sqrt(x)/(x + 1)` comes out as `2·sqrt(3)·sqrt(x) − 2·sqrt(3)·atan(sqrt(x))`.
- **Rational radicands** (`sqrtfield.c`). `sqrt(P/Q)` (Q monic, coprime to P) converts to y_P/y_Q, which equals it, principal roots, wherever P/Q > 0: for P, Q > 0 plainly, and for P, Q < 0 because i·sqrt(|P|)/(i·sqrt(|Q|)) is real; where P/Q < 0 the integrand is not real and nothing is claimed. Equally sqrt(−P)/sqrt(−Q), and the signs are those of P and Q at the rightmost sample point between the real roots of P·Q where P/Q > 0, so that the roots are real there and match roots written elsewhere (`sqrt(x/(1-x)) + sqrt(1-x)` uses x and 1 − x, not −x and x − 1, which would be refused as never real together beside 1 − x). The sample points (`sqf_cuts`) are those of the real-somewhere test. Square factors of Q end at sqrt(h²) = |h|, refused. The split is wrong where P/Q < 0 if the integrand is real there anyway (two imaginary roots cancel: `x^(7/2)/sqrt(2+3/x)` on (−3/2, 0), `cos^(3/2)·(2 + 2/cos)^(3/2)`); the check then fails, and `integrate_sqrt_plain` runs again with `exact_quotients`: sqrt(P/Q) = sqrt(P·Q)/|Q|, |Q| = sqrt(Q²) through sign roots, equal wherever Q ≠ 0 (where P/Q < 0 both sides are i·sqrt(|P/Q|)). The split stays first because its answers are shorter. On the Rubi benchmark, 31 of the 58 rational radicands are solved, the rest needing |x| (21) or being elliptic (6); the other 87 problems refused under the old message were roots of roots.
- **Real somewhere.** The integrand must be real on some interval: between consecutive real roots of the square-free part of Π U_i (isolating intervals refined until a point strictly between them is not a root), every y_S with c_S ≠ 0 has W_S > 0. `sqrt(x - 2) + sqrt(1 - x)` is refused. With one root this is the never-positive test of §11.10.
- **The check.** Each piece is checked as in §11.10. The sum is then compared with f by central differences at fixed points where f is real, evaluated over C with principal roots, so `sqrt(x)·sqrt(x + 1)` is checked at x < −1 too (a radicand or power base whose imaginary part is rounding noise is taken as real first: cpow(−0.31, 2) has Im ≈ −1e−17, which put csqrt on the wrong side of the cut and failed correct answers such as ∫ sqrt(x)·sqrt(3x + 5x²)); the tolerance allows for rounding in F's own size; RootSum answers skip it (they are not evaluated over C). With the swap disabled, this check rejects `sqrt(x)*sqrt(x+1)`, and it caught a lost constant square while h was being added.
- **Examples.**
  - `∫ sqrt(x)·sqrt(x + 1) = (x/2 + 1/4)·sqrt(x)·sqrt(x + 1) − 1/8·ln|2x + 1 + 2·sqrt(x)·sqrt(x + 1)|`.
  - `∫ 1/(sqrt(x) + sqrt(x + 1)) = −2/3·x·sqrt(x) + (2/3·x + 2/3)·sqrt(x + 1)`, through the conjugate.
  - `∫ 1/(sqrt(x)·sqrt(x + 1)·sqrt(x + 2))` is refused: its only piece is the cubic triple product (a binomial one, such as `sqrt(x)·sqrt(2 + 3x)·sqrt(2 − 3x)`, goes to §11.12).

**Tests.** `test_reg_integrate_two_roots` pins 11 answers, each checked by its numeric derivative, 5 refusals by reason (cubic product, dependent root, never real together, real together on no interval, a fifth root) and 3 simplify/differentiate forms. On the Rubi benchmark, 571 of the 1,289 problems refused for two roots before are solved, 0 wrong; 704 have a product of degree 3 or more. Taking squares out also solves 10 one-root integrals refused as elliptic before, such as `1/sqrt(x^3-5x^2+3x+9)` = `1/sqrt((x-3)^2·(x+1))`.

### 11.12 Binomial radicands: Chebyshev's theorem (`algsqrt.c`)

**When it applies.** A one-root piece b·sqrt(U) with deg U ≥ 3 (after squares are taken out, §11.11) is a binomial differential when U = x^j·B has two terms, B = a + b·x^n (j = 0 or 1, as U is square-free), and dividing b by B as often as it goes leaves a monomial: b = c·x^k·B^e. Then b·sqrt(U) = c·x^m·B^p (on x > 0; for x < 0 the substitution x → −x gives the same form) with m = k + j/2 and p = e + 1/2. Everything else of degree 3 or more stays unsupported (`1/((x+2)*sqrt(x^3+1))`).

**The theorem.** For rational m, n, p and a, b ≠ 0, ∫ x^m·(a + b·x^n)^p is elementary exactly when p, (m + 1)/n or (m + 1)/n + p is an integer (Chebyshev, 1853). Here p is never an integer, so the answer is decided by the other two, kept as integers over 2n.
- **(m + 1)/n an integer** (only with j = 0): u = x^n and t = sqrt(a + b·u) = y give `c·x^m·B^p·dx = (c/n)·u^((m+1)/n − 1)·t^(2p)·du`, du = 2t/b·dt, u = (t² − a)/b.
- **(m + 1)/n + p an integer:** write B^p = x^(np)·(b + a·x^−n)^p; u = x^−n and t = sqrt(b + a·u) = y/x^((n+j)/2) (n + j is even here, so T is in Q(x)(y)) give `−(c/n)·u^k'·t^(2p)·du`, k' = −(m + 1)/n − p − 1, du = 2t/a·dt.
- **Neither:** the piece has no elementary antiderivative. The result is `RISCH_NONELEMENTARY` with that piece, the only proofs on the square-root path.

**Exactness.** R(t) is rational; R(T)·T' = b·y is checked exactly in Q(x)(y) before R is integrated (by `integrate`) and t = T is substituted back as for a parametrization (§11.10). As there, T need only satisfy T² = t²(T) formally, so x^((n+j)/2) needs no absolute value.

**Several pieces.** One piece proved non-elementary proves it for the whole integrand, whatever the other pieces do: the automorphisms y_i → ±y_i of Q(x)(y_1, .., y_n) carry Liouville's form of an elementary ∫ f to that of each image, and the signed average of the images is c_S·y_S. So `integrate_pieces` keeps going past an unsupported piece to look for a proof, which `1/((x+2)*sqrt(x^3+2)) + 1/sqrt(x^3+1)` gets.

**Examples.**
- `∫ x²/sqrt(x³ + 1) = 2/3·sqrt(x³ + 1)`, `∫ 1/(x·sqrt(x³ + 1)) = 1/3·ln|(y − 1)/(y + 1)|` (first case).
- `∫ sqrt(x⁶ + 1)/x⁴` and `∫ sqrt(x)·sqrt(x³ + 1)` = `∫ sqrt(x⁴ + x)` (second case; j = 1, n = 3).
- `1/sqrt(x³ + 1)`, `sqrt(1 − x⁴)`, `1/sqrt(x³ + x)` and `1/(sqrt(x)·sqrt(2 + 3x)·sqrt(2 − 3x))` (the binomial 4x − 9x³) are proved non-elementary; definite integrals of them give the number with "no elementary antiderivative".

**Tests.** `test_reg_integrate_chebyshev` pins 9 answers, each checked by its numeric derivative, and 7 proofs. On the Rubi benchmark, 154 problems refused as elliptic before are solved and 201 proved non-elementary, every one with an elliptic or hypergeometric answer in Rubi; 0 wrong.

### 11.13 Powers of x: u = x^n (`algsqrt.c`)

A one-root piece b·sqrt(U) with deg U ≥ 3 first tries u = x^n, for the largest n > 1 dividing every exponent of U (U = V(x^n)) such that x·b = C(x^n) (the exponents of x·b's reduced numerator and denominator all ≡ the same r mod n). Then `∫ b·sqrt(U) dx = (1/n)·∫ (C(u)/u)·sqrt(V(u)) du`, integrated as a one-root piece of degree deg U / n (recursively: parametrization, reduction, another power, or Chebyshev), and u = x^n is substituted back through `back_sum`, which now maps sqrt(V(u)) to sqrt(V(x^n)) = sqrt(U). The answer is exact because d/dx F(x^n) = n·x^(n−1)·F'(x^n), and checked as every square-root integral is. Elementarity is the same in u and in x (F(u^(1/n)) is elementary when F is), so a proof in u is one in x: `x/sqrt(x^6+1)` reduces to `1/(2·sqrt(u³ + 1))`. When no n fits, Chebyshev's test (§11.12) follows.

- `∫ x·sqrt((1 − x²)/(1 + x²))` (with §11.11: the piece sqrt(1 − x⁴)/(1 + x²)·x), `∫ x/sqrt(x⁴ + x² + 1)`, `∫ x⁵/sqrt(x¹² − x⁶ + 2)` (n = 6).
- `x/sqrt(x^6+x^2+1)` stays elliptic: u = x² gives the cubic u³ + u + 1.

**Tests.** `test_reg_integrate_power` pins 8 answers, 2 proofs and 1 refusal. On the Rubi benchmark, 85 problems refused as elliptic before are solved, 0 wrong.

### 11.14 exp under a root: u = e^(g·x) (`algsqrt.c`, `sqrtfield.c`)

**When.** f has exp nodes, each exp(k·x) with k a nonzero integer, and x appears nowhere else (`exp_scan`: no ln, sin, cos, polynomial or rational function in x). g is the gcd of the k.

**The substitution.** f becomes f(u)/(g·u) with exp(k·x) → u^(k/g) (`to_u`), an algebraic integrand in u, integrated as in §11.10–11.13. Then u = e^(g·x) is put back (`from_u`): polynomials and rational functions as sums Σ c·exp(k·g·x), ln|c·u^k| as k·g·x + ln|c|, and each term c_i(u) of a RootSum's S = Σ t^i·c_i the same way (`rootsum_map_terms`). This is exact, because d/dx F(e^(g·x)) = g·e^(g·x)·F'(e^(g·x)), and the answer is checked once more in x.

**Only u > 0.** Real x gives u > 0 only, so the integral runs with `SqfCtx.domain = SQF_POSITIVE`:
- **real somewhere** cuts the line also at 0 and samples only u > 0 (`sqrt(-exp(x))` is refused);
- the u-level check samples only u > 0;
- **squares come out.** A square factor h² of a radicand (or of its denominator) whose h has no root u > 0 (isolating intervals refined off 0) leaves the root as ±h, the sign of h on u > 0. `sqrt(1 + sinh²x)` is sqrt((u² + 1)²/(4u²)) = (u² + 1)/(2u) = cosh x. A factor with a root u > 0 stays, as a sign root (§11.16): `1/sqrt(cosh²x − 1)` is 1/|sinh x|, (u − 1)² under the root.

**Proofs.** Elementarity is the same in u and in x (G(ln(u)/g) is elementary when G is), so a proof in u is one in x, its part p(u) reported as p(e^(g·x))·g·e^(g·x): `exp(x)/sqrt(exp(3x) + 1)` is 1/sqrt(u³ + 1), and `sqrt(sinh x)` is elliptic.

**Tests.** `test_reg_integrate_exp_root` pins 10 answers (one with a RootSum), 2 proofs and 4 refusals. On the Rubi benchmark, 72 of the 156 exp-only problems with linear exponents are solved and 1 proved, 0 wrong; of the rest, 25 need an absolute value, 21 are elliptic and 19 are imaginary for every real x (`(-1 - sinh²x)^(3/2)`).

### 11.15 sin and cos under a root: u = tan, sin or cos (`sqrttrig.c`, `sqrtfield.c`)

**When.** f has sin(k·x) and cos(k·x) nodes only (k nonzero integers, x nowhere else, no exp or ln); g is the gcd of the k and θ = g·x.

**The maps.** Each of three maps is an isomorphism of differential fields from Q(sin θ, cos θ) onto Q(u)(y0), y0 a reserved root:
- u = tan θ: cos = 1/y0, sin = u/y0, y0² = 1 + u², and D_x = g·(1 + u²)·D_u;
- u = sin θ: cos = y0, y0² = 1 − u², D_x = g·y0·D_u;
- u = cos θ: sin = y0, D_x = −g·y0·D_u.
sin and cos of m·θ come from m rotations of (cos θ, sin θ) in the field (`trig_value`). Then `∫ f dx = ∫ f·dx/du du` (`sqf_form_dx`) is an algebraic integral in u (§11.10–11.14), exact because the identities are formal, and the answer gets u and y0 back: tan θ, sin θ or cos θ, and 1/cos θ, cos θ or sin θ. The answer is checked again in x. The maps are tried in the order tan, sin, cos; the first answer or proof is taken. Elementarity is the same on both sides of an isomorphism, so a proof in u is one in x, its part p(u) given as p(X)·dX/dx.

**The reserved root.** y0 stands for cos θ (or sin θ), with its sign, which is not what a written square root means: sqrt(1 − sin²θ) is |cos θ|. A written root whose radicand is y0's (up to a constant square) is therefore refused, and a written root dependent on it with others (sqrt(1 + sin)·sqrt(1 − sin)) is refused as a product of the others. Other roots are principal roots of real values of tan, sin or cos, so they mean the same in u.

**The domain.** u = sin θ and cos θ lie in (−1, 1): real somewhere samples there only (the line also cut at ±1), squares h² with no root in (−1, 1) leave roots as ±h, and the u-level check samples |u| < 1. For tan the domain is the line.

**Examples.** `∫ (1 − 3·tan x)/sqrt(4 + 3·tan x)` (tan; Rubi gives √2·artanh(...)), `∫ sqrt(cos 2x)·cos x` (sin: sqrt(1 − 2u²)), `∫ sec x·sqrt(4 + 3·sec x)·tan x` (cos: sqrt((4u + 3)/u)·(−1/u²)), `∫ sqrt(1 + sin x) = −2·cos x·sqrt(1 + sin x)/(1 + sin x)`. `sqrt(cos x)` and `1/sqrt(sin 2x)` are proved elliptic: for sqrt(cos x), u = cos gives −sqrt(u)/y0, whose root product u − u³ is a binomial that Chebyshev's test rejects.

RootSum terms are put back the same way (`rootsum_map_terms`): `sqrt(tan(x)^2 + 2*tan(x) + 2)` has one over 16t⁴ + 8t² + 5.

**Tests.** `test_reg_integrate_trig_root` pins 10 answers (one with a RootSum), 2 proofs and 3 refusals. On the Rubi benchmark, 111 problems are solved (13 of them with a RootSum put back, with the exp ones) and 1 proved, 0 wrong; of the rest, 76 needed |cos| or |sin|, now mostly sign roots (§11.16).

### 11.16 Absolute values: sign roots (`sqrtfield.c`, `algsqrt.c`, `sqrtdef.c`)

**Sign roots.** A radicand that is a perfect square r²·h² (after normalization, U = w a square) used to be refused, since y² = h² makes Q(x)(y) no field. Now sqrt(r²h²) = |r|·|h| with |h| = Π |p|^e over h = Π p^e (p irreducible, primitive, lc > 0): p^e for even e, p^(e−1)·|p| for odd e (`abs_value`). Each |p| is a *sign root* y = sqrt(p²) (`SqfCtx.sign`): y² = p² and y' = (p'/p)·y, the usual root rules, so arithmetic and the derivative are unchanged, and y/p = ±1 is constant wherever p ≠ 0. Sign roots are skipped in the independence check (p² changes no squareness), and two different p are independent. An element such as |x| − x has no inverse (its norm is 0): dividing by it is refused ("zero on an interval").

**Integration.** A piece c·y_S with sign roots T ⊂ S is (y_T/P_T)·(c·P_T)·y_(S−T), P_T = Π p_i, and y_T/P_T is locally constant, so `∫ c·y_S = (y_T/P_T)·∫ (c·P_T)·y_(S−T)` (`integrate_signed`), the answer on each interval between roots of the p_i (as ln|x| is), put back in canonical form: `∫ sqrt(x²) = 1/2x·sqrt(x²)`, `∫ 1/sqrt(x²) = sqrt(x²)/x·ln|x|`. Proofs carry over (a constant ±1 changes no elementarity).

**On a domain.** For u = e^x, sin or cos, squares whose base has no root in the domain still leave the root as ±h (§11.14); the others become sign roots: `1/sqrt(cosh²x − 1)` = 1/|sinh x|, (u − 1)² with u = 1 inside. A written root equal to the reserved y0 is still refused, but another map may see |cos| as a sign root (u = cos: sqrt(1 − sin²) = |u|). With a reserved root, sqrt(P/Q) for Q > 0 everywhere is taken as sqrt(P·Q)/Q, which keeps 1 + u² (tan) out of the split: `sin(x)/sqrt(sin(2x))`. All three maps are tried and the shortest answer kept. When all three refuse (usually a root of sin and a root of cos together, which leaves a root of an expression in y0 in every map), the half angle u = tan(φ/2), φ = g·x, is tried last: cos(m·φ) + i·sin(m·φ) = (1 + i·u)^(2m)/(1 + u²)^m, so sin and cos are rational in u and every root is a root of a rational function of u, for the several-roots integrator; dx = 2/(g·(1 + u²)) du. Since u = sin φ/(1 + cos φ) is rational in sin and cos, Q(sin, cos) = Q(u) as differential fields and proofs carry over (`sqrt(sin(x))*sqrt(cos(x))`). u goes back as sin(φ/2)/cos(φ/2) and the answer is checked in x. It runs last because its answers are longer.

**Definite integrals** (`definite_signed`). [a, b] is cut at the rational roots of the sign roots' p strictly inside (a linear p has its exact root; an irreducible p of degree ≥ 2 has irrational roots only, and one inside is refused: `sqrt((x² − 2)²)` on [0, 2]). On each piece |p_i| = s_i·p_i with s_i the sign of p_i inside (`sqf_fix_signs`), and the integrand without sign roots goes to the ordinary definite integral (rational or one root), the pieces summed: `∫₀³ x·|x − 1| = 29/6`, `∫₋₁² |x(x − 1)| = 11/6`.

**Tests.** `test_reg_integrate_abs` pins 10 answers, 5 definite values and 2 refusals. On the Rubi benchmark, 135 problems are solved (the 53 refused as absolute values, most of the 76 |cos| or |sin|, and others), 0 wrong; 22 |cos| or |sin| cases remain (`sqrt(sin(x)·tan(x))`).

### 11.17 Substitutions: u = c + d·x, u = sqrt(a·x + b) and u = ln(x) (`sqrtsubst.c`)

**When.** `integrate_sqrt` first runs without substitutions (`integrate_sqrt_plain`: the exp and trig maps of §11.14–11.15, else algebraic). Only when that refuses for a transcendental function it cannot place (x outside it, or an argument that is not k·x) are these tried.

**u = c + d·x, first.** `integrate_sqrt` starts with `integrate_sqrt_shifted`: when every exp, sin and cos argument is a rational multiple of one linear L = c + d·x with c ≠ 0 (`common_affine`: each argument canonical, degree 1, proportional to the first), x = (u − c)/d turns them into multiples of u and dx = du/d. The maps of §11.14–11.15 need k·x, so `sin(5+7x)` under a root was refused before. Every polynomial is composed and made canonical (`composed` through `expr_map_polys`, so sin(7·((u − 5)/7) + 5) is sin(7u)), the integral in u is the whole of `integrate_sqrt` (one level: the arguments now have no constant), and u = L goes back the same way, checked in x; a proof's part p(u) becomes p(L)·d. Arguments that are not multiples of one L (sin(1 + x)·cos(2 + x)) would need cos(1)-like constants and are left alone.

**u = sqrt(L), L = a·x + b** (the first square root of a linear polynomial in f, or a power L^(n/2)). Every sqrt(q·L) becomes sqrt(q)·u and (q·L)^(n/2) becomes (sqrt(q)·u)^n, x elsewhere (u² − b)/a (`in_root`), times dx/du = 2u/a. The integrand in u has that root no more: `exp(sqrt(x))` is 2u·e^u, `ln(x)/x^(5/2)` is 2·ln(u²)/u⁴. It goes to Risch (exp, ln, sin, cos), the algebraic integrator (other roots), or the rational one. Then u = sqrt(L) is put back with polynomials split by parity, u^(2k) = L^k and u^(2k+1) = L^k·sqrt(L) (`poly_in_root` through `expr_map_polys`, so no sqrt(x)^2 is left), inside every function and RootSum term.

**u = ln(x).** f must be x^(−1)·G(ln x): `log_form` tracks the power of x through the tree (x^k for x, monomials, products, quotients and integer powers; sums need equal powers; under a root, exp, sin, cos or atan only x^0), with ln|c·x^j·G| = j·u + ln|c·G| (just j·u when |c·G| = 1; another constant, such as ln 2, would stay and is refused). Then ∫ f dx = ∫ G(u) du. The answer holds for x < 0 too: G(ln|x|) has derivative G'(ln|x|)/x, and no power of x hides under a root.

**Exactness.** Both are substitutions with exact inverses on their range (x = (u² − b)/a for u ≥ 0; x = ±e^u), so the answer in u gives one in x by the chain rule; it is checked once more in x. Proofs carry over: an elementary ∫ f dx gives an elementary ∫ g du (compose with the algebraic sqrt(L) or with ln), and a proof's part p(u) is reported as p(U)·U'. `cos(x)/sqrt(x)` (Fresnel C), `sqrt(x)·exp(x)` (erf) and `ln(x + sqrt(1 + x))/x` (a polylogarithm) are proved non-elementary.

**Tests.** `test_reg_integrate_substituted` pins 11 answers, 3 proofs and 3 refusals. On the Rubi benchmark, 53 problems are solved and 10 proved, every proof with a special-function answer in Rubi (Fresnel, erf, polylogarithm), 0 wrong.

### 11.18 Real forms of RootSums over an even quartic (`rootreal.c`)

**When.** A RootSum(q(t), t -> t·ln(S(t, x))) with q = c4·t⁴ + c2·t² + c0 (no odd powers), from the rational integrator (when `rootform.c` finds no closed roots) or from the algebraic one (at the end of `integrate_algebraic`, in u before an exp or trig map puts u back). Risch's RootSums over exp, ln or tan towers are kept.

**The pairs.** The roots are ±τ with z = τ² a root of c4·z² + c2·z + c0, so z ∈ Q(√D), D = c2² − 4·c4·c0 (not a square: q is irreducible). With S = Σ t^i·s_i, S(±τ) = E ± τ·O, E = s0 + z·s2, O = s1 + z·s3, and a pair contributes τ·ln(S(τ)/S(−τ)).
- **D > 0, z > 0** (τ real): √z·ln|(E + √z·O)/(E − √z·O)|.
- **D > 0, z = −w < 0** (τ = i√w): S(−τ) is the conjugate of S(τ), so the pair is −2√w·atan(√w·O/E).
- **D < 0** (z = zr + i·h, h > 0, τ = a + ib with a = sqrt((|z| + zr)/2), b = sqrt((|z| − zr)/2), |z| = sqrt(c0/c4)): the four roots give 2·Re[τ·ln(S(τ)/S(−τ))]. With E = Er + i·h·s2, O = Or + i·h·s3 and W = Ē·O = Wr + i·h·V, |S(±τ)|² = P ± 2(a·Wr − b·h·V), P = |E|² + |z|·|O|², and arg S(τ) − arg S(−τ) = arg(|E|² − |z|·|O|² + 2i(a·h·V + b·Wr)), so the sum is a·ln((P + 2(a·Wr − b·h·V))/(P − 2(a·Wr − b·h·V))) − 2b·atan(2(a·h·V + b·Wr)/(|E|² − |z|·|O|²)). Since a·b = h/2, b = a·h/(|z| + zr), so 2(a·Wr − b·h·V) = 2a·(Wr − g·V) with g = h²/(|z| + zr) in Q(√m), and 2(a·h·V + b·Wr) = 2a·(h·V + (h/(|z| + zr))·Wr). When Wr and V are polynomials, each monomial's coefficient 2a·c, c ∈ Q(√m), is one root ±sqrt(4a²·c²) (denested when it can be), and the monomials of one root are joined into one polynomial times it, where it was a sum of two nested roots: `1/(x^4+x^2+2)` has sqrt(−1 + 2·sqrt(2))·x where it had sqrt(14 + 28·sqrt(2))·x/4 − sqrt(7)·sqrt(−14 + 28·sqrt(2))·x/28. A root's square factors s² come out for s up to 10,000 only (`SQUARE_SEARCH`): these radicands reach hundreds of digits, and trial division to their square root timed out `1/((1 + x + 2*x^2)^5*(3 - 2*x)^(11/2))`.

**Constants.** Er, Or, |E|², |O|², Wr and V have rational coefficients and are folded (`canonicalize`, or `simplify_sqrt` over Q(x)(y) for square-root terms). The other constants are sums Σ r_i·sqrt(m_i) or one term times a nested sqrt(P + Q·√n) (integers P, Q, a square factor of gcd(P, Q) taken out); sqrt(p + q√m) is denested to sqrt((p + n)/2) ± sqrt((p − n)/2) when p² − q²·m = n². A one-term constant scales a polynomial; a constant of several terms stays one factor. An atan whose denominator is A + c·B (c irrational) is written atan(num·(A − c·B)/(A² − c²·B²)), the same value with a rational denominator, so that definite integrals find its poles and correct the jumps.

**The check.** Each conversion is compared with the RootSum (which `expr_eval` evaluates) by central differences at fixed points; on a mismatch the RootSum stays. Constant folding writes an atan's sum factors with a positive leading term, so that equal values print alike.

**Results.** `∫ 1/(x⁴ + 3x² + 1) = (−1/2 + √5/10)·atan((−1/2 − √5/2)/x) + (−1/2 − √5/10)·atan((−1/2 + √5/2)/x)`; `∫_{−∞}^{∞} 1/(x⁴ + x² + 2) = π·sqrt(−14 + 28√2)/14`; `∫₀¹ 1/((x² + x + 1)·sqrt(3 − x²))` is exact. On the Rubi benchmark, 137 of the 254 answers with a RootSum are now written this way, every one still checked at 30 digits.

**Tests.** `test_reg_rootsum_real` pins 4 forms (each checked by its derivative), 3 definite values and 1 RootSum kept (`1/(x^4+x+1)`); three definite tests that expected only a number now expect an exact value.

### 11.19 Fractional powers (`fracpow.c`)

**When.** `integrate_sqrt` sends an integrand with a power whose exponent has a denominator of 3 or more here (`expr_has_fracpow`), and also one the square-root path refuses as "a square root of another square root". `expr_has_sqrt` is true for any non-integer power, so `simplify`, `differentiate` and definite integrals refuse these with a reason instead of the old "not a polynomial".

**One base.** `scan` collects the radicals (`sqrt(B)` counts as B^(1/2)). Their bases must be one rational function B, not a constant, and N = lcm of the denominators is at most 36. For e = 0, the lowest and the highest exponent of B (`candidates`), V = B/x^e is written as a function of w = x^k (k the gcd of its exponents) and factored. It must be λ·L1^a1·L2^a2 with L1 and L2 monic linear in w (L2 may be absent), gcd(a1, N) = 1 and, with an L2, N | a1 + a2 (m = (a1 + a2)/N).

**The substitution.** Take y = B^(1/N)·x^(−e/N)·L2(x^k)^(−m), principal values. Then y^N = λ·M^a1 with M = L1/L2, for every complex x, because only integer powers of principal roots are taken.
- With α·a1 + β·N = 1, s = y^α·M^β has s^N = μ·M, μ = λ^α, a Möbius function of w. So w = W(s) = (μ·c1 − c2·s^N)/(s^N − μ), or s^N/μ − c1 without an L2.
- Also y = λ^β·s^a1.
- Each radical B^(p/q), with j = N·p/q, is therefore x^(e·j/N)·L2(W)^(m·j)·λ^(β·j)·s^(a1·j).
- `to_y` turns f into x^J·G with G rational in s. Polynomials must be x^j·A(x^k), and the J of two summands must differ by a multiple of k.
- When (J + 1)/k = m' is an integer, f dx = W^(m'−1)·G·W'/k ds, a rational integral (capped at degree 240).
- e = 0 with V linear is the first case of Chebyshev's theorem, (m + 1)/n an integer. e = n, with V = (b·w + a)/w, is the second, (m + 1)/n + p an integer.

**Back in x.** The rational summands of the answer are first added into one fraction (`rational_first`). Each fraction num(s)/den(s) is then written as Σ_r A_r(x)·s^r with s^N = μ·M(x^k).
- A denominator D_r·s^r with one power is inverted: s^(i−r) = s^(i−r+N)/s^N.
- The powers s^r for 0 < r < N are B^(α·r/N)·x^(−e·α·r/N)·R^r with R = L2^(−m·α)·M^β. The whole powers of B and x fold into A_r, leaving B^(k/N) with 0 < k < N, and `sqrt(B)` for a half.
- A fraction base is printed with a positive leading numerator coefficient.

**Other changes.**
- **Shift** (`by_shift`): for a polynomial base, x = t + c with c = −b_(n−1)/(n·b_n), then the polynomials are composed back exactly. `1/(x^3-3x^2+7x-5)^(1/3)` becomes (t³ + 4t)^(−1/3), a power of t times a linear function of t².
- **u = B** (`by_inner`): f = R·B^p with R/B' a rational function of B, whose numerator and denominator are B-adic with constant digits. Then ∫ S(u)·u^p du is taken and u = B is composed back.
- **Several bases** (`by_combining`): a product R·Π B_i^(p_i) is integrated as R·(Π B_i^(N·p_i))^(1/N), with P^(−1/N) for a reciprocal. This equals f where f is real up to the sign conventions of principal roots, and the final check against f decides.
- **Inner roots** (`by_inner_root`): roots of one Möbius V = (α·x + β)/(γ·x + δ) (a linear L included), at any depth, under other radicals. With t = V^(1/M) they become powers of t, x = X(t) = (δ·t^M − β)/(α − γ·t^M). Back, t^i = V^(i div M)·V^((i mod M)/M), one fraction at a time, with a division a/p first written (1/p)·a so that 1/p maps back whole.
- **Inner quadratic roots** (`by_conic`): sqrt(Q), Q quadratic, inside another radical's base. The conic's rational parametrization (`conic_param`, exported from `algsqrt.c`) gives x = X(t), sqrt(Q) = Y(t), t = Ta(x) + Tb(x)·sqrt(Q). Back, when f has one outer root W = sqrt(ρ), ρ = c + d·sqrt(Q) with d ≠ 0 (`shorter_conic`), the answer in t is split into its algebraic summands and the rest (ln, atan). The algebraic part is A0(t) + A1(t)·W, with A0 the root-free part (`sqrt_shape`, when it has one root in t) and A1 = (alg − A0)/W rational (`simplify_sqrt`). A1(T) = a + b·sqrt(Q) exactly, and sqrt(Q) = (W² − c)/d, so A1·W = α·W + β·W³ with α = a − b·c/d and β = b/d. The relation W⁴ = 2c·W² + e, e = d²·Q − c², moves this to (W⁻¹, W) and (W⁻³, W⁻¹), and the shortest of the three windows is kept: `sqrt(1+sqrt(1+x^2))` gives `2/3x / sqrt(1 + sqrt(1 + x^2)) + 2/3x * sqrt(1 + sqrt(1 + x^2))` (63 characters, Rubi 69; it was 237). The rest, and every answer this does not fit, has t substituted whole (`x + sqrt(x^2 + 1)`). Expanding into a + b·sqrt(Q) would be exact but cancels badly in doubles: `sqrt(1+sqrt(1+x^2))` came out with 8 digits lost at x = 17 and failed the check. A shortened answer is checked like any other, and on failure the whole-t form is used.
- Both send the integrand in t, one level less nested, back to `integrate_sqrt`, so `1/sqrt(2+sqrt(1+sqrt(x)))` unwinds level by level. The check also uses the points X(t_i) for the sample points t_i of the integrand in t, which matters for narrow domains (`sqrt(1-sqrt(x)-x)` is real on 0 < x < 0.38). The strict check shrinks its difference step next to a branch point until two estimates agree, and compares the Richardson value (4·d2 − d1)/3.

**The check.** Every answer is differentiated numerically and compared with f to about 1e-6 (`sqrt_agree_points`). The points are the fixed ones plus points placed by the real roots of f's polynomials and radical bases: inside each gap, just beyond both ends, and far out, so that `(x - 20)^(1/3)` is checked above 20. At least 3 points must agree. An answer with too few points where f is real and the answer evaluates (a RootSum, say) is refused with that reason, not passed unchecked.

**Pullbacks** (`by_pullback`), for pseudo-elliptic integrands, whose curve y^N = B has genus ≥ 1 although the integral is elementary. Take f = S·B^(q/N) (`mono_split`) and u = R/y with R a polynomial, so u^N = w = R^N/B ∈ Q(x). Since u' = K/y with K = (N·B·R' − R·B')/(N·B), with s ≡ −(q + 1) mod N the form is f·dx = u^s·H du, with H = S·B^m/(K·R^s) ∈ Q(x) and m = (q + 1 + s)/N. Then f·dx is rational in u exactly when H = T(w) for a rational T. That is decided exactly (`as_function_of`): deg T = deg H/deg w must be an integer, the coefficients of T = P/D solve the linear system Hn·D(w)·wd^k = Hd·P(w)·wd^k (`matrix_rref`), and T(w) = H is confirmed by composing. ∫ u^s·T(u^N) du is rational, and u^i = R^i·B^(−i/N) is put back.

The candidates for R are x, the linear factors of B and S, and first the tangent line N·B(x0) + B'(x0)·(x − x0) at each rational pole x0 of S. Rubi's answers show this:
- u = x/y for every fourth root of an even quadratic, as in `1/((2-x^2)*(x^2-1)^(1/4))`, which gives −2/(u⁴ − 4) du;
- u = (x − 2)/y for `1/(x*(x^2-3*x+2)^(1/3))`;
- u = (x − 1)/y for `1/((1+x)*(1-x^3)^(1/3))`.

**Splits** (`by_split`, after everything else). A sum whose terms' powers of B differ by integers is first written as one S·B^p, as in `(1-x^6)^(2/3)*(1 + 1/x^6)`, whose two terms are each non-elementary by Chebyshev. Otherwise, with B even, the even and odd parts of S are taken; otherwise the partial fractions of S. Each piece goes through every strategy but the split, and all must succeed. A piece's proof proves nothing about the sum.

**Cube roots of even quadratics** (`by_closed_form`). f = k/((x² + c')·(a + b·x²)^(1/3)) with a > 0 and b·c' = 9a (family A) or b·c' = −3a (family B) is elementary. Its curve has genus 1 and its poles lie at irrational points, so no pullback candidate exists; Rubi's answers come from a 3-torsion point. With q = sqrt(|b/a|), s = q·x and Y = (a + b·x²)^(1/3)/a^(1/3), the integral is K·F0(s, Y), K = ±k·b/(a^(4/3)·q). F0 is one of four canonical antiderivatives, for 1/((1 ± s²)^(1/3)·(9 ± s²)) and 1/((1 ± s²)^(1/3)·(3 ∓ s²)); each was checked to 30 digits. atanh(z) is written ½·ln|(1 + z)/(1 − z)|, as a ratio over x where z has one. The constants are exact products r·2^(e/3)·sqrt(n)/a^(1/3) (`Coef`), so 1/(2·2^(2/3)·√3) prints as 1/12·2^(1/3)·√3. The answer is checked like any other, and anything else is refused. All 11 such rows of Rubi are solved.

**Powers of monomials** (`power_of_monomial`, first in `integrate_fracpow`). (c·x^m)^(p/q) with c > 0 a q-th power and m > 0 is replaced by c^(p/q)·x^(m·p/q) when that is exact wherever the power is real: m odd (the power is real only for x > 0, where both agree), or m even with m·p/q an even integer (|x|^(m·p/q) = x^(m·p/q)). Other even cases are |x|^r and are left alone, and so is x^(p/q) itself (folding it would recurse). The folded integrand goes back through `integrate_sqrt` while a root is left, otherwise through `integrate`; the answer is checked against the original integrand, so only where it is real, and a proof found after folding is not reported (it would hold for x > 0 only). `1/(1+(x^3)^(2/3))` gives atan(x), as Rubi's x·atan((x³)^(1/3))/(x³)^(1/3) does for x > 0. The 3 such rows of Rubi are solved.

**Proofs.** Only when no substitution applies: f = c·x^m·B^p (`mono_split`, cofactor a monomial), B = x^j·(a + b·x^n) of two terms, and none of p, (m' + 1)/n, (m' + 1)/n + p an integer, with m' = m + j·p. Chebyshev's theorem holds for rational m, n and p. A sum, or another cofactor, is never a proof (`1/((3-x^2)*(1+x^2)^(1/3))` is elementary by other means and is refused).

**Results.** Of Rubi's 462 problems with such powers, 221 are solved and 57 proved, each proof matching a special-function answer in Rubi (hypergeometric, elliptic), with 0 wrong. Of the 105 nested roots left after that, 50 are solved by inner roots and conics; with roots of linear roots, 66 of the 95 that were "a square root of another square root" are solved. Still refused (elementary in Rubi + special functions in Rubi):
- 62 that fit nothing (11 + 51). The 11 are `1/((x+1)*(x^3+2)^(1/3))`, shifted cubics, two real-nowhere fourth roots and 5 rows where Rubi's own answer is 0. The 51 are likely non-elementary but have no proof here;
- 12 roots of roots whose inner radicand is cubic or quartic, or with a complex answer (`sqrt(sqrt(x^4+1)+x^2)/sqrt(x^4+1)`, `sqrt(x+sqrt(1+x))/(1+x^2)`), and 12 with constants such as sqrt(3) under the root;
- 50 with exp, ln, sin or cos, inside the base (24) or beside it (26);
- 19 with constant bases such as `2^(1/3)` (7 + 12);
- 12 with two bases that do not combine (4 + 8).

**Tests.** `test_reg_integrate_cube_even` pins 5 closed forms (both families, both signs, a scaled one). `test_reg_integrate_pullback` pins 6 pullback and split answers and 2 refusals. `test_reg_integrate_nested` pins 7 nested answers (three shortened over W) and 2 refusals. `test_reg_integrate_fracpow` pins 11 answers (each checked by its derivative), 3 proofs and 4 refusals, and checks that `simplify` refuses x^(1/3). There are 10 golden rows, and `tools/readme_examples.py` (in `make check`) replays the README's console examples, these included.

### 11.20 Logarithms of algebraic functions: by parts (`sqrtparts.c`)

**When.** After the substitutions of §11.17 refuse an integrand with ln, `integrate_sqrt` tries integration by parts.

**Shape.** `lin_of` writes f as A + Σ B_i·ln(H_i) (at most 4 logs), with A, B_i and H_i algebraic: x, square roots and fractional powers, no exp, ln, sin or cos. ln must appear linearly: sums, products and quotients by algebraic factors. ln·ln, ln in a denominator or under a root are refused.

**Parts.** Each G_i = ∫ B_i must come out purely algebraic: no ln, atan or RootSum. Then ∫ f = Σ G_i·ln(H_i) + ∫ R with R = A − Σ G_i·H_i'/H_i, an algebraic integrand for the root paths (several radicands go to `sqrtfield.c`). The ln arguments are printed simplified. The whole answer is checked numerically at 3 or more points where f is real.

**Proofs.** Σ G_i·ln(H_i) is elementary, so if ∫ f were elementary then ∫ R would be too. A proof for ∫ R is therefore a proof for ∫ f. A G_i that is not algebraic proves nothing: other choices of parts might work.

**Powers of x.** When ln parts do not apply and f has exp, sin or cos, `power_parts` writes f = Σ x^k·g_k (k ≤ 6) with x only inside exp, sin and cos in each g_k (`x_outside`; x^0 is never built, since it would count as x). Each G_k = ∫ g_k must have no x outside those functions either; then ∫ f = Σ x^k·G_k − ∫ (Σ k·x^(k−1)·G_k − g_0), the rest one power lower, so the recursion through `integrate_sqrt` ends. G's leading constant is printed in front (2·x·sin(x)…). This is what Rubi's paired rows such as `x/cosh(x)^(3/2) + x*sqrt(cosh(x))` need: each term alone is elliptic, the sum is d/dx of an algebraic function (§11.21).

**Tests.** `test_reg_integrate_sqrt_parts` pins 5 answers and 2 refusals. On the Rubi benchmark, 37 problems are solved, such as `ln(x + sqrt(1 + x^2))`, `x*ln(x)/sqrt(x^2-1)` and the `x^k*ln(-1+4x+4*sqrt(x^2-x))` family, with 0 wrong; powers of x add about 33 more.

**ln with sin/cos and exp.** The ln decomposition takes any cofactor without ln (roots, exp, sin, cos), and a power k of each ln (ln(h)^k for k ≤ 6, or 1/ln(h)). For each term B·ln(H)^k, "the derivative divides" comes first: q = B/(H'/H) must be a rational constant c, decided exactly (`exact_constant`: Q(x) by `canonicalize`, the tan(H) field by `tan_form` (num and den both constant in θ, their ratio in Q), the exp field by `exp_form`, roots by `simplify_sqrt`); then the term is c·ln(H)^(k+1)/(k+1), or c·ln|ln H| for k = −1 (`ln(cos(x))*tan(x)`, `tan(x)/ln(cos(x))`). Otherwise k must be 1 and ∫ B must have no ln, atan or RootSum (exp, sin, cos allowed), and the term goes by parts. Each piece goes to the integrator its functions call for (`integrate_any`). The trig integrator calls this (`integrate_ln_trig`) when f has ln, after u = ln(a·x + b) (§11.23).

**Inverse functions by parts when the substitution is large.** `arcsubst.c` takes asin .. atanh of a Möbius L through u = F(L) first. For asinh and acosh of 1/(c·x), x = 1/(c·sinh u) puts the integrand's other roots under exp(u), and the answer comes back with nested roots of e^u = L + sqrt(L² ± 1): `x^11*(2+3*acosh(1/(5*x)))/sqrt(1-5^4*x^4)` had 47,849 leaves. When the substituted answer has more than 60 leaves, `integrate_arc_parts` is tried too and the shorter kept (both are checked): 179 leaves there, by Rubi's route (G = ∫ B algebraic, G·F(L) − ∫ G·F'(L)). At 60 leaves, 312 specialized answers came out shorter and 1 longer by 6 leaves; at 30 one more answer came within twice Rubi's size and 7 came out longer.

### 11.21 Algebraic antiderivatives under one root of any degree (`algpart.c`)

**Problem.** ∫ b·y, y = sqrt(U), deg U ≥ 3, b ∈ Q(x). The integral is generally elliptic, but it may be Q·y with Q ∈ Q(x): exactly when Q' + Q·U'/(2U) = b.

**Ansatz.** b = N/M. At a pole of order e + 1 of b, Q has a pole of order e (at a root of U too: the coefficient there is (1/2 − e)·c ≠ 0), so Q = A/W with W = gcd(M, M'). At infinity Q ~ x^d gives b ~ (d + n/2)·x^(d−1), n = deg U, so d = deg b + 1, or d = −n/2 when n is even and the leading terms cancel. That bounds deg A ≤ deg W + d (at most 63 unknowns).

**Solve.** Multiplying out: (2U·(A'·W − A·W') + A·W·U')·M = 2U·N·W², linear in A's coefficients; columns L(x^i) and the right side go into one augmented matrix, `matrix_rref`, free unknowns 0. The solution is checked exactly (Q' + Q·U'/(2U) − b = 0 in Q(x)); none means "not of this form", never a proof.

**Where.** `integrate_one_root` for deg U ≥ 3, after u = x^n and Chebyshev's substitutions found nothing, and never in place of a Chebyshev proof. The trig and exp maps reach it too: sqrt(cos(x)) becomes the root of a cubic in u = cos(x).

**Tests.** `test_reg_integrate_alg_part` pins 6 answers (with powers of x by parts), one Chebyshev proof that stays a proof, and one refusal. With §11.20's powers of x, 52 more Rubi problems are solved, 0 wrong.

### 11.22 Trager's log part under one root (`trager.c`)

**Split.** `hermite_log_split` (algpart.c) solves b = Q' + Q·U'/(2U) + P/(D·U) in one linear system: D the distinct factors of b's denominator off U (none with odd deg U: no log part, an early exit), Q = A/W as in §11.21 with deg Q ≥ −1 allowed, deg P ≤ deg D + 2g − 1 (+1 for even deg U, where ∞ splits), g the genus; checked exactly. The solution is unique: x^j·dx/y for j ≤ 2g − 1 (odd deg U) or j ≤ 2g (even) are independent modulo exact differentials (a basis of the de Rham cohomology of the affine curve), so the bounds that admit second-kind rests change no answer.

**Residues.** At a root a of D, the places (a, ±y(a)) carry residues ±ρ(a)/y(a), ρ = P/D'. Per irreducible factor F of D, s = ρ²/U mod F must be a rational constant (else refused); factors with the same s form one class D_c (grouped by value: a divisor over one factor need not be torsion when the whole class is). Residue 0 factors carry no logarithm.

**The function.** On a class, y = sqrt(s)·Z near the places with residue +sqrt(s), Z ≡ ρ/s (mod D_c) lifted by Newton's iteration to Z² ≡ U/s (mod D_c^m). g = sqrt(s)·A + B·y vanishes m times there exactly when A + B·Z ≡ 0 (mod D_c^m), linear over Q. For m = 1 .. 12 and pole orders N = m·deg D_c .. m·deg D_c + deg U at ∞ (g may also vanish at branch points: `(1+x)/((2-x)*sqrt(1+x^3))` has norm (x − 2)³·(x + 1)), deg A ≤ N/2 and deg B ≤ (N − deg U)/2; each null vector with A, B ≠ 0 is tried. With T = (2U·(A·B' − A'·B) + A·B·U')/(s·A² − B²·U), d/dx[sqrt(s)·ln(g/ḡ)] = s·T·y/U; a candidate is kept when κ·s·T matches P/D's partial fraction at D_c up to a polynomial (κ from the residues), and at the end Σ κ_c·s_c·T_c = P/D must hold exactly.

**Printing.** A and B are scaled together (g/ḡ unchanged): B monic, then integer coefficients, sqrt(|s|) = r·sqrt(m) folded into A, A's lead positive (the term's sign flips). s > 0 gives κ·sqrt(s)·ln|(sqrt(s)·A + B·y)/(sqrt(s)·A − B·y)|, s < 0 gives −2κ·sqrt(−s)·atan(sqrt(−s)·A/(B·y)). The answer with Q·y is checked numerically at 3 points or more.

**Quadratic residues.** When S = ρ²/U mod F is not a constant but S² = α·S + β (degree 2 over Q), with u = α/2 and N = −β a rational square, the residues on F are ±sqrt(X) ± sqrt(Y), X, Y = (u ± sqrt(N))/2: from (sqrt(X) + ε·sqrt(Y))² = X + Y + 2ε·sqrt(X·Y), so 2ε·sqrt(X·Y) = S − u at each place. Each component is a class of its own: at the places where its sign is +, y/sqrt(X) = ρ/(X + (S − u)/2), an element of Q[x]/F, and likewise for Y. A class's start Z0 is combined across factors by the CRT, and its residue numerator is X·Z0·D' mod D_c (P itself for a rational s), which the κ test uses. `sqrt(1-x^4)/(1+x^4)` has residues ±1/4 ± i/4 (X = 1/16, Y = −1/16: an ln and an atan with rational A, B); `x/((x^3+8)*sqrt(x^3-1))` mixes a rational class (x + 2) with the components sqrt(3)/36 and i/36 of x² − 2x + 4.

**Residues at infinity** (`pell.c`). For even n = deg U, ∞ splits into ∞±, rational when lc(U) is a square, and `hermite_log_split` then allows D = 1 (deg P ≤ genus). With no finite poles the log part is λ·ln(g) for g = A + B·y with divisor m·∞+ − m·∞−, that is A² − B²·U = κ ≠ 0 (Pell's equation). With t = 1/x, S(t) = sqrt(t^n·U(1/t)) as a power series (S(0) = sqrt(lc U), each coefficient from 2·s0·s_j = v_j − Σ s_i·s_(j−i)), Ã = t^m·A(1/t), B̃ = t^(m−n/2)·B(1/t), the zero of order m at ∞− is Ã − B̃·S = O(t^(2m)): a Padé system of 2m equations in 2m − n/2 + 2 unknowns, nontrivial exactly when ∞+ − ∞− is torsion of order dividing m. m runs from n/2 to 24; a null vector is kept when B ≠ 0, A² − B²·U is a nonzero constant κ, and 2κ·P = λ·(2U·(A·B' − A'·B) + A·B·U') for a constant λ (since d/dx ln(A + B·y) = that·y/(2κ·U)). A and B are scaled to integer coefficients (a constant inside the ln). `x/sqrt(x^4+10*x^2-96*x-71)` has m = 8, the classical example.

**Proofs.** What the logs leave is R·dx/y with R a polynomial: P itself when D = 1 (`first_kind_remains`), P/D − Σ κ_c·s_c·T_c after Trager's classes (`logs_match`), or 2κ·P − λ·W after Pell's unit (λ fixed by the x^g coefficient, the residues at ∞±). When R ≠ 0, deg R ≤ 2g − 1 (odd deg U) or deg R ≤ 2g with no x^g term (even), and U is squarefree, R·dx/y has no residues and is not exact, so ∫ b·y is not elementary: an elementary integral of a differential without residues is algebraic (in Liouville's form the logarithms' residues Σ c_i·ord(v_i) vanish everywhere, so with the c_i independent over Q each v_i is constant), and an algebraic v with dv = R·dx/y is regular off ∞, which the basis above rules out. The choice of the log functions does not matter. The reason is `ELLIPTIC_PROOF`, and like Chebyshev's it proves a whole sum of root products from one piece (`sqrt_is_proof`). `1/((x+1)*sqrt(x^3+1))` leaves (x + 1)/(3y) after a Hermite step, `1/((x-2)*sqrt(x^3+1))` leaves dx/y after the log at x = 2, `(1+x)/sqrt(x^4+1)` leaves dx/y after Pell takes x/y. Poles whose residues are all 0 (D | P) leave the polynomial P/D, tested the same way.

**Mazur's bound** (`mazur.c`). When Trager's search fails, genus 1 is decided for rational poles. For a squarefree cubic U the residue at the place (a, y(a)) over a root a of D is ρ(a)/y(a) (∞ is one place, residue 0). With every residue at a rational a (a factor of degree ≥ 2 must carry none), U(a) = d·q² sorts the poles into square classes (U(a_j)/U(a_i) a rational square), whose residues lie in Q·(1/sqrt(d)) and are independent across classes. By Risch and Trager an elementary integral needs each class's divisor Σ w·((a, q·sqrt(d)) − (a, −q·sqrt(d))), w = ρ/q, to be torsion; with ∞ as the identity, (P) − (−P) is 2P, so the test is whether Q = Σ n·(a, q) (n the w scaled to coprime integers) is torsion on d·y² = a3·x³ + a2·x² + a1·x + a0, written Y² = X³ + d·a2·X² + d²·a1·a3·X + d³·a0·a3² (X = d·a3·x, Y = d²·a3·y). That is an elliptic curve over Q and Q is rational, so by Mazur a torsion Q has order ≤ 12; k·Q ≠ ∞ for k = 1 .. 12 (exact chord-and-tangent arithmetic, n·P by doubling) proves the integral non-elementary (`MAZUR_PROOF`). A quartic with a rational root r becomes the cubic V(t) = t⁴·U(r + 1/t) with b·sqrt(U) dx = −b(r + 1/t)/t⁴·sqrt(V) dt (`quartic_as_cubic`), which also puts the places at ∞ at t = 0 for the rest test. A test runs `torsion_refutes` on elementary integrands ((2, 3) of order 6 on y² = x³ + 1, (0, 1) of order 3, a quartic) and requires "torsion".

**Not here.** Residues at infinity together with finite poles or with a non-square lc(U), residues of degree above 2 (Q(2^(1/3), sqrt(−3))) (`x/((4-x^3)*sqrt(1-x^3))`), and divisors that are not torsion of order ≤ 12; each refusal keeps the old reason, never a proof.

**Tests.** `test_reg_integrate_trager` pins 6 answers (m = 3, atan, ln + atan, quadratic residues, Pell with m = 8), 6 proofs and 3 refusals. On the Rubi benchmark 18 more problems are solved, 2 more by Pell's equation and 3 by quadratic residues, 781 more are proved non-elementary by the rest without residues, and 80 more by Mazur's bound and the zero-residue and quartic rests, 0 wrong.

### 11.23 u = ln(a·x + b) with sin, cos and exp (`lnsubst.c`)

**When.** f has ln and sin/cos, every ln in f is ln(L) for one linear L (the first ln's argument), and sin, cos and exp see x only through ln(L). x elsewhere may appear anywhere rationally.

**Substitution.** ln(L) → u, x → X(u) = (e^u − b)/a, times dx/du = e^u/a. The exp factors of the product are merged into one (`merge_exps`): x·(1/x) gives e^u/e^u, which the integrators would otherwise see as exp with a sin/cos denominator. The integral in u goes to `integrate_exp` (Risch, exponential sums, tan(H)).

**Back.** e^(k·u) → L^k (negative k as 1/L^k; any other exp argument refuses), u → ln(L), and the answer is checked numerically where f is real (L > 0). Only answers are carried back, not proofs.

**Tests.** `test_reg_integrate_ln_trig` pins 6 answers (substitution, the derivative divides, by parts), 2 proofs and 1 refusal. On the Rubi benchmark, 34 problems are solved and 2 more proved non-elementary (`ln(sin(x))*sin(x)^2`, `ln(sin(sqrt(x)))`), 0 wrong.

### 11.24 Inverse trig and hyperbolic functions (`arcsubst.c`)

`asin`, `acos`, `atan`, `asinh`, `acosh` and `atanh` are parsed into their own node types (`atan` into `EXPR_ATAN`, which answers already used). When every one of them in the integrand is the same function of the same argument L = (α·x + β)/(γ·x + δ), the integral is taken in u, the function itself:

| function | L(u) | dL/du | sqrt(Q(L)) | back in x |
|---|---|---|---|---|
| asin | sin u | cos u | sqrt(1 − L²) = cos u | sin u = L, cos u = r |
| acos | cos u | −sin u | sqrt(1 − L²) = sin u | sin u = r, cos u = L |
| atan | tan u | 1/cos² u | sqrt(1 + L²) = 1/cos u | sin u = L/r, cos u = 1/r |
| asinh | sinh u | cosh u | sqrt(1 + L²) = cosh u | e^u = L + r |
| acosh | cosh u | sinh u | sqrt(L² − 1) = sinh u | e^u = L + r |
| atanh | tanh u | 1/cosh² u | sqrt(1 − L²) = 1/cosh u | e^u = (1 + L)/r |

Here r = sqrt(Q(L)), and the root identities hold on the principal branches (u ∈ [−π/2, π/2] for asin, [0, π] for acos, u ≥ 0 for acosh). x = (δ·L(u) − β)/(α − γ·L(u)) and dx = (αδ − βγ)·L'(u)/(α − γ·L(u))² du. A root sqrt(κ·Q) or (κ·Q)^(p/2) in the integrand, κ > 0 constant, becomes κ^(p/2) times a power of the root in u. When sqrt(κ) is irrational and the root is a factor of the top-level product, it is taken out of the integral and multiplies the answer, so the integral in u has no constant root for the square-root path to stumble on.

The integral in u is a sin/cos or exp integral, done by the Risch integrators of §11.6–11.8 (or `integrate_sqrt` when another root is left). Its answer comes back term by term. u is recognised by its argument as well as its type: an answer for atan(5x) can contain another arctangent, atan(sqrt(77)·x/7), which is not u. sin(k·u) and cos(k·u) are expanded by de Moivre in sin u and cos u, e^(k·u) is (e^u)^k, tan(u/2) is sin u/(1 + cos u), and every polynomial in u becomes one in the inverse function. The result is expanded into Σ A_k·u^k, each algebraic A_k is simplified to a + b·r by `simplify_sqrt`, and a top-level log c·ln|R| or c·ln|B·r| is split over the irreducible factors of R or of B²·Q (constants dropped). `∫ atan(x)` comes back as `x * atan(x) - 1/2 * ln(abs(x^2 + 1))` rather than in ln|cos u|.

Two linear roots whose product is κ·Q, such as (7 + 35x)^(5/2)·(13 − 65x)^(1/2) with asin(5x), are first joined: R₁^(a/2)·R₂^(b/2) = R₁^((a−b)/2)·(R₁R₂)^(b/2) for a, b odd, exact where both radicands are positive (checked at L = 0, the middle of the domain).

**Checks.** The answer is compared with the integrand at 7 to 11 points spread over the function's real domain (for atan and asinh, whose domain is every x, at moderate fixed x: spreading over L would put points next to the pole of a Möbius L), at least two agreeing and none disagreeing, to a relative 1e-4 of the integrand's own size (1e-3 of its largest value at the points sets the floor, so a tiny integrand is not checked absolutely), with values up to 1e15. That tolerance catches what can go wrong in putting u back, a wrong branch or sign, which is off by O(1). A finer one trips on rounding: near a pole, an expanded (x + 5/7)⁴ cancels to 1e-7 in doubles, and far out a log of A + B·r can cancel to noise while the answer is right. Some integrands are also real outside that domain through the branch cuts: x·acosh(x)² for |x| < 1, where acosh is imaginary, or exp(3·atanh(L))·sqrt(5 − 5/(2x)) for |L| > 1. A real argument on a cut takes a side by convention. The standard one (Mathematica, SymPy, mpmath: counter-clockwise continuity) takes asin, acos and atanh of t > 1 from below and of t < −1 from above, roots and acosh from above: `atanh(2)` is −iπ/2. C's signed zero takes t > 1 from above too (`catanh(2 + 0i)` is +iπ/2), which mixes sides: in x⁴·acos(2x)², C's acos(2) flips sign while sqrt(1 − 4x²) does not, and a right answer fails. At such points the answer must agree under the standard convention (`sqrt_agree_only` with `below`), with the printed formula read over C as written (ln|z| the log of the modulus, atan(z) principal), or no answer is claimed. This is strict: an answer whose derivative has the right real part but a nonzero imaginary part there (`acosh(2x)^2/x^3` for |x| < 1/2) is refused, as is one that is another real function there (`x*exp(acosh(3x + 2))` for x < −1, where F' ≠ f). A proof in u proves the integral in x: Q(x, r, u) and Q(u, sin u, cos u) (or Q(u, e^u)) correspond, and each is elementary over the other. A proof's part is reported as p(u)·du/dx in x.

**By parts for other arguments.** When the argument is not Möbius (`x*atan(x^2)`, `asin(sqrt(x))`), or the substitution refuses, `integrate_arc_parts` takes the integrand through §11.20's machinery with arc(g) in place of ln(H): f = A + Σ B_i·arc(g_i)^k_i, A, B_i and g_i free of ln and inverse functions. The derivative arc(g)' = g'·φ(g) with φ = 1/(1 + g²) (atan), 1/(1 − g²) (atanh), ±1/sqrt(1 − g²) (asin, acos), 1/sqrt(1 + g²) (asinh) or 1/sqrt(g² − 1) (acosh, which is the principal 1/(sqrt(g − 1)·sqrt(g + 1)) on its real domain g > 1), with 1 ± g² tidied so that sqrt(x)² is x and no root of a root appears. Then the derivative divides (c·arc(g)^(k+1)/(k+1)) or G·arc(g) − ∫ G·arc(g)' with G = ∫ B free of logs. The rest is algebraic. A proof for it is one for f, since G·arc(g) is elementary: `x*asinh(1/(5*x^3))` leaves |x|/sqrt(25x⁶ + 1), Chebyshev's non-elementary binomial. The answer is checked at 25 points dense near 0 (asin(5x²) is real only for |x| < 0.45), three agreeing under the standard convention on the cuts, to the same relative 1e-4.

## 12. CLI Pipeline

The `cli/main.c` entry point ties everything together:

```
./polysolver <action> "<expression>"
```

The pipeline for every action:

```
1. parse_and_simplify(input)        (trees with a square root go to algsqrt.c, with exp/ln/sin/cos to risch.c)
   │
   ├─ parse_expression(&input)   ← shunting-yard → Expr* tree
   │
   ├─ simplify(tree)             ← canonicalize → EXPR_POLY or EXPR_RATIONAL_FN
   │
   └─ free_expr(tree)            ← free the intermediate parse tree
   │
   Returns: canonical Expr*

2. Dispatch on action:

   "simplify"      → expr_to_string(expr) → print
   "factor"        → factorize(expr->poly) → factorization_to_string → print
   "differentiate" → differentiate(expr) → expr_to_string → print
   "integrate"     → integrate(expr) → expr_to_string → print
   "solve"         → solve_polynomial(expr->poly) → solutions_to_string → print

3. free_expr(expr) → clean up
```

**Full trace for** `./polysolver factor "x^2 - 5x + 6"`:

```
1. Lexer produces: x, ^, 2, -, 5, x, +, 6
2. Shunting-yard builds: SUB(POW(x, 2), ADD(MUL(5, x), NEG(6)))
   ... actually: SUB(ADD(POW(x,2), MUL(-5, x)), CONST(6))
   ... let's trace it properly via the implicit mul rules:
   
   Actually the canonicalization handles the details. The parser produces
   an Expr tree, and canonicalize() reduces it to:
   
   EXPR_POLY: [1*x^2, -5*x^1, 6*x^0]

3. factorize() is called on this polynomial:
   - Yun: f is square-free → one part, multiplicity 1
   - Berlekamp–Zassenhaus: f ≡ x(x + 1) (mod 3), two linear factors; they lift
     to (x - 3) and (x - 2) mod 3^k, and each divides f exactly over Z
   - sorted by root: {factors: [(x - 2), (x - 3)], multiplicities: [1, 1], content: 1}

4. factorization_to_string: "(x - 2)(x - 3)"

5. Output: (x - 2)(x - 3)
```
