# Roadmap

Planned work, grouped by area. Within each group, items are roughly in the order they would be
done. Sizes are relative scope, not calendar time: **S** is a contained change, **M** is a new
component with its own tests, **L** spans several components or needs a new algorithmic layer.
When an item ships, it moves to [CHANGELOG.md](CHANGELOG.md).

Counts in brackets are from the Rubi benchmark ([bench/RUBI.md](bench/RUBI.md)): how many of its
problems in our input language each item would unblock, out of 588 not answered today.

## First: reach and trust

These do the most for people other than us: an honest public comparison, a stable release to
depend on, the languages most users work in, and integrals they can actually state.

1. **Confirm the public names, then tag v0.1.0 (S)** to publish the first release.
2. **Python bindings (M),** a thin package on PyPI. This is where most potential users are.
3. **WebAssembly build (M):** compile the library to WASM (Emscripten) with a small JavaScript
   API and an npm package, so web pages, notebooks and calculators get exact integration on the
   client. Nothing comparable exists for JavaScript.
4. **Symbolic parameters and several variables (L).** Stages 1 and 2 are done: parameters in `simplify`,
    `differentiate` and rational integration over K = Q(a, b, ...), with answers in cases by sign, `--assume`,
    and conditions such as a ≠ 0 ([bench/RUBI-SYMBOLIC.md](bench/RUBI-SYMBOLIC.md): 33,584 of 49,287 distinct
    integrands solved with their parameters kept, 0 wrong, 33 timeouts). Roots of one linear expression (stage 4a) and one
    square root of a quadratic (stage 4b: Euler's substitutions after a reduction to simple poles) are done. Left
    from 4b: 33 timeouts, mostly sparse gcds of high degree in 6 or more letters that Brown's dense modular gcd
    (`mpolymod.c`) declines (Zippel's sparse interpolation, M); 9,178 have functions with the square root of a quadratic; several square roots that normalize to one squarefree
    radicand of degree <= 2 are done (`paramsqfree.c`); left: genuine cubics and quartics (elliptic, Chebyshev's
    binomials with parameters), several radicands whose product is cubic or more, and quadratics beside other
    quadratic divisors (Euler's quartic: factoring over K); one inverse function is done by parts (`paraminv.c`) and, for asin, acos, asinh and acosh of a linear L to any power, by u = F(L) (`paraminvsub.c`), with proportional cofactors merged (`paramratio.c`); exp(k·atanh L) and exp(k·asinh L) are algebraic; left: exp(acosh L) (sqrt(L − 1)·sqrt(L + 1), two radicands), inverse functions of non-linear arguments (`asin(1/(c*x))`), with a rational cofactor in a denominator (sin u in u's denominator: the tan(u/2) substitution with u elsewhere), powers of atan and atanh (mostly polylogs), and trig functions under roots: tan/sec roots that t = tan(H) makes linear or even-quadratic are done; half-angle squares (`sqrt(a+a*cos(x))`) are done by the locally constant sqrt(B)/w (about 860 of 1,494; the rest carry other roots such as `cos(x)^(-11/2)`, mostly elliptic); left are roots of a + b·tan with parameters (they need sqrt(a ± i·b)), roots of rational functions of u after u = cos or sin (`sin(x)^5/(a+b*sec(x)^2)^(5/2)`: sqrt(a·u² + b)/|u|), and about 4,500 elliptic ones; 4,254 have
    exp/sin/cos in a denominator that the substitution does not take (arguments that are not multiples of one linear
    H, or a quartic in t); 1,390 have x outside a function in a denominator (Hermite reduction and the residue test
    over K[θ], as `kpoly.c` does over Q(x)); 1,597 have a denominator factor of degree ≥ 3 with parameters that the
    input does not split (factoring over K, or Lazard–Rioboo–Trager with RootSums over K). Special values solvable for one letter (`a = 0`, `a = b`), factored denominators and the
    C API (`ps_integrate_cases`) are done. Stage 3 is done: exp, sin and cos of polynomials (complex exponentials and
    the Risch differential equation over K(i)(x)), and ln of one rational function (Liouville's levels). Left from it:
    exp, sin or cos in a denominator (Hermite reduction and residues over K[θ]), several different logarithms, exp of
    a rational function, and proofs of non-elementarity with conditions. Also left: special values of other conditions (`4*a*c - b^2 = 0`),
    numerators printed factored (`(a*g - b*f)^2`), and definite integrals. For users, this is
    the largest single gap: 63,851 of Rubi's 72,678 problems have parameters (and some more are
    outside our language for other reasons: floats, I, special functions). `tools/bench_rubi.py --params` runs them with one integer specialization
    each ([bench/RUBI-PARAMS.md](bench/RUBI-PARAMS.md)): 56,594 distinct integrands, 40,902 solved, 9,192
    proved, 0 wrong. Of its 6,491 misses, 2,133 are inverse trig and hyperbolic functions (item 21a); of the rest, 632 are a square root with exp, ln, sin or cos that no map
    takes (item 7), 3,050 fractional powers, nested roots or elliptic radicands (items 10, 11), 159
    non-polynomial arguments (item 18), 199 powers of numbers with exp, sin or cos, other bases or in a
    denominator (item 18), and about 300 other mixes of functions (ln with sin/cos, independent exponentials, 12 timeouts).

## Measurement

5. **Polynomial benchmark against FLINT (S).** Multiplication, gcd, factoring (including
   Swinnerton-Dyer and other hard recombination cases) and real-root isolation, at degrees
   10–1000 and coefficient sizes up to thousands of bits, to know the real gap at each size.
6. **Track both benchmarks per release (S):** Rubi's runs in about a minute, as numbers to compare, not pass/fail (run locally while CI
   minutes are scarce).
6a. **Answer size (M):** answers are rewritten shorter by default (`answersimp.c`), measured by SymPy's leaf count
   beside Rubi's: within twice Rubi's size for 89% of the symbolic answers (median 1.09; 3,792 larger), 98% specialized
   (696 larger) and 91% without parameters (659 larger). Most of what is left is trig, with roots of a + b·tan(H)
   first: two such roots take Rubi's t = sqrt(B)/sqrt(A) and the even quartic's real ln and atan, still about twice
   Rubi's complex atanh pair (4.3.2.1: 81 rows). Left: quarter-angle log terms as one atanh, (d²)^(1/4) against
   (d²)^(3/4), root signs read from a `fraction_form` context (acos rows), cot where SymPy counts it apart; nested
   roots: an even quartic with complex roots whose q is not a square in the parameters still writes sqrt(2·sqrt(q) ± 2a)
   where Rubi has sqrt(a ± i·b) (complex values, 22a; atanh and one atan for a positive variable are done), and two
   atans for a variable that crosses 0, and the 11 inverse-hyperbolic rows (arcsech, arccsch) still over twice
   specialized, all under 120 leaves. Not worth it: letters' squares in E2's root of γ (asin needs it positive; taking
   every x-free letter square out would bring 14 rows within twice at most), and the even quartic's sqrt(b²·c) for q < 0
   (b's sign decides which root takes the ln; its 58 rows' largest lines are other cases, none would shorten).

## Square roots

7. **Square roots with exp, ln, sin or cos beyond the substitutions (L)** [46: 9 with ln, such as
   `ln(1+x)/(x*sqrt(1+x^2))` (a cofactor whose antiderivative has logs: by parts is not enough), 37 with exp, sin or cos, such as `x/sech(x)^(3/2)`]: the Risch algorithm over
   an algebraic extension.
8. **Definite integrals with square roots at multiples of π, or with several square roots (S).**
9. **Poles whose residues generate only part of the roots' field (M),** such as
   `1/((x^4+1)*sqrt(3-x^2))`.
10. **General algebraic functions (L):** Trager–Bronstein integration of any radical or
    algebraic function, the step that would match FriCAS's breadth. One root that a substitution
    makes rational is done (`fracpow.c`). What is left: integrands with one root that no substitution
    or pullback makes rational [62: 11 elementary in Rubi, such as `1/((x+1)*(x^3+2)^(1/3))` and
    shifted cubics (Trager's log part for cube roots, not done; `trager.c` covers square roots only), and 51 with special-function answers that need a
    proof; the cube roots of even quadratics have closed forms], roots of roots whose inner radicand
    is cubic or quartic, such as `sqrt(sqrt(x^4+1)+x^2)/sqrt(x^4+1)` [12], two bases that do not combine such as `x^(1/3)*sqrt(x+1)` [12],
    and the elliptic cases of degree 3 or more that are not binomials xᵐ·(a + b·xⁿ)ᵖ [111, 37 elementary in Rubi: 23 of them are Rubi rows whose answer is 0, the other 14 need residues of degree above 2 (Q(2^(1/3), sqrt(-3)) for `x/((4-x^3)*sqrt(1-x^3))`: number-field arithmetic of degree 6) or sqrt(3) in the integrand. Most of the other 74 are even quartics with poles at irrational points, such as `1/((7+5*x^2)*sqrt(2+3*x^2+x^4))`: Mazur's bound would need a Weierstrass model from ∞± (no rational root) and the sum of conjugate points over Q(sqrt(-7/5)), or the bound for quadratic fields (order ≤ 18). Purely algebraic answers, Trager's log part for ±sqrt(s) residues, residues at infinity, proofs when the logs leave a differential without residues, and Mazur's bound for rational poles on cubics and on quartics with a rational root are done].
11. **Fractional powers beyond indefinite integrals (M):** `simplify`, `differentiate` and definite
    integrals of `x^(1/3)` and the like, and fractional powers with exp, ln, sin or cos [50] or of
    constants such as `2^(1/3)` [19].

## RootSums and exact constants

12. **Exact definite values for any RootSum antiderivative (M),** beyond the closed and even-quartic forms.
13. **Nested 0/0 atan arguments at a rational point (S),** e.g. `1/((x^2+2)*sqrt(4-3x^2))` on
    [0, 1/2], which is number-only today.
14. **Merging constants that need two radicals or higher roots (M),** such as `cos(pi/12)` and
    `2^(1/4)`.

## Exp, ln, sin and cos (Risch)

15. **Residues of degree 7 or more (M)** [16], such as `exp(x)/(exp(7x)+2)` and `1/(sin(x)^7+2)`.
16. **exp or ln together with a sin/cos denominator (M)** [16, and 15 for ln with sin/cos], such as `exp(x)/(1+cos(x))`; also ln
    with sin or cos beyond u = ln(a·x + b) and parts, such as `sin(x*ln(x))` (mostly special functions in Rubi).
17. **Independent exponentials in a denominator (L),** such as `exp(x)/(exp(x)+exp(x^2))`.
18. **Non-polynomial arguments (L)** [64], such as `exp(x + 1/x)`, `exp(exp(x))` and `exp(2 + 3·ln(x))`; also
    constants like `exp(3)` and `cos(1)`. Arguments that are polynomials in one 1/(x − c) are done, and
    powers of numbers b^v over Q(ln β)(x); still open: b^v with exp, sin or cos (`7^x*sin(x)`), independent
    bases (`2^x*3^x`), b^v in a denominator (`2^x/(2+3*4^x)`), and e^c factors (`exp(2 + 3*ln(5x^3))`). Most of
    the problems SymPy solves and we do not are substitutions where the derivative divides (`exp(x)*sin(exp(x))`,
    `cos(x)*cos(sin(x))`, `exp(atan(x))/(1+x^2)^(3/2)`, `2^ln(x)/x`): a general u = g(x) step would take them.
19. **An outer ln that lies in the inner tower (M),** such as `ln(2x)·ln(x)` and
    `exp(x)·ln(exp(x))`.
20. **Three or more tower levels (L),** and degree above 6 in the outer ln.
21. **`simplify` of sin/cos sums in a denominator (M),** such as `tan(x)`, and readable
    derivatives of the `tan(x/2)` cases, such as `1/(1+cos(x))`.

21a. **More inverse trig and hyperbolic integrands (M)** [2,137 with parameters]: 809 with a root that is not
    sqrt(k·(1 − L²)) (or 1 + L², L² − 1), mostly another quadratic (`asin(5x)·sqrt(7 + 11x^2)`, elliptic in u);
    715 with a nonlinear argument whose parts leave a log in G = ∫ B (`asin(5x^2)/x`: u = x^2 first would make it
    `asin(5u)/(2u)`, a proof) or two different functions; 126 answers that
    hold on the real domain but not through the branch cuts, where the integrand is real too, even under the standard
    convention (`x*exp(acosh(3x + 2))` for x < -1, where the answer is another real function, and `acosh(2x)^2/x^3`
    for |x| < 1/2, where only its real part is right): a piecewise answer or Re F; and definite integrals with these
    functions.

## Expressiveness

22. **Special functions in answers (L):** erf, Ei, the logarithmic integral, polylogarithms, and
    elliptic integrals. Where the library now proves "non-elementary", it would also give the
    answer in these, with their derivatives, numeric evaluation and definite-integral values.
22a. **Complex values (L):** `i` as the imaginary unit in the input (reserved and refused today), about
    2,940 of Rubi's integrands write `I`. Parsing it is S; integrating needs exact coefficients in Q(i) through
    the rational, Risch and parameter integrators (`cfield.c` already does Q(i)(x) arithmetic for exp/sin/cos,
    the polynomial core and factoring over Q(i) are the new work); answers to complex integrands state their
    branches (ln and roots of complex arguments, as Mathematica does). Real integrands keep real answers.

## Definite integrals

23. **Definite integrals with ln (M).**
24. **Integrands that stay finite where a coefficient's denominator vanishes (M),** such as
    `sin(x)/x` on [0, 1] and `x/sin(x)` on [−1, 1].
25. **Slowly converging infinite ranges (M),** such as `cos(x)/x` on [1, ∞), refused today.
26. **More exp and sin/cos denominators (M):** over infinite ranges, with x-dependent
    coefficients (`1/(x+exp(x))`), or with nonlinear arguments (`1/(2+cos(x^2))`).
27. **Quadrature checks for values beyond about 1e308 (S),** by scaling or extended
    precision, instead of a note.

## Polynomial core speed

Each of these is a known algorithm of bounded size; together they close most of the gap to
FLINT and PARI at large sizes. Integration inputs are small, so these matter mainly for use as a
polynomial library.

28. **Integer coefficients with one common denominator (M).** Store a polynomial in Q[x] as a
    dense array of integers with one shared denominator, instead of a linked list of rationals.
    That removes an allocation and a fraction reduction from every coefficient operation. This is
    a large constant factor everywhere, but it touches the core.
29. **Fast multiplication (M):** Karatsuba, then Kronecker substitution (pack the polynomial into
    one big integer and use GMP's FFT multiplication) for large sizes, with measured crossovers.
30. **Heuristic gcd and half-gcd (M):** evaluate at a large integer and take one integer gcd
    (most inputs finish there), with half-gcd for large degrees and 64-bit primes in the modular
    gcd.
31. **Quadratic multifactor Hensel lifting (M):** doubling the precision each step, all factors
    at once through a factor tree, instead of one power of p at a time.
32. **Van Hoeij recombination (L):** lattice reduction (LLL) instead of subset search, which
    removes the exponential worst case (polynomials irreducible over Q with many modular
    factors). It needs a solid LLL implementation.
33. **Faster real-root isolation (M–L):** asymptotically fast Taylor shifts, then a method that
    works mostly in interval arithmetic and raises the precision only where needed (ANewDsc
    style), keeping the exact certificate at the end.
34. **Locating complex roots (M)** of irreducible factors of degree 3 or more (`x^3+x+1`, the
    factors `x^4 ± 2x^2 + 2` of `x^8+4`), with certified complex isolating boxes.
35. **Fraction-free and multimodular linear algebra (M):** Bareiss elimination, determinants by
    CRT, and Dixon's p-adic lifting for linear systems.
36. **Optional FLINT backend (M).** When FLINT is installed, hand large factoring, gcd and root
    isolation to it. FLINT is LGPL, which is compatible with this MIT library when FLINT is
    linked dynamically.

## Packaging and reach

37. **The first CI run (S),** which is also the first Linux build, when there are Actions minutes
    for it. The golden decimals may need a tolerance for Linux's libm.
38. **Homebrew tap (S)** for `brew install polysolver`.
39. **Debian/Ubuntu package (S–M).**
40. **API reference (S):** generated from the header's comments.

## Code health

41. **Delete the unused `src/token_list.c` and `src/token_stack.c` (S).**
42. **Share the atan-jump helpers (S)** between `definite.c` and `sqrtdef.c`.
43. **Bring the seven older functions with more than three parameters into line (S).**
44. **Keep the verification loop fast (ongoing).** Suite CPU is 2.18 s at -O2; profile before
    features, prefer algorithmic speedups, and keep `make check` to seconds.
