# polysolver

A fast C library and CLI for exact symbolic algebra: simplification, factoring, equation solving, differentiation, indefinite and definite integration (rational functions, square roots and other fractional powers, and exp, ln, sin and cos through the Risch algorithm), and linear algebra. Every number is an arbitrary-precision GMP rational, so nothing is ever rounded. When an integral has no elementary antiderivative, you get a proof of that, not a failure, and the antiderivative in special functions (erf, erfi, Ei, Si, Ci, Fresnel, Legendre's elliptic F and E) when one of them fits.

```console
$ ./polysolver factor "x^4 + 4"
(x^2 - 2x + 2)(x^2 + 2x + 2)

$ ./polysolver integrate "x^2*exp(3x)"
(1/3x^2 - 2/9x + 2/27) * exp(3x)

$ ./polysolver integrate "exp(x^2)"
1/2 * sqrt(pi) * erfi(x)
note: no elementary antiderivative: the part exp(x^2) (Risch: y' + k·v'·y = a has no rational solution)
```

## Contents

- [Features](#features)
- [Build](#build)
- [Command-line cookbook](#command-line-cookbook)
- [Using the C library](#using-the-c-library)
- [Expression syntax](#expression-syntax)
- [Limits](#limits) (and the [roadmap](ROADMAP.md))
- [Tests](#tests)
- [Architecture](#architecture)

## Features

- **Exact arithmetic of any size** (GMP). Literals are parsed exactly (`0.1` is `1/10`, `2.5e30` keeps every digit), and coefficients, roots, determinants and integrals never overflow or round.
- **Simplification** to a canonical polynomial or reduced rational function, and a canonical form for exp, sin and cos (`sin(x)^2 + cos(x)^2` is `1`).
- **Complete factoring over Q**: Yun square-free decomposition, then Berlekamp–Zassenhaus (Cantor–Zassenhaus mod p, Hensel lifting, recombination).
- **Equation solving**: exact rational roots and radicals for quadratics, including complex roots. Binomial and cyclotomic-type factors (`x^6 + 2`, `x^5 - 1`) get every root exactly. Other factors get certified real-root intervals (Descartes/VCA) and a count of their non-real roots.
- **Rational integration**: Hermite reduction plus Lazard–Rioboo–Trager. The logs and arctangents come out real. Radicals are used when the roots are known, and an exact `RootSum` otherwise.
- **Risch integration** with exp, ln, sin, cos and tan. It covers one exponential or logarithmic tower, sums of exponentials, sin/cos in a denominator (through `tan(x)` or `tan(x/2)`), and ln over an exp or ln tower. Every answer is checked exactly, and "no elementary antiderivative" is always a proof.
- **Square roots**: expressions with square roots `sqrt(U)` of polynomials (or half-integer powers, up to four different U) simplify and differentiate for any U, and integrate when deg U <= 2 (with several roots: when each product of them that occurs has degree <= 2).
  - The conic y² = U is parametrized rationally (Euler's substitutions, or a line through a rational point), the integral is done exactly as a rational one, and the substitution is undone.
  - A conic without a rational point (`3 - x^2`) uses the classical reduction to `∫ 1/sqrt(U)`.
  - That is how `sqrt(x^2+1)`, `1/sqrt(1-x^2)`, `x/sqrt(x+1)` and `1/sqrt(3-x^2)` come out in closed form.
  - Definite integrals over finite ranges are exact: `∫₀¹ sqrt(1-x^2)` gives `1/4 * pi`.
- **Inverse trig and hyperbolic functions**: `asin`, `acos`, `atan`, `asinh`, `acosh` and `atanh` of one argument (a·x + b)/(c·x + d) integrate through u = asin(L), ... and the trig or exp integrators: `x*asin(x)`, `atan(x)`, `acosh(5x)^2` and `atanh(1/(2x))` come out in closed form, and `asin(x)/x` is proved non-elementary.
- **Fractional powers** such as `x^(1/3)`, `(x+1)^(2/3)` and `(1-x^3)^(1/3)` integrate when one root makes the integrand rational: `x^(1/3)/(1+x)`, `x^8/((1-x^3)^(2/3)*(1+x^3))` and `(1+x)^(1/4)/(1-x)^(1/4)` come out in closed form, and `(1+x^3)^(1/3)` is proved non-elementary (Chebyshev).
- **Definite integrals**:
  - exact values with constants folded (`ln(4/3)`, `1/9 * sqrt(3) * pi`);
  - infinite bounds and bounds at rational multiples of π;
  - divergence detected exactly, and jumps of arctangents corrected;
  - every exact value compared with numeric quadrature at run time.
- **Parameters**: letters other than `x` are parameters. Rational functions in `x` and the parameters simplify (reduced by a multivariate gcd), differentiate and integrate exactly: `(x^2-a^2)/(x-a)` is `x + a`, and `1/(x^2+a)` integrates to atan for `a > 0` and a log ratio for `a < 0`. Integration also takes exp, ln, sin and cos with parameters (`x^2*exp(a*x)`, `x*ln(a*x+b)`, `exp(a*x)*sin(b*x)`), roots of a linear expression or a quadratic (`x*sqrt(a+b*x)`, `1/sqrt(a+b*x^2)`, `1/((d+f*x^2)*sqrt(a+c*x^2))`) and of tan, sec and exp expressions that become one (`1/sqrt(a+b*tan(x)^2)`, `sqrt(a+b*exp(x))`), and one inverse function (`x*atan(a*x)`, `x^2*asin(c*x)`, `asin(c*x)^2`).
- **Linear algebra over Q**: solve `Ax = b` (unique, none or infinitely many solutions), determinant, inverse, rank and RREF.
- **Limits and series**: `limit "(sin(x)-x)/x^3" 0` gives `-1/6`, `limit "(1+1/x)^x" inf` gives `exp(1)`, and `series "sin(x)" 0 8` gives the Taylor series with its O-term. Series are Taylor, Laurent and Puiseux, at a number, a multiple of π or ±∞, with exact coefficients such as `exp(1)`, `ln(2)` or `pi`. Limits come from the leading term on each side, so different sides prove there is no limit. Limits the series cannot reach (`exp(x)/x^5` at inf, `x^x` at 0, nested exponentials) go through Gruntz's algorithm. Against SymPy's own asserted limits that are in our language, 197 of 259 are right and none wrong (`bench/LIMITS.md`).
- **Polynomial systems** with finitely many solutions, solved exactly over C: `solve "x^2 + y^2 - 1, x - y"`. Rational points and points in Q(√m) are printed exactly; others as `y = h(x), where q(x) = 0` with certified decimals. Every component is checked exactly against the equations, and the counts match Katsura-n's 2^n, Cyclic-5's 70 and Bézout's bound for dense systems (`bench/POLYSYS.md`; Katsura-6's 64 solutions in 16 s, where SymPy runs past 60 s from Katsura-5 on).
- **Gröbner bases** over Q of polynomial systems in up to 24 variables, in lex, grlex or grevlex order: Buchberger's algorithm with Gebauer–Möller's criteria, exact, and checked against SymPy on Katsura-n, Cyclic-n and random systems (`bench/GROEBNER.md`: the same reduced bases, Katsura-6 in 0.2 s against SymPy's 11 s).

## Build

You need a C compiler, `make` and [GMP](https://gmplib.org/): `brew install gmp` on macOS, or `apt install libgmp-dev` on Debian/Ubuntu. GMP is found through `pkg-config` (or Homebrew's prefix). `CFLAGS` defaults to `-Wall -Wextra -g -O2`; `make CFLAGS=...` replaces just that.

```bash
make cli          # the command-line tool (./polysolver)
make lib          # build/libpolysolver.a and the shared library (.so or .dylib)
make check        # the suite, the golden CLI corpus and the symbol checks (a few seconds)
make examples     # build and run the C examples in examples/ against the library
sudo make install # header, libraries, CLI and polysolver.pc under /usr/local (PREFIX=..., DESTDIR=...)
make uninstall
make clean
```

CMake works too, and installs a package for `find_package`:

```bash
cmake -S . -B build-cmake -DCMAKE_BUILD_TYPE=Release   # -DBUILD_SHARED_LIBS=OFF for a static library
cmake --build build-cmake
ctest --test-dir build-cmake
cmake --install build-cmake                             # --prefix ... for elsewhere
```

The sources are in `src/` (the library), `include/polysolver.h` (the public API), `cli/`, `tests/`, `examples/` and `tools/` (the golden corpus and the SymPy cross-check).

## Command-line cookbook

```bash
./polysolver <action> "<expression>"
./polysolver integrate "<expression>" <a> <b>        # definite: bounds are rationals, q·pi, inf or -inf
./polysolver integrate "<expression>" --assume "a > 0, b < 0"   # with parameters: the signs that pick the case
./polysolver integrate "<expression>" --simplify               # with parameters: answers rewritten shorter (Rubi's forms)
./polysolver solve_system "<matrix>" "<vector>"      # also det, inverse, rank, rref "<matrix>"
./polysolver groebner "<f1>, <f2>, ..." --order grevlex  # reduced Groebner basis (lex by default; grlex too)
./polysolver solve "<f1>, <f2>, ..."                 # a polynomial system: its solutions over C
./polysolver limit "<expression>" <point> [left|right]   # the point a number, q*pi, inf or -inf (series, then Gruntz)
./polysolver series "<expression>" [<point> [<order>]]   # the expansion, to O(x^order) (0 and 6 by default)
```

Every output below was produced by the current build. A trailing `~ 1.234` is a decimal beside an exact value. Answers write `ln(abs(u))`, which is valid on both sides of a sign change of `u`.

### Simplify

Like terms combine, rational functions are reduced by their gcd, decimals become exact fractions, and exponentials and sin/cos reach a canonical form.

```console
$ ./polysolver simplify "5x^3 + 3x^3 - 2x + 4"
8x^3 - 2x + 4

$ ./polysolver simplify "(x+1)^3 - (x-1)^3"
6x^2 + 2

$ ./polysolver simplify "(x^2-1)/(x^2+2x+1)"
(x - 1) / (x + 1)

$ ./polysolver simplify "0.25x + 1/3x"
7/12x

$ ./polysolver simplify "(exp(2x) - 1)/(exp(x) - 1)"
1 + exp(x)

$ ./polysolver simplify "sin(x)^2 + cos(x)^2"
1

$ ./polysolver simplify "(x^2-a^2)/(x-a)"
x + a

$ ./polysolver simplify "x/(b-a*x) + 1/a"
-b / (a^2*x - a*b)
```

### Factor

The factorization is complete over Q. The content stays in front, and factors are primitive integer polynomials sorted deterministically.

```console
$ ./polysolver factor "x^2 - 5x + 6"
(x - 2)(x - 3)

$ ./polysolver factor "6x^4 + 5x^3 - 38x^2 + 5x + 6"
(x + 3)(3x + 1)(2x - 1)(x - 2)

$ ./polysolver factor "x^4 + 4"
(x^2 - 2x + 2)(x^2 + 2x + 2)

$ ./polysolver factor "x^6 - 1"
(x + 1)(x - 1)(x^2 - x + 1)(x^2 + x + 1)

$ ./polysolver factor "x^8 + 4"
(x^4 - 2x^2 + 2)(x^4 + 2x^2 + 2)

$ ./polysolver factor "2x^6 - 2x^4 + 8x^2 - 8"
2(x + 1)(x - 1)(x^2 - 2x + 2)(x^2 + 2x + 2)

$ ./polysolver factor "(x^2+1)^20*(x-3)^7"
(x - 3)^7(x^2 + 1)^20
```

### Solve

The equation is `p(x) = 0`. Rational roots are exact. Quadratic factors give radicals, real or complex. Binomials and cyclotomic-type factors give every root exactly, with `cos(kπ/N)` where no square root form exists. Other factors give certified decimals (each interval is proved to hold exactly one root) and a count of their non-real roots.

```console
$ ./polysolver solve "x^3 - 6x^2 + 11x - 6"
x = 1, x = 2, x = 3

$ ./polysolver solve "x^2 - x - 1"
x = 1/2 - 1/2*sqrt(5) ~ -0.6180339887, x = 1/2 + 1/2*sqrt(5) ~ 1.6180339887

$ ./polysolver solve "x^2 - 2x + 5"
x = 1 +/- 2*i

$ ./polysolver solve "x^3 - 2"
x = 2^(1/3) ~ 1.2599210498, x = -1/2 * 2^(1/3) +/- 1/2 * 2^(1/3) * sqrt(3) * i ~ (-0.6299605249 +/- 1.0911236360i)

$ ./polysolver solve "x^5 - 1"
x = 1, x = cos(2*pi/5) +/- sin(2*pi/5) * i ~ (0.3090169944 +/- 0.9510565163i), x = -cos(pi/5) +/- sin(pi/5) * i ~ (-0.8090169944 +/- 0.5877852523i)

$ ./polysolver solve "x^6 + 2"
x = 1/2 * 2^(1/6) * sqrt(3) +/- 1/2 * 2^(1/6) * i ~ (0.9720806486 +/- 0.5612310242i), x = +/- 2^(1/6) * i ~ (0.0000000000 +/- 1.1224620483i), x = -1/2 * 2^(1/6) * sqrt(3) +/- 1/2 * 2^(1/6) * i ~ (-0.9720806486 +/- 0.5612310242i)

$ ./polysolver solve "x^4 - 10x^2 + 1"
x ~ -3.1462643699, x ~ -0.3178372451, x ~ 0.3178372451, x ~ 3.1462643699

$ ./polysolver solve "x^3 + x + 1"
x ~ -0.6823278038, 2 non-real roots of (x^3 + x + 1)
```

### Differentiate

```console
$ ./polysolver differentiate "3x^2 + 4x + 2"
6x + 4

$ ./polysolver differentiate "x^3/(x^2+1)"
(x^4 + 3x^2) / (x^4 + 2x^2 + 1)

$ ./polysolver differentiate "x^2*exp(3x)"
(3x^2 + 2x) * exp(3x)

$ ./polysolver differentiate "exp(x^2)*sin(3x)"
2x * exp(x^2) * sin(3x) + 3 * exp(x^2) * cos(3x)

$ ./polysolver differentiate "ln(x^2+1)^2"
4x * ln(abs(x^2 + 1)) / (x^2 + 1)

$ ./polysolver differentiate "tan(x)"
tan(x)^2 + 1

$ ./polysolver differentiate "(a*x+b)/(c*x+d)"
(a*d - b*c) / (c^2*x^2 + 2*c*d*x + d^2)
```

### Integrate rational functions

Every rational function integrates. The answer uses logs and arctangents with real arguments. Radicals appear when the factor's roots are known in closed form, and a `RootSum` otherwise. `RootSum(q(t), t -> t * ln(S))` is the sum of `t·ln(S)` over the roots `t` of `q`; `x^5 + x + 3` has no roots in radicals at all (its Galois group is S5).

```console
$ ./polysolver integrate "6x^2 + 4x"
2x^3 + 2x^2

$ ./polysolver integrate "(3x^2+1)/(x^3+x)"
ln(abs(x)) + ln(abs(x^2 + 1))

$ ./polysolver integrate "1/((x-1)(x^2+1))"
1/2 * ln(abs(x - 1)) - 1/4 * ln(abs(x^2 + 1)) - 1/2 * atan(x)

$ ./polysolver integrate "x/(x^4+1)"
1/2 * atan(x^2)

$ ./polysolver integrate "1/(x^2-2)"
1/4 * sqrt(2) * ln(abs((x - sqrt(2)) / (x + sqrt(2))))

$ ./polysolver integrate "1/(x^4+1)"
-1/8 * sqrt(2) * ln(abs(x^2 - sqrt(2) * x + 1)) + 1/4 * sqrt(2) * atan(sqrt(2) * x - 1) + 1/8 * sqrt(2) * ln(abs(x^2 + sqrt(2) * x + 1)) + 1/4 * sqrt(2) * atan(sqrt(2) * x + 1)

$ ./polysolver integrate "1/(x^3-2)"
1/6 * 2^(1/3) * ln(abs(x - 2^(1/3))) - 1/12 * 2^(1/3) * ln(abs(x^2 + 2^(1/3) * x + 2^(2/3))) - 1/6 * 2^(1/3) * sqrt(3) * atan(1/3 * 2^(2/3) * sqrt(3) * x + 1/3 * sqrt(3))

$ ./polysolver integrate "1/(x^5+x+3)"
RootSum(253381t^5 - 160t^3 - 80t^2 - 15t - 1, t -> t * ln(x + (-16216384/16875t^4 + 4054096/16875t^3 - 111476/1875t^2 + 255941/16875t + 256/16875)))
```

### Integrate with parameters

Rational functions in `x` and parameters integrate over Q(a, b, ...). When the answer depends on a sign, such as atan for `a > 0` and a log ratio for `a < 0`, each case is printed on its own `if` line. The `provided` line lists the conditions those cases need, such as `a != 0`. A condition that can be solved for one letter (`a != 0`, `a - b != 0`) is then integrated there too, and the result is given on its own `if a = 0 ...` line, with its own conditions. Denominators are printed factored. `--assume` gives the signs of single letters, which picks the case and drops the conditions it settles. Factors the input writes, such as `(x+a)*(x+b)`, are kept. A factor of degree 3 or more with parameters in it that the input does not split is refused, since factoring over the parameters is not supported yet.

```console
$ ./polysolver integrate "1/(a*x+b)"
ln(abs(a*x + b)) / a
provided a != 0
if a = 0 and b != 0: x / b

$ ./polysolver integrate "1/(x^2+a)"
if a > 0: atan(x / sqrt(a)) / sqrt(a)
if a < 0: ln(abs((x - sqrt(-a)) / (x + sqrt(-a)))) / (2 * sqrt(-a))
provided a != 0
if a = 0: -1 / x

$ ./polysolver integrate "(c+d*x)/(a+b*x^2)" --assume "a > 0, b > 0"
d * ln(abs(b*x^2 + a)) / (2*b) + c * atan(b*x / sqrt(a*b)) / sqrt(a*b)

$ ./polysolver integrate "1/((x+a)*(x+b))"
-ln(abs(x + a)) / (a - b) + ln(abs(x + b)) / (a - b)
provided a - b != 0
if a = b: -1 / (x + b)

$ ./polysolver integrate "1/(a+b*x)^3"
-1 / (2*b * (b*x + a)^2)
provided b != 0
if b = 0 and a != 0: x / a^3
```

`--simplify` rewrites the answers shorter, in the forms Rubi uses: products folded into roots, polynomials in powers of a linear factor of the integrand, tan(x/2) written back in sin and cos, coefficients factored. Each rewrite is an exact identity, and each is also checked numerically before it is kept. It costs some time, so it is off by default:

```console
$ ./polysolver integrate "(a+b*x^2)^(9/2)/x^12"
(-b^5*x^10 - 5*a*b^4*x^8 - 10*a^2*b^3*x^6 - 10*a^3*b^2*x^4 - 5*a^4*b*x^2 - a^5) / (11*a*x^11) * sqrt(b*x^2 + a)
provided a*b != 0

$ ./polysolver integrate "(a+b*x^2)^(9/2)/x^12" --simplify
-1/11 / (a*x^11) * (b*x^2 + a)^(11/2)
provided a*b != 0

$ ./polysolver integrate "1/cos(f*x)*(1-2/cos(f*x)^2)"
(-2 * tan(1/2*f*x)^3 - 2 * tan(1/2*f*x)) / (f * (tan(1/2*f*x)^2 - 1)^2)
provided f != 0
if f = 0: -x

$ ./polysolver integrate "1/cos(f*x)*(1-2/cos(f*x)^2)" --simplify
-sin(f*x) / (f * cos(f*x)^2)
provided f != 0
if f = 0: -x
```

exp, ln, sin and cos work with parameters too. exp, sin and cos may appear in any sum of products with rational functions in x; ln may appear with one argument and its powers. Their arguments must be polynomials in x, except ln's, which can be any rational function.

```console
$ ./polysolver integrate "x^2*exp(a*x)"
(a^2*x^2 - 2*a*x + 2) / a^3 * exp(a*x)
provided a != 0
if a = 0: 1/3x^3

$ ./polysolver integrate "x^2*ln(a*x+b)"
1/3x^3 * ln(abs(a*x + b)) + (-1/9*a^2*x^3 + 1/6*a*b*x^2 - 1/3*b^2*x) / a^2 + b^3 * ln(abs(a*x + b)) / (3*a^3)
provided a != 0
if a = 0: 1/3x^3 * ln(abs(b))

$ ./polysolver integrate "exp(a*x)*sin(b*x)"
(-b / (a^2 + b^2) * cos(b*x) + a / (a^2 + b^2) * sin(b*x)) * exp(a*x)
provided a^2 + b^2 != 0
```

exp, sin or cos in a denominator (tan, sec, `1/(a+b*cos(c+d*x))`) works when every argument is a multiple of one linear `c + d*x` and x appears nowhere else. The substitution t = exp, tan or tan of half the argument makes the integrand rational in t.

```console
$ ./polysolver integrate "1/(a+b*cos(c+d*x))"
if a^2 - b^2 > 0: 2 * atan((a - b) * tan(1/2*d*x + 1/2*c) / sqrt(a^2 - b^2)) / (d * sqrt(a^2 - b^2))
if a^2 - b^2 < 0: ln(abs(((a - b) * tan(1/2*d*x + 1/2*c) - sqrt(b^2 - a^2)) / ((a - b) * tan(1/2*d*x + 1/2*c) + sqrt(b^2 - a^2)))) / (d * sqrt(b^2 - a^2))
provided a^2 - b^2 != 0, a - b != 0, d != 0
if a = b and b != 0 and d != 0: 1 / (b*d) * tan(1/2*d*x + 1/2*c)
```

Roots of one linear expression, `sqrt(a+b*x)` or `(a+b*x)^(k/n)`, also work, and so do roots inside sin or exp. The substitution u = (a+b*x)^(1/n) removes the root.

```console
$ ./polysolver integrate "x*sqrt(a+b*x)"
(2/5*b^2*x^2 + 2/15*a*b*x - 4/15*a^2) / b^2 * sqrt(b*x + a)
provided b != 0

$ ./polysolver integrate "sin(a+b*sqrt(x))"
-2 * sqrt(x) / b * cos(a + b * sqrt(x)) + 2 / b^2 * sin(a + b * sqrt(x))
provided b != 0
if b = 0: x * sin(a)
```

One inverse function (asin, acos, atan, asinh, acosh, atanh) to the first power, times a rational function, integrates by parts: ∫ B·F(g) = G·F(g) − ∫ G·F'(g) with G = ∫ B. G must come out rational, so `atan(a*x)/x` (a polylog) is refused. Higher powers of asin, acos, asinh and acosh of a linear argument go through u = F(L) instead: the integrand becomes sin, cos, sinh or cosh of u times powers of u, and the answer is collected by powers of F.

```console
$ ./polysolver integrate "x*atan(a*x)"
1/2x^2 * atan(a*x) - 1/2*x / a + atan(a*x) / (2*a^2)
provided a != 0

$ ./polysolver integrate "x^2*asin(c*x)"
1/3x^3 * asin(c*x) + (c^2*x^2 + 2) / (9*c^3) * sqrt(-c^2*x^2 + 1)
provided c != 0

$ ./polysolver integrate "asin(c*x)^2"
x * asin(c*x)^2 + 2 / c * sqrt(-c^2*x^2 + 1) * asin(c*x) - 2x
provided c != 0
```

When no elementary antiderivative exists for general values of the parameters, the answer is in special functions where one fits (see [Special functions](#special-functions)). Otherwise it says so, without claiming a proof, since special values can still be elementary.

```console
$ ./polysolver integrate "sin(a*x)/x"
Si(a*x)
provided a != 0
if a = 0: 0

$ ./polysolver integrate "exp(a*x)/(x^2+1)"
Error: could not integrate expression: a denominator that does not split into linear factors under exp, sin or cos.
```

### Integrate with exp

Here `r(x)·exp(k·v)` sums are handled, `v` a polynomial, one Risch differential equation per power. Products of different exponentials merge. A "no elementary antiderivative" result is a proof, and it names the part that fails.

```console
$ ./polysolver integrate "x^2*exp(3x)"
(1/3x^2 - 2/9x + 2/27) * exp(3x)

$ ./polysolver integrate "x^3*exp(-x^2)"
(-1/2x^2 - 1/2) * exp(-x^2)

$ ./polysolver integrate "(x-1)*exp(x)/x^2"
exp(x) / x

$ ./polysolver integrate "exp(x)*exp(x^2)*(2x+1)"
exp(x^2 + x)

$ ./polysolver integrate "exp(x)/x"
Ei(x)
note: no elementary antiderivative: the part exp(x) / x (Risch: y' + k·v'·y = a has no rational solution)

$ ./polysolver integrate "exp(x^2)"
1/2 * sqrt(pi) * erfi(x)
note: no elementary antiderivative: the part exp(x^2) (Risch: y' + k·v'·y = a has no rational solution)
```

### Special functions

When Risch proves there is no elementary antiderivative, the answer comes in special functions where the classical ones fit, with the proof kept as a `note:` line. SymPy's names are used:
- `Ei`, for exp of a linear argument over poles. Higher-order poles are first moved down by parts, and each simple pole ρ gives β·exp(w(ρ))·Ei(α·(x − ρ)).
- `Si` and `Ci`, for sin and cos of a linear argument over poles.
- `erf` and `erfi`, for exp of a quadratic: r = Q′ + w′·Q + c reduces it to c·∫ exp(w), after completing the square.
- `fresnels` and `fresnelc`, for sin and cos of a quadratic.

With parameters, erf against erfi, and the Fresnel forms, are cases by the sign of the leading coefficient. The elementary part is checked exactly, and every special-function answer is tested by differentiating it.

```console
$ ./polysolver integrate "exp(2*x)/(x^2 - 3*x + 2)"
-(Ei(2x - 2)) * exp(2) + Ei(2x - 4) * exp(4)
note: no elementary antiderivative: the part exp(2x) / (x^2 - 3x + 2) (Risch: y' + k·v'·y = a has no rational solution)

$ ./polysolver integrate "cos(x^2)"
sqrt(pi) / sqrt(2) * fresnelc(sqrt(2) / sqrt(pi) * x)
note: no elementary antiderivative: the part cos(x^2) (Risch: y' + w'·y = c has no rational solution over Q(i))

$ ./polysolver integrate "exp(a*x^2)"
if a > 0: 1/2 * sqrt(pi) * erfi(sqrt(a) * x) / sqrt(a)
if a < 0: 1/2 * sqrt(pi) * erf(sqrt(-a) * x) / sqrt(-a)
provided a != 0
if a = 0: x
```

### Elliptic integrals

A square root of a cubic with three rational roots, of a biquadratic C·(x² − p)·(x² − q) with rational p and q, of A + B·x² + C·x⁴ positive on the whole line (complex roots in x², or B > 0), of a cubic with one rational root and a complex pair (`sqrt(x)` beside `a + b*x^2`, `1/sqrt(x^3+1)`), or of a binomial a + b·x³ or a + b·x⁴ with irrational roots (`1/sqrt(x^3+2)`, `1/sqrt(2-3*x^4)`), gives an elliptic integral, which Risch or Chebyshev proves non-elementary. The roots may be written together or apart, under powers, and with poles at the branch points.

The answer comes in Legendre's integrals of the first and second kind, as SymPy names them: `elliptic_f(phi, m)` and `elliptic_e(phi, m)`, with m = k² the parameter. How it is reached:
1. An exact linear system splits off the algebraic part Q·ρ, where ρ is the product of the written roots, leaving (α + β·x)/ρ.
2. A rational function w with values in (0, 1) where the radicand is positive gives F and E through φ = asin(√w). For a cubic, w = (x − a)/(b − a) on its bounded interval (a, b), or (c − a)/(x − a) on the half-line past the third root c when the written roots are real only there. For a biquadratic, w is one of x²/q, p/x², (p − x²)/(p − q), x²/p, (x² − p)/x² or x²/(x² − q), by the signs.
3. A factor R = 2·(b − a)·√w·√(1 − w)·√(1 − m·w)/ρ is constant on every interval where the integrand is real. Times R, the derivative is the integrand on each of those intervals where φ is real. Past its own interval φ is complex (asin of more than 1), and the answer's value there depends on branch conventions, so an answer is required to be real on the principal domain, where every written root is real; with one root of a cubic, both intervals are principal and the answer covers one of them, as Rubi's do.
4. R is built from the written roots, and those that match its factors cancel. When R has one sign on every interval where the integrand is real, it is that constant, ±√(R²), and the answer is as short as Rubi's. That sign is decided exactly, at a rational point in each interval.

The identities behind each answer are checked exactly. The tests differentiate random answers at points on every real interval, and `tools/audit_branches.py` differentiates every elliptic answer of the Rubi runs numerically under the standard branches (SymPy's symbolic derivative cannot see a branch).

```console
$ ./polysolver integrate "1/(sqrt(x)*sqrt(1 - x)*sqrt(1 + x))"
-sqrt(2) * elliptic_f(asin(sqrt(-x + 1)), 1/2)
note: no elementary antiderivative: the part -sqrt(x) * sqrt(-x + 1) * sqrt(x + 1) / (x^3 - x) (Chebyshev: x^m·(a + b·x^n)^p is elementary only when p, (m + 1)/n or (m + 1)/n + p is an integer)

$ ./polysolver integrate "x/sqrt(x*(x-1)*(x-2))"
2 * sqrt(x) * sqrt(-x + 1) * sqrt(-1/2x + 1) / sqrt(x^3 - 3x^2 + 2x) * (2 * elliptic_f(asin(sqrt(x)), 1/2) - 2 * elliptic_e(asin(sqrt(x)), 1/2))
note: no elementary antiderivative: the part sqrt(x^3 - 3x^2 + 2x) / (x^2 - 3x + 2) (after Hermite reduction and the logarithms a differential with no residues remains that is not exact, as in an elliptic integral)

$ ./polysolver integrate "(1+x^2)/sqrt(1-x^4)"
elliptic_e(asin(x), -1)
note: no elementary antiderivative: the part -sqrt(-x^4 + 1) / (x^2 - 1) (after Hermite reduction and the logarithms a differential with no residues remains that is not exact, as in an elliptic integral)

$ ./polysolver integrate "1/sqrt((1+x^2)*(2+x^2))"
elliptic_f(asin(x / sqrt(x^2 + 2)), -1)
note: no elementary antiderivative: the part sqrt(x^4 + 3x^2 + 2) / (x^4 + 3x^2 + 2) (after Hermite reduction and the logarithms a differential with no residues remains that is not exact, as in an elliptic integral)
```

For A + B·x² + C·x⁴ positive on the whole line, the answer takes Rubi's form φ = 2·atan(q·x), q⁴ = C/A. It holds on the whole line with no extra factor. When C/A is a rational square, poles at x² = ∓1/q², where the third kind reduces, give an atan or atanh term. Otherwise the constants are fourth roots of A·C. A cubic with one rational root r and a complex pair comes to this form through u = √(x − r) (or √(r − x)), and so does √x beside a + b·x², with φ = 2·atan(q·√(x − r)). A binomial a + b·x³ or a + b·x⁴ with irrational roots is first scaled: x = k·t with kⁿ = |a/b| makes it a·(1 ± tⁿ), whose roots are rational. The answer comes back in x with exact radicals such as 2^(2/3). A radicand with a square factor h², such as `sqrt(x)*sqrt(3*x^2 + 5*x^4)`, is integrated as ±h·√V and the sign put back: a number when it is the same wherever the integrand is real, otherwise ρ/(h·√V) itself, which changes sign at x = 0 below (the algebraic terms are then written over ρ). A quartic with a rational root r becomes a cubic through x = r + 1/s (`sqrt(x)` beside `2 + 3*x^3`, four rational roots), and the answer comes back in x exactly on every interval. Cube and fourth roots reduce to square roots: w = L^(1/N) for a linear base (N = 3 or 4), u = x² first for a base in x² (even and odd parts apart, the sign of x put back as x/sqrt(x^2)), and a quadratic base is shifted to an even one. Two cube roots B1^(p/3)·B2^(q/3) with p ≡ q (mod 3) are joined into one quadratic base. Roots of sin and cos of one linear argument A (`sqrt(cos(x))`, `(1/cos(5+7*x))^(3/2)`) go through t = tan(A/2), which makes them algebraic, and t is put back as sin(A/2)/cos(A/2). A simple pole off the branch points where the Legendre variable w takes a rational value (a rational pole, or a rational x² for a biquadratic and for sin and cos) is the third kind, `elliptic_pi(n, phi, m)` with n = 1/w there. Two linear bases B1^α·B2^β with α + β a half-integer go through t⁴ = B2/B1, which makes x rational in t (`(2+3*x)^(1/4)*(5+7*x)^(5/4)`, and `(5*x)^(7/2)*(2+3*x^2)^(1/4)` after u = x²).

```console
$ ./polysolver integrate "sqrt(x)/sqrt(1+x^2)"
2 * sqrt(x) / (x + 1) * sqrt(x^2 + 1) + elliptic_f(2 * atan(sqrt(x)), 1/2) - 2 * elliptic_e(2 * atan(sqrt(x)), 1/2)
note: no elementary antiderivative: the part sqrt(x) * sqrt(x^2 + 1) / (x^2 + 1) (Chebyshev: x^m·(a + b·x^n)^p is elementary only when p, (m + 1)/n or (m + 1)/n + p is an integer)

$ ./polysolver integrate "1/sqrt(x^3+2)"
1/6 * 2^(5/6) * 3^(3/4) * elliptic_f(2 * atan(1/3 * 3^(3/4) * sqrt(1/2 * 2^(2/3) * x + 1)), 1/2 + 1/4 * sqrt(3))
note: no elementary antiderivative: the part sqrt(x^3 + 2) / (x^3 + 2) (Chebyshev: x^m·(a + b·x^n)^p is elementary only when p, (m + 1)/n or (m + 1)/n + p is an integer)

$ ./polysolver integrate "x^4/sqrt(2*x^2+3*x^5)"
2/15 * sqrt(3x^5 + 2x^2) - 2/45 * 12^(5/12) * sqrt(3x^5 + 2x^2) * elliptic_f(2 * atan(1/3 * 3^(3/4) * sqrt(1/2 * 12^(1/3) * x + 1)), 1/2 + 1/4 * sqrt(3)) / (x * sqrt(3x^3 + 2))
note: no elementary antiderivative: the part 1/3x^2 * sqrt(3x^5 + 2x^2) / (x^3 + 2/3) (Chebyshev: x^m·(a + b·x^n)^p is elementary only when p, (m + 1)/n or (m + 1)/n + p is an integer)

$ ./polysolver integrate "1/sqrt(x*(x-1)*(x^2+1))"
1/2 * 2^(3/4) * elliptic_f(2 * atan(1/2 * 2^(3/4) * sqrt((x - 1) / (x))), 1/2 + 1/4 * sqrt(2))
note: no elementary antiderivative: the part sqrt(x^4 - x^3 + x^2 - x) / (x^4 - x^3 + x^2 - x) (after Hermite reduction and the logarithms a differential with no residues remains that is not exact, as in an elliptic integral)

$ ./polysolver integrate "x^5*(2+3*x^4)^(1/4)"
(3x^4 + 2)^(1/4) * (1/7x^6 + 2/63x^2) - 4/189 * 18^(1/4) * elliptic_f(asin(2^(1/4) * sqrt(1/2 * sqrt(2) * sqrt(3x^4 + 2) - 1) / ((3x^4 + 2)^(1/4))), 1/2)
note: no elementary antiderivative: the part x^5 * (2 + 3 * x^4)^(1/4) (Chebyshev: x^m·(a + b·x^n)^p is elementary only when p, (m + 1)/n or (m + 1)/n + p is an integer)

$ ./polysolver integrate "(5+7*x)^(1/3)/sqrt(2+3*x)"
2/35 * sqrt(7) * (7x + 5)^(1/3) * sqrt(21x + 14) + 2/105 * 28588707^(1/12) * elliptic_f(2 * atan(1/3 * 3^(3/4) * sqrt(3^(1/3) * (7x + 5)^(1/3) - 1)), 1/2 - 1/4 * sqrt(3))

$ ./polysolver integrate "1/sqrt(cos(x))"
2 * elliptic_f(asin(tan(1/2x)), -1)
note: no elementary antiderivative: the part -sin(x) * sqrt(cos(x)) / (cos(x)^3 - cos(x)) * sin(x) (Chebyshev: x^m·(a + b·x^n)^p is elementary only when p, (m + 1)/n or (m + 1)/n + p is an integer)

$ ./polysolver integrate "1/((x+3)*sqrt(x*(x-1)*(x-2)))"
2 * sqrt(x) * sqrt(-x + 1) * sqrt(-1/2x + 1) / sqrt(x^3 - 3x^2 + 2x) * 1/3 * elliptic_pi(-1/3, asin(sqrt(x)), 1/2)
note: no elementary antiderivative: the part sqrt(x^3 - 3x^2 + 2x) / (x^4 - 7x^2 + 6x) (an elliptic integral of the third kind: the divisor of its residues is not torsion, since a rational point of finite order has order at most 12)
```

With letters, x = ρ·t + σ splits the integrand into letter-free elliptic integrals: t = c + d·x for sin and cos of c + d·x, and x = |a/b|^(1/n)·t for a binomial a + b·xⁿ. A letter leaves a root only where it is positive, so the answer comes in sign cases, and each case is checked numerically at letters with its signs. Cases where the integrand is real nowhere are left out (a < 0 and b < 0 here):

```console
$ ./polysolver integrate "1/sqrt(a+b*x^4)"
if a*b > 0 and a > 0: (a / b)^(1/4) / sqrt(a) * 1/2 * elliptic_f(2 * atan((b / a)^(1/4) * x), 1/2)
if a*b < 0 and a > 0: (-a / b)^(1/4) / sqrt(a) * elliptic_f(asin((-b / a)^(1/4) * x), -1)
if a*b < 0 and a < 0: (-a / b)^(1/4) / sqrt(-a) * sqrt(2) * 1/2 * elliptic_f(asin(sqrt(((-b / a)^(1/4) * x)^2 - 1) / ((-b / a)^(1/4) * x)), 1/2)
provided a != 0, b != 0
if a = 0 and b != 0: b*x^2 / sqrt(b*x^4) * -1 / (b*x)

$ ./polysolver integrate "1/sqrt(cos(c+d*x))"
1 / d * 2 * elliptic_f(asin(tan(1/2 * (d*x + c))), -1)
provided d != 0
```

```console
$ ./polysolver integrate "1/sqrt(1+x^4)"
1/2 * elliptic_f(2 * atan(x), 1/2)
note: no elementary antiderivative: the part sqrt(x^4 + 1) / (x^4 + 1) (Chebyshev: x^m·(a + b·x^n)^p is elementary only when p, (m + 1)/n or (m + 1)/n + p is an integer)

$ ./polysolver integrate "x^2/((1 + x^2)*sqrt(1 + x^4))"
1/4 * elliptic_f(2 * atan(x), 1/2) - 1/4 * sqrt(2) * atan(sqrt(2) * x / sqrt(x^4 + 1))
note: no elementary antiderivative: the part x^2 * sqrt(x^4 + 1) / (x^6 + x^4 + x^2 + 1) (after Hermite reduction and the logarithms a differential with no residues remains that is not exact, as in an elliptic integral)

$ ./polysolver integrate "1/sqrt(2+3*x^4)"
1/12 * 6^(3/4) * elliptic_f(2 * atan(1/2 * 24^(1/4) * x), 1/2)
note: no elementary antiderivative: the part 1/3 * sqrt(3x^4 + 2) / (x^4 + 2/3) (Chebyshev: x^m·(a + b·x^n)^p is elementary only when p, (m + 1)/n or (m + 1)/n + p is an integer)

$ ./polysolver integrate "x^2/sqrt(1+x^2+2*x^4)"
x * sqrt(2x^4 + x^2 + 1) / (2x^2 + sqrt(2)) + 1/4 * 2^(1/4) * elliptic_f(2 * atan(2^(1/4) * x), 1/2 - 1/8 * sqrt(2)) - 1/2 * 2^(1/4) * elliptic_e(2 * atan(2^(1/4) * x), 1/2 - 1/8 * sqrt(2))
note: no elementary antiderivative: the part 1/2x^2 * sqrt(2x^4 + x^2 + 1) / (x^4 + 1/2x^2 + 1/2) (after Hermite reduction and the logarithms a differential with no residues remains that is not exact, as in an elliptic integral)
```

Not yet:
- the third kind where the Legendre variable is irrational at the pole (`1/((x^2+2)*sqrt(x^3+1))`), and in the routes through a substitution whose pole does not map to a rational one;
- the third kind at x² = ∓1/q² when C/A is not a square, biquadratics with irrational real roots in x² that are not positive on the whole line (`1/sqrt(1 - 3*x^2 + x^4)`), and other quartics;
- cubics whose real roots are irrational, other than binomials (`1/sqrt(x^3 + x + 1)`), and quartics with no rational root that are not biquadratics or positive on the whole line;
- fourth roots of two bases beside a third square root, two cube roots that do not join into one quadratic (`(2 + 3*x^2)^(1/3)/(5*x)^(2/3)`), and poles beside a cube root of a quadratic (the third kind);
- letters that no scaling of x separates, such as two binomials whose ratio sets the modulus (`sqrt(a+b*x^2)/sqrt(c+d*x^2)`), sin and cos inside a sum with letters under a root (`sqrt(a+b*cos(x))`), and cases whose letter-free answer is not real where the integrand is (such a case refuses the whole answer); roots of sin and cos whose half-angle radicand has irrational roots (`sqrt(2 + 3*sin(x))`), and products of roots real only where both are imaginary (`sqrt(1/cos(x))/sqrt(sin(x))` where sin and cos are negative).

Not yet:
- poles that are not rational, or not linear factors with parameters (`exp(a*x)/(x^2+1)`);
- exp times sin or cos over a pole (Ei of a complex argument);
- exponents of degree 3 or more (incomplete gamma);
- `1/ln(x)` (li);
- integrands that need a substitution or integration by parts first.

### Integrate with ln

```console
$ ./polysolver integrate "ln(x)^2"
x * ln(abs(x))^2 - 2x * ln(abs(x)) + 2x

$ ./polysolver integrate "x^2*ln(x)^3"
1/3x^3 * ln(abs(x))^3 - 1/3x^3 * ln(abs(x))^2 + 2/9x^3 * ln(abs(x)) - 2/27x^3

$ ./polysolver integrate "ln(x)/x^2"
-ln(abs(x)) / x - 1 / x

$ ./polysolver integrate "ln(x^2+1)"
x * ln(abs(x^2 + 1)) - 2x + 2 * atan(x)

$ ./polysolver integrate "ln(x)/(x+1)"
no elementary antiderivative: the part ln(abs(x)) / (x + 1) (Risch: a ln level needs a logarithm other than the one present)
```

### exp or ln in a denominator

These go through Hermite reduction and the residue test. Rational residues give logs, and quadratic ones give logs or arctangents of polynomials in the tower. Residues of degree 3 to 6 give an exact RootSum over the tower. Residues that aren't constant are a proof of non-elementarity (`1/ln(x)` is the logarithmic integral).

```console
$ ./polysolver integrate "1/(1+exp(x))"
x - ln(exp(x) + 1)

$ ./polysolver integrate "exp(x)/(1+exp(2x))"
atan(exp(x))

$ ./polysolver integrate "1/(x*ln(x))"
ln(abs(ln(abs(x))))

$ ./polysolver integrate "1/(x*(ln(x)^2+3))"
1/3 * sqrt(3) * atan(1/3 * sqrt(3) * ln(abs(x)))

$ ./polysolver integrate "exp(x)/(exp(3x)+2)"
RootSum(108t^3 - 1, t -> t * ln(exp(x) + 6 * t))

$ ./polysolver integrate "1/ln(x)"
no elementary antiderivative: the part 1 / ln(abs(x)) (Risch: its residues are not constants)

$ ./polysolver integrate "x/(1+exp(x))"
no elementary antiderivative: the part x / (exp(x) + 1) (Risch: its residues are not constants)
```

### sin, cos and tan

Sums of exponentials cover the numerators, and a sin/cos denominator is rewritten in θ = `tan(x)` when Bioche's rule allows it, else `tan(x/2)`.

```console
$ ./polysolver integrate "x*sin(x)"
sin(x) - x * cos(x)

$ ./polysolver integrate "exp(x)*sin(2x)"
1/5 * exp(x) * sin(2x) - 2/5 * exp(x) * cos(2x)

$ ./polysolver integrate "sin(x)^3*cos(x)^2"
-1/8 * cos(x) - 1/48 * cos(3x) + 1/80 * cos(5x)

$ ./polysolver integrate "tan(x)"
-ln(abs(cos(x)))

$ ./polysolver integrate "1/(2+cos(x))"
2/3 * sqrt(3) * atan(1/3 * sqrt(3) * tan(1/2x))

$ ./polysolver integrate "1/(1+sin(x))"
-2 / (tan(1/2x) + 1)

$ ./polysolver integrate "1/(sin(x)+cos(x)^2)"
RootSum(25t^4 - 5t^2 - 1, t -> t * ln(tan(1/2x) + t + 5 * t^2 - 10 * t^3))

$ ./polysolver integrate "sin(x)/x"
Si(x)
note: no elementary antiderivative: the part sin(x) / x (Risch: y' + w'·y = c has no rational solution over Q(i))

$ ./polysolver integrate "x*tan(x)"
no elementary antiderivative: the part x * tan(x) (Risch: p·tan(H) needs p/(2H') constant)
```

### ln over an exp or ln tower

These are two levels, rational in the outer ln. This works for `integrate` only, not `differentiate` or `simplify`.

```console
$ ./polysolver integrate "exp(x)*(ln(x)+1/x)"
exp(x) * ln(abs(x))

$ ./polysolver integrate "ln(ln(x))/x"
ln(abs(x)) * ln(abs(ln(abs(x)))) - ln(abs(x))

$ ./polysolver integrate "ln(x)+ln(x+1)"
x * ln(abs(x + 1)) + x * ln(abs(x)) - 2x + ln(abs(x + 1))

$ ./polysolver integrate "1/(x*ln(x)*ln(ln(x)))"
ln(abs(ln(abs(ln(abs(x))))))

$ ./polysolver integrate "1/(x*ln(x)*(ln(ln(x))^2+1))"
atan(ln(abs(ln(abs(x)))))

$ ./polysolver integrate "1/(x*ln(x)*(ln(ln(x))^3-2))"
RootSum(108t^3 - 1, t -> t * ln(ln(abs(ln(abs(x)))) - 6 * t))

$ ./polysolver integrate "exp(x)*ln(x)"
no elementary antiderivative: the part -exp(x) / x (Risch: y' + k·v'·y = a has no rational solution)

$ ./polysolver integrate "ln(ln(x))"
no elementary antiderivative: the part -1 / ln(abs(x)) (Risch: its residues are not constants)
```

### Square roots

Here the input has square roots `sqrt(U)` of polynomials, or powers like `x^(3/2)`. Roots of the same U up to a constant square are one root: `sqrt(4x+4)` is `2*sqrt(x+1)`. `simplify` and `differentiate` work for any U, and `integrate` for deg U <= 2 once square factors are taken out (`sqrt((x-3)^2*(x+1))` integrates like `sqrt(x+1)`), and for binomials of any degree.
- **With a rational parametrization.** The conic y² = U is parametrized rationally: `t = y` for linear U, Euler's `t = y + s·x` when the leading coefficient is `s²`, otherwise a line through a rational point. The rational function of t is integrated exactly and substituted back, after checking that the parametrization inverts exactly.
- **Binomials (Chebyshev).** For U = x^j·(a + b·x^n) of degree 3 or more (j = 0 or 1) and an integrand c·x^k·(a + b·x^n)^e·sqrt(U), that is x^m·(a + b·x^n)^p with p a half-integer, Chebyshev's theorem decides: the integral is elementary exactly when (m+1)/n or (m+1)/n + p is an integer. Then the substitution t = sqrt(U) (u = x^n) or t = sqrt(U)/x^((n+j)/2) (u = x^-n) makes it rational, checked exactly; otherwise the answer is a proof that there is no elementary antiderivative (`1/sqrt(x^3+1)`, `sqrt(1-x^4)`).
- **Powers of x (u = x^n).** When U is a polynomial in x^n and the rest of the integrand is x^(n-1) times a function of x^n, u = x^n lowers the degree: `x/sqrt(x^4+x^2+1)` is `1/2 * ln(abs(2x^2 + 1 + 2 * sqrt(x^4 + x^2 + 1)))` from a quadratic in u, and `x/sqrt(x^6+1)` is proved non-elementary from `1/sqrt(u^3+1)`.
- **Elliptic and hyperelliptic integrals.** For degree 3 or more, after Hermite reduction and the logarithms found by Trager's method (residues at finite poles and at infinity), what is left is P·dx/sqrt(U) with P a polynomial. When P is not zero and the left part has no residues, the integral is proved non-elementary: `1/sqrt(x*(1-x)*(2-x))`, `1/((x+1)*sqrt(x^3+1))`, `(1+x)/sqrt(x^4+1)`, `1/sqrt(2+cos(x))`. For a cubic (or a quartic with a rational root, made a cubic by x = r + 1/t) whose poles off U are rational, the residues give a rational point on y² = U or a twist; if it has no order up to 12, it has infinite order (Mazur), so no logarithm can match and the integral is proved non-elementary: `1/((x+2)*sqrt(x^3+1))`, `1/((x-2)*sqrt(x^4-1))`. `(1+x)/((2-x)*sqrt(1+x^3))` integrates: (2, 3) has order 6 on y² = x³ + 1.
- **Without one.** A conic with no rational point (`3 - x^2`: x² + y² = 3 has none) is reduced directly. Partial fractions and Hermite steps leave `λ·∫ 1/sqrt(U)` and simple poles `r/(d·sqrt(U))`. Those give real ln/atan terms with square-root coefficients when the roots of d combine through a norm (every linear d, and `x^2+1`), otherwise a RootSum.

These are reported as not supported:
- degree 3 or more when a logarithm is needed and Trager's search finds no function, and Mazur's bound does not decide: poles at irrational points (`1/((x^2+2)*sqrt(x^3+1))`), residues at infinity alone (`x/sqrt(x^4+x+1)`), quartics without a rational root, and genus 2 or more;
- on a conic without a rational point, poles whose residues generate only part of the roots' field (`1/((x^4+1)*sqrt(3-x^2))`);
- definite integrals with two different roots;
- roots of other roots, except when the inner root is of a linear, Möbius or quadratic radicand (`sqrt(sqrt(x^4+1)+x^2)` is refused; `sqrt(1+sqrt(x))` and `sqrt(1+sqrt(1+x^2))` integrate);
- square roots mixed with exp, ln, sin or cos in other ways (`ln(x - sqrt(x^2-1))`, `x*sqrt(exp(x))`);

**Substitutions.** When x also appears outside exp, ln, sin or cos, two substitutions are tried: u = sqrt(a·x + b), for a root of a linear polynomial (`exp(sqrt(x))` gives `(-2 + 2 * sqrt(x)) * exp(sqrt(x))`, `ln(x)^2/x^(5/2)` and `tan(sqrt(x))/sqrt(x)` integrate, and `cos(x)/sqrt(x)` is proved non-elementary, a Fresnel integral), and u = ln(x) for G(ln x)/x (`1/(x*sqrt(4 + ln(x)^2))` gives `ln(abs(ln(abs(x)) + sqrt(ln(abs(x))^2 + 4)))`). The integral in u goes to whichever integrator fits.

**By parts.** A logarithm of an algebraic function, times an algebraic function, is integrated by parts when the cofactor has an algebraic antiderivative G: ∫ B·ln(H) = G·ln(H) − ∫ G·H'/H, the last integral algebraic (`ln(x + sqrt(1 + x^2))` gives `x * ln(abs(x + sqrt(x^2 + 1))) - sqrt(x^2 + 1)`; `x*ln(x)/sqrt(x^2-1)` and `ln(sqrt((x+1)/x)+1)` integrate too). A proof for that last integral is one for the whole. Powers of x are taken by parts the same way, ∫ x^k·g = x^k·G − k·∫ x^(k−1)·G, when g has x only inside exp, sin or cos (`x/cos(x)^(3/2) + x*sqrt(cos(x))` gives `2 * x * sin(x) * sqrt(cos(x)) / cos(x) + 4 * sqrt(cos(x))`).

**Algebraic antiderivatives under any root.** For one square root of a polynomial of degree 3 or more, ∫ b·sqrt(U) = Q·sqrt(U) with Q rational is decided exactly by a linear system, whatever the degree (`(2+5*x^4)*sqrt(2*x+x^5)` gives `(2/3x^5 + 4/3x) * sqrt(x^5 + 2x)`). Logarithms are found too when the residues at the simple poles are ±sqrt(s) with s rational (Trager's method, with the torsion order searched up to 12): `(1+x)/((2-x)*sqrt(1+x^3))` gives `1/3 * ln(abs((x^2 + 2x + 1 + 3 * sqrt(x^3 + 1)) / (x^2 + 2x + 1 - 3 * sqrt(x^3 + 1))))` and `(1-x^2)/((1+x^2)*sqrt(1+x^4))` gives `1/2 * sqrt(2) * atan(sqrt(2) * x / sqrt(x^4 + 1))`. Integrals whose divisor is not torsion, such as `1/((x+2)*sqrt(x^3+1))`, and residues outside ±sqrt(X) ± sqrt(Y) with X, Y rational are not supported (residues in a quadratic field split into two such components: `sqrt(1-x^4)/(1+x^4)` gives `-1/4 * ln(abs((x^3 - x + sqrt(-x^4 + 1)) / (x^3 - x - sqrt(-x^4 + 1)))) + 1/2 * atan((x^3 + x) / sqrt(-x^4 + 1))`); none of these is a proof. Residues at the places at infinity (even degree, a square leading coefficient) come from Pell's equation A² − B²·U = c, solved as a Padé problem: `x/sqrt(x^4+10*x^2-96*x-71)` gives `1/8 * ln(abs(x^8 + 20x^6 - 128x^5 + ... + (x^6 + 15x^4 - 80x^3 + 27x^2 - 528x + 781) * sqrt(x^4 + 10x^2 - 96x - 71)))`.
- a few roots that are |cos| or |sin| times something in every map (`sqrt(sin(x)*tan(x))`), and definite integrals where an absolute value changes sign at an irrational point (`sqrt((x^2-2)^2)` on [0, 2]).

**Absolute values.** `sqrt(h^2)` is |h|: the answer keeps the root, as in `sqrt(x^2)` → `1/2x * sqrt(x^2)` and `1/sqrt(x^2)` → `sqrt(x^2) / x * ln(abs(x))`, valid on each interval where h ≠ 0 (as ln|x| is). Definite integrals split at the rational roots of h: `sqrt((x-1)^2)` on [0, 2] is 1. This also covers `sqrt(1+1/x^2)`, `sqrt(1-sin(x)^2)` (|cos x|) and 1/sqrt(cosh²x − 1) = 1/|sinh x| written with exp.

**With exp.** An integrand built from `exp(k*x)` (k an integer, x nowhere else) and square roots, hyperbolic functions included, is integrated in u = exp(g·x): `exp(x)/sqrt(exp(2x)-3)` gives `ln(abs(exp(x) + sqrt(exp(2x) - 3)))`. Only u > 0 matters, so a square factor with no root u > 0 leaves its root (sqrt(1 + sinh²x) is cosh x, `sqrt(1 + ((exp(x)-exp(-x))/2)^2)` integrates to `1/2 * exp(x) - 1/2 / exp(x)`), and proofs in u hold in x (sqrt(sinh x) is elliptic).

**With sin and cos.** An integrand built from `sin(k*x)` and `cos(k*x)` (k integers, x nowhere else) and square roots is integrated through u = tan(g·x), sin(g·x) or cos(g·x), tried in turn: `(1 - 3*tan(x))/sqrt(4 + 3*tan(x))`, `sqrt(cos(2*x))*cos(x)` and `sqrt(1+sin(x))` (which is `-2 * cos(x) * sqrt(sin(x) + 1) / (sin(x) + 1)`) integrate, and `sqrt(cos(x))` is proved elliptic. A root that is |cos| or |sin| (`sqrt(1-sin(x)^2)`) is refused.

**Several roots.** Up to four different radicands can appear together. The integrand is a sum of terms c·sqrt(U1)·sqrt(U2)·..., each integrated as one root of the product U1·U2·..., so it integrates when every product that occurs has degree 2 or less or is a binomial (`sqrt(x)*sqrt(x+1)` yes, `1/(sqrt(x)*sqrt(x+1)*sqrt(x+2))` no: its product is a cubic that is not a binomial). The answer keeps the roots apart, because `sqrt(x)*sqrt(x+1)` is `-sqrt(x^2+x)` for x < -1. A root that is a product of the others up to a square (`sqrt(x^2+x)` beside `sqrt(x)` and `sqrt(x+1)`) is refused.

**Rational functions under the root.** `sqrt(P/Q)` is `sqrt(P)/sqrt(Q)` wherever it is real (where P and Q are both negative, the two i's cancel), so it becomes two roots: `sqrt((x+1)/(x-1))` integrates to `sqrt(x + 1) * sqrt(x - 1) + ln(abs(x + sqrt(x + 1) * sqrt(x - 1)))`. The signs are chosen so that both roots are real somewhere the quotient is positive: `sqrt(x/(1-x))` uses `sqrt(x)` and `sqrt(1-x)`, and `sqrt(-1/x)` is `1/sqrt(-x)`.

```console
$ ./polysolver integrate "sqrt(x+1)"
(2/3x + 2/3) * sqrt(x + 1)

$ ./polysolver integrate "x/sqrt(x+1)"
(2/3x - 4/3) * sqrt(x + 1)

$ ./polysolver integrate "1/sqrt(x^2+1)"
ln(abs(x + sqrt(x^2 + 1)))

$ ./polysolver integrate "sqrt(x^2+1)"
1/2x * sqrt(x^2 + 1) + 1/2 * ln(abs(x + sqrt(x^2 + 1)))

$ ./polysolver integrate "x^3*sqrt(x^2+1)"
(1/5x^4 + 1/15x^2 - 2/15) * sqrt(x^2 + 1)

$ ./polysolver integrate "sqrt(1-x^2)"
1/2x * sqrt(-x^2 + 1) - atan((-1 + sqrt(-x^2 + 1)) / x)

$ ./polysolver integrate "1/(x^2*sqrt(1-x^2))"
-sqrt(-x^2 + 1) / x

$ ./polysolver integrate "1/(x*sqrt(x^2-1))"
2 * atan(x + sqrt(x^2 - 1))

$ ./polysolver integrate "sqrt(x)/(1+x)"
2 * sqrt(x) - 2 * atan(sqrt(x))

$ ./polysolver integrate "x^(3/2)+x^(-1/2)"
(2/5x^2 + 2) * sqrt(x)

$ ./polysolver integrate "sqrt(x)*sqrt(x+1)"
(1/2x + 1/4) * sqrt(x) * sqrt(x + 1) - 1/8 * ln(abs(2x + 1 + 2 * sqrt(x) * sqrt(x + 1)))

$ ./polysolver integrate "1/(sqrt(1+x)+sqrt(1-x))^2"
-1/2 / x + 1/2 * sqrt(x + 1) * sqrt(-x + 1) / x - atan((-1 + sqrt(x + 1) * sqrt(-x + 1)) / x)

$ ./polysolver integrate "1/sqrt(3-x^2)"
atan(x / sqrt(-x^2 + 3))

$ ./polysolver integrate "x^2*sqrt(5-2x^2)"
(1/4x^3 - 5/16x) * sqrt(-2x^2 + 5) + 25/32 * sqrt(2) * atan(sqrt(2) * x / sqrt(-2x^2 + 5))

$ ./polysolver integrate "1/(3-x^2)^(3/2)"
-1/3x * sqrt(-x^2 + 3) / (x^2 - 3)

$ ./polysolver differentiate "x*sqrt(1-x^2)"
(2x^2 - 1) * sqrt(-x^2 + 1) / (x^2 - 1)

$ ./polysolver simplify "1/(1+sqrt(x+1))"
(-1 + sqrt(x + 1)) / x

$ ./polysolver integrate "x^2/sqrt(x^3+1)"
2/3 * sqrt(x^3 + 1)

$ ./polysolver integrate "x^11*sqrt(x^4-2)"
(1/14x^12 - 1/35x^8 - 8/105x^4 - 32/105) * sqrt(x^4 - 2)

$ ./polysolver integrate "1/sqrt(x^5+1)"
no elementary antiderivative: the part sqrt(x^5 + 1) / (x^5 + 1) (Chebyshev: x^m·(a + b·x^n)^p is elementary only when p, (m + 1)/n or (m + 1)/n + p is an integer)

$ ./polysolver integrate "1/((x+2)*sqrt(x^3+1))"
no elementary antiderivative: the part sqrt(x^3 + 1) / (x^4 + 2x^3 + x + 2) (an elliptic integral of the third kind: the divisor of its residues is not torsion, since a rational point of finite order has order at most 12)

$ ./polysolver integrate "1/((x^2+2)*sqrt(x^3+1))"
Error: could not integrate: square roots of polynomials of degree 3 or more (elliptic integrals and beyond) are not supported, except x^m·(a + b·x^n)^p.

$ ./polysolver integrate "1/(x*sqrt(3-x^2))"
-1/3 * sqrt(3) * ln(abs(1 + 1/3 * sqrt(3) * sqrt(-x^2 + 3))) + 1/3 * sqrt(3) * ln(abs(x))

$ ./polysolver integrate "1/((x-2)*sqrt(3-x^2))"
atan(-(2x - 3) / sqrt(-x^2 + 3))

$ ./polysolver integrate "1/((x^2+1)*sqrt(3-x^2))"
1/4 * atan(1/4 * (5x^2 - 3) / (x * sqrt(-x^2 + 3)))

$ ./polysolver integrate "1/((x^4+1)*sqrt(3-x^2))"
Error: could not integrate: the residues of this square-root integrand generate only part of the field of the denominator's roots (not supported).
```

Definite integrals with a square root take rational bounds and `inf`/`-inf`. The range is checked exactly:
- U must be ≥ 0 on [a, b];
- there must be no pole inside;
- at each end the integrand's exact order must exceed −1, like `1/sqrt(1-x^2)` at 1. That includes cancellations: `(sqrt(x^2+1)-x)^2` decays like 1/(4x²).

The antiderivative is then evaluated at both ends, taking limits where a term is 0/0 (`(sqrt(1-x^2) - 1)/x` at 0), where an arctangent's argument tends to infinity, or where several terms are each infinite but their sum is not. An arctangent that jumps by π inside the range is corrected. An infinite end goes through x = 1/u, which turns it into a finite end of an integrand in u, so the same exact limits apply. The result is folded exactly and compared with tanh-sinh quadrature, which handles the endpoint singularities. When no exact value is available, the number is given alone with the reason.

```console
$ ./polysolver integrate "sqrt(1-x^2)" 0 1
1/4 * pi ~ 0.7853981634

$ ./polysolver integrate "1/sqrt(1-x^2)" 0 1
1/2 * pi ~ 1.570796327

$ ./polysolver integrate "1/sqrt(1+x^2)" 0 1
ln(1 + sqrt(2)) ~ 0.881373587

$ ./polysolver integrate "1/sqrt(x*(1-x))" 0 1
pi ~ 3.141592654

$ ./polysolver integrate "sqrt(2x-x^2)" 0 2
1/2 * pi ~ 1.570796327

$ ./polysolver integrate "x^3*sqrt(x^2+1)" 0 2
10/3 * sqrt(5) + 2/15 ~ 7.586893258

$ ./polysolver integrate "1/sqrt(3-x^2)" -1 1
2 * atan(1/2 * sqrt(2)) ~ 1.230959417

$ ./polysolver integrate "1/((x^2+1)*sqrt(3-x^2))" -1 1/2
1/4 * atan(1/4 * sqrt(2)) - 1/4 * atan(7/44 * sqrt(11)) + 1/4 * pi ~ 0.7489778602

$ ./polysolver integrate "1/(1+x^2)^(3/2)" -inf inf
2 ~ 2

$ ./polysolver integrate "(sqrt(x^2+1)-x)^2" 0 inf
2/3 ~ 0.6666666667

$ ./polysolver integrate "1/((x+1)*sqrt(x))" 0 inf
pi ~ 3.141592654

$ ./polysolver integrate "1/((x+3)*sqrt(x^2+2))" 0 inf
1/11 * sqrt(11) * ln(3 + sqrt(11) + sqrt(2)) - 1/11 * sqrt(11) * ln(abs(3 - sqrt(11) + sqrt(2))) ~ 0.5885807669

$ ./polysolver integrate "1/sqrt(x^3+1)" 0 1
~ 0.9096042426 (no elementary antiderivative, so only the numeric value is given)

$ ./polysolver integrate "1/sqrt(x^2+1)" 0 inf
Error: the integrand does not decay faster than 1/x, so the integral diverges at infinity.

$ ./polysolver integrate "sqrt(x^2-1)" 0 1
Error: the square root is not real on all of [a, b].

$ ./polysolver integrate "1/(1-x)^(3/2)" 0 1
Error: the integrand has a pole in [a, b], so the integral diverges.
```


### Fractional powers

Powers `B^(p/q)` with q of 3 or more (`x^(1/3)`, `(1-x^3)^(2/3)`, `((x+1)/(x-1))^(1/4)`), of one rational function B, are integrated by a substitution that makes the integrand rational. With N the least common multiple of the q, the root y = B^(1/N) is used when B, after taking out a power of x, is a product of at most two linear powers in x^k, and the rest of the integrand is rational in x^k up to a power of x. That covers the Möbius roots `((a·x + b)/(c·x + d))^(1/N)` and both elementary cases of Chebyshev's theorem for x^m·(a + b·x^n)^p. Otherwise three changes are tried: a shift x = t + c (`1/(x^3-3x^2+7x-5)^(1/3)`), u = B when the cofactor divided by B' is rational in B (`(2x-3)*(x^2-3x)^(2/3)`), and two ways out of roots of roots: t = V^(1/M) when roots of a linear or Möbius V sit inside other roots (`(1+x^(1/4))^(1/3)/sqrt(x)`, `sqrt(1+x+sqrt(x))`, `1/sqrt(2+sqrt(1+sqrt(x)))`, `sqrt(1/x+sqrt(1+1/x))`), and the conic's rational parametrization when the inner root is sqrt of a quadratic (`sqrt(1+sqrt(1+x^2))`, `sqrt(x-sqrt(x^2-1))`). With one outer root W = sqrt(c + d·sqrt(Q)), the answer's algebraic part is written in powers of W, whichever of W and W³, 1/W and W, or 1/W³ and 1/W is shortest (`sqrt(1+sqrt(1+x^2))` gives `2/3x / sqrt(1 + sqrt(1 + x^2)) + 2/3x * sqrt(1 + sqrt(1 + x^2))`). Otherwise t is kept whole, such as `x + sqrt(x^2 + 1)`: expanded into a + b·sqrt(x^2+1) it would cancel badly in floating point. For pseudo-elliptic integrands, whose curve has genus 1 or more although the integral is elementary, u = R/B^(1/N) is tried with R = x, a linear factor, or the tangent line of B at a rational pole. The test of whether that makes the integrand rational is exact linear algebra (`1/((2-x^2)*(x^2-1)^(1/4))`, `1/((1+x)*(1-x^3)^(1/3))`). Sums, even and odd parts, and partial fractions are split when a whole integrand fits none of these (`x/((1+x)*(1-x^3)^(1/3))`). Several bases in one product are first combined into one root (`(1+x)^(1/3)*(1-x+x^2)^(1/3)` uses `(x^3+1)^(1/3)`). Each answer is checked by differentiation where the integrand is real, and c·x^m·(a + b·x^n)^p that fits neither case of Chebyshev's theorem is proved non-elementary.

```console
$ ./polysolver integrate "x^(1/3)/(1+x)"
3 * x^(1/3) - ln(abs(1 + x^(1/3))) + 1/2 * ln(abs(1 - x^(1/3) + x^(2/3))) - sqrt(3) * atan((-1 + 2 * x^(1/3)) / sqrt(3))

$ ./polysolver integrate "x^5*(1+x^3)^(1/3)"
(1/7x^6 + 1/28x^3 - 3/28) * (x^3 + 1)^(1/3)

$ ./polysolver integrate "1/((2-x^2)*(x^2-1)^(1/4))"
-1/8 * sqrt(2) * ln(abs((x / ((x^2 - 1)^(1/4)) - sqrt(2)) / (x / ((x^2 - 1)^(1/4)) + sqrt(2)))) + 1/4 * sqrt(2) * atan(x / ((x^2 - 1)^(1/4)) / sqrt(2))

$ ./polysolver integrate "1/((1+x^2)^(1/3)*(9+x^2))"
1/12 * atan(1/3 * x) + 1/12 * atan(1/3 * (1 - (x^2 + 1)^(1/3))^2 / x) - 1/24 * sqrt(3) * ln(abs((x + sqrt(3) * (1 - (x^2 + 1)^(1/3))) / (x - sqrt(3) * (1 - (x^2 + 1)^(1/3)))))

$ ./polysolver integrate "1/(1+(x^3)^(2/3))"
atan(x)

$ ./polysolver integrate "(2-2*x-x^2)/((2+x^2)*sqrt(1+x^3))"
2 * atan((x + 1) / sqrt(x^3 + 1))

$ ./polysolver integrate "(1+x^3)^(1/3)"
no elementary antiderivative: the part (1 + x^3)^(1/3) (Chebyshev: x^m·(a + b·x^n)^p is elementary only when p, (m + 1)/n or (m + 1)/n + p is an integer)

$ ./polysolver integrate "sqrt(1+x+sqrt(x))"
(2/3x + 5/12 + 1/6 * sqrt(x)) * sqrt(x + 1 + sqrt(x)) - 3/8 * ln(abs(1 + 2 * sqrt(x) + 2 * sqrt(x + 1 + sqrt(x))))

$ ./polysolver integrate "x/(sqrt(1+x^2)*sqrt(1+sqrt(1+x^2)))"
2 * sqrt(1 + sqrt(1 + x^2))
```

Cube roots of even quadratics, k/((x² + c)·(a + b·x²)^(1/3)) with a > 0 and b·c = 9a or −3a, are elementary although no substitution reaches them (genus 1, poles at irrational points); they use four closed forms, scaled to the coefficients and checked like any answer (`1/((3-x^2)*(1+x^2)^(1/3))`).

Powers of a monomial are folded first: (c·x^m)^(p/q) is c^(p/q)·x^(m·p/q) when m is odd (both are real only for x > 0, where they agree) or when m·p/q is an even integer (`(x^6)^(1/3)` is x² everywhere). So `1/(1+(x^3)^(2/3))` gives `atan(x)`, valid for x > 0, where the integrand is real. Powers that equal |x|^r on the whole line, such as `(x^4)^(1/4)`, are left alone.

These are reported as not supported: other algebraic integrands (`1/((x+1)*(x^3+2)^(1/3))`, `x^(1/3)*sqrt(x+1)`), fractional powers together with exp, ln, sin or cos, fractional powers of constants (`2^(1/3)*x`), and definite integrals and `simplify`/`differentiate` of them.

### Inverse trig and hyperbolic functions

`asin`, `acos`, `atan`, `asinh`, `acosh` and `atanh` integrate when every one in the integrand is the same function of the same argument L = (a·x + b)/(c·x + d). The substitution u = asin(L) (and so on) gives x as a rational function of sin u and cos u (or e^u), and a root `sqrt(k·(1 - L^2))` becomes `sqrt(k)·cos(u)`; the trig or exp integrators do the rest, and sin u, cos u and u are put back. Answers are checked by differentiation, also where the integrand is real only through a branch cut, and a proof in u is one in x.

```console
$ ./polysolver integrate "x*asin(x)"
(1/2x^2 - 1/4) * asin(x) + 1/4x * sqrt(-x^2 + 1)

$ ./polysolver integrate "atan(x)"
x * atan(x) - 1/2 * ln(abs(x^2 + 1))

$ ./polysolver integrate "acosh(5x)^2"
x * acosh(5x)^2 - 2/5 * sqrt(25x^2 - 1) * acosh(5x) + 2x

$ ./polysolver integrate "atanh(1/(2x))"
(x + 1/2) * atanh(1 / (2x)) + 1/2 * ln(abs(2x - 1))

$ ./polysolver integrate "asin(x)/x"
no elementary antiderivative: the part (1/2x^2 - 1/2 - 1/2 * sqrt(-x^2 + 1)) / (x^3 - x) * asin(x) (Risch: its residues are not constants)
```

### Definite integrals of rational functions

The result is exact, with logs merged and arctangents combined in Q(√m), plus a decimal checked against adaptive quadrature. Poles in range and too-slow decay at infinity are reported.

```console
$ ./polysolver integrate "1/(x^2+1)" 0 1
1/4 * pi ~ 0.7853981634

$ ./polysolver integrate "1/(x^2+x+1)" 0 1
1/9 * sqrt(3) * pi ~ 0.6045997881

$ ./polysolver integrate "1/(x^4+1)" 0 1
1/4 * sqrt(2) * ln(1 + sqrt(2)) + 1/8 * sqrt(2) * pi ~ 0.8669729873

$ ./polysolver integrate "1/(x^4+1)" -inf inf
1/2 * sqrt(2) * pi ~ 2.221441469

$ ./polysolver integrate "x/(x^2+1)^2" 0 inf
1/2 ~ 0.5

$ ./polysolver integrate "1/x" -1 1
Error: the integrand has a pole in [a, b], so the integral diverges.

$ ./polysolver integrate "1/x" 1 inf
Error: the integral diverges at infinity (the denominator's degree must exceed the numerator's by 2 or more).
```

### Definite integrals with exp, sin and cos

Bounds may be rational multiples of π (`pi`, `pi/2`, `3pi/4`, `2pi`, `-pi`). sin and cos of rational multiples of π take exact values, and other constants stay symbolic (`exp(1)`). For `1/(2+cos(x))` over a full period, the jump of `atan(tan(x/2)/√3)` at π is corrected. Without an elementary antiderivative, the numeric value is given alone.

```console
$ ./polysolver integrate "x^2*sin(x)" 0 pi
pi^2 - 4 ~ 5.869604401

$ ./polysolver integrate "sin(x)^2" 0 pi
1/2 * pi ~ 1.570796327

$ ./polysolver integrate "exp(-x)*cos(x)" 0 inf
1/2 ~ 0.5

$ ./polysolver integrate "x*exp(-x)" 0 inf
1 ~ 1

$ ./polysolver integrate "exp(x)" 0 1
exp(1) - 1 ~ 1.718281828

$ ./polysolver integrate "1/(2+cos(x))" 0 2pi
2/3 * sqrt(3) * pi ~ 3.627598728

$ ./polysolver integrate "1/(1+exp(x))" 0 1
-ln(1 + exp(1)) + ln(2) + 1 ~ 0.379885493

$ ./polysolver integrate "1/(1+cos(x))" 0 pi
Error: the integrand has a pole in [a, b], so the integral diverges.

$ ./polysolver integrate "exp(-x^2)" -inf inf
~ 1.772453851 (no elementary antiderivative, so only the numeric value is given)
```

### Linear algebra

Matrices use bracket notation. Entries may be integers, fractions or decimals of any size, and all arithmetic is exact.

```console
$ ./polysolver solve_system "[[1,2],[3,4]]" "[5,11]"
x1 = 1, x2 = 2

$ ./polysolver solve_system "[[1,1,1],[1,2,3],[1,4,9]]" "[6,14,36]"
x1 = 1, x2 = 2, x3 = 3

$ ./polysolver solve_system "[[1,2],[2,4]]" "[3,6]"
Infinitely many solutions (rank = 1)

$ ./polysolver solve_system "[[1,2],[2,4]]" "[3,7]"
No solution (inconsistent system, rank = 1)

$ ./polysolver det "[[1,2],[3,4]]"
-2

$ ./polysolver det "[[1/2, 1/3], [1/4, 1/5]]"
1/60

$ ./polysolver inverse "[[2, 1, 1], [1, 3, 2], [1, 0, 0]]"
[[0, 0, 1]
 [-2, 1, 3]
 [3, -1, -5]]

$ ./polysolver inverse "[[1,2],[2,4]]"
Matrix is singular (no inverse).

$ ./polysolver rank "[[1,2,3],[4,5,6],[7,8,9]]"
2

$ ./polysolver rref "[[2,4,-2,2],[4,9,-3,8],[-2,-3,7,10]]"
[[1, 0, 0, -1]
 [0, 1, 0, 2]
 [0, 0, 1, 2]]
```

### Gröbner bases

`groebner` takes polynomials separated by commas and gives their reduced Gröbner basis. Every letter is a variable, ordered `x` first, then `a` to `z` (`e` and `i` are reserved), and the order is lex unless `--order grlex` or `--order grevlex` says otherwise. Each basis polynomial is printed primitive over the integers, with a positive leading coefficient and its terms in the chosen order. In lex, the last polynomials involve only the last variables, which is the triangular form solving starts from. A system with no common solution gives `[1]`.

```console
$ ./polysolver groebner "x^2 + y^2 - 1, x - y"
[x - y, 2*y^2 - 1]

$ ./polysolver groebner "x+y+z, x*y+y*z+z*x, x*y*z-1"
[x + y + z, y^2 + y*z + z^2, z^3 - 1]

$ ./polysolver groebner "x^3 - 2*x*y, x^2*y - 2*y^2 + x" --order grlex
[x^2, x*y, 2*y^2 - x]
```

### Limits and series

`series` expands an expression in `x` at a point, 0 by default: a number, a rational multiple of `pi`, `inf` or `-inf`. It gives the terms up to an order (6 by default) and the O-term. Coefficients are exact, with constants such as `exp(1)`, `ln(2)` and `pi`. Fractional exponents (Puiseux) appear where roots need them; they hold for x above the point. At `inf` the series is in powers of 1/x.

```console
$ ./polysolver series "sin(x)" 0 8
x - 1/6*x^3 + 1/120*x^5 - 1/5040*x^7 + O(x^8)

$ ./polysolver series "exp(x)" 1 3
exp(1) + exp(1)*(x - 1) + 1/2 * exp(1)*(x - 1)^2 + O((x - 1)^3)

$ ./polysolver series "atan(x)" inf 4
1/2 * pi - 1/x + 1/(3*x^3) + O(1/x^4)

$ ./polysolver series "sqrt(x)*sin(x)" 0 4
x^(3/2) - 1/6*x^(7/2) + O(x^4)
```

`limit` reads the limit off the leading term of the series. It looks at both sides unless `left` or `right` is given, and at `inf` or `-inf` there is only one. When the sides differ, that is a proof that the limit does not exist. A side where the function is not real (`sqrt(x)` left of 0) is reported as such.

```console
$ ./polysolver limit "(sin(x)-x)/x^3" 0
-1/6

$ ./polysolver limit "(1+1/x)^x" inf
exp(1)

$ ./polysolver limit "(2^x-1)/x" 0
ln(2)

$ ./polysolver limit "1/x" 0
no limit: -inf from the left, inf from the right

$ ./polysolver limit "sqrt(x)" 0
0 (from the right; not real on the left)
```

When the series refuse, because of an essential singularity such as exp(1/x) at 0 or a logarithmic term such as x·ln(x), the limit goes through Gruntz's algorithm. It finds the most rapidly varying exponentials, rewrites them in one ω → 0, and reads the limit off the leading term in ω. That term's coefficient may involve slower functions, whose limits and signs are found one level down.

```console
$ ./polysolver limit "exp(x)/x^5" inf
inf

$ ./polysolver limit "x^x" 0 right
1

$ ./polysolver limit "exp(exp(x+exp(-x)))/exp(exp(x))" inf
exp(1)

$ ./polysolver limit "(x^(-x - 1)*(x^(x + 1) + (x + 1)^x))^x" inf
exp(exp(1))

$ ./polysolver limit "(3^x + 5^x)^(1/x)" inf
5
```

When the growth rates have an irrational ratio, as with 3^x and 5^x (ln 3/ln 5), the series in ω has irrational exponents. They are kept exact and ordered by exact signs.

The coefficients' constants (exp of rationals, π, logarithms of primes, and tangents of half angles) are treated as algebraically independent, as other computer algebra systems do. Their signs come from exact rational bounds, never from floating point. `ln(u)` means ln|u|, as everywhere here. Gruntz's algorithm first proves by its sign that a coefficient is nonzero, before reading a limit from it, dividing by it, or taking its ln or a root. So a function that is secretly zero, such as sqrt(x)^2 − x, is refused, never given a wrong limit.

Refused for now, with the reason:
- sin or cos of an argument tending to infinity (`sin(x)/x` at `inf`), where the function oscillates;
- a negative base with x in the exponent (`(-2)^x`), which is not real;
- parameters;
- constants outside the field (`sqrt(2)`).

### Polynomial systems

`solve` with a list of polynomials (a comma at the top level, or any letter other than `x`) solves the system they set to zero, over the complex numbers. Every letter is a variable, ordered as for `groebner`. Each solution is printed on its own line. A rational point or a point in Q(√m) is exact, with complex ones written with `i`. The other solutions come as `y = h(x), where q(x) = 0`, where q is irreducible over Q, followed by the decimals of its real roots and a count of the non-real ones. Each such component is certified exactly: every equation vanishes modulo q, and the degrees add up to the number of solutions.

```console
$ ./polysolver solve "x^2 + y^2 - 1, x - y"
x = -1/2*sqrt(2), y = -1/2*sqrt(2)
x = 1/2*sqrt(2), y = 1/2*sqrt(2)

$ ./polysolver solve "x+y+z, x*y+y*z+z*x, x*y*z-1"
x = -1/2 + 1/2*sqrt(3)*i, y = -1/2 - 1/2*sqrt(3)*i, z = 1
x = -1/2 - 1/2*sqrt(3)*i, y = -1/2 + 1/2*sqrt(3)*i, z = 1
x = -1/2 + 1/2*sqrt(3)*i, y = 1, z = -1/2 - 1/2*sqrt(3)*i
x = -1/2 - 1/2*sqrt(3)*i, y = 1, z = -1/2 + 1/2*sqrt(3)*i
x = 1, y = -1/2 + 1/2*sqrt(3)*i, z = -1/2 - 1/2*sqrt(3)*i
x = 1, y = -1/2 - 1/2*sqrt(3)*i, z = -1/2 + 1/2*sqrt(3)*i

$ ./polysolver solve "x^2+y^2-1, x^2-y"
y = x^2, where x^4 + x^2 - 1 = 0
  x ~ -0.7861513777, y ~ 0.6180339887
  x ~ 0.7861513777, y ~ 0.6180339887
  (2 non-real solutions)

$ ./polysolver solve "x*y - 1, x"
no solutions
```

Each distinct solution is listed once: multiplicities are dropped (`x^2, x*y, y^2` gives `x = 0, y = 0`). A system with infinitely many solutions (`x*y`) is refused with that reason, as is one with more than 256 solutions.

### Very large (and very small) numbers

Nothing is limited by machine precision: 20- and 40-digit numbers factor and solve exactly, a determinant of `1e300` against `1e-300` is exactly 0, and `2` vs `4.0000000000000000000000001` is a genuine rank difference. Roots near zero are refined to relative precision and printed in scientific form.

```console
$ ./polysolver simplify "(2x + 0.000000000000000000001)^2"
4x^2 + 1/250000000000000000000x + 1/1000000000000000000000000000000000000000000

$ ./polysolver factor "(x - 98765432109876543210)^2*(x+1)"
(x + 1)(x - 98765432109876543210)^2

$ ./polysolver factor "x^128 - 1"
(x + 1)(x - 1)(x^2 + 1)(x^4 + 1)(x^8 + 1)(x^16 + 1)(x^32 + 1)(x^64 + 1)

$ ./polysolver solve "(x - 12345678901234567890/7)(x + 1)"
x = -1, x = 12345678901234567890/7

$ ./polysolver solve "x^2 - 100000000000000000000000000000000000000001"
x = -sqrt(100000000000000000000000000000000000000001) ~ -316227766016837933199.8893544432, x = sqrt(100000000000000000000000000000000000000001) ~ 316227766016837933199.8893544432

$ ./polysolver solve "x^3 - 1000000000000000000000000000000x + 1"
x ~ -1000000000000000.0000000000, x ~ 1.000000000e-30, x ~ 999999999999999.9999999999

$ ./polysolver integrate "123456789012345678901234567890*x^2*exp(98765x)"
(24691357802469135780246913578/19753x^2 - 49382715604938271560493827156/1950905045x + 49382715604938271560493827156/192681136769425) * exp(98765x)

$ ./polysolver integrate "x^99999" 0 1
1/100000 ~ 1e-05

$ ./polysolver integrate "1/(x^2+1)" 0 "1e40"
atan(10000000000000000000000000000000000000000) ~ 1.570796327

$ ./polysolver integrate "1/(x^2+1e-300)" 0 1
1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000 * atan(1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000) ~ 1.570796327e+150

$ ./polysolver integrate "x^2" 0 "1e200"
1000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000/3 (beyond double precision, so not compared with quadrature)

$ ./polysolver det "[[1e300, 1], [1, 1e-300]]"
0

$ ./polysolver det "[[123456789012345678901, 2], [3, 4]]"
493827156049382715598

$ ./polysolver rank "[[1,2],[2,4.0000000000000000000000001]]"
2
```

## Using the C library

After `make install` (or `cmake --install`), include `polysolver.h` and link with pkg-config or CMake:

```bash
cc my_prog.c $(pkg-config --cflags --libs polysolver)                 # the shared library
cc my_prog.c $(pkg-config --cflags polysolver) /usr/local/lib/libpolysolver.a $(pkg-config --libs gmp) -lm   # static
```

```cmake
find_package(polysolver 0.1 REQUIRED)
target_link_libraries(my_prog PRIVATE polysolver::polysolver)
```

Conventions that hold everywhere:

- **Names.** Everything public is prefixed `ps_` (`PS_` for macros and enum constants): `ps_parse`, `ps_integrate`, `ps_poly_gcd`, `ps_expr_free`, `PS_RISCH_OK`. The libraries define nothing else a program could collide with: the static one has only `ps_` and internal `psi_` symbols, and the shared one exports only `ps_`. `PS_VERSION` and `ps_version()` give the version.
- **Ownership.** Every function returns new allocations, which the caller frees. The `ps_expr_` constructors (`ps_expr_add`, `ps_expr_from_poly`, ...) take ownership of their arguments, so a tree is freed once at its root; every other function leaves its inputs alone. Free results with `ps_expr_free`, `ps_poly_free`, `ps_factorization_free`, `ps_solutions_free`, `ps_matrix_free`, `ps_definite_free`, and so on; strings from `*_to_string` with `free`.
- **Rationals.** `ps_rational` wraps `mpq_t`. Call `ps_rat_init` before use and `ps_rat_clear` after. The arithmetic functions write into an initialized result (`ps_rat_add(&r, &a, &b)`), and `r->val` is the raw `mpq_t` when you need GMP directly.
- **Never partial.** An operation that cannot finish returns `NULL` (or an error status) with a reason. It never returns a silently incomplete result.
- **One variable.** Expressions are in `x`.

Each program below is a complete file in [`examples/`](examples/); `make examples` builds and runs them all, and the output shown is theirs.

### Exact rationals

```c
// examples/rationals.c
// Exact rationals: literals are parsed exactly (0.1 is 1/10), and nothing is rounded.
#include "polysolver.h"
#include <stdio.h>
#include <stdlib.h>

static void show(const char* label, const ps_rational* r) {
    char* s = ps_rat_to_string(r);
    printf("%-22s %s\n", label, s);
    free(s);
}

int main(void) {
    ps_rational a, b, sum, big;
    ps_rat_init(&a); ps_rat_init(&b); ps_rat_init(&sum); ps_rat_init(&big);
    ps_rat_parse(&a, "0.1");                  // exactly 1/10
    ps_rat_set_si(&b, 1, 3);
    ps_rat_add(&sum, &a, &b);
    show("0.1 + 1/3 =", &sum);                     // 13/30
    ps_rat_parse(&big, "2.5e30");
    ps_rat_mul(&big, &big, &big);
    show("(2.5e30)^2 =", &big);                    // every digit kept
    char* dec = ps_rat_to_decimal(&b, 20);
    printf("%-22s %s\n", "1/3 to 20 places:", dec);
    free(dec);
    ps_rat_clear(&a); ps_rat_clear(&b); ps_rat_clear(&sum); ps_rat_clear(&big);
    return 0;
}
```

Output:

```text
0.1 + 1/3 =            13/30
(2.5e30)^2 =           6250000000000000000000000000000000000000000000000000000000000
1/3 to 20 places:      0.33333333333333333333
```

### Polynomials: arithmetic, gcd, Bezout, calculus

`ps_poly` is a sparse list of terms with `ps_rational` coefficients. Build one from text with `ps_parse` plus `ps_canonicalize`, or term by term with `ps_poly_add_term`.

```c
// examples/polynomials.c
// Polynomials over Q: build from text or term by term, then arithmetic, gcd and calculus.
#include "polysolver.h"
#include <stdio.h>
#include <stdlib.h>

// text -> polynomial (NULL if the text is not a polynomial)
static ps_poly* poly_of(const char* text) {
    ps_expr* raw = ps_parse(text);
    ps_expr* e = raw ? ps_canonicalize(raw) : NULL;
    ps_poly* p = ps_expr_poly(e) ? ps_poly_copy(ps_expr_poly(e)) : NULL;
    ps_expr_free(raw); ps_expr_free(e);
    return p;
}

static void show(const char* label, const ps_poly* p) {
    char* s = ps_poly_to_string(p);
    printf("%-16s %s\n", label, s);
    free(s);
}

int main(void) {
    ps_poly* a = poly_of("(x - 1)^2 * (x + 2)");
    ps_poly* b = ps_poly_new();          // x^2 - 1, term by term
    ps_rational one = ps_rat_from_int(1), minus_one = ps_rat_from_int(-1);
    ps_poly_add_term(b, &one, 2);
    ps_poly_add_term(b, &minus_one, 0);

    show("a =", a);
    show("b =", b);
    ps_poly* prod = ps_poly_mul(a, b);
    show("a * b =", prod);
    ps_divmod_result qr = ps_poly_divmod(a, b);
    show("a div b =", qr.quotient);
    show("a mod b =", qr.remainder);
    ps_poly* g = ps_poly_gcd(a, b);
    show("gcd(a, b) =", g);
    ps_bezout bz = ps_poly_xgcd(a, b);               // s·a + t·b = gcd
    show("Bezout s =", bz.s);
    show("Bezout t =", bz.t);
    ps_poly* da = ps_poly_derivative(a);
    show("a' =", da);

    ps_rational x0, v;                                // exact evaluation at x = 1/2
    ps_rat_init(&x0); ps_rat_init(&v);
    ps_rat_set_si(&x0, 1, 2);
    ps_poly_eval(&v, a, &x0);
    char* vs = ps_rat_to_string(&v);
    printf("%-16s %s\n", "a(1/2) =", vs);
    free(vs);

    ps_rat_clear(&one); ps_rat_clear(&minus_one); ps_rat_clear(&x0); ps_rat_clear(&v);
    ps_bezout_free(&bz);
    ps_poly_free(a); ps_poly_free(b); ps_poly_free(prod); ps_poly_free(g); ps_poly_free(da);
    ps_poly_free(qr.quotient); ps_poly_free(qr.remainder);
    return 0;
}
```

Output:

```text
a =              x^3 - 3x + 2
b =              x^2 - 1
a * b =          x^5 - 4x^3 + 2x^2 + 3x - 2
a div b =        x
a mod b =        -2x + 2
gcd(a, b) =      x - 1
Bezout s =       -1/2
Bezout t =       1/2x
a' =             3x^2 - 3
a(1/2) =         5/8
```

### Factoring, solving and certified roots

`ps_factorize` gives `poly == content · Π factors[i]^multiplicities[i]`. `ps_solve` collects the exact and certified roots. `ps_real_roots` and `ps_root_refine` give intervals with exact rational endpoints, each proved to hold exactly one root, refined as far as you ask.

```c
// examples/factor_solve.c
// Factoring over Q, and solving: exact roots where they exist, certified intervals elsewhere.
#include "polysolver.h"
#include <stdio.h>
#include <stdlib.h>

static ps_poly* poly_of(const char* text) {
    ps_expr* raw = ps_parse(text);
    ps_expr* e = raw ? ps_canonicalize(raw) : NULL;
    ps_poly* p = ps_expr_poly(e) ? ps_poly_copy(ps_expr_poly(e)) : NULL;
    ps_expr_free(raw); ps_expr_free(e);
    return p;
}

int main(void) {
    ps_poly* p = poly_of("2x^6 - 2x^4 + 8x^2 - 8");
    ps_factorization* f = ps_factorize(p);               // p == content · Π factors^mult
    char* fs = ps_factorization_to_string(f);
    printf("factor: %s\n", fs);
    free(fs);
    for (int i = 0; i < f->count; i++) {
        char* s = ps_poly_to_string(f->factors[i]);
        printf("  factor %d: %s (multiplicity %d)\n", i + 1, s, f->multiplicities[i]);
        free(s);
    }

    ps_solutions* sol = ps_solve(p);
    char* ss = ps_solutions_to_string(sol);
    printf("solve:  %s\n", ss);
    free(ss);

    ps_poly* q = poly_of("x^5 - 3x + 1");     // no radicals: certified real-root intervals
    ps_root_list L = ps_real_roots(q);
    ps_rational w;
    ps_rat_init(&w);
    ps_rat_set_si(&w, 1, 1000000);
    for (int i = 0; i < L.count; i++) {
        ps_root_refine(&L.items[i], q, &w);          // shrink to width 1e-6, exactly
        char *lo = ps_rat_to_decimal(&L.items[i].lo, 8), *hi = ps_rat_to_decimal(&L.items[i].hi, 8);
        printf("  root of x^5 - 3x + 1 in (%s, %s)\n", lo, hi);
        free(lo); free(hi);
    }
    ps_rat_clear(&w);
    ps_root_list_free(&L);
    ps_solutions_free(sol); ps_factorization_free(f);
    ps_poly_free(p); ps_poly_free(q);
    return 0;
}
```

Output:

```text
factor: 2(x + 1)(x - 1)(x^2 - 2x + 2)(x^2 + 2x + 2)
  factor 1: x + 1 (multiplicity 1)
  factor 2: x - 1 (multiplicity 1)
  factor 3: x^2 - 2x + 2 (multiplicity 1)
  factor 4: x^2 + 2x + 2 (multiplicity 1)
solve:  x = -1, x = 1, x = 1 +/- i, x = -1 +/- i
  root of x^5 - 3x + 1 in (-1.38879203, -1.38879108)
  root of x^5 - 3x + 1 in (0.33473396, 0.33473491)
  root of x^5 - 3x + 1 in (1.21464729, 1.21464824)
```

### Building and evaluating expressions

Constructors (`ps_expr_add`, `ps_expr_pow`, `ps_expr_var`, ...) take ownership of their arguments. `ps_simplify`, `ps_differentiate` and `ps_integrate` do not; they return new trees.

```c
// examples/expressions.c
// Building expressions in code instead of parsing text, then simplifying, differentiating
// and evaluating them.
#include "polysolver.h"
#include <stdio.h>
#include <stdlib.h>

static void show(const char* label, const ps_expr* e) {
    char* s = ps_expr_to_string(e);
    printf("%-14s %s\n", label, s);
    free(s);
}

int main(void) {
    // f = (x^2 - 1)/(x - 1) + 1/x, built from constructors (each takes its arguments)
    ps_expr* x2 = ps_expr_pow(ps_expr_var("x"), ps_expr_int(2));
    ps_expr* f = ps_expr_add(ps_expr_div(ps_expr_sub(x2, ps_expr_int(1)), ps_expr_sub(ps_expr_var("x"), ps_expr_int(1))),
                         ps_expr_div(ps_expr_int(1), ps_expr_var("x")));
    show("f =", f);
    ps_expr* s = ps_simplify(f);                         // a reduced rational function
    show("simplified:", s);
    ps_expr* d = ps_differentiate(f, "x");
    show("f' =", d);
    bool ok = true;
    printf("%-14s %.12g\n", "f(2.5) =", ps_expr_eval(f, 2.5, &ok));

    // with exp: canonical Laurent form in exp(x) through ps_simplify_exp
    const char* why = NULL;
    ps_expr* g = ps_parse("(exp(2x) - 1)/(exp(x) - 1)");
    ps_expr* gs = ps_simplify_exp(g, &why);
    show("simplify_exp:", gs);
    ps_expr_free(f); ps_expr_free(s); ps_expr_free(d); ps_expr_free(g); ps_expr_free(gs);
    return 0;
}
```

Output:

```text
f =            (x^2 - 1) / (x - 1) + 1 / x
simplified:    (x^2 + x + 1) / (x)
f' =           (x^2 - 1) / (x^2)
f(2.5) =       3.9
simplify_exp:  1 + exp(x)
```

### Indefinite integrals

- **`ps_integrate(f, "x")`** handles rational functions. It returns `NULL` on failure, with the reason in `ps_integrate_error()`.
- **`ps_integrate_exp(f)`** handles anything with exp, ln, sin, cos or tan. Its `ps_risch_result` has one of three statuses:
  - `PS_RISCH_OK` with the antiderivative;
  - `PS_RISCH_NONELEMENTARY` with the part that has no elementary integral (a proof);
  - `PS_RISCH_UNSUPPORTED` with a reason.
- **`ps_integrate_rootsum`** works like `ps_integrate` but always keeps a `RootSum` instead of rewriting it in radicals.
- **`ps_integrate_sqrt(f)`** handles square roots of polynomials of degree 2 or less (several radicands when each product of them that occurs has degree 2 or less), and binomial radicands of any degree. It returns `PS_RISCH_OK` with the antiderivative, `PS_RISCH_NONELEMENTARY` with the part that has none when Chebyshev's theorem proves it (binomials), or `PS_RISCH_UNSUPPORTED` with a reason. `ps_differentiate_sqrt` and `ps_simplify_sqrt` work for any polynomial radicand, and `ps_integrate_definite_sqrt(f, &bounds)` gives definite integrals with a square root (rational or infinite bounds) in a `ps_definite_result`.

```c
// examples/integrate.c
// Indefinite integrals: rational functions (ps_integrate), exp/ln/sin/cos (ps_integrate_exp, the
// Risch algorithm, which also proves when no elementary antiderivative exists), and square roots
// (ps_integrate_sqrt: quadratics, and binomials by Chebyshev's theorem).
#include "polysolver.h"
#include <stdio.h>
#include <stdlib.h>

static void rational(const char* text) {
    ps_expr* f = ps_parse(text);
    ps_expr* F = ps_integrate(f, "x");                    // NULL with ps_integrate_error() on failure
    char* s = F ? ps_expr_to_string(F) : NULL;
    printf("∫ %-22s = %s\n", text, s ? s : ps_integrate_error());
    free(s); ps_expr_free(F); ps_expr_free(f);
}

// an answer, a proof (the part with no elementary antiderivative), or the reason it is unsupported
static void show(const char* text, ps_risch_result r) {
    char* s = r.result ? ps_expr_to_string(r.result) : NULL;
    if (r.status == PS_RISCH_OK) printf("∫ %-22s = %s\n", text, s);
    else if (r.status == PS_RISCH_NONELEMENTARY) printf("∫ %-22s : no elementary antiderivative (the part %s)\n", text, s);
    else printf("∫ %-22s : unsupported (%s)\n", text, r.reason);
    free(s); ps_expr_free(r.result);
}

static void risch(const char* text) {
    ps_expr* f = ps_parse(text);
    show(text, ps_integrate_exp(f));
    ps_expr_free(f);
}

int main(void) {
    rational("1/((x-1)(x^2+1))");
    rational("x/(x^4+1)");
    rational("1/(x^3-2)");                        // radicals: the roots of x^3 - 2 are known
    rational("1/(x^5+x+3)");                      // no radicals exist: an exact RootSum
    risch("x^2*exp(3x)");
    risch("x^2*ln(x)^3");
    risch("exp(x)/(1+exp(2x))");
    risch("x*exp(x)*sin(x)");
    risch("1/(2+cos(x))");
    risch("exp(x)/(exp(3x)+2)");                  // cubic residues: a RootSum over exp
    risch("exp(x^2)");                            // proved non-elementary
    risch("ln(x)/(x+1)");

    const char* roots[] = { "sqrt(x^2+1)", "1/sqrt(1-x^2)", "x/sqrt(x+1)", "x^2/sqrt(x^3+1)", "1/sqrt(x^3+1)" };
    for (size_t i = 0; i < 5; i++) {              // ps_integrate_sqrt: a proof only by Chebyshev's theorem
        ps_expr* f = ps_parse(roots[i]);
        show(roots[i], ps_integrate_sqrt(f));
        ps_expr_free(f);
    }

    const char* why = NULL;                       // ps_differentiate_exp: the same expressions
    ps_expr* g = ps_parse("x*exp(x)*sin(x)");
    ps_expr* dg = ps_differentiate_exp(g, &why);
    char* s = ps_expr_to_string(dg);
    printf("d/dx x*exp(x)*sin(x) = %s\n", s);
    free(s); ps_expr_free(dg); ps_expr_free(g);
    return 0;
}
```

Output:

```text
∫ 1/((x-1)(x^2+1))       = 1/2 * ln(abs(x - 1)) - 1/4 * ln(abs(x^2 + 1)) - 1/2 * atan(x)
∫ x/(x^4+1)              = 1/2 * atan(x^2)
∫ 1/(x^3-2)              = 1/6 * 2^(1/3) * ln(abs(x - 2^(1/3))) - 1/12 * 2^(1/3) * ln(abs(x^2 + 2^(1/3) * x + 2^(2/3))) - 1/6 * 2^(1/3) * sqrt(3) * atan(1/3 * 2^(2/3) * sqrt(3) * x + 1/3 * sqrt(3))
∫ 1/(x^5+x+3)            = RootSum(253381t^5 - 160t^3 - 80t^2 - 15t - 1, t -> t * ln(x + (-16216384/16875t^4 + 4054096/16875t^3 - 111476/1875t^2 + 255941/16875t + 256/16875)))
∫ x^2*exp(3x)            = (1/3x^2 - 2/9x + 2/27) * exp(3x)
∫ x^2*ln(x)^3            = 1/3x^3 * ln(abs(x))^3 - 1/3x^3 * ln(abs(x))^2 + 2/9x^3 * ln(abs(x)) - 2/27x^3
∫ exp(x)/(1+exp(2x))     = atan(exp(x))
∫ x*exp(x)*sin(x)        = 1/2x * exp(x) * sin(x) + (-1/2x + 1/2) * exp(x) * cos(x)
∫ 1/(2+cos(x))           = 2/3 * sqrt(3) * atan(1/3 * sqrt(3) * tan(1/2x))
∫ exp(x)/(exp(3x)+2)     = RootSum(108t^3 - 1, t -> t * ln(exp(x) + 6 * t))
∫ exp(x^2)               : no elementary antiderivative (the part exp(x^2))
∫ ln(x)/(x+1)            : no elementary antiderivative (the part ln(abs(x)) / (x + 1))
∫ sqrt(x^2+1)            = 1/2x * sqrt(x^2 + 1) + 1/2 * ln(abs(x + sqrt(x^2 + 1)))
∫ 1/sqrt(1-x^2)          = -2 * atan((-1 + sqrt(-x^2 + 1)) / x)
∫ x/sqrt(x+1)            = (2/3x - 4/3) * sqrt(x + 1)
d/dx x*exp(x)*sin(x) = (x + 1) * exp(x) * sin(x) + x * exp(x) * cos(x)
```

### Definite integrals

`ps_integrate_definite` returns the exact value (or `NULL` with a `note` when only the number exists), the quadrature value `approx`, or an `error` (a pole, divergence). Bounds come from `ps_parse_endpoint`, which reads `1/2`, `pi/4`, `inf` and `-inf`.

```c
// examples/definite.c
// Definite integrals: exact values (constants folded) checked against quadrature at run time.
#include "polysolver.h"
#include <stdio.h>
#include <stdlib.h>

static void definite(const char* text, const char* a_text, const char* b_text) {
    ps_rational a, b;
    ps_rat_init(&a); ps_rat_init(&b);
    ps_bounds ab = { { &a, 0, false }, { &b, 0, false } };
    ps_expr* f = ps_parse_integrand(text);
    ps_parse_endpoint(&a, &ab.a, a_text);            // "1/2", "pi/4", "inf", "-inf"
    ps_parse_endpoint(&b, &ab.b, b_text);
    ps_definite_result r = ps_integrate_definite(f, &ab);
    printf("∫ %-15s on [%s, %s]: ", text, a_text, b_text);
    if (r.error) printf("error: %s\n", r.error);
    else if (r.exact) { char* s = ps_expr_to_string(r.exact); printf("= %s ~ %.12g\n", s, r.approx); free(s); }
    else printf("~ %.12g (%s)\n", r.approx, r.note);
    ps_definite_free(&r);
    ps_expr_free(f);
    ps_rat_clear(&a); ps_rat_clear(&b);
}

int main(void) {
    definite("1/(x^2+x+1)", "0", "1");
    definite("1/(x^4+1)", "-inf", "inf");
    definite("x^2*sin(x)", "0", "pi");
    definite("exp(-x)*cos(x)", "0", "inf");
    definite("1/(2+cos(x))", "0", "2pi");          // the jump of atan(tan(x/2)/√3) is corrected
    definite("exp(-x^2)", "-inf", "inf");          // no elementary antiderivative: the number
    definite("1/x", "-1", "1");                    // a pole in range
    return 0;
}
```

Output:

```text
∫ 1/(x^2+x+1)     on [0, 1]: = 1/9 * sqrt(3) * pi ~ 0.604599788078
∫ 1/(x^4+1)       on [-inf, inf]: = 1/2 * sqrt(2) * pi ~ 2.22144146908
∫ x^2*sin(x)      on [0, pi]: = pi^2 - 4 ~ 5.86960440109
∫ exp(-x)*cos(x)  on [0, inf]: = 1/2 ~ 0.499999999999
∫ 1/(2+cos(x))    on [0, 2pi]: = 2/3 * sqrt(3) * pi ~ 3.62759872847
∫ exp(-x^2)       on [-inf, inf]: ~ 1.77245385091 (no elementary antiderivative, so only the numeric value is given)
∫ 1/x             on [-1, 1]: error: the integrand has a pole in [a, b], so the integral diverges
```

### Integrals with parameters

`ps_integrate_cases` integrates a rational function in `x` and parameters. It returns every answer with the condition it holds under: the sign cases, the conditions such as `a != 0`, and the special values such as `a = 0`. `ps_integrate` returns one expression, so it refuses parameters.

```c
// examples/parameters.c
#include "polysolver.h"
#include <stdio.h>
#include <stdlib.h>

static void cases(const char* text, const char* assumptions) {
    const char* reason = NULL;
    ps_expr* f = ps_parse(text);
    ps_cases* c = ps_integrate_cases(f, assumptions, &reason);
    printf("∫ %s%s%s:\n", text, assumptions ? " assuming " : "", assumptions ? assumptions : "");
    if (!c) printf("  not integrated: %s\n", reason);
    for (int i = 0; c && i < ps_cases_count(c); i++) {
        char* s = ps_expr_to_string(ps_cases_answer(c, i));
        const char* when = ps_cases_condition(c, i);
        printf("  %s%s%s\n", s, *when ? "   when " : "", when);
        free(s);
    }
    ps_cases_free(c);
    ps_expr_free(f);
}

int main(void) {
    cases("1/(a*x+b)", NULL);
    cases("1/(x^2+a)", NULL);
    cases("1/(x^2+a)", "a > 0");
    cases("1/(x^3+a)", NULL);                       // a cubic with a parameter: not split without factoring
    return 0;
}
```

Output:

```text
∫ 1/(a*x+b):
  ln(abs(a*x + b)) / a   when a != 0
  x / b   when a = 0 and b != 0
∫ 1/(x^2+a):
  atan(x / sqrt(a)) / sqrt(a)   when a > 0
  ln(abs((x - sqrt(-a)) / (x + sqrt(-a)))) / (2 * sqrt(-a))   when a < 0
  -1 / x   when a = 0
∫ 1/(x^2+a) assuming a > 0:
  atan(x / sqrt(a)) / sqrt(a)
∫ 1/(x^3+a):
  not integrated: the denominator has a factor of degree 3 or more in x that the input does not split (factoring over the parameters is not supported yet)
```

### Linear algebra

`PS_MAT_AT(m, r, c)` is the `ps_rational` at row r, column c. `ps_linsys_solve` reports `PS_LINSYS_UNIQUE`, `PS_LINSYS_INCONSISTENT` or `PS_LINSYS_INFINITE` along with the rank.

```c
// examples/linear.c
// Exact linear algebra: matrices of rationals, parsed from bracket notation or filled directly.
#include "polysolver.h"
#include <stdio.h>
#include <stdlib.h>

static void show(const char* label, char* s) {
    printf("%-10s %s\n", label, s);
    free(s);
}

int main(void) {
    ps_matrix* H = ps_matrix_new(3, 3);              // the Hilbert matrix 1/(i + j + 1)
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) ps_rat_set_si(&PS_MAT_AT(H, i, j), 1, i + j + 1);
    show("H =", ps_matrix_to_string(H));
    ps_rational d;
    ps_rat_init(&d);
    ps_matrix_det(&d, H);
    show("det H =", ps_rat_to_string(&d));
    ps_matrix* Hi = ps_matrix_inverse(H);
    show("H^-1 =", ps_matrix_to_string(Hi));

    ps_matrix* A = ps_matrix_parse("[[1, 2, 3], [4, 5, 6], [7, 8, 10]]");
    ps_vector* b = ps_vector_parse("[1, 0.5, 1/3]");
    ps_linsys_result* x = ps_linsys_solve(A, b);
    show("A x = b:", ps_linsys_to_string(x));
    ps_matrix* S = ps_matrix_parse("[[1, 2, 3], [2, 4, 6], [1, 0, 1]]");
    printf("%-10s %d\n", "rank S =", ps_matrix_rank(S));
    ps_matrix* R = ps_matrix_rref(S);
    show("rref S =", ps_matrix_to_string(R));

    ps_rat_clear(&d);
    ps_matrix_free(H); ps_matrix_free(Hi); ps_matrix_free(A); ps_matrix_free(S); ps_matrix_free(R);
    ps_vector_free(b); ps_linsys_free(x);
    return 0;
}
```

Output:

```text
H =        [[1, 1/2, 1/3]
 [1/2, 1/3, 1/4]
 [1/3, 1/4, 1/5]]
det H =    1/2160
H^-1 =     [[9, -36, 30]
 [-36, 192, -180]
 [30, -180, 180]]
A x = b:   x1 = -1, x2 = 1/2, x3 = 1/3
rank S =   2
rref S =   [[1, 0, 1]
 [0, 1, 1]
 [0, 0, 0]]
```

### Big numbers

```c
// examples/big_numbers.c
// Big numbers: every coefficient is an arbitrary-precision GMP rational, so nothing overflows
// or rounds, in factoring, roots, integrals or matrices.
#include "polysolver.h"
#include <stdio.h>
#include <stdlib.h>

static ps_expr* simplified(const char* text) {
    ps_expr* raw = ps_parse(text);
    ps_expr* e = ps_canonicalize(raw);
    ps_expr_free(raw);
    return e;
}

int main(void) {
    // (x - 10^30)(x + 2^100): both roots come back exactly
    ps_expr* p = simplified("(x - 1000000000000000000000000000000)(x + 1267650600228229401496703205376)");
    char* ps = ps_expr_to_string(p);
    printf("p        = %s\n", ps);
    ps_factorization* f = ps_factorize(ps_expr_poly(p));
    char* fs = ps_factorization_to_string(f);
    printf("factor p = %s\n", fs);
    ps_solutions* sol = ps_solve(ps_expr_poly(p));
    char* ss = ps_solutions_to_string(sol);
    printf("solve p  = %s\n", ss);

    ps_expr* q = simplified("(x + 1)^60");           // binomial coefficients up to C(60, 30)
    char* qs = ps_expr_to_string(q);
    printf("(x+1)^60 = %.120s...\n", qs);

    ps_expr* r = ps_parse("1/(x^2 + 123456789012345678901234567890)");
    ps_expr* R = ps_integrate(r, "x");
    char* Rs = ps_expr_to_string(R);
    printf("∫ 1/(x^2 + 123456789012345678901234567890) = %s\n", Rs);

    ps_matrix* m = ps_matrix_parse("[[1e40, 3], [7, 1/99999999999999999999]]");
    ps_rational d;
    ps_rat_init(&d);
    ps_matrix_det(&d, m);
    char* ds = ps_rat_to_string(&d);
    printf("det      = %s\n", ds);

    free(ps); free(fs); free(ss); free(qs); free(Rs); free(ds);
    ps_rat_clear(&d);
    ps_matrix_free(m);
    ps_factorization_free(f); ps_solutions_free(sol);
    ps_expr_free(p); ps_expr_free(q); ps_expr_free(r); ps_expr_free(R);
    return 0;
}
```

Output:

```text
p        = x^2 + 267650600228229401496703205376x - 1267650600228229401496703205376000000000000000000000000000000
factor p = (x + 1267650600228229401496703205376)(x - 1000000000000000000000000000000)
solve p  = x = -1267650600228229401496703205376, x = 1000000000000000000000000000000
(x+1)^60 = x^60 + 60x^59 + 1770x^58 + 34220x^57 + 487635x^56 + 5461512x^55 + 50063860x^54 + 386206920x^53 + 2558620845x^52 + 147831...
∫ 1/(x^2 + 123456789012345678901234567890) = 1/41152263004115226300411522630 * sqrt(13717421001371742100137174210) * atan(1/3x / sqrt(13717421001371742100137174210))
det      = 9999999999999999997900000000000000000021/99999999999999999999
```

## Expression syntax

- Operators `+`, `-`, `*`, `/`, `^`, with parentheses and implicit multiplication (`5x^3`, `(x + 1)(x - 1)`, `2exp(x)`).
- Unary minus: `-x^2` means `-(x^2)`.
- Number literals are integers, decimals and exponents (`12`, `0.75`, `2.5e-3`), all exact.
- Exponents must be integers: `x^(1/2)` is rejected, and so is division by zero.
- Anything left over after a complete expression (e.g. `= 4`) is an error.
- Functions:
  - `exp(u)`, `ln(u)`, `sin(u)`, `cos(u)`, `tan(u)` (read as `sin(u)/cos(u)`, printed back as `tan(u)`), `sqrt(u)`, and half-integer powers such as `x^(3/2)`;
  - accepted by `simplify`, `differentiate` and `integrate`, with the limits below;
  - `asin(u)`, `acos(u)`, `atan(u)`, `asinh(u)`, `acosh(u)` and `atanh(u)`, accepted by `integrate` only;
  - `factor` and `solve` take polynomials only.
- The variable is `x`. Any other single letter except `e` and `i` is a parameter (`a`, `b`, `y`), accepted by `simplify`, `differentiate` and `integrate` in rational functions. Two letters together are an error that names them, never a product: write `a*x`, not `ax`. So are `e`, `i`, `pi` inside an expression, and a misspelt function.

## Limits

What is planned for each of these is in [ROADMAP.md](ROADMAP.md).

- When a logarithm's coefficient is an algebraic number of degree 3 or more, the answer is an exact `RootSum(q(t), t -> t * ln(S(t, x)))`: the sum of `t·ln(S(t, x))` over the roots of `q`. For rational functions and square roots this happens only when the roots aren't known in closed form: a RootSum over an even quartic c4·t⁴ + c2·t² + c0 is written with ln and atan and nested radicals instead (`1/(x^4+3x^2+1)` gives `(-1/2 + 1/10 * sqrt(5)) * atan((-1/2 - 1/2 * sqrt(5)) / x) + (-1/2 - 1/10 * sqrt(5)) * atan((-1/2 + 1/2 * sqrt(5)) / x)`), so its definite integrals are exact (`1/(x^4+x^2+2)` on the whole line is `1/14 * sqrt(-14 + 28 * sqrt(2)) * pi`). Over exp, ln or tan (and an outer ln) the RootSum is always kept, with S a polynomial in the tower written as `Σ t^i·(…)`; definite integrals over it give the numeric value.
- Square roots: integrated for degree 2 or less, or for binomials (Chebyshev). These are reported as not supported:
  - `1/((x^2+2)*sqrt(x^3+1))` (elliptic of the third kind with poles at irrational points, where Mazur's bound is not used);
  - on a conic without a rational point, poles whose residues generate only part of the roots' field, such as `1/((x^4+1)*sqrt(3-x^2))` (definite integrals give the number with the reason);
  - square roots with ln (or exp, sin, cos with x outside them), of other roots, or of rational functions with a square in the denominator;
  - definite integrals with square roots at multiples of π. Those whose antiderivative has a RootSum give the number only.

  `sqrt(x^2)` is `|x|`, which is not supported.
- Parameters: only `simplify`, `differentiate` and indefinite `integrate`, of rational functions in `x` and the parameters. `integrate` also takes exp, sin and cos of polynomials in x and ln of one rational function. exp, sin and cos can be in a denominator only when all their arguments are multiples of one `c + d*x` and x appears nowhere else. Inverse functions are taken one at a time: to the first power times a rational function whose integral is rational (by parts), or asin, acos, asinh and acosh of a linear argument to any power times a polynomial and the matching square root (u = F(L)); powers of atan and atanh, and two different inverse functions, are not supported yet. Where there is no elementary antiderivative for general values, it says so without claiming a proof. Roots with parameters must all be powers of one linear expression (`sqrt(a+b*x)`, `(a+b*x)^(2/3)`), or one square root of a quadratic (`sqrt(a+b*x^2)`, by Euler's substitutions), or roots of tan, sec and exp expressions that t = tan(c + d*x) or exp(c + d*x) turns into one of those (`1/sqrt(a+b*tan(x)^2)`; roots of a + b*tan with parameters need sqrt(a ± i*b) and are refused), or roots of half-angle squares such as `sqrt(a+a*cos(x))` as factors of a product. Roots of cubics and higher, several different radicands, and symbolic exponents (`x^a`) are not supported yet, nor are `factor` or definite integrals yet; `solve` takes letters other than `x` as the variables of a polynomial system. `simplify` and `differentiate` assume that a divisor in the parameters is not zero, as `x/x` is `1`. `integrate` says which ones it needs on a `provided` line, and gives the answer at those special values when the condition can be solved for one letter with a constant coefficient (`a = 0`, `a = b`, two levels deep), but not otherwise (`4*a*c - b^2 = 0`). A denominator factor of degree 3 or more with parameters in it that the input does not split is refused (`1/(x^3+a)`); without parameters it goes to the usual integrator (`(a+b*x)/(x^3+2)`). Answers with more than 3 independent sign conditions are refused; `--assume` can decide some of them.
- Complex roots of other irreducible factors of degree 3 or more (for example `x^3 + x + 1`, or the Capelli factors `x^4 ± 2x^2 + 2` of `x^8 + 4`) are counted but not located.
- Inverse trig and hyperbolic functions need one function of one argument (a·x + b)/(c·x + d): `asin(x^2)`, `asin(x)*acos(x)` and `atan(exp(x))` are not supported yet, nor definite integrals with them; an integrand that is also real through a branch cut (`exp(3*atanh(1/(2x)))*sqrt(5-5/(2x))`) is refused when the answer is not confirmed there.
- Powers of numbers such as `13^(2+3x^2)` or `x*(1/2)^x` are integrated with `ln(13)` in the answer, or proved non-elementary (`13^x/x`), when all bases are powers of one number (`4^x/2^x`) and no sum of them is in a denominator; `2^x*3^x`, `2^x/(1+4^x)` and powers together with exp, ln, sin or cos are not supported yet, and `simplify`/`differentiate` do not take them.
- Exp, sin and cos arguments must be polynomials, or all polynomials in one u = 1/(x − c) (`exp(2 + 3/(5+7x)^2)`, `sin(1/x)/x^2`, integrated in u). A denominator involving exp may use only one exponential tower: every `exp` argument a rational multiple of one polynomial. A denominator involving sin or cos needs every argument to be an integer multiple of one polynomial (`sin(x)` and `cos(2x)`). These are reported as not supported yet:
  - denominators whose residues are algebraic numbers of degree 7 or more, such as `exp(x)/(exp(7x)+2)` or `1/(sin(x)^7+2)`. These are elementary;
  - `exp` or `ln` together with a sin/cos denominator, such as `exp(x)/(1+cos(x))`;
  - `simplify` of any sum of sin/cos in a denominator (`tan(x)`), and `differentiate` of those that need `tan(x/2)`, such as `1/(1+cos(x))` (the exact derivative would be unreadable in `tan(x/2)`);
  - denominators with independent exponentials, such as `exp(x)/(exp(x)+exp(x^2))`;
  - other non-polynomial arguments such as `exp(x + 1/x)`, and constants such as `exp(3)` or `cos(1)`;
  - `ln(2x)·ln(x)` and `exp(x)·ln(exp(x))`, where the outer ln lies in the inner tower (a new constant `ln 2`, or `ln(exp(x)) = x`);
  - an outer ln in a denominator whose residues are algebraic numbers of degree 7 or more, or of degree above 6 in the outer ln, three or more levels, and `exp` of a non-polynomial (`exp(exp(x))`);
  - `ln` together with `sin` or `cos` beyond the substitution u = ln(a·x + b) and the ln terms by parts or "the derivative divides" (`sin(ln(x))` gives `1/2 * x * sin(ln(abs(x))) - 1/2 * x * cos(ln(abs(x)))`, `ln(cos(x))*tan(x)` gives `-1/2 * ln(abs(cos(x)))^2`, `cos(x)*ln(sin(x))` gives `sin(x) * ln(abs(sin(x))) - sin(x)`, and `ln(x)*sin(x)` is proved non-elementary since the rest after parts is cos(x)/x), such as `sin(x*ln(x))`;
  - definite integrals with `ln`; with a sum of sin/cos or exp in a denominator over an infinite range, or whose denominator has coefficients depending on x (`1/(x+exp(x))`) or a nonlinear argument (`1/(2+cos(x^2))`); and where such a denominator vanishes at a point where the numerator may too (`x/sin(x)` on `[-1, 1]`, which is finite there);
  - definite integrals over a range where a coefficient's denominator vanishes, even when the integrand stays finite (`sin(x)/x` on `[0, 1]`);
  - infinite ranges where some exp/sin/cos term does not decay exponentially: `cos(x)/x` on `[1, inf]` converges but is refused, and so is the divergent `exp(x)` on `[0, inf]`.
- Definite integrals: when the antiderivative has a `RootSum`, only the numeric value is given. Exact values are simplified in one quadratic field Q(√m): logs merge, atan pairs combine (`∫₀¹ 1/(x⁴+1)` gives `1/4 * sqrt(2) * ln(1 + sqrt(2)) + 1/8 * sqrt(2) * pi`). Values that need two radicals (`cos(pi/12)`) or higher roots (`2^(1/4)`) are folded but not merged.
- Decimals beside exact answers are doubles (10 significant digits); the exact part is the answer. The run-time quadrature check also works in doubles, so a definite integral whose value is beyond about 1e308 (`x^2` on `[0, 1e200]`) is given exactly with a note that it was not compared with quadrature.

## Tests

```bash
make && ./test_symbolic_solver
```

- 96 unit tests covering rational arithmetic, polynomial algebra, parsing, canonicalization, factoring, solving, calculus and linear systems (including Hilbert matrices).
- Regression tests for each previously found bug: big literals, truncated output, dropped integral terms, lost factor content, `-x^2` parsed as `(-x)^2`, trailing input silently ignored, high-degree and huge-range definite integrals, and roots near zero.
- Seeded property tests that check invariants on generated inputs:
  - `content · Π factors == input` exactly
  - each root interval brackets a sign change
  - the exact derivative of every antiderivative equals the integrand (for `RootSum` terms, compared exactly at rational points via traces over Q(α)); answers with radicals and trig constants are checked numerically in double precision, and to 60 digits by the SymPy cross-check
  - every exact root printed for a binomial/cyclotomic factor satisfies the factor
  - every exact definite integral agrees with adaptive quadrature (the run-time check never fails), including infinite bounds on generated convergent integrands
  - `A·solve(A, A·x) == A·x`
  - parse(print(p)) == p

  Set `POLY_SEED=<n>` to try other seeds.

`make check` is the quick lane after a change, a few seconds in all. It checks that the libraries define only `ps_`/`psi_` symbols and that a program reusing internal names (`tests/clash.c`) links against both, runs the suite, which prints its CPU time, and then replays `tools/golden.jsonl`: about 1,900 CLI calls taken from the SymPy cross-check's generators, each of which must give exactly the recorded output. `POLY_TIME=1` prints the CPU time of each regression and property test.

A differential check against SymPy is also available. It is optional and needs `pip install sympy`:

```bash
make cli && python3 tools/crosscheck_sympy.py --trials 40   # a few minutes; --seed N for others
```

The integration benchmark runs Rubi's published test suite (72,678 integrals with known
answers) and needs SymPy for its checks. The suite is cloned into `~/.cache/polysolver`, not
the repository. The results are in [bench/RUBI.md](bench/RUBI.md):

```bash
make cli && python3 tools/bench_rubi.py --fetch && python3 tools/bench_rubi.py   # about a minute on 4 workers
python3 tools/bench_rubi.py --sympy 1000                                        # also SymPy on a seeded sample
python3 tools/bench_rubi.py --params                                            # problems with parameters, specialized
python3 tools/bench_rubi.py --symbolic                                          # problems with parameters kept symbolic
```

Every answer must differentiate back to the integrand at 30 digits. A "no elementary
antiderivative" verdict counts as wrong when Rubi's own answer is elementary. With parameters kept
([bench/RUBI-SYMBOLIC.md](bench/RUBI-SYMBOLIC.md)), the case whose signs hold is checked at two
specializations, one with all parameters positive and one with mixed signs: 17,434 of 49,287 distinct integrands are
solved, 0 wrong. Most of the rest have functions under fractional powers or with a square root, inverse functions to
higher powers, roots of cubics and higher, or x outside a function in a denominator, all with parameters.

The cross-check confirms each factorization multiplies back, each root and root count (every exactly printed root is substituted back at 50 digits), each antiderivative by differentiating it, and each definite integral against `mpmath.quad` at 40 digits. A separate stream uses infinite bounds and also checks that divergence is reported exactly when there is a real pole in range or the degree gap is below 2. Answers containing `RootSum`, radicals or trig constants are checked at 60 significant digits, including on a separate stream of binomial and cyclotomic denominators. The Risch streams compare every verdict with SymPy's `risch_integrate`.

## Architecture

1. **Rational arithmetic** (`rational_num.c`): GMP `mpq_t`, exact literal parsing, decimal output
2. **Polynomial algebra** (`polynomial.c`): sparse sorted terms built in order, dense multiply and divide, Euclidean GCD/XGCD, exact Horner evaluation
3. **Modular and integer polynomials** (`poly_zp.c`, `poly_zx.c`): dense F_p[x] and Z[x]
4. **Expression tree** (`expression.c`): tagged union with canonicalization to polynomial/rational form
5. **Parser** (`token.c`, `parser.c`): shunting-yard with implicit multiplication and unary minus
6. **Factoring** (`factor.c`, `zx_factor.c`, `modgcd.c`): Yun square-free decomposition (modular gcds, exactly checked) + Berlekamp–Zassenhaus
7. **Roots and solver** (`roots.c`, `solver.c`): Descartes/VCA isolation, exact refinement, radicals
8. **Integration** (`integrate.c`, `logpart.c`, `subres.c`, `rootform.c`, `rootreal.c`, `surd.c`, `partial_frac.c`): Hermite reduction, log/atan terms, Lazard–Rioboo–Trager, radical forms (and real forms of even-quartic RootSums), partial fractions
9. **Square roots** (`algsqrt.c`, `sqrtfield.c`, `sqrtlog.c`, `sqrtdef.c`, `sqrttrig.c`): Q(x)(sqrt(U)) arithmetic and several independent roots, exp, sin and cos under roots by substitution, Euler and rational-point parametrizations, the reduction for conics without a rational point, back-substitution, and definite integrals with limits at the ends and tanh-sinh quadrature
10. **Risch** (`expfield.c`, `risch.c`, `kpoly.c`, `residue.c`, `logpair_tmpl.h`, `rootsum_tmpl.h`, `cfield.c`, `expsum.c`, `tanfield.c`, `risch2.c`, `k2poly.c`): exp/ln towers, residues, exponential sums, tan(x) and tan(x/2), two levels
11. **Definite integrals** (`definite.c`, `deftower.c`, `constfold.c`): pole detection, exact evaluation with atan jump corrections, constant folding with Q(√m) arithmetic (`qsurd.c`), quadrature check
12. **Linear algebra** (`matrix.c`): Gaussian elimination over exact rationals
13. **Public API** (`include/polysolver.h`, `src/api.c`, `src/namespace.h`): the one public header defines every public type; the internal headers alias them (`typedef ps_rational Rational;`), and the generated `namespace.h`, force-included in every library file, renames each global to its `ps_` name or to `psi_`

See [INTERNALS.md](INTERNALS.md) for how each algorithm works.

## License

MIT; see [LICENSE](LICENSE).
