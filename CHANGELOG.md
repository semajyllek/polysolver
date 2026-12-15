# Changelog

## Unreleased

- **Two roots of tangents, and complex quartic roots, shorter** (default output, `algsqrt.c`, `rootreal.c`,
  `answerfunc.c`): three changes. The conic's line goes through a rational root of the radicand when x0 = 0 is not
  on it, so x is rational in t² and the integrand in t is even (Rubi's t = sqrt(c + d·tan)/sqrt(a + b·tan)). The
  even quartic's complex case writes each coefficient as one nested root of a, since b = a·h/(|z| + zr), where it
  wrote a sum of two: `1/(x^4+x^2+2)` has sqrt(-1 + 2*sqrt(2)) * x where it had
  sqrt(14 + 28*sqrt(2)) * 1/4x - sqrt(7) * sqrt(-14 + 28*sqrt(2)) * 1/28x. And a new rule reads an answer whose x
  is all inside one function H as an answer in u = H, so roots of polynomials in tan fold like roots in x
  (sqrt(3u + 2)*sqrt(7u + 5)/(u + 2/3) = 3*sqrt(7u + 5)/sqrt(3u + 2)). `1/(sqrt(2+3*tan(x))*sqrt(5+7*tan(x)))`
  comes down from 749 leaves to 180 (Rubi 124). Specialized: 1,927 answers shorter (130,157 leaves), 192 more within
  twice Rubi's size (98%; 696 larger), 105 longer (309 leaves); without parameters 328 shorter (6,607), 12 more
  within twice, 3 out by 1 to 4 leaves (91%; 659 larger), 79 longer (197 leaves; the line through the root where the
  search's point printed shorter); parameters symbolic 1,051 shorter (13,420 leaves), 52 more within twice (89%,
  median 1.09), none longer. Every verdict unchanged but one more specialized row solved, 0 wrong; every line of the
  1,051 changed symbolic answers differentiated at letters satisfying its conditions: the 21 flagged fail equally
  for the old answers. A nested root's square factors come out up to 10,000 only: trial division on the larger
  radicands timed out four rows. Benchmark CPU flat (-4% specialized); suite CPU flat.

- **Inverse functions by parts when the substitution's answer is large** (`arcsubst.c`): u = F(L) first, as
  before, and when its answer has more than 60 leaves, integration by parts too, the shorter kept (both checked).
  asinh and acosh of 1/(c·x) put the integrand's other roots under exp(u) and came back with nested roots:
  `x^11*(2+3*acosh(1/(5*x)))/sqrt(1-5^4*x^4)` gives 179 leaves by Rubi's route where it gave 47,849. Specialized:
  312 answers shorter (250,190 leaves), 45 more within twice Rubi's size (98%; 888 larger), 1 longer (6 leaves);
  without parameters 8 shorter, 3 more within twice (91%; 668 larger), 1 longer by a leaf; parameters symbolic
  unchanged. Every answer is checked by the benchmark at 30 digits: every verdict unchanged, 0 wrong (one symbolic
  row this path does not reach, 9.7 s alone, timed out under the limit again). The arcsech/arccsch rows over twice
  Rubi's size went from 39 to 11. Benchmark CPU down 4% specialized; suite CPU flat.
- **Even quartics with complex roots, shorter** (default output, `paramtri.c`, `paramroot.c`): the log ratio
  ln|(v² − t·v + m)/(v² + t·v + m)|/(2t) is written −atanh(t·v/(v² + m))/t as Rubi writes it (the argument stays in
  (−1, 1): (v² + m)² − t²·v² is the quartic, positive), and where the variable is positive (u = L^(1/N) for even N,
  marked by `paramroot.c` for the integral it starts) the two atans are one, atan((v² − m)/(k·v)) (π/2 − atan of the
  pair's (1 − P·Q)/(P + Q); on the whole line no single atan is continuous, so a plain x keeps both).
  `1/(sqrt(d+z*x)*(a-c*x^2))`'s complex case writes 4 nested roots where it wrote 9. The put-back walkers now go into
  atanh like atan: Euler's letter had stayed inside one, which the line judge caught before the benchmark.
  Parameters symbolic: 517 answers shorter (42,978 leaves), 97 more within twice Rubi's size (89%, median 1.09;
  3,844 larger), none longer; specialized and without parameters unchanged. Every verdict unchanged (the row that
  timed out under load last time is unsupported again), 0 wrong; every line of the 663 changed answers
  differentiated at letters satisfying its conditions: the 2 flagged fail equally for the old answers at the same
  values. Benchmark CPU flat (both binaries on 3,000 rows of each table); suite CPU flat.
- **Letters' squares out of roots** (default output, `paramint.c`, `paramquad.c`, `paramcase.c`, `answersquares.c`):
  the quadratic route's atan and log-ratio forms are even in sqrt(Δ), so Δ's letters' square part s comes out with
  either sign, written beside the root (`x/(z^2+4*z*f*x^2+4*d*f*x^4+4*f^2*x^4)`: `z * sqrt(d*f)` for
  `sqrt(d*f*z^2)`); Euler's E1 for α = m²·v takes the letter sqrt(v) and the root m·s (`b * sqrt(d) * x` for
  `sqrt(b^2*d) * x`), and E2's asin matches any κ·t/sqrt(R) (`asin(a * x)` for `asin(sqrt(a^2*c) * x / sqrt(c))`);
  a sign key s²·k reads k when s ≠ 0 is recorded (`a^4*c > 0` is `c > 0`), so impossible cases such as
  `a^2*c < 0 and -c < 0` are dropped; and in a case that decides g's sign, sqrt(g²·R) is ±g·sqrt(R)
  (`sqrt(4*a*c^2)` is `2*c * sqrt(a)` for c > 0), once before the rules and once after. Parameters symbolic: 1,102
  answers shorter (35,127 leaves), 61 more within twice Rubi's size (88%, median 1.09; 3,941 larger), 20 longer
  (99 leaves, none out of twice); specialized and without parameters unchanged. Every verdict unchanged but one row
  that took 8.7 s and timed out under load (7.7 s alone on both binaries), 0 wrong; every line of the 1,944 changed
  answers differentiated at letters satisfying its conditions, negative ones included: the 19 lines flagged fail
  equally for the old answers at the same values. Benchmark CPU +1% symbolic (both binaries on 3,000 rows), flat
  specialized; suite CPU flat. The opposite-sign squares of the even quartic (`sqrt(a + sqrt(b^2*c))` for q < 0)
  stay: their 58 rows' largest lines are other cases, so taking them out would shorten none.
- **Letters' squares out of sqrt(Δ)** (default output, `paramtri.c`): an even quartic's real roots
  −p/2 ± sqrt(Δ)/2 lose the letters' square part of Δ when both roots have one sign: the form is symmetric in the
  two roots, so ±s is the same answer. `1/(x*sqrt(a+b*sqrt(c+d*x)))` writes `sqrt(a + b * sqrt(c))` as Rubi does
  where it wrote `sqrt(a + sqrt(b^2*c))`. Parameters symbolic: 245 answers shorter (7,964 leaves), 2 more within
  twice Rubi's size, 2 longer (126 leaves, none out of twice); specialized and without parameters unchanged. Every
  verdict unchanged, 0 wrong; every line of the 477 changed answers differentiated at letters satisfying its
  conditions: the 5 lines flagged fail equally for the old answers at the same values (large exponentials). Benchmark
  CPU +1% symbolic; suite CPU flat.
- **Even quartics whose constant term is a square in the parameters** (default output, `paramtri.c`): for
  v⁴ + p·v² + q with q = r² in K, the sign of r is the key in q's place and m = ±r, so the forms for complex roots
  keep m, 2m ± p and their coefficients in K: `(d-z*x^2)/(d^2-f*x^2+z^2*x^4)` writes `d / z` and
  `sqrt((2*d*z + f) / z^2)` where it nested `sqrt(d^2 / z^2)` in every root. When 2m − p is a square too the quartic
  is (v² − w·v + m)(v² + w·v + m) over K, each factor through the quadratic route:
  `(a-b*x^2)/(a^2+(2*a*b-1)*x^2+b^2*x^4)` is Rubi's `-1/2 * ln(abs(b*x^2 - x + a)) + 1/2 * ln(abs(b*x^2 + x + a))`
  where it had three cases of nested roots. An integral that the extra key leaves with more than 3 keys is retried
  with sqrt(q) as before. Parameters symbolic: 32 answers shorter (13,040 leaves), 8 more within twice Rubi's size
  (88%, median 1.09), none longer; specialized and without parameters unchanged. Every verdict unchanged, 0 wrong;
  every line of the 46 changed answers differentiated at letters satisfying its conditions: none wrong. Benchmark CPU
  +1% symbolic; suite CPU flat.
- **Coefficients over the integrand's determinants, and conditions no longer needed** (default output,
  `answerfactor.c`, `answerdrop.c`): coefficients are first divided by the determinants q1·r2 − q2·r1 of every pair of
  linear factors q·x + r of the integrand and the answer (a square quadratic factor gives its root), which Yun's
  algorithm in one letter cannot find, then factored as before; division needs no gcd, so it runs past that budget.
  `(A+B*x)*(d+e*x)^4/(a+b*x)^2`'s log coefficient prints `(a*w - b*d)^3 * (a*w*z - 5*b*d*z + 4*b*w*y)` as Rubi does,
  where it printed ten expanded terms. And an integrator condition p != 0 now goes when every case's simplified answer
  stays continuous where p = 0 (no denominator, log argument or negative power sharing a factor with p, no sign key
  either): F' = f for p != 0 nearby gives it at p = 0 by continuity. `(c+d*x)^3/(a+b*x)^5` no longer states
  `b != 0`; the special value lines stay (still true, and they may cover points no other line does). Parameters
  symbolic: 2,046 answers shorter (157,086 leaves), 201 more within twice Rubi's size (29,517 of 33,529, 88%; median
  1.09), 85 longer (340 leaves; 3 out of twice), 457 with fewer conditions; specialized: 270 shorter (906 leaves), 2
  more within twice, 21 longer (151); without parameters: 4 shorter, 1 longer by one leaf. Every verdict unchanged,
  0 wrong; every line of the 3,638 changed letters answers differentiated at three letter sets (the 7 rows flagged
  fail equally for the old answers at the same values), and every line whose condition was dropped differentiated
  where that condition is 0 (288 lines, none wrong). Benchmark CPU unchanged; suite CPU unchanged.

- **Nested roots as Rubi writes them** (default output, `paramtri.c`, `answerrules.c`): an even quartic whose
  discriminant is a square in the parameters is split into two quadratics, each through the quadratic route:
  `sqrt(c+d*x)/(1-x^2)` (Δ = 4d² under u = sqrt(c + d·x)) gives `-1/2 * sqrt(c + d) * ln(...)` and
  `atan(sqrt(d*x + c) / sqrt(d - c))` where it gave `sqrt((2*c + sqrt(4*d^2)) / 2)`. Otherwise sqrt(Δ) loses its
  number's squares and the roots are written −p/2 ± (k/2)·sqrt(Δ'): `sqrt(1 - sqrt(b / a))` for
  `sqrt((2 - sqrt(4*b / a)) / 2)`, with each coefficient the shorter of e2/2 ± α/sqrt(Δ') and E(r)/d. Products now also
  fold roots of the parameters when a power of their base folds in ((−c − d)/sqrt(c + d) = −sqrt(c + d)), a rule of its
  own after the root ratios are taken into logs (moved earlier it broke their shape: 318 answers longer). Parameters
  symbolic: 3,213 answers shorter (48,048 leaves), 78 more within twice Rubi's size (29,319 of 33,529, 87%), 68 longer
  (3,086 leaves, none out of twice Rubi's size); specialized and without parameters unchanged. Every verdict unchanged,
  0 wrong; every line of the changed letters answers differentiated at three letter sets: none wrong. Benchmark CPU +3%
  symbolic; suite CPU about +3%.

- **What the derivative divides, as one product** (default output, `answerpower.c`): the two-base rule generalized to
  any of the integrand's written factors, of any degree: f = κ·G' with G a product of powers of them gives F = κ·G, as
  Rubi writes it. `(b+2*c*x)*(a+b*x+c*x^2)^13` goes from 1,223 leaves to `(c*x^2 + b*x + a)^14 / 14` (Rubi 14), and
  `(d+e*x)^3*(a+b*x+c*x^2)^5*P(x)` from 2,043 to `(z*x + d)^5 * (c*x^2 + b*x + a)^6` (Rubi 20). The factors are made
  coprime first (a cubic written with d + e·x inside it), rational sums give their numerator and denominator
  (a + b/x), (κ·G)' = f is checked exactly once per integrand (remembered by printed text), and the rule runs first but
  replaces a node only when it beats the later forms too (factored, powers of a base). A linear factor to the first
  power stays expanded (∫ (x − 2) = x²/2 − 2·x). The driver now also accepts a rewrite of a plain answer whose
  difference is exactly free of x when the numeric check fails: a degree-28 polynomial's derivative cancels in doubles.
  Parameters symbolic: 135 answers shorter (54,784 leaves), 71 more within twice Rubi's size (29,241 of 33,529, 87%;
  median 1.11); specialized: 130 shorter (2,962 leaves), 34 more within twice (39,211, 98%); without parameters: 9
  shorter (194 leaves), 5 more within twice (6,926, 91%). None longer, every verdict unchanged, 0 wrong; every line of
  the 578 changed letters answers differentiated at three letter sets: none wrong. Benchmark CPU −4% symbolic, −12%
  specialized, −8% without parameters; suite CPU +3% (4.2 → 4.4 s: the exact comparison and the factor search).

- **Two bases' powers, and the conditions they need** (default output, `answerpower.c`, `answercond.c`): Rubi writes
  ∫ L1^m·L2^n with m + n = −2 as one product, and so do we now: `(a+b*x)^3/x^5` gives `-(b*x + a)^4 / (4*a * x^4)`
  (F' = κ·L1^α·L2^β read off by exact division, F minus the product checked free of x exactly; only when the integrand
  has that shape). Such forms, and powers of a linear base, divide by Δ or by the base's slope, which the answers did
  silently before: `(c+d*x)^5` printed `1/6 / d * (d*x + c)^6` with no condition, undefined at d = 0. They are now used
  only where the divisor is known nonzero; a case is simplified with every unknown slope (and Δ) taken as nonzero, and
  the ones its answer is undefined without are added as conditions with their special values (`provided d != 0`,
  `if d = 0: c^5*x`), as the integrator states its own. Each special value is now simplified with its own integrand.
  Parameters symbolic: 22 answers shorter (1,448 leaves), 17 more within twice Rubi's size (29,170 of 33,529, 87%),
  none longer, 2,011 answers changed in all (mostly conditions now stated); specialized: 46 shorter (779 leaves), 9
  more within twice (39,177, 98%); without parameters: 1 shorter. Every verdict unchanged, 0 wrong; every line of the
  2,011 changed letters answers differentiated at three letter sets: none wrong. Benchmark CPU +0.3% symbolic, +7%
  specialized, +9% without parameters; suite CPU unchanged.

- **Shorter answers by default** (CLI): every `--simplify` rule now runs by default; `--no-simplify` prints answers as
  found (with only the half-angle, root-sign, quarter-angle and like-term rewrites, as before), and `--simplify` is
  still accepted. Made cheaper first: a rule is retried only after another one changed the answer, the default
  rewrites are not retried on their own answer, the half-angle rule needs a half-angle tangent, a product is folded
  only when two of its factors could join, monomial coefficients are not factored, and the leaf count is remembered by
  printed text (`answer_cost_forget` at the end of each simplification) with its tie-breaks counted in the same pass.
  Without parameters, the default rewrites now also run before the rules. `1/(2x)` no longer prints `(1/2) / (x)` (a
  numerator 1 is no number to join in the tie-break). Parameters symbolic: 17,381 answers shorter (584,088 leaves),
  1,429 more within twice Rubi's size (29,153 of 33,529, 87%; median 1.23 → 1.12), 4 longer by 11 leaves;
  specialized: 8,720 shorter, 190 more within twice (39,168, 98%), 30 longer by 38; without parameters: 1,773 shorter,
  41 more within twice (6,920, 91%). Every verdict unchanged, 0 wrong; every line of the 22,379 changed letters
  answers differentiated at three letter sets: the 97 lines the judge flags fail it equally as the old answers (large
  exp slopes, one special value), none newly wrong. Benchmark CPU +22% symbolic (solved answers
  1.47×, against 2.1× for the old `--simplify`), +17% specialized, +13% without parameters; `--no-simplify` is about
  10% faster than before (the cost cache). Suite CPU 4.4 → 4.2 s. `tools/bench_rubi.py --simplify` became
  `--no-simplify`; the stale `bench/*-SIMPLIFIED.md` tables are gone.

- **Forms chosen where they go** (default output, `answertrig.c`, `answercost.c`): the half-angle rule's odd forms
  (by sin, tan(H/2), 1/tan(H/2)) are compared inside the whole answer when within 2 leaves of each other alone
  (`CostFrame`, `answer_cost_difference`; answers up to 250 leaves), where SymPy merges numbers and bases across them,
  and a rewrite is kept when shorter alone or in place. Letter-free elliptic forms are measured with x = ρ·t put back
  (`elliptic_cost_put_back`), so a repeated t pays for ρ each time. Parameters symbolic: 352 answers shorter (1,629
  leaves), 12 longer by 19 leaves, 4 now within twice Rubi's size (27,724 of 33,529, 83%; median 1.23); specialized 42
  shorter, none longer; without parameters 11 shorter, 2 longer by 4 leaves. Every verdict unchanged, 0 wrong; every
  line of the 461 changed letters answers differentiated at three letter sets: none wrong. Suite CPU about 3% higher.

- **Like log and arctangent terms joined** (default output, `answeratoms.c`): the t = tan(H) route repeats the same
  ln|…| and atan(…) once per coefficient group. When a node repeats, the answer is expanded into terms and each
  coefficient·node term joins the others with the same node, the coefficients summed exactly over their atoms
  (`algebraic_exact_sum` in algcollect.c; sums within 200 leaves and 5 letters, larger ones kept as written). Parameters
  symbolic: 386 answers shorter, 53 now within twice Rubi's size (27,720 of 33,529, 83%; median 1.23), 2 longer by one
  leaf, every verdict unchanged, 0 wrong; every line of the 590 changed answers differentiated at three letter sets:
  none wrong. The other two tables unchanged row for row; suite CPU unchanged.
- **Quarter angles in sin and cos** (default output, `answerquarter.c`): answers of roots sqrt(κ·(1 ± sin H)) came as
  (sqrt(B)/(sin(H/2) ± cos(H/2)))^k·R(tan(H/4)). Each term without functions is now read in t = tan(H/4); the half of
  R unchanged by t → −1/t becomes a rational function of tan(H/2) (through u = t − 1/t, exact Laurent peeling) and is
  written in sin H, cos H, the other half a locally constant term dropped, and the root's power traded against its
  radicand for the shortest form; log terms keep their sign factor. `sin(c+d*x)/(a+a*sin(c+d*x))^(3/2)` gets
  `1/2 * cos(d*x + c) / d / (sqrt(a + a * sin(c + d * x))^3)`, Rubi's. Parameters symbolic: 243 answers shorter, 113 now
  within twice Rubi's size (27,667 of 33,529, 83%; median 1.24), none longer, every verdict unchanged, 0 wrong; every
  line of the 243 changed answers differentiated at three letter sets: none wrong. The other two tables unchanged.
- **Answer size counted as SymPy counts it** (default output, `answercost.c`): the cost behind every choice of a
  shorter form now models what SymPy does when it parses an answer: a product's numbers into one coefficient (no 1),
  equal bases merged (x·x^(−1) = 1), whole powers spread over products, numbers taken out of roots (sqrt(11·u) =
  sqrt(11)·sqrt(u), sqrt(2)·sqrt(3) = sqrt(6)), a number times a sum distributed into the enclosing sum, exp(u)^k =
  exp(k·u), and no Abs inside ln. It equals SymPy's count on 2,349 of 2,992 answer lines of the Rubi runs (was 758).
  Ties go to the merged form (`64·count + tie-breaks`, `answer_leaves`). Comparisons made before a later rewrite now
  measure the rewritten form: the u = cos/sin route against Risch's answer with half angles written, letter groups
  collected or not after their algebraic parts are joined, algcollect.c without its 10% margin; root signs keep a
  rewrite on a tie. The 13 answers the root-sign rule had made longer are back. Without parameters 10 answers
  shorter; specialized 94 shorter; parameters symbolic 546 shorter, 7 now within twice Rubi's size (27,554 of
  33,529, 82%; median 1.24), 8 longer by 1 to 7 leaves (a form chosen as shorter on its own, longer inside the larger
  answer); every verdict unchanged, 0 wrong.
- **One root where two differ by a sign** (default output, `answerroots.c`): two square roots of an answer whose
  radicands have a square ratio or product, A/B = R² (or A·B = R²), make σ = sqrt(A)/(R·sqrt(B)) a locally constant
  ±1, which the integrators leave in front of terms odd in sqrt(B). sqrt(B) is then written sqrt(A)/R (or R/sqrt(A)),
  each plain part reduced by s² = A to P + s·Q, and half angles written in sin and cos once on the result; tried only
  toward the root that occurs more often and only when the answer is even in sqrt(B) (sqrt(B) negated: the same
  antiderivative, an identity in the letters), kept when shorter and checked by a stricter numeric check
  (`same_antiderivative_strict`: a disagreeing point is excused only when both neighbours agree; with one, 26 answers
  swapped the wrong way passed). `sin(a+b*x)*(d/cos(a+b*x))^(3/2)` is `2*d / b * sqrt(d / cos(b*x + a))`, Rubi's
  (was `cos(b*x + a) * sqrt(d / cos(b*x + a)) / sqrt(d * cos(b*x + a)) * 2*d^2 / (b * sqrt(d * cos(b*x + a)))`).
  Parameters symbolic: 597 answers shorter, 193 now within twice Rubi's size (27,547 of 33,529, 82%; median 1.25),
  13 longer by SymPy's count (by 3 to 29 leaves, where SymPy cancels x·(1/x) inside the old form), every verdict
  unchanged (33,584 solved), 0 wrong, CPU 712 -> 741 s; the other two tables unchanged row for row. Every case and
  special-value line of the 919 changed answers was differentiated at three letter sets satisfying it: none wrong. Also: a half-angle term with unit coefficient prints `tan(u)`, not `tan(u) * 1`.
- **Numeric check on one branch** (`answercheck.c`): the complex evaluator behind `--simplify`'s check, the default
  half-angle rewrite, and the letter cases' `integral_agrees` now treats an argument's rounding-sized or signed-zero
  imaginary part as +0 before sqrt, powers and the other functions (`on_principal_side`). C's −(3 + 0i) = −3 − 0i,
  (−2)·(a + 0i) for a < 0 and tan(x/2)² through complex sin/cos had sent radicands on the cut to the other root, so
  correct answers failed the check. Parameters symbolic: 14 more solved (33,584; `sqrt(cos(a+b*x))/sqrt(sin(a+b*x))`,
  `sqrt(tan(c+d*x))/sqrt(-2+3*tan(c+d*x))`, the (c·sec)^p·(d·csc)^q family; each checked numerically at letters
  satisfying its cases), 776 answers shorter (half-angle rewrites under roots no longer refused), 55 now within twice
  Rubi's size (27,354 of 33,529, 82%; median 1.25); none longer, 0 wrong; the other two tables unchanged row for row.
- **tan(x/2) answers in sin and cos by default** (default output): `--simplify`'s half-angle rule (`answertrig.c`)
  now also runs without the flag, on every case of a parameter integral (`half_angle_param_integral`) and on the CLI's
  Risch answers (`half_angle_answer`), kept when shorter and checked numerically as before. Only for a true half
  angle, tan(u) with a coefficient of u over an even denominator (`has_half_tangent`): the t = tan(H) route's own
  tan(x) rewritten in sin 2x, cos 2x counted shorter here but longer in SymPy's count (12 answers grew), so it is
  left. `cos(5+7x)^2/(sin(5+7x)^2*(2+2*sin(5+7x)))` is `-1/14 * cos(7x + 5) / sin(7x + 5) - 1/14 * ln|tan(7/2x + 5/2)|`.
  Parameters symbolic: 2,571 answers shorter, 474 now within twice Rubi's size (27,287 of 33,515, 81%; median
  1.31 -> 1.26); specialized 1,639 shorter, 33 within twice (38,977); without parameters 20 shorter, 2 within twice
  (6,879); none longer, solved unchanged (7,709, 40,902, 33,570), 0 wrong. CPU: symbolic 693 -> 718 s, specialized
  364 -> 367 s, plain 41.1 -> 41.9 s.
- **Odd trig integrands without letters by the derivative dividing** (default output): the CLI's sin/cos path also
  integrates an integrand odd in sin or cos by u = cos x or sin x (the parameter router's route over Q,
  `integrate_trig_odd_in_u`) and keeps that answer when shorter (checked; a refusal of the tan path answered this way
  too). `tan(x)*(1/cos(x))^3` is `1/3 / (cos(x)^3)` (a sextic in tan(x/2) before), `sin(x)^3/cos(x)^4` is
  `-(cos(x)^2 - 1/3) / (cos(x)^3)`, `-2*cos(x)/((2*sin(x) + 1)^2 + 1)` is `-atan(2 * sin(x) + 1)`. Without parameters
  143 answers shorter, 51 now within twice Rubi's size (6,877 of 7,597, 91%); specialized 1,077 shorter, 105 within
  twice (38,944 of 40,146, median 0.59); none longer, solved unchanged, 0 wrong.

- **Odd trig integrands with letters by the derivative dividing** (default output): an integrand odd in sin H or cos H
  is integrated in u = cos H or sin H first (`paramsubst.c`, Rubi's rule), a rational integral of half the degree in
  tan(H/2); with both u (sin·cos) and the t route the shortest answer is kept, and a factor u² − 1 is put back as
  −sin² or −cos², in logs too. `cos(x)/(a^2 - b^2*sin(x)^2)` is two logs of b·sin x ± a (400 leaves before, through
  tan(x/2)), `1/tan(a+b*x)` is `ln(abs(sin(b*x + a))) / b`, `1/cos(f*x)*(1-2/cos(f*x)^2)` is `-sin(f*x) / (f *
  cos(f*x)^2)` without --simplify. Parameters symbolic: 1,492 answers shorter, 751 of them now within twice Rubi's
  size (26,812 of 33,515, 80%; median 1.36 → 1.31), 7 longer (none past twice), solved unchanged (33,570), 0 wrong.

- **Trig elliptic answers with their rational terms in sin and cos** (default output): the rewrite of a half-angle
  answer into sin A, cos A and the integrand's roots (`trigroots.c`) gave up on any term without a root, leaving the
  whole answer in tan(A/2); now the rational terms are summed and rewritten in sin and cos too, an atan or ln term is
  put back as written, atan(tan(u)) becomes u (`expr_inverses_folded`, shared with `paramsubst.c`; also on the
  plain path) and constants are dropped: `sin(5 + 7*x)*(2 + 3/sqrt(sin(5 + 7*x)) + 5*sin(5 + 7*x))` has `- 2/7 *
  cos(7x + 5) - 5/14 * cos(7x + 5) * sin(7x + 5) + 5/2x`, not a quartic in tan(7/2x + 5/2) and atan(tan(7/2x + 5/2)).
  30 specialized and 8 symbolic elliptic answers shorter, none longer. The benchmark leaves out answer sizes where
  Rubi's answer is unevaluated (`Unintegrable[...]`, 103 specialized rows, 65 of them counted over twice before),
  and says how many.

- **Signs printed once** (output only): a negation of a term that already prints with a minus drops it (`--b * x`
  was printed for -(-b·x), `the part --1/3 * sin(...)` in notes), a factor's leading minus moves to the front of its
  product (`x * -1/2` is `-x * 1/2`, `-1 * -sqrt(2)` is `sqrt(2)`), and a negated term that still starts with a minus
  flips the operator before it (`a - -sqrt(31) * ...` is `a + sqrt(31) * ...`). Of the 5,068 answers in the Rubi tables
  that printed `--`, `- -`, `+ -`, `* -` or `/ -`, none does now; every one of the 4,633 solved ones has the same value
  as before (checked numerically at random letters). The golden corpus re-recorded (5 definite integrals) and one
  README example.

- **Binomial elliptic answers reduced to one class member** (default output): ∫ c·x^m·(a + b·x^n)^p is also written
  G + c0·∫ x^m0·B^p0 for the member of its class whose answer is shortest (`binomreduce.c`: Chebyshev's recurrences as
  one linear system over Q, exact), as Rubi does: `x^2*(1+x^4)^(3/4)` is `(1/6x^7 + 5/12x^3) / ((x^4 + 1)^(1/4)) - 1/4
  * (-(elliptic_f(asin(x / ((x^4 + 1)^(1/4))), -1)) + elliptic_e(…))`. In the u = x² route the sign of x goes into a
  term's odd power of |x| or its odd amplitude (sign(x)·F(asin(|x|·h)) = F(asin(x·h))), the other terms under one
  x/sqrt(x²). Of the elliptic answers in the three Rubi tables 677 are shorter and none longer; symbolic ones over
  twice Rubi's size 89 → 78 of 2,144 (median 1.03 → 0.99), specialized 58 → 54. Bench tables not rerun (sizes
  measured on every elliptic row); the elliptic crosschecks and the branch audit of all 6,026 answers 0 wrong.

- **Letter answers with their algebraic parts joined** (default output): with letters, each letter group brought its
  own algebraic part, the same roots repeated per coefficient; these terms are now one fraction (`algcollect.c`: roots
  and functions as spare letters, one fraction in x and the letters, written back nested by atom), kept only when at
  least 10% shorter. A surd base t⁴ is halved to (t²)^(2p), exact as t² ≥ 0, so `(1 + c^2*x^2)/sqrt(1 - c^4*x^4)` is
  `sqrt(1 / c^2) * elliptic_e(asin(sqrt(c^2) * x), -1)` (a zero F coefficient was printed before), and a numeric letter
  coefficient prints as a number (`-x`, not `-1 * x`). Symbolic elliptic answers over twice Rubi's size 108 → 89 of
  2,144 (median 1.08 → 1.03), the whole symbolic table median 1.36 (1.37), 26,036 within twice (26,009); no answer
  grew; solved counts unchanged (7,709, 40,902, 33,546), 0 wrong; the branch audit 0 wrong, 0 missing.
- **Elliptic answers closer to Rubi's size** (default output): outside a biquadratic's roots with q < 0 < p, Legendre's
  w = p/x² (m = q/p) replaces (x² − p)/x², so the amplitude is asin(√p/x) (`1/sqrt(x^4-1)` is
  `-elliptic_f(asin(1 / x), -1)`, sqrt(−cos) and sqrt(b·sec) with b < 0 get asin(1 / tan(H/2)) with m = −1); the odd
  part of a half-angle answer is written through tan(H/2) or 1/tan(H/2) when shorter (∫ sqrt(cos x) is
  `2 * tan(1/2x) * sqrt(cos(x)) - 2F + 2E`), cos(u)/sin(u) prints as `1 / tan(u)` everywhere (also --simplify, notes and
  `differentiate`); and with letters the sign factor t/sqrt(t²) of x = ρ·t is put back as x/sqrt(x²) (`tputback.c`).
  The elliptic answers with parameters symbolic that were over twice Rubi's size went from 296 to 108 of 2,029 (median
  1.24 to 1.08); 115 integrals refused before are now answered (sin/cos powers such as (a + a·sin H)/(z·cos H)^(3/2),
  with a sign case on z), so symbolic solves 33,546 (33,431 before), its whole median 1.37 times Rubi's (1.39), 78% within twice (77%);
  without parameters 7,709 and specialized 40,902 unchanged; 0 wrong in all three, the branch audit 0 wrong, 0 missing.
  23 answers grew by at most 9 leaves (the engine's cost proxy and the benchmark's count differ there).
- **Shorter elliptic answers** (default output, not `--simplify`): the algebraic part of a sin/cos elliptic answer,
  integrated in t = tan(A/2), is written back in sin A, cos A and the integrand's own roots (`trigroots.c`:
  ∫ cos(x)^(5/2) is now `(2/5·cos² x + 2/5·cos x + 6/5)·sin x·sqrt(cos x)/(cos x + 1)` plus its elliptic terms), and
  with letters the elliptic terms of the letter groups are collected, each node once with its coefficients summed
  (`ellcollect.c`). Each form is checked and kept only when its leaf count is smaller. The 2,029 elliptic answers with
  parameters symbolic went from a median of 1.84 to 1.24 times Rubi's size (1,112 to 1,733 within twice), and the
  whole symbolic table from 1.42 to 1.39 (75% to 77% within twice); specialized 0.62 to 0.60 (96% to 97%). Solved
  counts unchanged (7,709, 40,902, 33,431), 0 wrong.
- **Elliptic integrals with letters** (`1/sqrt(a+b*x^4)`, `(z+x)/sqrt(a+b*x^3)`, `sqrt(cos(c+d*x))`,
  `(a+b*cos(c+d*x))^2/sqrt(cos(c+d*x))`): a new last route of the parameter integrator, `paramletters.c`, takes
  x = ρ·t + σ (t = c + d·x for sin and cos, ρ = |a/b|^(1/n) for a binomial a + b·xⁿ), splits the integrand into
  letter-free integrals times letter coefficients, letters leaving a root only where positive (one sign case per key,
  at most 3), and integrates each piece by the CLI's routes, elliptic ones included (`anyint.c`). Each case is checked
  numerically at letters with its signs, and must be real wherever the integrand is; cases real nowhere are left out.
  Rubi's suite with parameters symbolic: 33,431 solved (31,210 before), 0 wrong, 2,029 of the 2,221 new answers
  elliptic; without parameters and specialized unchanged (7,709 and 40,902). The new answers are at a median of 1.9
  times Rubi's size (a split counts its largest case), 1,173 of 2,218 within twice it.
- **Elliptic answers on the right interval** (`1/(sqrt(1+x)*sqrt(2+x)*sqrt(3+x))`, `1/(sqrt(x)*sqrt(x^2-1))`): a new
  audit, `tools/audit_branches.py`, differentiates every elliptic answer of the Rubi runs numerically under the
  standard branches (mpmath, as SymPy and Mathematica take asin and sqrt on their cuts). It found 723 of 6,026 answers
  wrong (237 with every root real): the amplitude was real only on an interval where the written roots are not, so
  on the integrand's own domain the answer was complex and its derivative −f. Rubi's answers to the same 424 problems
  it could read fail the same way on 342. Fixed by choosing Legendre's form by where the written roots are real: a
  cubic's half-line past its last root by w = (c − a)/(x − a) (`prefers_half_line`), a biquadratic with x² > p by
  w = p/x² (`prefers_outside`), and the interval of a quartic shifted by x = r + 1/s passed down (`interval_hint`);
  every elliptic answer must now be real at some point where the integrand and all written roots are
  (`covers_principal_domain`, else refused). The audit now finds 0 wrong and 0 missing in 6,026 answers (324,616
  points); 53 answers without parameters and 84 specialized changed form, none lost, all three tables otherwise
  unchanged (7,709, 40,902 and 33,431 solved, 0 wrong).

- **Elliptic integrals of the third kind** (`1/((x+3)*sqrt(x*(x-1)*(x-2)))`, `1/((x^2-3)*sqrt((x^2-1)*(x^2-4)))`,
  `sqrt(cos(x))/(2+cos(x))`): a new node `elliptic_pi(n, phi, m)` (SymPy's order), evaluated by Carlson's R_J (a
  pole inside the interval by the principal-value transformation) and differentiated exactly; in the reduction each
  simple pole off the branch points where the Legendre variable w is rational adds the kind 1/(1 − n·w), n = 1/w
  there, so trig poles through t = tan(A/2) are covered too. Rubi's suite: 7,709 solved without parameters (7,653
  before) and 40,902 with them specialized (40,237 before), 0 wrong; the 692 third-kind answers at a median of 0.35 of
  Rubi's size, 685 of 686 within twice it.

- **Elliptic integrals of roots of sin and cos** (`sqrt(cos(x))`, `1/sqrt(cos(x))`, `(1/cos(5+7*x))^(3/2)`,
  `cos(5+7*x)^(-1/2)*(2+2*cos(5+7*x))^2`): t = tan(A/2) for one linear argument A makes them algebraic for the
  elliptic routes, and t goes back as sin(A/2)/cos(A/2); every answer is checked over two periods of A. Rubi's suite
  with parameters specialized: 40,237 solved (37,824 before), 0 wrong; the 2,222 trig answers at a median of 0.80 of
  Rubi's size, 2,144 within twice it.
- **A wrong-answer gap closed:** a root of a quotient √(N/D), split as √N/√D, is wrong where both are negative, and
  the answer there has a complex amplitude, which the numerical check could not evaluate, so it passed
  (`sqrt(3*(1+x^2)/(1-x^2))/sqrt(4*x/(1+x^2))` for x < −1). Every elliptic answer is now checked, and at points where
  the integrand is real only through imaginary roots of quotients the answer must have been compared, else it is
  refused. This costs one correct answer without parameters (7,653 solved, 7,654 before).

- **Elliptic integrals of cube roots** (`(5+7*x)^(1/3)/sqrt(2+3*x)`, `x^4*(2+3*x^2)^(1/3)`,
  `(2+3*x)^(1/3)*(5+7*x)^(1/3)`, `x^2/((1-x)^(1/3)*(2-x)^(1/3))`): the one-base route now takes w = L^(1/N) for
  N = 3, 4 or 6 (`fourthroot.c` renamed `radicalbase.c`); two cube roots whose exponents agree mod 1 are joined into
  one quadratic base, and a denominator of both parities in u = x² is made even by its conjugate. Rubi's suite: 7,654
  solved without parameters (7,640 before) and 37,824 with them specialized (37,645 before), 0 wrong; the 165 cube-root
  answers all within twice Rubi's size, at a median of 0.32 of it.

- **Elliptic integrals of fourth roots of two bases** (`(2+3*x)^(1/4)*(5+7*x)^(5/4)`, `(5*x)^(7/2)*(2+3*x^2)^(1/4)`,
  `x^4*(2+3*x^4)^(1/4)`): R·B1^α·B2^β with α + β a half-integer goes through t⁴ = B2/B1, which makes x rational in t
  and leaves one square root of a binomial quartic; the answer comes back over the bases as written. In u = x², a
  fractional power of c·x becomes (c²·u)^(q/2) and the answer is written for x > 0 without |x|. Rubi's suite with
  parameters specialized: 37,645 solved (37,489 before), 0 wrong; without parameters unchanged at 7,640. The 396
  fourth-root answers so far at a median of 0.79 of Rubi's size, 382 within twice it.

- **Elliptic integrals of fourth roots** (`(5+7*x)^(1/4)/sqrt(2+3*x)`, `x^2/(2+3*x^2)^(1/4)`, `x^5*(2+3*x^4)^(1/4)`,
  `(3*x+5*x^2)^(1/4)`), new `fourthroot.c`: w = L^(1/4) for a linear base turns the integrand into square roots for
  the elliptic routes, and the answer comes back with w^k = L^(k div 4)·L^((k mod 4)/4); a base in x² goes through
  u = x² with the even and odd parts apart (the sign of x put back term by term), a quadratic base is shifted to an
  even one; every answer checked numerically. Rubi's suite: 7,640 solved without parameters (7,589 before) and 37,489
  with them specialized (37,298 before), 0 wrong; the 240 new answers at a median of 0.77 of Rubi's size, 230 within
  twice it.

- **Elliptic integrals of quartics with a rational root** (`1/sqrt(x*(x-1)*(x^2+1))`, `(11*x)^(3/2)*sqrt(2+3*x^3)`,
  four rational roots): x = r + 1/s turns the radicand into a cubic in s for the cubic routes, and s = 1/(x − r) goes
  back exactly on every interval (roots of fractions where a sign would otherwise be needed). Elliptic terms' locally
  constant factors fold to ±√(K²) when they are one sign; `surdfold.c` joins a product's fractions into one. Rubi's
  suite: 7,589 solved without parameters (7,569 before) and 37,298 with them specialized (37,196 before), 0 wrong; the
  81 targeted misses all answered, 80 within twice Rubi's size at a median of 0.41.

- **Elliptic integrals of radicands with a square factor** (`sqrt(x)*sqrt(3*x^2+5*x^4)`, `x^4/sqrt(2*x^2+3*x^5)`):
  U = h²·V is integrated as ±h·√V through the elliptic paths above, and the sign is put back: a number when it is
  the same wherever the integrand is real, otherwise ρ/(h·√V) itself, with the algebraic terms written over ρ (their
  root factors' product checked as values, not only as squares). Rubi's suite with parameters specialized: 37,196
  solved (37,078 before), 0 wrong; the 116 new answers all within twice Rubi's size, at a median of 0.34 of it.
  Without parameters: unchanged at 7,569.

- **Elliptic integrals of binomials a + b·x³ and a + b·x⁴ with irrational roots** (`1/sqrt(x^3+2)`, `x^4/sqrt(2-3*x^4)`):
  x = k·t with kⁿ = |a/b| makes the radicand a·(1 ± tⁿ), whose roots are rational. The integrand is split by
  exponent classes mod n so every integral in t stays over Q; an elementary class (a log, such as
  `1/(x*sqrt(2+3*x^3))`) goes to the square-root integrator. The answer comes back in x with exact radicals,
  constants folded into one monomial per term (`surdfold.c`), √(t + 1)·√(t² − t + 1) joined to √(a + b·x³) as Rubi
  writes it, and checked numerically. Radicals of several primes print as their product when each root is smaller
  (`2^(5/6) * 3^(3/4)`). Rubi's suite: 7,569 solved without parameters (7,564 before) and 37,078 with them
  specialized (36,824 before), 0 wrong; the 200 new elliptic answers at a median of 0.36 of Rubi's size, 189 within
  twice it.

- **Elliptic integrals of cubics with one rational root and a complex pair** (`sqrt(x)` beside `a + b*x^2`,
  `sqrt(7+11*x)/(2+5*x^2)^(5/2)`, `1/sqrt(x^3+1)`): u = √(±(x − r)) turns them into the even quartics above, and the
  answer comes back in x (fractions reduced, roots as written), checked numerically. Rubi's suite: 7,564 solved without
  parameters (7,498 before) and 36,824 with them specialized (36,323 before), 0 wrong; the new answers at a median of
  about 0.4 of Rubi's size, 498 of the 502 specialized ones within twice it.

- **Elliptic integrals of A + B·x² + C·x⁴ with C/A not a square** (and B > 0 with real roots in x², wherever the
  radicand is positive on the whole line): the reduction stays over Q with the kinds 1, x², x, and ∫ 1/ρ, ∫ x²/ρ are
  put back in Rubi's form with constants in (A·C)^(1/4) (`1/sqrt(2+3*x^4)` is
  `1/12 * 6^(3/4) * elliptic_f(2 * atan(1/2 * 24^(1/4) * x), 1/2)`). Rubi's suite without parameters: 7,498 solved
  (7,433 before), 0 wrong; the 65 new answers all within twice Rubi's size, at a median of 0.44 of it.

- **Elliptic integrals of A + B·x² + C·x⁴ with complex roots in x²** (C/A a rational square): Rubi's form
  φ = 2·atan(q·x), valid on the whole line (`1/sqrt(1+x^4)` is `1/2 * elliptic_f(2 * atan(x), 1/2)`). The third kinds
  at x² = ∓1/q² reduce to atan(c·x/ρ) and atanh(c′·x/ρ) terms. Identities are checked exactly, and F and E evaluate
  past π/2. The CLI also tries elliptic integrals after a refusal that is not a proof (an odd term beside them).
  Rubi's suite without parameters: 7,433 solved (7,367 before), 0 wrong; the 66 new answers at a median of 0.44 of
  Rubi's size, all within twice it.

- **Elliptic integrals of biquadratics:** `C·(x² − p)·(x² − q)` with rational p and q, in every sign configuration
  where it is real (`(1+x^2)/sqrt(1-x^4)` is `elliptic_e(asin(x), -1)`).
  - **How** (`elliptic.c` generalized): w is a rational function, the second kind is g = 1 − m·w, x/ρ is a third
    elementary kind, and the identity 4·w·(1 − w)·g/(w′²·U) = constant is checked exactly for every case.
  - **Shorter answers:** R folds to the constant ±√(R²) when its sign, decided exactly per real interval, is the
    same on all of them.
  - **Rubi's suite without parameters:** 7,367 solved (7,186 before; all 181 real such biquadratics), 0 wrong; the
    662 elliptic answers at a median of 0.66 of Rubi's size.

- **Elliptic integrals (first and second kind):** a square root of a cubic with three rational roots, written
  joined or apart, under powers or with poles at the branch points, now integrates in Legendre's form:
  `elliptic_f(phi, m)` and `elliptic_e(phi, m)`, with the proof kept as a `note:` line.
  - **How** (new `elliptic.c`): an exact linear system splits off the algebraic part and leaves (α + β·x)/ρ, which
    maps to F and E on the bounded interval where the radicand is positive. A locally constant factor built from
    the written roots makes it hold on every real interval. Exact identities are checked; constants are folded.
  - **Rubi's suite without parameters:** 7,186 solved (6,705 before; all 481 such integrals), 0 wrong; 468 of them
    within twice Rubi's size, median ratio 0.81. Third-kind integrals keep their proofs.
  - **Checks:** a C test differentiates random answers on the principal interval (`expr_eval` gains F and E through
    Carlson's R_F, R_D) and rejects a flipped sign; `tools/crosscheck_elliptic.py` checks every real interval
    with SymPy.
  - **Benchmark fix:** answers carrying a `note:` line were left out of the size comparison.

- **Answers in special functions:** where an integral has no elementary antiderivative, the answer now comes in
  erf, erfi, Ei, Si, Ci or the Fresnel integrals when one fits (`exp(x^2)`, `exp(a + b*x)/(c + d*x)^n`,
  `sin(a*x)/x`, `cos(a*x^2 + b)`), with parameters too (erf against erfi by the sign of a, as cases).
  - **Output:** without parameters, the special-function answer, then the proof as a `note:` line.
  - **How** (`paramexp.c`): under a linear exponent, the poles are moved down by parts to residues
    β·e^(w(ρ))·Ei(α·(x − ρ)), with Ci and Si for sin and cos. Under a quadratic exponent, r = Q′ + w′·Q + c and the
    square is completed. Elementary parts are exactly checked; the special-function terms come from these identities.
  - **Containment:** only for the integrand as given, never inside substitutions or integration by parts. New nodes:
    `EXPR_ERF` .. `EXPR_FRESNEL_C`, printed with SymPy's names.
  - **Checks:** a new `treediff.c` differentiates any tree. Random answers are differentiated and compared with
    their integrands, and the check is shown to catch erfi for erf. `crosscheck_sympy.py` and `bench_rubi.py`
    read the new functions and `note:` lines.

- **Limits with irrational growth ratios:** `(3^x + 5^x)^(1/x)` at inf is 5, `(2^(x+1) + 3^(x+1))/(2^x + 3^x)`
  is 3, `x^ln(3)/x` is inf. When Gruntz's rewrite needs ω^k with k irrational (ln 3/ln 5, e), the expansion
  switches to sparse series whose exponents are exact constants ordered by exact signs (new `gseries.c`); rational
  cases keep the dense series. Benchmark: 197 of 259 right (184 before), 0 wrong; the fuzzer with 2^x, 3^x, 5^x
  leaves: 600 cases, 0 disagreements.

- **Gruntz's algorithm for limits:** what the series refuse, essential singularities exp(pole) and log terms
  (`exp(x)/x^5` at inf, `x^x` at 0+, nested exponentials, `exp(exp(1))` as a value), now has a limit.
  - **How** (new `gruntz.c`, `limlower.c`): the most rapidly varying exponentials compared by recursive limits,
    x moved up with its set, one class rewritten as powers of ω, the expansion in ω with slower functions as letters,
    their signs and limits found one level down; powers with x in the exponent need a base proved positive.
  - **Soundness:** every coefficient read as the leading term or divided by is first proved nonzero by its sign,
    so a hidden zero is refused, never answered. Oscillation (`sin(x)/x` at inf), irrational ratios of growth
    rates (`3^x` against `exp(x)`) and negative bases with x in the exponent are refused with their reasons.
  - **Checks:** `bench/LIMITS.md` now also takes SymPy's test_gruntz.py: 259 limits, 184 right (102 before),
    0 wrong; `tools/crosscheck_limits.py` against SymPy on random expressions: 600 cases, 0 disagreements; a
    test hiding zeros (sqrt(x)^2 − x, exp(2x) − exp(x)^2) in divisors, powers −1, ln and sqrt, which found one
    unguarded path (a power −1, now proved like a divisor).
  - **Benchmark fix:** the previous table left out every limit containing a function (its filter tested a
    property object), so it covered 51 function-free limits only.

- **Limits and series:** `series "f" [point [order]]` gives Taylor, Laurent and Puiseux series with exact
  coefficients (`exp(1)`, `ln(2)`, `pi`) and the O-term; `limit "f" point [left|right]` reads the limit off the
  leading term on each side (different sides: "no limit", a proof).
  - **How** (new `limconst.c`, `series.c`, `limit.c`): coefficients in an exact field of letters for exp(g), π,
    ln p and tan(θ/2) with exact sin² + cos² = 1 and ln 4 = 2·ln 2, signs from exact rational interval bounds; series
    arithmetic with exact orders, Taylor compositions at the constant term, inverse functions by integrating their
    derivatives; the working precision doubles when leading terms cancel.
  - **Checks:** cases that tell designs apart, series of f′ against the derivative of f's series (exact), and
    `tools/bench_limits.py` (`bench/LIMITS.md`): of SymPy's asserted limits in our language, 35 of 51 right, 0 wrong,
    16 refused (11 need Gruntz's algorithm: essential singularities and log terms, next).

- **Polynomial systems:** `solve "x^2 + y^2 - 1, x - y"` solves a system with finitely many solutions over C:
  rational points and points in Q(√m) exactly, the others as `y = h(x), where q(x) = 0` with certified decimals of
  the real ones and a count of the rest.
  - **How** (new `polysys.c`, `gquot.c`): the grevlex basis, the quotient's multiplication matrices, a separating
    linear form whose minimal polynomial (by a Krylov sequence) is squarefree of degree D, x_v = h_v(t), q factored
    over Q; the radical (Seidenberg) only when no candidate separates, so multiplicities are dropped. Every component
    is certified exactly (each equation ≡ 0 modulo the factor, degrees summing to the number of solutions).
  - **Checks:** known cases (no shape position, a non-separating x + y, a triple point, Cyclic-3, a quartic), a
    property test from known rational points, and `tools/bench_polysys.py` (`bench/POLYSYS.md`): every count right
    (Katsura-2..6: 2^n; Cyclic-5: 70; dense systems: Bezout's bound) and every printed point satisfies its system;
    Katsura-6 in 16 s, Cyclic-5 in 0.16 s, where SymPy's `solve_poly_system` runs past 60 s from Katsura-5 on.
  - Infinitely many solutions, or more than 256, are refused with the reason.

- **Gröbner bases:** `groebner "f1, f2, ..." [--order lex|grlex|grevlex]` gives the reduced Gröbner basis over Q,
  the first step toward solving polynomial systems.
  - **How** (new `groebner.h`, `gpoly.c`, `groebner.c`, `gbio.c`): Buchberger's algorithm over Q with monic
    polynomials, sugar selection in degree orders and the normal strategy in lex, Gebauer–Möller's criteria, a final
    interreduction, and a deterministic budget that refuses rather than return a partial basis.
  - **Checks:** a slow certificate (every input and every S-pair reduces to 0, no criterion, and the basis is
    reduced) on about 180 random bases per seed in all three orders, equal staircase counts in lex and grevlex, and
    known bases (Cox, Little and O'Shea's grlex example, Cyclic-3, gcds, the unit ideal, linear systems).
  - **Beside SymPy** (`tools/bench_groebner.py`, `bench/GROEBNER.md`): 53 of 54 bases the same as SymPy's, exactly
    (Katsura-2..6, Cyclic-3..6, 20 random systems, grevlex and lex), none different; Katsura-7 (2.6 s) is past
    SymPy's 60 s, and its staircase has the expected 2^7 = 128 monomials. Katsura-6: 0.21 s against 11.3 s;
    Cyclic-6: 4.7 s against 46.7 s. Cyclic-7 is past the budget (it needs F4 or modular methods).

- **`--simplify` without parameters; impossible cases dropped.**
  - **`--simplify`** now also rewrites answers without parameters (the rational, square-root and exp/ln/sin/cos
    integrators), against the integrand as written: `1/cos(x)*(1-2/cos(x)^2)` gives `-sin(x) / (cos(x)^2)`,
    `(1+2*x)*(3+5*x)^3` gives `1/500 * (40x + 19) * (5x + 3)^4`. Full run without parameters: 5,854 of 6,539
    answers within twice Rubi's size (90%, was 88%), every verdict unchanged, 0 wrong, CPU 42 s -> 45 s; with
    parameters 25,936 (84%), median ratio 1.18. A rewrite is now checked as printed (read back by the parser), and
    the printer parenthesizes a negated divisor: `x / -2 * y` read back as (x/(−2))·y, which the first run caught as
    one wrong answer.
  - **Cases no values satisfy** are dropped: a key and its negative both positive (`b > 0 and -b > 0`, keys
    substituted at a special value), or a number with the wrong sign. Full symbolic run: 66 answers lose such a case
    (`if a > 0 and -a > 0` gone, `if a > 0 and -a < 0` now `if a > 0`), nothing else changed, 0 wrong.

- **`--simplify`: shorter answers, in Rubi's forms (parameters).** `integrate "<f>" --simplify` rewrites every answer
  with a set of rules and keeps a rewrite when it is shorter by the benchmark's own count and passes a numeric check:
  `(a+b*x^2)^(9/2)/x^12` gives `-1/11 / (a*x^11) * (b*x^2 + a)^(11/2)`, `sec(f*x)*(1-2*sec(f*x)^2)` gives
  `-sin(f*x) / (f * cos(f*x)^2)`, `(c+d*x)^10/(a+b*x)^4` is written in powers of `b*x + a` with `(a*d - b*c)^k`.
  - **How** (new `answersimp.c`, `answercost.c`, `answercheck.c`, `answerrules.c`, `answertrig.c`,
    `answerfactor.c`): constants dropped, products folded into roots, rational terms joined and written factored or
    in powers of the integrand's linear factors, tan(x/2) parts back in sin and cos, root ratios taken into logs.
    Each rule is an exact identity, and d/dx(new − old) is also checked at points satisfying the case's signs.
  - **Benchmark:** `tools/bench_rubi.py --symbolic --simplify` writes `bench/RUBI-SYMBOLIC-SIMPLIFIED.md`. Full run with
    parameters: 25,865 of 30,770 answers within twice Rubi's size (84%, was 76%), median ratio 1.40 -> 1.19; 22,714
    answers rewritten, every verdict unchanged, 0 wrong, no new timeout; CPU 625 s -> 786 s.
  - The default output is unchanged (golden and README examples, 0 differences).

- **No special-value lines where the integrand is undefined (parameters):** a special value now needs the integrand
  defined there. `sqrt(d+e*x)/sqrt(c*d^2-c*e^2*x^2)` no longer adds `if e = 0 and d = 0: sqrt(0) / sqrt(0) * x`
  (0/0 for every x), nor `1/(sqrt((b*c-b)/d+b*x)*sqrt(c+d*x))` an `if b = 0` line dividing by sqrt(0).
  - **How** (`paramint.c`): after the substitution, a zero divisor, zero to a negative power or ln(0) skips the value.
  - **Rubi with parameters kept (full run):** 648 answers lose 850 such lines, every one with an explicit sqrt(0)
    or division by 0 in it; nothing else changed, 0 wrong, CPU 626 s -> 625 s.

- **Answer size measured; merged square roots written shorter.**
  - **Benchmark:** `tools/bench_rubi.py` now records each solved answer's leaf count beside Rubi's and reports how many
    are within twice Rubi's size (grade A in Abbasi's independent CAS integration tests), and the median ratio.
    Before this change, with parameters: 23,216 of 30,770 within twice (75%), median ratio 1.42; without parameters:
    5,781 of 6,539 (88%), median 1.00.
  - **paramsqfree.c:** when several square roots were merged into one, the answer was multiplied by the ratio
    (roots as written)/(replacement). Now the terms with the merged root take the original roots in its place, with
    rational powers of their bases folded in: `sqrt(c+d*x)/sqrt(a+b*x)` gives
    `1/b * sqrt(d*x + c) * sqrt(b*x + a) + ...`, `x*exp(acosh(a*x))` gives
    `1/3*a*x^3 + (a^2*x^2 - 1) / (3*a^2) * sqrt(a*x - 1) * sqrt(a*x + 1)`. Exact identities for principal roots.
  - **After (full runs):** with parameters 23,525 within twice (76%), median ratio 1.40; 7,394 answers shorter or
    rewritten, all still solved, 0 wrong, no verdict changed; without parameters unchanged. A first version folded
    sqrt((b·d·x + ...)/d) as if d were not there: the judge caught 2 wrong answers.

- **exp of acosh and asinh (parameters):** `x^3*exp(acosh(a+b*x))`, `exp(acosh(1/(a*x)))/x^3`,
  `exp(-acosh(1/(a*x)))*x^2`, `x^2*exp(asinh(1/(a*x)))`.
  - **How** (`paraminv.c`): exp(k·acosh L) is written (L + sqrt(L − 1)·sqrt(L + 1))^k with the two roots apart,
    exact under principal branches also for L <= −1; exp(k·asinh L) for any rational L; negative k through the
    conjugate; when the rewritten integrand refuses as a whole, products are distributed over the new sums.
  - **Rubi with parameters kept (full run, 49,287 rows):** 94 newly solved, 0 wrong, no new timeout, the slowest
    0.01 s, earlier answers unchanged; the 9 special-value lines checked numerically.

- **Möbius roots (parameters):** `exp(atanh(a*x)/2)*x^2`, `exp(atanh(a*x)/2)*(1-a^2*x^2)^(3/2)`,
  `1/((6-3*e*x)^(1/4)*(2+e*x)^(3/4))`, `(a+b*x)^(1/4)/((c+d*x)^(1/4)*x^3)`.
  - **How** (`paramroot.c`, `paraminv.c`): roots of order >= 3 of a fraction (p + q·x)/(r + s·x) by u = L^(1/N), x
    rational in u, the answer grouped as Σ A(x)·L^(e/N); A^α·B^β of two linear bases with α + β whole joined as
    B^(α+β)·(A/B)^α; exp(k·atanh L) for fractional k written (1 + L)^(k/2)·(1 − L)^(−k/2).
  - **Rubi with parameters kept (full run, 49,287 rows):** 231 newly solved, 0 wrong, no new timeout, the slowest
    0.20 s, earlier answers unchanged; one more answered where the judge finds the integrand real nowhere
    (`cot(x)/(a^4-b^4*csc(x)^2)^(1/4)`, checked by hand); the 29 special-value lines checked numerically.

- **Odd trig and hyperbolic integrands over high-degree denominators (parameters):** `sin(c+d*x)^5/(a-b*sin(c+d*x)^4)`,
  `csc(c+d*x)^3/(a-b*sin(c+d*x)^4)`, `cos(c+d*x)^5/(a+b*sin(c+d*x)^3)`, `tan(x)^3/(a+b*cos(x)^3)`, and the sinh/cosh
  versions.
  - **How** (`paramsubst.c`): after t = tan(H), tan(H/2) and exp(H) refuse a rational integrand, u = cos H or sin H
    (cosh H or sinh H) for integrands odd in the other function, where the denominator in u is a binomial or an even
    quartic; the input's divisors that are even in z go along as hints in u.
  - **Rubi with parameters kept (full run, 49,287 rows):** 68 newly solved, 0 wrong, no new timeout, the slowest
    0.10 s, earlier answers unchanged.

- **Chebyshev's second case (parameters):** `(a+b*x^3)^(2/3)/x^6`, `1/(x^16*(a+b*x^4)^(1/4))`,
  `(a+b*x^2)^(1/3)/(c*x)^(11/3)`, `x^4*(a+b*x^3)^(1/3)`: x^m·(a + b·x^n)^p with (m + 1)/n + p an integer.
  - **How** (new `paramcheb.c`): t = ((a + b·x^n)/x^n)^(1/N) makes the integrand rational in t; the answer's fractions
    in t are reduced mod t^N = b + a·x^(−n) and written Σ A(x)·(a + b·x^n)^(e/N). Roots (c·x)^r are scaled to w = c·x
    first.
  - **Rubi with parameters kept (full run, 49,287 rows):** 168 newly solved, 0 wrong, no new timeout, the slowest
    0.43 s, earlier answers unchanged.

- **Hyperbolic functions under a root (parameters):** `cosh(e+f*x)/(a+b*sinh(e+f*x)^2)^(3/2)`,
  `sinh(e+f*x)*sqrt(a+b*sinh(e+f*x)^2)`, `tanh(x)/sqrt(a+b*cosh(x))`, `csch(e+f*x)^3*sqrt(a+b*sinh(e+f*x)^2)`
  (written with exp, as Rubi's problems read).
  - **How** (`paramsubst.c`): after t = exp(H) refuses an integrand with a root, u = cosh H and then u = sinh H, as
    u = cos H and sin H already were for trig: exp(±nH) = (cosh H ± sinh H)^n, the other function z eliminated
    through z² = u² ∓ 1 when the integrand is odd in it, u put back as (exp(H) ± exp(−H))/2.
  - **Rubi with parameters kept (full run, 49,287 rows):** 116 newly solved, 0 wrong, no new timeout, earlier
    answers unchanged.

- **Roots of a + b·tan (parameters):** `sqrt(a+b*tan(c+d*x))`, `1/(a+b*tan(c+d*x))^(3/2)`,
  `cot(c+d*x)^3*sqrt(a+b*tan(c+d*x))`, `sqrt(c+d*tan(e+f*x))*(A+B*tan(e+f*x)+C*tan(e+f*x)^2)/(a+b*tan(e+f*x))^2`,
  `(a+b*cot(c+d*x)^2)^(3/2)`, `(b*tan(c+d*x)^3)^(5/2)`, `cos(2*(a+b*x))^2/sqrt(c*tan(a+b*x)*tan(2*(a+b*x)))`.
  - **How** (`paramsubst.c`): under t = tan(H), s = sqrt(a + b·t) leaves a rational function over the even quartic
    (s² − a)² + b², which `paramtri.c` integrates over K(sqrt(a² + b²)) (Rubi's answers use sqrt(a ± i·b)). These were
    refused at once as slow; the refusal now keeps only the shapes that run for minutes: a general quadratic radicand
    (a + b·tan + c·tan²), and a denominator of degree 3 or more beside 1 + tan² with 8 or more parameters.
  - **Rubi with parameters kept (full run, 49,287 rows):** 427 newly solved, 0 wrong, no new timeout; 68 earlier
    answers changed: 48 take the tan route now (shorter, some with their sign cases split differently, still judged
    solved), and 20 lose the previous run's special-value lines at d = z = 0 (division by zero, fixed in
    `paramxmove.c` before its commit; the cached table had them).

- **x moved (parameters):** `x*tan(a+b*x+c*x^2) + b*tan(a+b*x+c*x^2)/(2*c)`, `(2*c*x+b)*tan(a+b*x+c*x^2)`,
  `sin(a+b/x^2)/x^3`, `cos(a+b/x)/x^4`, `sin(a+b/x)^2/x^3`, `sinh(a+b/x^2)/x^5` (hyperbolic functions written with exp).
  - **How** (`paramxmove.c`): when every route refuses, x is moved once. x = w − s, with s from a function's
    polynomial argument of degree n >= 2 (Tschirnhaus: no w^(n−1) term, so u = w^n applies), or x = 1/w when every
    argument is N/x^k with deg N <= k. Rational parts and like terms are joined (x·tan(Q) + b·tan(Q)/(2c) is one
    term w·tan(...)), the router integrates again, and w goes back with the arguments written in x.
  - **Also:** a substituted polynomial no longer prints a unit coefficient (`ln(abs(x^2 - a^2))`, was
    `ln(abs(1 * x^2 - a^2))`); 2,585 earlier answers change only in that.
  - **Rubi with parameters kept (full run, 49,287 rows):** 43 newly solved, 0 wrong, no new timeout; earlier
    answers otherwise unchanged.

- **x outside exp, sin and cos (parameters):** `x*sech(a+b*x)^2`, `x^2*sech(a+b*x)^3*sinh(a+b*x)`,
  `(c+d*x)/(a+a*cos(e+f*x))`, `x/(a*f^x+b*f^(-x))^2`, `x*(a+b*tan(c+d*x^2))^2`, `1/(sqrt(x)*(a+b*sec(c+d*sqrt(x))))`
  (hyperbolic functions written with exp, as Rubi's problems read).
  - **How** (`paramxparts.c`): by parts with x outside the functions as a spare letter X. G = ∫ h(X, x) dx with X a
    parameter, then ∫ f = G(x, x) − ∫ ∂G/∂X(x, x) dx; the rest goes back through the router, one degree lower in X.
    Function-free summands go to the rational route, and monomials x^k (x/x from a substitution) cancel first.
    It runs last, after every other route, and not inside u = F(L) (`paraminvsub.c`), so earlier answers stay.
    Also u^0 = 1 is retried after a refusal (Rubi's `(e + f*x)^0`), and u = x^n is retried with x^((m+1)/n − 1)
    written at once (`x/x` read as x outside exp).
  - **Rubi with parameters kept (full run, 49,287 rows):** 192 newly solved, 0 wrong, no new timeout; earlier
    answers unchanged except 21 that gained answers at special values (such as a = 0 or d = 0).

- **Symbolic bases (parameters):** `a^x`, `a^x*b^x*c^x`, `x^2*a^(3*x)`, `z^x/(a+b*z^x)`, `f^x/(a+b*f^(2*x))^2`,
  `1/(a*f^x+b*f^(-x))^3`, `sqrt(f^x)*(a+b*x)^2`, `d^x*sin(x)`, `1/sqrt(a^(2*x)-1)`.
  - **How** (`paramexpbase.c`): B^V = exp(V·L) with L a spare letter for ln B, integrated by the exp routes, put
    back as B^V and ln(B). Conditions Σ k·ln Bᵢ ≠ 0 become Π Bᵢ^k ≠ 1 (a − 1 != 0, a*b − 1 != 0), the special value
    ln b = 0 becomes b = 1, and each case states B > 0.
  - **Rubi with parameters kept (full run, 49,287 rows):** 31 newly solved, 0 wrong, no new timeout, earlier
    answers unchanged.

- **Fractional powers (parameters):** `sqrt(a+b*x^(1/3))`, `x^2*sqrt(b*x^(2/3)+a*x)`,
  `(a^2+2*a*b*x^(1/3)+b^2*x^(2/3))^(5/2)`, `(c*(a+b*x)^(2/3))^(3/2)`, `asin(a*x)^(3/2)/sqrt(c-a^2*c*x^2)`,
  `1/((c+a^2*c*x^2)*atan(a*x)^(3/2))`, `1/(sqrt(c+a^2*c*x^2)*sqrt(asinh(a*x)))`.
  - **How:** `paramroot.c` keeps a root whose base has roots in it as a root in u = L^(1/N) (only the inner roots
    set L and N). `paraminvdiv.c` integrates f = F'(g)·h(F(g)) with h rational in F^(1/q): F = w^q, the root of
    F's radicand a letter that must cancel, proportional roots merged first; ∫ h(w^q)·q·w^(q−1) dw, put back as
    F^(k/q).
  - **Rubi with parameters kept (full run, 49,287 rows):** 160 newly solved (130 nested roots, 30 inverse
    functions), 0 wrong, no new timeout, earlier answers unchanged.

- **Inverse functions beside roots and of tanh (parameters):** `(a+b*asin(c*x))*(d-c^2*d*x^2)^(3/2)/x^4`,
  `(d+c^2*d*x^2)^(3/2)*(a+b*asinh(c*x))/x^2`, `(d-c^2*d*x^2)^(3/2)*(a+b*acosh(c*x))/x^2`,
  `atanh(tanh(a+b*x))^(5/2)*x^2` (tanh written with exp, as Rubi's ArcTanh[Tanh[a + b x]] reads).
  - **How** (`paraminvalg.c`, `paraminv.c`): ∫ B_n = G0 + κ·F(g) (κ in K, F matched also through its log form
    ln|sqrt(g² ± 1) + g|) adds κ·F^(n+1)/(n+1) to the parts; roots proportional to F's radicand are merged onto it
    first (`param_merge_onto`); atanh(tanh(H)) = H before routing.
  - **Rubi with parameters kept (targeted judge, 9,799 rows):** 245 newly solved (223 atanh(tanh), 22 beside roots),
    0 wrong, no timeout, earlier answers unchanged.

- **Inverse functions to powers (parameters):** `x*(a+b*atan(c*x))^2`, `x^5*(a+b*atanh(c*x))^2`,
  `x*atanh(a*x)^2/(1-a^2*x^2)^2`, `1/((1-a^2*x^2)*atanh(a*x)^2)`, `asin(a*x)^2/x^3`, `(a+b*acosh(1/(c*x)))^3/x^3`.
  - **How** (`paraminvalg.c`): f = Σ B_k·F(g)^k read off the tree; the top power by parts, G·F^n − n·∫ G·F'·F^(n−1),
    the rest one power lower back through the router. For atan and atanh, G + C with C in K chosen so that 1 ± g²
    cancels (no new atan), or B_n = G' + κ·F' by limited integration adding κ·F^(n+1)/(n+1); the derivative dividing
    gives ∫ h(u) du at u = F(g).
  - Special values where F(g) = F(0) = 0 now integrate the rest alone (`if a = 0: 0`), so earlier answers gain
    special-value lines instead of `atan(0 * x)` ones; a leak in `paraminvsub.c`'s atan route is fixed.
  - **Rubi with parameters kept (targeted judge, 9,799 rows):** 193 newly solved, 0 wrong, no timeout; earlier
    answers' main lines unchanged.

- **Inverse functions beside roots by parts, and sums term by term (parameters):**
  `(a+b*asin(c*x))/(d-c^2*d*x^2)^(3/2)`, `acos(a*x)/(c+d*x^2)^(3/2)`, `x*(a+b*acosh(c*x))/(d-c^2*d*x^2)^(3/2)`,
  `(a+b*asin(c*x))/(d+z*x^2)^(7/2)`.
  - **How** (`paraminvalg.c`): f = A + B·F(g) with A and B algebraic (roots allowed), F read as a letter that must
    occur linearly; G = ∫ B one algebraic case, then G·F(g) + ∫ (A − G·F'(g)) through every route. Last among the
    inverse-function routes.
  - **Sums term by term** (`paramsum.c`): a sum the router refuses whole is integrated term by term, the cases the
    cross product of the terms' (contradictory ones dropped). u = x^n now also takes x^k out of fraction and
    polynomial nodes, so special values such as `(b*x^2)^(1/3)/x` at a = 0 integrate too.
  - **Rubi with parameters kept (targeted judge, 8,059 rows):** 362 newly solved, 0 wrong, no new timeout; earlier
    answers unchanged apart from added special-value lines.

- **u = x^n for any integrand (parameters):** `1/(x^7*sqrt(a+b*x^3))`, `x/sqrt(a+b*x^4)`,
  `x^5/((d+z*x^2)*sqrt(a+b*x^2+c*x^4))`, `x^5/((a+b*x^3)*(c+d*x^3)^(3/2))`, `x^3*(a+b*asin(c+d*x^2))`.
  - **How** (`parampow.c`): once every route refuses f, f = x^(n−1)·G(x^n) is read off the tree (the top-level
    monomials x^k and every exponent of x inside roots, powers and functions), and ∫ G(u)/(n·u) du goes back through
    every route: roots of polynomials in x^n become linear or quadratic roots, asin of a quadratic in x one of a line.
  - **Rubi with parameters kept (targeted judge, all 3,937 rows refused for a non-linear root, 2,000 other
    refusals, 1,500 solved):** 742 newly solved, 0 wrong, earlier answers unchanged; one new timeout,
    `(a+b*x^2+c*x^4)^(3/2)/(x^3*(d+z*x^2))`, whose integral in u (a double and a simple pole beside sqrt(Q)) spends
    its time in Euler's rational part.

- **Even quartic denominators (parameters):** `1/(a+b*x^2+c*x^4)`, `(d+f*x+g*x^2+h*x^3)/(a+b*x^2+c*x^4)`,
  `1/(1+a*x^2+x^4)`, `1/(a+b*(d+z*x)^2+c*(d+z*x)^4)`.
  - **How** (`paramtri.c`): a part c·v⁴ + b·v² + a (v = x + σ) splits into odd and even parts. The odd part is a
    quadratic in u = v². The even part is closed-form by Δ = b² − 4ac: two quadratics v² − r over sqrt(Δ) for Δ > 0,
    the pair v² ± t·v + m (m = sqrt(a/c), t = sqrt(2m − b/c)) for Δ < 0.
  - **Cases:** the answer depends on the signs of Δ, a·c and b·c together, so the case machinery takes joint terms
    (one form per sign combination, impossible ones such as Δ < 0 with a·c < 0 left out).
  - **Fixes found on the way:** a root of a line with a parameter below, sqrt(c/b + x), put back x = (u² − p)·den/q
    instead of (u²·den − p)/q (hidden until now: the integral in u was refused); a case repeating one sign and
    contradicting another freed that sign twice.
  - **Not yet:** sextic and octic trinomials (`1/(a+b*x^3+c*x^6)`), general cubics, dense quartics.
  - **Rubi with parameters kept (targeted judge, 4,826 rows):** 563 newly solved, 0 wrong, 0 timeouts, earlier
    answers unchanged.

- **Unsplit denominators scaled to parameter-free ones (parameters):** `1/(a*x^3-b)`, `1/(a+c*x^4)`, `1/(x^4-a^4)`,
  `x^2/(a+b*(c+d*x)^3)`, `(5*x^2-7*a*x+11*a^2)/(x^3-6*a*x^2+11*a^2*x-6*a^3)`.
  - **How** (`paramscale.c`): after the direct route and u = (x + s)^n refuse, x = ρ·w − σ makes the part c·ρ^n·Q(w)
    with Q free of parameters, integrated by the univariate integrator and put back. ρ is a monomial in the parameters
    when the ratios allow (no cases), else for a binomial (±c0/c)^(1/n) by the sign of c0/c, the root of the whole
    quotient so that it is real and positive in its case.
  - **Speed:** gcds with a one-term polynomial are immediate (a special value b·x³ took minutes in nested contents).
  - **Not yet:** trinomials such as `1/(a+b*x^2+c*x^4)` (factors over sqrt(b^2 - 4ac)), general cubics.
  - **Rubi with parameters kept (targeted judge, 4,826 rows):** 994 newly solved, 0 wrong, 0 timeouts, earlier
    answers unchanged.

- **Unsplit denominators by u = (x + s)^n (parameters):** `x^3/(a+b*x^2+c*x^4)^2`, `x^7/((d+z*x^2)*(a+b*x^2+c*x^4))`,
  `1/(x*(a+b*x^4+c*x^8))`, `1/((d+z*x)*(a+b*(d+z*x)^2+c*(d+z*x)^4)^3)`.
  - **How** (`parampow.c`): when a factor of degree >= 3 is unsplit, f(v − s) with v = x + s (s = 0 or Tschirnhaus's
    shift) is tested for v^(n−1)·G(v^n); then u = v^n lowers the degree n-fold, the input's written factors carried
    as hints. Even integrands such as `1/(a+c*x^4)` still need factoring over an extension.
  - **Rubi with parameters kept (targeted judge, 2,526 refused rows, 500 solved):** 449 newly solved, 0 wrong.

- **exp of inverse functions and atan by substitution (parameters):** `exp(atanh(1/(a*x)))/x^2`,
  `exp(n*atan(a*x))/(c+a^2*c*x^2)^3`, `exp(asin(a*x))*x`, `x*atan(a*x)^3/(1+a^2*x^2)^2`.
  - **How:** u = atan(L) joins asin .. acosh: f·dx becomes a polynomial in sin u and cos u (declined when it is not:
    atan(x)² needs polylogarithms). exp(c·F(L)) factors, c any constant (a letter n too), are kept as exp(c·u).
    exp(k·atanh L) for odd k and non-polynomial L is sqrt(1 + L)/sqrt(1 − L), normalized as several roots.
  - **Branches:** exp(acosh L) is still excluded (L − sqrt(L² − 1) for L ≤ −1), and sqrt((1 + L)/(1 − L)) is not
    used for atanh (wrong across the cut); the judge caught both in a first version.
  - **Rubi with parameters kept (targeted judge, 6,948 refused inverse rows, 1,000 solved):** 532 newly solved,
    0 wrong, earlier answers unchanged.

- **Roots of trig expressions under tan(H/2) (parameters):** `cot(c+d*x)^2/sqrt(a+a*sec(c+d*x))`,
  `cos(x)*sqrt(a+a/cos(x))`, `sqrt(z^2+y^2*sin(x)^2)/sin(x)`, `tan(x)^2/sqrt(a+b*cot(x)^2)`.
  - **How:** under t = tan(H/2) a radicand is a ratio of quadratics, normalized to one root by the several-roots code
    (a + a·sec H = 2a/(1 − t²)). Roots that are all half-angle squares still go to the half-angle route.
  - **Also:** a factor written beside a root that shares a factor with the radicand is cancelled first
    (`sqrt(b-b*x^2)/(1-x^2)` = b/sqrt(b − b·x²)); the several-roots rational part is built over coprime bases (no gcd
    of large powers); its Euler-quartic guard also counts 1 + t² from dx/dt.
  - **Fixed:** the spare letter for cos H could be a parameter used only inside a root (z in sqrt(z² + ...) was lost).
  - **Rubi with parameters kept (targeted judge, 8,294 affected rows):** 1,683 newly solved, 0 wrong, no solve lost; 4
    timeouts refuse at once, 1 secant row is a new timeout.

- **Modular gcd for small dense cases:** Brown's modular gcd now also runs from main degree 6 when the dense images
  are at most 1,000 points. A gcd of degree 8 in x over a, b and one root letter (after Euler's substitution, from
  `cot(c+d*x)/(a+b*sec(c+d*x))^(3/2)`) spent minutes in the PRS's nested contents; it now takes milliseconds. Three
  Rubi rows that timed out after the several-roots change refuse at once again.
- **Benchmark:** Rubi with parameters kept: 23,169 of 49,287 solved (was 17,434 at the modular-gcd commit), 0 wrong.

- **Several square roots, normalized to one (parameters):** `sqrt(a+b*x)*(c+d*x)^(5/2)`,
  `1/((a+a*x)^(7/2)*(c-c*x)^(7/2))`, `x^(3/2)*sqrt(b*x+c*x^2)`, `x^2*(a+b/x)^(5/2)`, `sqrt(2-b*x)/x^(5/2)`,
  `sqrt(b*x^2)`.
  - **How** (`paramsqfree.c`): when every square root is a factor of the product, sqrt(N/D) = ρ·sqrt(N·D)/D. Each
    N·D is split into square·² squarefree by Yun's decomposition, the odd parts are multiplied, and that product is
    split again. If one radicand of degree ≤ 2 is left, the integrand is rewritten with it and the answer
    multiplied by (the roots as written)/(their replacement), whose square is a constant. The radicand keeps its
    content and sign: 1 − x², not x² − 1, so it stays real where the integrand is.
  - **Guard:** a radicand with an x-term beside a quadratic divisor with parameters is declined. After the shift,
    Euler's substitution meets a quartic it cannot split, through slow gcds. These used to refuse at once and still
    do.
  - **Fixes found on the way:**
    - **A missing condition:** `1/(x*sqrt(a+b*x))` now says `b != 0`. At b = 0 the answer is ln|x|/sqrt(a), and the
      substitution u = sqrt(a + b·x) needs b ≠ 0. The benchmark never set b = 0.
    - **Printing:** division by a rational function is now parenthesized; `/ (1) / (x)` read back as one division
      too many.
    - **Impossible cases:** cases that ask one key to be both positive and negative are dropped, and repeated signs
      merged. They came from the quadratic path splitting again on a product key such as b·d.
  - **Benchmark (targeted):** the judge on 6,849 refused root rows gives 2,303 newly solved, 0 wrong, 0 timeouts,
    and 1,000 solved algebraic rows stay solved.
- **exp of inverse functions, and proportional radicands (parameters):** `exp(2*atanh(a*x))*x^2`,
  `exp(atanh(a*x))/(c-a^2*c*x^2)^5`, `x^3*exp(asinh(a+b*x))`, and inverse functions with cofactors like
  `asin(c*x)^2*sqrt(d-c^2*d*x^2)`.
  - **exp(k·atanh L)** is ((1 + L)/(1 − L))^(k/2). For k odd and L a polynomial, the odd half is
    sqrt(1 − L²)/(1 − L), since 1 − L > 0 on the domain. **exp(k·asinh L)** is (L + sqrt(L² + 1))^k. The result goes
    to the root paths.
  - **exp(acosh L) is not rewritten:** under principal branches it is L + sqrt(L − 1)·sqrt(L + 1), which is
    L − sqrt(L² − 1) for L ≤ −1, where it is still real. The judge caught the shorter form wrong there (9 rows) before
    release.
  - **Proportional radicands** (`paramratio.c`): a root of κ·Q beside one of Q, as a factor of a product, is written
    over Q and the answer multiplied by (sqrt(κ·Q)/sqrt(Q))^e, which is locally constant. It is used in the router
    and in the u = F(L) substitution, where cofactors (d − c²d·x²)^(k/2) are rewritten onto 1 − c²x².
  - **The reduction's rational part** is now integrated apart from its root part, and the two are joined. Euler's
    substitution had swelled the polynomial in `(b*x^2-3)*exp(3*asinh(a*x+b))` to powers of 11, and the property
    test's double-precision check lost to the cancellation. 13 earlier answers print shorter.
  - **Benchmark (targeted):** the benchmark's judge on 8,480 inverse-function rows, 1,327 rows with different
    radicands and 600 solved rows gives 1,097 newly solved, 0 wrong. The solved rows are all still solved. The full
    table is refreshed at the next full run.
- **Half-angle squares with parameters:** `sqrt(a+a*cos(x))`, `(a+a*sin(c+d*x))^(3/2)`, `1/sqrt(a-a*cos(x))`,
  `(a-a*sin(x)^2)^(3/2)` and products like `sqrt(a+a*sin(x))*sqrt(c-c*sin(x))`, with no sign cases.
  - **How:** a base κ·(1 ± cos θ), κ·(1 ± sin θ) or κ·(1 − sin² θ) is a constant times a square w², with
    w = cos(θ/2), sin(θ/2), sin(θ/2) ± cos(θ/2) or cos θ, so sqrt(B)/w is locally constant. When f is a product in
    which sqrt(B) has effective exponent e, ∫ f = (sqrt(B)/w)^e · ∫ f|_(sqrt(B) = w). The integral in θ/2 goes to the
    exp/sin/cos paths. A root inside a sum is declined.
  - **Order:** it runs after the t = tan and u = sin or cos substitutions, which give odd cases more simply.
  - **A bug the targeted judge caught before release:** the first version used each root node's own exponent, not
    its effective exponent in f, so 1/sqrt(B) came out twice the answer (463 wrong in 1,494 rows). The property
    test now writes roots in quotients too.
  - **Benchmark (targeted):** the benchmark's own judge on the 1,494 half-angle rows and 300 solved trig rows
    gives 864 newly solved, 0 wrong. The 300 are unchanged, apart from one added special-value line (a = −b, now
    also solved). The full symbolic table is refreshed on the next full run, expected near 18,298 of 49,287.
- **Faster multivariate gcd:** Brown's dense modular algorithm (`mpolymod.c`) before the pseudo-remainder sequence.
  - **How:** images mod word-size primes, recursively by evaluating the last letter, interpolating, and normalizing
    each image to the leading coefficient's gcd. An unlucky prime or point is caught by its leading monomial. The
    images are joined by the Chinese remainder theorem, and the result is certified by exact division over Q.
    Anything else falls back to the PRS.
  - **When it runs:** where the PRS swells. That is a main-letter degree of 10 or more (every PRS over 0.1 s in Rubi's
    timeouts), at most 6 letters, and few enough dense points. Otherwise the PRS runs, including for its own
    contents.
  - **Speed:** on the gcds captured from timeouts, 57 s becomes 4 s (7 s to 0.05 s each).
  - **Benchmark:** with parameters kept, Rubi goes from 17,412 to 17,434 of 49,287 solved, 0 wrong. Timeouts go
    from 59 to 33, and CPU from 829 s to 567 s. Every answer solved before prints the same. Plain and specialized
    Rubi do not reach this code.
- **Odd powers of sin and cos with roots, and tidier case lists (parameters):**
  - **u = cos H or sin H:** integrands with a root, odd in sin H or in cos H, such as `cos(x)^5/(a+b*sin(x))^(3/2)`
    and `sin(x)^3*sqrt(a+b*cos(x))`. The other function is a spare letter z with z² = 1 − u², eliminated from the
    product of the rational factors and dx; each root's base must be even in z.
  - **Repeated lines:** a special value reached in two orders (`b = 0` then `d = 0`, and `d = 0` then `b = 0`)
    prints once, in the text and in `ps_integrate_cases`. This applies to 300 of the solved Rubi answers.
  - **Equal cases:** two sign cases with the same answer merge into one, keeping key ≠ 0 as a condition unless
    another condition implies it.
  - **Benchmark:** with parameters kept, Rubi goes from 17,229 to 17,412 of 49,287 solved, 0 wrong. Plain and
    specialized Rubi do not reach this code and were not rerun.
- **Roots of tan, sec and exp expressions with parameters, and even radicands:** `1/sqrt(a+b*tan(c+d*x)^2)`,
  `tan(x)^3*sqrt(a+b*tan(x)^2)`, `tan(x)^6/(a+b*sec(x)^2)^(5/2)`, `sqrt(a+b*exp(x))`, and the algebraic
  `1/((d+f*x^2)*sqrt(a+c*x^2))`.
  - **Roots in the substitutions:** t = tan(H) and t = exp(H) now keep a root of an expression in the functions as a
    root of its image in t. The algebraic integral in t then goes to the linear or quadratic root path.
  - **Even radicands Q = α·x² + γ with another even factor:** s = sqrt(Q) for the odd part and w = x/sqrt(Q) for the
    even part make the integral rational. 1/((1 + x²)·sqrt(a + b·x²)) becomes ∫ dw/(1 + (a − b)·w²) where Euler's
    substitution met a quartic.
  - **Quick refusals:** a root with parameters of a linear or general quadratic expression in tan, with 1 + tan² left
    over (`sqrt(a+b*tan(x))` needs sqrt(a ± i·b)), is refused at once instead of timing out.
  - **Benchmark:** with parameters kept, Rubi goes from 16,625 to 17,229 of 49,287 solved, 0 wrong. Plain and
    specialized Rubi verdicts are unchanged.
- **Powers of inverse functions with parameters:** asin, acos, asinh and acosh of a linear argument to any power,
  times a polynomial and the matching square root, such as `asin(c*x)^2`, `x*acosh(c*x)^2`, `acos(a+b*x)^3` and
  `asin(c*x)^2/sqrt(1-c^2*x^2)`.
  - **How:** u = F(L), with L = sin, cos, sinh or cosh of u and the square root cos, sin, cosh or sinh of u, each
    nonnegative on F's range. f·sqrt(R) is first written A + B·sqrt(R) in x, so the root's negative powers cancel
    against dx. The integral in u goes to the exp/sin/cos path, and sin(k·u), cos(k·u) and exp(k·u) go back through
    (cos u + i·sin u)^k and (L + sqrt(R))^k.
  - **Answers by powers of F:** `x * asin(c*x)^2 + 2 / c * sqrt(-c^2*x^2 + 1) * asin(c*x) - 2x`.
  - **Benchmark:** with parameters kept, Rubi goes from 16,358 to 16,625 of 49,287 solved, 0 wrong. Plain and
    specialized Rubi verdicts are unchanged.
- **Inverse functions with parameters, by parts:** one asin, acos, atan, asinh, acosh or atanh to the first power
  times a rational function, such as `x*atan(a*x)`, `x^2*asin(c*x)`, `acosh(c*x)`, `atanh(c*x)/x^2` and
  `(d+z*x^2)*(a+b*atan(c*x))`.
  - **How:** ∫ B·F(g) = G·F(g) − ∫ G·F'(g) with G = ∫ B rational. F' is rational for atan and atanh (1 − g² written
    (1 − g)(1 + g), so its factors are kept), and one square root of a quadratic for the others, which goes to the new
    quadratic-root path. acosh's derivative is g'/sqrt(g² − 1) on its whole real domain.
  - **asin forms:** E2's arctangent becomes asin also when sqrt(−α) lies in K (`sqrt(1-c^2*x^2)` gives
    `asin(c * x) / c`), but only when sqrt(γ) is known positive. With γ = a², a < 0, the rewrite would be wrong: the
    benchmark caught 21 such answers before release, and the property test now generates that radicand.
  - **Printing:** -(-k·F) prints as k·F, not `--k * F`.
  - **Benchmark:** with parameters kept, Rubi goes from 15,806 to 16,358 of 49,287 solved, 0 wrong. Plain and
    specialized Rubi verdicts are unchanged.
- **Square roots of quadratics with parameters, reduced first:** multiple poles and polynomial parts are taken out
  before Euler's substitution, such as `sqrt(a+b*x+c*x^2)/(d+z*x)^5` (was a timeout, now 0.03 s) and
  `sqrt(b*x+c*x^2)/x^6`, which is now one algebraic answer.
  - **How:** ∫ N/(D·y) = (U/D⁻)·y + ∫ V/(D*·y), from one linear system over K solved fraction-free (Bareiss) and
    checked exactly. Q's own factors go into D⁻, since poles at branch points have no log part. The rest has simple
    poles only.
  - **Simpler answers:** `x^3*sqrt(a+b*x^2)` is one case instead of two equal ones. Conditions implied by another
    are dropped, and the discriminant b² ≠ 0 reads b ≠ 0.
  - **Benchmark:** with parameters kept, Rubi goes from 15,573 to 15,806 of 49,287 solved, 0 wrong. Timeouts go from
    107 to 60, and CPU from 1,581 s to 820 s. Plain and specialized Rubi verdicts are unchanged.
- **Roots with parameters, stage 4b:** one square root of a quadratic, such as `1/sqrt(a+b*x^2)`,
  `x^3*sqrt(a+b*x^2)`, `1/sqrt(a+b*x+c*x^2)` and `(A+B*x)*sqrt(a+b*x+c*x^2)/x^3`, in cases by sign.
  - **How:** Euler's substitutions, after completing the square: E1 when the leading coefficient α > 0, E2 when the
    constant γ > 0. A root not in K, such as sqrt(b), becomes a new letter assumed positive and is put back through
    the conjugate. Δ ≠ 0 is a condition, and Δ ≡ 0 (`sqrt(b*x^2)`) is refused.
  - **Textbook answers:** the algebraic part is written A + B·sqrt(Q), and E2's arctangent as
    `asin(sqrt(-b) * x / sqrt(a))`, exact on the whole domain.
  - **Fixes:** division by a fraction printed as `x / 1/2` (read back as x/2) now prints `x / (1/2)`. When the new
    letter meets a pole of the answer, the integral is redone with the letter tied to its value.
  - **Faster contents:** multivariate contents test exact division before each gcd and fold a large polynomial
    (a determinant) in after the coefficients when it is the larger. Some integrands went from 20 s to 0.15 s.
  - **Benchmark:** with parameters kept, Rubi goes from 13,985 to 15,573 of 49,287 solved, 0 wrong. Timeouts go from
    26 to 107: rational functions in t with 6 or more letters, where the multivariate gcd is the cost. Plain and
    specialized Rubi verdicts are unchanged.
- **Roots with parameters, stage 4a:** roots of one linear expression, such as `x*sqrt(a+b*x)`,
  `1/(x*sqrt(a+b*x))` (cases by the sign of a, and `a = 0`), `(a+b*x)^(1/3)*x` and `sin(a+b*sqrt(x))`.
  - **How:** u = L^(1/N) makes the integrand free of roots, the whole parameter integrator runs in u, and u is put
    back with square-root answers written as A + B·sqrt(L).
  - **Benchmark:** with parameters kept, Rubi goes from 12,258 to 13,985 of 49,287 solved, 0 wrong. Plain and
    specialized Rubi verdicts are unchanged.
- **exp, sin and cos in denominators with parameters:** `1/(a+b*cos(c+d*x))`, `tan`, `sec`, `(a+b*tan(c+d*x))^2`,
  `1/(a+b*exp(c+d*x))`, with cases and special values (`a = b`).
  - **When it applies:** every argument is a multiple of one linear `c + d*x` and x appears nowhere else.
  - **How:** t = exp, tan or tan of half the argument makes the integrand rational in t (t = tan when the integrand
    is unchanged by adding π, which keeps sec² and 1/(a + b·cos²) simple). The input's divisors are passed as
    factor hints, and `ln(exp(u))` and `atan(tan(u))` are written as u.
  - **Faster fraction arithmetic:** Henrici's smaller gcds for products and sums, and no gcd for powers. Building
    such integrands went from 12–20 s to 0.01 s, which removed 177 of 203 timeouts.
  - **Benchmark:** with parameters kept, Rubi goes from 6,005 to 12,258 of 49,287 solved, 0 wrong. Plain and
    specialized Rubi verdicts are unchanged.
- **Parameters, stage 3:** exp, ln, sin and cos with parameters integrate.
  - **exp, sin and cos:** `x^2*exp(a*x)`, `x*sin(a*x)`, `exp(a*x)*sin(b*x)`, `sin(a*x)*cos(b*x)`, each with its
    conditions and special values. They are read as complex exponentials over K(i)(x), one Risch differential
    equation per exponential, and written back in sin/cos.
  - **ln:** one ln argument with its powers (`x^2*ln(a*x+b)`, `ln(a*x)/x`), by Liouville's levels with limited
    integration over K.
  - **No elementary antiderivative:** where none exists for general parameter values (`sin(a*x)/x`,
    `ln(x)/(a+b*x)`), the answer says so as a refusal, not a proof, since special values can be elementary.
  - **Checks:** every solution is checked exactly. Property tests check derivatives on integrands built to be
    elementary.
  - **Benchmark:** with parameters kept, Rubi goes from 4,712 to 6,005 of 49,287 solved, 0 wrong. Plain and
    specialized Rubi verdicts are unchanged.
  - **Crash fixed:** a zero rational integrand (cosh·sinh's cancelled terms, `ln(a*x)/x`) indexed a 0 × 0 system;
    found by the benchmark, where it showed as timeouts.
- **Integrals with parameters, polished:**
  - **Special values.** A condition such as `a != 0` or `a - b != 0` that can be solved for one letter is now
    integrated there too, two levels deep: `1/(a*x+b)` adds `if a = 0 and b != 0: x / b`, and `1/((x+a)*(x+b))` adds
    `if a = b: -1 / (x + b)`.
  - **Factored denominators.** `-1 / (2*b * (b*x + a)^2)` replaces `-1/2 / (b^3*x^2 + 2*a*b^2*x + a^2*b)`, and
    coefficients read `/ (c*g - d*f)^3`.
  - **C API.** The opaque `ps_cases` is returned by `ps_integrate_cases`, which gives every answer with its full
    condition (`"a > 0"`, `"a = 0 and b != 0"`). See `examples/parameters.c`.
  - **Tests.** The property test checks answers at special values too (36 to 43 per seed).
- **Parameters, stage 2: rational integration over Q(a, b, ...).** `integrate` takes rational functions in x and
  parameters. The answer is printed in cases when it depends on a sign (`if a > 0: atan(x / sqrt(a)) / sqrt(a)`,
  `if a < 0: ...`), followed by the conditions every case needs (`provided a != 0`). `--assume "a > 0, b < 0"`
  picks the case and drops the conditions it settles, and a sign that every term agrees on is decided without
  asking (`1/(x^2+b^2+1)` is one atan). Hermite reduction and the partial fractions are one linear system over
  Q[a, b, ...] (Horowitz–Ostrogradsky), solved fraction-free with a shared determinant and checked as a polynomial
  identity. The denominator is split along the factors the input writes (`(x+a)*(x+b)`). Each part has a closed
  form: c·ln for linear factors, κ·ln|P| when the numerator is κ·P', and for quadratics two logs, one atan, or
  cases by the sign of the discriminant (exact multivariate square roots). A factor of degree 3 or more that the
  input does not split is refused when it has parameters, as factoring over them is not supported yet; without
  parameters it goes to the usual integrator (`(a+b*x)/(x^3+2)`). The log forms record the quadratic's leading
  coefficient as a condition (`1/(a*x^2+b*x+c)` needs `a != 0` for its log case).
  - **Faster multivariate gcd:** a modular univariate path; the gcd with the coefficients when one side's letters
    are a subset of the other's; the heuristic gcd for up to 3 letters; merge-based addition; and in-place exact
    division. A Rubi-shaped integrand went from over 60 s to 0.15 s.
  - **New benchmark mode:** `tools/bench_rubi.py --symbolic` runs Rubi's problems with their parameters kept and
    judges the case that applies at two specializations ([bench/RUBI-SYMBOLIC.md](bench/RUBI-SYMBOLIC.md)). Of
    49,287 distinct integrands, 4,712 are solved, 0 wrong, 0 timeouts. Of the rest, 10,831 have only
    exp/ln/sin/cos, 11,950 only roots, 3,276 only inverse functions and 17,452 a mixture, all together with
    parameters (the next stages); 986 have an unsplit factor of degree 3 or more with parameters in it.
  - **Test leak fixed:** a pre-existing leak in a test (`test_reg_integrate_trager`) is fixed, so the suite reports
    0 leaks.
- **Parameters, stage 1:** letters other than x (not e or i) are parameters. `simplify` and `differentiate` take
  rational functions in x and the parameters exactly, over Q(a, b, ...)(x): `(x^2-a^2)/(x-a)` is `x + a`, and the
  derivative of `(a*x+b)/(c*x+d)` is `(a*d - b*c) / (c^2*x^2 + 2*c*d*x + d^2)`. New multivariate polynomials
  (`mpoly.c`) with a recursive gcd bounded by evaluation, reduced fractions (`pfrac.c`), and output that reads back
  to itself. Two letters together are an error, never a product (`ax`: write `a*x`). Every other action refuses
  parameters with a reason, for now. A property test checks each parametric result against the univariate engine at
  random values of the parameters. No Rubi verdict changed.
- **SymPy comparison on 1,000 problems with SymPy 1.14.0** (was 200 with 1.11.1), in bench/RUBI.md: on a seeded
  sample of the single-variable problems, polysolver solves 779 and proves 152 non-elementary, 0 wrong, in 3.4 s of
  CPU; SymPy solves 539 (8 more in special functions), 17 wrong (such as 0 for ∫ 1/(1 + x^8)), 421 without an answer
  (124 of them at the 20 s limit), in 3,684 s. The benchmark no longer counts an answer it cannot evaluate as wrong
  (9 of SymPy's Piecewise answers): it is its own verdict, "answer not evaluable".
- **Branch cuts by the standard convention:** where an integrand with asin .. atanh is real only through a branch cut,
  the answer is now checked under the convention of Mathematica, SymPy and mpmath (asin, acos, atanh of t > 1 from
  below, of t < -1 from above), with ln|z| read as the modulus and atan(z) as the principal value for complex z. It
  used to have to hold under C's signed zero as well, which mixes sides: in `x^4*acos(2x)^2` C's acos(2) flips sign
  while sqrt(1 - 4x^2) does not, so right answers were refused. Answers that are still wrong through a cut stay
  refused (`x*exp(acosh(2+3x))` for x < -1). Rubi with parameters 35,411 solved (was 34,990), branch-cut refusals
  547 -> 126; plain 6,662 solved (was 6,635); 0 wrong, no earlier answer changed. Inverse hyperbolic answered 74%
  (was 67%).
- **Inverse functions by parts:** an inverse function of any other argument (`x*atan(x^2)`, `asin(sqrt(x))`,
  `x*acosh(x^2)`), or one the substitution u = arc(L) refuses, goes by parts like ln(H): G·arc(g) − ∫ G·g'·arc'(g)
  with G = ∫ B free of logs, or c·arc(g)^(k+1)/(k+1) when the derivative divides. The rest is algebraic, and a proof
  for it proves the integral (`x*asinh(1/(5*x^3))` leaves Chebyshev's |x|/sqrt(25x^6 + 1)). Checked at 25 points on
  both sides of the branch cuts. Rubi: 6,635 solved (was 6,521), 1,279 proved (was 1,257); with parameters 34,990
  solved (was 34,768), 14,367 proved (was 14,081); 0 wrong, no earlier answer changed. Inverse trig answered 83%
  (was 78%), inverse hyperbolic 67% (was 62%). The benchmark now counts a proof as wrong only when Rubi's elementary
  answer differentiates back: Rubi records 0 for problems it has no answer to (`x*ArcTanh[Sinh[x]]`).
- **Inverse functions, checked better:** the answer through u = asin(L) .. atanh(L) is checked at 7 to 16 points over the
  function's real domain to a relative 1e-4 of the integrand's own size (values near a pole up to 1e15 count; a finer
  tolerance tripped on expanded (x + 5/7)^4 cancelling in doubles), and only where the integrand is real through a
  branch cut on both sides of the cut, with its own reason when that alone fails. Two linear roots whose product is
  k·(1 - L^2) are joined first (`asin(x)/(sqrt(1-x)*sqrt(1+x))`), and u is recognised by its argument: an answer for
  atan(5x) that contains atan(sqrt(77)·x/7) used to collect that as u (refused by the old check, never answered wrong).
  Self-check failures with these functions 465 -> 6. Rubi with parameters: 34,768 solved (was 34,625), 14,081 proved
  (was 14,050); plain 6,521 solved (was 6,519); 0 wrong, and 212 answers shorter.
- **Inverse trig and hyperbolic functions:** `asin`, `acos`, `atan`, `asinh`, `acosh` and `atanh` are parsed, and
  integrate when every one is the same function of one argument L = (a·x + b)/(c·x + d): u = asin(L) (and so on)
  makes x rational in sin u and cos u (or e^u) and sqrt(k·(1 - L^2)) a multiple of cos u, the trig or exp
  integrators do the rest, and the answer comes back collected by powers of u (`x*asin(x)`,
  `atan(x) -> x * atan(x) - 1/2 * ln(abs(x^2 + 1))`, `atanh(1/(2x))`); proofs carry over (`asin(x)/x`). Answers
  are checked inside the real domain and, where the integrand is also real through a branch cut, on both sides of
  the cut, or refused. The benchmark converts ArcSin .. ArcCsch. Rubi: 8,603 problems in our language (was 8,186),
  6,519 solved (was 6,358), 1,257 proved (was 1,234); with parameters 56,594 in language (was 46,850), 34,625
  solved (was 31,708), 14,050 proved (was 10,465); 0 wrong, and no earlier answer changed.
- **Powers of numbers:** `13^(2+3x^2)`, `x*(1/2)^x` and `4^x/2^x` integrate over Q(ln β)(x), all bases powers of
  one β: the Risch equation y' + k·ln(β)·v'·y = a is solved exactly as a polynomial in 1/ln(β), so
  `∫ x*13^x = (x/ln(13) - 1/ln(13)^2)*13^x`, and when the series cannot stop by the degree bound the integral
  is proved non-elementary (`13^x/x`, `13^(2+3x^2)`); exponents in 1/(x - c) (`13^(2+3/x)/x^3`) go through
  u = 1/(x - c) first. Rubi: 6,358 solved (was 6,353); with parameters 31,708 solved (was 31,655), 10,465
  proved (was 10,332), 0 wrong; Exponentials answered 77% (was 53%).
- **Arguments with a pole:** when every exp, sin and cos argument is a polynomial in one u = 1/(x - c)
  (`exp(2 + 3/(5+7x)^2)`, `exp(11 + 13*(2+3x)/(5+7x))`, `sin(2 + 3/x)`), the integral is taken in u
  (x = c + 1/u, dx = -du/u²) and put back with the arguments as `2 + 3/(7x + 5)`; proofs carry over, so
  `exp(1/x)` and `x^3*cos(2+3/x)` are proved non-elementary instead of refused. Rubi: 6,353 solved (was
  6,344); with parameters 31,655 solved (was 31,613), 10,332 proved (was 10,172), 0 wrong.
- **Roots of sin and cos together:** when u = tan, sin or cos of g·x all leave a root of an expression in
  sqrt(1 ± u²) (`sqrt(cos(x))*sqrt(2+2*sin(x))`, `sin(x)^(3/2)/cos(x)^(3/2)`, `sqrt(sin(x)*tan(x))`), the half
  angle u = tan(g·x/2) makes sin and cos rational and the roots roots of rational functions of u; proofs carry
  over (`sqrt(sin(x))*sqrt(cos(x))`). Rubi: 6,344 solved (was 6,315); with parameters 31,613 solved (was
  31,445), 10,172 proved (was 9,968), 0 wrong.
- **Roots of quotients where two imaginary roots cancel:** sqrt(P/Q) is split as sqrt(P)/sqrt(Q), equal only
  where P/Q > 0; when the integrand is real elsewhere too (`x^(7/2)/sqrt(2+3/x)` on (-3/2, 0),
  `cos(x)^(3/2)*(2+2/cos(x))^(3/2)`) and that answer fails the check, the integral is taken again with
  sqrt(P·Q)/|Q|, exact wherever Q ≠ 0. The numeric check treats a radicand whose imaginary part is rounding
  noise as real (cpow(-0.31, 2) has Im ≈ -1e-17, which flipped csqrt and failed correct answers such as
  ∫ sqrt(x)·sqrt(3x+5x^2)), and integration by parts simplifies an algebraic rest before integrating it.
  Rubi with parameters: 31,445 solved (was 30,857), self-check failures 35 (was 569), 0 wrong; the plain
  run unchanged.
- **Shifted arguments under a root:** when every exp, sin and cos argument is a multiple of one c + d·x
  (`sqrt(2+2*sin(5+7x))`, `cos(5+7x)^3/(2+3*sin(5+7x))^(3/2)`), the integral is taken in u = c + d·x and
  put back (`sqrtsubst.c`); only k·x was taken before. Rubi with parameters specialized: 30,857 solved
  (was 26,573), 9,968 proved (was 5,608), 0 wrong; the plain run 6,315 solved (was 6,312).
- **Benchmark with parameters:** `tools/bench_rubi.py --params` runs the Rubi problems that have symbolic
  parameters, each specialized once (a = 2, b = 3, c = 5, ..., m = 2, n = 3, p = 1/2), into
  `bench/RUBI-PARAMS.md`; `--sample N` runs a seeded sample. Proofs there are never confirmed by Rubi's
  generic answer, and a refutation needs Rubi's specialized answer to differentiate back.
- **Fixes it found:** integer powers of fractions are rational functions (`(2+3/x)^3`, `1/(2+3/x)^2`
  used to be rejected even by `simplify`); a square root with a square factor and a constant rest
  (`sqrt(3*x^2)`, `sqrt(5*(2+3x)^2)`) keeps |h| (it failed its self-check: the sign was lost).
- **Benchmark:** `tools/bench_rubi.py` runs Rubi's test suite (72,678 integrals) and checks every
  answer by differentiation and every non-elementary proof against Rubi's answer; results in
  `bench/RUBI.md`.
- **Square roots:** a radicand that is never positive (`sqrt(-9-4x^2)`, `sqrt(-(3x+2)^2)`) is refused
  with that reason; such integrals used to fail a self-check or get a complex-valued answer.
- **Several square roots:** up to four independent radicands in one expression (`sqrt(x)*sqrt(x+1)`,
  `1/(sqrt(1+x)+sqrt(1-x))^2`) simplify, differentiate and integrate (`sqrtfield.c`). The integrand
  splits by products of roots, each piece a one-root integral when its product has degree 2 or
  less once square factors are taken out, with the roots put back unmerged: sqrt(x)·sqrt(x+1) is
  -sqrt(x²+x) for x < -1. One root with a square factor integrates the same way
  (`1/sqrt(x^3-5x^2+3x+9)`, (x-3)²·(x+1)). The answers' algebraic parts are put back in canonical
  form (`atan(sqrt(x))`, not `atan(sqrt(3)*sqrt(x)/sqrt(3))`). Rubi benchmark: 5,194 solved (was
  4,613), 0 wrong.
- **Chebyshev's theorem:** square roots of binomials x^j·(a + b·x^n) of any degree. ∫ x^m·(a + b·x^n)^p
  is elementary exactly when (m+1)/n or (m+1)/n + p is an integer: then a substitution makes it
  rational (`x^2/sqrt(x^3+1)`, `x^11*sqrt(x^4-2)`, `sqrt(x^4+x)`), otherwise the answer is a proof of
  non-elementarity (`1/sqrt(x^3+1)`, `sqrt(1-x^4)`), the first proofs for square roots. Definite
  integrals of those give the number with that note. Rubi benchmark: 5,348 solved (was 5,194), 302
  proved non-elementary (was 101), 0 wrong.
- **Square roots of rational functions:** `sqrt(P/Q)` becomes sqrt(P)/sqrt(Q), equal wherever it is real
  (also where P and Q are both negative), with the signs chosen so the roots are real where the
  quotient is positive (`sqrt(x/(1-x))` uses `sqrt(x)` and `sqrt(1-x)`; `sqrt(-1/x)` is `1/sqrt(-x)`).
  `sqrt(1/x)`, `sqrt((x+1)/(x-1))` and `1/(x*sqrt(1/x+1))` integrate. Roots of roots now have their own
  message. Rubi benchmark: 5,380 solved (was 5,348), 0 wrong.
- **u = x^n:** a square root of a polynomial in x^n, times x^(n-1) and a function of x^n, is integrated
  in u = x^n at a lower degree (`x/sqrt(x^4+x^2+1)`, `x*sqrt((1-x^2)/(1+x^2))`); proofs in u hold in x
  (`x/sqrt(x^6+1)`). Rubi benchmark: 5,465 solved (was 5,380), 0 wrong.
- **Printing:** a sum on the right of a minus or under a negation keeps its parentheses: `ln(x) - (x + 1)`
  used to print as `ln(abs(x)) - x + 1`, which reads back differently (no golden or benchmark output
  had that shape). A leading minus on the right folds into the operator (`a - 2 * ln(...)`, not
  `a + -2 * ln(...)`), and a zero residue no longer leaves a `0 * ln(...)` term (90 golden outputs).
- **exp under a square root:** integrands built from exp(k·x) and square roots (hyperbolic functions
  included) are integrated in u = e^(g·x), over u > 0, where squares without a positive root leave the
  root (sqrt(1 + sinh²x) is cosh x, `sqrt(1 + ((exp(x)-exp(-x))/2)^2)` integrates to `1/2 * exp(x) - 1/2 / exp(x)`); proofs carry over (sqrt(sinh x)). Rubi benchmark: 5,537
  solved (was 5,465), 303 proved (was 302), 0 wrong.
- **sin and cos under a square root:** integrands built from sin(k·x), cos(k·x) and square roots are
  integrated through u = tan, sin or cos of g·x (`sqrttrig.c`), each an isomorphism of differential fields
  onto Q(u)(sqrt(1 ± u²)); `(1-3*tan(x))/sqrt(4+3*tan(x))`, `sqrt(cos(2*x))*cos(x)`, `sqrt(1+sin(x))`
  integrate and `sqrt(cos(x))` is proved elliptic. Rubi benchmark: 5,635 solved (was 5,537), 304 proved
  (was 303), 0 wrong.
- **RootSums put back** through u = e^x, tan, sin or cos (`rootsum_map_terms`): `sqrt(tan(x)^2+2*tan(x)+2)`
  integrates. Rubi benchmark: 5,648 solved (was 5,635), 0 wrong.
- **Absolute values:** `sqrt(h^2)` is |h| through sign roots |p| = sqrt(p²), the answer keeping the root
  (`sqrt(x^2)` → `1/2x * sqrt(x^2)`), valid between the roots of h; definite integrals split at the
  rational roots (`sqrt((x-1)^2)` on [0, 2] is 1). |cos| and |sin| integrate through the other maps
  (`sqrt(1-sin(x)^2)`), and every trig map is tried for the shortest answer. Rubi benchmark: 5,783 solved
  (was 5,648), 0 wrong.
- **Substitutions for square roots with exp, ln, sin or cos:** u = sqrt(a·x + b) (`exp(sqrt(x))`,
  `ln(x)^2/x^(5/2)`, `tan(sqrt(x))/sqrt(x)`) and u = ln(x) for G(ln x)/x (`1/(x*sqrt(4 + ln(x)^2))`), the
  integral in u by Risch, the algebraic or the rational integrator; `cos(x)/sqrt(x)` and `sqrt(x)*exp(x)`
  are proved non-elementary. Rubi benchmark: 5,836 solved (was 5,783), 314 proved (was 304), 0 wrong.
- **Real forms of even-quartic RootSums:** RootSum(c4·t⁴ + c2·t² + c0, ...) from rational and square-root
  integrals becomes ln and atan with nested radicals (`rootreal.c`), so `1/(x^4+3x^2+1)` and
  `1/(x^4+x^2+2)` have real antiderivatives and exact definite values (`1/(x^4+x^2+2)` on the whole line
  is `1/14 * sqrt(-14 + 28 * sqrt(2)) * pi`). 137 of Rubi's 254 RootSum answers are now written this way.
  An atan's sum factor is printed with a positive leading term (7 golden outputs, equal values).
- **Fractional powers:** `x^(1/3)`, `(1-x^3)^(2/3)`, `((1+x)/(1-x))^(1/4)` and other powers B^(p/q) of one
  rational base integrate through y = B^(1/N) (`fracpow.c`): when B, after a power of x, is a product of at
  most two linear powers in x^k, w = x^k is rational in a root s of a Möbius function, and the integrand
  becomes rational in s. Also tried: a shift x = t + c, u = B (`(2x-3)*(x^2-3x)^(2/3)`), several bases in
  one product combined (`(1+x)^(1/3)*(1-x+x^2)^(1/3)`), and t = L^(1/M) for roots of a linear L inside
  other roots (`(1+x^(1/4))^(1/3)/sqrt(x)`, and now `sqrt(1+sqrt(x))`). Chebyshev's theorem proves
  c·x^m·(a + b·x^n)^p non-elementary for any rational p (`(1+x^3)^(1/3)`). Answers are checked by
  differentiation to about 1e-6 at 3 points or more where the integrand is real, placed by the roots of
  its polynomials (so `(x-20)^(1/3)` is checked above 20); otherwise they are refused. Printing:
  `x^(1/3)` without parentheses around x, `/ (3x)` instead of `/ 3x`, which read back as (…/3)·x, and
  parentheses around a fraction under a power. Rubi benchmark: 6,072 solved (was 5,836) and 371 proved
  (was 314), 0 wrong; 79% answered (was 75%).
- **Roots of roots:** an inner root of a linear or Möbius radicand becomes a power of t = V^(1/M)
  (`sqrt(1+x+sqrt(x))`, `1/sqrt(2+sqrt(1+sqrt(x)))`, `sqrt(1/x+sqrt(1+1/x))`), and an inner square root
  of a quadratic is removed by the conic's rational parametrization (`sqrt(1+sqrt(1+x^2))`,
  `sqrt(x-sqrt(x^2-1))`). The integral in t goes back to the root integrators one level less nested; t is
  put back whole (`x + sqrt(x^2 + 1)`), because the expanded form loses 8 digits in doubles. The
  numeric check shrinks its step near branch points and samples X(t_i). Printing: `a * -b` is `-a * b`.
  Rubi benchmark: 6,122 solved (was 6,072), 0 wrong; 80% answered.
- **Shorter answers over an inner sqrt(Q):** with one outer root W = sqrt(c + d·sqrt(Q)), the algebraic
  part is written in powers of W, in the shortest of the windows (W, W³), (1/W, W) and (1/W³, 1/W):
  `sqrt(1+sqrt(1+x^2))` gives `2/3x / sqrt(1 + sqrt(1 + x^2)) + 2/3x * sqrt(1 + sqrt(1 + x^2))` (was 237
  characters) and `x/(sqrt(1+x^2)*sqrt(1+sqrt(1+x^2)))` gives `2 * sqrt(1 + sqrt(1 + x^2))`. 7 Rubi answers
  are now at about Rubi's length, and one more problem is solved (6,123).
- **Fix:** `canonicalize` leaked when it refused a power of a rational function (`((x+1)/x)^(3/2)`);
  the new sample points reach it.
- **Pseudo-elliptic integrands:** u = R/B^(1/N) makes f·dx = u^s·T(u^N) du rational for R = x, a linear factor, or
  the tangent line of B at a rational pole of f, decided exactly by a linear system for T (`1/((2-x^2)*(x^2-1)^(1/4))`,
  `1/((1+x)*(1-x^3)^(1/3))`, `1/(x*(x^2-3*x+2)^(1/3))`). Integrands that fit nothing whole are split: a sum into one
  S·B^p (`(1-x^6)^(2/3) + (1-x^6)^(2/3)/x^6`), even and odd parts, or partial fractions, each piece integrated
  alone (a piece's proof proves nothing). Rubi benchmark: 6,154 solved (was 6,123), 0 wrong.
- **Cube roots of even quadratics:** k/((x² + c)·(a + b·x²)^(1/3)) with a > 0 and b·c = 9a or −3a (genus 1,
  poles at irrational points, beyond any substitution) by four closed forms scaled to the coefficients,
  checked like any answer: `1/((3-x^2)*(1+x^2)^(1/3))`, `1/((1+x^2)^(1/3)*(9+x^2))`. All 11 such Rubi rows; 6,162 solved, 0 wrong.
- **Powers of monomials:** (c·x^m)^(p/q) is folded to c^(p/q)·x^(m·p/q) before integrating, for m odd (real for x > 0
  only) or m·p/q an even integer, and the answer is checked against the original integrand: `1/(1+(x^3)^(2/3))` is
  `atan(x)`, `1/(1+4*(x^6)^(1/3))` is `1/2 * atan(2x)`. Rubi benchmark: 6,166 solved, 0 wrong.
- **ln of algebraic functions by parts** (`sqrtparts.c`): f = A + Σ B_i·ln(H_i), all algebraic, integrates as
  Σ G_i·ln(H_i) + ∫ (A − Σ G_i·H_i'/H_i) when each G_i = ∫ B_i is algebraic: `ln(x+sqrt(1+x^2))`, `x*ln(x)/sqrt(x^2-1)`,
  `x^2*ln(-1+4*x+4*sqrt(x^2-x))`, `ln(sqrt((x+1)/x)+1)`. Rubi benchmark: 6,203 solved, 0 wrong.
- **Algebraic antiderivatives under roots of any degree** (`algpart.c`): ∫ b·sqrt(U) = Q·sqrt(U), Q rational, decided by
  a linear system for Q' + Q·U'/(2U) = b (`(2+5*x^4)*sqrt(2*x+x^5)`, `(x^4-1)/(1+x^4)^(3/2)`, `1/cos(x)^(3/2) + sqrt(cos(x))`).
  **Powers of x by parts** (`sqrtparts.c`): ∫ x^k·g = x^k·G − k·∫ x^(k−1)·G when g has x only inside exp, sin or cos
  (`x/cos(x)^(3/2) + x*sqrt(cos(x))`, `x^2*sqrt(exp(x))`, the sinh/cosh/sech/csch pairs). Rubi benchmark: 6,255 solved, 0 wrong.
- **Trager's log part under one root of degree >= 3** (`trager.c`): after the split b·y = (Q·y)' + P/(D·y), residues ±sqrt(s),
  s rational, give g = sqrt(s)·A + B·y from the linear conditions A + B·Z ≡ 0 (mod D^m), Z² ≡ U/s, m up to 12, and the
  coefficients from an exact identity: `(1+x)/((2-x)*sqrt(1+x^3))`, `(2-2*x-x^2)/((2+x^2)*sqrt(1+x^3))` (atan),
  `(1+x^2)/((1-x^2)*sqrt(1+x^4))`, `sqrt(1+x^4)/(1-x^4)`. Rubi benchmark: 6,273 solved, 0 wrong.
- **Residues at infinity** (`pell.c`): for even deg U with a square leading coefficient and no finite poles, Pell's
  equation A² − B²·U = κ is solved as the Padé problem Ã − B̃·S = O(t^(2m)), S the series of sqrt(U) at infinity,
  m up to 24: `x/sqrt(x^4+10*x^2-96*x-71)` (m = 8), `(1+4*x)/sqrt(9+120*x+64*x^2+64*x^3+64*x^4)`. Rubi benchmark: 6,275 solved, 0 wrong.
- **Residues in quadratic fields** (`trager.c`): where s = ρ²/U is quadratic over Q on a factor with a square norm, the
  residues are ±sqrt(X) ± sqrt(Y), X, Y = (u ± sqrt(N))/2 rational, and each component is a class of its own (y/sqrt(X)
  at its places is ρ/(X + (s − u)/2), joined across factors by the CRT): `sqrt(1-x^4)/(1+x^4)`,
  `x^2/(sqrt(x^4-1)*(1+x^4))`, `x/((x^3+8)*sqrt(x^3-1))`. Rubi benchmark: 6,278 solved, 0 wrong.
- **ln with sin/cos:** u = ln(a·x + b) when sin, cos and exp see x only through it (`lnsubst.c`: x = (e^u − b)/a, the
  integral in u by Risch or exponential sums, e^(k·u) = L^k back; `sin(ln(x))`, `1/(x*(1+sin(ln(x))))`), and the ln terms
  B·ln(H)^k by "the derivative divides" (B = c·H'/H with c rational, decided exactly in the tan(H) field:
  `ln(cos(x))*tan(x)`, `tan(x)/ln(cos(x))`) or by parts when ∫ B has no logarithms (`cos(x)*ln(sin(x))`,
  `ln(tan(x))/cos(x)^4`); a proof for the rest after parts is one for the whole (`ln(x)*sin(x)`, `ln(sin(x))*sin(x)^2`).
  The ln-parts of `sqrtparts.c` now take cofactors with exp, sin and cos. Rubi benchmark: 6,312 solved, 373 proved, 0 wrong.
- **Elliptic proofs:** under one square root of degree 3 or more, a nonzero rest P·dx/y without residues after Hermite
  reduction and the logarithms (Trager's finite residues, Pell's at infinity) proves the integral non-elementary: the
  x^j·dx/y with j ≤ 2g − 1 (and j ≠ g, j ≤ 2g for even degree) are independent modulo exact differentials, and an
  elementary integral of a differential without residues is algebraic. The split's bounds now allow these rests
  (deg Q ≥ −1, deg P ≤ deg D + 2g − 1, + 1 for even degree). `1/sqrt(x*(1-x)*(2-x))`, `1/((x+1)*sqrt(x^3+1))`,
  `1/((x-2)*sqrt(x^3+1))`, `(1+x)/sqrt(x^4+1)`, `1/sqrt(2+cos(x))`. Rubi benchmark: 6,312 solved, 1,154 proved
  (was 373, every one confirmed by Rubi's special functions), 0 wrong.
- **Mazur's bound for the third kind** (`mazur.c`): for a squarefree cubic, or a quartic with a rational root made a
  cubic by t = 1/(x − r), whose residues sit at rational points, the residues of one square class d (U(a) = d·q²) give
  the point Σ n·(a, q) on the twist d·y² = U; with no order up to 12 it has infinite order (Mazur: rational torsion has
  order ≤ 12), the residue divisor is not torsion and the integral is not elementary. The group law is exact over Q.
  `1/((x+2)*sqrt(x^3+1))`, `1/((x-2)*sqrt(x^4-1))`, `1/((3+cos(x))*sqrt(2+cos(x)))`; `(1+x)/((2-x)*sqrt(1+x^3))`
  still integrates ((2, 3) has order 6 on y² = x³ + 1). Rests without residues are now also recognized when D | P
  (poles whose residues are all 0) and, for quartics, in t = 1/(x − r) where the places at ∞ are finite
  (`sqrt(8*x-8*x^2+4*x^3-x^4)`). Rubi benchmark: 6,312 solved, 1,234 proved (was 1,154), 0 wrong.
- **README examples tested:** `tools/readme_examples.py`, part of `make check`, runs every
  `$ ./polysolver` example in README.md's console blocks (157) and compares the output exactly.

## 0.1.0

The first packaged release.

- **Library:** one public header, `polysolver.h`, with the whole API prefixed `ps_` (`PS_` for
  macros and enum constants). The static library defines only `ps_` and `psi_` symbols, and the
  shared library exports only `ps_` ones, so programs can use any other names.
- **Build:** a portable Makefile (GMP found with pkg-config, `PREFIX`/`DESTDIR`, `install`,
  `uninstall`, `dist`) and CMake (`find_package(polysolver)`, `polysolver::polysolver`), both
  installing the header, static and shared libraries, the CLI and `polysolver.pc`.
- **Layout:** `src/`, `include/`, `cli/`, `tests/`, `tools/`, `examples/`.
- **Engine:**
  - simplification, factoring over Q, exact and certified real roots;
  - linear algebra over Q;
  - integration:
    - rational functions (Hermite, Lazard–Rioboo–Trager, closed-form RootSums);
    - exp, ln, sin, cos and tan through the Risch algorithm, with proofs of non-elementarity;
    - one square root of a quadratic, including conics without a rational point;
  - definite integrals with exact limits, atan jump corrections and a quadrature check, on
    rational, π-multiple and infinite bounds.
