# Rubi benchmark

polysolver 0.1.0 (28137ff) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --sympy 200`.

*ours* counts the problems in our input language (variable x, no symbolic parameters, floats or I). *solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 138 | 127 | 1 | 0 | 10 | 0 | 0 | 0 | 0 | 0 | 0 | 93 | 0.5 |
| 0 Independent test suites / Bondarenko Problems | 35 | 34 | 18 | 9 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 0.2 |
| 0 Independent test suites / Bronstein Problems | 14 | 14 | 7 | 4 | 0 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 50 | 35 | 0 | 0 | 15 | 0 | 0 | 0 | 0 | 0 | 0 | 70 | 0.2 |
| 0 Independent test suites / Hearn Problems | 284 | 173 | 150 | 13 | 1 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.6 |
| 0 Independent test suites / Hebisch Problems | 7 | 7 | 1 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 14 | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 88 | 81 | 3 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.3 |
| 0 Independent test suites / Stewart Problems | 376 | 347 | 338 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 97 | 1.2 |
| 0 Independent test suites / Timofeev Problems | 705 | 551 | 466 | 10 | 0 | 74 | 0 | 0 | 0 | 0 | 1 | 0 | 86 | 2.3 |
| 0 Independent test suites / Welz Problems | 99 | 59 | 39 | 1 | 0 | 19 | 0 | 0 | 0 | 0 | 0 | 0 | 68 | 4.2 |
| 0 Independent test suites / Wester Problems | 9 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 5359 | 3985 | 1106 | 0 | 268 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 24.3 |
| 2 Exponentials | 965 | 142 | 93 | 14 | 3 | 32 | 0 | 0 | 0 | 0 | 0 | 0 | 77 | 0.5 |
| 3 Logarithms | 3088 | 119 | 81 | 14 | 5 | 19 | 0 | 0 | 0 | 0 | 0 | 0 | 84 | 0.4 |
| 4 Trig functions | 22634 | 691 | 568 | 35 | 8 | 80 | 0 | 0 | 0 | 0 | 0 | 0 | 88 | 3.1 |
| 5 Inverse trig functions | 4630 | 122 | 23 | 11 | 0 | 88 | 0 | 0 | 0 | 0 | 0 | 0 | 28 | 0.5 |
| 6 Hyperbolic functions | 5079 | 521 | 420 | 31 | 6 | 64 | 0 | 0 | 0 | 0 | 0 | 0 | 88 | 2.2 |
| 7 Inverse hyperbolic functions | 6581 | 175 | 76 | 5 | 0 | 94 | 0 | 0 | 0 | 0 | 0 | 0 | 46 | 0.8 |
| 8 Special functions | 1949 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| **all** | 72678 | 8603 | 6521 | 1257 | 23 | 801 | 0 | 0 | 0 | 0 | 1 | 0 | 91 | 41.4 |

## Beside SymPy 1.11.1 (seeded sample of 200, 20 s CPU each for SymPy)

| engine | solved | answer in special functions | proved non-elementary | wrong | real nowhere (not judged) | no answer |
|---|---|---|---|---|---|---|
| polysolver | 152 | - | 32 | 0 | 0 | 16 |
| SymPy | 100 | 1 | - | 1 | 2 | 96 |

CPU on the sample: polysolver 0.9 s, SymPy 1221 s (less 0.24 s of Python start-up a call).

SymPy's wrong answers: `1/(x^3*sqrt(9 - 4*x^2))`
