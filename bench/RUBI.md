# Rubi benchmark

polysolver 0.1.0 (ba5e218) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --sympy 200`.

*ours* counts the problems in our input language (variable x, no symbolic parameters, floats or I). *solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as x^(1/3)). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 125 | 107 | 1 | 0 | 15 | 2 | 0 | 0 | 0 | 0 | 0 | 86 | 0.4 |
| 0 Independent test suites / Bondarenko Problems | 35 | 31 | 5 | 3 | 0 | 23 | 0 | 0 | 0 | 0 | 0 | 0 | 26 | 0.1 |
| 0 Independent test suites / Bronstein Problems | 14 | 14 | 3 | 3 | 0 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 43 | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 27 | 1 | 0 | 0 | 26 | 0 | 0 | 0 | 0 | 0 | 0 | 4 | 0.1 |
| 0 Independent test suites / Hearn Problems | 284 | 168 | 121 | 13 | 1 | 33 | 0 | 0 | 0 | 0 | 0 | 0 | 80 | 0.6 |
| 0 Independent test suites / Hebisch Problems | 7 | 7 | 1 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 14 | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 86 | 74 | 3 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 90 | 0.3 |
| 0 Independent test suites / Stewart Problems | 376 | 336 | 291 | 0 | 0 | 37 | 7 | 0 | 0 | 0 | 1 | 0 | 87 | 1.2 |
| 0 Independent test suites / Timofeev Problems | 705 | 488 | 319 | 4 | 0 | 132 | 33 | 0 | 0 | 0 | 0 | 0 | 66 | 1.7 |
| 0 Independent test suites / Welz Problems | 99 | 59 | 12 | 1 | 0 | 21 | 25 | 0 | 0 | 0 | 0 | 0 | 22 | 4.2 |
| 0 Independent test suites / Wester Problems | 9 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 5359 | 2857 | 0 | 0 | 2207 | 280 | 0 | 0 | 0 | 15 | 0 | 53 | 19.0 |
| 2 Exponentials | 965 | 142 | 69 | 14 | 3 | 49 | 7 | 0 | 0 | 0 | 0 | 0 | 61 | 0.5 |
| 3 Logarithms | 3088 | 119 | 32 | 11 | 5 | 71 | 0 | 0 | 0 | 0 | 0 | 0 | 40 | 0.4 |
| 4 Trig functions | 22634 | 691 | 395 | 26 | 8 | 262 | 0 | 0 | 0 | 0 | 0 | 0 | 62 | 2.8 |
| 5 Inverse trig functions | 4630 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 6 Hyperbolic functions | 5079 | 521 | 312 | 22 | 6 | 181 | 0 | 0 | 0 | 0 | 0 | 0 | 65 | 2.0 |
| 7 Inverse hyperbolic functions | 6581 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 8 Special functions | 1949 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| **all** | 72678 | 8186 | 4612 | 101 | 23 | 3080 | 354 | 0 | 0 | 0 | 16 | 0 | 58 | 33.3 |

## Beside SymPy 1.11.1 (seeded sample of 200, 20 s CPU each for SymPy)

| engine | solved | answer in special functions | proved non-elementary | wrong | real nowhere (not judged) | no answer |
|---|---|---|---|---|---|---|
| polysolver | 108 | - | 2 | 0 | 0 | 90 |
| SymPy | 110 | 2 | - | 0 | 3 | 85 |

CPU on the sample: polysolver 0.7 s, SymPy 1005 s (less 0.25 s of Python start-up a call).
