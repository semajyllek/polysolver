# Rubi benchmark

polysolver 0.1.0 (34296b5) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --sympy 200`.

*ours* counts the problems in our input language (variable x, no symbolic parameters, floats or I). *solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as x^(1/3)). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 125 | 114 | 1 | 0 | 8 | 2 | 0 | 0 | 0 | 0 | 0 | 92 | 0.4 |
| 0 Independent test suites / Bondarenko Problems | 35 | 31 | 10 | 8 | 0 | 13 | 0 | 0 | 0 | 0 | 0 | 0 | 58 | 0.1 |
| 0 Independent test suites / Bronstein Problems | 14 | 14 | 6 | 4 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 71 | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 27 | 9 | 0 | 0 | 18 | 0 | 0 | 0 | 0 | 0 | 0 | 33 | 0.1 |
| 0 Independent test suites / Hearn Problems | 284 | 168 | 138 | 13 | 1 | 16 | 0 | 0 | 0 | 0 | 0 | 0 | 90 | 0.5 |
| 0 Independent test suites / Hebisch Problems | 7 | 7 | 1 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 14 | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 86 | 78 | 3 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 94 | 0.3 |
| 0 Independent test suites / Stewart Problems | 376 | 336 | 313 | 0 | 0 | 16 | 7 | 0 | 0 | 0 | 0 | 0 | 93 | 1.1 |
| 0 Independent test suites / Timofeev Problems | 705 | 488 | 380 | 4 | 0 | 71 | 33 | 0 | 0 | 0 | 0 | 0 | 79 | 1.7 |
| 0 Independent test suites / Welz Problems | 99 | 59 | 17 | 1 | 0 | 16 | 25 | 0 | 0 | 0 | 0 | 0 | 31 | 4.1 |
| 0 Independent test suites / Wester Problems | 9 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 5359 | 3719 | 200 | 0 | 1160 | 280 | 0 | 0 | 0 | 0 | 0 | 73 | 18.5 |
| 2 Exponentials | 965 | 142 | 89 | 14 | 3 | 29 | 7 | 0 | 0 | 0 | 0 | 0 | 75 | 0.4 |
| 3 Logarithms | 3088 | 119 | 46 | 12 | 5 | 56 | 0 | 0 | 0 | 0 | 0 | 0 | 53 | 0.4 |
| 4 Trig functions | 22634 | 691 | 518 | 32 | 8 | 133 | 0 | 0 | 0 | 0 | 0 | 0 | 81 | 2.7 |
| 5 Inverse trig functions | 4630 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 6 Hyperbolic functions | 5079 | 521 | 385 | 22 | 6 | 108 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 2.0 |
| 7 Inverse hyperbolic functions | 6581 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 8 Special functions | 1949 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| **all** | 72678 | 8186 | 5836 | 314 | 23 | 1659 | 354 | 0 | 0 | 0 | 0 | 0 | 75 | 32.4 |

## Beside SymPy 1.11.1 (seeded sample of 200, 20 s CPU each for SymPy)

| engine | solved | answer in special functions | proved non-elementary | wrong | real nowhere (not judged) | no answer |
|---|---|---|---|---|---|---|
| polysolver | 131 | - | 10 | 0 | 0 | 59 |
| SymPy | 111 | 2 | - | 0 | 2 | 85 |

CPU on the sample: polysolver 0.7 s, SymPy 1009 s (less 0.23 s of Python start-up a call).
