# Rubi benchmark

polysolver 0.1.0 (9d06b60) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --sympy 200`.

*ours* counts the problems in our input language (variable x, no symbolic parameters, floats or I). *solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 125 | 118 | 1 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.4 |
| 0 Independent test suites / Bondarenko Problems | 35 | 31 | 18 | 8 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 84 | 0.1 |
| 0 Independent test suites / Bronstein Problems | 14 | 14 | 6 | 4 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 71 | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 27 | 21 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 78 | 0.1 |
| 0 Independent test suites / Hearn Problems | 284 | 168 | 141 | 13 | 1 | 13 | 0 | 0 | 0 | 0 | 0 | 0 | 92 | 0.5 |
| 0 Independent test suites / Hebisch Problems | 7 | 7 | 1 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 14 | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 86 | 79 | 3 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.3 |
| 0 Independent test suites / Stewart Problems | 376 | 336 | 325 | 0 | 0 | 10 | 1 | 0 | 0 | 0 | 0 | 0 | 97 | 1.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 488 | 420 | 4 | 0 | 63 | 0 | 0 | 0 | 0 | 1 | 0 | 87 | 1.7 |
| 0 Independent test suites / Welz Problems | 99 | 59 | 35 | 1 | 0 | 23 | 0 | 0 | 0 | 0 | 0 | 0 | 61 | 4.2 |
| 0 Independent test suites / Wester Problems | 9 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 5359 | 3966 | 257 | 0 | 1136 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 19.5 |
| 2 Exponentials | 965 | 142 | 89 | 14 | 3 | 29 | 7 | 0 | 0 | 0 | 0 | 0 | 75 | 0.5 |
| 3 Logarithms | 3088 | 119 | 68 | 12 | 5 | 34 | 0 | 0 | 0 | 0 | 0 | 0 | 71 | 0.4 |
| 4 Trig functions | 22634 | 691 | 518 | 32 | 8 | 133 | 0 | 0 | 0 | 0 | 0 | 0 | 81 | 2.8 |
| 5 Inverse trig functions | 4630 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 6 Hyperbolic functions | 5079 | 521 | 385 | 22 | 6 | 108 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 1.9 |
| 7 Inverse hyperbolic functions | 6581 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 8 Special functions | 1949 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| **all** | 72678 | 8186 | 6203 | 371 | 23 | 1580 | 8 | 0 | 0 | 0 | 1 | 0 | 81 | 33.5 |

