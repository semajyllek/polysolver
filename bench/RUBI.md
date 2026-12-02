# Rubi benchmark

polysolver 0.1.0 (a54fc62) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --sympy 200`.

*ours* counts the problems in our input language (variable x, no symbolic parameters, floats or I). *solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 125 | 118 | 1 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.4 |
| 0 Independent test suites / Bondarenko Problems | 35 | 31 | 18 | 8 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 84 | 0.1 |
| 0 Independent test suites / Bronstein Problems | 14 | 14 | 7 | 4 | 0 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 27 | 23 | 0 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 85 | 0.1 |
| 0 Independent test suites / Hearn Problems | 284 | 168 | 143 | 13 | 1 | 11 | 0 | 0 | 0 | 0 | 0 | 0 | 93 | 0.5 |
| 0 Independent test suites / Hebisch Problems | 7 | 7 | 1 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 14 | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 86 | 79 | 3 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.3 |
| 0 Independent test suites / Stewart Problems | 376 | 336 | 325 | 0 | 0 | 10 | 1 | 0 | 0 | 0 | 0 | 0 | 97 | 1.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 488 | 426 | 4 | 0 | 57 | 0 | 0 | 0 | 0 | 1 | 0 | 88 | 1.7 |
| 0 Independent test suites / Welz Problems | 99 | 59 | 39 | 1 | 0 | 19 | 0 | 0 | 0 | 0 | 0 | 0 | 68 | 4.2 |
| 0 Independent test suites / Wester Problems | 9 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 5359 | 3985 | 257 | 0 | 1117 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 19.0 |
| 2 Exponentials | 965 | 142 | 89 | 14 | 3 | 29 | 7 | 0 | 0 | 0 | 0 | 0 | 75 | 0.4 |
| 3 Logarithms | 3088 | 119 | 68 | 12 | 5 | 34 | 0 | 0 | 0 | 0 | 0 | 0 | 71 | 0.4 |
| 4 Trig functions | 22634 | 691 | 526 | 32 | 8 | 125 | 0 | 0 | 0 | 0 | 0 | 0 | 82 | 2.7 |
| 5 Inverse trig functions | 4630 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 6 Hyperbolic functions | 5079 | 521 | 418 | 22 | 6 | 75 | 0 | 0 | 0 | 0 | 0 | 0 | 86 | 2.0 |
| 7 Inverse hyperbolic functions | 6581 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 8 Special functions | 1949 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| **all** | 72678 | 8186 | 6278 | 371 | 23 | 1505 | 8 | 0 | 0 | 0 | 1 | 0 | 82 | 32.9 |

