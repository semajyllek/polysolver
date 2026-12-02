# Rubi benchmark

polysolver 0.1.0 (a329cec) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --sympy 200`.

*ours* counts the problems in our input language (variable x, no symbolic parameters, floats or I). *solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 125 | 118 | 1 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.4 |
| 0 Independent test suites / Bondarenko Problems | 35 | 31 | 17 | 8 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 81 | 0.1 |
| 0 Independent test suites / Bronstein Problems | 14 | 14 | 6 | 4 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 71 | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 27 | 9 | 0 | 0 | 18 | 0 | 0 | 0 | 0 | 0 | 0 | 33 | 0.1 |
| 0 Independent test suites / Hearn Problems | 284 | 168 | 140 | 13 | 1 | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 92 | 0.6 |
| 0 Independent test suites / Hebisch Problems | 7 | 7 | 1 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 14 | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 86 | 79 | 3 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.3 |
| 0 Independent test suites / Stewart Problems | 376 | 336 | 324 | 0 | 0 | 11 | 1 | 0 | 0 | 0 | 0 | 0 | 96 | 1.2 |
| 0 Independent test suites / Timofeev Problems | 705 | 488 | 420 | 4 | 0 | 64 | 0 | 0 | 0 | 0 | 0 | 0 | 87 | 1.9 |
| 0 Independent test suites / Welz Problems | 99 | 59 | 35 | 1 | 0 | 23 | 0 | 0 | 0 | 0 | 0 | 0 | 61 | 4.2 |
| 0 Independent test suites / Wester Problems | 9 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 5359 | 3962 | 257 | 0 | 1140 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 21.2 |
| 2 Exponentials | 965 | 142 | 89 | 14 | 3 | 29 | 7 | 0 | 0 | 0 | 0 | 0 | 75 | 0.5 |
| 3 Logarithms | 3088 | 119 | 46 | 12 | 5 | 56 | 0 | 0 | 0 | 0 | 0 | 0 | 53 | 0.4 |
| 4 Trig functions | 22634 | 691 | 518 | 32 | 8 | 133 | 0 | 0 | 0 | 0 | 0 | 0 | 81 | 3.0 |
| 5 Inverse trig functions | 4630 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 6 Hyperbolic functions | 5079 | 521 | 385 | 22 | 6 | 108 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 2.2 |
| 7 Inverse hyperbolic functions | 6581 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 8 Special functions | 1949 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| **all** | 72678 | 8186 | 6162 | 371 | 23 | 1622 | 8 | 0 | 0 | 0 | 0 | 0 | 80 | 36.4 |

## Beside SymPy 1.11.1 (seeded sample of 200, 20 s CPU each for SymPy)

| engine | solved | answer in special functions | proved non-elementary | wrong | real nowhere (not judged) | no answer |
|---|---|---|---|---|---|---|
| polysolver | 141 | - | 12 | 0 | 0 | 47 |
| SymPy | 111 | 2 | - | 0 | 2 | 85 |

CPU on the sample: polysolver 0.8 s, SymPy 1005 s (less 0.25 s of Python start-up a call).
