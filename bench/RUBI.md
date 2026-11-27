# Rubi benchmark

polysolver 0.1.0 (6ce6b13) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --sympy 200`.

*ours* counts the problems in our input language (variable x, no symbolic parameters, floats or I). *solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as x^(1/3)). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 125 | 108 | 1 | 0 | 14 | 2 | 0 | 0 | 0 | 0 | 0 | 87 | 0.4 |
| 0 Independent test suites / Bondarenko Problems | 35 | 31 | 6 | 3 | 0 | 22 | 0 | 0 | 0 | 0 | 0 | 0 | 29 | 0.1 |
| 0 Independent test suites / Bronstein Problems | 14 | 14 | 5 | 4 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 64 | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 27 | 2 | 0 | 0 | 25 | 0 | 0 | 0 | 0 | 0 | 0 | 7 | 0.1 |
| 0 Independent test suites / Hearn Problems | 284 | 168 | 130 | 13 | 1 | 24 | 0 | 0 | 0 | 0 | 0 | 0 | 86 | 0.6 |
| 0 Independent test suites / Hebisch Problems | 7 | 7 | 1 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 14 | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 86 | 76 | 3 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 92 | 0.3 |
| 0 Independent test suites / Stewart Problems | 376 | 336 | 296 | 0 | 0 | 33 | 7 | 0 | 0 | 0 | 0 | 0 | 88 | 1.2 |
| 0 Independent test suites / Timofeev Problems | 705 | 488 | 325 | 4 | 0 | 126 | 33 | 0 | 0 | 0 | 0 | 0 | 67 | 1.7 |
| 0 Independent test suites / Welz Problems | 99 | 59 | 17 | 1 | 0 | 16 | 25 | 0 | 0 | 0 | 0 | 0 | 31 | 4.2 |
| 0 Independent test suites / Wester Problems | 9 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 5359 | 3593 | 200 | 0 | 1286 | 280 | 0 | 0 | 0 | 0 | 0 | 71 | 20.3 |
| 2 Exponentials | 965 | 142 | 69 | 14 | 3 | 49 | 7 | 0 | 0 | 0 | 0 | 0 | 61 | 0.5 |
| 3 Logarithms | 3088 | 119 | 32 | 11 | 5 | 71 | 0 | 0 | 0 | 0 | 0 | 0 | 40 | 0.4 |
| 4 Trig functions | 22634 | 691 | 395 | 26 | 8 | 262 | 0 | 0 | 0 | 0 | 0 | 0 | 62 | 2.8 |
| 5 Inverse trig functions | 4630 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 6 Hyperbolic functions | 5079 | 521 | 312 | 22 | 6 | 181 | 0 | 0 | 0 | 0 | 0 | 0 | 65 | 2.0 |
| 7 Inverse hyperbolic functions | 6581 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 8 Special functions | 1949 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| **all** | 72678 | 8186 | 5380 | 302 | 23 | 2127 | 354 | 0 | 0 | 0 | 0 | 0 | 70 | 34.6 |

## Beside SymPy 1.11.1 (seeded sample of 200, 20 s CPU each for SymPy)

| engine | solved | answer in special functions | proved non-elementary | wrong | real nowhere (not judged) | no answer |
|---|---|---|---|---|---|---|
| polysolver | 120 | - | 9 | 0 | 0 | 71 |
| SymPy | 111 | 2 | - | 0 | 2 | 85 |

CPU on the sample: polysolver 0.7 s, SymPy 1006 s (less 0.24 s of Python start-up a call).
