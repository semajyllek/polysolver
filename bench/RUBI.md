# Rubi benchmark

polysolver 0.1.0 (0a80133) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --sympy 200`.

*ours* counts the problems in our input language (variable x, no symbolic parameters, floats or I). *solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as x^(1/3)). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 125 | 111 | 1 | 0 | 11 | 2 | 0 | 0 | 0 | 0 | 0 | 90 | 0.4 |
| 0 Independent test suites / Bondarenko Problems | 35 | 31 | 10 | 4 | 0 | 17 | 0 | 0 | 0 | 0 | 0 | 0 | 45 | 0.1 |
| 0 Independent test suites / Bronstein Problems | 14 | 14 | 6 | 4 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 71 | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 27 | 9 | 0 | 0 | 18 | 0 | 0 | 0 | 0 | 0 | 0 | 33 | 0.1 |
| 0 Independent test suites / Hearn Problems | 284 | 168 | 137 | 13 | 1 | 17 | 0 | 0 | 0 | 0 | 0 | 0 | 90 | 0.6 |
| 0 Independent test suites / Hebisch Problems | 7 | 7 | 1 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 14 | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 86 | 76 | 3 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 92 | 0.3 |
| 0 Independent test suites / Stewart Problems | 376 | 336 | 304 | 0 | 0 | 25 | 7 | 0 | 0 | 0 | 0 | 0 | 90 | 1.2 |
| 0 Independent test suites / Timofeev Problems | 705 | 488 | 379 | 4 | 0 | 72 | 33 | 0 | 0 | 0 | 0 | 0 | 78 | 1.8 |
| 0 Independent test suites / Welz Problems | 99 | 59 | 17 | 1 | 0 | 16 | 25 | 0 | 0 | 0 | 0 | 0 | 31 | 4.2 |
| 0 Independent test suites / Wester Problems | 9 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 5359 | 3719 | 200 | 0 | 1160 | 280 | 0 | 0 | 0 | 0 | 0 | 73 | 20.4 |
| 2 Exponentials | 965 | 142 | 85 | 14 | 3 | 33 | 7 | 0 | 0 | 0 | 0 | 0 | 72 | 0.5 |
| 3 Logarithms | 3088 | 119 | 32 | 11 | 5 | 71 | 0 | 0 | 0 | 0 | 0 | 0 | 40 | 0.4 |
| 4 Trig functions | 22634 | 691 | 503 | 27 | 8 | 153 | 0 | 0 | 0 | 0 | 0 | 0 | 78 | 2.9 |
| 5 Inverse trig functions | 4630 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 6 Hyperbolic functions | 5079 | 521 | 381 | 22 | 6 | 112 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 2.1 |
| 7 Inverse hyperbolic functions | 6581 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 8 Special functions | 1949 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| **all** | 72678 | 8186 | 5783 | 304 | 23 | 1722 | 354 | 0 | 0 | 0 | 0 | 0 | 75 | 35.2 |

## Beside SymPy 1.11.1 (seeded sample of 200, 20 s CPU each for SymPy)

| engine | solved | answer in special functions | proved non-elementary | wrong | real nowhere (not judged) | no answer |
|---|---|---|---|---|---|---|
| polysolver | 128 | - | 9 | 0 | 0 | 63 |
| SymPy | 111 | 2 | - | 0 | 2 | 85 |

CPU on the sample: polysolver 0.7 s, SymPy 1005 s (less 0.25 s of Python start-up a call).
