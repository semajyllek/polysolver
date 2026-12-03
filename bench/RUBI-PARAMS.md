# Rubi benchmark, parameters specialized

polysolver 0.1.0 (37b7e8a) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --params`.

This run takes the problems with symbolic parameters, each specialized once: a = 2, b = 3, c = 5, d = 7, e = 11, f = 13, g = 17, h = 19, A = 4, B = 6, C = 10, F = E, m = 2, n = 3, p = (1/2), q = 2, r = 3, k = 2, j = 3 (other names: left out). *ours* counts the specialized integrands in our input language, less repeats of each other and of the plain run's. One specialization exercises one sign case and one exponent per family. Rubi's answer is generic: one in special functions can be elementary at these values, so every proof is *nonelementary-unconfirmed*, and *wrong-nonelementary* means Rubi's elementary answer, specialized, differentiates back.

*solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 12 | 12 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Bondarenko Problems | 35 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Bronstein Problems | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Hearn Problems | 284 | 94 | 74 | 0 | 2 | 11 | 7 | 0 | 0 | 0 | 0 | 0 | 81 | 0.3 |
| 0 Independent test suites / Hebisch Problems | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 4 | 3 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Stewart Problems | 376 | 10 | 10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 111 | 85 | 0 | 1 | 13 | 12 | 0 | 0 | 0 | 0 | 0 | 77 | 0.4 |
| 0 Independent test suites / Welz Problems | 99 | 37 | 31 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 84 | 0.1 |
| 0 Independent test suites / Wester Problems | 9 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 19674 | 16348 | 0 | 2066 | 1260 | 0 | 0 | 0 | 0 | 0 | 0 | 94 | 99.2 |
| 2 Exponentials | 965 | 722 | 127 | 0 | 257 | 100 | 238 | 0 | 0 | 0 | 0 | 0 | 53 | 2.7 |
| 3 Logarithms | 3088 | 2555 | 788 | 0 | 1029 | 737 | 0 | 0 | 0 | 0 | 1 | 0 | 71 | 11.2 |
| 4 Trig functions | 22634 | 19499 | 11927 | 0 | 5700 | 1869 | 0 | 3 | 0 | 0 | 0 | 0 | 90 | 162.9 |
| 5 Inverse trig functions | 4630 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 6 Hyperbolic functions | 5079 | 4117 | 2246 | 0 | 1276 | 586 | 0 | 9 | 0 | 0 | 0 | 0 | 86 | 72.6 |
| 7 Inverse hyperbolic functions | 6581 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 8 Special functions | 1949 | 11 | 0 | 0 | 0 | 0 | 11 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| **all** | 72678 | 46850 | 31655 | 0 | 10332 | 4582 | 268 | 12 | 0 | 0 | 1 | 0 | 90 | 349.6 |

