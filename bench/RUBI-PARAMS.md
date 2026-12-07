# Rubi benchmark, parameters specialized

polysolver 0.1.0 (e513a64) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --params`.

This run takes the problems with symbolic parameters, each specialized once: a = 2, b = 3, c = 5, d = 7, e = 11, f = 13, g = 17, h = 19, A = 4, B = 6, C = 10, F = E, m = 2, n = 3, p = (1/2), q = 2, r = 3, k = 2, j = 3 (other names: left out). *ours* counts the specialized integrands in our input language, less repeats of each other and of the plain run's. One specialization exercises one sign case and one exponent per family. Rubi's answer is generic: one in special functions can be elementary at these values, so every proof is *nonelementary-unconfirmed*, and *wrong-nonelementary* means Rubi's elementary answer, specialized, differentiates back.

*solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 12 | 12 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Bondarenko Problems | 35 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Bronstein Problems | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Hearn Problems | 284 | 94 | 78 | 0 | 3 | 13 | 0 | 0 | 0 | 0 | 0 | 0 | 86 | 0.3 |
| 0 Independent test suites / Hebisch Problems | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 4 | 3 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Stewart Problems | 376 | 10 | 10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 116 | 99 | 0 | 2 | 15 | 0 | 0 | 0 | 0 | 0 | 0 | 87 | 0.4 |
| 0 Independent test suites / Welz Problems | 99 | 37 | 31 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 84 | 0.1 |
| 0 Independent test suites / Wester Problems | 9 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 19674 | 17326 | 0 | 1122 | 1226 | 0 | 0 | 0 | 0 | 0 | 0 | 94 | 86.3 |
| 2 Exponentials | 965 | 722 | 216 | 0 | 339 | 167 | 0 | 0 | 0 | 0 | 0 | 0 | 77 | 2.4 |
| 3 Logarithms | 3088 | 2567 | 792 | 0 | 1035 | 739 | 0 | 0 | 0 | 0 | 1 | 0 | 71 | 9.0 |
| 4 Trig functions | 22634 | 19499 | 12119 | 0 | 5508 | 1869 | 0 | 3 | 0 | 0 | 0 | 0 | 90 | 133.1 |
| 5 Inverse trig functions | 4630 | 3843 | 1067 | 0 | 2154 | 622 | 0 | 0 | 0 | 0 | 0 | 0 | 84 | 24.9 |
| 6 Hyperbolic functions | 5079 | 4117 | 2439 | 0 | 1083 | 586 | 0 | 9 | 0 | 0 | 0 | 0 | 86 | 67.8 |
| 7 Inverse hyperbolic functions | 6581 | 5884 | 2628 | 0 | 1741 | 1509 | 0 | 0 | 0 | 0 | 6 | 0 | 74 | 32.4 |
| 8 Special functions | 1949 | 11 | 0 | 0 | 0 | 0 | 11 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| **all** | 72678 | 56594 | 36824 | 0 | 12988 | 6752 | 11 | 12 | 0 | 0 | 7 | 0 | 88 | 357.0 |

Answer size (leaf count beside Rubi's, 36181 solved answers where both read): 34860 within 2 times Rubi's (96%), 1321 larger; median ratio 0.62. A case split counts its largest case.

