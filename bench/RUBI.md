# Rubi benchmark

polysolver 0.1.0 (b058add) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --sympy 1000`.

*ours* counts the problems in our input language (variable x, no symbolic parameters, floats or I). *solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 138 | 130 | 1 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.5 |
| 0 Independent test suites / Bondarenko Problems | 35 | 34 | 18 | 10 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 82 | 0.1 |
| 0 Independent test suites / Bronstein Problems | 14 | 14 | 7 | 4 | 0 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 50 | 41 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 82 | 0.2 |
| 0 Independent test suites / Hearn Problems | 284 | 173 | 151 | 13 | 1 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.6 |
| 0 Independent test suites / Hebisch Problems | 7 | 7 | 1 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 14 | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 88 | 81 | 3 | 0 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 0.3 |
| 0 Independent test suites / Stewart Problems | 376 | 347 | 341 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 98 | 1.2 |
| 0 Independent test suites / Timofeev Problems | 705 | 551 | 484 | 10 | 0 | 56 | 0 | 0 | 0 | 0 | 1 | 0 | 90 | 2.1 |
| 0 Independent test suites / Welz Problems | 99 | 59 | 39 | 1 | 0 | 19 | 0 | 0 | 0 | 0 | 0 | 0 | 68 | 4.2 |
| 0 Independent test suites / Wester Problems | 9 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 5359 | 3985 | 1106 | 0 | 268 | 0 | 0 | 0 | 0 | 0 | 0 | 95 | 23.0 |
| 2 Exponentials | 965 | 142 | 93 | 14 | 3 | 32 | 0 | 0 | 0 | 0 | 0 | 0 | 77 | 0.5 |
| 3 Logarithms | 3088 | 119 | 81 | 14 | 5 | 19 | 0 | 0 | 0 | 0 | 0 | 0 | 84 | 0.4 |
| 4 Trig functions | 22634 | 691 | 568 | 35 | 8 | 80 | 0 | 0 | 0 | 0 | 0 | 0 | 88 | 2.9 |
| 5 Inverse trig functions | 4630 | 122 | 84 | 20 | 0 | 18 | 0 | 0 | 0 | 0 | 0 | 0 | 85 | 0.5 |
| 6 Hyperbolic functions | 5079 | 521 | 420 | 31 | 6 | 64 | 0 | 0 | 0 | 0 | 0 | 0 | 88 | 2.1 |
| 7 Inverse hyperbolic functions | 6581 | 175 | 125 | 17 | 4 | 29 | 0 | 0 | 0 | 0 | 0 | 0 | 83 | 0.8 |
| 8 Special functions | 1949 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| **all** | 72678 | 8603 | 6662 | 1279 | 27 | 634 | 0 | 0 | 0 | 0 | 1 | 0 | 93 | 39.5 |

Answer size (leaf count beside Rubi's, 6539 solved answers where both read): 5781 within 2 times Rubi's (88%), 758 larger; median ratio 1.00. A case split counts its largest case.

## Beside SymPy 1.14.0 (seeded sample of 1000, 20 s CPU each for SymPy)

| engine | solved | answer in special functions | proved non-elementary | wrong | answer not evaluable | real nowhere (not judged) | no answer |
|---|---|---|---|---|---|---|---|
| polysolver | 779 | - | 152 | 0 | 0 | 0 | 69 |
| SymPy | 539 | 8 | - | 17 | 9 | 6 | 421 |

CPU on the sample: polysolver 4.3 s, SymPy 3635 s (less 0.21 s of Python start-up a call); 124 of SymPy's no answers are timeouts.

SymPy's wrong answers: `x^4/(1 + x^8)`, `1/(x^3*sqrt(9 - 4*x^2))`, `x^0/(3 + 4*x^3 + x^6)`, `1/(x^2*(1 + x^8))`, `x^0/(1 + x^8)`, `1/(x^5*(3 + 4*x^3 + x^6))`, `1/(x^4*(-2 + 3*x^2)^(1/4))`, `1/((1 - 2*x)^(3/2)*(3 + 5*x))`, `x^2/(1 + x^8)`, `(1 + x^4)/(1 + 3*x^4 + x^8)`, `1/((1 - 2*x)^(5/2)*(3 + 5*x)^2)`, `(3 + 5*x)^2/sqrt(1 - 2*x)`, `(1 - 2*x)^(3/2)/(3 + 5*x)`, `1/(x^4*(1 - x^4 + x^8))`, `1/(x^5*sqrt(-9 + 4*x^2))`, `x^4/(-2 + 3*x^2)^(1/4)`, `(-1 + sqrt(3) + x)/sqrt(-1 + x^3)`
