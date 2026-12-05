# Rubi benchmark, parameters symbolic

polysolver 0.1.0 (be1c81f) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --symbolic`.

This run takes the problems with symbolic parameters as they are (Rubi's e, A, B, C, ... renamed to letters the problem does not use); symbolic exponents such as x^m are outside the language. *ours* counts the distinct integrands left. An answer is judged at two specializations (all parameters positive, then a, c, e, g, A, C negative): the case whose signs hold there, specialized, must differentiate back to the specialized integrand at 30 digits.

*solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 13 | 13 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Bondarenko Problems | 35 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Bronstein Problems | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Hearn Problems | 284 | 87 | 69 | 0 | 0 | 18 | 0 | 0 | 0 | 0 | 0 | 0 | 79 | 0.3 |
| 0 Independent test suites / Hebisch Problems | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 11 | 4 | 0 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 36 | 0.0 |
| 0 Independent test suites / Stewart Problems | 376 | 10 | 10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 105 | 81 | 0 | 0 | 24 | 0 | 0 | 0 | 0 | 0 | 0 | 77 | 0.4 |
| 0 Independent test suites / Welz Problems | 99 | 30 | 3 | 0 | 0 | 27 | 0 | 0 | 0 | 0 | 0 | 0 | 10 | 0.1 |
| 0 Independent test suites / Wester Problems | 9 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 17507 | 13632 | 0 | 0 | 3831 | 0 | 29 | 0 | 0 | 14 | 1 | 78 | 426.0 |
| 2 Exponentials | 965 | 234 | 44 | 0 | 0 | 190 | 0 | 0 | 0 | 0 | 0 | 0 | 19 | 0.8 |
| 3 Logarithms | 3088 | 569 | 181 | 0 | 0 | 388 | 0 | 0 | 0 | 0 | 0 | 0 | 32 | 2.3 |
| 4 Trig functions | 22634 | 17653 | 9728 | 0 | 0 | 7827 | 0 | 4 | 0 | 0 | 94 | 0 | 55 | 129.2 |
| 5 Inverse trig functions | 4630 | 3629 | 983 | 0 | 0 | 2632 | 0 | 0 | 0 | 0 | 14 | 0 | 27 | 15.1 |
| 6 Hyperbolic functions | 5079 | 3760 | 1908 | 0 | 0 | 1846 | 0 | 0 | 0 | 0 | 6 | 0 | 51 | 21.7 |
| 7 Inverse hyperbolic functions | 6581 | 5666 | 2792 | 0 | 0 | 2764 | 0 | 0 | 0 | 0 | 110 | 0 | 49 | 23.5 |
| 8 Special functions | 1949 | 9 | 0 | 0 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| **all** | 72678 | 49287 | 29452 | 0 | 0 | 19554 | 9 | 33 | 0 | 0 | 238 | 1 | 60 | 619.4 |

Most common refusals:

- 4866: Error: could not integrate expression: functions together with parameters are not supported yet (only rational functions in x and the parameters).
- 4116: Error: could not integrate expression: functions together with the square root of a quadratic (with parameters).
- 3040: Error: could not integrate expression: a root of an expression that is not linear in x (with parameters).
- 1910: Error: could not integrate expression: exponents must be integers (at most N in size) when there are parameters.
- 1518: Error: could not integrate expression: an inverse function to a power other than N, or in a denominator, whose cofactors do not integrate algebraicall
- 1378: Error: could not integrate expression: x outside exp, sin and cos.
- 687: Error: could not integrate expression: no elementary antiderivative for generic values of the parameters (a pole of order N times exp, sin or cos, as 
- 523: Error: could not integrate expression: roots of different expressions (with parameters).

