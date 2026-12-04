# Rubi benchmark, parameters symbolic

polysolver 0.1.0 (3030e5d) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --symbolic`.

This run takes the problems with symbolic parameters as they are (Rubi's e, A, B, C, ... renamed to letters the problem does not use); symbolic exponents such as x^m are outside the language. *ours* counts the distinct integrands left. An answer is judged at two specializations (all parameters positive, then a, c, e, g, A, C negative): the case whose signs hold there, specialized, must differentiate back to the specialized integrand at 30 digits.

*solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 13 | 12 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 92 | 0.0 |
| 0 Independent test suites / Bondarenko Problems | 35 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Bronstein Problems | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Hearn Problems | 284 | 87 | 66 | 0 | 0 | 21 | 0 | 0 | 0 | 0 | 0 | 0 | 76 | 0.3 |
| 0 Independent test suites / Hebisch Problems | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 11 | 3 | 0 | 0 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 27 | 0.0 |
| 0 Independent test suites / Stewart Problems | 376 | 10 | 9 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 90 | 0.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 105 | 44 | 0 | 0 | 61 | 0 | 0 | 0 | 0 | 0 | 0 | 42 | 0.3 |
| 0 Independent test suites / Welz Problems | 99 | 30 | 3 | 0 | 0 | 27 | 0 | 0 | 0 | 0 | 0 | 0 | 10 | 0.1 |
| 0 Independent test suites / Wester Problems | 9 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 17507 | 8163 | 0 | 0 | 9309 | 0 | 34 | 0 | 0 | 0 | 1 | 47 | 446.7 |
| 2 Exponentials | 965 | 234 | 39 | 0 | 0 | 195 | 0 | 0 | 0 | 0 | 0 | 0 | 17 | 0.7 |
| 3 Logarithms | 3088 | 569 | 181 | 0 | 0 | 388 | 0 | 0 | 0 | 0 | 0 | 0 | 32 | 2.6 |
| 4 Trig functions | 22634 | 17653 | 5962 | 0 | 0 | 11665 | 0 | 26 | 0 | 0 | 0 | 0 | 34 | 356.8 |
| 5 Inverse trig functions | 4630 | 3629 | 356 | 0 | 0 | 3273 | 0 | 0 | 0 | 0 | 0 | 0 | 10 | 15.8 |
| 6 Hyperbolic functions | 5079 | 3760 | 1320 | 0 | 0 | 2440 | 0 | 0 | 0 | 0 | 0 | 0 | 35 | 21.6 |
| 7 Inverse hyperbolic functions | 6581 | 5666 | 463 | 0 | 0 | 5203 | 0 | 0 | 0 | 0 | 0 | 0 | 8 | 22.7 |
| 8 Special functions | 1949 | 9 | 0 | 0 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| **all** | 72678 | 49287 | 16625 | 0 | 0 | 32592 | 9 | 60 | 0 | 0 | 0 | 1 | 34 | 867.7 |

Most common refusals:

- 8547: Error: could not integrate expression: functions together with parameters are not supported yet (only rational functions in x and the parameters).
- 6358: Error: could not integrate expression: functions together with the square root of a quadratic (with parameters).
- 5501: Error: could not integrate expression: a root of an expression that is not linear in x (with parameters).
- 2689: Error: could not integrate expression: the denominator has a factor of degree N or more in x that the input does not split (factoring over the paramet
- 2574: Error: could not integrate expression: exponents must be integers (at most N in size) when there are parameters.
- 1761: Error: could not integrate expression: an inverse function to a power other than N, or in a denominator (with parameters).
- 1378: Error: could not integrate expression: x outside exp, sin and cos.
- 1327: Error: could not integrate expression: roots of different expressions (with parameters).

