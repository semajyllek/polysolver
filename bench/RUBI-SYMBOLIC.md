# Rubi benchmark, parameters symbolic

polysolver 0.1.0 (e0e437d) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --symbolic`.

This run takes the problems with symbolic parameters as they are (Rubi's e, A, B, C, ... renamed to letters the problem does not use); symbolic exponents such as x^m are outside the language. *ours* counts the distinct integrands left. An answer is judged at two specializations (all parameters positive, then a, c, e, g, A, C negative): the case whose signs hold there, specialized, must differentiate back to the specialized integrand at 30 digits.

*solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 13 | 2 | 0 | 0 | 11 | 0 | 0 | 0 | 0 | 0 | 0 | 15 | 0.0 |
| 0 Independent test suites / Bondarenko Problems | 35 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Bronstein Problems | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Hearn Problems | 284 | 87 | 17 | 0 | 0 | 70 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0.2 |
| 0 Independent test suites / Hebisch Problems | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 11 | 1 | 0 | 0 | 10 | 0 | 0 | 0 | 0 | 0 | 0 | 9 | 0.0 |
| 0 Independent test suites / Stewart Problems | 376 | 10 | 2 | 0 | 0 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 105 | 20 | 0 | 0 | 85 | 0 | 0 | 0 | 0 | 0 | 0 | 19 | 0.3 |
| 0 Independent test suites / Welz Problems | 99 | 30 | 0 | 0 | 0 | 30 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.1 |
| 0 Independent test suites / Wester Problems | 9 | 3 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| 1 Algebraic functions | 25876 | 17507 | 4670 | 0 | 0 | 12837 | 0 | 0 | 0 | 0 | 0 | 0 | 27 | 60.3 |
| 2 Exponentials | 965 | 234 | 0 | 0 | 0 | 234 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.7 |
| 3 Logarithms | 3088 | 569 | 0 | 0 | 0 | 569 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1.8 |
| 4 Trig functions | 22634 | 17653 | 0 | 0 | 0 | 17653 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 54.5 |
| 5 Inverse trig functions | 4630 | 3629 | 0 | 0 | 0 | 3629 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 11.1 |
| 6 Hyperbolic functions | 5079 | 3760 | 0 | 0 | 0 | 3760 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 11.8 |
| 7 Inverse hyperbolic functions | 6581 | 5666 | 0 | 0 | 0 | 5666 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 17.4 |
| 8 Special functions | 1949 | 9 | 0 | 0 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| **all** | 72678 | 49287 | 4712 | 0 | 0 | 44566 | 9 | 0 | 0 | 0 | 0 | 0 | 10 | 158.3 |

Most common refusals:

- 34347: Error: could not integrate expression: functions together with parameters are not supported yet (only rational functions in x and the parameters).
- 9219: Error: could not integrate expression: exponents must be integers (at most N in size) when there are parameters.
- 986: Error: could not integrate expression: the denominator has a factor of degree N or more in x that the input does not split (factoring over the paramet
- 14: Error: could not integrate expression: the linear system for the partial fractions is too large (more than N unknowns).
- 8: Error: unexpected ''' at position N.
- 1: Error parsing expression.

