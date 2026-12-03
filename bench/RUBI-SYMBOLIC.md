# Rubi benchmark, parameters symbolic

polysolver 0.1.0 (6593f69) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --symbolic`.

This run takes the problems with symbolic parameters as they are (Rubi's e, A, B, C, ... renamed to letters the problem does not use); symbolic exponents such as x^m are outside the language. *ours* counts the distinct integrands left. An answer is judged at two specializations (all parameters positive, then a, c, e, g, A, C negative): the case whose signs hold there, specialized, must differentiate back to the specialized integrand at 30 digits.

*solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 13 | 8 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 62 | 0.0 |
| 0 Independent test suites / Bondarenko Problems | 35 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Bronstein Problems | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Hearn Problems | 284 | 87 | 66 | 0 | 0 | 21 | 0 | 0 | 0 | 0 | 0 | 0 | 76 | 0.3 |
| 0 Independent test suites / Hebisch Problems | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 11 | 3 | 0 | 0 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 27 | 0.0 |
| 0 Independent test suites / Stewart Problems | 376 | 10 | 5 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 50 | 0.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 105 | 37 | 0 | 0 | 68 | 0 | 0 | 0 | 0 | 0 | 0 | 35 | 0.3 |
| 0 Independent test suites / Welz Problems | 99 | 30 | 3 | 0 | 0 | 27 | 0 | 0 | 0 | 0 | 0 | 0 | 10 | 0.1 |
| 0 Independent test suites / Wester Problems | 9 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 17507 | 6357 | 0 | 0 | 11150 | 0 | 0 | 0 | 0 | 0 | 0 | 36 | 60.1 |
| 2 Exponentials | 965 | 234 | 39 | 0 | 0 | 195 | 0 | 0 | 0 | 0 | 0 | 0 | 17 | 0.7 |
| 3 Logarithms | 3088 | 569 | 181 | 0 | 0 | 388 | 0 | 0 | 0 | 0 | 0 | 0 | 32 | 2.8 |
| 4 Trig functions | 22634 | 17653 | 5962 | 0 | 0 | 11665 | 0 | 26 | 0 | 0 | 0 | 0 | 34 | 336.0 |
| 5 Inverse trig functions | 4630 | 3629 | 0 | 0 | 0 | 3629 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 11.4 |
| 6 Hyperbolic functions | 5079 | 3760 | 1320 | 0 | 0 | 2440 | 0 | 0 | 0 | 0 | 0 | 0 | 35 | 16.5 |
| 7 Inverse hyperbolic functions | 6581 | 5666 | 0 | 0 | 0 | 5666 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 17.6 |
| 8 Special functions | 1949 | 9 | 0 | 0 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| **all** | 72678 | 49287 | 13985 | 0 | 0 | 35267 | 9 | 26 | 0 | 0 | 0 | 0 | 28 | 445.9 |

Most common refusals:

- 12150: Error: could not integrate expression: a root of an expression with functions.
- 10845: Error: could not integrate expression: a root of an expression that is not linear in x (with parameters).
- 5098: Error: could not integrate expression: functions together with parameters are not supported yet (only rational functions in x and the parameters).
- 2170: Error: could not integrate expression: the denominator has a factor of degree N or more in x that the input does not split (factoring over the paramet
- 1520: Error: could not integrate expression: x outside exp, sin and cos.
- 1518: Error: could not integrate expression: roots of different expressions (with parameters).
- 823: Error: could not integrate expression: no elementary antiderivative for generic values of the parameters (a pole of order N times exp, sin or cos, as 
- 378: Error: could not integrate expression: only exp, sin and cos are supported together with parameters here (not ln mixed with them, inverse functions or

