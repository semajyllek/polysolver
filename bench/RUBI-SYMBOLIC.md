# Rubi benchmark, parameters symbolic

polysolver 0.1.0 (058c9a7) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --symbolic`.

This run takes the problems with symbolic parameters as they are (Rubi's e, A, B, C, ... renamed to letters the problem does not use); symbolic exponents such as x^m are outside the language. *ours* counts the distinct integrands left. An answer is judged at two specializations (all parameters positive, then a, c, e, g, A, C negative): the case whose signs hold there, specialized, must differentiate back to the specialized integrand at 30 digits.

*solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 13 | 4 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 31 | 0.0 |
| 0 Independent test suites / Bondarenko Problems | 35 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Bronstein Problems | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Hearn Problems | 284 | 87 | 45 | 0 | 0 | 42 | 0 | 0 | 0 | 0 | 0 | 0 | 52 | 0.3 |
| 0 Independent test suites / Hebisch Problems | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 11 | 2 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 18 | 0.0 |
| 0 Independent test suites / Stewart Problems | 376 | 10 | 2 | 0 | 0 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 20 | 0.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 105 | 26 | 0 | 0 | 79 | 0 | 0 | 0 | 0 | 0 | 0 | 25 | 0.3 |
| 0 Independent test suites / Welz Problems | 99 | 30 | 0 | 0 | 0 | 30 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.1 |
| 0 Independent test suites / Wester Problems | 9 | 3 | 1 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 33 | 0.0 |
| 1 Algebraic functions | 25876 | 17507 | 4670 | 0 | 0 | 12837 | 0 | 0 | 0 | 0 | 0 | 0 | 27 | 61.2 |
| 2 Exponentials | 965 | 234 | 18 | 0 | 0 | 216 | 0 | 0 | 0 | 0 | 0 | 0 | 8 | 0.7 |
| 3 Logarithms | 3088 | 569 | 179 | 0 | 0 | 390 | 0 | 0 | 0 | 0 | 0 | 0 | 31 | 3.5 |
| 4 Trig functions | 22634 | 17653 | 749 | 0 | 0 | 16904 | 0 | 0 | 0 | 0 | 0 | 0 | 4 | 51.5 |
| 5 Inverse trig functions | 4630 | 3629 | 0 | 0 | 0 | 3629 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 9.9 |
| 6 Hyperbolic functions | 5079 | 3760 | 309 | 0 | 0 | 3451 | 0 | 0 | 0 | 0 | 0 | 0 | 8 | 11.1 |
| 7 Inverse hyperbolic functions | 6581 | 5666 | 0 | 0 | 0 | 5666 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 15.4 |
| 8 Special functions | 1949 | 9 | 0 | 0 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| **all** | 72678 | 49287 | 6005 | 0 | 0 | 43273 | 9 | 0 | 0 | 0 | 0 | 0 | 12 | 153.9 |

Most common refusals:

- 13877: Error: could not integrate expression: division by a sum with exp, sin or cos (or by zero) is not supported with parameters.
- 11779: Error: could not integrate expression: functions together with parameters are not supported yet (only rational functions in x and the parameters).
- 9114: Error: could not integrate expression: exponents must be integers (at most N in size) when there are parameters.
- 4024: Error: could not integrate expression: exponents must be integers (at most N in size) with exp, sin, cos and parameters.
- 2251: Error: could not integrate expression: only exp, sin and cos are supported together with parameters here (not ln mixed with them, inverse functions or
- 986: Error: could not integrate expression: the denominator has a factor of degree N or more in x that the input does not split (factoring over the paramet
- 633: Error: could not integrate expression: no elementary antiderivative for generic values of the parameters (a pole of order N times exp, sin or cos, as 
- 194: Error: could not integrate expression: no elementary antiderivative for generic values of the parameters (a polylogarithm, as in ln(x)/(a + b*x)); val

