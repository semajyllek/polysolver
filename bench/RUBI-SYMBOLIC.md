# Rubi benchmark, parameters symbolic

polysolver 0.1.0 (031879c) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --symbolic`.

This run takes the problems with symbolic parameters as they are (Rubi's e, A, B, C, ... renamed to letters the problem does not use); symbolic exponents such as x^m are outside the language. *ours* counts the distinct integrands left. An answer is judged at two specializations (all parameters positive, then a, c, e, g, A, C negative): the case whose signs hold there, specialized, must differentiate back to the specialized integrand at 30 digits.

*solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 13 | 13 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.1 |
| 0 Independent test suites / Bondarenko Problems | 35 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Bronstein Problems | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Hearn Problems | 284 | 87 | 86 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 99 | 0.3 |
| 0 Independent test suites / Hebisch Problems | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 11 | 4 | 0 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 36 | 0.0 |
| 0 Independent test suites / Stewart Problems | 376 | 10 | 10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 105 | 87 | 0 | 0 | 17 | 0 | 0 | 0 | 0 | 1 | 0 | 83 | 0.5 |
| 0 Independent test suites / Welz Problems | 99 | 30 | 12 | 0 | 0 | 18 | 0 | 0 | 0 | 0 | 0 | 0 | 40 | 0.1 |
| 0 Independent test suites / Wester Problems | 9 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 17507 | 14729 | 0 | 0 | 2732 | 0 | 29 | 0 | 0 | 14 | 3 | 84 | 649.4 |
| 2 Exponentials | 965 | 234 | 83 | 0 | 0 | 151 | 0 | 0 | 0 | 0 | 0 | 0 | 35 | 1.4 |
| 3 Logarithms | 3088 | 569 | 181 | 0 | 0 | 388 | 0 | 0 | 0 | 0 | 0 | 0 | 32 | 4.6 |
| 4 Trig functions | 22634 | 17653 | 12078 | 0 | 0 | 5477 | 0 | 4 | 0 | 0 | 94 | 0 | 68 | 304.0 |
| 5 Inverse trig functions | 4630 | 3629 | 991 | 0 | 0 | 2624 | 0 | 0 | 0 | 0 | 14 | 0 | 27 | 20.6 |
| 6 Hyperbolic functions | 5079 | 3760 | 2342 | 0 | 0 | 1412 | 0 | 0 | 0 | 0 | 6 | 0 | 62 | 39.1 |
| 7 Inverse hyperbolic functions | 6581 | 5666 | 2964 | 0 | 0 | 2592 | 0 | 0 | 0 | 0 | 110 | 0 | 52 | 33.6 |
| 8 Special functions | 1949 | 9 | 0 | 0 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| **all** | 72678 | 49287 | 33584 | 0 | 0 | 15419 | 9 | 33 | 0 | 0 | 239 | 3 | 68 | 1053.9 |

Answer size (leaf count beside Rubi's, 33529 solved answers where both read): 29737 within 2 times Rubi's (89%), 3792 larger; median ratio 1.09. A case split counts its largest case.

Most common refusals:

- 3897: Error: could not integrate expression: functions together with parameters are not supported yet (only rational functions in x and the parameters).
- 2772: Error: could not integrate expression: functions together with the square root of a quadratic (with parameters).
- 2082: Error: could not integrate expression: a root of an expression that is not linear in x (with parameters).
- 1867: Error: could not integrate expression: exponents must be integers (at most N in size) when there are parameters.
- 1500: Error: could not integrate expression: an inverse function to a power other than N, or in a denominator, whose cofactors do not integrate algebraicall
- 1206: Error: could not integrate expression: x outside exp, sin and cos.
- 492: Error: could not integrate expression: the cofactor of the inverse function does not integrate to a rational function (with parameters).
- 376: Error: could not integrate expression: roots of different expressions (with parameters).

