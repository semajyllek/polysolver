# Rubi benchmark, parameters symbolic

polysolver 0.1.0 (636823f) on Rubi's MathematicaSyntaxTestSuite at 32b79ce, 10 s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py --symbolic --simplify`.

This run takes the problems with symbolic parameters as they are (Rubi's e, A, B, C, ... renamed to letters the problem does not use); symbolic exponents such as x^m are outside the language. *ours* counts the distinct integrands left. An answer is judged at two specializations (all parameters positive, then a, c, e, g, A, C negative): the case whose signs hold there, specialized, must differentiate back to the specialized integrand at 30 digits.

*solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). *real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both non-elementary verdicts.

| group | problems | ours | solved | nonelementary | nonelementary-unconfirmed | unsupported | rejected | timeout | wrong | wrong-nonelementary | real-nowhere | unchecked | answered % | CPU s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 Independent test suites / Apostol Problems | 175 | 13 | 13 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Bondarenko Problems | 35 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Bronstein Problems | 14 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Charlwood Problems | 50 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Hearn Problems | 284 | 87 | 82 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 94 | 0.3 |
| 0 Independent test suites / Hebisch Problems | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | - | 0.0 |
| 0 Independent test suites / Jeffrey Problems | 9 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Moses Problems | 113 | 11 | 4 | 0 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 36 | 0.0 |
| 0 Independent test suites / Stewart Problems | 376 | 10 | 10 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 0 Independent test suites / Timofeev Problems | 705 | 105 | 87 | 0 | 0 | 17 | 0 | 0 | 0 | 0 | 1 | 0 | 83 | 0.4 |
| 0 Independent test suites / Welz Problems | 99 | 30 | 4 | 0 | 0 | 26 | 0 | 0 | 0 | 0 | 0 | 0 | 13 | 0.1 |
| 0 Independent test suites / Wester Problems | 9 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100 | 0.0 |
| 1 Algebraic functions | 25876 | 17507 | 13950 | 0 | 0 | 3513 | 0 | 29 | 0 | 0 | 14 | 1 | 80 | 497.1 |
| 2 Exponentials | 965 | 234 | 63 | 0 | 0 | 171 | 0 | 0 | 0 | 0 | 0 | 0 | 27 | 0.9 |
| 3 Logarithms | 3088 | 569 | 181 | 0 | 0 | 388 | 0 | 0 | 0 | 0 | 0 | 0 | 32 | 3.2 |
| 4 Trig functions | 22634 | 17653 | 10310 | 0 | 0 | 7245 | 0 | 4 | 0 | 0 | 94 | 0 | 58 | 206.9 |
| 5 Inverse trig functions | 4630 | 3629 | 991 | 0 | 0 | 2624 | 0 | 0 | 0 | 0 | 14 | 0 | 27 | 17.8 |
| 6 Hyperbolic functions | 5079 | 3760 | 2159 | 0 | 0 | 1595 | 0 | 0 | 0 | 0 | 6 | 0 | 57 | 30.5 |
| 7 Inverse hyperbolic functions | 6581 | 5666 | 2964 | 0 | 0 | 2592 | 0 | 0 | 0 | 0 | 110 | 0 | 52 | 28.8 |
| 8 Special functions | 1949 | 9 | 0 | 0 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0 |
| **all** | 72678 | 49287 | 30822 | 0 | 0 | 18183 | 9 | 33 | 0 | 0 | 239 | 1 | 63 | 786.1 |

Answer size (leaf count beside Rubi's, 30770 solved answers where both read): 25865 within 2 times Rubi's (84%), 4905 larger; median ratio 1.19. A case split counts its largest case.

Most common refusals:

- 4616: Error: could not integrate expression: functions together with parameters are not supported yet (only rational functions in x and the parameters).
- 3637: Error: could not integrate expression: functions together with the square root of a quadratic (with parameters).
- 2862: Error: could not integrate expression: a root of an expression that is not linear in x (with parameters).
- 1867: Error: could not integrate expression: exponents must be integers (at most N in size) when there are parameters.
- 1500: Error: could not integrate expression: an inverse function to a power other than N, or in a denominator, whose cofactors do not integrate algebraicall
- 1212: Error: could not integrate expression: x outside exp, sin and cos.
- 692: Error: could not integrate expression: no elementary antiderivative for generic values of the parameters (a pole of order N times exp, sin or cos, as 
- 492: Error: could not integrate expression: the cofactor of the inverse function does not integrate to a rational function (with parameters).

