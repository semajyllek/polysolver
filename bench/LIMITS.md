# Limits against SymPy's asserted values

polysolver (9485aed) on every `assert limit(...) == value` (or `gruntz(...)`) in SymPy 1.14.0's test_limits.py, test_demidovich.py and test_gruntz.py whose function is in our language (x the only symbol, elementary functions, E as exp(1)). SymPy's default direction is the right side. Regenerate with `python3 tools/bench_limits.py`.

| in language | right | wrong | refused |
|---|---|---|---|
| 259 | 197 | 0 | 62 |

Refusals by reason:

- 22: an essential singularity (a pole inside sin or cos oscill
- 14: a base with x in the exponent that could not be proved po
- 8: a fractional power of a constant that is not a perfect po
- 5: an inverse function of a pole other than atan.
- 4: a negative base with x or an irrational number in the exp
- 3: a fractional power of a negative number (not real on this
- 3: an inverse function at a constant other than 0 and ±1.
- 1: sin or cos of a constant outside the field.
- 1: a coefficient too large for Gruntz's series (dense and of
- 1: killed
