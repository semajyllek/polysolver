# Limits against SymPy's asserted values

polysolver (02444f1) on every `assert limit(...) == value` in SymPy 1.14.0's test_limits.py and test_demidovich.py whose function is in our language (x the only symbol, elementary functions, E as exp(1)). SymPy's default direction is the right side. Regenerate with `python3 tools/bench_limits.py`.

| in language | right | wrong | refused |
|---|---|---|---|
| 51 | 35 | 0 | 16 |

Refusals by reason:

- 9: an essential singularity (a pole inside exp, sin or cos).
- 3: a logarithmic term such as ln(x) (Gruntz's algorithm).
- 2: a fractional power of a constant that is not a perfect po
- 2: a fractional power of a negative number (not real on this
