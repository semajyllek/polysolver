# Polynomial systems beside SymPy

polysolver (886e97b) `solve "f1, f2, ..."` and SymPy 1.14.0's `solve_poly_system`, 60 s of CPU each. Regenerate with `python3 tools/bench_polysys.py`.

*expected* is the known number of distinct solutions over C (Katsura-n: 2^n; Cyclic-5: 70; dense systems: Bezout's bound, which random coefficients reach). Every point we print is substituted back into the equations: exact ones to 50 digits, decimals to their 10 digits.

| system | variables | expected | ours | ours CPU s | SymPy | count right | our points |
|---|---|---|---|---|---|---|---|
| katsura-2 | 3 | 4 | 4 | 0.00 | 4 in 0.10 s | yes | all satisfy |
| katsura-3 | 4 | 8 | 8 | 0.00 | 2 in 0.04 s | yes | all satisfy |
| katsura-4 | 5 | 16 | 16 | 0.01 | 4 in 35.04 s | yes | all satisfy |
| katsura-5 | 6 | 32 | 32 | 0.58 | > 60 s | yes | all satisfy |
| katsura-6 | 7 | 64 | 64 | 15.64 | > 60 s | yes | all satisfy |
| cyclic-3 | 3 | 6 | 6 | 0.00 | 6 in 0.11 s | yes | all satisfy |
| cyclic-5 | 5 | 70 | 70 | 0.16 | > 60 s | yes | all satisfy |
| dense-2-2-1 | 2 | 4 | 4 | 0.00 | 4 in 0.12 s | yes | all satisfy |
| dense-2-2-2 | 2 | 4 | 4 | 0.00 | 4 in 0.16 s | yes | all satisfy |
| dense-2-3-1 | 2 | 9 | 9 | 0.00 | 0 in 0.01 s | yes | all satisfy |
| dense-2-3-2 | 2 | 9 | 9 | 0.00 | 0 in 0.01 s | yes | all satisfy |
| dense-3-2-1 | 3 | 8 | 8 | 0.00 | 0 in 0.03 s | yes | all satisfy |
| dense-3-2-2 | 3 | 8 | 8 | 0.00 | 0 in 0.03 s | yes | all satisfy |
| dense-2-4-1 | 2 | 16 | 16 | 0.02 | 0 in 0.05 s | yes | all satisfy |
| dense-2-4-2 | 2 | 16 | 16 | 0.03 | 0 in 0.06 s | yes | all satisfy |
| dense-3-3-1 | 3 | 27 | 27 | 1.47 | > 60 s | yes | all satisfy |
| dense-3-3-2 | 3 | 27 | 27 | 1.30 | > 60 s | yes | all satisfy |
| random-1 | 3 | - | - | 0.00 | NotImplementedError | - | refused: Error: infinitely many solutions (the system is not zero-dimensional). |
| random-2 | 3 | - | - | 0.00 | NotImplementedError | - | refused: Error: infinitely many solutions (the system is not zero-dimensional). |
| random-3 | 3 | - | - | 0.00 | NotImplementedError | - | refused: Error: infinitely many solutions (the system is not zero-dimensional). |
| random-4 | 3 | - | 4 | 0.00 | 4 in 0.01 s | - | all satisfy |
| random-5 | 3 | - | 16 | 0.01 | 0 in 0.09 s | - | all satisfy |
| random-6 | 3 | - | - | 0.00 | NotImplementedError | - | refused: Error: infinitely many solutions (the system is not zero-dimensional). |
| random-7 | 3 | - | - | 0.00 | NotImplementedError | - | refused: Error: infinitely many solutions (the system is not zero-dimensional). |
| random-8 | 3 | - | 0 | 0.00 | 0 in 0.00 s | - | all satisfy |
| random-9 | 3 | - | 9 | 0.01 | 2 in 0.05 s | - | all satisfy |
| random-10 | 3 | - | - | 0.00 | NotImplementedError | - | refused: Error: infinitely many solutions (the system is not zero-dimensional). |

Wrong counts or failing points: 0.
