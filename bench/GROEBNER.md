# Gröbner bases beside SymPy

polysolver (47a114a) and SymPy 1.14.0, 60 s of CPU each. Regenerate with `python3 tools/bench_groebner.py`.

Each reduced basis is compared with SymPy's exactly, both written primitive over Z with a positive leading coefficient. Katsura-n and Cyclic-n are generated from their definitions; the random systems are seeded.

| system | order | variables | basis size | ours CPU s | SymPy CPU s | basis |
|---|---|---|---|---|---|---|
| katsura-2 | grevlex | 3 | 4 | 0.00 | 0.00 | same |
| katsura-2 | lex | 3 | 3 | 0.00 | 0.00 | same |
| katsura-3 | grevlex | 4 | 7 | 0.00 | 0.01 | same |
| katsura-3 | lex | 4 | 4 | 0.01 | 0.04 | same |
| katsura-4 | grevlex | 5 | 13 | 0.00 | 0.11 | same |
| katsura-5 | grevlex | 6 | 22 | 0.02 | 0.95 | same |
| katsura-6 | grevlex | 7 | 41 | 0.21 | 11.31 | same |
| katsura-7 | grevlex | 8 | 74 | 2.58 | > 60 | SymPy past the limit |
| cyclic-3 | grevlex | 3 | 3 | 0.00 | 0.00 | same |
| cyclic-3 | lex | 3 | 3 | 0.00 | 0.00 | same |
| cyclic-4 | grevlex | 4 | 7 | 0.00 | 0.01 | same |
| cyclic-4 | lex | 4 | 6 | 0.00 | 0.00 | same |
| cyclic-5 | grevlex | 5 | 20 | 0.01 | 0.42 | same |
| cyclic-6 | grevlex | 6 | 45 | 4.68 | 46.72 | same |
| random-1 | grevlex | 3 | 5 | 0.00 | 0.00 | same |
| random-1 | lex | 3 | 4 | 0.00 | 0.00 | same |
| random-2 | grevlex | 3 | 4 | 0.00 | 0.00 | same |
| random-2 | lex | 3 | 4 | 0.00 | 0.00 | same |
| random-3 | grevlex | 3 | 5 | 0.00 | 0.00 | same |
| random-3 | lex | 3 | 4 | 0.00 | 0.00 | same |
| random-4 | grevlex | 3 | 4 | 0.00 | 0.00 | same |
| random-4 | lex | 3 | 4 | 0.00 | 0.00 | same |
| random-5 | grevlex | 3 | 11 | 0.00 | 0.03 | same |
| random-5 | lex | 3 | 3 | 0.03 | 0.09 | same |
| random-6 | grevlex | 3 | 8 | 0.00 | 0.01 | same |
| random-6 | lex | 3 | 4 | 0.00 | 0.00 | same |
| random-7 | grevlex | 3 | 8 | 0.00 | 0.01 | same |
| random-7 | lex | 3 | 7 | 0.00 | 0.00 | same |
| random-8 | grevlex | 3 | 1 | 0.00 | 0.00 | same |
| random-8 | lex | 3 | 1 | 0.00 | 0.00 | same |
| random-9 | grevlex | 3 | 8 | 0.00 | 0.02 | same |
| random-9 | lex | 3 | 6 | 0.01 | 0.05 | same |
| random-10 | grevlex | 3 | 5 | 0.00 | 0.00 | same |
| random-10 | lex | 3 | 5 | 0.00 | 0.00 | same |
| random-11 | grevlex | 3 | 6 | 0.00 | 0.01 | same |
| random-11 | lex | 3 | 3 | 0.01 | 0.02 | same |
| random-12 | grevlex | 3 | 5 | 0.00 | 0.00 | same |
| random-12 | lex | 3 | 8 | 0.00 | 0.00 | same |
| random-13 | grevlex | 3 | 8 | 0.00 | 0.01 | same |
| random-13 | lex | 3 | 4 | 0.00 | 0.02 | same |
| random-14 | grevlex | 3 | 7 | 0.00 | 0.01 | same |
| random-14 | lex | 3 | 4 | 0.00 | 0.01 | same |
| random-15 | grevlex | 3 | 6 | 0.00 | 0.00 | same |
| random-15 | lex | 3 | 3 | 0.00 | 0.00 | same |
| random-16 | grevlex | 3 | 6 | 0.00 | 0.01 | same |
| random-16 | lex | 3 | 3 | 0.00 | 0.00 | same |
| random-17 | grevlex | 3 | 14 | 0.00 | 0.12 | same |
| random-17 | lex | 3 | 4 | 0.25 | 1.01 | same |
| random-18 | grevlex | 3 | 1 | 0.00 | 0.00 | same |
| random-18 | lex | 3 | 1 | 0.00 | 0.00 | same |
| random-19 | grevlex | 3 | 9 | 0.00 | 0.01 | same |
| random-19 | lex | 3 | 4 | 0.00 | 0.03 | same |
| random-20 | grevlex | 3 | 4 | 0.00 | 0.01 | same |
| random-20 | lex | 3 | 3 | 0.00 | 0.00 | same |

Different bases: 0.
