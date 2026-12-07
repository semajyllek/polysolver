#ifndef POLYSYS_H
#define POLYSYS_H

// Polynomial systems with finitely many solutions, solved exactly over C (polysys.c): rational points, points in
// Q(√m), and the others as x_i = h_i(t) with q(t) = 0 plus decimals; each certified against the inputs.
// "f1, f2, ..." in the letters' variables (x first, then a .. z); NULL with *why when not solved.
char* solve_polynomial_system(const char* text, const char** why);

#endif
