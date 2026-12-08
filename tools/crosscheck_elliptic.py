#!/usr/bin/env python3
"""Elliptic answers (elliptic_f, elliptic_e) differentiated by SymPy and compared with the integrand to 25 digits at
points on every interval where the integrand is real, not only the principal one: random cubics k·(x−r1)(x−r2)(x−r3)
with distinct integer roots, biquadratics k·(x²−p)(x²−q) and a + b·x² + c·x⁴ positive on the line (complex roots in x², or b > 0), the roots written joined or apart, numerators up to x², poles at branch points; cubics with one rational root and a complex pair (u = sqrt(x - r)); binomials a + b·x³, a + b·x⁴ with irrational roots (x = k·t); radicands with a square factor h² (ρ = ±h·√V); quartics with a rational root r (x = r + 1/s); fourth roots of a linear base (w = L^(1/4)), of a base in x² (u = x²) or a shifted quadratic; two linear bases (t⁴ = B2/B1); cube roots the same way, two cube roots joined into one quadratic base; roots of sin and cos of one linear argument (t = tan(A/2)); simple poles where w is rational (the third kind, elliptic_pi).

With --letters: integrands with letters (a, b, c, d, z) answered in sign cases; each case is specialized at letter
values satisfying its signs and conditions and checked the same way, and random letter values where no case holds must
leave the integrand real nowhere (no case missing).

    python3 tools/crosscheck_elliptic.py --trials 100 [--seed 1] [--letters]    # needs sympy and ./polysolver (make cli)
"""
import argparse, os, random, subprocess, sys
import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscheck_sympy as cs

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SHAPES = ["({p0} + {p1}*x)/sqrt({k}*(x - {r1})*(x - {r2})*(x - {r3}))",
          "1/(sqrt(x - {r1})*sqrt(x - {r2})*sqrt({r3} - x))",
          "1/(sqrt({r1} - x)*sqrt(x - {r2})*sqrt(x - {r3}))",
          "x^2/sqrt({k}*(x - {r1})*(x - {r2})*(x - {r3}))",
          "1/((x - {r2})*sqrt({k}*(x - {r1})*(x - {r2})*(x - {r3})))",
          "(x - {r2})^(3/2)*sqrt(x - {r1})*sqrt({r3} - x)",
          "sqrt(x - {r1})/sqrt((x - {r2})*({r3} - x))",
          "1/sqrt({k}*(x^2 - {p})*(x^2 - {q}))", "({p0} + {p1}*x + x^2)/sqrt({k}*(x^2 - {p})*(x^2 - {q}))",
          "1/(sqrt({k}*(x^2 - {p}))*sqrt(x^2 - {q}))", "({k}*(x^2 - {p})*(x^2 - {q}))^(3/2)", "sqrt({p} - x^2)*sqrt(x^2 - {q})",
          "1/((x^2 - {p})*sqrt({k}*(x^2 - {p})*(x^2 - {q})))",
          "1/sqrt({a} + {b}*x^2 + {c}*x^4)", "({a} + {b}*x^2 + {c}*x^4)^(3/2)",                # complex roots in x², c/a a square
          "({p0} + {p1}*x + x^2)/sqrt({a} + {b}*x^2 + {c}*x^4)", "1/(x^2*sqrt({a} + {b}*x^2 + {c}*x^4))",
          "x^2/(({a} + {s}*x^2)*sqrt({a} + {b}*x^2 + {c}*x^4))", "sqrt({a} + {b}*x^2 + {c}*x^4)/({a} - {s}*x^2)",   # poles at x² = ∓1/q²
          "1/(({a} + {s}*x^2)^2*sqrt({a} + {b}*x^2 + {c}*x^4))",
          "1/sqrt({A} + {B}*x^2 + {C}*x^4)", "({p0} + {p1}*x + x^2)/sqrt({A} + {B}*x^2 + {C}*x^4)",   # C/A any: (A·C)^(1/4)
          "({A} + {B}*x^2 + {C}*x^4)^(3/2)/x^2", "1/(x^2*sqrt({A} + {B}*x^2 + {C}*x^4))", "(1 + x^2)^2/(sqrt({A} + {B}*x^2 + {C}*x^4))",
          "1/sqrt({k}*(x - {r1})*({A} + {p1}*x + {C}*x^2))", "({p0} + x)*sqrt({k}*(x - {r1}))/sqrt({A} + {p1}*x + {C}*x^2)",   # one rational root
          "sqrt({C}*x)/({A} + {C}*x^2)^(3/2)", "({p0} + {p1}*x)/(sqrt({C}*x)*({A} + {B}*x^2)^(3/2))", "x^(3/2)*sqrt({A} - {p1}*x + {C}*x^2)",
          "x^{m}/sqrt({A} + {C}*x^3)", "({p0} + {p1}*x + x^2)/sqrt({A} - {C}*x^3)", "sqrt({C}*x^3 - {A})/x^{m}",   # binomials: x = k·t
          "({A} + {C}*x^3)^(3/2)*x^{m}", "x^{m}/sqrt({A} - {C}*x^4)", "({p0} + x^2)/sqrt({C}*x^4 - {A})", "({A} - {C}*x^4)^(3/2)/x^4",
          "({p0} + {p1}*x + x^2)/(x*sqrt({A} + {C}*x^3))", "({p0} + x + x^3)*sqrt({A} + {C}*x^4)/x^3",   # a log class beside them
          "x^{m}*sqrt(x)/sqrt({A}*x^2 + {C}*x^4)", "({A}*x^2 + {C}*x^4)^(3/2)/x^(5/2)", "x^{m}/sqrt({A}*x^2 - {C}*x^5)",   # square factors
          "sqrt({A}*x^2 + {C}*x^5)/x^{m}", "({p0} + x)*sqrt((x - {r1})^2*{k}*(x - {r2})*(x - {r3})*(x - {r1} + 5))",
          "x^{m}*sqrt({C}*x)*sqrt({A} + {C}*x^3)", "sqrt({C}*x)/sqrt({A} - {C}*x^3)",            # quartics with a rational root: x = r + 1/s
          "({p0} + x)/sqrt({k}*(x - {r1})*(x - {r2})*(x - {r3})*(x - {r3} - 2))", "1/sqrt((x - {r1})*(x - {r3})*({A} + {p1}*x + {C}*x^2))",
          "({p0} + x)*sqrt({A} + {p1}*x)*({C} + {A}*x)^(1/4)", "({A} + {p1}*x)^(3/2)/({C} + {A}*x)^(1/4)",     # fourth roots: w = L^(1/4)
          "x^{m}/({A} + {C}*x^2)^(1/4)", "({p0} + x)*({A} + {C}*x^2)^(3/4)/x^2", "x^5*({A} + {C}*x^4)^(1/4)",  # u = x²
          "({p0} + {p1}*x)*({A} + {p1}*x + {C}*x^2)^(1/4)",
          "({A} + {p1}*x)^(1/4)*({C} + {A}*x)^(5/4)", "({C} + {A}*x)^(3/4)/({A} + {p1}*x)^(1/4)",            # two bases: t⁴ = B2/B1
          "({C}*x)^(3/2)*({A} + {C}*x^2)^(1/4)", "({A} + {C}*x^2)^(1/4)/sqrt({C}*x)", "x^4*({A} + {C}*x^4)^(1/4)",
          "({A} + {C}*x)^(1/3)/sqrt({p1} + x)", "({p0} + x)*({A} + {C}*x)^(2/3)*sqrt({A} + x)",                  # cube roots
          "x^{m}*({A} + {C}*x^2)^(1/3)", "({A} + {C}*x^2)^(2/3)/x^2", "({A} + {p1}*x)^(1/3)*({C} + {A}*x)^(1/3)", "x/(({A} - x)^(1/3)*({C} + x)^(1/3))",
          "({p0} + cos({A} + {p1}*x))*sqrt(cos({A} + {p1}*x))", "(1/cos({p1}*x))^(3/2)", "sin({A} + x)^2/sqrt(cos({A} + x))",   # t = tan(A/2)
          "({A} + {C}*cos(x)^2)/sqrt({C}*cos(x))", "sqrt(1/cos({A} + {p1}*x))*({p0} + cos({A} + {p1}*x))^2",
          "({p0} + x)/((x - {r3} - {p1})*sqrt({k}*(x - {r1})*(x - {r2})*(x - {r3})))", "1/((2*x - 1)*sqrt(x*(x - {r3} - 1)*(x + {p1})))",   # the third kind
          "1/((x^2 - {s})*sqrt({k}*(x^2 - {p})*(x^2 - {q})))", "sqrt(cos(x))/({A} + cos(x))", "1/(({C} + cos({A} + {p1}*x))*sqrt(cos({A} + {p1}*x)))"]
POINTS = [v / 8 + 0.013 for v in range(-80, 81, 3)]
LETTER_SHAPES = ["1/sqrt(a + b*x^4)", "x^2/sqrt(a + b*x^4)", "sqrt(a + b*x^4)", "(a + b*x^4)^(3/2)/x^2",
                 "1/sqrt(a + b*x^3)", "x/sqrt(a + b*x^3)", "sqrt(a + b*x^3)/x^2", "(z + x)/sqrt(a + b*x^3)",
                 "(c*x)^(3/2)*sqrt(a + b*x^2)", "sqrt(c*x)/(a + b*x^2)^(3/2)", "1/(sqrt(c*x)*sqrt(a + b*x^2))",
                 "x^2/(a + b*x^2)^(1/4)", "(a + b*x^2)^(1/4)/x^2", "(c*x)^(3/2)*(a + b*x^2)^(1/4)", "x*(a + b*x^2)^(1/3)",
                 "x^3/(a + b*x^4)^(1/4)", "(a + b*x)^(1/4)*sqrt(x)",
                 "sqrt(cos(c + d*x))", "z/sqrt(cos(c + d*x))", "(z + y*cos(c + d*x))*cos(c + d*x)^(3/2)",
                 "sqrt(b*cos(c + d*x))", "sin(c + d*x)^2/sqrt(b*cos(c + d*x))", "(a + b*cos(c + d*x))^2/sqrt(cos(c + d*x))",
                 "1/(sqrt(b*sin(c + d*x)))", "sqrt(1/cos(c + d*x))*(z + y/cos(c + d*x))"]
LETTERS = sp.symbols("a b c d y z")
VALUES = [sp.Rational(k, 2) for k in (-7, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 7)]


def compared_points(f, F):
    """(points compared, mismatches) of F' against f on POINTS where f is real."""
    fv, dv = sp.lambdify(cs.x, f, "mpmath"), sp.lambdify(cs.x, sp.diff(F, cs.x), "mpmath")
    compared = bad = 0
    with mp.workdps(40):
        for x0 in POINTS:
            try:
                v = mp.mpc(fv(mp.mpf(x0)))
                if abs(v.imag) > 1e-30:
                    continue                              # not real here
                d = mp.mpc(dv(mp.mpf(x0)))
            except (ZeroDivisionError, ValueError):
                continue
            compared += 1
            bad += abs(d - v) > mp.mpf(10) ** -25 * (1 + abs(v))
    return compared, bad


def run_cli(text):
    return subprocess.run([os.path.join(ROOT, "polysolver"), "integrate", text], capture_output=True, text=True).stdout


def check(text):
    """(points compared, mismatches), or None when refused."""
    answer = run_cli(text).split("\nnote:")[0].strip()
    if not answer or answer.startswith("no elementary") or "elliptic" not in answer:
        return None
    return compared_points(cs.to_sympy(text.replace("^", "**")), cs.to_sympy(answer))


def holds(cond, values):
    """'P > 0', 'P < 0' or 'P != 0' at the values."""
    poly, op = cond.strip().rsplit(" ", 2)[0], cond.strip().rsplit(" ", 2)[1]
    v = cs.to_sympy(poly).subs(values)
    return v > 0 if op == ">" else v < 0 if op == "<" else v != 0


def sign_cases(out):
    """[(conditions, answer)] of the sign cases (no special values), and the 'provided' conditions."""
    cases, provided = [], []
    for line in out.strip().splitlines():
        if line.startswith("provided "):
            provided = line[len("provided "):].split(", ")
        elif line.startswith("if ") and " = " not in line.split(": ", 1)[0]:
            conds, answer = line[3:].split(": ", 1)
            cases.append((conds.split(" and "), answer))
        elif not line.startswith("if ") and not line.startswith("note:") and not cases:
            cases.append(([], line))
    return cases, provided


def real_somewhere(f, values):
    fv = sp.lambdify(cs.x, f.subs(values), "mpmath")
    for x0 in POINTS:
        try:
            if abs(mp.mpc(fv(mp.mpf(x0))).imag) < 1e-30:
                return True
        except (ZeroDivisionError, ValueError):
            pass
    return False


def check_letters(text, r):
    """(points compared, mismatches, cases missing), or None when refused."""
    out = run_cli(text)
    cases, provided = sign_cases(out)
    if not cases or "elliptic" not in out:
        return None
    f = cs.to_sympy(text.replace("^", "**"))
    compared = bad = missing = 0
    for _ in range(12):
        values = {l: r.choice(VALUES) for l in LETTERS}
        if not all(holds(c, values) for c in provided):
            continue
        chosen = [ans for conds, ans in cases if all(holds(c, values) for c in conds)]
        if not chosen:
            missing += real_somewhere(f, values)
            continue
        n, b = compared_points(f.subs(values), cs.to_sympy(chosen[0]).subs(values))
        compared += n
        bad += b
    return compared, bad, missing


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trials", type=int, default=100)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--letters", action="store_true", help="integrands with letters, every sign case specialized")
    a = ap.parse_args()
    r = random.Random(a.seed)
    counts = {"answered": 0, "points": 0, "wrong": 0, "refused": 0}
    if a.letters:
        return letters_main(a, r, counts)
    for t in range(a.trials):
        r1 = r.randint(-4, 0); r2 = r1 + r.randint(1, 3); r3 = r2 + r.randint(1, 3)
        q, p = sorted(r.sample([-3, -2, -1, 1, 2, 3, 4], 2))   # biquadratics: p > q, both nonzero
        a = r.choice([1, 2, 4]); sq = r.choice([1, 2, 3]); c = a * sq * sq; lim = 2 * int((a * c) ** 0.5)   # b² < 4ac
        s_ = a * sq                                     # a·(1 + q²·x²) with q² = √(c/a) = sq
        b = r.randint(-lim + 1, lim - 1)
        A, C = r.choice([2, 3, 5]), r.choice([1, 2, 3, 6, 7])
        limq = 2 * int((A * C) ** 0.5)                  # B² < 4AC, or B > 0 with real negative roots in x²
        B = r.choice([r.randint(-limq + 1, limq - 1), r.randint(limq + 1, limq + 6)])
        text = r.choice(SHAPES).format(r1=r1, r2=r2, r3=r3, p0=r.randint(-3, 3), p1=r.randint(1, 3), k=r.choice([1, -2, 3]), m=r.choice([0, 1, 2, 4]), p=p, q=q, a=a, b=b, c=c, s=s_, A=A, B=B, C=C)
        res = check(text)
        if res is None:
            counts["refused"] += 1
            continue
        counts["answered"] += 1
        counts["points"] += res[0]
        if res[1]:
            counts["wrong"] += 1
            print(f"WRONG {text}: {res[1]} of {res[0]} points", flush=True)
    print(counts)
    return 1 if counts["wrong"] else 0


def letters_main(a, r, counts):
    """--letters: each shape (cycled) checked at letter values in every case."""
    counts["missing"] = 0
    for t in range(a.trials):
        text = LETTER_SHAPES[(t + a.seed) % len(LETTER_SHAPES)]
        res = check_letters(text, r)
        if res is None:
            counts["refused"] += 1
            print(f"REFUSED {text}", flush=True)
            continue
        counts["answered"] += 1
        counts["points"] += res[0]
        counts["missing"] += res[2]
        if res[1] or res[2]:
            counts["wrong"] += 1
            print(f"WRONG {text}: {res[1]} of {res[0]} points, {res[2]} letter values with no case", flush=True)
    print(counts)
    return 1 if counts["wrong"] else 0


if __name__ == "__main__":
    sys.exit(main())
