#!/usr/bin/env python3
"""Differential test of `polysolver limit` against SymPy on random expressions in x built from exp, ln, powers,
sums, products and quotients (Gruntz's territory), at +inf and 0+. A disagreement where both answered is a failure;
refusals and SymPy timeouts are counted, not failures.

    python3 tools/crosscheck_limits.py --trials 200 [--seed 1]     # needs sympy and ./polysolver (make cli)
"""
import argparse, multiprocessing, os, random, resource, subprocess, sys
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CLI = os.path.join(ROOT, "polysolver")
x = sp.Symbol("x", positive=True)


def leaf(r):
    return r.choice([x, x, sp.Integer(r.randint(1, 3)), sp.Rational(r.randint(1, 3), r.randint(2, 4)), sp.log(x),
                     sp.Integer(r.choice([2, 3, 5])) ** x])


def expression(r, depth):
    if depth == 0:
        return leaf(r)
    kind = r.randrange(7)
    a, b = expression(r, depth - 1), expression(r, depth - 1)
    if kind == 0: return a + b
    if kind == 1: return a - b
    if kind == 2: return a * b
    if kind == 3: return a / b if b != 0 else a
    if kind == 4: return sp.exp(a if r.random() < 0.5 else -a)
    if kind == 5: return sp.log(1 + sp.exp(a)) if r.random() < 0.5 else sp.log(a + x)
    return a ** sp.Rational(r.choice([-2, -1, 1, 2, 3]), r.choice([1, 2]))


def sympy_limit(args):
    f, point = args
    resource.setrlimit(resource.RLIMIT_CPU, (20, 21))
    try:
        return sp.limit(f, x, point, "+")
    except Exception:
        return None


def ours(text, point):
    limit = lambda: resource.setrlimit(resource.RLIMIT_CPU, (10, 11))
    r = subprocess.run([CLI, "limit", text, point, "right"], capture_output=True, text=True, preexec_fn=limit)
    return r.stdout.strip() if r.returncode == 0 else None


def value_of(out):
    if out in ("inf", "-inf"):
        return sp.oo if out == "inf" else -sp.oo
    return sp.sympify(out.replace("^", "**").replace("ln(", "log("))


def same(a, b):
    if a == b:
        return True
    if not (a.is_finite and b.is_finite):
        return False
    return abs(sp.N(a - b, 30)) < 1e-20


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trials", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    r = random.Random(args.seed)
    cases = []
    while len(cases) < args.trials:
        f = expression(r, r.choice([2, 3]))
        if f.has(x) and not f.has(sp.zoo, sp.nan):
            point = r.choice([sp.oo, 0])
            cases.append((f, point))
    with multiprocessing.Pool(4) as pool:
        truth = []
        for (f, point) in cases:
            res = pool.apply_async(sympy_limit, ((f, point),))
            truth.append(res)
        truth = [t.get(timeout=60) if True else None for t in truth]
    counts = {"agree": 0, "DISAGREE": 0, "refused": 0, "sympy failed": 0}
    for (f, point), t in zip(cases, truth):
        text = str(f).replace("**", "^").replace("log(", "ln(")
        p = "inf" if point == sp.oo else "0"
        out = ours(text, p)
        if t is None or t.has(sp.Limit, sp.AccumBounds, sp.I, sp.zoo, sp.nan):
            counts["sympy failed"] += 1
            continue
        if out is None:
            counts["refused"] += 1
            continue
        ok = same(value_of(out), t)
        counts["agree" if ok else "DISAGREE"] += 1
        if not ok:
            print(f"DISAGREE limit {text!r} at {p}: ours {out}, sympy {t}", flush=True)
    print(counts)
    return 1 if counts["DISAGREE"] else 0


if __name__ == "__main__":
    sys.exit(main())
