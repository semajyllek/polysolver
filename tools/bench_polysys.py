#!/usr/bin/env python3
"""Polynomial systems beside SymPy's solve_poly_system: Katsura-n (2^n solutions), Cyclic-3 and Cyclic-5, dense
random systems (as many solutions as Bezout's bound, generically) and seeded ones. For each: our solution count and
CPU, SymPy's, and every one of our points substituted back into the equations (exact ones at 50 digits, decimals to
their 10 digits). Writes bench/POLYSYS.md.

    python3 tools/bench_polysys.py             # needs sympy and ./polysolver (make cli)
"""
import os, random, re, resource, signal, subprocess, sys, time
import sympy as sp
import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_groebner as gb

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CLI = os.path.join(ROOT, "polysolver")
LIMIT = 60


def dense(n, degree, seed):
    """n random dense polynomials of the given degree in n variables: Bezout's bound degree^n solutions, generically."""
    rnd = random.Random(seed)
    x = gb.ring(n)
    monos = [m for m in sp.itermonomials(x, degree)]
    return x, [sp.expand(sum(rnd.randint(-9, 9) * m for m in monos)) for _ in range(n)]


def ours(eqs):
    """Our output text, or None (and the reason) on a refusal."""
    text = ", ".join(str(e).replace("**", "^") for e in eqs)
    limit = lambda: resource.setrlimit(resource.RLIMIT_CPU, (LIMIT, LIMIT + 1))
    p = subprocess.run([CLI, "solve", text], capture_output=True, text=True, preexec_fn=limit)
    return (p.stdout.strip(), None) if p.returncode == 0 else (None, (p.stderr.strip() or "killed")[:80])


def points(text, gens):
    """Our solutions as (dict of values, exact?) and the count of non-real ones given only as a count."""
    names = {str(g): g for g in gens}
    names["i"] = sp.I
    pts, hidden = [], 0
    for line in text.splitlines():
        m = re.match(r"\s*\((\d+) non-real", line)
        if m:
            hidden += int(m.group(1))
            continue
        if line.startswith("no solutions") or " where " in line:
            continue
        exact = "~" not in line
        vals = {}
        for part in line.strip().split(", "):
            name, value = re.split(r" [=~] ", part, maxsplit=1)
            vals[names[name.strip()]] = sp.sympify(value.replace("^", "**"), locals=names)
        pts.append((vals, exact))
    return pts, hidden


def satisfied(eqs, pts):
    """Every point makes every equation vanish: to 50 digits when exact, relative 1e-6 for 10-digit decimals."""
    for vals, exact in pts:
        for e in eqs:
            v = complex(sp.N(e.subs(vals), 60))
            scale = 1 + sum(abs(complex(sp.N(t.subs(vals), 30))) for t in sp.Add.make_args(e))
            if abs(v) > (1e-40 if exact else 1e-6) * scale:
                return False
    return True


def theirs(eqs, gens):
    """SymPy's solution count and CPU, or a note."""
    def stop(*_):
        raise TimeoutError
    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, LIMIT)
    t = time.process_time()
    try:
        sols = sp.solve_poly_system(eqs, *gens)
        return (len(sols) if sols is not None else 0), time.process_time() - t, None
    except TimeoutError:
        return None, time.process_time() - t, f"> {LIMIT} s"
    except Exception as ex:
        return None, time.process_time() - t, type(ex).__name__
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)


def run(name, gens, eqs, expected):
    before = resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime
    text, why = ours(eqs)
    our_cpu = resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime - before
    if text is None:
        our_count, check = "-", f"refused: {why}"
    else:
        pts, hidden = points(text, gens)
        our_count = len(pts) + hidden
        check = "all satisfy" if satisfied(eqs, pts) else "A POINT FAILS"
    count, their_cpu, note = theirs(eqs, gens)
    sympy_col = f"{count} in {their_cpu:.2f} s" if note is None else note
    agree = "-" if expected is None else ("yes" if our_count == expected else "NO")
    row = f"| {name} | {len(gens)} | {expected if expected is not None else '-'} | {our_count} | {our_cpu:.2f} | {sympy_col} | {agree} | {check} |"
    print(row, flush=True)
    return row, agree == "NO" or "FAILS" in check


def main():
    systems = [(f"katsura-{n}", *gb.katsura(n), 2 ** n) for n in range(2, 7)]
    systems += [("cyclic-3", *gb.cyclic(3), 6), ("cyclic-5", *gb.cyclic(5), 70)]
    systems += [(f"dense-{n}-{d}-{s}", *dense(n, d, s), d ** n) for n, d in [(2, 2), (2, 3), (3, 2), (2, 4), (3, 3)] for s in (1, 2)]
    systems += [(f"random-{s}", *gb.random_system(s), None) for s in range(1, 11)]
    rows, bad = [], 0
    for name, gens, eqs, expected in systems:
        row, wrong = run(name, gens, eqs, expected)
        rows.append(row)
        bad += wrong
    commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    md = ["# Polynomial systems beside SymPy", "",
          f"polysolver ({commit}) `solve \"f1, f2, ...\"` and SymPy {sp.__version__}'s `solve_poly_system`, {LIMIT} s of "
          "CPU each. Regenerate with `python3 tools/bench_polysys.py`.", "",
          "*expected* is the known number of distinct solutions over C (Katsura-n: 2^n; Cyclic-5: 70; dense systems: "
          "Bezout's bound, which random coefficients reach). Every point we print is substituted back into the equations: "
          "exact ones to 50 digits, decimals to their 10 digits.", "",
          "| system | variables | expected | ours | ours CPU s | SymPy | count right | our points |", "|---|---|---|---|---|---|---|---|",
          *rows, "", f"Wrong counts or failing points: {bad}."]
    open(os.path.join(ROOT, "bench", "POLYSYS.md"), "w").write("\n".join(md) + "\n")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
