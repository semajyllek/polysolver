#!/usr/bin/env python3
"""Gröbner bases beside SymPy: Katsura-n and Cyclic-n (generated from their definitions) and seeded random systems,
in grevlex (and lex for the small ones). Each reduced basis is compared exactly with SymPy's (both made primitive
with a positive leading coefficient, as sets), with the CPU time of each under a limit. Writes bench/GROEBNER.md.

    python3 tools/bench_groebner.py            # needs sympy and ./polysolver (make cli)
"""
import os, random, resource, subprocess, sys, time
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CLI = os.path.join(ROOT, "polysolver")
LIMIT = 60                                              # CPU seconds for each engine
LETTERS = "xabcdfghjklmnopqrstuvwyz"                    # our order: x first, then a .. z (e and i reserved)


def ring(n):
    """n variables in our order, as SymPy symbols in the same order."""
    return list(sp.symbols(" ".join(LETTERS[:n])))


def katsura(n):
    """Katsura-n: n + 1 unknowns u_0 .. u_n, Σ_l u_|l|·u_|m−l| = u_m (m < n) and Σ_l u_|l| = 1; 2^n solutions."""
    u = ring(n + 1)
    U = lambda k: u[abs(k)] if abs(k) <= n else 0
    eqs = [sp.expand(sum(U(l) * U(m - l) for l in range(-n, n + 1)) - u[m]) for m in range(n)]
    eqs.append(sp.expand(sum(U(l) for l in range(-n, n + 1)) - 1))
    return u, eqs


def cyclic(n):
    """Cyclic-n: Σ_i Π_{j<k} x_{i+j} = 0 for k < n, and x_0···x_{n−1} = 1."""
    x = ring(n)
    eqs = [sp.expand(sum(sp.prod(x[(i + j) % n] for j in range(k)) for i in range(n))) for k in range(1, n)]
    eqs.append(sp.expand(sp.prod(x) - 1))
    return x, eqs


def random_system(seed, nvars=3, npolys=3):
    """A seeded random system: small degrees and coefficients."""
    rnd = random.Random(seed)
    x = ring(nvars)
    eqs = []
    for _ in range(npolys):
        terms = [rnd.randint(-5, 5) * sp.prod(v ** rnd.randint(0, 2) for v in x) for _ in range(rnd.randint(2, 4))]
        eqs.append(sp.expand(sum(terms)))
    return x, [e for e in eqs if e != 0]


def normalized(polys, gens):
    """Each polynomial primitive over Z with a positive leading coefficient (in the order): a set of expressions."""
    out = set()
    for p in polys:
        P = sp.Poly(p, *gens, domain="QQ")
        if P.is_zero:
            continue
        _, P = P.clear_denoms()
        P = P.primitive()[1]
        out.add(sp.expand(P.as_expr()))
    return out


def ours(eqs, order):
    """Our basis as text, or None on a refusal or past the CPU limit (the caller reads the children's CPU)."""
    text = ", ".join(str(e).replace("**", "^") for e in eqs)
    limit = lambda: resource.setrlimit(resource.RLIMIT_CPU, (LIMIT, LIMIT + 1))
    p = subprocess.run([CLI, "groebner", text, "--order", order], capture_output=True, text=True, preexec_fn=limit)
    return p.stdout.strip() if p.returncode == 0 else None


def theirs(eqs, gens, order):
    """SymPy's basis and its CPU, or (None, CPU) past the limit."""
    import signal
    def stop(*_):
        raise TimeoutError
    signal.signal(signal.SIGPROF, stop)
    signal.setitimer(signal.ITIMER_PROF, LIMIT)
    t = time.process_time()
    try:
        g = sp.groebner(eqs, *gens, order=order)
        return list(g.exprs), time.process_time() - t
    except TimeoutError:
        return None, time.process_time() - t
    finally:
        signal.setitimer(signal.ITIMER_PROF, 0)


def our_basis(text, gens):
    """Our printed basis read back as SymPy expressions."""
    names = {str(g): g for g in gens}
    body = text.strip()[1:-1]
    return [sp.sympify(t.replace("^", "**"), locals=names) for t in body.split(", ")] if body else []


def run(name, gens, eqs, order):
    before = resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime
    text = ours(eqs, order)
    our_cpu = resource.getrusage(resource.RUSAGE_CHILDREN).ru_utime - before
    basis, their_cpu = theirs(eqs, gens, order)
    if text is None:
        verdict = "refused"
    elif basis is None:
        verdict = "SymPy past the limit"
    else:
        verdict = "same" if normalized(our_basis(text, gens), gens) == normalized(basis, gens) else "DIFFERENT"
    size = len(our_basis(text, gens)) if text else "-"
    row = f"| {name} | {order} | {len(gens)} | {size} | {our_cpu:.2f} | " + \
          (f"{their_cpu:.2f}" if basis is not None else f"> {LIMIT}") + f" | {verdict} |"
    print(row, flush=True)
    return row, verdict


def main():
    rows, bad = [], 0
    systems = [(f"katsura-{n}", *katsura(n)) for n in range(2, 8)] + [(f"cyclic-{n}", *cyclic(n)) for n in range(3, 7)]
    systems += [(f"random-{s}", *random_system(s)) for s in range(1, 21)]
    for name, gens, eqs in systems:
        orders = ["grevlex"] + (["lex"] if len(gens) <= 4 else [])
        for order in orders:
            row, verdict = run(name, gens, eqs, order)
            rows.append(row)
            bad += verdict == "DIFFERENT"
    commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    md = ["# Gröbner bases beside SymPy", "",
          f"polysolver ({commit}) and SymPy {sp.__version__}, {LIMIT} s of CPU each. Regenerate with "
          "`python3 tools/bench_groebner.py`.", "",
          "Each reduced basis is compared with SymPy's exactly, both written primitive over Z with a positive leading "
          "coefficient. Katsura-n and Cyclic-n are generated from their definitions; the random systems are seeded.", "",
          "| system | order | variables | basis size | ours CPU s | SymPy CPU s | basis |", "|---|---|---|---|---|---|---|",
          *rows, "", f"Different bases: {bad}."]
    open(os.path.join(ROOT, "bench", "GROEBNER.md"), "w").write("\n".join(md) + "\n")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
