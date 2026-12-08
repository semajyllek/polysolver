#!/usr/bin/env python3
"""Elliptic answers differentiated numerically, not symbolically, at points on the whole line where the integrand is
real: F evaluated by mpmath (sqrt principal, asin and the like on their cuts as SymPy and Mathematica take them). Two
failures count: F real at a point where F' != f (wrong), and F real nowhere on the principal domain, where every
written root is real (the answer misses the natural intervals; with one written root over a cubic both intervals are
principal and one amplitude covers one of them, as Rubi's answers do). Where F is complex off the principal domain (an
amplitude past its own interval, whose continuation is a convention), it is not judged: Rubi's answers are the same.
SymPy's symbolic derivative follows the algebra, not the branches, so it sees neither failure.

    python3 tools/audit_branches.py                       # the solved elliptic answers of the last Rubi runs (no parameters, specialized)
    python3 tools/audit_branches.py --cli "1/(sqrt(x)*sqrt(x^2-1))"    # one integrand through ./polysolver
    python3 tools/audit_branches.py --from FILE         # the integrands of an earlier --out file, answered again
"""
import argparse, json, os, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import crosscheck_sympy as cs

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = os.path.expanduser("~/.cache/polysolver")
POINTS = [k / 16 + 0.0071 for k in range(-160, 161, 3)]
def elliptic_pi(n, phi, m):
    """Π(n; φ|m), the principal value (real part) when every argument is real and n·sin²φ > 1 crosses the pole, as the
    engine and Mathematica take it."""
    v = mp.ellippi(n, phi, m)
    return mp.re(v) if all(mp.im(mp.mpc(a)) == 0 for a in (n, phi, m)) else v


MODULES = [{"elliptic_f": mp.ellipf, "elliptic_e": mp.ellipe, "elliptic_pi": elliptic_pi}, "mpmath"]


def first_answer(out):
    """The answer of a CLI output (no cases), None for cases, proofs and refusals."""
    answer = out.split("\nnote:")[0].strip()
    if not answer or answer.startswith(("no elementary", "if ", "Error")) or "\n" in answer:
        return None
    return answer


def written_radicands(f):
    """The bases of f's fractional powers (its written roots), as functions of x."""
    return [sp.lambdify(cs.x, p.base, "mpmath") for p in f.atoms(sp.Pow) if p.exp.is_Rational and not p.exp.is_Integer]


def real(v, scale):
    return abs(mp.mpc(v).imag) <= mp.mpf(10) ** -20 * (1 + scale)


def audit(pair):
    """(integrand, points compared, the x where F is real and F' != f, the principal x where F is not real when it is real
    at none)."""
    text, answer = pair
    try:
        f, F = cs.to_sympy(text.replace("^", "**")), cs.to_sympy(answer.replace("ln(abs(", "log(Abs("))   # ln|u| real (not log(u))
        fv, Fv, bases = sp.lambdify(cs.x, f, MODULES), sp.lambdify(cs.x, F, MODULES), written_radicands(f)
    except Exception:
        return text, 0, [], []
    compared, wrong, missed, covered = 0, [], [], 0
    with mp.workdps(30):
        for x0 in POINTS:
            try:
                v = mp.mpc(fv(mp.mpf(x0)))
                if not real(v, abs(v)) or abs(v) > 10 ** 6:
                    continue
                principal = all(mp.re(b(mp.mpf(x0))) > 0 for b in bases)
                value = mp.mpc(Fv(mp.mpf(x0)))
                if not real(value, abs(value)):
                    if principal:
                        missed.append(float(x0))
                    continue
                covered += principal
                d = mp.diff(lambda t: mp.mpc(Fv(t)), mp.mpf(x0), h=mp.mpf(10) ** -12)
            except (ZeroDivisionError, ValueError, TypeError, OverflowError):
                continue
            if not mp.isfinite(d):
                continue
            compared += 1
            if abs(d - v.real) > mp.mpf(10) ** -8 * (1 + abs(v)):
                wrong.append(float(x0))
    return text, compared, wrong, missed if not covered else []


def run_cli(text):
    """The CLI's answer (no cases), None otherwise."""
    out = subprocess.run([os.path.join(ROOT, "polysolver"), "integrate", text], capture_output=True, text=True, timeout=60).stdout
    return first_answer(out)


def from_runs():
    """(integrand, answer) of the solved elliptic answers in the last plain and specialized Rubi runs, once each."""
    seen, pairs = set(), []
    for name in ("rubi-results.jsonl", "rubi-results-params.jsonl"):
        for line in open(os.path.join(CACHE, name)):
            r = json.loads(line)
            ans = first_answer(r.get("out", "")) if r.get("verdict") == "solved" else None
            if ans and "elliptic" in ans and r["cli"] not in seen:
                seen.add(r["cli"])
                pairs.append((r["cli"], ans))
    return pairs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cli", help="one integrand, through ./polysolver")
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--out", help="write the failures (JSON lines) here")
    ap.add_argument("--from", dest="source", help="re-audit the integrands of an earlier --out file through ./polysolver")
    a = ap.parse_args()
    if a.cli:
        pairs = [(a.cli, run_cli(a.cli))]
    elif a.source:
        texts = [json.loads(l)["cli"] for l in open(a.source)]
        with ProcessPoolExecutor(a.jobs) as ex:
            outs = list(ex.map(run_cli, texts, chunksize=8))
        pairs = [(t, o) for t, o in zip(texts, outs) if o]
    else:
        pairs = from_runs()
    with ProcessPoolExecutor(a.jobs) as ex:
        rows = list(ex.map(audit, pairs, chunksize=8))
    wrong = [r for r in rows if r[2]]
    missed = [r for r in rows if r[3] and not r[2]]
    print(f"{len(rows)} answers, {sum(r[1] for r in rows)} points compared: {len(wrong)} wrong where real, "
          f"{len(missed)} real nowhere on the principal domain")
    for t, n, w, m in (wrong + missed)[:40]:
        print(f"  {t}: wrong at {len(w)} of {n} points{f' [{min(w):.3g}, {max(w):.3g}]' if w else ''}, "
              f"not real at {len(m)} principal points{f' [{min(m):.3g}, {max(m):.3g}]' if m else ''}")
    if a.out:
        with open(a.out, "w") as f:
            f.writelines(json.dumps({"cli": t, "compared": n, "wrong": w, "missed": m}) + "\n" for t, n, w, m in wrong + missed)
    return 1 if wrong or missed else 0


if __name__ == "__main__":
    sys.exit(main())
