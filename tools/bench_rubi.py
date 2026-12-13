#!/usr/bin/env python3
"""Integration benchmark on Rubi's published test suite (72,678 integrals with known answers).

    python3 tools/bench_rubi.py --fetch            # clone the suite at the pinned commit into ~/.cache
    python3 tools/bench_rubi.py                    # run every problem in our input language, write bench/RUBI.md
    python3 tools/bench_rubi.py --only Hearn -j 2  # one file (substring of its path), 2 workers
    python3 tools/bench_rubi.py --sympy 1000       # also SymPy's integrate on a seeded sample (this file's numbers;
                                                   # SymPy's verdicts are reused from ~/.cache when the sample is unchanged)
    python3 tools/bench_rubi.py --check-conversion # our integrands against SymPy's Mathematica parser
    python3 tools/bench_rubi.py --params           # the problems with parameters, each specialized once (PARAM_VALUES),
                                                   # into bench/RUBI-PARAMS.md; --sample N runs a seeded sample of N
    python3 tools/bench_rubi.py --symbolic         # the problems with parameters kept symbolic (bench/RUBI-SYMBOLIC.md):
                                                   # each case judged at two specializations (VALUE_SETS)

The suite stays outside git; only the summary (bench/RUBI.md) is committed. A problem is in our
language when its variable is x and its integrand has no symbolic parameters (a, b, n, ...),
floats, I or functions beyond exp, ln, sqrt and the trig/hyperbolic ones (rewritten in sin, cos
and exp). Each answer is checked: d/dx of it must equal the integrand to 30 digits at sample
points. A "non-elementary" claim is wrong when Rubi's own answer is elementary, since Rubi's
answer then proves the opposite. Needs SymPy (the 3.9 Python here) for the checks.
"""
import argparse
import glob
import json
import os
import random
import re
import resource
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from functools import partial

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "tools"))
import crosscheck_sympy as cs  # noqa: E402  (to_sympy, split_rootsums)
import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

SUITE_URL = "https://github.com/RuleBasedIntegration/MathematicaSyntaxTestSuite"
SUITE_COMMIT = "32b79cedb8a5a80e82e6db9f67e9cdf88cf11217"
CACHE = os.path.expanduser("~/.cache/polysolver")
SUITE = os.path.join(CACHE, "rubi")
CPU_LIMIT = 10  # seconds of CPU per CLI call
DEFAULT_OUT = os.path.join(ROOT, "bench", "RUBI.md")

# Mathematica head -> CLI text around the converted argument u
TEMPLATES = {
    "Sqrt": "sqrt({u})", "Log": "ln({u})", "Exp": "exp({u})",
    "Sin": "sin({u})", "Cos": "cos({u})", "Tan": "tan({u})",
    "Sec": "(1/cos({u}))", "Csc": "(1/sin({u}))", "Cot": "(cos({u})/sin({u}))",
    "Sinh": "((exp({u})-exp(-({u})))/2)", "Cosh": "((exp({u})+exp(-({u})))/2)",
    "Tanh": "((exp({u})-exp(-({u})))/(exp({u})+exp(-({u}))))",
    "Coth": "((exp({u})+exp(-({u})))/(exp({u})-exp(-({u}))))",
    "Sech": "(2/(exp({u})+exp(-({u}))))", "Csch": "(2/(exp({u})-exp(-({u}))))",
    "ArcSin": "asin({u})", "ArcCos": "acos({u})", "ArcTan": "atan({u})",
    "ArcSinh": "asinh({u})", "ArcCosh": "acosh({u})", "ArcTanh": "atanh({u})",
    "ArcCsc": "asin(1/({u}))", "ArcSec": "acos(1/({u}))", "ArcCot": "atan(1/({u}))",
    "ArcCsch": "asinh(1/({u}))", "ArcSech": "acosh(1/({u}))", "ArcCoth": "atanh(1/({u}))",
}
CLI_NAMES = {"x", "exp", "ln", "sin", "cos", "tan", "sqrt", "asin", "acos", "atan", "asinh", "acosh", "atanh"}
# heads that keep a Rubi answer elementary; any other head (Erf, EllipticF, PolyLog, Int, ...) does not
ELEMENTARY = {"x", "E", "Pi", "I", "Rt", "Log", "Sqrt", "Exp", "Sin", "Cos", "Tan", "Cot", "Sec", "Csc",
              "Sinh", "Cosh", "Tanh", "Coth", "Sech", "Csch", "ArcTan", "ArcTanh", "ArcCot", "ArcCoth",
              "ArcSin", "ArcCos", "ArcSinh", "ArcCosh", "ArcSec", "ArcCsc", "ArcSech", "ArcCsch"}
# one specialization of Rubi's parameters for --params: distinct coefficients (so a - b, b^2 - 4ac stay nonzero), all
# positive (one sign case per family), small exponents; F, the base of F^(c(a + b x)), becomes E
PARAM_VALUES = {"a": "2", "b": "3", "c": "5", "d": "7", "e": "11", "f": "13", "g": "17", "h": "19",
                "A": "4", "B": "6", "C": "10", "F": "E", "m": "2", "n": "3", "p": "(1/2)", "q": "2", "r": "3",
                "k": "2", "j": "3"}
WIDE = ["7.13", "9.37", "12.71", "13.7", "17.3", "27.3", "53.9", "101.3", "-7.13", "-13.7", "-27.3", "-101.3"]
POINTS = ["0.37", "1.23", "2.07", "0.81", "3.31", "0.13", "1.71", "2.93", "4.17", "-0.58", "-1.41", "-2.29"]


def fetch():
    """Clone the suite at the pinned commit (about 27 MB) into the cache."""
    if not os.path.isdir(SUITE):
        subprocess.run(["git", "clone", "-q", SUITE_URL, SUITE], check=True)
    subprocess.run(["git", "-C", SUITE, "checkout", "-q", SUITE_COMMIT], check=True)


def top_split(s):
    """Split on commas outside brackets."""
    parts, depth, cur = [], 0, ""
    for ch in s:
        depth += (ch in "([{") - (ch in ")]}")
        if ch == "," and depth == 0:
            parts.append(cur.strip())
            cur = ""
        else:
            cur += ch
    return parts + [cur.strip()]


def problems(path):
    """The {integrand, var, steps, answer} entries of one .m file (an entry may span lines)."""
    out, buf = [], ""
    for line in open(path, encoding="utf-8", errors="replace"):
        if not buf and not line.startswith("{"):
            continue
        buf += line.strip()
        if buf.count("{") - buf.count("}") <= 0 and buf.count("[") == buf.count("]"):
            parts = top_split(buf[1:-1])
            if len(parts) >= 4:
                out.append({"integrand": parts[0], "var": parts[1], "answer": parts[3]})
            buf = ""
    return out


def close_of(s, i):
    """Index of the ']' matching the '[' at s[i]."""
    depth = 0
    for j in range(i, len(s)):
        depth += (s[j] == "[") - (s[j] == "]")
        if depth == 0:
            return j
    raise ValueError("unbalanced")


def operand_end(s, i):
    """End of the power operand starting at s[i]: an atom, a call or a (...) group, then any ^operand
    (Mathematica's ^ is right-associative: E^x^2 is E^(x^2))."""
    j = i + (s[i] == "-")
    while j < len(s) and s[j].isalnum():
        j += 1                                              # an atom, or the name of a call
    if s[j:j + 1] == "(":                                   # a group, or the call's arguments
        depth = 0
        while True:
            depth += (s[j] == "(") - (s[j] == ")")
            j += 1
            if depth == 0:
                break
    return operand_end(s, j + 1) if s[j:j + 1] == "^" else j


def exp_powers(s):
    """E^u -> exp(u) for every power of E."""
    while (m := re.search(r"\bE\^", s)):
        j = operand_end(s, m.end())
        s = s[:m.start()] + "exp(" + s[m.end():j] + ")" + s[j:]
    return s


def convert(s, extra_names=frozenset()):
    """Mathematica integrand -> CLI syntax, or None when it is outside our language (extra_names: parameters allowed)."""
    out, i = "", 0
    while i < len(s):
        m = re.match(r"[A-Za-z][A-Za-z0-9]*\[", s[i:])
        if m:
            head, j = m.group()[:-1], close_of(s, i + m.end() - 1)
            inner = convert(s[i + m.end():j], extra_names)
            if head not in TEMPLATES or inner is None or "," in inner:
                return None
            out += TEMPLATES[head].format(u=inner)
            i = j + 1
        else:
            out += s[i]
            i += 1
    out = exp_powers(out)
    names = set(re.findall(r"[A-Za-z][A-Za-z0-9]*", out))
    if not names <= CLI_NAMES | extra_names or re.search(r"\d\.\d|\d\.(?!\d)", out):
        return None
    return out


def in_language(p):
    """The CLI integrand of a problem, or None."""
    return convert(p["integrand"]) if p["var"] == "x" else None


def specialize(text):
    """Mathematica text with each parameter (a whole name, not a call's head) replaced by its PARAM_VALUES value;
    names outside the table stay, so convert rejects the problem."""
    return re.sub(r"(?<![A-Za-z0-9])[A-Za-z][A-Za-z0-9]*(?![A-Za-z0-9\[])",
                  lambda m: PARAM_VALUES.get(m.group(), m.group()), text)


def specialized(p):
    """The CLI integrand of a problem with parameters, specialized, or None (in our language already, or still not)."""
    if p["var"] != "x" or in_language(p):
        return None
    return convert(specialize(p["integrand"]))


# --symbolic: our parameters are single lowercase letters other than x, e and i; Rubi's other names (e, A, B, C, ...)
# are renamed to letters the problem does not use
OUR_LETTERS = "abcdfghjklmnopqrstuvwyz"
NOT_PARAMETERS = {"x", "E", "I", "Pi"}
# the specializations each case is judged at: all positive, then mixed signs (Rubi's names)
VALUE_SETS = [PARAM_VALUES,
              dict(PARAM_VALUES, a="-2", c="-5", e="-11", g="-17", A="-4", C="-10")]


def renaming(text):
    """Rubi's parameter names in a Mathematica integrand -> our letters (kept when already one), None when there are
    too many."""
    names = set(re.findall(r"(?<![A-Za-z0-9])[A-Za-z][A-Za-z0-9]*(?![A-Za-z0-9\[])", text)) - NOT_PARAMETERS
    free = [c for c in OUR_LETTERS if c not in names]
    rename = {}
    for n in sorted(names):
        if len(n) == 1 and n in OUR_LETTERS:
            rename[n] = n
        elif free:
            rename[n] = free.pop()
        else:
            return None
    return rename


def exponent_at(cli, i):
    """The exponent after the ^ at i: a balanced parenthesized group, or a run of letters and digits."""
    j = i + 1
    while j < len(cli) and cli[j] == " ":
        j += 1
    if j < len(cli) and cli[j] == "(":
        depth = 0
        for k in range(j, len(cli)):
            depth += (cli[k] == "(") - (cli[k] == ")")
            if depth == 0:
                return cli[j:k + 1]
        return cli[j:]
    m = re.match(r"-?[A-Za-z0-9]+", cli[j:])
    return m.group() if m else ""


def symbolic_exponent(cli, letters):
    """Whether some exponent of the CLI text contains a parameter (x^m, x^(2*(m+1)): outside these stages)."""
    return any(set(re.findall(r"[a-z]", exponent_at(cli, i))) & letters for i, ch in enumerate(cli) if ch == "^")


def symbolic(p):
    """(CLI integrand with parameters, Rubi name -> our letter) of a problem with parameters, or (None, None) when it
    is in our language already, has no parameters, or is outside the language with them (symbolic exponents, F^...)."""
    if p["var"] != "x" or in_language(p):
        return None, None
    rename = renaming(p["integrand"])
    if not rename:
        return None, None
    text = re.sub(r"(?<![A-Za-z0-9])[A-Za-z][A-Za-z0-9]*(?![A-Za-z0-9\[])", lambda m: rename.get(m.group(), m.group()), p["integrand"])
    letters = set(rename.values())
    cli = convert(text, frozenset(letters))
    if cli is None or symbolic_exponent(cli, letters):
        return None, None
    return cli, rename


def substituted(text, values):
    """CLI text with each parameter letter (alone, not a function's name) replaced by (value)."""
    return re.sub(r"(?<![A-Za-z])([a-z])(?![A-Za-z(])", lambda m: f"({values[m.group(1)]})" if m.group(1) in values else m.group(1), text)


def sign_holds(cond, values):
    """'P > 0' or 'P < 0' at the values; None when P is 0 there."""
    poly, op = re.match(r"(.*) ([<>]) 0$", cond.strip()).groups()
    v = cs.to_sympy(substituted(poly, values))
    return None if v == 0 else (v > 0) == (op == ">")


def chosen_case(lines, values):
    """The answer of the case whose signs hold at the values (the only line when there are no cases); None when a
    sign is 0 there."""
    if not lines[0].startswith("if "):
        return lines[0]
    for line in lines:
        conds, answer = line[3:].split(": ", 1)
        holds = [sign_holds(c, values) for c in conds.split(" and ")]
        if None in holds:
            return None
        if all(holds):
            return answer
    return None


def symbolic_judgement(prob, out, values):
    """True, False, None (real nowhere) or "unevaluable" at one value set; "skip" when a condition or sign is 0."""
    ours = {letter: values.get(name, "3") for name, letter in prob["rename"].items()}
    lines = out.splitlines()
    provided = next((l[len("provided "):].split(", ") for l in lines if l.startswith("provided ")), [])
    special = lambda l: l.startswith("if ") and " = " in l.split(": ", 1)[0]       # an answer at a special value
    lines = [l for l in lines if not l.startswith("provided ") and not special(l)]
    if any(cs.to_sympy(substituted(c.replace(" != 0", ""), ours)) == 0 for c in provided):
        return "skip"
    answer = chosen_case(lines, ours)
    if answer is None:
        return "skip"
    return derivative_ok(substituted(prob["cli"], ours), substituted(answer, ours))


def symbolic_verdict(prob, out):
    """solved when every value set that applies checks; wrong when one fails."""
    judged = [j for j in (symbolic_judgement(prob, out, v) for v in VALUE_SETS) if j != "skip"]
    if False in judged:
        return "wrong"
    if True in judged:
        return "solved"
    return JUDGED[judged[0]] if judged else "unchecked"


UNSOLVED = {"Int", "Unintegrable", "CannotIntegrate"}  # Rubi's own failures: no evidence either way


def rubi_kind(answer):
    """elementary, special (in Erf, Ei, PolyLog, ...: supports a non-elementary proof) or unsolved."""
    heads = set(re.findall(r"([A-Z][A-Za-z0-9]*)\[", answer))
    return "unsolved" if heads & UNSOLVED else "elementary" if heads <= ELEMENTARY else "special"


CLI_FLAGS = os.environ.get("BENCH_CLI_FLAGS", "").split()   # extra integrate flags (--no-simplify): through the environment,
                                                            # so spawned workers see them too


def run_cli(cli, integrand):
    """(exit code, stdout, first stderr line, CPU seconds) of one integrate call, CPU-limited."""
    limit = lambda: resource.setrlimit(resource.RLIMIT_CPU, (CPU_LIMIT, CPU_LIMIT + 1))
    p = subprocess.Popen([cli, "integrate", integrand, *CLI_FLAGS], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                         text=True, preexec_fn=limit)
    out, err = p.stdout.read(), p.stderr.read()            # small outputs: no pipe deadlock
    _, status, ru = os.wait4(p.pid, 0)                      # reap it ourselves for its own rusage
    p.returncode = -os.WTERMSIG(status) if os.WIFSIGNALED(status) else os.WEXITSTATUS(status)
    p.stdout.close(), p.stderr.close()
    return p.returncode, out.strip(), (err.strip().splitlines() or [""])[0], ru.ru_utime + ru.ru_stime


RECIPROCALS = [(sp.sec, lambda a: 1 / sp.cos(a)), (sp.csc, lambda a: 1 / sp.sin(a)), (sp.cot, lambda a: sp.cos(a) / sp.sin(a)),
               (sp.sech, lambda a: 1 / sp.cosh(a)), (sp.csch, lambda a: 1 / sp.sinh(a)), (sp.coth, lambda a: sp.cosh(a) / sp.sinh(a))]


def numeric(args, e):
    """lambdify to mpmath, with sec/csc/cot and their hyperbolic forms written as quotients first:
    SymPy 1.11 prints sec(x)**2/cot(x) as 1/cos(x)**2/1/tan(x)."""
    for f, g in RECIPROCALS:
        e = e.replace(f, g)
    return sp.lambdify(args, e, "mpmath")


def mp_value(fn, x0):
    """fn(x0) as an mpmath number, or None off its domain."""
    try:
        v = mp.mpc(fn(mp.mpf(x0)))
    except (ZeroDivisionError, ValueError, OverflowError, TypeError):
        return None
    return v if mp.isfinite(v.real) and mp.isfinite(v.imag) else None


def rootsum_spans(answer):
    """(start, end, q, S) of each RootSum(q, t -> t * ln(S)) in the answer, parentheses matched."""
    spans, i = [], 0
    while (j := answer.find("RootSum(", i)) >= 0:
        depth, k = 0, j + len("RootSum")
        while True:                                        # k ends on the closing parenthesis
            depth += {"(": 1, ")": -1}.get(answer[k], 0)
            if depth == 0:
                break
            k += 1
        q, body = answer[j + len("RootSum("):k].split(", t -> t * ln(", 1)
        spans.append((j, k + 1, q, body[:-1]))
        i = k + 1
    return spans


def rootsum_derivative(answer):
    """x0 -> d/dx of an answer with RootSum terms: each RootSum becomes a symbol R_i (the answer is
    linear in them, as in sqrt(3) * RootSum(...)), and R_i' = Σ_t t·S'/S over the roots of q."""
    spans, text, R, terms = rootsum_spans(answer), answer, [], []
    for n, (j, k, q, body) in reversed(list(enumerate(rootsum_spans(answer)))):
        text = text[:j] + f"R{n}" + text[k:]
    for n, (_, _, q, body) in enumerate(spans):
        S, Rn = cs.to_sympy(body), sp.Symbol(f"R{n}")
        roots = sp.Poly(cs.to_sympy(q), cs.t).nroots(n=40, maxsteps=500)
        R.append(Rn)
        terms.append((numeric((cs.x, cs.t), cs.t * sp.diff(S, cs.x) / S), roots))
    F = cs.to_sympy(text, {str(r): r for r in R})
    dF = numeric(cs.x, sp.diff(F, cs.x).subs({r: 0 for r in R}))
    coeffs = [numeric(cs.x, sp.diff(F, r)) for r in R]
    return lambda x0: dF(x0) + sum(c(x0) * sum(g(x0, mp.mpc(r)) for r in roots)
                                   for c, (g, roots) in zip(coeffs, terms))


def is_real(v):
    """v is finite and real to 30 digits."""
    return v is not None and abs(v.imag) <= mp.mpf(10)**-30 * (1 + abs(v))


def sample_points(f):
    """Up to 6 points where f is real and finite: the fixed ones, then a fine grid on [-6, 6] (for
    narrow domains such as sqrt(3x - 4x^2)) and wider points out to ±100 (sqrt(2x - 25)); none when f is real nowhere, such as sqrt(-9 - 4x^2),
    where an answer can hold on one side of a branch point only."""
    real = [x0 for x0 in POINTS if is_real(mp_value(f, x0))]
    if len(real) < 3:
        grid = [str(mp.mpf(k) / 64 + mp.mpf("0.0071")) for k in range(-384, 385)] + WIDE
        real += [x0 for x0 in grid if is_real(mp_value(f, x0))]
        real = real[::max(1, len(real) // 6)]                # spread over the domain
    return real[:6] if len(real) >= 3 else []


def derivative_ok(integrand, answer):
    """d/dx answer == integrand to 30 digits (relative) at sample points."""
    f = numeric(cs.x, cs.to_sympy(integrand))
    dF = rootsum_derivative(answer) if "RootSum" in answer else \
        numeric(cs.x, sp.diff(cs.to_sympy(answer), cs.x))
    return matches(f, dF)


def matches(f, dF):
    """dF == f to 30 digits (relative) at >= 3 sample points; None when f is real nowhere; "unevaluable" when dF cannot
    be evaluated at some point and differs nowhere (SymPy's Piecewise answers: not shown wrong, not shown right)."""
    checked, unevaluable = 0, False
    with mp.workdps(80):                             # room for cancellation (x^20·e^x has 20!-sized terms)
        points = sample_points(f)
        if not points:
            return None
        for x0 in points:
            fx, dx = mp_value(f, x0), mp_value(dF, x0)
            if fx is None:
                continue
            if dx is None:
                unevaluable = True
                continue
            if abs(dx - fx) > mp.mpf(10)**-30 * (1 + abs(fx)):
                return False
            checked += 1
    return "unevaluable" if unevaluable else checked >= 3


JUDGED = {True: "solved", False: "wrong", None: "real-nowhere", "unevaluable": "unchecked"}


def verdict(prob, code, out, err):
    """One outcome: solved, wrong, nonelementary, wrong-nonelementary, unsupported, rejected, timeout."""
    if code is not None and code < 0:
        return "timeout"                                   # killed at the CPU limit
    if code != 0:
        return "unsupported" if "not supported" in err or "could not" in err else "rejected"
    out = "\n".join(l for l in out.splitlines() if not l.startswith("note: "))   # a proof beside a special-function answer
    if out.startswith("no elementary antiderivative"):
        if prob.get("params"):
            return params_proof_verdict(prob)
        kind = rubi_kind(prob["answer"])               # Rubi elementary refutes the proof, if it differentiates back
        if kind == "elementary":                       # (Rubi records 0 for problems it has no answer to)
            return elementary_rubi_verdict(prob)
        return "nonelementary" if kind == "special" else "nonelementary-unconfirmed"
    try:
        if prob.get("rename"):
            return symbolic_verdict(prob, out)
        return JUDGED[derivative_ok(prob["cli"], out)]
    except Exception:                                      # an answer the checker cannot read
        return "unchecked"


def elementary_rubi_verdict(prob):
    """A proof against an elementary Rubi answer: wrong when that answer differentiates to the integrand."""
    try:
        refuted = cs.cpu_limited(20, rubi_answer_holds, prob)
    except Exception:                                  # unreadable, or past the limit
        refuted = None
    return "wrong-nonelementary" if refuted else "nonelementary-unconfirmed"


def params_proof_verdict(prob):
    """A proof on a specialized problem: Rubi's generic answer in special functions may be elementary at these values,
    so it confirms nothing; an elementary one refutes the proof only if, specialized, it differentiates back."""
    if rubi_kind(prob["answer"]) != "elementary":
        return "nonelementary-unconfirmed"
    return elementary_rubi_verdict(prob)


def rubi_answer_holds(prob):
    """Rubi's answer, specialized, differentiates to our specialized integrand (SymPy's Mathematica parser)."""
    from sympy.parsing.mathematica import parse_mathematica
    F = parse_mathematica(specialize(prob["answer"])).subs(sp.Symbol("x"), cs.x)
    return derivative_ok_expr(prob["cli"], F) is True


def derivative_ok_expr(integrand, F):
    """d/dx F == integrand, F a SymPy expression."""
    return matches(numeric(cs.x, cs.to_sympy(integrand)), numeric(cs.x, sp.diff(F, cs.x)))


SIZE_RATIO = 2                                          # within twice Rubi's leaf count: grade A (Abbasi's tests)


def leaf_count(e):
    """Nodes of a SymPy expression, like Mathematica's LeafCount on both sides of the comparison."""
    return sum(1 for _ in sp.preorder_traversal(e))


def answer_lines(out):
    """The general answers of an output: every case line (no special values, no 'provided')."""
    special = lambda l: l.startswith("if ") and " = " in l.split(": ", 1)[0]
    lines = [l for l in out.splitlines() if not l.startswith(("provided ", "note: ")) and not special(l)]
    return [l.split(": ", 1)[1] if l.startswith("if ") else l for l in lines]


def our_size(out):
    """The leaf count of our answer: the largest case's."""
    return max(leaf_count(cs.to_sympy(l)) for l in answer_lines(out))


UNEVALUATED = re.compile(r"\b(Unintegrable|CannotIntegrate|Int|Integrate)\[")   # Rubi gave the integral back


def rubi_size(answer):
    """The leaf count of Rubi's answer (SymPy's Mathematica parser); None when it does not read or is unevaluated
    (Unintegrable[...] is no antiderivative to compare with)."""
    from sympy.parsing.mathematica import parse_mathematica
    if "If[" in answer or not answer.strip() or answer.strip() == "0" or UNEVALUATED.search(answer):
        return None
    return leaf_count(parse_mathematica(answer))


def sizes(row):
    """(ours, Rubi's) leaf counts of a solved row; None for either one that does not read in time."""
    def one(fn, arg):
        try:
            return cs.cpu_limited(10, fn, arg)
        except Exception:
            return None
    return one(our_size, row["out"]), one(rubi_size, row["answer"])


def solve_one(cli, prob):
    """Run and judge one problem; a solved one with both leaf counts."""
    code, out, err, cpu = run_cli(cli, prob["cli"])
    row = dict(prob, code=code, out=out, err=err, cpu=cpu, verdict=verdict(prob, code, out, err))
    if row["verdict"] == "solved":
        row["size"], row["rubi_size"] = sizes(row)
    return row


def load(only, params=False, symbolic_mode=False):
    """Every problem in the suite, tagged with its file and CLI integrand (None outside our language); with params,
    the CLI integrand is the specialized one of a problem with parameters, None for the others and for repeats of
    an integrand seen before (in our language or specialized)."""
    probs, seen = [], set()
    for path in sorted(glob.glob(os.path.join(SUITE, "**", "*.m"), recursive=True)):
        rel = os.path.relpath(path, SUITE)
        if only and only not in rel:
            continue
        for p in problems(path):
            probs.append(dict(p, file=rel, cli=in_language(p)))
    if params or symbolic_mode:
        seen = {p["cli"] for p in probs if p["cli"]}
        for p in probs:
            cli, rename = symbolic(p) if symbolic_mode else (specialized(p), None)
            p["cli"], p["params"], p["rename"] = (cli if cli not in seen else None), True, rename
            seen.add(cli)
    return probs


def sympy_verdict(integrand):
    """SymPy's integrate on one problem, judged like ours: solved (elementary), special (an answer
    in special functions), wrong or failed."""
    f = cs.to_sympy(integrand)
    F = sp.integrate(f, cs.x)
    if F.has(sp.Integral):
        return "failed"
    ok = matches(numeric(cs.x, f), numeric(cs.x, sp.diff(F, cs.x)))
    special = any(not isinstance(a.func, sp.FunctionClass) or a.func.__module__.startswith("sympy.functions.special")
                  for a in F.atoms(sp.Function))       # erf, Ei, li, Si, polylog, hyper, elliptic, ...
    return JUDGED[ok] if ok is not True or not special else "special"   # "unchecked": an answer it cannot evaluate


def child_cpu(code):
    """(stdout, killed, CPU s) of one Python child running code."""
    p = subprocess.Popen([sys.executable, "-c", code], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    out = p.stdout.read().strip()
    _, status, ru = os.wait4(p.pid, 0)                      # its own rusage, as in run_cli
    p.stdout.close()
    return out, os.WIFSIGNALED(status), ru.ru_utime + ru.ru_stime


def startup_cpu():
    """CPU of a child that only imports what sympy_one's children import (subtracted from SymPy's time)."""
    return child_cpu("import sys; sys.path.insert(0,%r); import bench_rubi" % os.path.join(ROOT, "tools"))[2]


def sympy_one(prob):
    """(verdict, CPU s) of sympy_verdict in a CPU-limited child (SymPy can run for hours); timeout when killed."""
    code = ("import sys,resource; sys.path.insert(0,%r); resource.setrlimit(resource.RLIMIT_CPU,(%d,%d));"
            "import bench_rubi as b; print(b.sympy_verdict(%r))"
            % (os.path.join(ROOT, "tools"), 2 * CPU_LIMIT, 2 * CPU_LIMIT + 1, prob["cli"]))
    out, killed, cpu = child_cpu(code)
    return (out.splitlines()[-1] if out else "timeout" if killed else "failed"), cpu


def conversion_ok(prob):
    """Our CLI integrand equals SymPy's own parse of Rubi's Mathematica text, to 30 digits at sample
    points (complex values allowed); None when SymPy's parser cannot read it."""
    from sympy.parsing.mathematica import parse_mathematica
    try:
        text = specialize(prob["integrand"]) if prob.get("params") else prob["integrand"]
        theirs = numeric(cs.x, parse_mathematica(text).subs(sp.Symbol("x"), cs.x))
    except Exception:
        return None
    ours = numeric(cs.x, cs.to_sympy(prob["cli"]))
    with mp.workdps(40):
        pairs = [(mp_value(ours, x0), mp_value(theirs, x0)) for x0 in POINTS]
    pairs = [(a, b) for a, b in pairs if a is not None and b is not None]
    return len(pairs) >= 3 and all(abs(a - b) <= mp.mpf(10)**-30 * (1 + abs(a)) for a, b in pairs)


def conversion_limited(prob):
    """conversion_ok with 5 s of CPU (SymPy's parser can hang on a large input); None past it."""
    try:
        return cs.cpu_limited(5, conversion_ok, prob)
    except TimeoutError:
        return None


def check_conversion(probs, jobs):
    """Print every in-language problem whose conversion disagrees with SymPy's parser."""
    ours = [p for p in probs if p["cli"]]
    with ProcessPoolExecutor(jobs) as ex:
        oks = list(ex.map(conversion_limited, ours, chunksize=32))
    for p, ok in zip(ours, oks):
        if ok is False:
            print("MISMATCH", p["integrand"], "->", p["cli"])
    print(f"conversion: {oks.count(True)} agree, {oks.count(False)} disagree, {oks.count(None)} unreadable by SymPy or past 5 s")


def section(rel):
    """Group label: the top-level directory, with the file for the independent suites."""
    top = rel.split(os.sep)[0]
    return os.path.splitext(rel)[0].replace(os.sep, " / ") if top.startswith("0 ") else top


VERDICTS = ["solved", "nonelementary", "nonelementary-unconfirmed", "unsupported", "rejected", "timeout", "wrong", "wrong-nonelementary", "real-nowhere", "unchecked"]


def answered(c):
    """Answers and proofs: solved plus both non-elementary verdicts."""
    return c["solved"] + c["nonelementary"] + c["nonelementary-unconfirmed"]


def table(rows, total_by_group):
    """Markdown table per group: suite size, in-language count, each verdict and CPU."""
    groups = defaultdict(list)
    for r in rows:
        groups[section(r["file"])].append(r)
    head = "| group | problems | ours | " + " | ".join(VERDICTS) + " | answered % | CPU s |"
    lines = [head, "|" + "---|" * (head.count("|") - 1)]
    for g in sorted(total_by_group):
        rs, c = groups.get(g, []), Counter(r["verdict"] for r in groups.get(g, []))
        rate = f"{100 * answered(c) / len(rs):.0f}" if rs else "-"
        lines.append(f"| {g} | {total_by_group[g]} | {len(rs)} | " + " | ".join(str(c[v]) for v in VERDICTS)
                     + f" | {rate} | {sum(r['cpu'] for r in rs):.1f} |")
    c, n = Counter(r["verdict"] for r in rows), len(rows)
    lines.append(f"| **all** | {sum(total_by_group.values())} | {n} | " + " | ".join(str(c[v]) for v in VERDICTS)
                 + f" | {100 * answered(c) / max(n, 1):.0f} | {sum(r['cpu'] for r in rows):.1f} |")
    return "\n".join(lines)


PARAMS_NOTE = ("This run takes the problems with symbolic parameters, each specialized once: " +
               ", ".join(f"{k} = {v}" for k, v in PARAM_VALUES.items()) + " (other names: left out). *ours* counts "
               "the specialized integrands in our input language, less repeats of each other and of the plain run's. "
               "One specialization exercises one sign case and one exponent per family. Rubi's answer is generic: "
               "one in special functions can be elementary at these values, so every proof is *nonelementary-unconfirmed*, "
               "and *wrong-nonelementary* means Rubi's elementary answer, specialized, differentiates back.")


SYMBOLIC_NOTE = ("This run takes the problems with symbolic parameters as they are (Rubi's e, A, B, C, ... renamed to "
                 "letters the problem does not use); symbolic exponents such as x^m are outside the language. *ours* "
                 "counts the distinct integrands left. An answer is judged at two specializations (all parameters "
                 "positive, then a, c, e, g, A, C negative): the case whose signs hold there, specialized, must "
                 "differentiate back to the specialized integrand at 30 digits.")


def size_lines(rows):
    """Answer size beside Rubi's (Abbasi's grading): solved answers within SIZE_RATIO times Rubi's leaf count, the
    rest larger, the median ratio."""
    pairs = [(r["size"], r["rubi_size"]) for r in rows if r.get("size") and r.get("rubi_size")]
    if not pairs:
        return []
    ratios = sorted(a / b for a, b in pairs)
    within = sum(1 for q in ratios if q <= SIZE_RATIO)
    unevaluated = sum(1 for r in rows if r.get("verdict") == "solved" and UNEVALUATED.search(r.get("answer", "")))
    left_out = f" {unevaluated} solved where Rubi's answer is unevaluated (Unintegrable[...]) are left out." if unevaluated else ""
    return [f"Answer size (leaf count beside Rubi's, {len(pairs)} solved answers where both read): {within} within "
            f"{SIZE_RATIO} times Rubi's ({100 * within / len(pairs):.0f}%), {len(pairs) - within} larger; median ratio "
            f"{ratios[len(ratios) // 2]:.2f}. A case split counts its largest case.{left_out}", ""]


def refusal_reasons(rows, top=8):
    """The most common refusal reasons (first stderr lines, numbers dropped), as markdown lines."""
    c = Counter(re.sub(r"\d+", "N", r["err"])[:150] for r in rows if r["verdict"] in ("unsupported", "rejected"))
    return ["Most common refusals:", ""] + [f"- {n}: {reason}" for reason, n in c.most_common(top)] + [""]


def summary(rows, total_by_group, sympy_lines, params=False, symbolic_mode=False):
    """bench/RUBI.md (or RUBI-PARAMS.md): how the run was made, then the table."""
    version = open(os.path.join(ROOT, "VERSION")).read().strip()
    commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    return "\n".join([
        "# Rubi benchmark" + (", parameters symbolic" if symbolic_mode else ", parameters specialized" if params else ""), "",
        f"polysolver {version} ({commit}) on Rubi's MathematicaSyntaxTestSuite at {SUITE_COMMIT[:7]}, "
        f"{CPU_LIMIT} s of CPU per integral. Regenerate with `python3 tools/bench_rubi.py "
        f"{'--symbolic' if symbolic_mode else '--params' if params else '--sympy 1000'}{' --no-simplify' if CLI_FLAGS else ''}`.", "",
        *([SYMBOLIC_NOTE, ""] if symbolic_mode else [PARAMS_NOTE, ""] if params else []),
        ("" if params else "*ours* counts the problems in our input language (variable x, no symbolic parameters, floats or I). ") +
        "*solved* answers differentiate back to the integrand at 30 digits; *nonelementary* are proofs that Rubi's "
        "answer (in special functions) agrees with; *wrong* and *wrong-nonelementary* are bugs; *unsupported* is "
        "an honest refusal; *rejected* is input the parser or simplifier does not take (such as 2^x). "
        "*real-nowhere* integrands (such as sqrt(-9-4x^2)) are not judged: an answer can hold on one side of a "
        "branch point only. *nonelementary-unconfirmed* are proofs where Rubi also gave up. answered % counts solved and both "
        "non-elementary verdicts.", "",
        table(rows, total_by_group), "", *size_lines(rows), *(refusal_reasons(rows) if symbolic_mode else []), *sympy_lines])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--only", help="run only files whose path contains this")
    ap.add_argument("--cli", default=os.path.join(ROOT, "polysolver"))
    ap.add_argument("-j", "--jobs", type=int, default=4)
    ap.add_argument("--sympy", type=int, default=0, help="also run SymPy on a seeded sample of this many")
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--check-conversion", action="store_true", help="compare our integrands with SymPy's Mathematica parser")
    ap.add_argument("--params", action="store_true", help="the problems with parameters, specialized (bench/RUBI-PARAMS.md)")
    ap.add_argument("--symbolic", action="store_true", help="the problems with parameters kept symbolic (bench/RUBI-SYMBOLIC.md)")
    ap.add_argument("--sample", type=int, default=0, help="only a seeded sample of this many (no summary file)")
    ap.add_argument("--no-simplify", action="store_true", help="integrate with --no-simplify: answers as found (its own cache file and table)")
    a = ap.parse_args()
    if a.fetch:
        return fetch()
    global CLI_FLAGS
    if a.no_simplify:
        os.environ["BENCH_CLI_FLAGS"] = "--no-simplify"
        CLI_FLAGS = ["--no-simplify"]
    probs = load(a.only, a.params, a.symbolic)
    total = Counter(section(p["file"]) for p in probs)
    ours = [p for p in probs if p["cli"]]
    if a.sample:
        ours = random.Random(1).sample(ours, min(a.sample, len(ours)))
    if a.check_conversion:
        return check_conversion(ours, a.jobs)
    with ProcessPoolExecutor(a.jobs) as ex:     # processes: mpmath's precision is global, not per thread
        rows = list(ex.map(partial(solve_one, a.cli), ours, chunksize=16))
    os.makedirs(CACHE, exist_ok=True)
    tag = ("-symbolic" if a.symbolic else "-params" if a.params else "") + ("-unsimplified" if a.no_simplify else "") + ("-only" if a.only or a.sample else "")   # a partial run keeps the full run's files
    with open(os.path.join(CACHE, f"rubi-results{tag}.jsonl"), "w") as f:   # every row, for reading the misses
        f.writelines(json.dumps(r) + "\n" for r in rows)
    sympy_lines = compare_sympy(rows, a.sympy, a.jobs, tag) if a.sympy else []
    md = summary(rows, total, sympy_lines, a.params or a.symbolic, a.symbolic)
    if (a.params or a.symbolic) and a.out == DEFAULT_OUT:
        a.out = os.path.join(ROOT, "bench", "RUBI-SYMBOLIC.md" if a.symbolic else "RUBI-PARAMS.md")
    if a.no_simplify and a.out.endswith(".md"):               # the answers as found have their own table
        a.out = a.out[:-3] + "-UNSIMPLIFIED.md"
    if not a.only and not a.sample:
        os.makedirs(os.path.dirname(a.out), exist_ok=True)
        open(a.out, "w").write(md + "\n")
    print(md)


def cached_sympy(path, sample):
    """SymPy's (verdict, CPU) for the sample from the last run, when it covered the same problems
    with this SymPy (an engine change leaves them valid; unjudged ones are run again, in case the
    checker has learnt to judge them); None otherwise."""
    try:
        old = {r["cli"]: r for r in map(json.loads, open(path))}
    except OSError:
        return None
    hit = [old.get(p["cli"]) for p in sample]
    if any(r is None or r.get("sympy_version", sp.__version__) != sp.__version__ for r in hit):
        return None
    return [sympy_one(p) if r["sympy"] in ("real-nowhere", "wrong") else (r["sympy"], r["sympy_cpu"])   # re-judged
            for p, r in zip(sample, hit)]


def compare_sympy(rows, n, jobs, tag):
    """Both engines on the same seeded sample: solved counts and wrong answers."""
    sample = random.Random(1).sample(rows, min(n, len(rows)))
    path = os.path.join(CACHE, f"rubi-sympy{tag}.jsonl")
    theirs = cached_sympy(path, sample)
    if theirs is None:
        with ThreadPoolExecutor(jobs) as ex:
            theirs = list(ex.map(sympy_one, sample))
    with open(path, "w") as f:                                      # both verdicts per sampled problem
        f.writelines(json.dumps({"cli": r["cli"], "ours": r["verdict"], "sympy": v, "sympy_cpu": c,
                                 "sympy_version": sp.__version__}) + "\n" for r, (v, c) in zip(sample, theirs))
    ours = Counter(r["verdict"] for r in sample)
    sym, base = Counter(v for v, _ in theirs), startup_cpu()
    wrong = [f"`{r['cli']}`" for r, (v, _) in zip(sample, theirs) if v == "wrong"]
    return [f"## Beside SymPy {sp.__version__} (seeded sample of {len(sample)}, {2 * CPU_LIMIT} s CPU each for SymPy)", "",
            "| engine | solved | answer in special functions | proved non-elementary | wrong | answer not evaluable | real nowhere (not judged) | no answer |",
            "|---|---|---|---|---|---|---|---|",
            f"| polysolver | {ours['solved']} | - | {ours['nonelementary'] + ours['nonelementary-unconfirmed']} | "
            f"{ours['wrong'] + ours['wrong-nonelementary']} | {ours['unchecked']} | {ours['real-nowhere']} | "
            f"{len(sample) - answered(ours) - ours['wrong'] - ours['wrong-nonelementary'] - ours['unchecked'] - ours['real-nowhere']} |",
            f"| SymPy | {sym['solved']} | {sym['special']} | - | {sym['wrong']} | {sym['unchecked']} | {sym['real-nowhere']} | "
            f"{sym['failed'] + sym['timeout']} |",
            "", f"CPU on the sample: polysolver {sum(r['cpu'] for r in sample):.1f} s, "
            f"SymPy {sum(max(c - base, 0) for _, c in theirs):.0f} s (less {base:.2f} s of Python start-up a call); "
            f"{sym['timeout']} of SymPy's no answers are timeouts."] + \
        (["", "SymPy's wrong answers: " + ", ".join(wrong)] if wrong else [])


if __name__ == "__main__":
    main()
