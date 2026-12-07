#!/usr/bin/env python3
"""Limits against SymPy's own asserted values: every `assert limit(f, x, point[, dir]) == value` (or gruntz(...)) in
SymPy's test_limits.py, test_demidovich.py and test_gruntz.py whose f is in our language (x the only symbol; exp, log, sin, cos, tan, sqrt,
the inverse functions; E as exp(1)) is run through `polysolver limit`, and the answer is judged against the asserted
value (exactly, or to 30 digits). SymPy's default direction '+' is the right side, '-' the left, '+-' both.
Writes bench/LIMITS.md.

    python3 tools/bench_limits.py          # needs sympy and ./polysolver (make cli)
"""
import ast, os, re, resource, subprocess, sys
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CLI = os.path.join(ROOT, "polysolver")
TESTS = os.path.join(os.path.dirname(sp.__file__), "series", "tests")
FILES = ["test_limits.py", "test_demidovich.py", "test_gruntz.py"]
LIMIT = 10
FUNCS = {sp.exp, sp.log, sp.sin, sp.cos, sp.tan, sp.atan, sp.asin, sp.acos, sp.asinh, sp.acosh, sp.atanh}
x = sp.Symbol("x")


def asserted(path):
    """(f, point, dir, value) for each `assert limit(...) == value` that evaluates."""
    ns = {k: getattr(sp, k) for k in dir(sp)}
    ns.update({"x": x, "oo": sp.oo, "S": sp.S, "Rational": sp.Rational})
    for name in "abcdhkmnpqrstuvwyz":
        ns.setdefault(name, sp.Symbol(name))
    tree = ast.parse(open(path).read())
    for node in ast.walk(tree):
        if not isinstance(node, ast.Assert) or not isinstance(node.test, ast.Compare):
            continue
        call, ops = node.test.left, node.test.ops
        if not (isinstance(call, ast.Call) and getattr(call.func, "id", "") in ("limit", "gruntz") and len(ops) == 1 and isinstance(ops[0], (ast.Eq, ast.Is))):
            continue
        try:
            args = [eval(compile(ast.Expression(a), path, "eval"), ns) for a in call.args]
            value = eval(compile(ast.Expression(node.test.comparators[0]), path, "eval"), ns)
        except Exception:
            continue
        if len(args) < 3 or args[1] != x:
            continue
        direction = args[3] if len(args) > 3 else "+"
        for k in call.keywords:
            if k.arg == "dir":
                direction = eval(compile(ast.Expression(k.value), path, "eval"), ns)
        yield args[0], args[2], str(direction), value


def in_language(f, point):
    """Our syntax for f and the point, or None outside the language."""
    f, point = sp.sympify(f), sp.sympify(point)
    if f.has(sp.sinh, sp.cosh, sp.tanh, sp.coth):        # hyperbolic functions through exp, as we would write them
        f = f.rewrite(sp.exp)
    if not isinstance(f, sp.Expr) or f.free_symbols - {x} or f.has(sp.I, sp.pi, sp.zoo, sp.nan):
        return None
    if any(a.func not in FUNCS for a in f.atoms(sp.Function)):
        return None
    if any(not a.is_Rational for a in f.atoms(sp.Number)):
        return None
    if point in (sp.oo, -sp.oo):
        p = "inf" if point == sp.oo else "-inf"
    elif point.is_Rational:
        p = str(point)
    elif (point / sp.pi).is_Rational:
        p = f"{point / sp.pi}*pi"
    else:
        return None
    text = str(f).replace("**", "^").replace("log(", "ln(").replace("E", "exp(1)")
    return text, p


def ours(text, point, direction):
    side = {"+": ["right"], "-": ["left"], "+-": []}.get(direction)
    if side is None:
        return None, "direction"
    limit = lambda: resource.setrlimit(resource.RLIMIT_CPU, (LIMIT, LIMIT + 1))
    r = subprocess.run([CLI, "limit", text, point, *side], capture_output=True, text=True, preexec_fn=limit)
    return (r.stdout.strip(), None) if r.returncode == 0 else (None, (r.stderr.strip() or "killed")[:90])


def value_of(out):
    """Our answer as a SymPy value ('no limit' as nan)."""
    out = out.split(" (from the right")[0]
    if out.startswith("no limit"):
        return sp.nan
    if out in ("inf", "-inf"):
        return sp.oo if out == "inf" else -sp.oo
    return sp.sympify(out.replace("^", "**").replace("ln(", "log("))


def same(a, b):
    if a == b:
        return True
    if a.has(sp.oo, -sp.oo, sp.nan) or b.has(sp.oo, -sp.oo, sp.nan, sp.AccumBounds):
        return False
    try:
        return sp.simplify(a - b) == 0 or abs(sp.N(a - b, 40)) < sp.Float(10) ** -30
    except Exception:
        return False


def main():
    rows, counts, wrong = [], {"right": 0, "wrong": 0, "refused": 0}, []
    reasons = {}
    for name in FILES:
        for f, point, direction, value in asserted(os.path.join(TESTS, name)):
            lang = in_language(f, point)
            if not lang:
                continue
            out, why = ours(*lang, direction)
            if out is None:
                counts["refused"] += 1
                key = (why or "").split(": ")[-1]
                reasons[key] = reasons.get(key, 0) + 1
                continue
            unsigned = re.fullmatch(r"no limit: -?inf from the left, -?inf from the right", out) and sp.sympify(value) == sp.zoo
            ok = unsigned or same(value_of(out), sp.sympify(value))   # zoo: infinite, the sides apart
            counts["right" if ok else "wrong"] += 1
            if not ok:
                wrong.append(f"`limit {lang[0]} {lang[1]} {direction}`: ours {out}, asserted {value}")
            print(("right " if ok else "WRONG ") + f"{lang[0]} at {lang[1]} ({direction}): {out}", flush=True)
    commit = subprocess.run(["git", "-C", ROOT, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    total = sum(counts.values())
    md = ["# Limits against SymPy's asserted values", "",
          f"polysolver ({commit}) on every `assert limit(...) == value` (or `gruntz(...)`) in SymPy {sp.__version__}'s "
          "test_limits.py, test_demidovich.py and test_gruntz.py whose function is in our language (x the only symbol, elementary functions, E as exp(1)). "
          "SymPy's default direction is the right side. Regenerate with `python3 tools/bench_limits.py`.", "",
          f"| in language | right | wrong | refused |", "|---|---|---|---|",
          f"| {total} | {counts['right']} | {counts['wrong']} | {counts['refused']} |", "",
          "Refusals by reason:", "", *[f"- {n}: {r}" for r, n in sorted(reasons.items(), key=lambda t: -t[1])], ""]
    if wrong:
        md += ["Wrong:", "", *[f"- {w}" for w in wrong], ""]
    open(os.path.join(ROOT, "bench", "LIMITS.md"), "w").write("\n".join(md))
    print(counts)
    return 1 if counts["wrong"] else 0


if __name__ == "__main__":
    sys.exit(main())
