#!/usr/bin/env python3
"""Replay the README's console examples: every `$ ./polysolver ...` line in a ```console block is run
and its output (stdout, or stderr when stdout is empty) must equal the lines shown under it.

    make cli && python3 tools/readme_examples.py      # exit 1 on any difference
"""
import os
import shlex
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def examples(text):
    """(line number, command, expected output) of each example in the console blocks."""
    out, block, cmd = [], False, None
    for n, line in enumerate(text.splitlines(), 1):
        if line.startswith("```"):
            if cmd:
                out.append(cmd)
            block, cmd = line.strip() == "```console", None
            continue
        if not block:
            continue
        if line.startswith("$ "):
            if cmd:
                out.append(cmd)
            cmd = (n, line[2:], [])
        elif cmd:
            cmd[2].append(line)
    return [(n, c, "\n".join(e).strip()) for n, c, e in out]


def run(command):
    """The output of one example, run from the repository root."""
    r = subprocess.run(shlex.split(command), cwd=ROOT, capture_output=True, text=True)
    return (r.stdout.strip() or r.stderr.strip())


def main():
    cases = examples(open(os.path.join(ROOT, "README.md"), encoding="utf-8").read())
    cases = [c for c in cases if c[1].startswith("./polysolver ")]   # the library examples run in make examples
    bad = 0
    for n, command, expected in cases:
        got = run(command)
        if got != expected:
            bad += 1
            print(f"README.md:{n}: {command}\n  expected: {expected}\n  got:      {got}")
    print(f"readme: {len(cases)} examples, {bad} differences")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
