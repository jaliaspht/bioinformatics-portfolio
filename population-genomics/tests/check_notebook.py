#!/usr/bin/env python3
"""Static checks on the notebook, for CI.

CI cannot run the real thing: the input is a 687 MB VCF and the ancestry step takes
half an hour. What it can do is catch the ways a committed notebook goes stale -
a syntax error, a traceback left in the outputs, or a notebook committed with its
figures stripped so nobody can see the result without running it.
"""
import ast
import sys
from pathlib import Path

import nbformat


def check(path: Path) -> list[str]:
    nb = nbformat.read(path, as_version=4)
    nbformat.validate(nb)
    problems = []
    code = [c for c in nb.cells if c.cell_type == "code"]

    for i, cell in enumerate(code):
        try:
            ast.parse(cell.source)
        except SyntaxError as e:
            problems.append(f"code cell {i}: {e}")

        for out in cell.get("outputs", []):
            if out.output_type == "error":
                problems.append(
                    f"code cell {i}: committed with a {out.ename} in its output")

    executed = [c for c in code if c.execution_count]
    if len(executed) < len(code) - 2:
        problems.append(
            f"only {len(executed)} of {len(code)} code cells have been run; "
            "run the notebook before committing it")

    figures = sum(
        "image/png" in o.get("data", {})
        for c in code for o in c.get("outputs", []))
    if figures < 4:
        problems.append(f"only {figures} figures in the outputs, expected at least 4")

    return problems


if __name__ == "__main__":
    target = Path(sys.argv[1])
    found = check(target)
    for p in found:
        print(f"{target}: {p}")
    print(f"{target}: {'FAILED' if found else 'ok'}")
    sys.exit(1 if found else 0)
