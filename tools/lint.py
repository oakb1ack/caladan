"""Check Python comments and the lattice basis invariant."""

import re
import sys
import tokenize
from pathlib import Path

from caladan import Lattice


def violations(path):
    with path.open("rb") as source:
        for token in tokenize.tokenize(source.readline):
            if token.type != tokenize.COMMENT:
                continue
            line, column = token.start
            if line == 1 and token.string.startswith("#!"):
                continue
            if re.fullmatch(
                r"# (?:Why|Reference): \S.*|# noqa: [A-Z0-9, ]+", token.string
            ):
                continue
            yield f"{path}:{line}:{column + 1}: remove narration or explain a necessary constraint"


def project_errors():
    errors = []
    for path in Path(".").rglob("*.py"):
        if any(
            part.startswith(".") or part in {"build", "dist", "target", "venv"}
            for part in path.parts
        ):
            continue
        errors.extend(violations(path))
    for shear in (-10, 10):
        u, v = Lattice((1, 0), (shear, 1))._reduced_basis()
        if abs(u[0] * v[0] + u[1] * v[1]) > (u[0] ** 2 + u[1] ** 2) / 2:
            errors.append(f"Unreduced lattice basis for shear {shear}: {u}, {v}")
    return errors


if __name__ == "__main__":
    errors = project_errors()
    for error in errors:
        print(error, file=sys.stderr)
    sys.exit(bool(errors))
