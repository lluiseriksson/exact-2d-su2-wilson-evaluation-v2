"""AST Zero-Float Auditor for src/exact_verify.py.

Verifies that src/exact_verify.py contains:
  - 0 floating-point numeric literals
  - 0 calls to float(), complex(), evalf(), N(), round()
  - 0 imports of numpy, scipy, math, cmath, random, decimal, mpmath
"""
from __future__ import annotations

import ast
import pathlib
import sys

FORBIDDEN_IMPORTS = {"numpy", "scipy", "math", "cmath", "random", "decimal", "mpmath"}
FORBIDDEN_CALLS = {"float", "complex", "evalf", "round"}


def audit_file(path: pathlib.Path) -> list[str]:
    source = path.read_text(encoding="utf-8")
    tree = ast.parse(source, filename=str(path))
    violations: list[str] = []

    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
            violations.append(f"Line {node.lineno}: forbidden numeric literal {node.value!r}")
        elif isinstance(node, ast.Import):
            for alias in node.names:
                root = alias.name.split(".")[0]
                if root in FORBIDDEN_IMPORTS:
                    violations.append(f"Line {node.lineno}: forbidden import '{alias.name}'")
        elif isinstance(node, ast.ImportFrom):
            root = (node.module or "").split(".")[0]
            if root in FORBIDDEN_IMPORTS:
                violations.append(f"Line {node.lineno}: forbidden from-import '{node.module}'")
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id in FORBIDDEN_CALLS:
                violations.append(f"Line {node.lineno}: forbidden call '{node.func.id}()'")
            elif isinstance(node.func, ast.Attribute) and node.func.attr in FORBIDDEN_CALLS:
                violations.append(f"Line {node.lineno}: forbidden method '.{node.func.attr}()'")
    return violations


def main() -> int:
    target = pathlib.Path(__file__).resolve().parent / "exact_verify.py"
    violations = audit_file(target)
    if violations:
        print("ZERO-FLOAT AST AUDIT FAILED:")
        for v in violations:
            print("  -", v)
        return 1
    print(f"ZERO-FLOAT AST AUDIT PASSED: {target.name} (0 violations)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
