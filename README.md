# Exact Evaluation of the Two-Dimensional SU(2) Heat-Kernel Lattice Model on Certified Finite Combinatorial Disk Cellulations (v2)

- **Author:** Lluis Eriksson (Independent Researcher, Östersund, Sweden — `editor@airr.science`)
- **Canonical AIRR Record:** [`ARR-2026-2PB36YR0B89WSB71`](https://airr.science/papers/ARR-2026-2PB36YR0B89WSB71/) (v2)
- **Repository Tag:** `v1.0.0` (MIT License for code & Lean formalization; CC-BY-4.0 for manuscript; CC0-1.0 for metadata/data)

## Contents

- `paper.tex`, `references.bib`, `paper.pdf`: Complete Version 2 manuscript.
- `lean/SU2ExactDisk.lean`, `lean/AuditAxioms.lean`: Standalone zero-Mathlib **Lean 4.36.0** formalization (21 kernel-audited theorems, 0 `sorry`, 0 `native_decide`, 0 warnings, 0 custom axioms).
- `src/ast_zero_float_audit.py`: AST auditor enforcing zero floating-point literals, calls, or imports in `src/exact_verify.py`.
- `src/exact_verify.py`: Exact zero-float SymPy and integer-combinatorics verifier (generating `data/verification_certificates.json`).
- `src/generate_figures.py`: Publication-grade vector PDF figure generator (`figures/fig1_disk_tree_cotree.pdf`, `figures/fig2_heat_kernel_wilson.pdf`).
- `tests/test_su2_exact.py`: Automated `pytest` suite (6/6 passing with `-W error`).

## Quick Reproduction

```bash
# 1. Exact zero-float Python/SymPy audit, verification, figures, and pytest
python src/ast_zero_float_audit.py
python src/exact_verify.py
python src/generate_figures.py
pytest -W error -v

# 2. Standalone zero-Mathlib Lean 4.36.0 compilation and axiom audit
cd lean
lean -DwarningAsError=true -o SU2ExactDisk.olean SU2ExactDisk.lean
LEAN_PATH=. lean -DwarningAsError=true AuditAxioms.lean
```
