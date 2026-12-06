# Verification Report — ARR-2026-2PB36YR0B89WSB71 (v2)

- **Repository:** `https://github.com/lluiseriksson/exact-2d-su2-wilson-evaluation-v2` (`v1.0.1`)
- **Canonical AIRR Page:** `https://airr.science/papers/ARR-2026-2PB36YR0B89WSB71/`

## 1. Standalone Zero-Mathlib Lean 4.36.0 Formalization

Files: `lean/SU2ExactDisk.lean`, `lean/AuditAxioms.lean`.

- Compiler: Lean 4.36.0 (`lean -DwarningAsError=true`)
- `sorry` / `admit` count: **0**
- `native_decide` count: **0**
- Compiler warnings: **0**
- Custom axioms: **0** (all 21 theorems depend only on constructive Lean core axioms `propext` and/or `Quot.sound`, or zero axioms)

Audited theorems (21):
1. `SU2ExactDisk.walkHol_gaugeAct`
2. `SU2ExactDisk.closedWalkHol_gaugeAct`
3. `SU2ExactDisk.closedWalkHol_gaugeAct_rooted`
4. `SU2ExactDisk.DiskTriPartition.potFromU_chartPhi`
5. `SU2ExactDisk.DiskTriPartition.chartPhiInv_chartPhi`
6. `SU2ExactDisk.DiskTriPartition.chartPhi_chartPhiInv`
7. `SU2ExactDisk.DiskTriPartition.chartPhi_boundary_holonomy`
8. `SU2ExactDisk.DiskTriPartition.chartPhi_boundary_holonomy_rooted`
9. `SU2ExactDisk.DiskTriPartition.chartPhi_face_holonomy_conjugate`
10. `SU2ExactDisk.CombMap.bridge_same_face`
11. `SU2ExactDisk.CombMap.distinct_faces_not_bridge`
12. `SU2ExactDisk.chebU_at_one`
13. `SU2ExactDisk.chebU_at_neg_one`
14. `SU2ExactDisk.chebU_clebsch_gordan`
15. `SU2ExactDisk.heat_kernel_mode_semigroup`
16. `SU2ExactDisk.schedule_area_invariant`
17. `SU2ExactDisk.evalSchedule_eq_heatKernel`
18. `SU2ExactDisk.triangle_disk_certified`
19. `SU2ExactDisk.three_spoke_k3_disk_certified`
20. `SU2ExactDisk.four_spoke_c4_disk_certified`
21. `SU2ExactDisk.sharpness_counterexamples_certified`

## 2. AST-Audited Zero-Float Exact Python/SymPy Suite

- `src/ast_zero_float_audit.py` verifies `src/exact_verify.py` contains 0 float literals, 0 `float`/`complex`/`evalf`/`round` calls, and 0 floating-point library imports.
- `src/exact_verify.py` certifies exact semicircle moments through order 16, Chebyshev orthonormality and endpoint safety through degree 8, exact $\mathrm{SU}(2)$ conjugation trace and orbital Chebyshev integrals through order 8, truncated $N=6$ heat-kernel normalization $Z = 1$ and Wilson mode extraction, non-asymptotic Casimir tail excess identity, exact vertex-orbit bijection $H/\langle\sigma\rangle \simeq V$ and all 80 dual-tree $\times$ exterior-edge tri-partitions across 5 certified combinatorial disks (`(3,3,1)`, `(4,6,3)`, `(5,8,4)`, `(9,12,4)`, `(6,10,5)`), three sharpness counterexamples (genus-1 torus `(1,2,1)`, dangling exterior bridge `(4,4,1)`, and 4-edge pinched non-bijective-orbit map `(3,4,2)`), exact 512-configuration brute-force $Q_8$ unreduced evaluation, and symbolic non-commuting 6-edge 3-spoke gauge cancellation, outputting `data/verification_certificates.json`.
- `pytest -W error -v` executes 6/6 passing tests.

## 3. Analytic Proof Boundary

Continuous Haar measure construction on $\mathrm{SU}(2) \cong S^3$, Fubini/Tonelli product-Haar pushforward along $\Phi_{B_P}$, and dominated convergence from partial sums $K_t^{(N)}$ to the infinite series $K_t$ are proved analytically in Sections 3–6 of the manuscript and are not claimed to be mechanized in bare Lean 4.36.0.
