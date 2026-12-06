"""Pytest suite for ARR-2026-2PB36YR0B89WSB71 (v2)."""
from __future__ import annotations

import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

import ast_zero_float_audit
import exact_verify


def test_zero_float_ast_audit() -> None:
    violations = ast_zero_float_audit.audit_file(ROOT / "src" / "exact_verify.py")
    assert violations == [], f"AST violations: {violations}"


def test_weyl_and_chebyshev_characters() -> None:
    res = exact_verify.verify_weyl_and_characters()
    assert res["chebyshev_orthonormality_0_to_8"] is True
    assert res["endpoint_safety_verified_0_to_8"] is True
    assert res["even_moments_0_to_16"]["6"] == "5/64"


def test_orbital_chebyshev_integral() -> None:
    res = exact_verify.verify_orbital_integral()
    assert res["su2_matrix_conjugation_trace_verified"] is True
    assert len(res["orbital_chebyshev_polynomial_orders"]) == 9


def test_heat_kernel_semigroup_and_wilson_modes() -> None:
    res = exact_verify.verify_heat_kernel_and_wilson()
    assert res["partition_function_Z"] == "1"
    assert res["semigroup_modes_verified"] is True
    assert res["wilson_expectations"]["1"] == "exp(-3*t/4)"
    assert res["wilson_expectations"]["2"] == "exp(-2*t)"


def test_combinatorial_disks_and_tree_cotree_duality() -> None:
    res = exact_verify.verify_combinatorial_disks()
    disks = {d["name"]: d for d in res["certified_disks"]}
    assert disks["triangle_3_3_1"]["tree_cotree_pairs_all_valid"] == 3
    assert disks["three_spoke_k3_4_6_3"]["tree_cotree_pairs_all_valid"] == 9
    assert disks["four_spoke_c4_5_8_4"]["tree_cotree_pairs_all_valid"] == 16
    assert disks["square_grid_2x2_9_12_4"]["tree_cotree_pairs_all_valid"] == 32
    assert disks["five_face_bicircular_6_10_5"]["tree_cotree_pairs_all_valid"] > 0
    assert res["counterexample_torus"]["euler_closed"] == 0
    assert res["counterexample_bridge"]["num_ext_bridges"] == 1
    assert res["counterexample_pinched"]["num_sigma_orbits"] == 5
    assert res["counterexample_pinched"]["vertex_orbit_bijection"] is False


def test_q8_unreduced_integral_and_symbolic_chart() -> None:
    res = exact_verify.verify_finite_group_q8_and_symbolic_chart()
    assert res["q8_triangle_512_configs_Z_eq_1"] is True
    assert res["q8_triangle_E_W4_eq_w4"] is True
    assert res["q8_triangle_all_8_fibres_exact"] is True
    assert res["three_spoke_symbolic_H_bdry_eq_g"] == "g"
    assert res["three_spoke_symbolic_faces_exact"] is True
