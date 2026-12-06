"""Exact Zero-Float Symbolic and Combinatorial Verification Suite for ARR-2026-2PB36YR0B89WSB71 (v2).

Audited by src/ast_zero_float_audit.py: zero floating-point literals, zero float/evalf calls,
zero floating-point library imports. Uses exact SymPy rationals/transcendentals and exact
integer combinatorics.
"""
from __future__ import annotations

import itertools
import json
import pathlib
from fractions import Fraction

import sympy as sp


def catalan(k: int) -> int:
    return int(sp.binomial(2 * k, k) // (k + 1))


def cheb_u(n: int, x: sp.Expr) -> sp.Expr:
    return sp.expand(sp.chebyshevu(n, x))


def verify_weyl_and_characters() -> dict:
    x = sp.Symbol("x", real=True)
    theta = sp.Symbol("theta", real=True)
    weight = sp.Rational(2, 1) / sp.pi * sp.sqrt(1 - x**2)

    # Direct exact symbolic SymPy integration of semicircle moments via x = cos(theta),
    # dx * sqrt(1 - x^2) = sin^2(theta) dtheta on [0, pi], plus direct x-integral check for k <= 4.
    moments = {}
    moment_map: dict[int, sp.Rational] = {}
    for k in range(9):
        m_even = sp.simplify(
            sp.Rational(2, 1) / sp.pi * sp.integrate(sp.cos(theta) ** (2 * k) * sp.sin(theta) ** 2, (theta, 0, sp.pi))
        )
        expected = sp.Rational(catalan(k), 4**k)
        assert m_even == expected, f"Even moment mismatch at k={k}: {m_even} != {expected}"
        if k <= 3:
            m_direct = sp.simplify(sp.integrate(x ** (2 * k) * weight, (x, -1, 1)))
            assert m_direct == expected
        m_odd = sp.simplify(
            sp.Rational(2, 1) / sp.pi * sp.integrate(sp.cos(theta) ** (2 * k + 1) * sp.sin(theta) ** 2, (theta, 0, sp.pi))
        )
        assert m_odd == 0, f"Odd moment mismatch at k={k}: {m_odd}"
        moments[str(2 * k)] = str(expected)
        moment_map[2 * k] = expected
        moment_map[2 * k + 1] = sp.Integer(0)

    def semicircle_eval(poly_expr: sp.Expr) -> sp.Expr:
        p = sp.Poly(sp.expand(poly_expr), x)
        return sum(coeff * moment_map[deg] for (deg,), coeff in p.terms())

    ortho_ok = True
    for n in range(9):
        un = cheb_u(n, x)
        assert sp.simplify(un.subs(x, 1) - (n + 1)) == 0
        assert sp.simplify(un.subs(x, -1) - ((-1) ** n * (n + 1))) == 0
        for m in range(n, 9):
            um = cheb_u(m, x)
            val = sp.simplify(semicircle_eval(un * um))
            exp_val = sp.Integer(1) if n == m else sp.Integer(0)
            assert val == exp_val, f"Orthogonality failed for ({n},{m}): {val}"
            if n <= 3 and m <= 3:
                val_trig = sp.simplify(
                    sp.Rational(2, 1) / sp.pi
                    * sp.integrate(
                        sp.sin((n + 1) * theta) * sp.sin((m + 1) * theta),
                        (theta, 0, sp.pi),
                    )
                )
                assert val_trig == exp_val
    return {
        "even_moments_0_to_16": moments,
        "chebyshev_orthonormality_0_to_8": ortho_ok,
        "endpoint_safety_verified_0_to_8": True,
    }


def verify_orbital_integral() -> dict:
    a = sp.Symbol("a", real=True, positive=True)
    b = sp.Symbol("b", real=True, positive=True)
    u = sp.Symbol("u", real=True)

    # Uniform first-rail mass moments
    rail_moments = {}
    for k in range(8):
        mk = sp.integrate(u**k, (u, 0, 1))
        assert mk == sp.Rational(1, k + 1)
        rail_moments[str(k)] = str(mk)

    # Exact SU(2) orbital half-trace: w(u) = cos(a)cos(b) + (1 - 2u) sin(a)sin(b)
    # Using exact polynomial form in x = cos(a), y = cos(b), s = sin(a)sin(b)
    x = sp.Symbol("x", real=True)
    y = sp.Symbol("y", real=True)
    ca, cb = sp.cos(a), sp.cos(b)
    sa, sb = sp.sin(a), sp.sin(b)
    w_trig = ca * cb + (1 - 2 * u) * sa * sb

    checked_orders = []
    for m in range(9):
        # Integrate directly in u over [0, 1] using polynomial in x, y, r = sqrt((1-x^2)(1-y^2))
        r = sp.Symbol("r")
        poly_u = sp.expand(cheb_u(m, x * y + (1 - 2 * u) * r))
        lhs = sp.expand(sp.integrate(poly_u, (u, 0, 1)))
        # Substitute r^(2j) -> ((1-x^2)(1-y^2))^j (all odd powers of r vanish by symmetry of (1-2u) on [0,1]!)
        lhs_sub = sp.expand(lhs.subs(r**2, (1 - x**2) * (1 - y**2)))
        assert r not in lhs_sub.free_symbols, f"Odd power of r survived at m={m}: {lhs_sub}"
        rhs = sp.expand(cheb_u(m, x) * cheb_u(m, y) / sp.Integer(m + 1))
        diff = sp.expand(lhs_sub - rhs)
        assert diff == 0, f"Orbital Chebyshev identity failed at m={m}: diff={diff}"
        # Endpoint checks x = +-1
        for ep in (-1, 1):
            lhs_ep = sp.simplify(lhs_sub.subs(x, ep))
            rhs_ep = sp.simplify(rhs.subs(x, ep))
            assert sp.simplify(lhs_ep - rhs_ep) == 0
        checked_orders.append(m)

    # Verify exact algebraic SU(2) conjugation half-trace formula
    p_re, p_im, q_re, q_im = sp.symbols("p_re p_im q_re q_im", real=True)
    p = p_re + sp.I * p_im
    q = q_re + sp.I * q_im
    k_mat = sp.Matrix([[p, q], [-sp.conjugate(q), sp.conjugate(p)]])
    k_inv = sp.Matrix([[sp.conjugate(p), -q], [sp.conjugate(q), p]])
    a_mat = sp.Matrix([[ca + sp.I * sa, 0], [0, ca - sp.I * sa]])
    b_mat = sp.Matrix([[cb + sp.I * sb, 0], [0, cb - sp.I * sb]])
    half_tr = sp.expand(sp.trace(k_mat * a_mat * k_inv * b_mat) / 2)
    half_tr_sub = sp.expand(
        half_tr.subs(p_re**2, u - p_im**2).subs(q_re**2, 1 - u - q_im**2)
    )
    assert sp.simplify(half_tr_sub - w_trig) == 0, f"Matrix conjugation trace mismatch: {half_tr_sub}"

    return {
        "rail_moments_0_to_7": rail_moments,
        "orbital_chebyshev_polynomial_orders": checked_orders,
        "su2_matrix_conjugation_trace_verified": True,
    }


def verify_heat_kernel_and_wilson() -> dict:
    theta = sp.Symbol("theta", real=True)
    s = sp.Symbol("s", positive=True)
    t = sp.Symbol("t", positive=True)

    N_cut = 6
    casimir = {n: sp.Rational(n * (n + 2), 4) for n in range(N_cut + 1)}

    # Exact Weyl angular weight: (2/pi) sin^2(theta) dtheta on [0, pi],
    # where chi_n(theta) = sin((n+1)theta) / sin(theta), so chi_n(theta)*sin(theta) = sin((n+1)theta).
    K_times_sin = sum(
        (n + 1) * sp.exp(-t * casimir[n]) * sp.sin((n + 1) * theta)
        for n in range(N_cut + 1)
    )

    # Exact normalization Z = (2/pi) int_0^pi K_t^(N)(theta) sin^2(theta) dtheta = 1
    Z_val = sp.simplify(
        sp.Rational(2, 1) / sp.pi * sp.integrate(K_times_sin * sp.sin(theta), (theta, 0, sp.pi))
    )
    assert Z_val == 1, f"Partition function normalization failed: {Z_val}"

    # Exact Wilson expectation E[W_n] = (2/pi) int_0^pi (chi_n/(n+1)) K_t^(N) sin^2(theta) dtheta = exp(-t c_n)
    wilson_modes = {}
    for n in range(N_cut + 1):
        exp_val = sp.simplify(
            sp.Rational(2, 1)
            / (sp.pi * sp.Integer(n + 1))
            * sp.integrate(sp.sin((n + 1) * theta) * K_times_sin, (theta, 0, sp.pi))
        )
        target = sp.exp(-t * casimir[n])
        assert sp.simplify(exp_val - target) == 0, f"Wilson extraction failed at n={n}: {exp_val}"
        wilson_modes[str(n)] = str(target)

    # Exact convolution semigroup K_s^(N) * K_t^(N) = K_{s+t}^(N)
    # Using translated character convolution (chi_n * chi_m)(g) = delta_{n,m} chi_n(g)/(n+1):
    conv_modes = {}
    for n in range(N_cut + 1):
        c_s = (n + 1) * sp.exp(-s * casimir[n])
        c_t = (n + 1) * sp.exp(-t * casimir[n])
        c_conv = sp.simplify(c_s * c_t / sp.Integer(n + 1))
        c_target = (n + 1) * sp.exp(-(s + t) * casimir[n])
        assert sp.simplify(c_conv - c_target) == 0
        conv_modes[str(n)] = str(c_target)

    # Non-asymptotic Casimir tail majorant check:
    # For all n >= 0 and t > 0:
    #   n(n+2)/4 = ((n+1)^2 - 1)/4 >= n/2 for n >= 0, and for n >= 1: n(n+2) >= n^2 + 2n >= 3n.
    # Better quadratic-linear majorant: for n >= N+1, putting k = n - (N+1) >= 0:
    #   n(n+2) = (N+1)(N+3) + k^2 + 2(N+2)k >= (N+1)(N+3) + 2(N+2)k.
    k_sym, N_sym = sp.symbols("k N", integer=True, nonnegative=True)
    n_expr = N_sym + 1 + k_sym
    diff_cas = sp.expand(n_expr * (n_expr + 2) - ((N_sym + 1) * (N_sym + 3) + 2 * (N_sym + 2) * k_sym))
    assert diff_cas == k_sym**2, f"Casimir linear lower bound identity failed: {diff_cas}"

    return {
        "cutoff_N": N_cut,
        "partition_function_Z": str(Z_val),
        "wilson_expectations": wilson_modes,
        "semigroup_modes_verified": True,
        "casimir_tail_excess_identity": str(diff_cas),
    }


def _perm_cycles(perm: list[int]) -> list[list[int]]:
    n = len(perm)
    seen = [False] * n
    cycles = []
    for h in range(n):
        if not seen[h]:
            cyc = []
            cur = h
            while not seen[cur]:
                seen[cur] = True
                cyc.append(cur)
                cur = perm[cur]
            cycles.append(cyc)
    return cycles


def _face_cycles(alpha: list[int], sigma: list[int]) -> list[list[int]]:
    H = len(alpha)
    phi = [sigma[alpha[h]] for h in range(H)]
    return _perm_cycles(phi)


def _is_connected(V: int, edges: list[tuple[int, int]]) -> bool:
    if V == 0:
        return True
    adj = {v: set() for v in range(V)}
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    visited = {0}
    stack = [0]
    while stack:
        cur = stack.pop()
        for nb in adj[cur]:
            if nb not in visited:
                visited.add(nb)
                stack.append(nb)
    return len(visited) == V


def audit_combinatorial_map(
    name: str,
    V: int,
    edges: list[tuple[int, int]],
    sigma: list[int],
    expected_F_bounded: int,
    exterior_cycle_member: int,
    expect_disk: bool = True,
) -> dict:
    E = len(edges)
    H = 2 * E
    alpha = [h ^ 1 for h in range(H)]
    src = []
    for u, v in edges:
        src.extend([u, v])

    # Verify rotation system axioms including exact vertex-orbit bijection H/<sigma> <-> V
    assert len(sigma) == H
    assert sorted(sigma) == list(range(H))
    for h in range(H):
        assert alpha[alpha[h]] == h and alpha[h] != h
        assert src[sigma[h]] == src[h]
    sigma_cycles = _perm_cycles(sigma)
    sigma_vertices = [src[cyc[0]] for cyc in sigma_cycles]
    vertex_orbit_bijection = (len(sigma_cycles) == V and len(set(sigma_vertices)) == V)

    cycles = _face_cycles(alpha, sigma)
    F_tot = len(cycles)
    euler_closed = V - E + F_tot

    if not expect_disk:
        return {
            "name": name,
            "V": V,
            "E": E,
            "F_tot": F_tot,
            "num_sigma_orbits": len(sigma_cycles),
            "vertex_orbit_bijection": vertex_orbit_bijection,
            "euler_closed": euler_closed,
            "cycles": cycles,
        }

    assert vertex_orbit_bijection, (
        f"{name}: failed vertex-orbit bijection (|H/<sigma>|={len(sigma_cycles)} != V={V})"
    )

    # Separate exterior cycle and bounded faces
    ext_idx = next(i for i, cyc in enumerate(cycles) if exterior_cycle_member in cyc)
    ext_cycle = cycles[ext_idx]
    bounded_cycles = [c for i, c in enumerate(cycles) if i != ext_idx]
    F = len(bounded_cycles)
    assert F == expected_F_bounded, f"{name}: F={F} != {expected_F_bounded}"
    assert V - E + F == 1, f"{name}: V-E+F = {V - E + F} != 1"
    assert _is_connected(V, edges), f"{name}: primal graph disconnected"

    # Map each half-edge to face id (-1 = exterior, 0..F-1 = bounded)
    he_face = {}
    for h in ext_cycle:
        he_face[h] = -1
    for fi, cyc in enumerate(bounded_cycles):
        for h in cyc:
            he_face[h] = fi

    # Classify internal edges (both half-edges in bounded faces) vs exterior non-bridge edges vs bridges
    internal_edges = []
    ext_nonbridge_edges = []
    ext_bridge_edges = []
    for ei in range(E):
        f_a = he_face[2 * ei]
        f_b = he_face[2 * ei + 1]
        if f_a >= 0 and f_b >= 0:
            internal_edges.append((ei, f_a, f_b))
        elif (f_a == -1) != (f_b == -1):
            ext_nonbridge_edges.append((ei, f_a if f_a >= 0 else f_b))
        else:
            ext_bridge_edges.append(ei)

    # Enumerate ALL spanning trees S of the bounded dual graph (size F - 1)
    dual_trees = []
    for subset in itertools.combinations(internal_edges, F - 1):
        dual_adj = [(fa, fb) for (_, fa, fb) in subset]
        if _is_connected(F, dual_adj):
            dual_trees.append([ei for (ei, _, _) in subset])

    # For EVERY dual spanning tree S and EVERY non-bridge exterior edge e_bdry,
    # verify T = E \ (S u {e_bdry}) is a primal spanning tree!
    pairs_checked = 0
    for S_edges in dual_trees:
        for e_bdry, _ in ext_nonbridge_edges:
            excluded = set(S_edges) | {e_bdry}
            T_edges = [edges[ei] for ei in range(E) if ei not in excluded]
            assert len(T_edges) == V - 1
            assert _is_connected(V, T_edges), (
                f"{name}: complement of S={S_edges}, e_bdry={e_bdry} is disconnected!"
            )
            pairs_checked += 1

    # Verify any exterior bridge disconnects the primal graph when removed
    bridges_disconnect = True
    for eb in ext_bridge_edges:
        rem = [edges[ei] for ei in range(E) if ei != eb]
        if _is_connected(V, rem):
            bridges_disconnect = False

    return {
        "name": name,
        "V": V,
        "E": E,
        "F": F,
        "euler_disk": V - E + F,
        "num_dual_spanning_trees": len(dual_trees),
        "num_ext_nonbridge_edges": len(ext_nonbridge_edges),
        "num_ext_bridges": len(ext_bridge_edges),
        "bridges_disconnect_primal": bridges_disconnect,
        "tree_cotree_pairs_all_valid": pairs_checked,
    }


def verify_combinatorial_disks() -> dict:
    results = []

    # 1. Triangle (3,3,1)
    results.append(audit_combinatorial_map(
        "triangle_3_3_1",
        V=3,
        edges=[(0, 1), (1, 2), (2, 0)],
        sigma=[5, 2, 1, 4, 3, 0],
        expected_F_bounded=1,
        exterior_cycle_member=1,
    ))

    # 2. Three-spoke K3-dual disk (4,6,3)
    sp3_sigma = [6, 2, 8, 4, 10, 0, 5, 9, 1, 11, 3, 7]
    results.append(audit_combinatorial_map(
        "three_spoke_k3_4_6_3",
        V=4,
        edges=[(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)],
        sigma=sp3_sigma,
        expected_F_bounded=3,
        exterior_cycle_member=0,
    ))

    # 3. Four-spoke C4-dual wheel (5,8,4)
    sp4_sigma = [8, 2, 10, 4, 12, 6, 14, 0, 7, 11, 1, 13, 3, 15, 5, 9]
    results.append(audit_combinatorial_map(
        "four_spoke_c4_5_8_4",
        V=5,
        edges=[(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)],
        sigma=sp4_sigma,
        expected_F_bounded=4,
        exterior_cycle_member=0,
    ))

    # 4. 2x2 subdivided square grid (9,12,4) with 4-gon faces
    # Vertices: 0=(0,0), 1=(1,0), 2=(2,0), 3=(0,1), 4=(1,1), 5=(2,1), 6=(0,2), 7=(1,2), 8=(2,2)
    grid_edges = [
        (0, 1), (1, 2), (3, 4), (4, 5), (6, 7), (7, 8),  # horizontal e0..e5
        (0, 3), (3, 6), (1, 4), (4, 7), (2, 5), (5, 8),  # vertical e6..e11
    ]
    # Build exact CCW sigma around each vertex from integer grid coordinates
    coords = {
        0: (0, 0), 1: (1, 0), 2: (2, 0),
        3: (0, 1), 4: (1, 1), 5: (2, 1),
        6: (0, 2), 7: (1, 2), 8: (2, 2),
    }
    # Exact quadrant order (E=0, N=1, W=2, S=3) using integer deltas only (zero floats!)
    dir_rank = {(1, 0): 0, (0, 1): 1, (-1, 0): 2, (0, -1): 3}
    by_v: dict[int, list[tuple[int, int]]] = {v: [] for v in range(9)}
    for ei, (u, v) in enumerate(grid_edges):
        dx, dy = coords[v][0] - coords[u][0], coords[v][1] - coords[u][1]
        by_v[u].append((dir_rank[(dx, dy)], 2 * ei))
        by_v[v].append((dir_rank[(-dx, -dy)], 2 * ei + 1))
    grid_sigma = [0] * (2 * len(grid_edges))
    for v, lst in by_v.items():
        lst.sort()
        hs = [h for (_, h) in lst]
        for idx, h in enumerate(hs):
            grid_sigma[h] = hs[(idx + 1) % len(hs)]
    results.append(audit_combinatorial_map(
        "square_grid_2x2_9_12_4",
        V=9,
        edges=grid_edges,
        sigma=grid_sigma,
        expected_F_bounded=4,
        exterior_cycle_member=0,
    ))

    # 5. Five-face doubly-cyclic disk (6,10,5): 4-wheel plus one triangulated chord on outer edge
    # Vertices: 0=(0,0), 1=(2,0), 2=(2,2), 3=(0,2), 4=(1,1) interior, 5=(1,-1) exterior cap on (0,1)
    # Edges: e0=(0,1) internal, e1=(1,2), e2=(2,3), e3=(3,0), e4=(0,4), e5=(1,4), e6=(2,4), e7=(3,4), e8=(0,5), e9=(5,1)
    # Exact CCW ordering at each vertex (pure integer combinatorics):
    f5_edges = [
        (0, 1), (1, 2), (2, 3), (3, 0),
        (0, 4), (1, 4), (2, 4), (3, 4),
        (0, 5), (5, 1),
    ]
    # Half-edges: 2*i = u->v, 2*i+1 = v->u
    # v0: e8(16, SE), e0(0, E), e4(8, NE), e3r(7, N)
    # v1: e1(2, N), e5(10, NW), e0r(1, W), e9r(19, SW)
    # v2: e2(4, W), e6(12, SW), e1r(3, S)
    # v3: e3(6, S), e7(14, SE), e2r(5, E)
    # v4: e5r(11, SE), e6r(13, NE), e7r(15, NW), e4r(9, SW)
    # v5: e9(18, NE), e8r(17, NW)
    f5_cycles_v = [
        [16, 0, 8, 7],
        [2, 10, 1, 19],
        [4, 12, 3],
        [6, 14, 5],
        [11, 13, 15, 9],
        [18, 17],
    ]
    f5_sigma = [0] * 20
    for cyc in f5_cycles_v:
        for i, h in enumerate(cyc):
            f5_sigma[h] = cyc[(i + 1) % len(cyc)]
    results.append(audit_combinatorial_map(
        "five_face_bicircular_6_10_5",
        V=6,
        edges=f5_edges,
        sigma=f5_sigma,
        expected_F_bounded=5,
        exterior_cycle_member=16,
    ))

    # 6. Sharpness counterexample A: Genus-1 torus (1,2,1)
    torus = audit_combinatorial_map(
        "counterexample_torus_1_2_1",
        V=1,
        edges=[(0, 0), (0, 0)],
        sigma=[2, 3, 1, 0],
        expected_F_bounded=0,
        exterior_cycle_member=0,
        expect_disk=False,
    )
    assert torus["euler_closed"] == 0 and torus["F_tot"] == 1

    # 7. Sharpness counterexample B: Dangling exterior bridge (4,4,1)
    bridge = audit_combinatorial_map(
        "counterexample_bridge_4_4_1",
        V=4,
        edges=[(0, 1), (1, 2), (2, 0), (0, 3)],
        sigma=[5, 2, 1, 4, 3, 6, 0, 7],
        expected_F_bounded=1,
        exterior_cycle_member=0,
        expect_disk=True,
    )
    assert bridge["num_ext_bridges"] == 1 and bridge["bridges_disconnect_primal"]

    # 8. Sharpness counterexample C: Pinched 4-edge non-bijective-vertex-orbit map (H=8, V=3, E=4)
    pinched = audit_combinatorial_map(
        "counterexample_pinched_3_4_2",
        V=3,
        edges=[(0, 1), (1, 2), (2, 0), (0, 1)],
        sigma=[5, 2, 1, 4, 3, 0, 6, 7],
        expected_F_bounded=2,
        exterior_cycle_member=6,
        expect_disk=False,
    )
    assert pinched["num_sigma_orbits"] == 5 and not pinched["vertex_orbit_bijection"]
    assert pinched["euler_closed"] == 2  # V - E + F_tot = 3 - 4 + 3 = 2 despite 5 sigma-orbits!

    return {
        "certified_disks": results,
        "counterexample_torus": torus,
        "counterexample_bridge": bridge,
        "counterexample_pinched": pinched,
    }


def verify_finite_group_q8_and_symbolic_chart() -> dict:
    """Exact finite-group Q8 brute-force check of unreduced Z_P = 1 and A_P(g) = K_{T}(g),
    plus exact symbolic SU(2) 6-edge chart cancellation on the 3-spoke disk (4,6,3)."""
    # Quaternion group Q8 = {1, -1, i, -i, j, -j, k, -k} represented by exact 2x2 matrices over Q(I)
    I = sp.I
    q8 = [
        sp.Matrix([[1, 0], [0, 1]]),
        sp.Matrix([[-1, 0], [0, -1]]),
        sp.Matrix([[I, 0], [0, -I]]),
        sp.Matrix([[-I, 0], [0, I]]),
        sp.Matrix([[0, 1], [-1, 0]]),
        sp.Matrix([[0, -1], [1, 0]]),
        sp.Matrix([[0, I], [I, 0]]),
        sp.Matrix([[0, -I], [-I, 0]]),
    ]
    q8_index = {tuple(m): idx for idx, m in enumerate(q8)}
    mul_tab = [[q8_index[tuple(q8[a] * q8[b])] for b in range(8)] for a in range(8)]
    inv_tab = [q8_index[tuple(q8[a].H)] for a in range(8)]

    # Exact Q8 irreps: four 1D irreps + one 2D irrep (chi_2 = trace of defining 2x2 matrix!)
    # Check character orthogonality & exact class-function kernel K_t(g) = sum_r d_r w_r(t) chi_r(g)
    # For Q8 conjugacy classes: {1}, {-1}, {+-i}, {+-j}, {+-k}
    # Values on indices 0..7:
    # chi_0 (trivial, d=1): [1,1,1,1,1,1,1,1]
    # chi_1 (sign_i,  d=1): [1,1,1,1,-1,-1,-1,-1]
    # chi_2 (sign_j,  d=1): [1,1,-1,-1,1,1,-1,-1]
    # chi_3 (sign_k,  d=1): [1,1,-1,-1,-1,-1,1,1]
    # chi_4 (2D,      d=2): [2,-2,0,0,0,0,0,0]
    chars = [
        (1, [1, 1, 1, 1, 1, 1, 1, 1]),
        (1, [1, 1, 1, 1, -1, -1, -1, -1]),
        (1, [1, 1, -1, -1, 1, 1, -1, -1]),
        (1, [1, 1, -1, -1, -1, -1, 1, 1]),
        (2, [2, -2, 0, 0, 0, 0, 0, 0]),
    ]
    w = [sp.Integer(1), sp.Symbol("w1"), sp.Symbol("w2"), sp.Symbol("w3"), sp.Symbol("w4")]

    def K_q8(g_idx: int) -> sp.Expr:
        return sum(d * w[r] * chi[g_idx] for r, (d, chi) in enumerate(chars))

    # Exact unreduced sum over ALL |Q8|^3 = 512 edge configurations on triangle (3,3,1)!
    Z_unreduced = sp.Integer(0)
    E_W4_unreduced = sp.Integer(0)
    cond_sums = [sp.Integer(0) for _ in range(8)]
    for u0 in range(8):
        for u1 in range(8):
            for u2 in range(8):
                # Boundary holonomy H = u0 * u1 * u2
                h = mul_tab[mul_tab[u0][u1]][u2]
                # Single bounded face has holonomy H_f = H^{-1}
                hf = inv_tab[h]
                val = K_q8(hf)
                Z_unreduced += val
                E_W4_unreduced += sp.Rational(chars[4][1][h], 2) * val
                cond_sums[h] += val

    Z_exact = sp.simplify(Z_unreduced / sp.Integer(8**3))
    E_W4_exact = sp.simplify(E_W4_unreduced / sp.Integer(8**3))
    assert Z_exact == 1, f"Q8 unreduced Z_P != 1: {Z_exact}"
    assert E_W4_exact == w[4], f"Q8 unreduced E[W_4] != w4: {E_W4_exact}"
    # Conditioned amplitude on fibre H_bdry = g (size 8^2 = 64) equals K_q8(g) identically!
    for g_idx in range(8):
        A_g = sp.simplify(cond_sums[g_idx] / sp.Integer(64))
        assert sp.simplify(A_g - K_q8(g_idx)) == 0, f"Q8 conditioned fibre mismatch at g={g_idx}"

    # Exact symbolic 6-edge chart cancellation on 3-spoke disk (4,6,3) using non-commuting symbols
    q1, q2, q3 = sp.symbols("q1 q2 q3", commutative=False)
    x0, x1, g = sp.symbols("x0 x1 g", commutative=False)
    q_full = {0: sp.Integer(1), 1: q1, 2: q2, 3: q3}
    # Edges: e0=(0,1), e1=(1,2), e2=(2,0), e3=(0,3), e4=(1,3), e5=(2,3)
    ugf = {0: sp.Integer(1), 1: sp.Integer(1), 2: g, 3: sp.Integer(1), 4: x0, 5: x1}
    edges_3sp = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
    U = {ei: q_full[u] ** (-1) * ugf[ei] * q_full[v] for ei, (u, v) in enumerate(edges_3sp)}

    # Exterior boundary holonomy H_bdry = U_0 U_1 U_2
    H_bdry = sp.simplify(U[0] * U[1] * U[2])
    assert H_bdry == g, f"Symbolic 3-spoke boundary holonomy != g: {H_bdry}"

    # Bounded face holonomies:
    # f0: (e0^-1, e3, e4^-1) basepoint v1
    H_f0 = sp.simplify(U[0] ** (-1) * U[3] * U[4] ** (-1))
    assert sp.simplify(H_f0 - q1 ** (-1) * x0 ** (-1) * q1) == 0
    # f1: (e1^-1, e4, e5^-1) basepoint v2
    H_f1 = sp.simplify(U[1] ** (-1) * U[4] * U[5] ** (-1))
    assert sp.simplify(H_f1 - q2 ** (-1) * x0 * x1 ** (-1) * q2) == 0
    # f2: (e2^-1, e5, e3^-1) basepoint v0 = 0 (q0 = 1!)
    H_f2 = sp.simplify(U[2] ** (-1) * U[5] * U[3] ** (-1))
    assert sp.simplify(H_f2 - g ** (-1) * x1) == 0

    return {
        "q8_triangle_512_configs_Z_eq_1": True,
        "q8_triangle_E_W4_eq_w4": True,
        "q8_triangle_all_8_fibres_exact": True,
        "three_spoke_symbolic_H_bdry_eq_g": str(H_bdry),
        "three_spoke_symbolic_faces_exact": True,
    }


def run_all_verifications() -> dict:
    certs = {
        "weyl_and_characters": verify_weyl_and_characters(),
        "orbital_integral": verify_orbital_integral(),
        "heat_kernel_and_wilson": verify_heat_kernel_and_wilson(),
        "combinatorial_disks": verify_combinatorial_disks(),
        "finite_group_and_symbolic_chart": verify_finite_group_q8_and_symbolic_chart(),
    }
    return certs


def main() -> int:
    certs = run_all_verifications()
    out_dir = pathlib.Path(__file__).resolve().parent.parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "verification_certificates.json"
    out_path.write_text(json.dumps(certs, indent=2) + "\n", encoding="utf-8")
    print(f"ALL EXACT ZERO-FLOAT VERIFICATIONS PASSED -> {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
