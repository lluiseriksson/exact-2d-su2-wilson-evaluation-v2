"""Publication-grade vector PDF figure generator for ARR-2026-2PB36YR0B89WSB71 (v2)."""
from __future__ import annotations

import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _configure_style() -> None:
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.linewidth": 0.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def generate_fig1(out_path: pathlib.Path) -> None:
    """Fig 1: Exact tree-cotree tri-partition E = T u S u {e_bdry} on the K3-dual three-spoke
    disk (4,6,3) and C4-dual four-spoke wheel (5,8,4)."""
    _configure_style()
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.1))

    # --- Panel (a): Three-spoke K3-dual disk (4,6,3) ---
    ax = axes[0]
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(r"(a) Three-spoke $\mathcal{K}_3$-dual disk $P_{\mathrm{3sp}}$: $(V,E,F)=(4,6,3)$", pad=8)

    v = {
        0: np.array([-1.05, -0.62]),
        1: np.array([1.05, -0.62]),
        2: np.array([0.0, 1.15]),
        3: np.array([0.0, 0.0]),
    }

    # Shade the three bounded faces subtly
    face_polys = [
        ([v[0], v[1], v[3]], "#e8f0fa", r"$f_0$"),
        ([v[1], v[2], v[3]], "#f5efe6", r"$f_1$"),
        ([v[2], v[0], v[3]], "#ebf5ec", r"$f_2$"),
    ]
    centroids = []
    for pts, col, lbl in face_polys:
        poly = plt.Polygon(pts, closed=True, facecolor=col, edgecolor="none", zorder=0)
        ax.add_patch(poly)
        c = np.mean(pts, axis=0)
        centroids.append(c)
        ax.text(c[0], c[1], lbl, ha="center", va="center", fontsize=10, color="#333333", fontweight="bold", zorder=4)

    # Primal tree T edges: e0=(0,1), e1=(1,2), e3=(0,3)
    for (a, b, lbl, off) in [
        (0, 1, r"$e_0 \in T$", (0.0, -0.17)),
        (1, 2, r"$e_1 \in T$", (0.28, 0.08)),
        (0, 3, r"$e_3 \in T$", (-0.23, 0.14)),
    ]:
        p1, p2 = v[a], v[b]
        ax.annotate("", xy=p2, xytext=p1,
                    arrowprops=dict(arrowstyle="-|>", color="#1f4e99", lw=2.2, shrinkA=9, shrinkB=9), zorder=3)
        mid = 0.5 * (p1 + p2) + np.array(off)
        ax.text(mid[0], mid[1], lbl, fontsize=8.3, color="#1f4e99", ha="center", va="center")

    # Dual spanning tree S edges: e4=(1,3) -> x0, e5=(2,3) -> x1
    for (a, b, lbl, off) in [
        (1, 3, r"$e_4 \in S\;(x_0)$", (0.26, -0.17)),
        (2, 3, r"$e_5 \in S\;(x_1)$", (0.31, 0.05)),
    ]:
        p1, p2 = v[a], v[b]
        ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color="#b83227", lw=2.0, ls="--", zorder=3)
        mid = 0.5 * (p1 + p2) + np.array(off)
        ax.text(mid[0], mid[1], lbl, fontsize=8.2, color="#b83227", ha="center", va="center")

    # Retained exterior boundary edge e_bdry = e2=(2,0) -> g
    ax.annotate("", xy=v[0], xytext=v[2],
                arrowprops=dict(arrowstyle="-|>", color="#1b7a3d", lw=2.8, shrinkA=9, shrinkB=9), zorder=4)
    mid_b = 0.5 * (v[2] + v[0]) + np.array([-0.34, 0.12])
    ax.text(mid_b[0], mid_b[1], r"$e_\partial = e_2\;(g)$", fontsize=8.8, color="#1b7a3d",
            fontweight="bold", ha="center", va="center")

    # Dual spanning tree T*_int arcs (dotted dark red): f0-f1 (across e4), f1-f2 (across e5)
    c0, c1, c2 = centroids
    ax.plot([c0[0], c1[0]], [c0[1], c1[1]], color="#8c1d18", lw=1.2, ls=":", zorder=2)
    ax.plot([c1[0], c2[0]], [c1[1], c2[1]], color="#8c1d18", lw=1.2, ls=":", zorder=2)
    # Dual root edge f2 -> f_ext across e2
    c_ext = np.array([-1.05, 0.65])
    ax.plot([c2[0], c_ext[0]], [c2[1], c_ext[1]], color="#1b7a3d", lw=1.2, ls=":", zorder=2)
    ax.text(c_ext[0] - 0.05, c_ext[1] + 0.14, r"$f_{\mathrm{ext}}$", fontsize=9.2, color="#1b7a3d", ha="center")

    # Vertices
    vlabels = {0: r"$v_0=r$", 1: r"$v_1$", 2: r"$v_2$", 3: r"$v_3$"}
    voffs = {0: (-0.18, -0.18), 1: (0.17, -0.17), 2: (0.0, 0.17), 3: (0.0, -0.19)}
    for k, pt in v.items():
        fc = "#1f4e99" if k == 0 else "white"
        ec = "#1f4e99" if k == 0 else "#222222"
        ax.scatter([pt[0]], [pt[1]], s=65 if k == 0 else 50, facecolor=fc, edgecolor=ec, lw=1.5, zorder=5)
        ax.text(pt[0] + voffs[k][0], pt[1] + voffs[k][1], vlabels[k], fontsize=8.8, ha="center", va="center")

    ax.set_xlim(-1.55, 1.55)
    ax.set_ylim(-1.05, 1.45)

    # --- Panel (b): Four-spoke C4-dual wheel (5,8,4) ---
    ax2 = axes[1]
    ax2.set_aspect("equal")
    ax2.axis("off")
    ax2.set_title(r"(b) Four-spoke $C_4$-dual wheel $P_{\mathrm{4sp}}$: $(V,E,F)=(5,8,4)$", pad=8)

    w = {
        0: np.array([-0.95, -0.95]),
        1: np.array([0.95, -0.95]),
        2: np.array([0.95, 0.95]),
        3: np.array([-0.95, 0.95]),
        4: np.array([0.0, 0.0]),
    }
    w_faces = [
        ([w[0], w[1], w[4]], "#e8f0fa", r"$f_0$"),
        ([w[1], w[2], w[4]], "#f5efe6", r"$f_1$"),
        ([w[2], w[3], w[4]], "#f4eaf7", r"$f_2$"),
        ([w[3], w[0], w[4]], "#ebf5ec", r"$f_3$"),
    ]
    wc = []
    for pts, col, lbl in w_faces:
        ax2.add_patch(plt.Polygon(pts, closed=True, facecolor=col, edgecolor="none", zorder=0))
        c = np.mean(pts, axis=0)
        wc.append(c)
        ax2.text(c[0], c[1], lbl, ha="center", va="center", fontsize=9.8, color="#333333", fontweight="bold", zorder=4)

    # Primal tree T: (0,1), (1,2), (2,3), (0,4)
    for (a, b) in [(0, 1), (1, 2), (2, 3), (0, 4)]:
        ax2.annotate("", xy=w[b], xytext=w[a],
                     arrowprops=dict(arrowstyle="-|>", color="#1f4e99", lw=2.2, shrinkA=9, shrinkB=9), zorder=3)

    # Dual spanning tree S chords: (1,4)->x0, (2,4)->x1, (3,4)->x2
    for (a, b, lbl, off) in [
        (1, 4, r"$x_0$", (0.14, -0.14)),
        (2, 4, r"$x_1$", (0.14, 0.14)),
        (3, 4, r"$x_2$", (-0.15, 0.14)),
    ]:
        p1, p2 = w[a], w[b]
        ax2.plot([p1[0], p2[0]], [p1[1], p2[1]], color="#b83227", lw=2.0, ls="--", zorder=3)
        mid = 0.5 * (p1 + p2) + np.array(off)
        ax2.text(mid[0], mid[1], lbl, fontsize=8.5, color="#b83227", ha="center", va="center")

    # Retained exterior edge e_bdry = (3,0) -> g
    ax2.annotate("", xy=w[0], xytext=w[3],
                 arrowprops=dict(arrowstyle="-|>", color="#1b7a3d", lw=2.8, shrinkA=9, shrinkB=9), zorder=4)
    ax2.text(-1.26, 0.0, r"$e_\partial\;(g)$", fontsize=8.8, color="#1b7a3d", fontweight="bold", ha="center", va="center")

    # Dual peeling path f0 -> f1 -> f2 -> f3 -> f_ext
    for i in range(3):
        ax2.annotate("", xy=wc[i + 1], xytext=wc[i],
                     arrowprops=dict(arrowstyle="->", color="#8c1d18", lw=1.2, ls=":", shrinkA=10, shrinkB=10), zorder=2)

    wlabels = {0: r"$v_0=r$", 1: r"$v_1$", 2: r"$v_2$", 3: r"$v_3$", 4: r"$v_4$"}
    woffs = {0: (-0.18, -0.17), 1: (0.17, -0.17), 2: (0.17, 0.17), 3: (-0.17, 0.17), 4: (0.0, -0.20)}
    for k, pt in w.items():
        fc = "#1f4e99" if k == 0 else "white"
        ec = "#1f4e99" if k == 0 else "#222222"
        ax2.scatter([pt[0]], [pt[1]], s=65 if k == 0 else 50, facecolor=fc, edgecolor=ec, lw=1.5, zorder=5)
        ax2.text(pt[0] + woffs[k][0], pt[1] + woffs[k][1], wlabels[k], fontsize=8.8, ha="center", va="center")

    ax2.set_xlim(-1.55, 1.35)
    ax2.set_ylim(-1.30, 1.30)

    # Shared compact legend at bottom
    from matplotlib.lines import Line2D
    handles = [
        Line2D([0], [0], color="#1f4e99", lw=2.2, label=r"Primal spanning tree $T$ ($|T|=V-1$, $U^{\mathrm{gf}}=1$)"),
        Line2D([0], [0], color="#b83227", lw=2.0, ls="--", label=r"Dual spanning tree chords $S$ ($|S|=F-1$, integrated)"),
        Line2D([0], [0], color="#1b7a3d", lw=2.8, label=r"Retained exterior edge $e_\partial$ ($U^{\mathrm{gf}}=g$)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.01))
    fig.tight_layout(rect=[0.0, 0.07, 1.0, 1.0])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, format="pdf")
    plt.close(fig)


def generate_fig2(out_path: pathlib.Path) -> None:
    """Fig 2: Exact SU(2) heat kernel K_t(theta) and exact exterior-boundary Wilson expectations
    E_P[W_n(H_bdry)] = exp(-n(n+2) T_P / 4) across irreducible labels n and certified disks."""
    _configure_style()
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8))

    # --- Panel (a): SU(2) heat kernel K_t(theta) ---
    ax = axes[0]
    theta = np.linspace(1e-6, np.pi - 1e-6, 500)
    N_sum = 60
    colors = ["#1f4e99", "#2a7b88", "#d97b29", "#9e2a2b"]
    for t_val, col in zip([0.5, 1.0, 2.0, 3.0], colors):
        K_vals = np.zeros_like(theta)
        for n in range(N_sum):
            cn = n * (n + 2) / 4.0
            un = np.sin((n + 1) * theta) / np.sin(theta)
            K_vals += (n + 1) * np.exp(-t_val * cn) * un
        ax.plot(theta / np.pi, K_vals, color=col, lw=1.8, label=rf"$t = {t_val:g}$")

    ax.axhline(1.0, color="#555555", lw=1.0, ls=":", label=r"Haar limit $K_\infty \equiv 1$")
    ax.set_xlabel(r"Conjugacy angle $\theta / \pi$  ($\frac{1}{2}\mathrm{tr}\,g = \cos\theta$)")
    ax.set_ylabel(r"Heat kernel $K_t(\theta)$")
    ax.set_title(r"(a) Exact $\mathrm{SU}(2)$ heat kernel $K_t(g)$", pad=7)
    ax.set_yscale("log")
    ax.set_ylim(0.15, 25.0)
    ax.set_xlim(0.0, 1.0)
    ax.grid(True, alpha=0.25, lw=0.6)
    ax.legend(frameon=True, framealpha=0.92, loc="upper right")

    # --- Panel (b): Exact Wilson expectations E_P[W_n(H_bdry)] ---
    ax2 = axes[1]
    T_grid = np.linspace(0.0, 4.5, 400)
    mode_cols = ["#444444", "#1f4e99", "#2a7b88", "#d97b29", "#9e2a2b"]
    for n, col in zip(range(5), mode_cols):
        cn = n * (n + 2) / 4.0
        vals = np.exp(-cn * T_grid)
        ax2.plot(T_grid, vals, color=col, lw=1.8,
                 label=rf"$n={n}$ ($c_{n}={n*(n+2)}/4$)")

    # Mark certified unit-area witnesses at T=1 (triangle), T=3 (3-spoke K3), T=4 (4-spoke C4)
    for T_mark, lbl in [(1.0, r"$(3,3,1)$"), (3.0, r"$(4,6,3)$"), (4.0, r"$(5,8,4)$")]:
        ax2.axvline(T_mark, color="#777777", lw=0.8, ls="--", alpha=0.7)
        ax2.text(T_mark + 0.05, 1.5e-4, lbl, fontsize=7.6, color="#444444", rotation=90, va="bottom")
        for n, col in zip([1, 2], ["#1f4e99", "#2a7b88"]):
            cn = n * (n + 2) / 4.0
            ax2.scatter([T_mark], [np.exp(-cn * T_mark)], color=col, s=22, zorder=5)

    ax2.set_xlabel(r"Total disk area $T_P = \sum_{f \in F} t_f$")
    ax2.set_ylabel(r"Normalized expectation $\mathbb{E}_P[W_n(H_\partial)]$")
    ax2.set_title(r"(b) Exact exterior-boundary Casimir area law", pad=7)
    ax2.set_yscale("log")
    ax2.set_ylim(1e-4, 1.5)
    ax2.set_xlim(0.0, 4.5)
    ax2.grid(True, alpha=0.25, lw=0.6)
    ax2.legend(frameon=True, framealpha=0.92, loc="lower left", fontsize=7.8)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, format="pdf")
    plt.close(fig)


def main() -> int:
    fig_dir = pathlib.Path(__file__).resolve().parent.parent / "figures"
    generate_fig1(fig_dir / "fig1_disk_tree_cotree.pdf")
    generate_fig2(fig_dir / "fig2_heat_kernel_wilson.pdf")
    print(f"FIGURES GENERATED -> {fig_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
