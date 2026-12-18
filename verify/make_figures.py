#!/usr/bin/env python3
"""
Generate publication-grade 300-DPI dual-panel figures using mpmath exact
arithmetic (zero float64 underflow) for:
  "Strict Separation of Separable Incoherent Local Operations from Local
   Incoherent Operations and Classical Communication in All Nontrivial
   Bipartite Dimensions" (Lluis Eriksson)
"""

from pathlib import Path
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, FancyBboxPatch

mp.mp.dps = 40

OUT_DIR = Path(__file__).resolve().parents[1] / "paper" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def exact_trine_curve(c_mp):
    """Exact closed-form P_succ(c) for Round-1 weak trine (c, s=sqrt(1-c^2))
    followed by Bob rotated Pauli-Y and Alice 2-outcome Helstrom."""
    s3 = mp.sqrt(3)
    s2 = mp.sqrt(2)
    c2 = c_mp * c_mp
    s2_val = 1 - c2
    cs = c_mp * mp.sqrt(s2_val)
    # Using exact 2x2 Hermitian trace and determinant for j=0, b=+i:
    # M0 = sqrt(2/3)*(c |phi_0><phi_0| + s |phi_0^p><phi_0^p|)
    # |phi_0> -> sqrt(2/3)*c |phi_0>, norm^2 = (2/3)*c^2
    # |phi_1> = (1/2)|phi_0> + (i*sqrt(3)/2)|phi_0^p| (up to phase!)
    # Check: <phi_0|phi_1> = (1 + omega)/2 = (1/4 + i*sqrt(3)/4) -> |<phi_0|phi_1>|^2 = 1/4,
    # |<phi_0^p|phi_1>|^2 = 3/4!
    # In the {|phi_0>, |phi_0^p|} basis:
    #   v0 = sqrt(2/3)*[c, 0]^T
    #   v1 = sqrt(2/3)*[c*(1+omega)/2, s*(1-omega)/2]^T
    omega = mp.mpf(-1) / 2 + mp.j * s3 / 2
    v0 = mp.sqrt(mp.mpf(2) / 3) * mp.matrix([c_mp, 0])
    v1 = mp.sqrt(mp.mpf(2) / 3) * mp.matrix([c_mp * (1 + omega) / 2, mp.sqrt(s2_val) * (1 - omega) / 2])
    p0 = mp.mpf(1) / 6
    p1 = (2 + s3) / 12
    r0 = p0 * (v0 * mp.matrix([[mp.conj(v0[0]), mp.conj(v0[1])]]))
    r1 = p1 * (v1 * mp.matrix([[mp.conj(v1[0]), mp.conj(v1[1])]]))
    D = r0 - r1
    tr_sum = mp.re(r0[0, 0] + r0[1, 1] + r1[0, 0] + r1[1, 1])
    tr_D = mp.re(D[0, 0] + D[1, 1])
    det_D = mp.re(D[0, 0] * D[1, 1] - D[0, 1] * D[1, 0])
    # ||D||_1 = |lam_+| + |lam_-|
    rad = mp.sqrt(tr_D * tr_D / 4 - det_D)
    l1 = tr_D / 2 + rad
    l2 = tr_D / 2 - rad
    norm1 = abs(l1) + abs(l2)
    return 3 * (tr_sum + norm1)


def make_fig1():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.linewidth": 0.9,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), dpi=300)

    # Panel A: P_succ(c) vs exact overline{LICC} ceiling 1/2 + sqrt(3)/4
    cs = [mp.mpf(i) / 400 for i in range(0, 401)]
    ps = [float(exact_trine_curve(c)) for c in cs]
    cs_f = [float(c) for c in cs]
    ceil_val = float(mp.mpf(1) / 2 + mp.sqrt(3) / 4)
    c_star = float(1 / mp.sqrt(10))
    p_star = float((16 + 7 * mp.sqrt(3) + mp.sqrt(399 + 222 * mp.sqrt(3))) / 60)

    ax1.plot(cs_f, ps, color="#1b4f72", lw=2.0, label=r"$P_{\mathrm{succ}}(\Lambda_{\mathrm{trine}}(c);\,\mathcal{T}_2)$ ($\mathrm{LOCC}_4 \cap \mathrm{SI}$)")
    ax1.axhline(ceil_val, color="#b03a2e", lw=1.6, ls="--", label=r"Exact $\overline{\mathrm{LICC}}$ ceiling $\frac{1}{2}+\frac{\sqrt{3}}{4}$")
    mask = np.array(ps) > ceil_val
    ax1.fill_between(cs_f, ceil_val, ps, where=mask, color="#2e86c1", alpha=0.25, label="Strict separation region")
    ax1.scatter([c_star], [p_star], color="#145a32", s=48, zorder=5, label=r"Exact witness $c = 1/\sqrt{10}$")
    ax1.annotate(
        r"$\Delta_{\mathrm{trine}} \approx 0.002249$" + "\n" + r"($121 > 12$)",
        xy=(c_star, p_star),
        xytext=(c_star + 0.14, p_star - 0.011),
        fontsize=8.5,
        arrowprops=dict(arrowstyle="->", color="#145a32", lw=1.1),
        bbox=dict(boxstyle="round,pad=0.25", fc="#eafaf1", ec="#145a32", lw=0.8),
    )
    ax1.set_xlim(0.0, 0.75)
    ax1.set_ylim(0.895, 0.942)
    ax1.set_xlabel(r"Round-1 weak-measurement parameter $c \in [0, 1]$")
    ax1.set_ylabel(r"Average success probability $P_{\mathrm{succ}}$")
    ax1.set_title("(a) Minimal-dimension $2 \\times 2$ separation on $\\mathcal{T}_2$", fontsize=10, fontweight="bold")
    ax1.legend(loc="lower left", fontsize=7.8, frameon=True)
    ax1.grid(alpha=0.25, lw=0.6)

    # Panel B: Lemma 2 exact third-state boundary curve f(w2) vs C_k2 and C_LICC
    w2s = [mp.mpf(i) / 900 for i in range(0, 301)]
    f_exact = []
    for w2 in w2s:
        if w2 <= mp.mpf(1) / 6:
            w0 = (1 - w2 + mp.sqrt(max(mp.mpf(0), 2 * w2 - 3 * w2 * w2))) / 2
        else:
            w0 = 1 - 2 * w2
        val = w2 + mp.sqrt(w2 * w2 + w0 * w0 + w2 * w0)
        f_exact.append(float(val))
    w2_f = [float(x) for x in w2s]
    c_k2 = float((1 + mp.sqrt(21)) / 6)

    ax2.plot(w2_f, f_exact, color="#1f618d", lw=2.0, label=r"Max third-state bound $w_2 + \sqrt{w_2^2 + w_0^2 + w_2 w_0}$")
    ax2.axhline(c_k2, color="#7d3c98", lw=1.4, ls=":", label=r"Exact peak $\frac{1+\sqrt{21}}{6} \approx 0.930429$")
    ax2.axhline(ceil_val, color="#b03a2e", lw=1.6, ls="--", label=r"$\overline{\mathrm{LICC}}$ bound $\frac{1}{2}+\frac{\sqrt{3}}{4} \approx 0.933013$")
    ax2.scatter([1 / 6], [c_k2], color="#7d3c98", s=45, zorder=5)
    ax2.annotate(
        r"$w_2 = 1/6$: $1681 < 1728$",
        xy=(1 / 6, c_k2),
        xytext=(0.175, 0.805),
        fontsize=8.5,
        arrowprops=dict(arrowstyle="->", color="#7d3c98", lw=1.1),
        bbox=dict(boxstyle="round,pad=0.25", fc="#f5eef8", ec="#7d3c98", lw=0.8),
    )
    ax2.set_xlim(0.0, 1 / 3)
    ax2.set_ylim(0.48, 0.96)
    ax2.set_xlabel(r"Smallest posterior weight $w_2 \in [0, 1/3]$")
    ax2.set_ylabel(r"Dual third-state value")
    ax2.set_title("(b) Exact Lemma 2 third-state envelope across $[0, 1/3]$", fontsize=10, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=7.8, frameon=True)
    ax2.grid(alpha=0.25, lw=0.6)

    fig.tight_layout(pad=1.4)
    fig.savefig(OUT_DIR / "fig1_trine_separation.png", dpi=300)
    plt.close(fig)


def make_fig2():
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.linewidth": 0.9,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.1), dpi=300)

    # Panel A: Resolved operational hierarchy (PRX 2017 Fig. 1)
    ax1.set_xlim(-2.6, 2.6)
    ax1.set_ylim(-1.95, 2.05)
    ax1.axis("off")

    # Outer S box
    ax1.add_patch(FancyBboxPatch((-2.45, -1.78), 4.9, 3.65, boxstyle="round,pad=0.08",
                                 fc="#f8f9f9", ec="#2c3e50", lw=1.5))
    ax1.text(0.0, 1.65, r"Separable Operations ($\mathrm{S}$)", ha="center", va="center",
             fontsize=9.5, fontweight="bold", color="#2c3e50")

    # LOCC ellipse (left) and SI ellipse (right)
    e_locc = Ellipse((-0.52, -0.05), 3.35, 2.58, fc="#d6eaf8", ec="#1b4f72", lw=1.6, alpha=0.62)
    e_si = Ellipse((0.52, -0.05), 3.35, 2.58, fc="#fcf3cf", ec="#b7950b", lw=1.6, alpha=0.62)
    ax1.add_patch(e_locc)
    ax1.add_patch(e_si)

    # Inner overline{LICC} ellipse strictly inside intersection
    e_licc = Ellipse((0.0, -0.50), 1.48, 1.08, fc="#d5f5e3", ec="#145a32", lw=1.6, alpha=0.92)
    ax1.add_patch(e_licc)

    ax1.text(-1.62, 0.48, r"$\mathrm{LOCC}$", ha="center", va="center", fontsize=10, fontweight="bold", color="#1b4f72")
    ax1.text(1.62, 0.48, r"$\mathrm{SI}$", ha="center", va="center", fontsize=10, fontweight="bold", color="#9a7d0a")
    ax1.text(0.0, -0.50, r"$\mathrm{LICC} \subseteq \overline{\mathrm{LICC}}$", ha="center", va="center",
             fontsize=9.2, fontweight="bold", color="#145a32")

    # Mark witnesses in the non-empty crossed region (LOCC cap SI) \ overline{LICC}
    ax1.scatter([-0.42, 0.42], [0.50, 0.50], color="#c0392b", s=44, zorder=6)
    ax1.text(-0.42, 0.77, r"$\Lambda_{\mathrm{trine}}$ ($2\!\times\!2$)", ha="center", va="center",
             fontsize=7.8, fontweight="bold", color="#922b21")
    ax1.text(0.42, 0.77, r"$\Lambda_{2\times 3}$ ($2\!\times\!3$)", ha="center", va="center",
             fontsize=7.8, fontweight="bold", color="#922b21")
    ax1.text(0.0, 0.22, r"$(\mathrm{LOCC} \cap \mathrm{SI}) \setminus \overline{\mathrm{LICC}} \neq \emptyset$",
             ha="center", va="center", fontsize=8.0, color="#922b21")
    ax1.text(0.0, -1.52, r"Non-empty for every $d_A, d_B \geq 2$ ($\Lambda_{2\times 3} \notin \overline{\mathrm{LQICC}}$ for $d_B \geq 3$)",
             ha="center", va="center", fontsize=7.8, style="italic", color="#2c3e50")
    ax1.set_title("(a) Resolved Streltsov et al. (PRX 2017) hierarchy", fontsize=10, fontweight="bold")

    # Panel B: Martingale-potential trade-off for rank-1 Bob nodes in Theorem 3
    thetas = [mp.mpf(i) / 300 for i in range(0, 301)]
    th_f = [float(t) for t in thetas]
    vb_f = [float((1 - t) * (1 + 3 * t) / 4) for t in thetas]
    psi_f = [float((3 * t - 1) / 2) for t in thetas]

    ax2.plot(th_f, psi_f, color="#1b4f72", lw=2.0, label=r"Normalized potential $\Psi(v)/w(v) = \frac{3\theta - 1}{2}$")
    ax2.plot(th_f, vb_f, color="#b03a2e", lw=2.0, ls="--", label=r"Orthogonality violation $\mathcal{V}_B \geq \frac{1}{4}(1-\theta)(1+3\theta)$")
    ax2.axvline(19 / 20, color="#145a32", lw=1.4, ls=":", label=r"Threshold $\theta_0 = 19/20$ ($\Psi/w \geq 37/40$)")
    ax2.axhline(0.0, color="#555555", lw=0.7)
    ax2.fill_between(th_f, 0, psi_f, where=np.array(th_f) >= 19 / 20, color="#27ae60", alpha=0.25)
    ax2.fill_between(th_f, 0, vb_f, where=np.array(th_f) <= 19 / 20, color="#e74c3c", alpha=0.14)
    ax2.set_xlim(0.0, 1.0)
    ax2.set_ylim(-0.55, 1.05)
    ax2.set_xlabel(r"Rank-1 overlap $\theta = |\langle e_0 | \xi \rangle|^2 \in [0, 1]$")
    ax2.set_ylabel(r"Potential / violation value")
    ax2.set_title("(b) Theorem 3 martingale-potential vs. violation trade-off", fontsize=10, fontweight="bold")
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True)
    ax2.grid(alpha=0.25, lw=0.6)

    fig.tight_layout(pad=1.4)
    fig.savefig(OUT_DIR / "fig2_opb_hierarchy.png", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    print("FIGURES_OK")
