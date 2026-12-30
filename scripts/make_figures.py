#!/usr/bin/env python3
# ==============================================================================
# Publication figure generator for morpho-whorl (JRSI format).
# Exports Figs. 1-5 simultaneously to figures/*.pdf, figures/*.eps, and
# figures/*.tiff (600 dpi) from frozen simulation CSV datasets in data/.
# Uses Okabe-Ito colorblind-safe palettes and clean publication typography.
# ==============================================================================

import csv
import math
import os
from collections import defaultdict

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np

# Configure global publication typography and clean axes (Rougier et al., 2014)
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
    "font.size": 8.0,
    "axes.titlesize": 8.5,
    "axes.labelsize": 8.0,
    "xtick.labelsize": 7.2,
    "ytick.labelsize": 7.2,
    "legend.fontsize": 6.8,
    "axes.linewidth": 0.75,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.04,
})

# Okabe-Ito colorblind-safe palette
OI = {
    "black": "#000000",
    "orange": "#E69F00",
    "sky": "#56B4E9",
    "green": "#009E73",
    "yellow": "#F0E442",
    "blue": "#0072B2",
    "vermilion": "#D55E00",
    "purple": "#CC79A7",
    "gray": "#8C8C8C",
    "lgray": "#D9D9D9",
}

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(ROOT, "data")
FIG_DIR = os.path.join(ROOT, "figures")
os.makedirs(FIG_DIR, exist_ok=True)


def load_csv(filename):
    # Read a CSV file from data/ into a list of dicts
    with open(os.path.join(DATA_DIR, filename), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def save_all(fig, stem):
    # Export simultaneous PDF (Overleaf initial), EPS (vector), and 600 dpi TIFF (final)
    for ext, kw in [
        ("pdf", {"dpi": 300}),
        ("eps", {"dpi": 300}),
        ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}}),
    ]:
        out_path = os.path.join(FIG_DIR, f"{stem}.{ext}")
        fig.savefig(out_path, **kw)
    plt.close(fig)
    print(f"Saved {stem}.[pdf|eps|tiff]")


def sinc_unnorm(x):
    # Singularity-free unnormalized sinc(x) = sin(x)/x
    return 1.0 if abs(x) < 1e-8 else math.sin(x) / x


def solve_fvk_shell(bg, kx0=0.80, ky0=1.00, nu=0.3):
    # Solve shifted Liang-Mahadevan lenticular quintic for (kappa_x_bar, kappa_y_bar)
    a_c = (1.0 - nu) ** 2 * (kx0 - ky0) ** 2
    b_c = (1.0 + nu) ** 2 * (kx0 + ky0) ** 2
    c0 = kx0 * ky0 + (1.0 - nu) - bg
    lo, hi = 0.0, 2.0
    for _ in range(80):
        d = 0.5 * (lo + hi)
        tp = 2.0 - d
        q = tp * tp * (4.0 * d * d * (c0 - d) + a_c) - d * d * b_c
        if q > 0.0:
            lo = d
        else:
            hi = d
    d = 0.5 * (lo + hi)
    sk = ((1.0 + nu) / (2.0 - d)) * (kx0 + ky0)
    dk = ((1.0 - nu) / d) * (kx0 - ky0)
    return 0.5 * (sk + dk), 0.5 * (sk - dk)


def panel_label(ax, text, x=-0.16, y=1.06):
    # Place bold lowercase panel label consistently outside upper-left corner
    ax.text(x, y, text, transform=ax.transAxes, fontsize=9.5, fontweight="bold",
            va="top", ha="left")


# ==============================================================================
# FIGURE 1: Steric-elastic radial gating and aestivation switching
# ==============================================================================
def make_fig1():
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.85), gridspec_kw={"wspace": 0.40})

    # Panel (a): Exact cross-section of Petal 2 arching over Newborn 5 (bud vs open)
    ax = axes[0]
    a0, b0, t0, nu, psi0, tau_g, phi0, R0 = 60.0, 20.0, 2.0, 0.3, 0.20, 1.5, 0.30, 20.0
    L_int = math.sqrt((1.0 - nu**2) / (4.0 + 2.0 * nu + 5.0 * ((a0 / b0)**2 + (b0 / a0)**2))) * (a0 * b0) / t0
    fg2 = 1.0 - math.exp(-3.5 / tau_g)
    fs2 = phi0 + (1.0 - phi0) * fg2
    u_arr = np.linspace(0.0, 1.0, 100)
    r2_anchor = 27.90  # Uncoupled r2 at R0/(V*tau) = 7.30

    for bg, col, ls, lbl in [
        (0.20, OI["vermilion"], "-", r"Closed bud ($\beta_g=0.2$)"),
        (2.50, OI["blue"], "--", r"Open petal ($\beta_g=2.5$)"),
    ]:
        kx_b, _ = solve_fvk_shell(bg * fg2)
        kx = kx_b / L_int
        rho_s, z_s = [], []
        for u in u_arr:
            sig = 2.0 * a0 * fs2 * u
            sc = sinc_unnorm(0.5 * kx * sig)
            rho_s.append(r2_anchor + sig * sc * math.sin(psi0 - 0.5 * kx * sig))
            z_s.append(sig * sc * math.cos(psi0 - 0.5 * kx * sig))
        ax.plot(rho_s, z_s, color=col, ls=ls, lw=1.8, label=lbl)

    # Newborn 5 dome at r = R0 = 20 (age s5 = 0.5 midpoint)
    fg5 = 1.0 - math.exp(-0.5 / tau_g)
    fs5 = phi0 + (1.0 - phi0) * fg5
    kx5_b, _ = solve_fvk_shell(0.2 * fg5)
    kx5 = kx5_b / L_int
    rho5 = [R0 + 2.0 * a0 * fs5 * u * sinc_unnorm(0.5 * kx5 * 2.0 * a0 * fs5 * u) *
            math.sin(psi0 - 0.5 * kx5 * 2.0 * a0 * fs5 * u) for u in u_arr]
    z5 = [2.0 * a0 * fs5 * u * sinc_unnorm(0.5 * kx5 * 2.0 * a0 * fs5 * u) *
          math.cos(psi0 - 0.5 * kx5 * 2.0 * a0 * fs5 * u) for u in u_arr]
    ax.plot(rho5, z5, color=OI["black"], lw=2.0, label="Newborn $k=5$ ($r=R_0$)")
    ax.axvline(R0, color=OI["gray"], ls=":", lw=0.9)
    ax.text(R0 - 1.5, 6.0, r"$r=R_0$", color=OI["gray"], fontsize=6.4, ha="right")
    ax.annotate("Overhang\ncontact", xy=(25.0, 47.0), xytext=(38.0, 82.0),
                fontsize=6.0, color=OI["vermilion"], ha="center",
                arrowprops=dict(arrowstyle="->", color=OI["vermilion"], lw=0.8,
                                connectionstyle="arc3,rad=-0.12"))
    ax.set_xlim(0, 74)
    ax.set_ylim(0, 102)
    ax.set_xlabel(r"Radial coordinate $\rho$")
    ax.set_ylabel(r"Axial height $z$")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.17),
              ncol=1, fontsize=6.2, handlelength=1.8, labelspacing=0.25)
    panel_label(ax, "(a)", x=-0.16, y=1.12)

    # Panel (b): Radial potential profiles U_tot(r) - U_tot(R0) at k=5 birth (couple_ini=T)
    ax = axes[1]
    specs = [
        ("profile_ctrl_barrier_k5.csv", OI["gray"], ":", r"Ctrl ($k_c=0$, $M=5$)"),
        ("profile_bud_cpl_barrier_k5.csv", OI["vermilion"], "-", r"Bud ($\beta_g=0.2$, $M=4$)"),
        ("profile_open_cpl_barrier_k5.csv", OI["blue"], "--", r"Open ($\beta_g=2.5$, $M=5$)"),
    ]
    for fn, col, ls, lbl in specs:
        rows = load_csv(fn)
        dr = np.array([float(r["r_minus_R0"]) for r in rows])
        u = np.array([float(r["U_tot"]) for r in rows])
        ax.plot(dr, u - u[0], color=col, ls=ls, lw=1.5, label=lbl)
    ax.axhline(0.0, color=OI["gray"], lw=0.6)
    ax.annotate(r"$\Delta U_{\mathrm{bar},5}=0.019$", xy=(4.6, 0.019), xytext=(8.5, 0.026),
                fontsize=6.4, color=OI["vermilion"],
                arrowprops=dict(arrowstyle="->", color=OI["vermilion"], lw=0.8))
    ax.set_xlim(0, 22)
    ax.set_ylim(-0.08, 0.04)
    ax.set_xlabel(r"$r - R_0$ (at $k=5$ birth)")
    ax.set_ylabel(r"$U_{\mathrm{tot}}(r) - U_{\mathrm{tot}}(R_0)$")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.17),
              ncol=1, fontsize=6.0, handlelength=1.8, labelspacing=0.24)
    panel_label(ax, "(b)", x=-0.16, y=1.12)

    # Panel (c): Exact self-consistent barrier decomposition B5 = B5_g + B5_c vs beta_g_max
    ax = axes[2]
    rows = [r for r in load_csv("study1_b5_vs_beta_curve.csv")
            if abs(float(r["R0_over_Vtau"]) - 7.30) < 1e-3]
    bg = np.array([float(r["beta_g_max"]) for r in rows])
    b5t = np.array([float(r["B5tot_cpl"]) for r in rows]) * 1e3
    b5c = np.array([float(r["B5c_cpl"]) for r in rows]) * 1e3
    b5g = b5t - b5c  # Exact coupled 2D repulsion component

    ax.axvspan(0.0, 1.05, color="#FBECE5", lw=0)
    ax.axvspan(1.05, 2.50, color="#E6F0F8", lw=0)
    ax.axhline(0.0, color=OI["gray"], lw=0.6)
    ax.axvline(1.06, color=OI["black"], ls=":", lw=0.9)
    ax.plot(bg, b5g, color=OI["gray"], ls="--", lw=1.3, label=r"$B_5^{(g)}$ (2D repulsion)")
    ax.plot(bg, b5c, color=OI["vermilion"], lw=1.5, label=r"$B_5^{(c)}$ (3D contact, $>99\%$ P2)")
    ax.plot(bg, b5t, color=OI["black"], lw=1.7, label=r"$B_5^{\mathrm{tot}} = B_5^{(g)}+B_5^{(c)}$")
    ax.text(0.48, 12.2, "$M=4$\n(EIEI)", color=OI["vermilion"], fontsize=6.6, ha="center")
    ax.text(1.82, 12.2, "$M=5$\n(EIEIA / IEIAE)", color=OI["blue"], fontsize=6.4, ha="center")
    ax.text(1.12, -8.8, r"$\beta_g^*$", fontsize=7.5)
    ax.set_xlim(0.0, 2.5)
    ax.set_ylim(-9.8, 15.2)
    ax.set_xlabel(r"Marginal growth forcing $\beta_g^{\max}$")
    ax.set_ylabel(r"Radial barrier $B_5$ ($\times 10^{-3}$)")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.17),
              ncol=1, fontsize=6.0, handlelength=1.8, labelspacing=0.25)
    panel_label(ax, "(c)", x=-0.16, y=1.12)

    save_all(fig, "fig1_radial_gating")


# ==============================================================================
# FIGURE 2: High-resolution 2D phase maps (121 x 61) and area fractions
# ==============================================================================
def make_fig2():
    rows = load_csv("hires_phase_cpl_grid.csv")
    by_s = defaultdict(list)
    for r in rows:
        by_s[int(r["slice_id"])].append(r)

    # Map merosity to clean categorical bins: 0=M0, 1=M4, 2=M5, 3=M6, 4=M7+
    def m_cat(m):
        if m == 0:
            return 0
        if m == 4:
            return 1
        if m == 5:
            return 2
        if m == 6:
            return 3
        return 4

    cmap = ListedColormap([OI["lgray"], OI["vermilion"], OI["blue"], OI["green"], OI["purple"]])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5], cmap.N)

    fig = plt.figure(figsize=(7.6, 2.65))
    gs_outer = fig.add_gridspec(1, 2, width_ratios=[3.05, 1.75], wspace=0.28)
    gs_maps = gs_outer[0].subgridspec(1, 3, wspace=0.22)
    axes = [fig.add_subplot(gs_maps[0, i]) for i in range(3)]
    axes.append(fig.add_subplot(gs_outer[0, 1]))

    panels = [
        (1, r"(a) Control ($k_c=0$)", False),
        (3, r"(b) Bud ($\beta_g=0.2$)", False),
        (5, r"(c) Open ($\beta_g=2.5$)", False),
    ]
    for ax, (sid, title, _) in zip(axes[:3], panels):
        sub = by_s[sid]
        ratios = sorted(set(float(r["R0_over_Vtau"]) for r in sub))
        alphas = sorted(set(float(r["alpha"]) for r in sub))
        r_idx = {v: i for i, v in enumerate(ratios)}
        a_idx = {v: i for i, v in enumerate(alphas)}
        grid = np.zeros((len(alphas), len(ratios)), dtype=int)
        for r in sub:
            grid[a_idx[float(r["alpha"])], r_idx[float(r["R0_over_Vtau"])]] = m_cat(int(r["merosity"]))

        X, Y = np.meshgrid(ratios, alphas)
        ax.pcolormesh(X, Y, grid, cmap=cmap, norm=norm, shading="nearest", rasterized=True)
        ax.set_xscale("log")
        ax.set_xticks([1, 2, 4, 8, 12])
        ax.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
        ax.set_xlabel(r"$R_0 / (V\tau)$")
        ax.set_title(title, fontsize=7.6, pad=4)
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
        if sid == 1:
            ax.set_ylabel(r"Temporal decay $\alpha$")
        else:
            ax.set_yticklabels([])

    # Panel (d): Untruncated 0-100% stacked bar chart with comfortable interior labels
    ax = axes[3]
    sum_cpl = load_csv("hires_phase_cpl_summary.csv")
    sum_vel = load_csv("sweep_v2_vel_summary.csv")
    bar_rows = [
        ("Ctrl\n0", sum_cpl[0]),
        ("Bud\n50", sum_cpl[1]),
        ("Bud\n200", sum_cpl[2]),
        ("Open\n200", sum_cpl[4]),
        ("Bud(F)\n200", sum_vel[3]),
    ]
    x = np.arange(len(bar_rows))
    m4 = np.array([float(r["pct_M4"]) for _, r in bar_rows])
    m5 = np.array([float(r["pct_M5"]) for _, r in bar_rows])
    m2 = np.array([float(r["pct_M2"]) for _, r in bar_rows])
    m6p = np.array([float(r["pct_M6"]) + float(r["pct_M7"]) + float(r["pct_M8"]) + float(r["pct_M9plus"])
                    for _, r in bar_rows])
    m0 = np.array([float(r["pct_M0"]) for _, r in bar_rows])

    bw = 0.70
    ax.bar(x, m4, width=bw, color=OI["vermilion"])
    ax.bar(x, m5, width=bw, bottom=m4, color=OI["blue"])
    ax.bar(x, m2, width=bw, bottom=m4 + m5, color=OI["orange"])
    ax.bar(x, m6p, width=bw, bottom=m4 + m5 + m2, color=OI["green"])
    ax.bar(x, m0, width=bw, bottom=m4 + m5 + m2 + m6p, color=OI["lgray"])

    for i in range(len(x)):
        if m4[i] >= 20:
            ax.text(x[i], m4[i] * 0.5, f"{m4[i]:.0f}%", ha="center", va="center",
                    color="white", fontsize=5.8, fontweight="bold")
        if m5[i] >= 18:
            ax.text(x[i], m4[i] + m5[i] * 0.5, f"{m5[i]:.0f}%", ha="center", va="center",
                    color="white", fontsize=5.8, fontweight="bold")
        if m2[i] >= 18:
            ax.text(x[i], m4[i] + m5[i] + m2[i] * 0.5, f"{m2[i]:.0f}%", ha="center", va="center",
                    color="black", fontsize=5.6, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([b[0] for b in bar_rows], fontsize=6.4)
    ax.set_xlabel(r"Regime ($k_c$)", fontsize=7.6)
    ax.set_xlim(-0.55, len(x) - 0.45)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Phase area (%)")
    ax.set_title("(d) Phase fractions", fontsize=7.6, pad=4)

    handles = [
        Patch(facecolor=OI["vermilion"], label="$M=4$"),
        Patch(facecolor=OI["blue"], label="$M=5$"),
        Patch(facecolor=OI["orange"], label="$M=2$ (post only)"),
        Patch(facecolor=OI["green"], label="$M=6$"),
        Patch(facecolor=OI["purple"], label=r"$M\geq 7$"),
        Patch(facecolor=OI["lgray"], label="$M=0$ (spiral)"),
    ]
    fig.legend(handles=handles, loc="upper center", ncol=6, frameon=False,
               bbox_to_anchor=(0.5, -0.06), fontsize=6.8, handlelength=1.2, columnspacing=1.2)
    save_all(fig, "fig2_phase_maps")


# ==============================================================================
# FIGURE 3: FvK transition, canopy-clearance scaling law, lever-arm migration
# ==============================================================================
def make_fig3():
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.85), gridspec_kw={"wspace": 0.44})

    # Panel (a): High-res elastic FvK map (alpha=2.0, kc=200, couple_ini=T) + overlays
    ax = axes[0]
    fvk_rows = [r for r in load_csv("hires_fvk_cpl_grid.csv") if int(r["slice_id"]) == 4]
    ratios = sorted(set(float(r["R0_over_Vtau"]) for r in fvk_rows))
    bgs = sorted(set(float(r["beta_g_max"]) for r in fvk_rows))
    r_idx = {v: i for i, v in enumerate(ratios)}
    b_idx = {v: i for i, v in enumerate(bgs)}
    grid = np.zeros((len(bgs), len(ratios)), dtype=int)
    for r in fvk_rows:
        m = int(r["merosity"])
        cat = 0 if m == 0 else (1 if m == 4 else (2 if m == 5 else 3))
        grid[b_idx[float(r["beta_g_max"])], r_idx[float(r["R0_over_Vtau"])]] = cat

    cmap = ListedColormap([OI["lgray"], OI["vermilion"], OI["blue"], OI["purple"]])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)
    X, Y = np.meshgrid(ratios, bgs)
    ax.pcolormesh(X, Y, grid, cmap=cmap, norm=norm, shading="nearest", rasterized=True)

    # Overlay ODE bisected curves (cpl=T solid, cpl=F dashed) + semi-analytical prediction
    s1 = [r for r in load_csv("study1_semianalytical_b5.csv") if abs(float(r["k_contact"]) - 200.0) < 1e-3]
    rv = np.array([float(r["R0_over_Vtau"]) for r in s1])
    bg_t = np.array([float(r["bg_ode_cpl"]) for r in s1])
    bg_f = np.array([float(r["bg_ode_post"]) for r in s1])
    ax.plot(rv, bg_t, color=OI["black"], lw=1.6, label="ODE (couple_ini=T)")
    ax.plot(rv, bg_f, color=OI["sky"], ls="--", lw=1.5, label="ODE (couple_ini=F)")

    # Semi-analytical inverted prediction from kx2_crit = -0.1484 + 3.3858 * G
    fg2 = 1.0 - math.exp(-3.5 / 1.5)
    bg_pred = []
    for r_val in rv[::2]:
        kx_tgt = -0.1484 + 3.3858 / r_val
        lo, hi = 0.0, 3.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            kxm, _ = solve_fvk_shell(mid * fg2)
            if kxm > kx_tgt:
                lo = mid
            else:
                hi = mid
        bg_pred.append(0.5 * (lo + hi))
    ax.scatter(rv[::2], bg_pred, s=18, facecolors="none", edgecolors=OI["yellow"],
               linewidths=1.1, zorder=5, label="Canopy law (MAE 0.054)")
    ax.axhline(1.06, color=OI["black"], ls=":", lw=0.9)
    ax.text(1.80, 1.13, r"$\beta_g^*$", fontsize=7.4, color=OI["black"], ha="center")
    ax.set_xscale("log")
    ax.set_xticks([1, 2, 4, 8, 12])
    ax.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    ax.set_xlabel(r"$R_0 / (V\tau)$")
    ax.set_ylabel(r"Marginal growth $\beta_g^{\max}$")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.17),
              ncol=1, fontsize=6.0, handlelength=1.8, labelspacing=0.25)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    panel_label(ax, "(a)", x=-0.16, y=1.12)

    # Panel (b): Linear canopy-clearance law kappa_x,2^crit vs G across k_c = 50, 100, 200, 500
    ax = axes[1]
    kc_rows = load_csv("study1_kc_invariance.csv")
    by_kc = defaultdict(list)
    for r in kc_rows:
        by_kc[round(float(r["k_contact"]))].append(r)

    kc_styles = [
        (50, OI["sky"], "o", r"$k_c=50$ ($R^2=0.980$)"),
        (100, OI["green"], "s", r"$k_c=100$ ($R^2=0.999$)"),
        (200, OI["vermilion"], "^", r"$k_c=200$ ($R^2=0.997$)"),
        (500, OI["purple"], "D", r"$k_c=500$ ($R^2=0.996$)"),
    ]
    for kc, col, mk, lbl in kc_styles:
        act = [r for r in by_kc[kc] if float(r["R0_over_Vtau"]) >= 5.5 and float(r["bg_ode_cpl"]) > 0.01]
        G = np.array([float(r["G_Vtau_over_R0"]) for r in act])
        kx = np.array([float(r["kx2_cpl"]) for r in act])
        slope, inter = np.polyfit(G, kx, 1)
        g_line = np.linspace(G.min(), G.max(), 40)
        ax.plot(g_line, inter + slope * g_line, color=col, lw=1.2)
        ax.scatter(G, kx, color=col, marker=mk, s=16, label=lbl, zorder=4)
    ax.axhline(0.0, color=OI["gray"], ls=":", lw=0.8)
    ax.set_xlabel(r"Growth index $G = V\tau / R_0$")
    ax.set_ylabel(r"Critical curvature $\bar{\kappa}_{x,2}^{\mathrm{crit}}$")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.17),
              ncol=1, fontsize=5.9, handletextpad=0.35, labelspacing=0.22)
    panel_label(ax, "(b)", x=-0.16, y=1.12)

    # Panel (c): Proximal lever-arm migration u_eff(k_c) and slope c1(k_c)
    ax = axes[2]
    kcs = np.array([50.0, 100.0, 200.0, 500.0])
    u_eff = np.array([0.835, 0.535, 0.404, 0.287])
    c1 = np.array([1.072, 2.606, 4.569, 9.044])

    ln1 = ax.plot(kcs, u_eff, color=OI["blue"], marker="o", lw=1.6, ms=4.5,
                  label=r"Contact station $u_{\mathrm{eff}}$ (left)")
    ax.set_xscale("log")
    ax.set_xticks([50, 100, 200, 500])
    ax.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_ylim(0.0, 1.0)
    ax.set_xlabel(r"Contact stiffness $k_{\mathrm{contact}}$")
    ax.set_ylabel(r"Effective station $u_{\mathrm{eff}}$", color=OI["blue"])
    ax.tick_params(axis="y", labelcolor=OI["blue"])

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ln2 = ax2.plot(kcs, c1, color=OI["vermilion"], marker="s", ls="--", lw=1.5, ms=4.2,
                   label=r"Scaling slope $c_1(k_c)$ (right)")
    ax2.set_ylim(0.0, 10.5)
    ax2.set_ylabel(r"Scaling slope $c_1(k_c)$", color=OI["vermilion"])
    ax2.tick_params(axis="y", labelcolor=OI["vermilion"])

    lns = ln1 + ln2
    ax.legend(lns, [l.get_label() for l in lns], frameon=False,
              loc="upper center", bbox_to_anchor=(0.48, -0.17),
              ncol=1, fontsize=6.0, handlelength=1.8, labelspacing=0.26)
    panel_label(ax, "(c)", x=-0.16, y=1.12)

    save_all(fig, "fig3_canopy_scaling")


# ==============================================================================
# FIGURE 4: Mechanical canalization and Silene rescue (N = 200 Metropolis MC)
# ==============================================================================
def make_fig4():
    rows = load_csv("study3_mc_hires200.csv")
    lookup = {(r["scenario"].strip(), round(float(r["beta_mc"])), r["regime"].strip()): r for r in rows}

    fig, axes = plt.subplots(2, 2, figsize=(7.6, 5.05), gridspec_kw={"wspace": 0.28, "hspace": 0.42})

    regs = [
        ("Ctrl_kc0", OI["gray"], "Control ($k_c=0$)"),
        ("Bud_kc50_cpl", OI["sky"], "Closed bud ($k_c=50$)"),
        ("Bud_kc200_cpl", OI["vermilion"], "Closed bud ($k_c=200$)"),
        ("Open_kc200_cpl", OI["blue"], "Open petal ($k_c=200$)"),
    ]
    w = 0.19

    # Panel (a): Silene merosity distribution at beta_mc = 10,000 (N = 200)
    ax = axes[0, 0]
    cats = ["$M=0$", "$M=5$", "$M=6$", r"$M\geq 9$"]
    keys = ["P_M0", "P_M5", "P_M6", "P_M9plus"]
    x = np.arange(len(cats))
    for idx, (rg, col, lbl) in enumerate(regs):
        r = lookup[("Silene_a3.0", 10000, rg)]
        vals = np.array([float(r[k]) * 100.0 for k in keys])
        ses = np.sqrt(vals * (100.0 - vals) / 200.0)
        ax.bar(x + (idx - 1.5) * w, vals, width=w, color=col, yerr=ses,
               capsize=1.8, error_kw={"lw": 0.7})
    ax.set_xticks(x)
    ax.set_xticklabels(cats)
    ax.set_ylim(0, 112)
    ax.set_ylabel("Frequency (%) [$N=200$]")
    ax.set_title(r"$\it{Silene\ coeli\text{-}rosa}$ ($\alpha=3.0, \beta_{\mathrm{MC}}=10^4$)", fontsize=8.0, pad=5)
    panel_label(ax, "(a)", x=-0.14, y=1.09)

    # Panel (b): Silene divergence angle dtheta_23 +/- SD vs Lyndon's empirical 132 deg
    ax = axes[0, 1]
    betas_s = [3000, 10000]
    x = np.arange(len(betas_s))
    for idx, (rg, col, lbl) in enumerate(regs):
        means = [float(lookup[("Silene_a3.0", b, rg)]["mean_dth23_deg"]) for b in betas_s]
        sds = [float(lookup[("Silene_a3.0", b, rg)]["sd_dth23_deg"]) for b in betas_s]
        ax.errorbar(x + (idx - 1.5) * 0.15, means, yerr=sds, fmt="o", color=col,
                    ms=4.5, lw=1.2, capsize=2.5)
    ax.axhline(132.0, color=OI["black"], ls="--", lw=1.1)
    ax.annotate(r"Empirical $132^\circ$ (Lyndon)", xy=(0.50, 132.5), xytext=(0.50, 155.0),
                fontsize=6.4, ha="center", color=OI["black"],
                arrowprops=dict(arrowstyle="->", color=OI["black"], lw=0.7))
    ax.set_xticks(x)
    ax.set_xticklabels([r"$\beta_{\mathrm{MC}}=3\times 10^3$", r"$\beta_{\mathrm{MC}}=10^4$"])
    ax.set_xlim(-0.45, 1.45)
    ax.set_ylim(45, 168)
    ax.set_ylabel(r"Divergence $\Delta\theta_{2,3}$ (deg)")
    ax.set_title(r"$\it{Silene}$ angular canalization ($\pm$ SD)", fontsize=8.0, pad=5)
    panel_label(ax, "(b)", x=-0.14, y=1.09)

    # Panel (c): Polymorphic zone (alpha=0.5) Miller-Madow entropy H_MM +/- SE_jack
    ax = axes[1, 0]
    betas_p = [300, 1000, 10000]
    x = np.arange(len(betas_p))
    for idx, (rg, col, lbl) in enumerate(regs):
        hs = [float(lookup[("Polymorph_a0.5", b, rg)]["H_mm_bits"]) for b in betas_p]
        ses = [float(lookup[("Polymorph_a0.5", b, rg)]["se_H_bits"]) for b in betas_p]
        ax.bar(x + (idx - 1.5) * w, hs, width=w, color=col, yerr=ses,
               capsize=1.8, error_kw={"lw": 0.7})
    ax.set_xticks(x)
    ax.set_xticklabels([r"$3\times 10^2$", r"$10^3$", r"$10^4$"])
    ax.set_xlabel(r"Inverse noise temperature $\beta_{\mathrm{MC}}$")
    ax.set_ylim(0, 3.25)
    ax.set_ylabel(r"Entropy $\hat{H}_{\mathrm{MM}}(M)$ (bits)")
    ax.set_title(r"Polymorphic zone ($\alpha=0.5, R_0/V\tau=7.3$)", fontsize=8.0, pad=5)
    panel_label(ax, "(c)", x=-0.14, y=1.09)

    # Panel (d): Polymorphic merosity distribution at beta_mc = 10,000 (N = 200)
    ax = axes[1, 1]
    cats_p = ["$M=0$", "$M=4$", "$M=5$", "$M=6$", "$M=8$"]
    keys_p = ["P_M0", "P_M4", "P_M5", "P_M6", "P_M8"]
    x = np.arange(len(cats_p))
    for idx, (rg, col, lbl) in enumerate(regs):
        r = lookup[("Polymorph_a0.5", 10000, rg)]
        vals = np.array([float(r[k]) * 100.0 for k in keys_p])
        ses = np.sqrt(vals * (100.0 - vals) / 200.0)
        ax.bar(x + (idx - 1.5) * w, vals, width=w, color=col, yerr=ses,
               capsize=1.8, error_kw={"lw": 0.7})
    ax.set_xticks(x)
    ax.set_xticklabels(cats_p)
    ax.set_ylim(0, 122)
    ax.set_ylabel("Frequency (%) [$N=200$]")
    ax.set_title(r"Canalized outcomes ($\alpha=0.5, \beta_{\mathrm{MC}}=10^4$)", fontsize=8.0, pad=5)
    ax.annotate("100% $M=4$", xy=(1.0, 101.0), xytext=(1.0, 111.0),
                color=OI["vermilion"], fontsize=6.4, ha="center",
                arrowprops=dict(arrowstyle="-", color=OI["vermilion"], lw=0.6))
    ax.annotate("99.3% EIEIA", xy=(2.0 + 1.5 * w, 77.5), xytext=(2.85, 96.0),
                color=OI["blue"], fontsize=6.4, ha="center",
                arrowprops=dict(arrowstyle="->", color=OI["blue"], lw=0.7))
    panel_label(ax, "(d)", x=-0.14, y=1.09)

    # Single shared legend cleanly OUTSIDE above all 4 panels
    legend_handles = [Patch(facecolor=col, label=lbl) for _, col, lbl in regs]
    fig.legend(handles=legend_handles, loc="lower center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 0.96), fontsize=7.0, handlelength=1.4, columnspacing=1.4)
    save_all(fig, "fig4_canalization_silene")


# ==============================================================================
# FIGURE 5: Global stochastic robustness across noise beta_mc and beta_g*
# ==============================================================================
def make_fig5():
    crows = load_csv("study3_mc_canalization.csv")
    by_rb = defaultdict(list)
    by_rb_dense = defaultdict(list)
    for r in crows:
        rg = r["regime"].strip()
        b = round(float(r["beta_mc"]))
        rv = float(r["R0_over_Vtau"])
        by_rb[(rg, b)].append(r)
        if rv >= 5.5:
            by_rb_dense[(rg, b)].append(r)

    betas = np.array([100, 300, 1000, 3000, 10000], dtype=float)
    reg_specs = [
        ("Ctrl_kc0", OI["gray"], ":", "o", "Control ($k_c=0$)"),
        ("Bud_kc50_cpl", OI["sky"], "-.", "s", "Bud ($k_c=50$)"),
        ("Bud_kc200_cpl", OI["vermilion"], "-", "^", "Bud ($k_c=200$)"),
        ("Open_kc200_cpl", OI["blue"], "--", "D", "Open ($k_c=200$)"),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.95), gridspec_kw={"wspace": 0.36})

    # Panel (a): Global mean Shannon entropy H(M) across 11 ratios vs beta_mc
    ax = axes[0]
    handles_ab = []
    for rg, col, ls, mk, lbl in reg_specs:
        hs = [np.mean([float(r["H_bits"]) for r in by_rb[(rg, int(b))]]) for b in betas]
        ln, = ax.plot(betas, hs, color=col, ls=ls, marker=mk, lw=1.4, ms=4.0, label=lbl)
        handles_ab.append(ln)
    ax.set_xscale("log")
    ax.set_ylim(0.0, 2.15)
    ax.set_xlabel(r"Inverse noise $\beta_{\mathrm{MC}}$")
    ax.set_ylabel(r"Mean entropy $\overline{H}(M)$ (bits)")
    panel_label(ax, "(a)")

    # Panel (b): Universal angular dispersion SD(dtheta_23) suppression in crowded zone
    ax = axes[1]
    for rg, col, ls, mk, lbl in reg_specs:
        sds = [np.mean([float(r["sd_dth23_deg"]) for r in by_rb_dense[(rg, int(b))]]) for b in betas]
        ax.plot(betas, sds, color=col, ls=ls, marker=mk, lw=1.4, ms=4.0)
    ax.set_xscale("log")
    ax.set_ylim(0.0, 10.2)
    ax.set_xlabel(r"Inverse noise $\beta_{\mathrm{MC}}$")
    ax.set_ylabel(r"Mean $\mathrm{SD}(\Delta\theta_{2,3})$ (deg)")
    panel_label(ax, "(b)")

    # Shared legend for Panels (a)-(b) cleanly OUTSIDE below (a)-(b)
    fig.legend(handles=handles_ab, loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(0.35, -0.05), fontsize=6.4, handlelength=1.8, columnspacing=1.2)

    # Panel (c): Continuous MC FvK phase-transition transect across beta_g* (1,620 runs)
    ax = axes[2]
    trows = load_csv("sens_mc_fvk_transect.csv")
    sub_t = [r for r in trows if r["couple_ini"].strip() == "T"]
    sub_f = [r for r in trows if r["couple_ini"].strip() == "F"]
    bg = np.array([float(r["beta_g_max"]) for r in sub_t])
    p4_t = np.array([float(r["P_M4"]) for r in sub_t])
    p5_t = np.array([float(r["P_M5"]) for r in sub_t])
    p5_f = np.array([float(r["P_M5"]) for r in sub_f])
    p2_f = np.array([float(r["P_M2"]) for r in sub_f])

    ax.axvline(1.06, color=OI["black"], ls=":", lw=0.9)
    ax.plot(bg, p4_t, color=OI["vermilion"], lw=1.6, label=r"$P(M=4)$ (cpl=T)")
    ax.plot(bg, p5_t, color=OI["blue"], lw=1.6, label=r"$P(M=5)$ (cpl=T)")
    ax.plot(bg, p5_f, color=OI["sky"], ls="--", lw=1.3, label=r"$P(M=5)$ (cpl=F)")
    ax.plot(bg, p2_f, color=OI["orange"], ls="-.", lw=1.2, label=r"$P(M=2)$ (cpl=F)")
    ax.text(1.12, 0.05, r"$\beta_g^*$", fontsize=7.5)
    ax.set_xlim(0.0, 2.6)
    ax.set_ylim(-0.02, 1.05)
    ax.set_xlabel(r"Marginal growth $\beta_g^{\max}$")
    ax.set_ylabel("Merosity probability")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.48, -0.25),
              ncol=2, fontsize=5.8, handlelength=1.5, columnspacing=0.8)
    panel_label(ax, "(c)")

    save_all(fig, "fig5_stochastic_robustness")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("All 5 JRSI figures exported successfully.")
