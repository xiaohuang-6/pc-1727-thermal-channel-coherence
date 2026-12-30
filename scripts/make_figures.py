#!/usr/bin/env python3
"""Generate two crisp, deterministic, publication-grade PNG figures for PC-1727."""

from __future__ import annotations

import json
import math
import pathlib
import sys

if not __debug__:
    print("FATAL: Assertions must be enabled (do not pass -O / PYTHONOPTIMIZE).", file=sys.stderr)
    sys.exit(2)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

# Deterministic metadata so PNGs are byte-identical across runs!
PNG_META = {"Software": "matplotlib-deterministic"}


def _save_det_png(fig: plt.Figure, path: pathlib.Path) -> None:
    fig.savefig(path, dpi=180, bbox_inches="tight", metadata=PNG_META)
    plt.close(fig)


def make_fig1() -> None:
    t3 = json.loads((DATA / "results_t3.json").read_text())
    eps = np.logspace(-6, -1, 120)
    n = 100.0

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.7), dpi=180)
    fig.subplots_adjust(wspace=0.28)

    # Panel A: Coherence QFI vs diamond-norm tolerance eps (n = 100)
    ax1.loglog(eps, n * n / eps, lw=2.3, color="#b22222", label=r"$a_* > 0$: $\Theta(n^2/\varepsilon)$ [PCR-343]")
    ax1.loglog(eps, n / eps, lw=2.0, ls="--", color="#d97706", label=r"$a_* = 0$ prior UB: $O(n/\varepsilon)$ [PCR-343]")
    ax1.loglog(eps, 2.0 * n / np.sqrt(eps), lw=2.2, color="#1d4ed8", label=r"$\Phi_{2,1/2}$ UB: $4V \approx 2n/\sqrt{\varepsilon}$ [Thm 3]")
    c12 = float(t3["lower_bound_constants_80dps"]["c1_qhalf_conservative"])
    m_lb = eps <= 1e-4
    ax1.loglog(eps[m_lb], c12 * n / np.sqrt(eps[m_lb]), lw=2.0, ls=":", color="#1e40af", label=r"$\Phi_{2,1/2}$ LB: $c_{1/2} n/\sqrt{\varepsilon}$ ($\varepsilon \leq 10^{-4}$)")
    ax1.loglog(eps, np.full_like(eps, n), lw=2.5, color="#047857", label=r"$\Phi_p$ ($b_*=0$, all-order): $\Theta(n)$ [Thm 4]")
    ax1.fill_between(eps, n, n / eps, color="#93c5fd", alpha=0.13, label=r"Prior $a_*=0$ gap $[\Omega(n), O(n/\varepsilon)]$")

    # Overlay actual certified discrete-Gaussian QFI = 4*V for n=100, V=10000
    lad = t3["discrete_gaussian_ladder_80dps"]
    p100 = [r for r in lad if r["n"] == 100][0]
    eps_ub_100 = float(p100["diamond_upper_bound"])
    ax1.scatter([eps_ub_100], [float(p100["QFI_4V"])], color="#1e3a8a", s=60, zorder=5,
                label=r"Certified $|\gamma_V\rangle$ ($n=100, V=10^4$, $4V$)")

    ax1.set_xlabel(r"Diamond-norm tolerance $\varepsilon$", fontsize=11)
    ax1.set_ylabel(r"Initial coherence QFI $\mathcal{F}(\xi_n, H_R)$ ($\Delta = 1$)", fontsize=11)
    ax1.set_title(r"(a) Scaling regimes at $n = 100$ ($\Delta = 1$)", fontsize=11.5, fontweight="bold")
    ax1.invert_xaxis()
    ax1.grid(True, which="both", ls=":", alpha=0.45)
    ax1.legend(loc="upper left", fontsize=7.4, framealpha=0.92)

    # Panel B: Certified 80-dps verification plotted against each term's exact scaling variable s
    #   s_ov = (n/V)^2  ->  1 - <gamma_V|gamma_{V-n}> ~ s_ov / 16
    #   s_dl = n/V^2    ->  delta_n ~ s_dl / sqrt(24)
    s_ov = np.array([(r["n"] / r["V"]) ** 2 for r in lad])
    ov = np.array([float(r["one_minus_ov_80dps"]) for r in lad])
    o1 = np.argsort(s_ov)
    s_dl = np.array([r["n"] / (r["V"] ** 2) for r in lad])
    dl = np.array([float(r["delta_k_80dps"]) for r in lad])
    o2 = np.argsort(s_dl)

    s_line = np.logspace(math.log10(min(s_ov.min(), s_dl.min()) * 0.6), math.log10(max(s_ov.max(), s_dl.max()) * 1.5), 100)
    ax2.loglog(s_line, s_line / math.sqrt(24.0), "--", lw=1.8, color="#991b1b",
               label=r"Edgeworth $\frac{1}{\sqrt{24}}\,s$ ($s = n/V^2$)")
    ax2.loglog(s_dl[o2], dl[o2], "s", ms=6.2, color="#dc2626", zorder=4,
               label=r"$\delta_n = \||\alpha_n\rangle - |\gamma_V\rangle\|$ (80-dps)")
    ax2.loglog(s_line, s_line / 16.0, "-", lw=1.8, color="#1e3a8a",
               label=r"Overlap $\frac{1}{16}\,s$ ($s = (n/V)^2$)")
    ax2.loglog(s_ov[o1], ov[o1], "o", ms=6.6, color="#2563eb", zorder=4,
               label=r"$1 - \langle\gamma_V|\gamma_{V-n}\rangle$ (80-dps)")
    ax2.set_xlabel(r"Scaling variable $s$  [$(n/V)^2$ for overlap; $n/V^2$ for $\delta_n$]", fontsize=10.2)
    ax2.set_ylabel(r"Amplitude / overlap error", fontsize=11)
    ax2.set_title(r"(b) Certified $|\gamma_V\rangle$ errors ($\Phi_{2,1/2}$)", fontsize=11.5, fontweight="bold")
    ax2.grid(True, which="both", ls=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=8.0, framealpha=0.92)

    fig.suptitle(r"PC-1727: Splitting the $a_* = 0$ Non-Covariant Coherence Gap", fontsize=13, fontweight="bold", y=1.03)
    _save_det_png(fig, FIGS / "fig1_coherence_scaling.png")


def make_fig2() -> None:
    t1 = json.loads((DATA / "results_t1.json").read_text())
    t2 = json.loads((DATA / "results_t2.json").read_text())
    t4 = json.loads((DATA / "results_t4.json").read_text())

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.8), dpi=180)
    fig.subplots_adjust(wspace=0.28)

    # Panel A: Capacity C vs optimal net rate R_* across Theorem 1 benchmark channels
    bms = t1["benchmarks"]
    short_names = [
        "Q1\nPCR-343",
        "Q2\nPCR-343",
        "$V_{k1}$\nker=1",
        "Unitary\n$U=X$",
        "Noisy\nisom.",
        "Qutrit\n$a_*>0$",
        "X-amp\ndamp",
        "Qutrit\n$\\Phi_2$",
    ]
    C_vals = [b["C"] for b in bms]
    R_vals = [b["R_star"] for b in bms]
    x = np.arange(len(bms))
    w = 0.37
    ax1.bar(x - w / 2, C_vals, w, color="#047857", alpha=0.88, label=r"One-input capacity $C$")
    ax1.bar(x + w / 2, R_vals, w, color="#b22222", alpha=0.88, label=r"Two-input optimal $R_*$")
    for i, (cv, rv) in enumerate(zip(C_vals, R_vals)):
        if abs(cv) < 1e-12:
            ax1.text(i - w / 2, 0.03, "0", ha="center", va="bottom", fontsize=7.2, color="#065f46")
        if abs(rv) < 1e-12:
            ax1.text(i + w / 2, 0.03, "0", ha="center", va="bottom", fontsize=7.2, color="#991b1b")
    ax1.set_xticks(x)
    ax1.set_xticklabels(short_names, fontsize=8.1)
    ax1.set_ylabel(r"Work rate ($\beta = 1$)", fontsize=11)
    ax1.set_title(r"(a) One-input $C$ vs two-input $R_*$ (Thm 1)", fontsize=11.5, fontweight="bold")
    ax1.grid(True, axis="y", ls=":", alpha=0.45)
    ax1.legend(loc="upper right", fontsize=8.5, framealpha=0.92)

    # Panel B: Global asymmetry A(xi_n, H^{(n)}) vs local coherence n*log(2) (Theorem 2)
    brows = t2["binomial_asymmetry_table"]
    ns = np.array([r["n"] for r in brows], dtype=float)
    a_glob = np.array([float(r["A_global_nats"]) for r in brows])
    a_loc = np.array([float(r["A_local_n_log2_nats"]) for r in brows])
    a_asymp = 0.5 * np.log(math.pi * math.e * ns / 2.0)

    ax2.loglog(ns, a_loc, "^--", ms=6, lw=1.8, color="#dc2626", label=r"Local coherence $n\ln 2$ [$\Theta(n)$]")
    # Discrete-Gaussian A(|gamma_V>) for eps = 1e-4 (V = 4 n / sqrt(eps) = 400 n)
    a_dg = 0.5 * np.log(2.0 * math.pi * math.e * 400.0 * ns)
    ax2.loglog(ns, a_dg, "s-", ms=5.5, lw=2.0, color="#1d4ed8", label=r"$A(|\gamma_V\rangle)$, $\varepsilon=10^{-4}$ [$\Theta(\ln n)$]")
    ax2.loglog(ns, a_glob, "o", ms=6.5, color="#047857", label=r"$A(|+^{\otimes n}\rangle, Z^{(n)}) = H(\mathrm{Bin})$")
    ax2.loglog(ns, a_asymp, "-", lw=1.5, color="#065f46", label=r"$\frac{1}{2}\ln(\pi e n / 2)$")
    ax2.set_xlabel(r"Block length $n$", fontsize=11)
    ax2.set_ylabel(r"Entropy / asymmetry (nats)", fontsize=11)
    ax2.set_title(r"(b) Global asymmetry vs local coherence (Thm 2)", fontsize=11.5, fontweight="bold")
    ax2.grid(True, which="both", ls=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=8.0, framealpha=0.92)

    fig.suptitle(r"PC-1727: Attainability Taxonomy and Coherence Free-Energy Accounting", fontsize=13, fontweight="bold", y=1.03)
    _save_det_png(fig, FIGS / "fig2_rate_and_asymmetry.png")


def main() -> None:
    make_fig1()
    make_fig2()
    print(f"FIGURES OK -> {FIGS}/fig1_coherence_scaling.png, fig2_rate_and_asymmetry.png")


if __name__ == "__main__":
    main()
