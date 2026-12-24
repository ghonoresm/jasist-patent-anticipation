#!/usr/bin/env python3
"""
22_figuras_revision.py

Draws the two figures added in the December 2026 revision from the outputs
of 21_verificacion_independiente.py:

  Figure 4  (main text)  Clock sensitivity across window lengths and numbers
            of neighbors: (a) top-decile retention across clocks for backward
            novelty, forward novelty and Delta N; (b) retention of the baseline
            filing-clock top decile under each alternative specification;
            (c) Delta N retention against the clock-shift variance relative to
            the cross-sectional variance of Delta N, by domain; (d) top-decile
            overlap with published measures on the common sample, 1985-2012.
  Figure B9 (supplement) Agreement of Delta N with external measures on the
            pairs covered by all three sources: (a) centered Spearman correlation by
            domain, filing cohorts 1985-2012; (b) coverage by filing year.

Usage:
  python 22_figuras_revision.py --entrada <output folder of step 21> --salida figuras_revision

Methods:
 1. Retention is the share of the reference top decile (within domain and
    filing year, ties included) that is also in the other top decile, with
    numerators and denominators summed over domains (panels a, b).
 2. The clock-shift share is Var(Delta N filing - Delta N grant) divided by
    Var(Delta N filing), both after centering by filing year (panel c).
 3. External overlaps are computed on the pairs valid in Arts et al. (2021)
    and in the extended KPST data, filing cohorts 1985-2012.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SPECS = [("w3", "3 yr, k = 50"), ("base", "5 yr, k = 50"), ("w7", "7 yr, k = 50"),
         ("k10", "5 yr, k = 10"), ("k100", "5 yr, k = 100")]
DOM = [("green", "Green", "o"), ("biotech", "Biotechnology", "s"), ("ket", "KET", "^")]
C_D, C_B, C_F = "#b5482a", "#1f4e79", "#6f8fb0"
DOM_COL = {"green": "#2e7d32", "biotech": "#7b3f99", "ket": "#c27c0e"}


def style():
    plt.rcParams.update({"font.family": "serif",
                         "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                         "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 600, "savefig.bbox": "tight", "pdf.fonttype": 42})


def figure4(inp, out):
    tot = pd.read_csv(inp / "sens_totales.csv").set_index(["spec", "contrast"]).retained_pct
    dec = pd.read_csv(inp / "descomposicion_varianza.csv")
    sen = pd.read_csv(inp / "sens_recalculo.csv")
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.6), gridspec_kw=dict(wspace=0.42, hspace=0.62))
    axes = [axs[0, 0], axs[0, 1], axs[1, 0], axs[1, 1]]
    y = np.arange(len(SPECS))[::-1]
    ax = axes[0]
    for yi, (s, lab) in zip(y, SPECS):
        vals = [tot[(s, "clock_delta")], tot[(s, "clock_back")], tot[(s, "clock_forward")]]
        ax.plot([vals[0], max(vals[1:])], [yi, yi], color="#c8c8c8", lw=0.8, zorder=1)
        ax.scatter(vals[0], yi, color=C_D, s=18, zorder=3)
        ax.scatter(vals[1], yi, color=C_B, marker="s", s=14, zorder=3)
        ax.scatter(vals[2], yi, color=C_F, marker="D", s=11, zorder=3)
        ax.text(vals[0] - 2.5, yi, f"{vals[0]:.1f}", ha="right", va="center", fontsize=6.5, color=C_D)
    ax.set_yticks(y, [l for _, l in SPECS])
    ax.get_yticklabels()[1].set_fontweight("bold")
    ax.set_xlim(25, 100)
    ax.set_xlabel("Top decile retained, filing to grant (%)")
    ax.set_title("(a) Change of clock", loc="left", pad=6)
    ax.scatter([], [], color=C_D, s=18, label="ΔN")
    ax.scatter([], [], color=C_B, marker="s", s=14, label="Backward")
    ax.scatter([], [], color=C_F, marker="D", s=11, label="Forward")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=3, handletextpad=0.2)

    ax = axes[1]
    alt = [s for s in SPECS if s[0] != "base"]
    y2 = np.arange(len(alt))[::-1]
    for yi, (s, lab) in zip(y2, alt):
        d, b = tot[(s, "vs_base_delta")], tot[(s, "vs_base_back")]
        ax.plot([d, b], [yi, yi], color="#c8c8c8", lw=0.8, zorder=1)
        ax.scatter(d, yi, color=C_D, s=18, zorder=3)
        ax.scatter(b, yi, color=C_B, marker="s", s=14, zorder=3)
        ax.text(d - 2.5, yi, f"{d:.1f}", ha="right", va="center", fontsize=6.5, color=C_D)
    ax.set_yticks(y2, [l for _, l in alt])
    ax.set_xlim(25, 100)
    ax.set_xlabel("Baseline top decile retained (%)")
    ax.set_title("(b) Change of specification", loc="left", pad=6)

    ax = axes[2]
    cl = sen[sen.contrast == "clock_delta"].set_index(["spec", "domain"]).retained_pct
    short = {"w3": "3 yr", "base": "5 yr", "w7": "7 yr", "k10": "k 10", "k100": "k 100"}
    for d, lab, mk in DOM:
        z = dec[dec.domain == d].set_index("spec")
        pts = sorted((z.loc[s, "shift_share_delta"], cl[(s, d)], s) for s, _ in SPECS)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], color=DOM_COL[d], lw=0.6, alpha=0.6, zorder=2)
        ax.scatter([p[0] for p in pts], [p[1] for p in pts], marker=mk, s=18, color=DOM_COL[d], label=lab, zorder=3)
        if d == "green":
            for xv, yv, s in pts:
                ax.annotate(short[s], (xv, yv), xytext=(5, 3), textcoords="offset points", fontsize=6, color="#444444")
    ax.set_xlabel("Var(clock shift of ΔN) / Var(ΔN)")
    ax.set_ylabel("ΔN top decile retained (%)")
    ax.set_xlim(0.2, 1.25)
    ax.set_ylim(35, 67)
    ax.set_title("(c) Why ΔN moves", loc="left", pad=6)
    ax.legend(frameon=False, loc="upper right")

    ax = axes[3]
    cm = pd.read_csv(inp / "externo_comun.csv")
    cm = cm[cm.to_year == 2012]
    pairs = [("df", "arts_delta", "ΔN vs Arts difference"), ("df", "arts_logratio", "ΔN vs Arts ratio"),
             ("df", "lqsim05", "ΔN vs KPST"), ("arts_logratio", "lqsim05", "Arts ratio vs KPST")]
    cols = ["#9fb7d0", "#1f4e79", "#b5482a", "#7a7a7a"]
    w = 0.19
    for k, ((a, b, lab), c) in enumerate(zip(pairs, cols)):
        v = [cm[(cm.domain == d) & (cm.reference == a) & (cm.other == b)].retained_pct.iloc[0] for d, _, _ in DOM]
        xs = np.arange(len(DOM)) + (k - 1.5) * w
        ax.bar(xs, v, width=w, color=c, label=lab)
        for xi, vi in zip(xs, v):
            ax.text(xi, vi + 0.8, f"{vi:.0f}", ha="center", fontsize=6)
    ax.axhline(10, color="#555555", lw=0.6, ls=(0, (3, 2)))
    ax.text(-0.5, 11, "chance", fontsize=6, color="#555555", ha="left")
    ax.set_xticks(range(len(DOM)), [l for _, l, _ in DOM])
    ax.set_ylabel("Top-decile overlap (%)")
    ax.set_ylim(0, 75)
    ax.set_title("(d) Agreement with published measures", loc="left", pad=6)
    ax.legend(loc="upper left", frameon=False, ncol=2, handlelength=1.0, columnspacing=0.8)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out / f"jasist_figure_4_sensitivity.{ext}")
    plt.close(fig)


def figureB9(inp, out):
    cm = pd.read_csv(inp / "externo_comun.csv")
    cov = pd.read_csv(inp / "externo_cobertura_anual.csv")
    cm = cm[cm.to_year == 2012]
    pairs = [("df", "arts_delta", "ΔN vs Arts difference"), ("df", "arts_logratio", "ΔN vs Arts ratio"),
             ("df", "lqsim05", "ΔN vs KPST"), ("arts_logratio", "lqsim05", "Arts ratio vs KPST")]
    cols = ["#9fb7d0", "#1f4e79", "#b5482a", "#7a7a7a"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw=dict(width_ratios=[1.3, 1.0], wspace=0.3))
    ax = axes[0]
    w = 0.19
    for k, ((a, b, lab), c) in enumerate(zip(pairs, cols)):
        v = [cm[(cm.domain == d) & (cm.reference == a) & (cm.other == b)].rho_centered.iloc[0] for d, _, _ in DOM]
        xs = np.arange(len(DOM)) + (k - 1.5) * w
        ax.bar(xs, v, width=w, color=c, label=lab)
        for xi, vi in zip(xs, v):
            ax.text(xi, vi + 0.012, f"{vi:.2f}", ha="center", fontsize=5.5)
    ax.set_xticks(range(len(DOM)), [l for _, l, _ in DOM])
    ax.set_ylabel("Spearman, centered by cohort")
    ax.set_ylim(0, 0.85)
    ax.set_title("(a) Rank agreement on the same pairs, 1985–2012", loc="left")
    ax.legend(loc="upper left", frameon=False, ncol=2, handlelength=1.0, columnspacing=0.8)
    ax = axes[1]
    for d, lab, mk in DOM:
        z = cov[cov.domain == d].sort_values("year")
        ax.plot(z.year, 100 * z.common / z.n, color=DOM_COL[d], lw=1.0, label=lab)
    ax.set_ylim(55, 101)
    ax.set_xlabel("Filing cohort")
    ax.set_ylabel("Pairs with all three measures (%)")
    ax.set_title("(b) Coverage", loc="left")
    ax.legend(loc="lower left", frameon=False)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out / f"jasist_figure_B9_external.{ext}")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--entrada", type=Path, required=True)
    p.add_argument("--salida", type=Path, default=Path("figuras_revision"))
    a = p.parse_args()
    a.salida.mkdir(parents=True, exist_ok=True)
    style()
    figure4(a.entrada, a.salida)
    figureB9(a.entrada, a.salida)
    print("saved in", a.salida)


if __name__ == "__main__":
    main()
