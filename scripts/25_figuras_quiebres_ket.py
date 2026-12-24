#!/usr/bin/env python3
"""
25_figuras_quiebres_ket.py

Figures 5 and 6 of the JASIST manuscript and Appendix Figure B11, drawn in
the style of Figures 3 and 4 (December 2026 revision).

  Figure 5   Cohort anticipation (Delta N) with Bai-Perron regimes:
             (a) Green, (b) Biotechnology, (c) KET, filing-clock median and
             mean, grant-clock median and regime levels of the median;
             (d) break years of the filing-clock median in the five
             specifications (window length and number of neighbors).
  Figure 6   KET composition: (a) median and (b) mean Delta N with observed
             and fixed category shares and the regimes of the fixed-share
             series; (c) fractional category shares; (d) contributions of
             each category to the within-category and composition terms of
             the shift-share decomposition of the winsorized mean.
  Figure B11 Differences in cohort median Delta N between domains,
             Biotechnology minus Green and KET minus Green, under both clocks,
             with the interaction estimates after 2001 and 2008.

Usage:
  python 25_figuras_quiebres_ket.py --analisis <analisis_v6> --quiebres <step 21>/quiebres_por_spec.csv --salida figuras

Methods:
 1. Cohort statistics, regimes, KET series and shift-share terms are the
    outputs of step 03 (analisis_v6); nothing is re-estimated here.
 2. Panel 5d takes the break years of the filing-clock median from step 21,
    each specification on its own sample (seven-year windows end in 2011).
 3. Interaction estimates in B11 are the filing-clock coefficients for the
    last cohort 2013, with and without the grant-lag control, 95% intervals
    from cohort-clustered standard errors.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DOM = [("green", "Green", "#2e7d32", "o"), ("biotech", "Biotechnology", "#7b3f99", "s"), ("ket", "KET", "#c27c0e", "^")]
SPECS = [("w3", "3 yr, k = 50"), ("base", "5 yr, k = 50"), ("w7", "7 yr, k = 50"), ("k10", "5 yr, k = 10"), ("k100", "5 yr, k = 100")]
CAT = [("Advanced Manufacturing Technologies", "Adv. manufacturing", "#1f4e79"), ("Advanced materials", "Adv. materials", "#6f8fb0"),
       ("Industrial biotechnology", "Ind. biotechnology", "#7b3f99"), ("Micro- and nanoelectronics", "Micro/nanoelectronics", "#b5482a"),
       ("Nanotechnology", "Nanotechnology", "#c27c0e"), ("Photonics", "Photonics", "#7a7a7a")]


def style():
    plt.rcParams.update({"font.family": "serif",
                         "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                         "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 600, "savefig.bbox": "tight", "pdf.fonttype": 42})


def rd(p):
    return pd.read_csv(p, encoding="utf-8-sig")


def figure5(an, qpath, out):
    co = rd(an / "cohortes_estadisticos.csv")
    bp = rd(an / "bai_perron_regimenes.csv")
    bp = bp[(bp["sample"] == "main") & (bp.stat == "median") & (bp.trimming.round(2) == 0.15)]
    q = pd.read_csv(qpath)
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.4), gridspec_kw=dict(wspace=0.32, hspace=0.5))
    for ax, (d, lab, col, mk), letter in zip([axs[0, 0], axs[0, 1], axs[1, 0]], DOM, "abc"):
        f = co[(co.domain == d) & (co.date_basis == "filing")].sort_values("cohort")
        g = co[(co.domain == d) & (co.date_basis == "granted")].sort_values("cohort")
        g = g[g.cohort <= 2020]
        ax.axvspan(2013.5, 2020.5, color="#eeeeee", lw=0, zorder=0)
        ax.axhline(0, color="#999999", lw=0.5, zorder=1)
        ax.plot(g.cohort, g["median"], color="#8a8a8a", lw=0.9, ls=(0, (1, 1.5)), label="Median, grant cohorts", zorder=2)
        ax.plot(f.cohort, f["mean"], color=col, lw=0.8, ls=(0, (4, 2)), alpha=0.7, label="Mean, filing cohorts", zorder=3)
        ax.plot(f.cohort, f["median"], color=col, lw=1.4, label="Median, filing cohorts", zorder=4)
        r = bp[(bp.domain == d) & (bp.date_basis == "filing")]
        for _, z in r.iterrows():
            ax.plot([z.from_cohort - 0.4, z.to_cohort + 0.4], [z.regime_level] * 2, color="black", lw=2.2, alpha=0.75,
                    solid_capstyle="butt", zorder=5)
        for b in r.from_cohort.iloc[1:]:
            ax.axvline(b - 0.5, color=col, lw=0.6, ls=(0, (2, 2)), zorder=1)
        ax.set_title(f"({letter}) {lab}", loc="left")
        ax.set_xlim(1984, 2021)
        ax.set_ylim(-0.0065, 0.0085)
        ax.set_xlabel("Cohort")
        ax.set_ylabel("ΔN")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, -3))
        if letter == "a":
            ax.plot([], [], color="black", lw=2.2, alpha=0.75, label="Regime level (median)")
            ax.legend(frameon=False, loc="upper left", ncol=2, handlelength=1.8, columnspacing=1.0)
        ax.text(2017, -0.0058, "grant only", fontsize=6, color="#777777", ha="center")
    ax = axs[1, 1]
    ys = np.arange(len(SPECS))[::-1]
    off = {"green": 0.22, "biotech": 0.0, "ket": -0.22}
    for yi, (s, slab) in zip(ys, SPECS):
        ax.axhline(yi, color="#eeeeee", lw=6, zorder=0)
        for d, lab, col, mk in DOM:
            z = q[(q.spec == s) & (q.domain == d)].iloc[0]
            if isinstance(z.breaks, str) and z.breaks:
                yrs = [int(v) for v in z.breaks.split("|")]
                ax.scatter(yrs, [yi + off[d]] * len(yrs), color=col, marker=mk, s=16, zorder=3)
            else:
                ax.text(1986, yi + off[d], "rejected, no break dated", fontsize=5.8, color=col, va="center")
            ax.plot([z["first"], z["last"]], [yi + off[d]] * 2, color=col, lw=0.4, alpha=0.5, zorder=2)
    for d, lab, col, mk in DOM:
        ax.scatter([], [], color=col, marker=mk, s=16, label=lab)
    ax.set_yticks(ys, [l for _, l in SPECS])
    ax.get_yticklabels()[1].set_fontweight("bold")
    ax.set_xlim(1984, 2014)
    ax.set_ylim(-0.6, len(SPECS) - 0.4)
    ax.set_xlabel("Break year, filing-clock median")
    ax.set_title("(d) Break years across specifications", loc="left")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out / f"jasist_figure_5_breaks.{ext}")
    plt.close(fig)


def figure6(an, out):
    kc = rd(an / "ket_composicion_fija.csv").sort_values("cohort")
    kr = rd(an / "ket_bai_perron_regimenes.csv")
    kr = kr[(kr.ket_category == "KET aggregate") & (kr.date_basis == "filing") & (kr.trimming.round(2) == 0.15)]
    ks = rd(an / "ket_series_por_categoria.csv")
    ks = ks[ks.date_basis == "filing"]
    ss = rd(an / "ket_shift_share.csv")
    ss = ss[ss.measure == "wmean_winsorized_fractional"].reset_index(drop=True)
    C_O, C_F = "#c27c0e", "#1f4e79"
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.4), gridspec_kw=dict(wspace=0.32, hspace=0.5))
    for ax, stat, letter, title in [(axs[0, 0], "median", "a", "Median ΔN"), (axs[0, 1], "mean", "b", "Mean ΔN")]:
        ax.axhline(0, color="#999999", lw=0.5)
        ax.plot(kc.cohort, kc[f"{stat}_observed"], color=C_O, lw=1.4, label="Observed shares")
        ax.plot(kc.cohort, kc[f"{stat}_fixed_composition"], color=C_F, lw=1.2, ls=(0, (4, 2)), label="Fixed shares")
        for _, z in kr[kr.stat == f"{stat}_fixed_composition"].iterrows():
            ax.plot([z.from_cohort - 0.4, z.to_cohort + 0.4], [z.regime_level] * 2, color=C_F, lw=2.4, alpha=0.4, solid_capstyle="butt")
        ax.set_title(f"({letter}) {title}, KET aggregate", loc="left")
        ax.set_xlabel("Filing cohort")
        ax.set_ylabel("ΔN")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, -3))
        if letter == "b":
            ax.plot([], [], color=C_F, lw=2.4, alpha=0.4, label="Regimes, fixed shares")
            ax.legend(frameon=False, loc="lower left")
    ax = axs[1, 0]
    for cat, lab, col in CAT:
        z = ks[ks.ket_category == cat].sort_values("cohort")
        ax.plot(z.cohort, 100 * z.share_fractional, color=col, lw=1.1, label=lab)
    ax.set_xlabel("Filing cohort")
    ax.set_ylabel("Share of KET patents (%)")
    ax.set_title("(c) Category shares", loc="left")
    ax.legend(frameon=False, loc="upper left", ncol=2, handlelength=1.4, columnspacing=0.8)
    ax.set_ylim(0, 55)
    ax = axs[1, 1]
    sh = lambda p: p[:5] + p[7:] if len(p) == 9 else p
    lab_p = [f"{sh(a)}\n→ {sh(b)}" for a, b in zip(ss["from_period"], ss["to_period"])]
    w = 0.36
    for k, (term, hatch) in enumerate([("within", None), ("composition", "////")]):
        xs = np.arange(len(ss)) + (k - 0.5) * w
        pos = np.zeros(len(ss)); neg = np.zeros(len(ss))
        for cat, lab, col in CAT:
            v = ss[f"{term}_{cat}"].values * 1000
            base = np.where(v >= 0, pos, neg)
            ax.bar(xs, v, w * 0.92, bottom=base, color=col, hatch=hatch, edgecolor="white" if hatch else col, lw=0.3)
            pos = pos + np.where(v >= 0, v, 0); neg = neg + np.where(v < 0, v, 0)
        tot = ss["within_categories" if term == "within" else "composition"].values * 1000
        ax.scatter(xs, tot, color="black", s=10, zorder=4)
    ax.axhline(0, color="#777777", lw=0.5)
    ax.set_xticks(range(len(ss)), lab_p)
    ax.set_ylabel("Contribution to change in mean ΔN (×1,000)")
    ax.set_title("(d) Within (plain) and composition (hatched)", loc="left")
    ax.scatter([], [], color="black", s=10, label="Term total")
    ax.legend(frameon=False, loc="lower left")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out / f"jasist_figure_6_ket.{ext}")
    plt.close(fig)


def figureB11(an, out):
    co = rd(an / "cohortes_estadisticos.csv")
    ip = rd(an / "interaccion_post.csv")
    ip = ip[(ip.date_basis == "filing") & (ip.outcome == "delta") & (ip.reference_domain == "green") & (ip.last_cohort == 2013)]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw=dict(wspace=0.3))
    for ax, (t, lab, col, _), letter in zip(axs, [DOM[1], DOM[2]], "ab"):
        for basis, ls, lw, name in [("filing", "-", 1.3, "Filing cohorts"), ("granted", (0, (1, 1.5)), 0.9, "Grant cohorts")]:
            a = co[(co.domain == t) & (co.date_basis == basis)].set_index("cohort")["median"]
            b = co[(co.domain == "green") & (co.date_basis == basis)].set_index("cohort")["median"]
            dd = (a - b).dropna()
            dd = dd[dd.index <= (2013 if basis == "filing" else 2020)]
            ax.plot(dd.index, dd.values, color=col if basis == "filing" else "#8a8a8a", ls=ls, lw=lw, label=name)
        ax.axhline(0, color="#999999", lw=0.5)
        for yv in (2001, 2008):
            ax.axvline(yv - 0.5, color="#555555", lw=0.6, ls=(0, (3, 2)))
        txt = []
        for pf in (2001, 2008):
            for m, mlab in [("no_lag_control", "no lag"), ("patent_lag_control", "lag")]:
                z = ip[(ip.target_domain == t) & (ip.post_from == pf) & (ip.model == m)].iloc[0]
                txt.append(f"post-{pf}, {mlab}: {1000*z.coef:+.1f} ({1000*1.96*z.se:.1f})")
        print(t, txt)
        ax.set_title(f"({letter}) {lab} minus Green", loc="left")
        ax.set_xlabel("Cohort")
        ax.set_ylabel("Difference in median ΔN")
        ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, -3))
        ax.legend(frameon=False, loc="lower left")
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out / f"jasist_figure_B11_domain_differences.{ext}")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--analisis", type=Path, required=True)
    p.add_argument("--quiebres", type=Path, required=True)
    p.add_argument("--salida", type=Path, default=Path("figuras"))
    a = p.parse_args()
    a.salida.mkdir(parents=True, exist_ok=True)
    style()
    figure5(a.analisis, a.quiebres, a.salida)
    figure6(a.analisis, a.salida)
    figureB11(a.analisis, a.salida)
    print("saved in", a.salida)


if __name__ == "__main__":
    main()
