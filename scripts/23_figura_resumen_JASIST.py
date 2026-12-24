#!/usr/bin/env python3
"""
23_figura_resumen_JASIST.py

One-page summary figure-table for JASIST (option A, in the style of Teixeira,
Vieira & Abreu, 2017, Table 1): anticipation under the filing and grant
clocks, by domain and KET category, filing cohorts 1985-2013.

Inputs (outputs of step 03, folder analisis_v6):
    comparacion_relojes.csv
    cohortes_estadisticos.csv
    bai_perron_resumen.csv
    ket_bai_perron_resumen.csv
    ket_series_por_categoria.csv
    relojes_pareados.csv (jasist.py: clock comparisons by domain and by KET
    category, with forward novelty)

Usage:
    python 23_figura_resumen_JASIST.py --in <path to analisis_v6> --relojes relojes_pareados.csv --out jasist_figure_B10_overview.png

Methods:
 1. Domain rows take pairs, Spearman correlations between clocks and
    top-decile retention from comparacion_relojes.csv (common filing
    cohorts 1985-2013).
 2. Break years are Bai-Perron breaks in the cohort median of Delta N
    (trimming 0.15, main sample, reported when the bootstrap UDmax p < 0.05).
 3. Sparklines plot cohort medians of Delta N under the filing clock (solid)
    and grant clock (dotted), and mean backward novelty by filing cohort.
 4. KET category cohorts with fewer than 30 patents are not drawn.
 5. The last column is the mean grant lag by filing cohort (domains) or the
    fractional share of each category in KET (categories).
"""
import argparse
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Y0, Y1 = 1985, 2013
MIN_N = 30
BLUE, GREY, RED = "#1f4e79", "#6b6b6b", "#c0392b"
GREEN_C, PURPLE_C = "#2e7d32", "#7b5ea7"

CATS = ["Advanced Manufacturing Technologies", "Advanced materials",
        "Industrial biotechnology", "Micro- and nanoelectronics",
        "Nanotechnology", "Photonics"]
SHORT = {"Advanced Manufacturing Technologies": "Adv. manufacturing",
         "Advanced materials": "Adv. materials",
         "Industrial biotechnology": "Ind. biotechnology",
         "Micro- and nanoelectronics": "Micro/nanoelectronics",
         "Nanotechnology": "Nanotechnology",
         "Photonics": "Photonics"}
DOM = {"green": "Green", "biotech": "Biotechnology", "ket": "KET, all"}


def read(folder, name):
    return pd.read_csv(Path(folder) / name, encoding="utf-8-sig")


def series(df, col, mask_small=False):
    d = df[(df.cohort >= Y0) & (df.cohort <= Y1)].sort_values("cohort")
    v = d[col].values.astype(float).copy()
    if mask_small:
        v[d.n.values < MIN_N] = np.nan
    return d.cohort.values, v


def break_list(s):
    return [] if not isinstance(s, str) else [int(v) for v in s.split("|")]


def break_text(s, p):
    if isinstance(s, str):
        return s.replace("|", ",")
    return "none" if p >= 0.05 else "undated"


def build_rows(folder, relojes):
    cr = read(folder, "comparacion_relojes.csv")
    rp = pd.read_csv(relojes, encoding="utf-8-sig").set_index("domain")
    co = read(folder, "cohortes_estadisticos.csv")
    bp = read(folder, "bai_perron_resumen.csv")
    kb = read(folder, "ket_bai_perron_resumen.csv")
    kc = read(folder, "ket_series_por_categoria.csv")

    def bp_dom(d, basis):
        r = bp[(bp.domain == d) & (bp.date_basis == basis) & (bp["sample"] == "main")
               & (bp.stat == "median") & (bp.trimming == 0.15)].iloc[0]
        return r.breaks_reported, r.boot_p_UDmax

    def bp_cat(k, basis):
        r = kb[(kb.ket_category == k) & (kb.date_basis == basis) & (kb.stat == "median")].iloc[0]
        return r.breaks_reported, r.boot_p_UDmax

    rows = []
    for d in ["green", "biotech", "ket"]:
        c = cr[cr.domain == d].iloc[0]
        f = co[(co.domain == d) & (co.date_basis == "filing")]
        g = co[(co.domain == d) & (co.date_basis == "granted")]
        bf, pf = bp_dom(d, "filing")
        bg, pg = bp_dom(d, "granted")
        rows.append(dict(
            name=DOM[d], kind="dom", n=f"{int(c.n_common):,}",
            sb=f"{c.spearman_backward:.3f}", sf=f"{rp.loc[d, 'spearman_forward']:.3f}", sd=f"{c.spearman_delta:.3f}",
            tk=f"{c.pct_top10_retained:.1f}",
            bf=break_text(bf, pf), bg=break_text(bg, pg), brf=break_list(bf),
            f=series(f, "median"), g=series(g, "median"),
            nb=series(f, "mean_backward_novelty"), third=series(f, "lag_mean_years")))
    for k in CATS:
        f = kc[(kc.ket_category == k) & (kc.date_basis == "filing")]
        g = kc[(kc.ket_category == k) & (kc.date_basis == "granted")]
        bf, pf = bp_cat(k, "filing")
        bg, pg = bp_cat(k, "granted")
        r = rp.loc[k]
        rows.append(dict(
            name=SHORT[k] + (" †" if k == "Nanotechnology" else ""), kind="cat",
            n=f"{int(r.n_common):,}", sb=f"{r.spearman_backward:.3f}", sf=f"{r.spearman_forward:.3f}",
            sd=f"{r.spearman_delta:.3f}", tk=f"{r.pct_top10_retained:.1f}",
            bf=break_text(bf, pf), bg=break_text(bg, pg), brf=break_list(bf),
            f=series(f, "median", True), g=series(g, "median", True),
            nb=series(f, "mean_backward_novelty", True),
            third=series(f, "share_fractional")))
    return rows


def draw(rows, out):
    plt.rcParams.update({"font.family": "serif",
                         "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                         "mathtext.fontset": "stix", "savefig.bbox": "standard"})
    cols = [("Domain or\nKET category", 1.62, "l"), ("Matched\npairs", 0.66, "r"),
            ("ρ clocks,\n$N^{back}$", 0.62, "r"), ("ρ clocks,\n$N^{fwd}$", 0.62, "r"), ("ρ clocks,\nΔN", 0.58, "r"),
            ("Top decile\nkept (%)", 0.66, "r"), ("Breaks,\nfiling clock", 1.12, "l"),
            ("Breaks,\ngrant clock", 1.12, "l"),
            ("Median ΔN by cohort\n(filing —, grant ···)", 1.25, "s"),
            ("Mean\n$N^{back}$", 0.8, "s"), ("Lag (yr) /\nKET share", 0.8, "s")]

    allD = np.concatenate([np.r_[r["f"][1], r["g"][1]] for r in rows])
    yD = (np.nanmin(allD) * 1.05, np.nanmax(allD) * 1.05)
    allB = np.concatenate([r["nb"][1] for r in rows])
    yB = (np.nanmin(allB) - 0.005, np.nanmax(allB) + 0.005)

    W = sum(c[1] for c in cols)
    nr = len(rows)
    L, R = 0.01, 0.99
    SW = R - L
    top, hh, rh = 0.985, 0.08, 0.093
    xs, x = [], L
    for c in cols:
        xs.append(x)
        x += c[1] / W * SW

    def cw(j):
        return cols[j][1] / W * SW

    fig = plt.figure(figsize=(7.2, 5.6))
    for yy, lw in [(top, 1.0), (top - hh, 0.6), (top - hh - nr * rh, 1.0)]:
        fig.add_artist(plt.Line2D([L, R], [yy, yy], color="k", lw=lw))
    fig.add_artist(plt.Line2D([L, R], [top - hh - 3 * rh] * 2, color="k", lw=0.4, ls=(0, (1, 2))))

    for j, (t, w, a) in enumerate(cols):
        xx = {"l": xs[j] + 0.004, "r": xs[j] + cw(j) - 0.008, "s": xs[j] + cw(j) / 2}[a]
        fig.text(xx, top - hh / 2, t, ha={"l": "left", "r": "right", "s": "center"}[a],
                 va="center", fontsize=7.5, fontweight="bold")

    for i, r in enumerate(rows):
        yc = top - hh - (i + 0.5) * rh
        vals = [r["name"] if r["kind"] == "dom" else "  " + r["name"],
                r["n"], r["sb"], r["sf"], r["sd"], r["tk"], r["bf"], r["bg"]]
        for j, v in enumerate(vals):
            a = cols[j][2]
            fig.text(xs[j] + 0.004 if a == "l" else xs[j] + cw(j) - 0.008, yc, v,
                     ha="left" if a == "l" else "right", va="center", fontsize=8,
                     fontweight="bold" if (j == 0 and r["kind"] == "dom") else "normal")
        pad = 0.014

        def ax_at(j):
            return fig.add_axes([xs[j] + pad / 2, yc - rh * 0.28, cw(j) - pad, rh * 0.62])

        a1 = ax_at(8)
        a1.axhline(0, color="#bbbbbb", lw=0.5)
        a1.plot(*r["f"], color=BLUE, lw=1.0)
        a1.plot(*r["g"], color=BLUE, lw=0.9, ls=(0, (1, 1.2)))
        for b in r["brf"]:
            a1.plot([b, b], [yD[0], yD[0] + 0.25 * (yD[1] - yD[0])], color=RED, lw=0.8)
        a1.set_ylim(*yD)
        a2 = ax_at(9)
        a2.plot(*r["nb"], color=GREY, lw=1.0)
        a2.set_ylim(*yB)
        a3 = ax_at(10)
        a3.plot(*r["third"], color=GREEN_C if r["kind"] == "dom" else PURPLE_C, lw=1.0)
        for aa in (a1, a2, a3):
            aa.set_xlim(Y0 - 0.5, Y1 + 0.5)
            aa.set_xticks([])
            aa.set_yticks([])
            for s in aa.spines.values():
                s.set_visible(False)
        lo, hi = np.nanmin(r["third"][1]), np.nanmax(r["third"][1])
        fmt = "{:.1f}–{:.1f} yr" if r["kind"] == "dom" else "{:.2f}–{:.2f}"
        fig.text(xs[10] + cw(10) / 2, yc - rh * 0.33, fmt.format(lo, hi),
                 ha="center", va="top", fontsize=6.5, color="#444444")

    yb = top - hh - nr * rh - 0.006
    for j in (8, 9, 10):
        fig.text(xs[j] + 0.007, yb, str(Y0), fontsize=6.5, va="top", color="#444444")
        fig.text(xs[j] + cw(j) - 0.007, yb, str(Y1), fontsize=6.5, va="top", ha="right", color="#444444")

    # Title and note go in the caption of the supplementary material (JASIST/Wiley style).
    fig.savefig(out, dpi=600)
    for ext in ('.pdf', '.svg'):
        fig.savefig(str(Path(out).with_suffix(ext)))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="folder", default=str(Path(__file__).parent / "analisis_v6"),
                    help="folder with the step 03 outputs (analisis_v6)")
    ap.add_argument("--out", default="jasist_figure_B10_overview.png")
    ap.add_argument("--relojes", required=True, help="relojes_pareados.csv from step 14c")
    a = ap.parse_args()
    draw(build_rows(a.folder, a.relojes), a.out)
    print("saved", a.out)


if __name__ == "__main__":
    main()
