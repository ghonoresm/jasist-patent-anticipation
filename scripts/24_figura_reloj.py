#!/usr/bin/env python3
"""
24_figura_reloj.py

Figure 3 of the JASIST manuscript (December 2026 revision): how the change of
clock moves backward novelty, forward novelty and anticipation (Delta N) on
the pairs scored under both clocks, filing cohorts 1985-2013.

  (a) Distribution of the clock shift of each score, standardized by the
      cross-sectional standard deviation of the filing-clock score.
  (b) Gap between filing-clock and grant-clock Delta N by grant lag
      (boxes: interquartile range; whiskers: 5th to 95th percentiles).
  (c) Share of the filing-clock top decile kept under the grant clock, by
      grant lag, for Delta N and backward novelty.
  (d) Spearman correlation between clocks by filing cohort.
  (e) Mean grant-clock percentile by filing-clock decile, with the
      interquartile range of the grant-clock percentile.
  (f) Share of pairs whose Delta N changes sign, by grant lag.

Usage:
  python 24_figura_reloj.py --base <run>/patentes_cuatro_metricas.csv --salida figuras

Methods:
 1. Patent-domain pairs of the base run (5-year windows, k = 50) with scores
    under both clocks and filing cohorts 1985-2013 (1,257,302 pairs).
 2. Every score is centered within domain and filing cohort; clock shifts are
    filing minus grant, divided by the standard deviation of the centered
    filing-clock score of the same domain.
 3. Top deciles and percentiles are defined within domain and filing cohort,
    ties at the 90th percentile included, as in Table 3.
 4. Grant lag is grant date minus filing date in years, in the bins of the
    previous Figure 3; shares pool the three domains only where stated.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DOM = [("green", "Green", "#2e7d32"), ("biotech", "Biotechnology", "#7b3f99"), ("ket", "KET", "#c27c0e")]
BINS = [-np.inf, 1, 2, 3, 4, 5, 6, 8, np.inf]
BLAB = ["<1", "1-2", "2-3", "3-4", "4-5", "5-6", "6-8", ">8"]
C_D, C_B, C_F = "#b5482a", "#1f4e79", "#6f8fb0"


def style():
    plt.rcParams.update({"font.family": "serif",
                         "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                         "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 600, "savefig.bbox": "tight", "pdf.fonttype": 42})


def load(path):
    cols = ["domain", "filing_date", "granted_date", "backward_novelty_5y_filing", "backward_novelty_5y_granted",
            "forward_novelty_5y_filing", "forward_novelty_5y_granted",
            "delta_backward_minus_forward_filing", "delta_backward_minus_forward_granted"]
    x = pd.read_csv(path, usecols=cols, encoding="utf-8-sig", dtype={"domain": "category"})
    x.columns = ["domain", "fd", "gd", "bf", "bg", "af", "ag", "df", "dg"]
    x["year"] = x.fd.str[:4].astype("int16")
    x = x[x.year.between(1985, 2013)].dropna(subset=["bf", "bg", "af", "ag", "df", "dg"]).copy()
    x["lag"] = (pd.to_datetime(x.gd) - pd.to_datetime(x.fd)).dt.days / 365.25
    x["bin"] = pd.cut(x.lag, BINS, labels=BLAB)
    g = x.groupby(["domain", "year"], observed=True)
    for c in ["bf", "bg", "af", "ag", "df", "dg"]:
        x[c + "_c"] = x[c] - g[c].transform("mean")
        x[c + "_p"] = g[c].rank(pct=True)
        x[c + "_t"] = x[c] >= g[c].transform(lambda z: z.quantile(0.9))
    return x


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--base", type=Path, required=True)
    p.add_argument("--salida", type=Path, default=Path("figuras"))
    a = p.parse_args()
    a.salida.mkdir(parents=True, exist_ok=True)
    style()
    x = load(a.base)
    print("pairs", len(x))
    stats = []

    fig, axes = plt.subplots(2, 3, figsize=(7.2, 5.0), gridspec_kw=dict(wspace=0.38, hspace=0.62))

    # (a) standardized clock shift
    ax = axes[0, 0]
    edges = np.linspace(-2.5, 2.5, 101)
    mid = (edges[1:] + edges[:-1]) / 2
    for (f, gcol, lab, col, ls) in [("bf", "bg", "Backward", C_B, "-"), ("af", "ag", "Forward", C_F, (0, (4, 2))),
                                    ("df", "dg", "ΔN", C_D, "-")]:
        z = []
        for d, _, _ in DOM:
            s = x[x.domain == d]
            z.append(((s[f + "_c"] - s[gcol + "_c"]) / s[f + "_c"].std()).values)
        z = np.concatenate(z)
        h, _ = np.histogram(z, bins=edges, density=True)
        ax.plot(mid, h, color=col, ls=ls, lw=1.1, label=f"{lab} (SD {z.std():.2f})")
        stats.append(("a_sd_" + lab, z.std()))
    ax.set_xlabel("Clock shift / SD of filing-clock score")
    ax.set_ylabel("Density")
    ax.set_title("(a) Size of the clock shift", loc="left")
    ax.legend(frameon=False, loc="upper right", handlelength=1.6, borderaxespad=0.0)
    ax.set_ylim(0, 5.2)

    # (b) gap by grant lag, boxes
    ax = axes[0, 1]
    w = 0.25
    for k, (d, lab, col) in enumerate(DOM):
        s = x[x.domain == d]
        bx = []
        for i, b in enumerate(BLAB):
            v = (s.df - s.dg)[s.bin == b].values
            q = np.percentile(v, [5, 25, 50, 75, 95])
            bx.append(dict(med=q[2], q1=q[1], q3=q[3], whislo=q[0], whishi=q[4], fliers=[], label=b))
            stats.append((f"b_median_{d}_{b}", q[2]))
        pos = np.arange(len(BLAB)) + (k - 1) * w
        ax.bxp(bx, positions=pos, widths=w * 0.85, showfliers=False, patch_artist=True,
               boxprops=dict(facecolor=col, alpha=0.55, lw=0.4, edgecolor=col),
               medianprops=dict(color="black", lw=0.7), whiskerprops=dict(color=col, lw=0.6),
               capprops=dict(color=col, lw=0.6), manage_ticks=False)
    ax.axhline(0, color="#777777", lw=0.5, ls=(0, (3, 2)))
    for d, lab, col in DOM:
        ax.bar([0], [0], color=col, alpha=0.55, label=lab)
    ax.legend(frameon=False, loc="upper left", handlelength=1.0, borderaxespad=0.0)
    ax.set_ylim(-0.03, 0.05)
    ax.set_xticks(range(len(BLAB)), BLAB)
    ax.set_xlabel("Grant lag (years)")
    ax.set_ylabel("ΔN filing − ΔN grant")
    ax.set_title("(b) Gap grows with the lag", loc="left")

    # (c) retention by lag
    ax = axes[0, 2]
    for d, lab, col in DOM:
        s = x[x.domain == d]
        for f, gcol, ls, mk in [("df", "dg", "-", "o"), ("bf", "bg", (0, (3, 2)), "s")]:
            r = s[s[f + "_t"]].groupby("bin", observed=True)[gcol + "_t"].mean() * 100
            ax.plot(range(len(BLAB)), r.reindex(BLAB).values, color=col, ls=ls, marker=mk, ms=2.5, lw=0.9)
            stats += [(f"c_ret_{f}_{d}_{b}", v) for b, v in r.items()]
    ax.set_xticks(range(len(BLAB)), BLAB)
    ax.set_xlabel("Grant lag (years)")
    ax.set_ylabel("Top decile kept under grant clock (%)")
    ax.set_ylim(0, 100)
    ax.set_title("(c) Who stays in the top decile", loc="left")
    ax.plot([], [], color="#444444", ls="-", marker="o", ms=2.5, lw=0.9, label="ΔN")
    ax.plot([], [], color="#444444", ls=(0, (3, 2)), marker="s", ms=2.5, lw=0.9, label="Backward")
    ax.legend(frameon=False, loc="lower left")

    # (d) Spearman by cohort
    ax = axes[1, 0]
    for d, lab, col in DOM:
        s = x[x.domain == d]
        rd = s.groupby("year")[["df_p", "dg_p"]].corr().xs("df_p", level=1)["dg_p"]
        rb = s.groupby("year")[["bf_p", "bg_p"]].corr().xs("bf_p", level=1)["bg_p"]
        ax.plot(rd.index, rd.values, color=col, lw=1.0, label=lab)
        ax.plot(rb.index, rb.values, color=col, lw=0.9, ls=(0, (3, 2)))
        stats += [(f"d_rho_delta_{d}_min", rd.min()), (f"d_rho_delta_{d}_max", rd.max()),
                  (f"d_rho_back_{d}_min", rb.min())]
    ax.set_xlabel("Filing cohort")
    ax.set_ylabel("Spearman, filing vs grant clock")
    ax.set_ylim(0.3, 1.02)
    ax.set_title("(d) Stable components, unstable ΔN", loc="left")
    ax.legend(frameon=False, loc="lower left")

    # (e) percentile mapping
    ax = axes[1, 1]
    for f, gcol, lab, col in [("bf", "bg", "Backward", C_B), ("df", "dg", "ΔN", C_D)]:
        dec = np.minimum((x[f + "_p"] * 10).apply(np.ceil), 10).astype(int)
        grp = x.groupby(dec)[gcol + "_p"]
        m, q1, q3 = grp.mean() * 100, grp.quantile(0.25) * 100, grp.quantile(0.75) * 100
        ax.fill_between(m.index, q1, q3, color=col, alpha=0.18, lw=0)
        ax.plot(m.index, m.values, color=col, marker="o", ms=2.5, lw=1.0, label=lab)
        stats += [(f"e_mean_{f}_dec{k}", v) for k, v in m.items()]
    ax.plot([1, 10], [5, 95], color="#999999", lw=0.5, ls=(0, (3, 2)))
    ax.set_xticks(range(1, 11))
    ax.set_xlabel("Filing-clock decile")
    ax.set_ylabel("Grant-clock percentile")
    ax.set_title("(e) Where filing deciles land", loc="left")
    ax.legend(frameon=False, loc="upper left")

    # (f) sign change by lag
    ax = axes[1, 2]
    for d, lab, col in DOM:
        s = x[x.domain == d]
        r = ((s.df * s.dg) < 0).groupby(s.bin, observed=True).mean() * 100
        ax.plot(range(len(BLAB)), r.reindex(BLAB).values, color=col, marker="o", ms=2.5, lw=1.0, label=lab)
        stats += [(f"f_flip_{d}_{b}", v) for b, v in r.items()]
    ax.set_xticks(range(len(BLAB)), BLAB)
    ax.set_xlabel("Grant lag (years)")
    ax.set_ylabel("ΔN changes sign (%)")
    ax.set_ylim(0, None)
    ax.set_title("(f) Sign changes", loc="left")

    for ext in ("png", "pdf", "svg"):
        fig.savefig(a.salida / f"jasist_figure_3_clock.{ext}")
    plt.close(fig)
    pd.DataFrame(stats, columns=["statistic", "value"]).to_csv(a.salida / "figura3_valores.csv", index=False)
    n = x.groupby("bin", observed=True).size()
    n.to_csv(a.salida / "figura3_n_por_rezago.csv")
    print(n)


if __name__ == "__main__":
    main()
