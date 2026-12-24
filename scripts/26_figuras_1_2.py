#!/usr/bin/env python3
"""
26_figuras_1_2.py

Figures 1 and 2 of the JASIST manuscript (December 2026 revision), in the
style of Figures 3 to 6.

  Figure 1  (a) Schematic of the measurement: a focal patent, the
            candidates drawn from its backward and forward windows, the
            near-duplicates removed and the k nearest neighbors kept in each
            direction, with the definitions of backward novelty, forward
            novelty and anticipation. (b) Patent-domain pairs scored under the
            filing clock, the grant clock and both, with areas proportional
            to the counts of Table 2.
  Figure 2  Filing and grant dates of four Green patents relative to a focal
            Green patent, and the window each falls in under each clock.

Usage:
  python 26_figuras_1_2.py --salida figuras

Methods:
 1. Panel 1a is a two-dimensional illustration with fixed, invented
    positions; it shows the rule, not data. Scores are computed in the
    768-dimensional PatentSBERTa space (steps 0b and 02).
 2. Panel 1b uses the counts of Table 2: 1,262,231 filing-clock pairs
    (cohorts 1985-2013), 1,706,660 grant-clock pairs (cohorts 1985-2020) and
    1,257,302 pairs scored under both. Circle areas are proportional to the
    counts and the overlap area to the matched pairs.
 3. Figure 2 places each patent by the difference, in years of 365.25 days,
    between its filing (grant) date and the filing (grant) date of the focal
    patent, using the dates of the base run (PatentsView).
"""
import argparse
from datetime import date
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon
from scipy.optimize import brentq

C_B, C_F, C_D, GREY = "#1f4e79", "#c27c0e", "#b5482a", "#9a9a9a"
DOM = [("Green", 431704), ("Biotechnology", 177374), ("KET", 648224)]


def style():
    plt.rcParams.update({"font.family": "serif",
                         "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
                         "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 600, "savefig.bbox": "tight", "pdf.fonttype": 42})


def lens(r1, r2, d):
    if d >= r1 + r2:
        return 0.0
    if d <= abs(r1 - r2):
        return np.pi * min(r1, r2) ** 2
    a = r1 ** 2 * np.arccos((d ** 2 + r1 ** 2 - r2 ** 2) / (2 * d * r1))
    b = r2 ** 2 * np.arccos((d ** 2 + r2 ** 2 - r1 ** 2) / (2 * d * r2))
    c = 0.5 * np.sqrt((-d + r1 + r2) * (d + r1 - r2) * (d - r1 + r2) * (d + r1 + r2))
    return a + b - c


def figure1(out):
    fig = plt.figure(figsize=(7.2, 3.5))
    ax = fig.add_axes([0.0, 0.0, 0.5, 0.92])
    rng = np.random.default_rng(7)
    ax.set_xlim(-1.25, 1.25); ax.set_ylim(-1.32, 1.08); ax.set_aspect("equal"); ax.axis("off")
    ax.plot([0, 0], [-1.0, 1.0], color="#cccccc", lw=0.6, ls=(0, (3, 2)))
    ax.text(-0.62, 0.98, "Backward window\nfiled 5 years before", ha="center", va="top", fontsize=7, color=C_B)
    ax.text(0.62, 0.98, "Forward window\nfiled 5 years after", ha="center", va="top", fontsize=7, color=C_F)
    for side, col, rmean in [(-1, C_B, 0.52), (1, C_F, 0.36)]:
        ang = rng.uniform(np.pi / 2 + 0.2, 3 * np.pi / 2 - 0.2, 70)
        if side == 1:
            ang = ang - np.pi
        rad = rng.uniform(0.62, 0.95, 70)
        ax.scatter(rad * np.cos(ang), rad * np.sin(ang), s=4, color=GREY, alpha=0.5, lw=0)
        ang = rng.uniform(np.pi / 2 + 0.25, 3 * np.pi / 2 - 0.25, 18) - (np.pi if side == 1 else 0)
        rad = np.clip(rng.normal(rmean, 0.07, 18), 0.16, 0.6)
        ax.scatter(rad * np.cos(ang), rad * np.sin(ang), s=14, color=col, lw=0, zorder=3)
        th = np.linspace(np.pi / 2, 3 * np.pi / 2, 100) - (np.pi if side == 1 else 0)
        ax.plot(rmean * np.cos(th), rmean * np.sin(th), color=col, lw=0.9, ls=(0, (4, 2)))
        a2 = np.array([np.pi * 0.95, np.pi * 1.1]) - (np.pi if side == 1 else 0)
        ax.scatter(0.1 * np.cos(a2), 0.1 * np.sin(a2), marker="x", s=12, color="#555555", lw=0.8, zorder=4)
    ax.scatter([0], [0], marker="*", s=90, color="black", zorder=5)
    ax.annotate("Focal patent", (0, 0), xytext=(0.12, -0.72), fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.5, color="#555555"))
    ax.annotate("near-duplicates\n(cosine ≥ 0.95) removed", (-0.1, -0.02), xytext=(-1.2, -0.78), fontsize=6.5,
                arrowprops=dict(arrowstyle="-", lw=0.5, color="#555555"))
    ax.annotate("mean distance of the\nk = 50 nearest neighbors", (0.52 * np.cos(2.5), 0.52 * np.sin(2.5)), xytext=(-1.22, 0.6), fontsize=6.5,
                arrowprops=dict(arrowstyle="-", lw=0.5, color="#555555"))
    ax.text(0, -1.06, "N$^{back}$ = 1 − mean cos(backward neighbors)     N$^{fwd}$ = 1 − mean cos(forward neighbors)\n"
            "ΔN = N$^{back}$ − N$^{fwd}$ > 0 when later patents are closer than earlier ones",
            ha="center", va="top", fontsize=6.8)
    ax.text(-1.25, 1.08, "(a) Measuring anticipation", fontsize=8.5, va="bottom")
    ax.scatter([], [], s=4, color=GREY, label="Candidates (200 per year)")
    ax.scatter([], [], s=14, color=C_B, label="Backward neighbors")
    ax.scatter([], [], s=14, color=C_F, label="Forward neighbors")

    bx = fig.add_axes([0.53, 0.0, 0.47, 0.92])
    bx.axis("off"); bx.set_aspect("equal")
    nf, ng, nb = 1262231, 1706660, 1257302
    s = 1 / np.sqrt(ng / np.pi)
    rf, rg = np.sqrt(nf / np.pi) * s, np.sqrt(ng / np.pi) * s
    dist = brentq(lambda d: lens(rf, rg, d) - nb * s ** 2, rg - rf + 1e-9, rf + rg - 1e-9)
    cg, cf = (0.0, 0.0), (-dist, 0.0)
    bx.add_patch(Circle(cg, rg, color=C_F, alpha=0.35, lw=0))
    bx.add_patch(Circle(cf, rf, color=C_B, alpha=0.9, lw=0))
    bx.set_xlim(-2.05, 1.75); bx.set_ylim(-1.3, 1.08)
    x0 = cf[0]
    bx.text(x0, 0.42, "Both clocks", ha="center", color="white", fontsize=7.5)
    bx.text(x0, 0.2, "1,257,302 pairs", ha="center", color="white", fontsize=9, fontweight="bold")
    for i, (lab, n) in enumerate(DOM):
        bx.text(x0 - 0.6, -0.08 - 0.17 * i, lab, color="white", fontsize=7)
        bx.text(x0 + 0.62, -0.08 - 0.17 * i, f"{n:,}", color="white", fontsize=7, ha="right")
    bx.text(-2.05, 0.75, "Filing clock\ncohorts 1985–2013\n1,262,231 pairs", fontsize=7, color=C_B, va="center")
    bx.text(-2.05, -0.72, "Filing only: 4,929\n(0.4%, too few to show)", fontsize=6.5, color=C_B, va="center")
    bx.text(1.12, 0.75, "Grant clock\ncohorts 1985–2020\n1,706,660 pairs", fontsize=7, color="#8a5a08", va="center")
    bx.text(1.12, -0.6, "Grant only:\n449,358", fontsize=7, color="#8a5a08", va="center")
    bx.text(-2.05, 1.08, "(b) Pairs scored under each clock", fontsize=8.5, va="bottom")
    bx.text(-0.15, -1.18, "Areas proportional to patent-domain pairs", ha="center", fontsize=6.3, color="#666666")
    fig.legend(*ax.get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(0.0, -0.12), ncol=3, frameon=False)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out / f"jasist_figure_1_measure.{ext}")
    plt.close(fig)
    return dist


def yrs(a, b):
    return (date(*a) - date(*b)).days / 365.25


def figure2(out):
    F, G = (2002, 2, 20), (2007, 2, 20)
    pts = [("A", "US 7,577,597", (1999, 9, 9), (2009, 8, 18), C_D), ("B", "US 6,781,255", (2003, 8, 18), (2004, 8, 24), C_D),
           ("C", "US 6,780,444", (1999, 8, 23), (2004, 8, 24), C_B), ("D", "US 7,580,859", (2004, 8, 23), (2009, 8, 25), C_B)]
    fig = plt.figure(figsize=(7.2, 3.9))
    ax = fig.add_axes([0.08, 0.14, 0.52, 0.8])
    L = 5
    lag = yrs(G, F)
    ax.add_patch(Polygon([[-L, 0], [0, 0], [0, L], [-L, L]], color="#f6dcc8", lw=0))
    ax.add_patch(Polygon([[0, -L], [L, -L], [L, 0], [0, 0]], color="#f6dcc8", lw=0))
    ax.add_patch(Polygon([[-L, -L], [0, -L], [0, 0], [-L, 0]], color="#dbe6f1", lw=0))
    ax.add_patch(Polygon([[0, 0], [L, 0], [L, L], [0, L]], color="#dbe6f1", lw=0))
    ax.add_patch(Polygon([[0, -L], [L, -L], [L, L - lag]], facecolor="#eeeeee", edgecolor="#999999", hatch="////", lw=0.4))
    ax.text(3.75, -3.95, "grant before filing\n(impossible)", rotation=45, fontsize=6.3, color="#555555", ha="center", va="center",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax.axhline(0, color="#555555", lw=0.6); ax.axvline(0, color="#555555", lw=0.6)
    q = dict(fontsize=7, ha="center", va="center")
    ax.text(-2.5, 4.3, "Filed earlier, granted later\nbackward → forward", color=C_D, **q)
    ax.text(2.5, -0.9, "Filed later, granted earlier\nforward → backward", color=C_D, **q)
    ax.text(-2.5, -4.3, "Filed and granted earlier\nbackward in both", color=C_B, **q)
    ax.text(2.5, 4.3, "Filed and granted later\nforward in both", color=C_B, **q)
    for lab, _, f, g, col in pts:
        x, y = yrs(f, F), yrs(g, G)
        ax.scatter(x, y, s=90, color=col, zorder=4)
        ax.text(x, y, lab, color="white", fontsize=7, ha="center", va="center", fontweight="bold", zorder=5)
    ax.scatter(0, 0, marker="D", s=40, color="black", zorder=6)
    ax.set_xlim(-L, L); ax.set_ylim(-L, L)
    ax.set_xticks([-5, -3, -1, 0, 1, 3, 5]); ax.set_yticks([-5, -3, -1, 0, 1, 3, 5])
    ax.set_xlabel("Filing date relative to the focal patent (years)\n← backward window | forward window →  (filing clock)")
    ax.set_ylabel("Grant date relative to the focal patent (years)\n← backward window | forward window →  (grant clock)")
    tx = fig.add_axes([0.64, 0.14, 0.36, 0.8]); tx.axis("off"); tx.set_xlim(0, 1); tx.set_ylim(0, 1)
    tx.scatter(0.03, 0.95, marker="D", s=30, color="black")
    tx.text(0.09, 0.95, "Focal Green patent US 7,178,295", va="center", fontsize=7.5, fontweight="bold")
    tx.text(0.09, 0.89, "filed 20 Feb 2002, granted 20 Feb 2007", va="center", fontsize=7)
    y = 0.78
    for head, group, col in [("Window changes with the clock", pts[:2], C_D), ("Window does not change", pts[2:], C_B)]:
        tx.text(0.0, y, head, fontsize=7.5, color=col, fontweight="bold"); y -= 0.08
        for lab, pn, f, g, c in group:
            tx.scatter(0.03, y, s=60, color=c); tx.text(0.03, y, lab, color="white", fontsize=6.5, ha="center", va="center", fontweight="bold")
            tx.text(0.09, y, pn, va="center", fontsize=7.5)
            tx.text(0.09, y - 0.055, f"filed {date(*f):%d %b %Y}, granted {date(*g):%d %b %Y}", va="center", fontsize=6.8)
            y -= 0.14
        y -= 0.02
    for ext in ("png", "pdf", "svg"):
        fig.savefig(out / f"jasist_figure_2_quadrants.{ext}")
    plt.close(fig)
    return [(p[0], round(yrs(p[2], F), 2), round(yrs(p[3], G), 2)) for p in pts]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--salida", type=Path, default=Path("figuras"))
    a = p.parse_args()
    a.salida.mkdir(parents=True, exist_ok=True)
    style()
    print("center distance", figure1(a.salida))
    print("points", figure2(a.salida))


if __name__ == "__main__":
    main()
