"""Draws Figures 1 (pipeline) and 2 (filing and grant clocks) of the JASIST manuscript.
Counts are typed from Table 2 and Appendix Table C4."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Patch
OUT = Path(__file__).resolve().parent
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight"})

# Figure 1: pipeline
fig, ax = plt.subplots(figsize=(7.2, 7.0)); ax.set_xlim(0, 100); ax.set_ylim(20, 100); ax.axis('off')
C = {'data': '#E8EEF6', 'proc': '#F4F4F4', 'A': '#E6F2EA', 'B': '#F3EBF7'}
def box(x, y, w, h, title, body, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=1", fc=col, ec='#4D4D4D', lw=0.7))
    ax.text(x + 1.2, y + h - 1.0, title, ha='left', va='top', fontsize=8, fontweight='bold')
    ax.text(x + 1.2, y + h - 4.3, body, ha='left', va='top', fontsize=7, linespacing=1.25)
def arr(x1, y1, x2, y2):
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle='-|>', lw=0.8, color='#4D4D4D', mutation_scale=8))
def exc(x, y, w, h, text):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.2,rounding_size=0.8", fc='white', ec='#9A9A9A', lw=0.6, ls='--'))
    ax.text(x + 1, y + h / 2, text, ha='left', va='center', fontsize=7, color='#555555', linespacing=1.2)
X, W = 2, 64
box(X, 88, W, 11.5, "[0a] USPTO granted patents (PatentsView)", "Abstract, filing and grant dates, IPC symbols.\nDomains by IPC: Green (WIPO Green Inventory),\nBiotechnology, KET (six categories)", C['data'])
box(X, 74, W, 11.5, "[0b, 01, 02] Embeddings and comparison stocks", "PatentSBERTa abstracts (768 dimensions); utility patents\nGreen 923,259 | Biotech 288,062 | KET 1,171,409\nFamily links attempted (01): no groups formed", C['proc'])
exc(70, 75.5, 28, 8.5, "Excluded: plant, reissue,\nSIR and other non-utility\ndocuments")
box(X, 54, W, 17, "[02] Bidirectional novelty under two clocks", "5-year windows back and forward at exact dates;\n200 candidates per year, k = 50, 5 replicates;\ncandidates with cosine ≥ 0.95 excluded (0.90 in 04)\nFiling clock, cohorts 1985-2013:\n   433,696 | 178,519 | 650,016 = 1,262,231\nGrant clock, cohorts 1985-2020:\n   633,044 | 219,180 | 854,436 = 1,706,660", C['proc'])
exc(70, 58, 28, 9, "Excluded: cohorts whose\nwindows are not fully inside\nthe stock or hold < 200\ncandidates in a year")
arr(X + W / 2, 88, X + W / 2, 85.8); arr(X + W / 2, 74, X + W / 2, 71.3); arr(X + W, 79.7, 70, 79.7); arr(X + W, 62.5, 70, 62.5)
box(2, 29, 47, 21, "[03] A. Clocks and dynamics", "Same pairs under both clocks:\n431,704 | 177,374 | 648,224 = 1,257,302\n• Rank agreement, sign changes, top decile\n• Grant-lag mechanism\n• Cohort median, mean, fixed tails\n• Bai-Perron breaks, AR(1) bootstrap\n• GATT/URAA and AIA filing rushes\n• Target × Post interactions (2001, 2008)", C['A'])
box(51, 29, 47, 21, "[03, 04] B. Composition and robustness", "KET categories: fractional counts\n• Category series and breaks\n• Fixed-composition aggregate\n• Shift-share between regimes\nRobustness\n• Near-duplicate threshold 0.90 [04]\n• Trimming 0.20; no GATT rush\n• Median vs winsorized mean", C['B'])
arr(34, 54, 25.5, 50.3); arr(34, 54, 74.5, 50.3)
ax.text(2, 26, "Counts: Green | Biotechnology | KET (patent-domain pairs). Numbers in brackets name\nthe scripts (Appendix Table C1). Step 08 draws the figures from saved outputs.", fontsize=7, color='#555555', va='top')
fig.savefig(OUT / "jasist_figure_1_pipeline.png"); plt.close(fig)

# Figure 2: clocks and windows
fig, ax = plt.subplots(figsize=(7.2, 4.0))
FIL, GRA, PRE = '#3B6FB6', '#C0622B', '#B8CCE8'
rows = [("Comparison stock (filing dates)", 1976, 2018, PRE, "1976-2018", '#1a1a1a'),
        ("Filing clock: cohorts scored", 1985, 2013, FIL, "1985-2013", 'white'),
        ("Grant clock: cohorts scored", 1985, 2020, GRA, "1985-2020", 'white')]
n = len(rows) + 2
for i, (lab, a, b, c, t, tc) in enumerate(rows):
    y = n - 1 - i; ax.barh(y, b - a + 1, left=a, height=0.55, color=c); ax.text(a + 0.4, y, t, va='center', fontsize=7, color=tc)
y = 1; ax.barh(y, 5, left=1998, height=0.55, color=PRE); ax.barh(y, 5, left=2003, height=0.55, color='#6E95CC')
ax.text(1998.3, y, "back", va='center', fontsize=7); ax.text(2003.3, y, "forward", va='center', fontsize=7, color='white')
y = 0; ax.barh(y, 5, left=2001, height=0.55, color='#E8B896'); ax.barh(y, 5, left=2006, height=0.55, color=GRA)
ax.text(2001.3, y, "back", va='center', fontsize=7); ax.text(2006.3, y, "forward", va='center', fontsize=7, color='white')
ax.set_yticks(range(n - 1, -1, -1)); ax.set_yticklabels([r[0] for r in rows] + ["Example filed 2003: filing clock", "Example granted 2006: grant clock"])
for xv, lab in [(1995.44, "GATT/URAA"), (2013.21, "AIA")]:
    ax.plot([xv, xv], [-0.5, n - 0.3], color='#555555', ls='--', lw=0.8); ax.text(xv + 0.3, n - 0.35, lab, va='bottom', fontsize=7, color='#555555')
ax.set_xlim(1975, 2024); ax.set_ylim(-0.6, n); ax.set_xlabel("Calendar year")
ax.tick_params(axis='y', length=0); ax.spines['left'].set_visible(False)
fig.savefig(OUT / "jasist_figure_2_clocks.png"); plt.close(fig)
