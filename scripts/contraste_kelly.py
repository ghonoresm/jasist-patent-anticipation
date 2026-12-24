"""Contrast between anticipation (ΔN) and a Kelly-type ratio computed on the same neighbors (Appendix Table B3).

The Kelly et al. (2021) index is the ratio of forward to backward similarity. Here it is computed with the same
PatentSBERTa similarities and k = 50 neighbors as ΔN: KR = log(forward similarity / backward similarity),
where similarity = 1 - novelty. It is not the original TF-BIDF index over all patents in each window.
Usage: python contraste_kelly.py --filing <patentes_pareadas_filing_todos_k50.csv> --granted <patentes_pareadas_granted_todos_k50.csv> --salida contraste_kelly.csv
"""
import argparse
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--filing", required=True); ap.add_argument("--granted", required=True)
ap.add_argument("--salida", default="contraste_kelly.csv"); ap.add_argument("--desde", type=int, default=1985); ap.add_argument("--hasta", type=int, default=2013)
a = ap.parse_args()
cols = ["patent_id", "domain", "backward_novelty_5y", "forward_novelty_5y", "delta_backward_minus_forward", "doc_type"]
f = pd.read_csv(a.filing, usecols=cols + ["filing_date"], dtype={"patent_id": str}, encoding="utf-8-sig")
g = pd.read_csv(a.granted, usecols=cols, dtype={"patent_id": str}, encoding="utf-8-sig")
f, g = f[f.doc_type == "utility"], g[g.doc_type == "utility"]
f["fy"] = pd.to_datetime(f.filing_date).dt.year
c = f.merge(g, on=["patent_id", "domain"], suffixes=("_f", "_g"))
c = c[c.fy.between(a.desde, a.hasta)]
for s in ("f", "g"):
    c[f"kr_{s}"] = np.log((1 - c[f"forward_novelty_5y_{s}"]) / (1 - c[f"backward_novelty_5y_{s}"]))
    c[f"d_{s}"] = c[f"delta_backward_minus_forward_{s}"]
rows = []
for dom, x in c.groupby("domain"):
    x = x.copy()
    for v in ("d_f", "kr_f", "d_g", "kr_g"):
        x[v + "c"] = x[v] - x.groupby("fy")[v].transform("mean")
    def top(v):
        return x[v] >= x.groupby("fy")[v].transform(lambda s: s.quantile(0.9))
    tdf, tkf, tdg, tkg = top("d_fc"), top("kr_fc"), top("d_gc"), top("kr_gc")
    rows.append(dict(domain=dom, n=len(x),
                     rho_delta_kelly=x.d_fc.corr(x.kr_fc, method="spearman"),
                     top10_delta_in_kelly=100 * (tdf & tkf).sum() / tdf.sum(),
                     rho_backward_delta=x.backward_novelty_5y_f.corr(x.d_f, method="spearman"),
                     rho_backward_kelly=x.backward_novelty_5y_f.corr(x.kr_f, method="spearman"),
                     rho_clock_delta=x.d_fc.corr(x.d_gc, method="spearman"),
                     rho_clock_kelly=x.kr_fc.corr(x.kr_gc, method="spearman"),
                     top10_retained_delta=100 * (tdf & tdg).sum() / tdf.sum(),
                     top10_retained_kelly=100 * (tkf & tkg).sum() / tkf.sum(),
                     sign_flip_kelly=100 * ((x.kr_f * x.kr_g) < 0).mean()))
pd.DataFrame(rows).to_csv(a.salida, index=False)
print(pd.DataFrame(rows).round(3).to_string(index=False))
