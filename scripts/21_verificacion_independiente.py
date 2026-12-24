#!/usr/bin/env python3
"""
21_verificacion_independiente.py

Independent recomputation, from patent-level files, of the external and
specification checks added in December 2026 (steps 15 to 20 of the co-author scripts), written
separately from those scripts so that both can be compared.

It produces:
  sens_recalculo.csv            54 clock and vs-baseline comparisons, plus 18
                                for forward novelty (common sample of the
                                five specifications)
  sens_totales.csv              pooled top-decile retention per contrast
  descomposicion_varianza.csv   clock-shift variance decomposition by
                                specification and domain (common sample)
  descomposicion_tabla3.csv     the same decomposition on the Table 3 sample
  quiebres_por_spec.csv         Bai-Perron breaks of filing-cohort medians of
                                Delta N for each specification (own sample)
  rezago_por_spec.csv           grant-lag slope of the filing-grant gap
  externo_arts.csv, externo_kpst.csv, externo_comun.csv
                                agreement with Arts et al. (2021) and the
                                extended KPST data of Kelly et al. (2021)
  externo_comun_pooled.csv      pooled overlaps on the common sample

Inputs (paths as arguments):
  --base   patentes_cuatro_metricas.csv of the main run (5 years, k = 50)
  --w3 --w7 --k10 --k100   patentes_cuatro_metricas.csv of the four runs of
                           02s_ventanas.py (folder JASIST_sens)
  --arts   patent_text_measures.zip (Zenodo 10.5281/zenodo.3515985, v1)
  --kpst   PatentSimilarityImportanceBreakthrough_forPost2022.csv.zip
           (KPSS2017 extended-data repository)
  --paso03 03_comparar_cuatro_metricas_v6.py (its analizar_quiebres is reused)
  --out    output folder

Conventions (same as steps 03, 15 to 19): top deciles are defined within
domain and filing year with ties at the 90th percentile included; retention
divides the intersection by the size of the reference decile; pooled
percentages add numerators and denominators across domains; Spearman
correlations are computed by domain on raw scores and on scores centered by
filing year. Arts pairs need 0 <= cosine <= 1; KPST pairs need the same
filing year and a finite lqsim05.
"""
import argparse
import importlib.util
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

SPEC_WINDOW = {"base": 5, "w3": 3, "w7": 7, "k10": 5, "k100": 5}


def read_run(path, window):
    cols = ["patent_id", "domain", "filing_date", "granted_date",
            f"backward_novelty_{window}y_filing", f"backward_novelty_{window}y_granted",
            f"forward_novelty_{window}y_filing", f"forward_novelty_{window}y_granted",
            "delta_backward_minus_forward_filing", "delta_backward_minus_forward_granted"]
    x = pd.read_csv(path, usecols=cols, encoding="utf-8-sig",
                    dtype={"patent_id": "int64", "domain": "category"})
    x = x.rename(columns={cols[4]: "bf", cols[5]: "bg", cols[6]: "af", cols[7]: "ag",
                          cols[8]: "df", cols[9]: "dg"})
    x["year"] = x.filing_date.str[:4].astype("int16")
    if not (np.allclose(x.bf - x.af, x.df, atol=2e-7) and np.allclose(x.bg - x.ag, x.dg, atol=2e-7)):
        raise ValueError(f"Delta N does not equal backward minus forward novelty in {path}")
    if x.duplicated(["patent_id", "domain"]).any():
        raise ValueError(f"Duplicate keys in {path}")
    x = x[x.year.between(1985, 2013)]
    return x.set_index(["patent_id", "domain"]).sort_index()


def top_decile(v, year):
    return v >= v.groupby(year).transform(lambda z: z.quantile(0.9))


def compare(u, v, year):
    i, j = top_decile(u, year), top_decile(v, year)
    both = int((i & j).sum())
    uc = u - u.groupby(year).transform("mean")
    vc = v - v.groupby(year).transform("mean")
    return dict(rho=spearmanr(u, v)[0], rho_centered=spearmanr(uc, vc)[0],
                n_top_reference=int(i.sum()), n_top_other=int(j.sum()), n_overlap=both,
                retained_pct=100 * both / i.sum(), jaccard=both / int((i | j).sum()),
                pct_sign_flip=100 * ((u * v) < 0).mean())


def pooled(t, keys):
    g = t.groupby(keys).agg(n=("n", "sum"), n_overlap=("n_overlap", "sum"),
                            n_top_reference=("n_top_reference", "sum"))
    g["retained_pct"] = 100 * g.n_overlap / g.n_top_reference
    return g.reset_index()


def decomposition(g, by_domain_too=False):
    key = [g.index.get_level_values("domain"), g.year] if by_domain_too else g.year
    c = {k: g[k] - g[k].groupby(key).transform("mean") for k in ["bf", "af", "df", "bg", "ag", "dg"]}
    B, F, G = c["bf"] - c["bg"], c["af"] - c["ag"], c["df"] - c["dg"]
    return dict(corr_back_forward=np.corrcoef(c["bf"], c["af"])[0, 1],
                var_delta_over_sum=c["df"].var() / (c["bf"].var() + c["af"].var()),
                shift_share_back=B.var() / c["bf"].var(), shift_share_forward=F.var() / c["af"].var(),
                shift_share_delta=G.var() / c["df"].var(), backward_share_of_shift=B.var() / (B.var() + F.var()),
                var_B_e6=B.var() * 1e6, var_F_e6=F.var() * 1e6, minus2cov_e6=-2 * np.cov(B, F)[0, 1] * 1e6,
                var_gap_e6=G.var() * 1e6, pearson_back=np.corrcoef(c["bf"], c["bg"])[0, 1],
                pearson_forward=np.corrcoef(c["af"], c["ag"])[0, 1], pearson_delta=np.corrcoef(c["df"], c["dg"])[0, 1])


def lag_slope(g):
    lag = (pd.to_datetime(g.granted_date) - pd.to_datetime(g.filing_date)).dt.days.values / 365.25
    d = pd.DataFrame(dict(y=(g.df - g.dg).values, l=lag, yr=g.year.values))
    yd = d.y - d.groupby("yr").y.transform("mean")
    ld = d.l - d.groupby("yr").l.transform("mean")
    b = (yd * ld).sum() / (ld * ld).sum()
    e = yd - b * ld
    G, N = d.yr.nunique(), len(d)
    s = (ld * e).groupby(d.yr).sum()
    v = (s ** 2).sum() / ((ld * ld).sum() ** 2) * (G / (G - 1)) * ((N - 1) / (N - 1 - G))
    return b, np.sqrt(v)


def read_arts(path, ids):
    z = zipfile.ZipFile(path)
    name = [n for n in z.namelist() if n.endswith(".txt") and not n.startswith("__MACOSX")][0]
    parts = []
    for ch in pd.read_csv(z.open(name), usecols=["patent", "backward_cosine", "forward_cosine"],
                          chunksize=500000, dtype={"patent": str}):
        ch = ch[ch.patent.str.fullmatch(r"\d+", na=False)].copy()
        ch["patent_id"] = ch.patent.astype("int64")
        parts.append(ch[ch.patent_id.isin(ids)].drop(columns="patent"))
    a = pd.concat(parts)
    if a.patent_id.duplicated().any():
        raise ValueError("Duplicate Arts patent numbers")
    return a


def read_kpst(path, ids):
    z = zipfile.ZipFile(path)
    name = [n for n in z.namelist() if n.endswith(".csv") and not n.startswith("__MACOSX")][0]
    parts = []
    for ch in pd.read_csv(z.open(name), usecols=["patent_num", "lqsim05", "filed_year"],
                          chunksize=1000000, dtype={"patent_num": str}):
        ch = ch[ch.patent_num.str.fullmatch(r"\d+", na=False)].copy()
        ch["patent_id"] = ch.patent_num.astype("int64")
        parts.append(ch[ch.patent_id.isin(ids)].drop(columns="patent_num"))
    k = pd.concat(parts)
    if k.patent_id.duplicated().any():
        raise ValueError("Duplicate KPST patent numbers")
    return k


def external_table(sub, pairs, cuts=(2008, 2012, 2013)):
    rows = []
    for end in cuts:
        for d, g in sub[sub.year <= end].groupby("domain", observed=True):
            for a, b in pairs:
                rows.append(dict(to_year=end, domain=d, reference=a, other=b, n=len(g),
                                 **compare(g[a], g[b], g.year)))
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for s in SPEC_WINDOW:
        p.add_argument("--" + s, type=Path, required=True)
    p.add_argument("--arts", type=Path, required=True)
    p.add_argument("--kpst", type=Path, required=True)
    p.add_argument("--paso03", type=Path, required=True)
    p.add_argument("--out", type=Path, default=Path("verificacion_independiente"))
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    runs = {s: read_run(getattr(a, s), w) for s, w in SPEC_WINDOW.items()}
    idx = runs["base"].index
    for x in runs.values():
        idx = idx.intersection(x.index)
    common = {s: x.loc[idx] for s, x in runs.items()}
    for s, x in common.items():
        if not (x.filing_date.values == common["base"].filing_date.values).all():
            raise ValueError("Filing dates differ across runs for " + s)
    print("common pairs", len(idx), "unique patents", idx.get_level_values(0).nunique())

    # 1. clock and vs-baseline comparisons
    rows = []
    for s, x in common.items():
        for d, g in x.groupby(level="domain", observed=True):
            for name, (u, v) in {"clock_back": ("bf", "bg"), "clock_forward": ("af", "ag"),
                                 "clock_delta": ("df", "dg")}.items():
                rows.append(dict(spec=s, domain=d, contrast=name, n=len(g), **compare(g[u], g[v], g.year)))
            if s != "base":
                b0 = common["base"].xs(d, level="domain", drop_level=False)
                for name, col in {"vs_base_back": "bf", "vs_base_forward": "af", "vs_base_delta": "df"}.items():
                    rows.append(dict(spec=s, domain=d, contrast=name, n=len(g), **compare(b0[col], g[col], g.year)))
    t = pd.DataFrame(rows)
    t.to_csv(a.out / "sens_recalculo.csv", index=False)
    pooled(t, ["spec", "contrast"]).to_csv(a.out / "sens_totales.csv", index=False)

    # 2. variance decomposition
    rows = []
    for s, x in common.items():
        for d, g in x.groupby(level="domain", observed=True):
            rows.append(dict(spec=s, domain=d, n=len(g), **decomposition(g)))
        rows.append(dict(spec=s, domain="all", n=len(x), **decomposition(x, True)))
    pd.DataFrame(rows).to_csv(a.out / "descomposicion_varianza.csv", index=False)
    rows = [dict(domain=d, n=len(g), spearman_forward=spearmanr(g.af, g.ag)[0], **decomposition(g))
            for d, g in runs["base"].groupby(level="domain", observed=True)]
    pd.DataFrame(rows).to_csv(a.out / "descomposicion_tabla3.csv", index=False)

    # 3. breaks and grant-lag slope by specification (own samples)
    spec = importlib.util.spec_from_file_location("paso03", a.paso03)
    p03 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p03)
    br, ls = [], []
    for s, x in runs.items():
        for d, g in x.groupby(level="domain", observed=True):
            med = g.groupby("year").df.median().sort_index()
            res = p03.analizar_quiebres(med.values, med.index.values, {}, .15, 5, 999,
                                        np.random.default_rng(20261201))[0][0]
            br.append(dict(spec=s, domain=d, first=int(med.index.min()), last=int(med.index.max()),
                           breaks=res["breaks_reported"], boot_p_UDmax=res["boot_p_UDmax"]))
            b, se = lag_slope(g)
            ls.append(dict(spec=s, domain=d, n=len(g), slope=b, se=se, z=b / se))
    pd.DataFrame(br).to_csv(a.out / "quiebres_por_spec.csv", index=False)
    pd.DataFrame(ls).to_csv(a.out / "rezago_por_spec.csv", index=False)

    # 4. external measures on the Table 3 sample
    b = runs["base"].reset_index()
    ids = set(b.patent_id.unique())
    x = b.merge(read_arts(a.arts, ids), on="patent_id", how="left").merge(read_kpst(a.kpst, ids), on="patent_id", how="left")
    x["arts_ok"] = x.backward_cosine.between(0, 1) & x.forward_cosine.between(0, 1)
    x["arts_delta"] = x.forward_cosine - x.backward_cosine
    x["arts_logratio"] = np.log(x.forward_cosine / x.backward_cosine)
    x["arts_back"] = 1 - x.backward_cosine
    x["kpst_ok"] = (x.filed_year == x.year) & np.isfinite(x.lqsim05)
    x["internal_logratio"] = np.log((1 - x.af) / (1 - x.bf))
    x["both"] = x.arts_ok & x.kpst_ok & np.isfinite(x.arts_logratio)
    external_table(x[x.arts_ok], [("df", "arts_delta"), ("df", "arts_logratio"), ("bf", "arts_back")]).to_csv(
        a.out / "externo_arts.csv", index=False)
    external_table(x[x.kpst_ok], [("df", "lqsim05"), ("internal_logratio", "lqsim05")]).to_csv(
        a.out / "externo_kpst.csv", index=False)
    cm = external_table(x[x.both], [("df", "arts_delta"), ("df", "arts_logratio"), ("df", "lqsim05"),
                                    ("arts_delta", "lqsim05"), ("arts_logratio", "lqsim05")])
    cm.to_csv(a.out / "externo_comun.csv", index=False)
    pc = pooled(cm, ["to_year", "reference", "other"])
    rows = []
    for end in (2008, 2012, 2013):
        el = x[x.year <= end]
        rows.append(dict(to_year=end, eligible=len(el), common=int(el.both.sum()), coverage_pct=100 * el.both.mean()))
    pc.merge(pd.DataFrame(rows), on="to_year").to_csv(a.out / "externo_comun_pooled.csv", index=False)
    x.groupby(["domain", "year"], observed=True).agg(
        n=("patent_id", "size"), arts=("arts_ok", "sum"), kpst=("kpst_ok", "sum"), common=("both", "sum")
    ).reset_index().to_csv(a.out / "externo_cobertura_anual.csv", index=False)
    print("done:", a.out)


if __name__ == "__main__":
    main()
