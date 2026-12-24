#!/usr/bin/env python3
r"""Check the GitHub repository and the Zenodo deposit of the JASIST article before and after publication.

"Measuring Patent Anticipation: Filing and Grant Clocks, Technology Mix, and Bidirectional
Semantic Novelty" (Pinto & Honores-Marin).

Checks
  GitHub (--raiz): required files, SHA256SUMS.txt, MD5 hashes of indice_scripts.csv, personal paths,
    private links and credentials in text files, files over 50 MB, placeholders still to fill.
  Zenodo (--zenodo): SHA256SUMS.txt, file_inventory.csv, gzip integrity and SHA-256 of every
    uncompressed patent-level file against the audited value, rows and domains, required files.
  Values (--recalcular, needs the Zenodo deposit): recomputes Tables 3 and 4 from the baseline run
    and compares them with results/validation/expected_values.csv.
  --preparar-corrida DEST: decompresses the baseline run of the deposit into a folder laid out as
    step 02 writes it, so that steps 03, jasist.py and 17 can run on it.

Usage (Windows PowerShell)
  python -X utf8 .\verificar_repositorios.py --raiz .
  python -X utf8 .\verificar_repositorios.py --raiz . --zenodo "D:\JASIST_Zenodo_Data_v1.0.0" --recalcular --abrir
  python -X utf8 .\verificar_repositorios.py --zenodo "D:\JASIST_Zenodo_Data_v1.0.0" --preparar-corrida .\output\corrida_base

Reports go to <salida>/verificacion_<date_time>/ as CSV and, when openpyxl is installed, Excel.
Exit code 0 when no check failed.
"""
import argparse, csv, gzip, hashlib, os, re, shutil, subprocess, sys
from datetime import datetime
from pathlib import Path

CHUNK = 1 << 22
HERE = Path(__file__).resolve().parent
REQUIRED_GH = ["README.md", "LICENSE", "CITATION.cff", ".zenodo.json", ".gitignore", "requirements.txt", "requirements_figures.txt",
               "indice_scripts.csv", "ejecutar_jasist.py", "verificar_repositorios.py", "SHA256SUMS.txt", "scripts", "results/analisis_v6",
               "results/paso21", "results/validation/expected_values.csv", "docs/replication_guide.md", "docs/figure_table_mapping.csv", "data/README.md"]
REQUIRED_ZEN = ["README_data.md", "LICENSE.txt", "SHA256SUMS.txt", "data_dictionary.csv", "file_inventory.csv", "CITATION.txt",
                "documentation/specifications.csv", "aggregated_results/analisis_v6", "aggregated_results/paso21"]
RUNS = ["baseline", "w3_k50", "w7_k50", "w5_k10", "w5_k100"]
PATTERNS = {
    "personal path": re.compile(r"[A-Za-z]:\\Users\\(?!<)|/Users/[A-Za-z]|/home/[a-z]", re.I),
    "private link or token": re.compile(r"zenodo\.org/[^\s\"')]*(token|preview|deposit/\d)|access_token|drive\.google\.com|docs\.google\.com|dropbox\.com/s/", re.I),
    "credential": re.compile(r"(api[_-]?key|secret|password|passwd)\s*[:=]\s*['\"][^'\"]{6,}", re.I),
}
PLACEHOLDER = re.compile(r"\[(SOFTWARE_DOI|ARTICLE_DOI|DATASET_DOI|GITHUB_USERNAME|GITHUB_REPOSITORY_URL)\]")
TEXT_EXT = {".py", ".r", ".md", ".txt", ".csv", ".json", ".cff", ".yml", ".yaml", ".toml", ".cfg", ".ini", ".gitignore", ""}


def sha(p, algo="sha256"):
    h = hashlib.new(algo)
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(CHUNK), b""):
            h.update(b)
    return h.hexdigest()


class Report:
    def __init__(self):
        self.rows = []

    def add(self, area, check, item, status, expected="", observed="", detail=""):
        self.rows.append(dict(area=area, check=check, item=item, status=status, expected=expected, observed=observed, detail=detail))
        mark = {"OK": "  ok ", "FAIL": " FAIL", "WARN": " warn", "INFO": " info"}[status]
        print(f"{mark} [{area}] {check}: {item} {('- ' + detail) if detail else ''}")

    @property
    def failed(self):
        return sum(r["status"] == "FAIL" for r in self.rows)


def read_sums(p):
    out = {}
    for line in p.read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#"):
            d, rel = line.split(None, 1)
            out[rel.strip().lstrip("*")] = d
    return out


# ----------------------------------------------------------------------------- GitHub
def check_github(root, rep):
    for r in REQUIRED_GH:
        rep.add("GitHub", "required file", r, "OK" if (root / r).exists() else "FAIL")
    sums = root / "SHA256SUMS.txt"
    if sums.is_file():
        listed = read_sums(sums)
        bad = [rel for rel, d in listed.items() if not (root / rel).is_file() or sha(root / rel) != d]
        rep.add("GitHub", "SHA256SUMS.txt", f"{len(listed)} files", "OK" if not bad else "FAIL", detail=("; ".join(bad[:10]) if bad else ""))
        tracked = {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file() and ".git" not in p.parts and "output" not in p.parts
                   and "__pycache__" not in p.parts and p.name != "SHA256SUMS.txt" and ".venv" not in p.parts}
        extra = sorted(tracked - set(listed))
        rep.add("GitHub", "files not in SHA256SUMS.txt", f"{len(extra)} files", "OK" if not extra else "WARN", detail="; ".join(extra[:10]))
    idx = root / "indice_scripts.csv"
    if idx.is_file():
        with open(idx, encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                for f, m in zip(r["file"].split(";"), r["md5"].split(";")):
                    p = root / "scripts" / f.strip()
                    if not p.is_file():
                        rep.add("GitHub", "script in index", f.strip(), "FAIL", detail="missing"); continue
                    got = sha(p, "md5")
                    rep.add("GitHub", "MD5 of script (Appendix Table C1)", f.strip(), "OK" if got == m.strip() else "FAIL", m.strip(), got)
    big, hits, ph = [], [], []
    for p in root.rglob("*"):
        if not p.is_file() or ".git" in p.parts or ".venv" in p.parts or "output" in p.parts:
            continue
        if p.stat().st_size > 50e6:
            big.append(p.relative_to(root).as_posix())
        if p.suffix.lower() in TEXT_EXT or p.name.startswith("."):
            try:
                t = p.read_text(encoding="utf-8", errors="ignore")
            except OSError:
                continue
            for name, rx in PATTERNS.items():
                for m in rx.finditer(t):
                    line = t[:m.start()].count("\n") + 1
                    if p.name == "verificar_repositorios.py":
                        continue
                    hits.append((name, f"{p.relative_to(root).as_posix()}:{line}", m.group(0)[:60]))
            if PLACEHOLDER.search(t):
                ph.append(p.relative_to(root).as_posix())
    rep.add("GitHub", "files over 50 MB", f"{len(big)}", "OK" if not big else "FAIL", detail="; ".join(big))
    for name, where, what in hits:
        rep.add("GitHub", name, where, "FAIL" if name != "personal path" or "C:\\Program Files" not in what else "OK", observed=what)
    if not hits:
        rep.add("GitHub", "personal paths, private links, credentials", "all text files", "OK")
    rep.add("GitHub", "placeholders to fill after publication", f"{len(ph)} files", "INFO" if ph else "OK", detail="; ".join(sorted(ph)))
    for bad_name in ("patentes_cuatro_metricas.csv", "patentes_pareadas_filing_todos_k50.csv", "patent_text_measures.zip"):
        found = [p for p in root.rglob(bad_name) if ".git" not in p.parts]
        rep.add("GitHub", "large data not committed", bad_name, "OK" if not found else "FAIL", detail="; ".join(map(str, found)))


# ----------------------------------------------------------------------------- Zenodo
def check_zenodo(dep, rep, expected):
    for r in REQUIRED_ZEN:
        rep.add("Zenodo", "required file", r, "OK" if (dep / r).exists() else "FAIL")
    sums = dep / "SHA256SUMS.txt"
    listed = read_sums(sums) if sums.is_file() else {}
    for rel, d in listed.items():
        p = dep / rel
        if not p.is_file():
            rep.add("Zenodo", "SHA256SUMS.txt", rel, "FAIL", d, "", "missing"); continue
        got = sha(p)
        if got != d or p.suffix == ".gz":
            rep.add("Zenodo", "SHA256SUMS.txt", rel, "OK" if got == d else "FAIL", d, got)
    if listed:
        rep.add("Zenodo", "SHA256SUMS.txt", f"{len(listed)} files listed", "OK" if all((dep / r).is_file() for r in listed) else "FAIL")
    inv = dep / "file_inventory.csv"
    pend = []
    if inv.is_file():
        with open(inv, encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        for r in rows:
            if r["status"].startswith("pending"):
                pend.append(r["path"])
        rep.add("Zenodo", "inventory: pending files", f"{len(pend)}", "OK" if not pend else "WARN", detail="; ".join(pend))
    for run in RUNS:
        p = dep / "patent_level" / run / "patentes_cuatro_metricas.csv.gz"
        exp = expected.get(("file_sha256_uncompressed", run))
        if not p.is_file():
            rep.add("Zenodo", "patent-level file", run, "WARN" if any(run in x for x in pend) else "FAIL", detail="not present"); continue
        h, n_lines = hashlib.sha256(), 0
        try:
            with gzip.open(p, "rb") as f:
                for b in iter(lambda: f.read(CHUNK), b""):
                    h.update(b); n_lines += b.count(b"\n")
        except (OSError, EOFError) as e:
            rep.add("Zenodo", "gzip integrity", run, "FAIL", detail=str(e)); continue
        rep.add("Zenodo", "uncompressed SHA-256 vs audit", run, "OK" if exp is None or h.hexdigest() == exp else "FAIL", exp or "", h.hexdigest())
        er = expected.get(("file_rows", run))
        if er is not None:
            rep.add("Zenodo", "rows", run, "OK" if int(float(er)) == n_lines - 1 else "FAIL", int(float(er)), n_lines - 1)
    for sub in ["replication_inputs/baseline_run/filing/patentes_pareadas_filing_todos_k50.csv.gz",
                "replication_inputs/baseline_run/granted/patentes_pareadas_granted_todos_k50.csv.gz",
                "classifications/ket/patentes_ket.csv.gz", "classifications/ket/patentes_ket_fuente_embedding.csv.gz"]:
        p = dep / sub
        if p.is_file():
            try:
                with gzip.open(p, "rb") as f:
                    while f.read(CHUNK):
                        pass
                rep.add("Zenodo", "gzip integrity", sub, "OK")
            except (OSError, EOFError) as e:
                rep.add("Zenodo", "gzip integrity", sub, "FAIL", detail=str(e))
        else:
            rep.add("Zenodo", "replication input", sub, "WARN", detail="not present")


def load_expected(root):
    p = (root or HERE) / "results" / "validation" / "expected_values.csv"
    out, full = {}, []
    if p.is_file():
        with open(p, encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                full.append(r)
                if r["item"].startswith("file_"):
                    out[(r["item"], r["run"])] = r["recomputed"]
    return out, full


# ----------------------------------------------------------------------------- recompute
def recompute(dep, rep, full):
    import numpy as np
    import pandas as pd
    from scipy.stats import spearmanr
    p = dep / "patent_level" / "baseline" / "patentes_cuatro_metricas.csv.gz"
    if not p.is_file():
        rep.add("Values", "recompute Tables 3 and 4", "baseline", "WARN", detail="baseline file not present"); return
    x = pd.read_csv(p, encoding="utf-8-sig", dtype={"patent_id": str})
    fy = x.filing_date.str[:4].astype(int)
    ok = x.delta_backward_minus_forward_filing.notna() & x.delta_backward_minus_forward_granted.notna() & fy.between(1985, 2013)
    y = x[ok].copy(); y["year"] = fy[ok]
    vals = {}
    for d in ["green", "biotech", "ket"]:
        s = y[y.domain == d]
        c = lambda u: u - u.groupby(s.year).transform("mean")
        top = lambda u: u >= u.groupby(s.year).transform(lambda z: z.quantile(0.9))
        df, dg = s.delta_backward_minus_forward_filing, s.delta_backward_minus_forward_granted
        dfc, dgc = c(df), c(dg); ti, tj = top(dfc), top(dgc)
        bf, bg, af, ag = (s["backward_novelty_5y_filing"], s["backward_novelty_5y_granted"], s["forward_novelty_5y_filing"], s["forward_novelty_5y_granted"])
        B, F = c(bf) - c(bg), c(af) - c(ag)
        vals.update({("table3_pairs", d): len(s), ("table3_spearman_backward", d): spearmanr(bf, bg)[0], ("table3_spearman_forward", d): spearmanr(af, ag)[0],
                     ("table3_spearman_delta", d): spearmanr(df, dg)[0], ("table3_spearman_delta_centered", d): spearmanr(dfc, dgc)[0],
                     ("table3_pct_sign_flip", d): 100 * ((df * dg) < 0).mean(), ("table3_pct_top10_retained", d): 100 * (ti & tj).sum() / ti.sum(),
                     ("table3_jaccard_top10", d): (ti & tj).sum() / (ti | tj).sum(),
                     ("table4_corr_bf", d): np.corrcoef(c(bf), c(af))[0, 1], ("table4_varDN_over_sum", d): 100 * c(df).var() / (c(bf).var() + c(af).var()),
                     ("table4_shift_back", d): 100 * B.var() / c(bf).var(), ("table4_shift_fwd", d): 100 * F.var() / c(af).var(),
                     ("table4_shift_dn", d): 100 * (B - F).var() / c(df).var(), ("table4_back_share", d): 100 * B.var() / (B.var() + F.var())})
    for r in full:
        key = (r["item"], r["domain"])
        if key in vals and r["reported"] != "":
            v = float(vals[key]); e = float(r["reported"]); tol = float(r["tolerance"])
            rep.add("Values", r["item"], r["domain"], "OK" if abs(v - e) <= tol + 1e-12 else "FAIL", e, f"{v:.6g}", f"tolerance {tol}")


def prepare_run(dep, dest, rep):
    dest = Path(dest)
    if dest.exists() and any(dest.iterdir()):
        rep.add("Run folder", "destination", str(dest), "FAIL", detail="not empty; choose a new folder"); return
    dest.mkdir(parents=True, exist_ok=True)
    pairs = [("patent_level/baseline/patentes_cuatro_metricas.csv.gz", "patentes_cuatro_metricas.csv"),
             ("replication_inputs/baseline_run/filing/patentes_pareadas_filing_todos_k50.csv.gz", "filing/patentes_pareadas_filing_todos_k50.csv"),
             ("replication_inputs/baseline_run/granted/patentes_pareadas_granted_todos_k50.csv.gz", "granted/patentes_pareadas_granted_todos_k50.csv"),
             ("classifications/ket/patentes_ket.csv.gz", "patentes_ket.csv"),
             ("classifications/ket/patentes_ket_fuente_embedding.csv.gz", "patentes_ket_fuente_embedding.csv")]
    for src, dst in pairs:
        s, d = dep / src, dest / dst
        d.parent.mkdir(parents=True, exist_ok=True)
        if not s.is_file():
            rep.add("Run folder", "decompress", src, "WARN", detail="not in the deposit"); continue
        with gzip.open(s, "rb") as fi, open(d, "wb") as fo:
            shutil.copyfileobj(fi, fo, CHUNK)
        rep.add("Run folder", "decompress", dst, "OK")
    for p in (dep / "replication_inputs/baseline_run").rglob("*.csv"):
        rel = p.relative_to(dep / "replication_inputs/baseline_run")
        (dest / rel).parent.mkdir(parents=True, exist_ok=True); shutil.copy2(p, dest / rel)
    if (dep / "aggregated_results/analisis_v6").is_dir():
        shutil.copytree(dep / "aggregated_results/analisis_v6", dest / "analisis_v6")
    rep.add("Run folder", "ready", str(dest), "OK")


def write_reports(rep, out, opened):
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "verificacion.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rep.rows[0])); w.writeheader(); w.writerows(rep.rows)
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill
        wb = Workbook(); ws = wb.active; ws.title = "Checks"
        ws.append(list(rep.rows[0]))
        for c in ws[1]:
            c.font = Font(bold=True, name="Arial")
        fills = {"FAIL": "F8CBAD", "WARN": "FFE699", "OK": "C6E0B4", "INFO": "DDEBF7"}
        for r in rep.rows:
            ws.append([str(v) for v in r.values()])
            ws.cell(ws.max_row, 4).fill = PatternFill("solid", fgColor=fills[r["status"]])
        for col, wdt in zip("ABCDEFG", (10, 34, 60, 8, 24, 24, 60)):
            ws.column_dimensions[col].width = wdt
        s = wb.create_sheet("Summary")
        s.append(["status", "count"])
        for st in ("OK", "WARN", "FAIL", "INFO"):
            s.append([st, sum(r["status"] == st for r in rep.rows)])
        wb.save(out / "verificacion.xlsx")
    except ImportError:
        print("openpyxl not installed: Excel report skipped (CSV written).")
    print(f"\nReport: {out}  ({rep.failed} failed, {sum(r['status'] == 'WARN' for r in rep.rows)} warnings)")
    if opened:
        try:
            if os.name == "nt":
                os.startfile(str(out))
            elif sys.platform == "darwin":
                subprocess.run(["open", str(out)])
            else:
                subprocess.run(["xdg-open", str(out)])
        except OSError:
            pass


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raiz", type=Path, help="GitHub repository folder")
    ap.add_argument("--zenodo", type=Path, help="extracted Zenodo deposit (folder with README_data.md)")
    ap.add_argument("--recalcular", action="store_true", help="recompute Tables 3 and 4 from the deposit")
    ap.add_argument("--preparar-corrida", type=Path, metavar="DEST", help="decompress the baseline run into DEST")
    ap.add_argument("--salida", type=Path, help="parent folder of the report (default: output/ of the repository or the current folder)")
    ap.add_argument("--abrir", action="store_true")
    o = ap.parse_args()
    if not (o.raiz or o.zenodo):
        ap.error("give --raiz, --zenodo or both")
    rep = Report()
    root = o.raiz.resolve() if o.raiz else None
    dep = o.zenodo.resolve() if o.zenodo else None
    if dep is not None and (dep / "JASIST_Zenodo_Data_v1.0.0").is_dir():
        dep = dep / "JASIST_Zenodo_Data_v1.0.0"
    expected, full = load_expected(root)
    if root:
        check_github(root, rep)
    if dep:
        check_zenodo(dep, rep, expected)
        if o.recalcular:
            recompute(dep, rep, full)
        if o.preparar_corrida:
            prepare_run(dep, o.preparar_corrida, rep)
    base = o.salida or ((root / "output") if root else Path.cwd())
    write_reports(rep, base.resolve() / ("verificacion_" + datetime.now().strftime("%Y%m%d_%H%M%S")), o.abrir)
    return 1 if rep.failed else 0


if __name__ == "__main__":
    sys.exit(main())
