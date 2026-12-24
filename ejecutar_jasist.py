#!/usr/bin/env python3
r"""Regenerate the figures of the JASIST article from the repository.

"Measuring Patent Anticipation: Filing and Grant Clocks, Technology Mix, and
Bidirectional Semantic Novelty" (Pinto & Honores-Marin).

The launcher runs the figure scripts of scripts/ on a temporary copy, so the
repository and the input data are never modified, and writes every run to a
new, time-stamped folder.

Figure groups
  GitHub only (--respaldo):  Figures 1, 2, 4, 5, 6 and B2-B12 (16 figures),
                             from the aggregate files of results/.
  With Zenodo data (--todas): adds Figure 3 (patent-level file of the baseline
                             run) and Figure B1 (filing-clock pair file).
  No option:                 Figures 1 and 2 only (no input files).

Examples (Windows PowerShell, from the repository folder)
  python -X utf8 .\ejecutar_jasist.py --help
  python -X utf8 .\ejecutar_jasist.py --respaldo
  python -X utf8 .\ejecutar_jasist.py --todas --datos "D:\JASIST_Zenodo_Data_v1.0.0"
  python -X utf8 .\ejecutar_jasist.py --todas --datos ".\data" --salida ".\output" --abrir
  python -X utf8 .\ejecutar_jasist.py --figuras 3 B1 --datos ".\data"
  python -X utf8 .\ejecutar_jasist.py --listar
  python -X utf8 .\ejecutar_jasist.py --verificar

--datos is the extracted Zenodo deposit (the folder that holds patent_level/ and
replication_inputs/). Compressed (.csv.gz) and uncompressed (.csv) files are
both accepted; pandas reads either.
"""
import argparse
import csv
import hashlib
import importlib.util
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parent
SCRIPTS = REPO / "scripts"
RESULTS = REPO / "results"
FIG_ALL = ["1", "2", "3", "4", "5", "6"] + [f"B{i}" for i in range(1, 13)]
NEEDS_ZENODO = {"3", "B1"}
# figure -> (script, output file name written by the script, final name)
OUTPUT_NAMES = {
    "1": "jasist_figure_1_measure.png", "2": "jasist_figure_2_quadrants.png", "3": "jasist_figure_3_clock.png",
    "4": "jasist_figure_4_sensitivity.png", "5": "jasist_figure_5_breaks.png", "6": "jasist_figure_6_ket.png",
    "B1": "B1_03_gatt_rush.png", "B2": "B2_09_ket_composition.png", "B3": "B3_08_ket_categories.png",
    "B4": "B4_05_interaction_biotech_vs_green.png", "B5": "B5_06_interaction_ket_vs_green.png",
    "B6": "B6_07_interaction_ket_vs_biotech.png", "B7": "B7_A_runs_comparison.png", "B8": "B8_02_tails.png",
    "B9": "jasist_figure_B9_external.png", "B10": "jasist_figure_B10_overview.png",
    "B11": "jasist_figure_B11_domain_differences.png", "B12": "jasist_figure_B12_pipeline.png"}
SCRIPT_OF = {"1": "26_figuras_1_2.py", "2": "26_figuras_1_2.py", "3": "24_figura_reloj.py", "4": "22_figuras_revision.py",
             "5": "25_figuras_quiebres_ket.py", "6": "25_figuras_quiebres_ket.py", "B9": "22_figuras_revision.py",
             "B10": "23_figura_resumen_JASIST.py", "B11": "25_figuras_quiebres_ket.py", "B12": "figuras_1_2_jasist.py",
             **{f"B{i}": "08_figuras_paper.py" for i in range(1, 9)}}
B08 = {"B1": "03_gatt_rush", "B2": "09_ket_composition", "B3": "08_ket_categories", "B4": "05_interaction_biotech_vs_green",
       "B5": "06_interaction_ket_vs_green", "B6": "07_interaction_ket_vs_biotech", "B7": "A_runs_comparison", "B8": "02_tails"}
DEPS = ["numpy", "pandas", "scipy", "matplotlib"]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def first_existing(*paths):
    for p in paths:
        if p is not None and Path(p).is_file():
            return Path(p)
    return None


def find_input(datos, rel_candidates):
    """Return the first existing file among datos/<candidate>[.gz]."""
    if datos is None:
        return None
    for rel in rel_candidates:
        for suffix in ("", ".gz"):
            p = datos / (rel + suffix)
            if p.is_file():
                return p
    return None


def verify_manifest(report):
    """Check the repository files against SHA256SUMS.txt."""
    man = REPO / "SHA256SUMS.txt"
    if not man.is_file():
        print("SHA256SUMS.txt not found; integrity check skipped.")
        return True
    bad = 0
    for line in man.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        digest, rel = line.split(None, 1)
        rel = rel.strip().lstrip("*")
        p = REPO / rel
        if not p.is_file():
            report.append(dict(item=rel, kind="integrity", status="missing", detail=""))
            bad += 1
        elif sha256(p) != digest:
            report.append(dict(item=rel, kind="integrity", status="modified", detail="SHA-256 differs from SHA256SUMS.txt"))
            bad += 1
    print("Integrity check:", "OK" if bad == 0 else f"{bad} file(s) missing or modified (see report)")
    return bad == 0


def main():
    pa = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = pa.add_mutually_exclusive_group()
    g.add_argument("--respaldo", action="store_true", help="Figures 1, 2, 4, 5, 6 and B2-B12 from results/ (no Zenodo data).")
    g.add_argument("--todas", action="store_true", help="All 18 figures; Figures 3 and B1 need --datos.")
    g.add_argument("--figuras", nargs="+", metavar="FIG", help="Selected figures, e.g. 1 2 3 B1 B10.")
    pa.add_argument("--datos", type=Path, help="Extracted Zenodo deposit (folder with patent_level/ and replication_inputs/).")
    pa.add_argument("--resultados", type=Path, default=RESULTS, help="Aggregate results folder (default: results/ of the repository).")
    pa.add_argument("--salida", type=Path, default=REPO / "output", help="Parent folder for the run (a new time-stamped subfolder is created).")
    pa.add_argument("--abrir", action="store_true", help="Open the output folder at the end (Windows, macOS, Linux).")
    pa.add_argument("--listar", action="store_true", help="List the figures, their scripts and inputs, and exit.")
    pa.add_argument("--verificar", action="store_true", help="Check the repository against SHA256SUMS.txt and the dependencies, and exit.")
    o = pa.parse_args()

    if o.listar:
        for f in FIG_ALL:
            need = "Zenodo data" if f in NEEDS_ZENODO else "results/ only" if f not in ("1", "2") else "no inputs"
            print(f"Figure {f:>3}  {SCRIPT_OF[f]:<30} {need}")
        return 0
    report = []
    missing = [d for d in DEPS if importlib.util.find_spec(d) is None]
    if missing:
        print("Missing Python packages:", " ".join(missing))
        print("Install them with:  python -m pip install -r requirements_figures.txt")
        return 2
    if o.verificar:
        ok = verify_manifest(report)
        for r in report:
            print(f"  {r['status']:<9} {r['item']}  {r['detail']}")
        return 0 if ok else 1

    if o.figuras:
        wanted = [f.upper().replace("FIGURE", "").strip() for f in o.figuras]
        bad = [f for f in wanted if f not in FIG_ALL]
        if bad:
            pa.error("unknown figure(s): " + ", ".join(bad) + ". Valid: " + " ".join(FIG_ALL))
    elif o.todas:
        wanted = FIG_ALL
    elif o.respaldo:
        wanted = [f for f in FIG_ALL if f not in NEEDS_ZENODO]
    else:
        wanted = ["1", "2"]
    res = o.resultados.resolve()
    datos = o.datos.resolve() if o.datos else None
    if datos is not None and not datos.is_dir():
        pa.error(f"--datos is not a folder: {datos}")
    if not SCRIPTS.is_dir():
        pa.error(f"scripts/ not found next to the launcher: {SCRIPTS}")

    out = o.salida.resolve() / datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    out.mkdir(parents=True, exist_ok=False)
    print("Repository:", REPO)
    print("Output:    ", out)
    verify_manifest(report)

    inputs = {
        "analisis": res / "analisis_v6", "paso21": res / "paso21", "relojes": res / "externos" / "relojes_pareados.csv",
        "quiebres": res / "paso21" / "quiebres_por_spec.csv", "corridas": res / "corridas_cohortes.csv",
        "base": find_input(datos, ["patent_level/baseline/patentes_cuatro_metricas.csv", "patentes_cuatro_metricas.csv"]),
        "filing": find_input(datos, ["replication_inputs/baseline_run/filing/patentes_pareadas_filing_todos_k50.csv",
                                     "replication_inputs/patentes_pareadas_filing_todos_k50.csv",
                                     "filing/patentes_pareadas_filing_todos_k50.csv"]),
    }
    status = {}

    with tempfile.TemporaryDirectory(prefix="jasist_") as tmp:
        kit = Path(tmp) / "scripts"
        shutil.copytree(SCRIPTS, kit)

        def run(script, *args, cwd=None):
            cmd = [sys.executable, "-X", "utf8", str(kit / script), *map(str, args)]
            print("\n>", script, " ".join(map(str, args)), flush=True)
            subprocess.run(cmd, cwd=cwd or kit, check=True)

        def do(figs, fn, needs=()):
            figs = [f for f in figs if f in wanted]
            if not figs:
                return
            lacking = [k for k in needs if inputs[k] is None or not Path(inputs[k]).exists()]
            if lacking:
                for f in figs:
                    status[f] = ("pending", "missing input: " + ", ".join(lacking) + (" (use --datos)" if set(lacking) & {"base", "filing"} else ""))
                return
            try:
                fn(figs)
                for f in figs:
                    p = out / OUTPUT_NAMES[f]
                    status[f] = ("generated", "") if p.is_file() else ("pending", "script ran but the file was not produced")
            except (subprocess.CalledProcessError, OSError, ValueError) as e:
                for f in figs:
                    status[f] = ("failed", str(e))

        do(["1", "2"], lambda f: run("26_figuras_1_2.py", "--salida", out))
        do(["4", "B9"], lambda f: run("22_figuras_revision.py", "--entrada", inputs["paso21"], "--salida", out), ("paso21",))
        do(["5", "6", "B11"], lambda f: run("25_figuras_quiebres_ket.py", "--analisis", inputs["analisis"], "--quiebres",
                                             inputs["quiebres"], "--salida", out), ("analisis", "quiebres"))
        do(["B10"], lambda f: run("23_figura_resumen_JASIST.py", "--in", inputs["analisis"], "--relojes", inputs["relojes"],
                                  "--out", out / OUTPUT_NAMES["B10"]), ("analisis", "relojes"))
        do(["3"], lambda f: run("24_figura_reloj.py", "--base", inputs["base"], "--salida", out), ("base",))

        def b12(f):
            run("figuras_1_2_jasist.py")
            shutil.copyfile(kit / "jasist_figure_1_pipeline.png", out / OUTPUT_NAMES["B12"])
        do(["B12"], b12)

        def anexos(figs):
            aux = Path(tmp) / "aux08"
            args = ["--rama", "novedad", "--analisis", inputs["analisis"], "--corridas-cohortes", inputs["corridas"], "--salida", aux]
            if "B1" in figs:
                args += ["--filing", inputs["filing"]]
            run("08_figuras_paper.py", *args)
            for f in figs:
                src = aux / (B08[f] + ".png")
                if src.is_file():
                    shutil.copyfile(src, out / OUTPUT_NAMES[f])
        b_figs = [f for f in B08 if f in wanted]
        if "B1" in b_figs and inputs["filing"] is None:
            status["B1"] = ("pending", "missing input: filing (use --datos)")
            b_figs.remove("B1")
        do(b_figs, anexos, ("analisis", "corridas"))

    rows = []
    for f in wanted:
        st, det = status.get(f, ("pending", "not run"))
        p = out / OUTPUT_NAMES[f]
        rows.append(dict(figure=f, script=SCRIPT_OF[f], status=st, file=p.name if p.is_file() else "",
                         sha256=sha256(p) if p.is_file() else "", detail=det))
    with open(out / "ejecucion_figuras.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    used = {k: str(v) for k, v in inputs.items() if v is not None}
    with open(out / "ejecucion_informe.md", "w", encoding="utf-8") as fh:
        fh.write(f"# Figure run {out.name}\n\nPython {platform.python_version()} on {platform.platform()}\n\n")
        fh.write("## Inputs\n\n" + "\n".join(f"- {k}: `{v}`" + (f" (SHA-256 {sha256(v)[:16]}...)" if Path(v).is_file() else "")
                                           for k, v in used.items()) + "\n\n")
        fh.write("## Figures\n\n| Figure | Script | Status | File | Detail |\n|---|---|---|---|---|\n")
        for r in rows:
            fh.write(f"| {r['figure']} | {r['script']} | {r['status']} | {r['file']} | {r['detail']} |\n")
        if report:
            fh.write("\n## Integrity\n\n" + "\n".join(f"- {r['status']}: {r['item']} {r['detail']}" for r in report) + "\n")
    n_ok = sum(r["status"] == "generated" for r in rows)
    print(f"\nGenerated {n_ok} of {len(rows)} figures. Report: {out / 'ejecucion_informe.md'}")
    for r in rows:
        if r["status"] != "generated":
            print(f"  Figure {r['figure']}: {r['status']} - {r['detail']}")
    if o.abrir:
        try:
            if os.name == "nt":
                os.startfile(str(out))
            elif sys.platform == "darwin":
                subprocess.run(["open", str(out)])
            else:
                subprocess.run(["xdg-open", str(out)])
        except OSError:
            pass
    return 0 if n_ok == len(rows) else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        sys.exit(130)
