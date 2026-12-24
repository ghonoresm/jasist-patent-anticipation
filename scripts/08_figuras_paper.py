"""Paso 08: figuras del paper "A penny later" a partir de las salidas de los pasos 03 (v6), 06 (v3) y 07.

--rama novedad dibuja solo las figuras de dinámica de la anticipación (paper de medición, JASIST), --rama
reconocimiento solo las de trayectorias y coeficientes (paper TFSC) y --rama ambas (por defecto) todas, como el
manuscrito conjunto. Las figuras no cambian según la rama; solo cambia cuáles se generan.

No vuelve a calcular nada: lee los CSV ya generados y dibuja todas las figuras de Resultados y del
Apéndice. Las figuras de dinámica de novedad usan las mismas funciones de dibujo del script 03 v6
(se importa el módulo), así que quedan idénticas a las que produce ese paso. Las figuras de
trayectorias de citas y de coeficientes son nuevas de este paso.

Figuras y fuente
  Figure 3   01_series_and_breaks            03 v6: cohortes_estadisticos.csv, bai_perron_regimenes.csv
  Figure 4   09_ket_composition              03 v6: ket_series_por_categoria.csv
  Figure 5   08_ket_categories               03 v6: ket_series_por_categoria.csv, ket_bai_perron_regimenes.csv
  Figure 6   10_ket_fixed_composition        03 v6: ket_composicion_fija.csv, ket_bai_perron_regimenes.csv
  Figure 7   figure_R1_outcome_shares        06 v3: patentes_novedad_y_reconocimiento_v3.csv
  Figure 8   figure_R2_citation_trajectories 06 v3: patentes_novedad_y_reconocimiento_v3.csv
  Figure 9   figure_R3_coefficients          07: estimacion/coeficientes_lpm.csv
  Figure B1  03_gatt_rush                    02 v4: patentes_pareadas_filing_todos_k50.csv (opcional, --filing)
  Figure B2  04_grant_lag_mechanism          03 v6: rezago_por_tramo.csv
  Figure B3-A5 05/06/07_interaction_*        03 v6: interaccion_post.csv
  Figure B6  A_runs_comparison               04: corridas_cohortes.csv (opcional, --corridas-cohortes; usa fig_corridas del 04)
  Figure B7  figure_A7_late_awakening_by_cohort  06 v3
  Figure 10  figure_R4_robustness_versions   07: estimacion/coeficientes_lpm.csv
  Figure B8  02_tails                        03 v6: cohortes_estadisticos.csv

Uso (Windows, ejemplo):
  python 08_figuras_paper.py ^
      --analisis   "...\\v4_ambas_todos1976-01-01_2018-12-31\\analisis_v6" ^
      --filing     "...\\v4_ambas_todos1976-01-01_2018-12-31\\filing\\patentes_pareadas_filing_todos_k50.csv" ^
      --reconocimiento "...\\reconocimiento_concesion_v3" ^
      --script-03  "...\\03_comparar_cuatro_metricas_v6.py" ^
      --salida     figuras_paper

Requiere: Python 3.9+, pandas, numpy, matplotlib.
"""

import argparse
import importlib.util
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# ---------------------------------------------------------------- parámetros fijos del paper

HASTA_FILING = 2013          # última cohorte de filing del rango limpio
N_MIN_GRAFICO = 500          # igual que --n-min-grafico del 03 v6
N_MIN_CATEGORIA = 100        # igual que --n-min-categoria del 03 v6
INICIOS_CATEGORIA = {"Nanotechnology": 1997}   # igual que --inicio-categoria del 03 v6
VERSION_PREFERIDA = "abs_sinauto"
DPI = 400

DOM = {"green": "Green", "biotech": "Biotechnology", "ket": "KET"}
DOM_ORDEN = ["green", "biotech", "ket"]
ORDEN_DES = ["reconocimiento_temprano", "despertar_tardio", "reconocimiento_tardio_sin_sueno",
             "otra_trayectoria_sin_evento", "baja_persistente"]
DES = {"reconocimiento_temprano": "Early recognition", "despertar_tardio": "Late awakening",
       "reconocimiento_tardio_sin_sueno": "Late recognition, no dormancy",
       "otra_trayectoria_sin_evento": "Other trajectory", "baja_persistente": "Persistent low citation"}
COL = {"reconocimiento_temprano": "#1f5aa6", "despertar_tardio": "#c0392b",
       "reconocimiento_tardio_sin_sueno": "#e08e45", "otra_trayectoria_sin_evento": "#9aa5b1",
       "baja_persistente": "#d9dde2"}
COL_DOM = {"green": "#2e7d32", "biotech": "#6a1b9a", "ket": "#1f5aa6"}
VERSIONES = {"abs_sinauto": "Absolute, no self-cit.", "abs_total": "Absolute, all cit.",
             "pct_sinauto": "Percentile, no self-cit.", "pct_total": "Percentile, all cit."}


def estilo():
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 9, "axes.titlesize": 8, "xtick.labelsize": 7,
                         "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
                         "legend.frameon": False, "pdf.fonttype": 42, "ps.fonttype": 42})


def cargar_03(ruta):
    spec = importlib.util.spec_from_file_location("paso03", ruta)
    if spec is None or spec.loader is None:
        sys.exit(f"No se pudo cargar el script 03: {ruta}")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def leer(ruta, **kw):
    if not ruta.exists():
        sys.exit(f"Falta el archivo: {ruta}")
    return pd.read_csv(ruta, encoding="utf-8-sig", **kw)


def guardar(fig, salida, nombre, cerrar=True):
    fig.savefig(salida / f"{nombre}.png", dpi=DPI, bbox_inches="tight")
    if cerrar:
        plt.close(fig)
    print(f"  {nombre}.png")


# ---------------------------------------------------------------- figuras de dinámica de novedad (funciones del 03 v6)

def figuras_novedad(m03, carpeta, salida, ruta_filing):
    stats = leer(carpeta / "cohortes_estadisticos.csv")
    regimenes = leer(carpeta / "bai_perron_regimenes.csv")
    inter = leer(carpeta / "interaccion_post.csv")
    bins = leer(carpeta / "rezago_por_tramo.csv")
    series = leer(carpeta / "ket_series_por_categoria.csv")
    ket_reg = leer(carpeta / "ket_bai_perron_regimenes.csv")
    fija = leer(carpeta / "ket_composicion_fija.csv")
    dominios = [d for d in m03.DOMINIOS if d in set(stats["domain"])]
    grafico = stats[stats["n"].ge(N_MIN_GRAFICO)]

    guardar(m03.fig_series(grafico, regimenes, HASTA_FILING, dominios), salida, "01_series_and_breaks")
    guardar(m03.fig_colas(grafico, HASTA_FILING, dominios), salida, "02_tails")
    guardar(m03.fig_rezago(bins, dominios), salida, "04_grant_lag_mechanism")
    cortes = sorted(inter["post_from"].dropna().astype(int).unique())
    for i, (obj, ref) in enumerate(m03.CONTRASTES_DOMINIO, start=5):
        g = inter[inter["target_domain"].eq(obj) & inter["reference_domain"].eq(ref)]
        if not g.empty:
            guardar(m03.fig_interaccion(g, HASTA_FILING, cortes, obj, ref), salida, f"{i:02d}_interaction_{obj}_vs_{ref}")
    guardar(m03.fig_ket_categorias(series, ket_reg, N_MIN_CATEGORIA, INICIOS_CATEGORIA), salida, "08_ket_categories")
    guardar(m03.fig_ket_composicion(series), salida, "09_ket_composition")
    guardar(m03.fig_ket_fija(fija, ket_reg), salida, "10_ket_fixed_composition")

    if ruta_filing is None:
        print("  03_gatt_rush.png omitida: falta --filing (nivel patente del paso 02).")
        return
    columnas = ["domain", "filing_date", "grant_lag_days", "backward_novelty_5y", "forward_novelty_5y",
                "delta_backward_minus_forward", "doc_type"]
    f = leer(ruta_filing, usecols=lambda c: c in columnas)
    if "doc_type" in f:
        f = f[f["doc_type"].eq("utility")]
    f = f.rename(columns={"delta_backward_minus_forward": "delta"})
    f["filing_date"] = pd.to_datetime(f["filing_date"], errors="coerce")
    _, mensual = m03.efectos_legales(f)
    guardar(m03.fig_gatt(mensual, dominios), salida, "03_gatt_rush")


# ---------------------------------------------------------------- figuras de reconocimiento (nuevas)

def fig_shares(p, salida):
    # Figure 7: participación de cada trayectoria por dominio (versión preferida)
    col = f"desenlace_{VERSION_PREFERIDA}"
    sh = p.groupby("domain")[col].value_counts(normalize=True).unstack() * 100
    etiquetas = [f"{DOM[d]}\n(late awakening {sh.loc[d, 'despertar_tardio']:.1f}%)" for d in DOM_ORDEN]
    fig, ax = plt.subplots(figsize=(7.2, 2.3))
    izq = np.zeros(len(DOM_ORDEN))
    for o in ORDEN_DES:
        v = sh.loc[DOM_ORDEN, o].to_numpy()
        ax.barh(etiquetas, v, left=izq, color=COL[o], label=DES[o], edgecolor="white", linewidth=0.5, height=0.7)
        for i, (l, x) in enumerate(zip(izq, v)):
            if x >= 4:
                ax.text(l + x / 2, i, f"{x:.1f}", ha="center", va="center", fontsize=7,
                        color="white" if o == "reconocimiento_temprano" else "black")
        izq += v
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of patents (%)")
    ax.invert_yaxis()
    ax.legend(ncol=3, loc="upper center", bbox_to_anchor=(0.45, -0.3))
    guardar(fig, salida, "figure_R1_outcome_shares")


def fig_trayectorias(p, salida):
    # Figure 8: citas medias por año (edades 1-10, sin autocitas) por trayectoria y dominio
    col = f"desenlace_{VERSION_PREFERIDA}"
    edades = [f"citas_sinauto_edad_{i:02d}" for i in range(1, 11)]
    t = p.groupby(["domain", col])[edades].mean()
    fig, ejes = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
    for k, (ax, d) in enumerate(zip(ejes, DOM_ORDEN)):
        for o in ORDEN_DES:
            ax.plot(range(1, 11), t.loc[(d, o)].to_numpy(), color=COL[o] if o != "baja_persistente" else "#7f8c8d",
                    lw=1.4 if o == "despertar_tardio" else 1.0, ls="--" if o == "baja_persistente" else "-",
                    marker="o" if o == "despertar_tardio" else None, ms=2.5, label=DES[o])
        ax.set_title(DOM[d])
        ax.set_xticks([1, 2, 4, 6, 8, 10])
        ax.set_xlabel("Years after grant")
        ax.text(-0.18, 1.04, "abc"[k], transform=ax.transAxes, fontweight="bold", fontsize=9)
        ax.margins(0.04)
    ejes[0].set_ylabel("Mean citations per year")
    ejes[0].legend(loc="upper center", bbox_to_anchor=(1.65, -0.3), ncol=3)
    guardar(fig, salida, "figure_R2_citation_trajectories")


def fig_cohorte(p, salida):
    # Figure B7: porcentaje de despertar tardío por cohorte de concesión
    col = f"desenlace_{VERSION_PREFERIDA}"
    c = p.groupby(["domain", "cohorte_concesion"])[col].apply(lambda s: (s == "despertar_tardio").mean() * 100).unstack(0)
    fig, ax = plt.subplots(figsize=(3.5, 2.5))
    for d in DOM_ORDEN:
        ax.plot(c.index, c[d], color=COL_DOM[d], lw=1.1)
        ax.text(c.index.max() + 0.6, c[d].iloc[-1], DOM[d], color=COL_DOM[d], fontsize=7, va="center")
    ax.set_xlabel("Grant cohort")
    ax.set_ylabel("Late awakening (%)")
    ax.margins(0.04)
    guardar(fig, salida, "figure_A7_late_awakening_by_cohort")


ESPECS = [("todas", "reconocimiento_temprano", "Early recognition\n(all patents)"),
          ("todas", "despertar_tardio", "Late awakening\n(all patents)"),
          ("todas", "baja_persistente", "Persistent low\n(all patents)"),
          ("tardio_vs_baja", "despertar_tardio", "Late awakening vs\npersistent low"),
          ("tardio_vs_temprano", "despertar_tardio", "Late awakening vs\nearly recognition")]
TERMINOS = [("z_back", -0.15, "#4d4d4d", "s", "Backward novelty"), ("z_delta", 0.15, "#c0392b", "o", "Anticipation (ΔN)")]


def fig_coeficientes(lpm, salida):
    # Figure 9: coeficientes M3 (pp por DE) con IC 95 %, errores agrupados por patente
    filas = ["todos", "green", "biotech", "ket"]
    etiquetas = {"todos": "Pooled", **DOM}
    pref = lpm[(lpm["version"] == VERSION_PREFERIDA) & (lpm["modelo"] == "M3") & (lpm["agrupacion"] == "patente")]
    fig, ejes = plt.subplots(1, 5, figsize=(7.2, 2.7), sharey=True)
    for ax, (m, o, titulo) in zip(ejes, ESPECS):
        for t, off, c, mk, etq in TERMINOS:
            s = pref[(pref["muestra"] == m) & (pref["desenlace"] == o) & (pref["termino"] == t)].set_index("dominio").reindex(filas)
            ax.errorbar(s["estimado"], np.arange(len(filas)) + off, xerr=1.96 * s["ee"], fmt=mk, color=c, ms=3, lw=0.9, label=etq)
        ax.axvline(0, color="#999", lw=0.6, ls=":")
        ax.set_title(titulo, fontsize=7)
        ax.margins(x=0.15)
    ejes[0].set_yticks(range(len(filas)))
    ejes[0].set_yticklabels([etiquetas[d] for d in filas])
    ejes[0].invert_yaxis()
    fig.supxlabel("Percentage points per standard deviation", fontsize=8, y=-0.06)
    ejes[2].legend(loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2)
    guardar(fig, salida, "figure_R3_coefficients")


def fig_versiones(lpm, salida):
    # Figure 10: robustez de los coeficientes (muestra conjunta) en las cuatro definiciones
    vers = list(VERSIONES)
    base = lpm[(lpm["modelo"] == "M3") & (lpm["agrupacion"] == "patente") & (lpm["dominio"] == "todos")]
    fig, ejes = plt.subplots(1, 3, figsize=(7.2, 2.3), sharey=True)
    for ax, (m, o, titulo) in zip(ejes, [ESPECS[1], ESPECS[3], ESPECS[4]]):
        for t, off, c, mk, etq in TERMINOS:
            s = base[(base["muestra"] == m) & (base["desenlace"] == o) & (base["termino"] == t)].set_index("version").reindex(vers)
            ax.errorbar(s["estimado"], np.arange(len(vers)) + off, xerr=1.96 * s["ee"], fmt=mk, color=c, ms=3, lw=0.9, label=etq)
        ax.axvline(0, color="#999", lw=0.6, ls=":")
        ax.set_title(titulo, fontsize=7)
        ax.margins(x=0.15)
    ejes[0].set_yticks(range(len(vers)))
    ejes[0].set_yticklabels([VERSIONES[v] for v in vers])
    ejes[0].invert_yaxis()
    fig.supxlabel("Percentage points per standard deviation", fontsize=8, y=-0.08)
    ejes[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.38), ncol=2)
    guardar(fig, salida, "figure_R4_robustness_versions")


def figuras_reconocimiento(carpeta, salida):
    ruta = next((carpeta / n for n in ("patentes_novedad_y_reconocimiento_v3.csv",
                                       "patentes_novedad_y_reconocimiento_v2.csv") if (carpeta / n).exists()), None)
    if ruta is None:
        sys.exit(f"No se encontró patentes_novedad_y_reconocimiento_v3.csv en {carpeta}")
    col = f"desenlace_{VERSION_PREFERIDA}"
    edades = [f"citas_sinauto_edad_{i:02d}" for i in range(1, 11)]
    p = leer(ruta, usecols=["patent_id", "domain", "cohorte_concesion", "estado_panel", col, *edades])
    p = p[p["estado_panel"] == "panel_completo"]
    fig_shares(p, salida)
    fig_trayectorias(p, salida)
    fig_cohorte(p, salida)
    ruta_lpm = carpeta / "estimacion" / "coeficientes_lpm.csv"
    lpm = leer(ruta_lpm)
    fig_coeficientes(lpm, salida)
    fig_versiones(lpm, salida)


def figura_corridas(ruta_04, ruta_csv, salida):
    # Figure B6: comparación de las corridas con umbral 0,95 y 0,90 (función de dibujo del paso 04)
    spec = importlib.util.spec_from_file_location("paso04", ruta_04)
    m04 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m04)
    stats = leer(ruta_csv)
    nombres = {"dup0.95": "Threshold 0.95", "dup0.90": "Threshold 0.90"}
    stats["run"] = stats["run"].map(lambda r: nombres.get(r, r))
    stats = stats[stats["date_basis"].eq("filing") & stats["cohort"].le(HASTA_FILING) & stats["n"].ge(N_MIN_GRAFICO)]
    etiquetas = list(dict.fromkeys(stats["run"]))
    dominios = [d for d in ("green", "biotech", "ket") if d in set(stats["domain"])]
    guardar(m04.fig_corridas(stats, etiquetas, dominios, DOM), salida, "A_runs_comparison")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rama", choices=("novedad", "reconocimiento", "ambas"), default="ambas",
                    help="novedad: figuras de dinámica de la anticipación (paper JASIST); reconocimiento: figuras de "
                         "trayectorias y coeficientes (paper TFSC); ambas: todas (manuscrito conjunto).")
    ap.add_argument("--analisis", type=Path, help="Carpeta analisis_v6 del paso 03 (rama novedad).")
    ap.add_argument("--reconocimiento", type=Path,
                    help="Carpeta reconocimiento_concesion_v3 del paso 06, con la subcarpeta estimacion/ del 07 "
                         "(rama reconocimiento).")
    ap.add_argument("--script-03", type=Path, default=Path(__file__).resolve().parent / "03_comparar_cuatro_metricas_v6.py")
    ap.add_argument("--filing", type=Path, help="patentes_pareadas_filing_todos_k50.csv del paso 02 (solo para Figure B1).")
    ap.add_argument("--corridas-cohortes", type=Path, help="corridas_cohortes.csv del paso 04 (solo para Figure B6).")
    ap.add_argument("--script-04", type=Path, default=Path(__file__).resolve().parent / "04_diagnostico_familias.py")
    ap.add_argument("--salida", type=Path, default=Path("figuras_paper"))
    args = ap.parse_args()
    novedad = args.rama in ("novedad", "ambas")
    reconocimiento = args.rama in ("reconocimiento", "ambas")
    if novedad and args.analisis is None:
        ap.error("La rama novedad requiere --analisis (salida del paso 03).")
    if reconocimiento and args.reconocimiento is None:
        ap.error("La rama reconocimiento requiere --reconocimiento (salidas de los pasos 06 y 07).")
    args.salida.mkdir(parents=True, exist_ok=True)
    if novedad:
        print("Figuras de dinámica de novedad (funciones del 03 v6):")
        figuras_novedad(cargar_03(args.script_03), args.analisis, args.salida, args.filing)
        if args.corridas_cohortes is not None:
            print("Figura de comparación de corridas (función del 04):")
            estilo()  # mismo estilo con que se dibujaba en la versión de una sola rama
            figura_corridas(args.script_04, args.corridas_cohortes, args.salida)
        else:
            print("  A_runs_comparison.png omitida: falta --corridas-cohortes (salida del paso 04).")
    if reconocimiento:
        estilo()
        print("Figuras de reconocimiento (pasos 06 y 07):")
        figuras_reconocimiento(args.reconocimiento, args.salida)
    print(f"Listo. Figuras en {args.salida.resolve()}")


if __name__ == "__main__":
    main()
