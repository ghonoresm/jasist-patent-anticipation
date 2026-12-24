"""Paso 04: cruza familias del 01b con novedad y perfiles de las salidas v3.

Se corre después de 02 (y opcionalmente 03). Hace dos pruebas complementarias.

A. Comparación de corridas del paso 02 (sensibilidad). Recibe varias corridas que difieren solo en cómo
   se excluyen vecinos, por ejemplo:
     - base:   --umbral-duplicado 0.95
     - dup090: --umbral-duplicado 0.90
     - fam:    --familias familias/familias_prioridad.csv   (salida del paso 01b)
   Para cada una calcula, por dominio y cohorte de filing, mediana, media, asimetría y % en colas,
   y corre Bai-Perron. Con varias corridas compara las mismas patentes y usa umbrales de la corrida base.

B. Caracterización con la tabla de familias (--familias), sobre la corrida base:
     - % de patentes en familias, y tamaño medio, en el centro y en cada cola, por tramo;
     - mediana del Δ y Bai-Perron por cohorte para familias detectadas y casos elegibles sin grupo.
   El cruce se exporta para filing y granted. Si existe la salida del 03 v3, incorpora anticipación
   ajustada, perfil y textual_SB_candidate por patent_id, domain y date_basis.

Usa las funciones del paso 03 v3 (debe estar en la misma carpeta o indicarse con --script-03).
Figuras con títulos, ejes y leyendas en inglés.

Ejemplo
  python 04_diagnostico_familias.py \\
      --corridas resultados_novedad_fecha_exacta/v3_..._dup0.95__... resultados_novedad_fecha_exacta/v3_..._dup0.9__... \\
                 resultados_novedad_fecha_exacta/v3_..._dup0.95_fam__... \\
      --etiquetas "threshold 0.95" "threshold 0.90" "priority families" \\
      --familias familias/familias_prioridad.csv
"""

#Set-Location "<path to working folder>\Patents"
#$rdata = "<path to working folder>\Patents_2025\original_base.RData"
#$corrida = ".\resultados_novedad_fecha_exacta\v3_ambas_ambos_k50_m1000_r5_s20261130_utility_dup0.95__granted-inicio_fin__filing-1976-01-01_2018-12-31"
#python .\01b_identificar_familias.py --rdata $rdata --corrida $corrida --bancos . --salida .\familias

import argparse
import importlib.util
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd


COLORES = ("#2a6fdb", "#c2452d", "#3b8f5a", "#8a5bb5", "#9a9a92")


def cargar_03(ruta):
    spec = importlib.util.spec_from_file_location("paso03", ruta)
    modulo = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(modulo)
    return modulo


def configuracion(corrida):
    campos = ("k", "candidate_count_per_direction_draw", "replicates", "seed")
    rutas = list((corrida / "filing").glob("patentes_pareadas_filing_*.csv"))
    if len(rutas) != 1:
        raise ValueError(f"Debe haber un CSV pareado de filing en {corrida / 'filing'}.")
    datos = pd.read_csv(rutas[0], nrows=1, usecols=list(campos))
    if datos.empty or datos.isna().any().any():
        raise ValueError(f"Falta la configuración de cálculo en {rutas[0].name}.")
    return tuple(datos.loc[0, list(campos)])


def etiqueta_por_defecto(corrida):
    nombre = corrida.name
    partes = [p for p in nombre.split("_") if p.startswith(("dup", "nodup", "fam"))]
    return " ".join(partes) or nombre[-30:]


def leer_familias(ruta):
    f = pd.read_csv(ruta, dtype={"patent_id": "string", "family_id": "string"})
    for c in ("patent_id", "family_id"):
        f[c] = f[c].str.strip().replace("", pd.NA)
    if f[["patent_id", "family_id"]].isna().any().any() or f["patent_id"].duplicated().any():
        raise ValueError(f"{ruta.name}: se requiere un solo family_id válido por patent_id.")
    if "family_size" not in f:
        f["family_size"] = f.groupby("family_id")["patent_id"].transform("size")
    f["family_size"] = pd.to_numeric(f["family_size"], errors="raise").astype("Int64")
    if (f["family_size"].isna() | f["family_size"].lt(2)).any():
        raise ValueError(f"{ruta.name}: family_size debe ser un entero de 2 o más.")
    return f[["patent_id", "family_id", "family_size"]]


def leer_universo(ruta, mapa, nivel):
    universo = pd.read_csv(ruta, dtype={"patent_id": "string"})
    universo["patent_id"] = universo["patent_id"].str.strip().replace("", pd.NA)
    if universo["patent_id"].duplicated().any() or universo["patent_id"].isna().any():
        raise ValueError(f"{ruta.name}: patent_id duplicado o vacío.")
    metodo = nivel or mapa.stem.removeprefix("familias_")
    campos = [f"eligible_{n}" for n in metodo.split("_")]
    if not set(["in_metadata", *campos]) <= set(universo):
        raise ValueError("No encontré la elegibilidad del método en el universo. Indica --nivel-familias.")
    universo["family_method_eligible"] = universo[campos].eq(True).any(axis=1)
    universo = universo.drop(columns=[c for c in universo if c.startswith("eligible_")])
    return universo.rename(columns={
        "earliest": "metadata_earliest_application_date",
        "filing": "metadata_filing_date",
        "grant": "metadata_granted_date",
    })


def agregar_familias(datos, familias, universo):
    unidos = datos.merge(familias, on="patent_id", how="left", validate="m:1")
    if universo is None:
        juntos = unidos.assign(family_status="unknown_coverage")
    else:
        juntos = unidos.merge(universo, on="patent_id", how="left", validate="m:1", indicator=True)
        falta_universo = juntos.pop("_merge").eq("left_only")
        juntos["family_status"] = np.select(
            [falta_universo, ~juntos["in_metadata"].eq(True), ~juntos["family_method_eligible"].eq(True)],
            ["outside_family_universe", "not_in_metadata", "insufficient_metadata"],
            default="no_group_detected",
        )
    juntos.loc[juntos["family_id"].notna(), "family_status"] = "family_detected"
    return juntos


def exportar_cruces(m03, corrida, familias, universo, anticipacion, args):
    comun = m03.leer_comun(corrida, args.tipos, [])
    if comun is not None:
        if comun.duplicated(m03.CLAVE).any():
            raise ValueError("patentes_cuatro_metricas.csv tiene claves patent_id y domain repetidas.")
        agregar_familias(comun, familias, universo).to_csv(
            args.salida / "patentes_cuatro_metricas_con_familias.csv", index=False, encoding="utf-8-sig")
    por_reloj = []
    for reloj in m03.RELOJES:
        datos = m03.leer_reloj(corrida, reloj, args.tipos, []).assign(date_basis=reloj)
        por_reloj.append(datos)
    datos = pd.concat(por_reloj, ignore_index=True)
    del por_reloj
    detalle = agregar_familias(datos, familias, universo)
    claves = [*m03.CLAVE, "date_basis"]
    if anticipacion is not None:
        cols_03 = ["cohort", "anticipation_adj", "novelty_z", "delta_centered", "profile", "textual_SB_candidate"]
        medidas = ["backward_novelty_5y", "forward_novelty_5y"]
        v3_03 = pd.read_csv(anticipacion, usecols=[*claves, *cols_03, *medidas], dtype="string")
        for c in claves:
            v3_03[c] = v3_03[c].str.strip()
        v3_03 = v3_03.rename(columns={c: f"_{c}_03" for c in ["cohort", *medidas]})
        detalle = detalle.merge(v3_03, on=claves, how="left", validate="1:1", indicator=True)
        detalle["in_step03"] = detalle.pop("_merge").eq("both")
        anios_03 = pd.to_numeric(detalle.pop("_cohort_03"), errors="raise")
        if (detalle["in_step03"] & anios_03.ne(detalle["cohort"])).any():
            raise ValueError("Las cohortes del paso 03 no coinciden con las del 02 en el cruce.")
        for c in medidas:
            valores_03 = pd.to_numeric(detalle.pop(f"_{c}_03"), errors="raise")
            diferencias = detalle[c].sub(valores_03).abs()
            if (detalle["in_step03"] & (diferencias.isna() | diferencias.gt(1e-6))).any():
                raise ValueError("Las medidas del paso 03 corresponden a otra corrida del paso 02.")
        if not detalle["in_step03"].any():
            raise ValueError("La salida indicada del paso 03 no coincide con ninguna clave del paso 02.")
        print(f"  Paso 03: {detalle['in_step03'].sum():,} de {len(detalle):,} filas con perfil calculado.", flush=True)
    detalle.to_csv(args.salida / "patentes_novedad_con_familias_por_fecha.csv", index=False,
                   encoding="utf-8-sig")
    cobertura = (detalle.groupby(["date_basis", "domain", "family_status"]).size()
                 .rename("n").reset_index())
    cobertura.to_csv(args.salida / "cobertura_cruce_familias.csv", index=False, encoding="utf-8-sig")
    return detalle


def definir_tramos(desde, hasta):
    cortes = [(desde, 1992), (1993, 2000), (2001, 2008), (2009, hasta)]
    return [(max(a, desde), min(b, hasta)) for a, b in cortes if max(a, desde) <= min(b, hasta)]


# ---------------------------------------------------------------- A. comparación de corridas

def comparar_corridas(m03, corridas, etiquetas, desde, hasta, args, rng):
    bases, stats, bp = [], [], []
    claves = None
    for corrida, etq in zip(corridas, etiquetas):
        print(f"Corrida '{etq}': {corrida}", flush=True)
        datos = m03.leer_reloj(corrida, "filing", args.tipos, [])
        datos = datos[datos["cohort"].between(desde, hasta)]
        indice = pd.MultiIndex.from_frame(datos[m03.CLAVE])
        claves = indice if claves is None else claves.intersection(indice, sort=False)
        bases.append((etq, datos, indice))
    if claves.empty:
        raise ValueError("Las corridas no tienen patentes–dominio comunes en el rango filing seleccionado.")

    cobertura = []
    referencia = None
    referencia_fechas = None
    for etq, datos, indice in bases:
        comun = indice.isin(claves)
        control = (datos.assign(in_common_sample=comun).groupby(["domain", "cohort"])
                   .agg(n_run=("delta", "size"), n_common=("in_common_sample", "sum")).reset_index())
        cobertura.append(control.assign(run=etq))
        datos = datos.loc[comun]
        fechas = datos.set_index(m03.CLAVE)["patent_date_used"].reindex(claves)
        if referencia_fechas is None:
            referencia_fechas = fechas
        elif not referencia_fechas.equals(fechas):
            raise ValueError("Las corridas usan distintas fechas filing para las mismas patentes.")
        s, umbrales = m03.estadisticos_cohorte(datos, "filing", args.ref_desde, args.ref_hasta)
        if referencia is None:
            referencia = umbrales.set_index("domain")
            referencia.to_csv(args.salida / "umbrales_colas_corrida_base.csv", encoding="utf-8-sig")
        grupos = [datos["domain"], datos["cohort"]]
        izquierda = datos["delta"].lt(datos["domain"].map(referencia["left_tail_cut_p05"]))
        derecha = datos["delta"].gt(datos["domain"].map(referencia["right_tail_cut_p95"]))
        tasas = pd.concat([100 * izquierda.groupby(grupos).mean(), 100 * derecha.groupby(grupos).mean()], axis=1)
        tasas.columns = ["pct_left_tail", "pct_right_tail"]
        s = s.drop(columns=tasas.columns).merge(tasas.reset_index(), on=["domain", "cohort"], validate="1:1")
        stats.append(s.assign(run=etq))
        for dominio, g in s.groupby("domain"):
            g = g.sort_values("cohort")
            if len(g) < 10:
                continue
            for campo in ("median", "mean", "pct_left_tail", "pct_right_tail"):
                clave = {"domain": dominio, "date_basis": "filing", "sample": etq, "stat": campo, "run": etq}
                r, _, _ = m03.analizar_quiebres(g[campo].to_numpy(), g["cohort"].to_numpy(), clave,
                                               m03.RECORTE_TABULADO, args.max_quiebres, args.bootstrap_ar, rng)
                bp.extend(r)
        if "n_excluded_backward" in datos:
            alguno = datos["n_excluded_backward"].gt(0) | datos["n_excluded_forward"].gt(0)
            print(f"  vecinos excluidos: {100 * alguno.mean():.1f} % de las patentes con al menos uno; "
                  f"media {datos['n_excluded_backward'].mean():.3f} atrás y {datos['n_excluded_forward'].mean():.3f} adelante.",
                  flush=True)
    stats = pd.concat(stats, ignore_index=True)
    bp = pd.DataFrame(bp)
    pd.concat(cobertura, ignore_index=True).to_csv(args.salida / "cobertura_corridas.csv", index=False,
                                                   encoding="utf-8-sig")
    # Resumen de colas por tramo.
    tramos = definir_tramos(desde, hasta)
    filas = []
    for (run, dominio), g in stats.groupby(["run", "domain"], sort=False):
        for a, b in tramos:
            h = g[g["cohort"].between(a, b)]
            if h.empty:
                continue
            filas.append({"run": run, "domain": dominio, "period": f"{a}-{b}", "median_of_medians": h["median"].median(),
                          "mean_of_means": h["mean"].mean(), "mean_abs_skew": h["skew"].abs().mean(),
                          "mean_pct_left_tail": h["pct_left_tail"].mean(),
                          "mean_pct_right_tail": h["pct_right_tail"].mean(), "mean_p05": h["p05"].mean(),
                          "mean_p95": h["p95"].mean()})
    return stats, bp, pd.DataFrame(filas)


# ---------------------------------------------------------------- B. caracterización con familias

def caracterizar(m03, detalle, desde, hasta, args, rng):
    datos = detalle.loc[detalle["date_basis"].eq("filing") & detalle["cohort"].between(desde, hasta)].copy()
    elegibles = datos["family_status"].isin(["family_detected", "no_group_detected"])
    excluidas = (~elegibles).sum()
    print(f"  Caracterización filing: {elegibles.sum():,} con estado comparable; "
          f"{excluidas:,} con cobertura o metadatos insuficientes.", flush=True)
    if not elegibles.any():
        return None
    _, umbrales = m03.estadisticos_cohorte(datos, "filing", args.ref_desde, args.ref_hasta)
    u = umbrales.set_index("domain")
    datos = datos.loc[elegibles].copy()
    datos["in_family"] = datos["family_id"].notna()
    datos["family_size_for_summary"] = datos["family_size"].fillna(1)
    datos["group"] = np.select(
        [datos["delta"] < datos["domain"].map(u["left_tail_cut_p05"]),
         datos["delta"] > datos["domain"].map(u["right_tail_cut_p95"])], ["left_tail", "right_tail"], "center")
    tramos = definir_tramos(desde, hasta)
    datos["period"] = pd.cut(datos["cohort"], [a - 1 for a, _ in tramos] + [tramos[-1][1]],
                             labels=[f"{a}-{b}" for a, b in tramos])
    por_grupo = (datos.groupby(["domain", "period", "group"], observed=True)
                 .agg(n=("delta", "size"), pct_in_family=("in_family", lambda s: 100 * s.mean()),
                      mean_family_size=("family_size_for_summary", "mean"), median_delta=("delta", "median"))
                 .reset_index())
    # Riesgo relativo: % de la cola entre patentes en familia vs sin familia.
    riesgo = []
    for (dominio, periodo), g in datos.groupby(["domain", "period"], observed=True):
        for cola in ("left_tail", "right_tail"):
            en_fam = g.loc[g["in_family"], "group"].eq(cola).mean()
            sin_fam = g.loc[~g["in_family"], "group"].eq(cola).mean()
            riesgo.append({"domain": dominio, "period": periodo, "tail": cola,
                           "pct_tail_family_members": 100 * en_fam, "pct_tail_singletons": 100 * sin_fam,
                           "relative_risk": en_fam / sin_fam if sin_fam > 0 else np.nan})
    serie = (datos.groupby(["domain", "cohort", "in_family"])["delta"]
             .agg(n="size", median="median", mean="mean").reset_index())
    # Bai-Perron solo con patentes sin familia y solo con patentes en familias.
    bp = []
    dominios = [d for d in m03.DOMINIOS if d in datos["domain"].unique()]
    for nombre, sub in (("no family detected", datos[~datos["in_family"]]), ("family members only", datos[datos["in_family"]])):
        cuenta = sub.groupby(["domain", "cohort"]).size()
        if cuenta.empty or cuenta.min() < 30:
            print(f"  Aviso: '{nombre}' tiene cohortes con menos de 30 patentes; Bai-Perron puede ser inestable.",
                  flush=True)
        if sub.empty:
            continue
        r, _, _ = m03.correr_bp(sub, "filing", dominios, desde, hasta, ("median", "mean"),
                                [m03.RECORTE_TABULADO], nombre, args, rng)
        bp.append(pd.DataFrame(r))
    resumen = (datos.groupby("domain").agg(n=("delta", "size"), pct_in_family=("in_family", lambda s: 100 * s.mean()),
                                           mean_family_size_members=("family_size", lambda s: s[s > 1].mean()))
               .reset_index())
    return por_grupo, pd.DataFrame(riesgo), serie, (pd.concat(bp, ignore_index=True) if bp else pd.DataFrame()), resumen


# ---------------------------------------------------------------- figuras (en inglés)

def _limpiar(ax):
    for lado in ("top", "right"):
        ax.spines[lado].set_visible(False)


def fig_corridas(stats, etiquetas, dominios, nombres):
    fig, ejes = plt.subplots(3, len(dominios), figsize=(6.2 * len(dominios), 9.0), squeeze=False, sharex=True)
    for j, dominio in enumerate(dominios):
        for k, etq in enumerate(etiquetas):
            s = stats[(stats["domain"] == dominio) & (stats["run"] == etq)]
            color = COLORES[k % len(COLORES)]
            ejes[0, j].plot(s["cohort"], s["median"], "-", color=color, lw=1.8, label=etq)
            ejes[1, j].plot(s["cohort"], s["pct_left_tail"], "-", color=color, lw=1.6, label=etq)
            ejes[2, j].plot(s["cohort"], s["pct_right_tail"], "-", color=color, lw=1.6, label=etq)
        ejes[0, j].set_title(nombres[dominio], loc="left", fontweight="bold")
        ejes[0, j].axhline(0, color="#555", lw=0.8)
        for i in (1, 2):
            ejes[i, j].axhline(5, color="#555", lw=0.8, ls="--")
        ejes[2, j].set_xlabel("Filing cohort")
        for i in range(3):
            _limpiar(ejes[i, j])
    ejes[0, 0].set_ylabel("Median ΔN")
    ejes[1, 0].set_ylabel("Left tail (% of cohort)")
    ejes[2, 0].set_ylabel("Right tail (% of cohort)")
    h, l = ejes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=8, loc="lower center", ncol=len(etiquetas))
    fig.suptitle("Anticipation (ΔN) by filing cohort under alternative neighbor-exclusion rules", x=0.01, ha="left",
                 fontsize=10, fontweight="bold")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    return fig


def fig_familias(serie, riesgo, dominios, nombres):
    fig, ejes = plt.subplots(2, len(dominios), figsize=(6.2 * len(dominios), 7.0), squeeze=False)
    for j, dominio in enumerate(dominios):
        ax = ejes[0, j]
        for en_fam, color, etq in ((False, COLORES[0], "No family detected"), (True, COLORES[1], "Family members")):
            s = serie[(serie["domain"] == dominio) & (serie["in_family"] == en_fam) & (serie["n"] >= 30)]
            ax.plot(s["cohort"], s["median"], "-", color=color, lw=1.8, label=etq)
        ax.axhline(0, color="#555", lw=0.8)
        ax.set_title(nombres[dominio], loc="left", fontweight="bold")
        ax.set_xlabel("Filing cohort")
        ax.set_ylabel("Median ΔN")
        ax.legend(frameon=False, fontsize=8)
        _limpiar(ax)
        ax = ejes[1, j]
        r = riesgo[riesgo["domain"] == dominio]
        periodos = list(dict.fromkeys(r["period"].astype(str)))
        x = np.arange(len(periodos))
        for k, (cola, etq) in enumerate((("left_tail", "Left tail"), ("right_tail", "Right tail"))):
            rr = r[r["tail"] == cola].set_index(r[r["tail"] == cola]["period"].astype(str)).reindex(periodos)
            ax.bar(x + (k - 0.5) * 0.38, rr["relative_risk"], 0.38, color=COLORES[1 + k], label=etq)
        ax.axhline(1, color="#555", lw=0.8, ls="--")
        ax.set_xticks(x, periodos)
        ax.set_xlabel("Filing period")
        ax.set_ylabel("Tail share: family / no family detected")
        ax.legend(frameon=False, fontsize=8)
        _limpiar(ax)
    fig.suptitle("Detected families and the ΔN tails", x=0.01, ha="left", fontsize=10, fontweight="bold")
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------- principal

def main():
    for flujo in (sys.stdout, sys.stderr):
        if hasattr(flujo, "reconfigure"):
            flujo.reconfigure(errors="backslashreplace")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--corridas", type=Path, nargs="+", required=True,
                        help="Corridas del paso 02 v3 (la primera es la base).")
    parser.add_argument("--etiquetas", nargs="+", help="Nombre de cada corrida en tablas y figuras (en inglés).")
    parser.add_argument("--familias", type=Path, help="Salida del paso 01b (patent_id, family_id, family_size).")
    parser.add_argument("--universo-familias", type=Path,
                        help="Por defecto, universo_familias.csv junto al mapa de familias.")
    parser.add_argument("--nivel-familias", help="Solo si el nombre del mapa no identifica el método del 01b.")
    parser.add_argument("--anticipacion", type=Path,
                        help="CSV del paso 03. Por defecto se busca en analisis_v3 de la primera corrida.")
    parser.add_argument("--salida", type=Path, default=Path("diagnostico_familias"))
    parser.add_argument("--script-03", type=Path, default=Path(__file__).resolve().parent / "03_comparar_cuatro_metricas_v6.py")
    parser.add_argument("--tipos", default="utility")
    parser.add_argument("--desde", type=int, default=1985)
    parser.add_argument("--hasta-filing", type=int, help="Última cohorte (por defecto, el rango limpio del paso 03 en la corrida base).")
    parser.add_argument("--umbral-caida", type=float, default=0.85)
    parser.add_argument("--ref-desde", type=int, default=1985)
    parser.add_argument("--ref-hasta", type=int, default=2005)
    parser.add_argument("--max-quiebres", type=int, default=5)
    parser.add_argument("--bootstrap-ar", type=int, default=999)
    parser.add_argument("--semilla", type=int, default=20261201)
    args = parser.parse_args()
    args.tipos = ["utility" if t.strip().lower() == "utility" else t.strip().upper()
                  for t in args.tipos.split(",") if t.strip()]
    etiquetas = args.etiquetas or [etiqueta_por_defecto(c) for c in args.corridas]
    if len(etiquetas) != len(args.corridas) or len(set(etiquetas)) != len(etiquetas):
        parser.error("--etiquetas debe tener un nombre distinto por corrida.")
    if not args.script_03.is_file():
        parser.error(f"No encuentro el paso 03 v3 en {args.script_03}. Usa --script-03.")
    if (args.universo_familias is not None or args.anticipacion is not None) and args.familias is None:
        parser.error("--universo-familias y --anticipacion requieren --familias.")

    try:
        m03 = cargar_03(args.script_03)
        corridas = [c.resolve() for c in args.corridas]
        if len(corridas) > 1 and len({configuracion(c) for c in corridas}) != 1:
            raise ValueError("Las corridas usan distinto k, stock, réplicas o semilla. Revisa la comparación.")
        args.salida.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(args.semilla)

        base = m03.leer_reloj(corridas[0], "filing", args.tipos, [])
        hasta, motivo = m03.rango_limpio(base, m03.leer_cobertura(corridas[0]), args)
        print(f"Rango filing: {args.desde}-{hasta} ({motivo}).", flush=True)
        del base

        stats, bp, colas = comparar_corridas(m03, corridas, etiquetas, args.desde, hasta, args, rng)
        stats.to_csv(args.salida / "corridas_cohortes.csv", index=False, encoding="utf-8-sig", float_format="%.8f")
        bp.to_csv(args.salida / "corridas_bai_perron.csv", index=False, encoding="utf-8-sig", float_format="%.6f")
        colas.to_csv(args.salida / "corridas_colas_por_tramo.csv", index=False, encoding="utf-8-sig", float_format="%.6f")
        dominios = [d for d in m03.DOMINIOS if d in stats["domain"].unique()]
        figuras = [("A_runs_comparison", fig_corridas(stats, etiquetas, dominios, m03.DOMINIOS))]

        if args.familias is not None:
            print("Caracterizando familias en la corrida base...", flush=True)
            familias = leer_familias(args.familias)
            default_universo = args.familias.with_name("universo_familias.csv")
            ruta_universo = args.universo_familias or (default_universo if default_universo.is_file() else None)
            universo = leer_universo(ruta_universo, args.familias, args.nivel_familias) if ruta_universo else None
            if universo is None:
                print("  Sin universo del 01b: los IDs ausentes del mapa quedan con cobertura desconocida.", flush=True)
            default_03 = corridas[0] / "analisis_v3" / "medida_anticipacion_por_patente.csv"
            anticipacion = args.anticipacion or (default_03 if default_03.is_file() else None)
            if anticipacion is None:
                print("  Sin CSV de anticipación del paso 03: se cruzan las medidas del paso 02.", flush=True)
            detalle = exportar_cruces(m03, corridas[0], familias, universo, anticipacion, args)
            diagnostico = caracterizar(m03, detalle, args.desde, hasta, args, rng)
            if diagnostico is not None:
                por_grupo, riesgo, serie, bp_fam, resumen = diagnostico
                tablas = {"familias_por_grupo": por_grupo, "familias_riesgo_colas": riesgo,
                          "familias_serie_mediana": serie, "familias_bai_perron": bp_fam,
                          "familias_resumen": resumen}
                for nombre, tabla in tablas.items():
                    tabla.to_csv(args.salida / f"{nombre}.csv", index=False,
                                 encoding="utf-8-sig", float_format="%.8f")
                figuras.append(("B_family_diagnostics", fig_familias(serie, riesgo, dominios, m03.DOMINIOS)))
                print(resumen.round(2).to_string(index=False))

        with PdfPages(args.salida / "family_diagnostics.pdf") as pdf:
            for nombre, figura in figuras:
                pdf.savefig(figura)
                figura.savefig(args.salida / f"{nombre}.png", dpi=200)
                plt.close(figura)

        print("\nQuiebres por corrida (mediana y media, recorte 0,15):")
        if bp.empty:
            print("  Menos de 10 cohortes comparables por dominio; Bai-Perron no se estimó.")
        else:
            vista = bp[bp["stat"].isin(["median", "mean"])][["run", "domain", "stat", "boot_p_UDmax", "breaks_reported"]]
            print(vista.to_string(index=False))
        ultimo = colas["period"].iloc[-1] if len(colas) else ""
        print(f"\nColas promedio en el último tramo {ultimo} (% por cohorte):")
        print(colas[colas["period"] == ultimo][["run", "domain", "mean_pct_left_tail",
                                                              "mean_pct_right_tail", "mean_abs_skew"]]
              .round(3).to_string(index=False))
        print(f"\nResultados: {args.salida.resolve()}", flush=True)
    except (KeyError, OSError, ValueError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
