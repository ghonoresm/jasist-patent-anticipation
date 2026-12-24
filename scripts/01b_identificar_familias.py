"""Paso 01b: construye mapas de familias para las patentes del paso 02 v3.

El objetivo es detectar grupos que podrían afectar la similitud entre patentes cercanas. Este
script construye tres mapas, y también exporta su unión si se solicita más de uno:

1. continuidad (el más preciso, opcional): relaciones explícitas de PatentsView.
   Requiere descargar g_us_related_documents.tsv (relaciones de continuidad) y g_application.tsv
   (número de solicitud -> patent_id) desde https://patentsview.org/download/data-download-tables.
   Une mediante el número de solicitud y conserva los enlaces intermedios externos al banco.
2. prioridad (por defecto, aproximación): patentes que comparten la fecha más temprana registrada
   (patent_earliest_application_date) y al menos un inventor (inventors.inventor_id).
   Solo se forman grupos donde al menos una patente reclama una prioridad anterior a su propia
   solicitud (earliest < filing); dos solicitudes originales del mismo inventor el mismo día no se unen
   salvo --unir-mismo-dia.
3. equipo (amplio, para sensibilidad): mismo primer titular (assignees.assignee_id) y al menos un
   inventor en común, con solicitudes a no más de --ventana-equipo años. No es una familia legal:
   captura carteras del mismo equipo, análogo a excluir autocitas.

Entrada principal: --rdata original_base.RData --corrida <carpeta del paso 02 v3>.
Usa Rscript para leer el objeto base y entrega a Python solo los campos y las patentes necesarios.
--bancos añade los IDs de los bancos NPZ, incluidos los que solo podrían aparecer como vecinos.
También admite --bases con las columnas de PatentsView (CSV, XLSX o Parquet; una fila por
patente con listas separadas por "; ", o varias filas por patente). Columnas usadas:
  patent_id, patent_earliest_application_date, application.filing_date, application.application_id,
  inventors.inventor_id, assignees.assignee_id, assignees.assignee_sequence.

Salidas (carpeta --salida, por defecto ./familias):
  familias_<nivel>.csv     patent_id, family_id, family_size  -> usar en el paso 02 con --familias
  universo_familias.csv    cruce con la base, fechas, disponibilidad y elegibilidad por método
  resumen_familias.csv      tamaño de familias y % de patentes en familias, por nivel y año de solicitud
  diagnostico_prioridad.csv cobertura de la fecha más temprana y proporción anterior al filing por año

Ejemplos
  python 01b_identificar_familias.py --rdata original_base.RData --corrida <corrida v3> --bancos .
  python 01b_identificar_familias.py --bases base_green.csv base_biotech.csv
  python 01b_identificar_familias.py --bases base_*.parquet --niveles prioridad,equipo
  python 01b_identificar_familias.py --bases base_*.csv --niveles continuidad,prioridad \\
      --continuidad g_us_related_documents.tsv --aplicaciones g_application.tsv

Luego:
  python 02_novedad_bidireccional_fecha_exacta_v3.py --carpeta <embeddings> --familias familias/familias_prioridad.csv
  python 03_comparar_cuatro_metricas_v3.py --corrida <corrida nueva>
  python 04_diagnostico_familias.py --corridas <corrida dup0.95> <corrida dup0.90> <corrida fam> \\
      --familias familias/familias_prioridad.csv
"""

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd


COLUMNAS = {
    "patent_id": "patent_id",
    "earliest": "patent_earliest_application_date",
    "filing": "application.filing_date",
    "application_id": "application.application_id",
    "inventor": "inventors.inventor_id",
    "assignee": "assignees.assignee_id",
    "assignee_sequence": "assignees.assignee_sequence",
    "grant": "patent_date",
}
NIVELES = ("continuidad", "prioridad", "equipo")
BANCOS = (
    "embeddings_patent_abstracts_green_p1.npz",
    "embeddings_patent_abstracts_green_p2.npz",
    "embeddings_patents_biotech.npz",
)
LECTOR_R = r"""
args <- commandArgs(trailingOnly = TRUE)
origen <- args[1L]
objeto <- args[2L]
ruta_ids <- args[3L]
salida <- args[4L]
campos <- args[-(1:4)]
entorno <- new.env(parent = emptyenv())
message("Cargando ", basename(origen), " en R...")
load(origen, envir = entorno)
if (!exists(objeto, envir = entorno, inherits = FALSE)) stop("No existe el objeto ", objeto)
datos <- get(objeto, envir = entorno, inherits = FALSE)
if (!is.data.frame(datos) || !"patent_id" %in% names(datos)) stop("Se requiere un data.frame con patent_id")
ids <- trimws(as.character(datos$patent_id))
ids <- sub("\\.0$", "", ids)
ids <- sub("^0+(?=[0-9]+$)", "", ids, perl = TRUE)
buscados <- readLines(ruta_ids, encoding = "UTF-8")
filas <- !is.na(ids) & ids %in% buscados
seleccion <- as.data.frame(datos[, intersect(campos, names(datos)), drop = FALSE])[filas, , drop = FALSE]
message("RData: ", sum(filas), " filas extraídas de ", nrow(datos))
utils::write.table(seleccion, salida, sep = ",", row.names = FALSE, na = "", fileEncoding = "UTF-8",
                   qmethod = "double")
"""


# ---------------------------------------------------------------- utilidades

class UnionFind:
    def __init__(self):
        self.padre = {}

    def buscar(self, x):
        padre = self.padre
        padre.setdefault(x, x)
        raiz = x
        while padre[raiz] != raiz:
            raiz = padre[raiz]
        while padre[x] != raiz:
            padre[x], x = raiz, padre[x]
        return raiz

    def unir(self, a, b):
        ra, rb = self.buscar(a), self.buscar(b)
        if ra != rb:
            self.padre[rb] = ra

    def unir_grupo(self, miembros):
        miembros = list(miembros)
        for otro in miembros[1:]:
            self.unir(miembros[0], otro)


def normalizar_id(serie):
    """Clave auxiliar. El CSV final conserva el ID literal usado en los bancos o en v3."""
    s = serie.astype("string").str.strip().str.replace(r"\.0$", "", regex=True)
    return s.str.replace(r"^0+(?=[0-9]+$)", "", regex=True).replace("", pd.NA)


def normalizar_solicitud(serie):
    """'05/540240' -> '05540240'; deja solo dígitos."""
    return serie.astype("string").str.replace(r"[^0-9]", "", regex=True).replace("", pd.NA)


def separar(serie):
    return serie.astype("string").str.split(r"\s*;\s*")


def leer_base(ruta):
    sufijo = ruta.suffix.lower()
    if sufijo in (".xlsx", ".xls"):
        datos = pd.read_excel(ruta, dtype=str)
    elif sufijo == ".parquet":
        datos = pd.read_parquet(ruta)
    else:
        cabecera = pd.read_csv(ruta, nrows=0, sep=None, engine="python").columns
        usar = [c for c in COLUMNAS.values() if c in cabecera]
        separador = "\t" if ruta.suffix.lower() == ".tsv" else ","
        if "patent_id" not in pd.read_csv(ruta, nrows=0, sep=separador).columns:
            separador = None
        datos = pd.read_csv(ruta, usecols=usar, dtype="string", sep=separador,
                            engine="python" if separador is None else "c", encoding="utf-8-sig")
    faltan = [COLUMNAS[c] for c in ("patent_id", "inventor") if COLUMNAS[c] not in datos]
    if faltan:
        raise ValueError(f"{ruta.name}: faltan columnas {faltan}.")
    datos = datos[[c for c in COLUMNAS.values() if c in datos]].copy()
    datos.columns = [k for k, v in COLUMNAS.items() if v in datos.columns]
    return datos


def ids_v3(corrida, bancos):
    partes = []
    for reloj in ("filing", "granted"):
        rutas = sorted((corrida / reloj).glob(f"patentes_pareadas_{reloj}_*.csv"))
        if len(rutas) != 1:
            raise ValueError(f"Debe haber un CSV pareado de {reloj} en {corrida / reloj}.")
        partes.append(pd.read_csv(rutas[0], usecols=["patent_id"], dtype="string")["patent_id"])
    focales = pd.concat(partes, ignore_index=True).str.strip().drop_duplicates()
    partes = [focales]
    if bancos is not None:
        rutas = [bancos / nombre for nombre in BANCOS if (bancos / nombre).is_file()]
        if not rutas:
            raise ValueError(f"No encontré los NPZ del paso 02 en {bancos}.")
        if sum(ruta.name.startswith("embeddings_patent_abstracts_green_") for ruta in rutas) == 1:
            raise ValueError("El banco green requiere las dos partes, p1 y p2.")
        # Mismo formato de NPZ local de confianza que usa el paso 02.
        for ruta in rutas:
            with np.load(ruta, allow_pickle=True) as banco:
                partes.append(pd.Series(banco["patent_id"].astype(str), dtype="string").str.strip())
    literal = pd.concat(partes, ignore_index=True).drop_duplicates().dropna()
    ids = pd.DataFrame({"patent_id_v3": literal, "patent_id": normalizar_id(literal)}).dropna()
    if ids.empty or ids["patent_id"].duplicated().any():
        raise ValueError("El universo está vacío o tiene variantes del mismo ID tras normalizar.")
    ids["is_v3_focal"] = ids["patent_id_v3"].isin(focales)
    if bancos is not None:
        ids_banco = pd.concat(partes[1:], ignore_index=True)
        faltan = ids["is_v3_focal"] & ~ids["patent_id_v3"].isin(ids_banco)
        if faltan.any():
            raise ValueError(f"Los bancos indicados no cubren {faltan.sum():,} IDs focales de la corrida.")
    print(f"  Universo: {len(ids):,} IDs, con {ids['is_v3_focal'].sum():,} focales de v3.", flush=True)
    return ids


def leer_rdata(ruta, objeto, ids, rscript):
    ejecutable = str(rscript) if rscript else shutil.which("Rscript")
    if ejecutable is None and os.name == "nt":
        instalacion = Path(os.environ.get("ProgramFiles", r"C:\Program Files")) / "R"
        candidatos = list(instalacion.glob("R-*/bin/Rscript.exe"))
        if candidatos:
            ejecutable = str(max(candidatos, key=lambda p: p.stat().st_mtime))
    if ejecutable is None:
        raise ValueError("No encontré Rscript. Indica --rscript con la ruta a Rscript.exe de tu instalación de R.")
    with TemporaryDirectory() as temporal:
        carpeta = Path(temporal)
        lector, ruta_ids, salida = (carpeta / n for n in ("extraer.R", "ids.txt", "metadatos.csv"))
        lector.write_text(LECTOR_R, encoding="utf-8")
        ruta_ids.write_text("\n".join(ids) + "\n", encoding="utf-8")
        comando = [ejecutable, "--vanilla", str(lector), str(ruta.resolve()), objeto,
                   str(ruta_ids), str(salida), *COLUMNAS.values()]
        if subprocess.run(comando, check=False).returncode != 0:
            raise ValueError("Rscript no pudo extraer los metadatos. Revisa el error de R mostrado arriba.")
        return leer_base(salida)


def consolidar(bases):
    """Una fila por patente: listas únicas de inventores y titulares; primer titular aparte."""
    d = pd.concat(bases, ignore_index=True)
    d["patent_id"] = normalizar_id(d["patent_id"])
    d = d.dropna(subset=["patent_id"])
    for c in ("earliest", "filing", "grant"):
        d[c] = pd.to_datetime(d[c], format="%Y-%m-%d", errors="coerce") if c in d else pd.NaT
    inventores = separar(d["inventor"]).explode().str.strip()
    inventores = inventores[inventores.notna() & (inventores != "")]
    inv = inventores.groupby(d.loc[inventores.index, "patent_id"].to_numpy()).agg(lambda s: sorted(set(s)))
    if "assignee" in d:
        tit = separar(d["assignee"])
        primero = tit.str[0].str.strip()
        if "assignee_sequence" in d:
            secuencias = separar(d["assignee_sequence"])
            longitud = tit.str.len().astype("Int32").fillna(0)
            n_secuencias = secuencias.str.len().astype("Int32").fillna(0)
            alineadas = longitud.eq(n_secuencias) & longitud.gt(1)
            for i, ids, posiciones in zip(d.index[alineadas], tit[alineadas], secuencias[alineadas]):
                orden = pd.to_numeric(posiciones, errors="coerce")
                if np.isfinite(orden).all() and np.count_nonzero(orden == orden.min()) == 1:
                    primero.at[i] = ids[orden.argmin()].strip()
            secuencia = pd.to_numeric(d["assignee_sequence"], errors="coerce")
            primero = primero.mask(longitud.eq(1) & secuencia.gt(0).fillna(False))
        primer = primero.replace("", pd.NA).groupby(d["patent_id"]).first()
    else:
        primer = pd.Series(dtype="string")
    agg = {"earliest": "min", "filing": "min", "grant": "min"}
    if "application_id" in d:
        agg["application_id"] = "first"
    grupos = d.groupby("patent_id", sort=False)
    base = grupos.agg(agg)
    repetidas = d["patent_id"].duplicated(keep=False)
    for c in ("earliest", "filing", "grant"):
        conflicto = d.loc[repetidas].groupby("patent_id")[c].nunique().gt(1)
        base[f"conflict_{c}"] = base.index.isin(conflicto.index[conflicto])
        base.loc[base[f"conflict_{c}"], c] = pd.NaT
    base["inventors"] = inv.reindex(base.index)
    base["first_assignee"] = primer.reindex(base.index)
    if "application_id" in base:
        base["application_number"] = normalizar_solicitud(base["application_id"])
    base["has_inventor"] = base["inventors"].notna()
    base["eligible_prioridad"] = (base["has_inventor"] & base["earliest"].notna() &
                                  base["filing"].notna() & base["earliest"].le(base["filing"]))
    base["eligible_equipo"] = base["has_inventor"] & base["filing"].notna() & base["first_assignee"].notna()
    base["claims_earlier_priority"] = base["earliest"] < base["filing"]
    return base.reset_index()


# ---------------------------------------------------------------- niveles

def nivel_prioridad(base, unir_mismo_dia):
    """Une patentes con la misma fecha de prioridad y al menos un inventor en común."""
    d = base.loc[base["eligible_prioridad"], ["patent_id", "earliest", "inventors",
                                              "claims_earlier_priority"]].explode("inventors")
    claves = ["earliest", "inventors"]
    d = d.loc[d.duplicated(claves, keep=False)]
    uf = UnionFind()
    grupos = d.groupby(["earliest", "inventors"])
    n_grupos = 0
    for _, g in grupos:
        if len(g) < 2:
            continue
        if not unir_mismo_dia and not g["claims_earlier_priority"].any():
            continue
        uf.unir_grupo(g["patent_id"].unique())
        n_grupos += 1
    print(f"  prioridad: {n_grupos:,} grupos (fecha de prioridad, inventor) con 2 o más patentes.", flush=True)
    return uf


def nivel_equipo(base, ventana_anios):
    """Mismo primer titular y al menos un inventor en común, solicitudes a <= ventana años (encadenado)."""
    campos = ["patent_id", "first_assignee", "inventors", "filing"]
    d = base.loc[base["eligible_equipo"], campos].explode("inventors").sort_values(["filing", "patent_id"])
    uf = UnionFind()
    limite = pd.Timedelta(days=int(round(365.25 * ventana_anios)))
    anterior = d.groupby(["first_assignee", "inventors"], sort=False)[["patent_id", "filing"]].shift()
    cerca = d["filing"].sub(anterior["filing"]).le(limite)
    for a, b in zip(d.loc[cerca, "patent_id"], anterior.loc[cerca, "patent_id"]):
        uf.unir(a, b)
    n_pares = cerca.sum()
    print(f"  equipo: {n_pares:,} uniones (titular, inventor, <= {ventana_anios:g} años).", flush=True)
    return uf


def _buscar_columna(columnas, opciones, ruta):
    for o in opciones:
        for c in columnas:
            if c.lower() == o:
                return c
    for o in opciones:
        for c in columnas:
            if o in c.lower():
                return c
    raise ValueError(f"{ruta.name}: no encontré una columna como {opciones}. Columnas: {list(columnas)}")


def nivel_continuidad(base, ruta_rel, ruta_app, tipos):
    """Relaciones de continuidad de PatentsView: hijo (patent_id) -> documento relacionado (solicitud o patente)."""
    if ruta_rel is None or ruta_app is None:
        raise ValueError("El nivel continuidad requiere --continuidad y --aplicaciones (tablas de PatentsView).")
    cab = pd.read_csv(ruta_rel, sep="\t", nrows=0).columns
    c_pat = _buscar_columna(cab, ["patent_id"], ruta_rel)
    c_num = _buscar_columna(cab, ["related_doc_number", "doc_number", "number"], ruta_rel)
    c_tipo = None
    try:
        c_tipo = _buscar_columna(cab, ["related_doc_type", "relationship", "doc_type", "type"], ruta_rel)
    except ValueError:
        if tipos:
            raise ValueError(f"{ruta_rel.name}: falta la columna que identifica el tipo de relación.")
    columnas_min = {c.lower(): c for c in cab}
    c_pais = columnas_min.get("related_doc_country")
    usar = [c for c in (c_pat, c_num, c_tipo, c_pais) if c]
    rel = pd.read_csv(ruta_rel, sep="\t", usecols=usar, dtype=str)
    rel["hijo"] = normalizar_id(rel[c_pat])
    if c_pais is not None:
        rel = rel[rel[c_pais].astype("string").str.strip().str.upper().eq("US").fillna(False)]
    if c_tipo and tipos:
        patron = "|".join(re.escape(t) for t in tipos)
        antes = len(rel)
        rel = rel[rel[c_tipo].astype(str).str.lower().str.contains(patron, na=False)]
        print(f"  continuidad: {len(rel):,} de {antes:,} relaciones con tipo en {tipos}.", flush=True)
    numero_rel = rel[c_num].astype("string").str.strip()
    # Los identificadores de aplicación se cruzan como series y números, sin letras ni sufijos.
    num = normalizar_solicitud(numero_rel.where(numero_rel.str.fullmatch(r"[0-9/ ,\-]+")))

    cab_a = pd.read_csv(ruta_app, sep="\t", nrows=0).columns
    a_pat = _buscar_columna(cab_a, ["patent_id"], ruta_app)
    a_app = _buscar_columna(cab_a, ["application_id", "application_number"], ruta_app)
    app = pd.read_csv(ruta_app, sep="\t", usecols=[a_pat, a_app], dtype=str)
    app["num"] = normalizar_solicitud(app[a_app])
    app["patent_id"] = normalizar_id(app[a_pat])
    app = app.dropna(subset=["num", "patent_id"]).drop_duplicates(["num", "patent_id"])
    unicas = app.loc[~app["num"].duplicated(keep=False)]
    solicitud_a_patente = unicas.set_index("num")["patent_id"]

    # Cruce por número de solicitud. Un número sin enlace verificado no se convierte en patent_id.
    madre = num.map(solicitud_a_patente)
    rel["madre"] = madre
    rel = rel.dropna(subset=["hijo", "madre"]).loc[lambda t: t["madre"] != t["hijo"]]
    uf = UnionFind()
    for a, b in zip(rel["hijo"], rel["madre"]):
        uf.unir(a, b)
    print(f"  continuidad: {len(rel):,} pares hijo-madre enlazados por solicitud.", flush=True)
    # Construir el grafo antes de restringirlo a patentes del banco conserva puentes externos.
    base["eligible_continuidad"] = base["patent_id"].isin(unicas["patent_id"]) | base["patent_id"].isin(uf.padre)
    return uf


# ---------------------------------------------------------------- salidas

def a_familias(uf, ids):
    raices = pd.Series([uf.buscar(p) if p in uf.padre else None for p in ids], index=ids, dtype="object")
    tam = raices.map(raices.value_counts())
    fam = raices.where(tam >= 2)
    codigo = pd.Series(pd.factorize(fam)[0], index=ids)
    salida = pd.DataFrame({"patent_id": ids, "family_id": codigo.to_numpy(),
                           "family_size": tam.fillna(1).astype(int).to_numpy()})
    salida = salida[salida["family_id"] >= 0].copy()
    salida["family_id"] = "F" + salida["family_id"].astype(str)
    return salida


def escribir_universo(base, ids, niveles, salida):
    columnas = ["patent_id", "earliest", "filing", "grant", "application_number",
                "has_inventor", "first_assignee", "claims_earlier_priority",
                "conflict_earliest", "conflict_filing", "conflict_grant",
                *(f"eligible_{nivel}" for nivel in niveles)]
    base = base.reindex(columns=columnas)
    if ids is None:
        ids = base[["patent_id"]].assign(patent_id_v3=base["patent_id"], is_v3_focal=False)
    cruzada = ids.merge(base, on="patent_id", how="left", validate="1:1", indicator=True)
    cruzada["in_metadata"] = cruzada.pop("_merge").eq("both")
    for nivel in niveles:
        columna = f"eligible_{nivel}"
        cruzada[columna] = cruzada[columna].eq(True)
    cruzada = cruzada.drop(columns="patent_id").rename(columns={"patent_id_v3": "patent_id"})
    cruzada.to_csv(salida / "universo_familias.csv", index=False, encoding="utf-8-sig",
                    date_format="%Y-%m-%d")
    print(f"  Cruce con metadatos: {cruzada['in_metadata'].sum():,} de {len(cruzada):,} IDs.", flush=True)


def resumen(base, familias, nivel):
    d = base[["patent_id", "filing"]].merge(familias, on="patent_id", how="left")
    d["in_family"] = d["family_id"].notna()
    d["filing_year"] = d["filing"].dt.year
    por_anio = (d.groupby("filing_year").agg(n=("patent_id", "size"), pct_in_family=("in_family", "mean"),
                                             mean_family_size=("family_size", "mean"))
                .reset_index())
    por_anio["pct_in_family"] *= 100
    total = pd.DataFrame([{"filing_year": "all", "n": len(d), "pct_in_family": 100 * d["in_family"].mean(),
                           "mean_family_size": d["family_size"].mean()}])
    return pd.concat([total, por_anio], ignore_index=True).assign(level=nivel)


def main():
    for flujo in (sys.stdout, sys.stderr):
        if hasattr(flujo, "reconfigure"):
            flujo.reconfigure(errors="backslashreplace")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    entrada = parser.add_mutually_exclusive_group(required=True)
    entrada.add_argument("--rdata", type=Path, help="Archivo original_base.RData.")
    entrada.add_argument("--bases", type=Path, nargs="+", help="Bases de patentes (CSV, XLSX o Parquet).")
    parser.add_argument("--objeto", default="base", help="Nombre del data.frame dentro del RData.")
    parser.add_argument("--rscript", type=Path, help="Ruta a Rscript.exe si no se detecta automáticamente.")
    parser.add_argument("--corrida", type=Path, help="Carpeta de resultados del 02 v3, con filing y granted.")
    parser.add_argument("--bancos", type=Path, help="Carpeta de los NPZ; agrega candidatos potenciales a vecinos.")
    parser.add_argument("--niveles", default="prioridad", help=f"Niveles a construir: {', '.join(NIVELES)}.")
    parser.add_argument("--salida", type=Path, default=Path("familias"))
    parser.add_argument("--ventana-equipo", type=float, default=3.0, help="Años máximos entre solicitudes (nivel equipo).")
    parser.add_argument("--unir-mismo-dia", action="store_true",
                        help="Nivel prioridad: une también solicitudes originales del mismo inventor el mismo día.")
    parser.add_argument("--continuidad", type=Path, help="g_us_related_documents.tsv de PatentsView.")
    parser.add_argument("--aplicaciones", type=Path, help="g_application.tsv de PatentsView.")
    parser.add_argument("--tipos-continuidad", default="continuation,division,divisional",
                        help="Tipos de relación a usar (texto contenido en la columna de tipo). Vacío = todos.")
    args = parser.parse_args()
    niveles = list(dict.fromkeys(n.strip().lower() for n in args.niveles.split(",") if n.strip()))
    if not niveles or any(n not in NIVELES for n in niveles):
        parser.error(f"--niveles debe usar {NIVELES}.")
    tipos = [t.strip().lower() for t in args.tipos_continuidad.split(",") if t.strip()]
    if (args.rdata is not None or args.bancos is not None) and args.corrida is None:
        parser.error("Indica --corrida para leer el RData o los bancos de una corrida v3.")
    if not np.isfinite(args.ventana_equipo) or args.ventana_equipo <= 0:
        parser.error("--ventana-equipo debe ser positiva.")

    try:
        args.salida.mkdir(parents=True, exist_ok=True)
        print("Leyendo bases...", flush=True)
        ids = ids_v3(args.corrida, args.bancos) if args.corrida else None
        if args.rdata is not None:
            if not args.rdata.is_file():
                raise ValueError(f"No existe {args.rdata}.")
            fuentes = [leer_rdata(args.rdata, args.objeto, ids["patent_id"], args.rscript)]
        else:
            fuentes = [leer_base(r) for r in args.bases]
            if ids is not None:
                fuentes = [f.loc[normalizar_id(f["patent_id"]).isin(ids["patent_id"])] for f in fuentes]
        base = consolidar(fuentes)
        del fuentes
        if base.empty:
            raise ValueError("Ningún ID del universo coincide con la base de metadatos.")
        print(f"  {len(base):,} patentes únicas.", flush=True)
        sin_filing = base["filing"].isna().sum()
        if sin_filing:
            print(f"  Aviso: {sin_filing:,} patentes sin fecha de solicitud.", flush=True)

        diag = (base.assign(filing_year=base["filing"].dt.year)
                .groupby("filing_year")
                .agg(n=("patent_id", "size"), pct_claims_earlier_priority=("claims_earlier_priority", "mean"),
                            pct_with_priority_date=("earliest", lambda s: s.notna().mean()),
                            n_eligible_priority=("eligible_prioridad", "sum"))
                .reset_index())
        diag[["pct_claims_earlier_priority", "pct_with_priority_date"]] *= 100
        diag.to_csv(args.salida / "diagnostico_prioridad.csv", index=False, encoding="utf-8-sig")
        observadas = base["filing"].notna() & base["earliest"].notna()
        pct = 100 * base.loc[observadas, "claims_earlier_priority"].mean()
        print(f"  Prioridad anterior a la solicitud: {pct:.2f} % entre {observadas.sum():,} con ambas fechas.",
              flush=True)
        literal = None if ids is None else ids.set_index("patent_id")["patent_id_v3"]

        resumenes, combinado = [], UnionFind()
        for nivel in niveles:
            if nivel == "prioridad":
                uf = nivel_prioridad(base, args.unir_mismo_dia)
            elif nivel == "equipo":
                uf = nivel_equipo(base, args.ventana_equipo)
            else:
                uf = nivel_continuidad(base, args.continuidad, args.aplicaciones, tipos)
            familias = a_familias(uf, base["patent_id"].to_numpy())
            resumenes.append(resumen(base, familias, nivel))
            if literal is not None:
                familias["patent_id"] = familias["patent_id"].map(literal)
            familias.to_csv(args.salida / f"familias_{nivel}.csv", index=False, encoding="utf-8-sig")
            print(f"  {nivel}: {len(familias):,} patentes en {familias['family_id'].nunique():,} familias "
                  f"(tamaño mediano {familias.groupby('family_id').size().median() if len(familias) else 0:g}).",
                  flush=True)
            for a in uf.padre:
                combinado.unir(a, uf.buscar(a))
        if len(niveles) > 1:
            familias = a_familias(combinado, base["patent_id"].to_numpy())
            nombre = "_".join(niveles)
            resumenes.append(resumen(base, familias, nombre))
            if literal is not None:
                familias["patent_id"] = familias["patent_id"].map(literal)
            familias.to_csv(args.salida / f"familias_{nombre}.csv", index=False, encoding="utf-8-sig")
            print(f"  combinado ({nombre}): {len(familias):,} patentes en {familias['family_id'].nunique():,} familias.",
                  flush=True)
        pd.concat(resumenes, ignore_index=True).to_csv(args.salida / "resumen_familias.csv", index=False,
                                                        encoding="utf-8-sig")
        escribir_universo(base, ids, niveles, args.salida)
        print(f"\nResultados: {args.salida.resolve()}", flush=True)
    except (KeyError, OSError, ValueError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
