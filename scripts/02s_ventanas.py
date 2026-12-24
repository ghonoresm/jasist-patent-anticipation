"""Exploratory JASIST sensitivity module adapted from 02 v4. Specify --ventana 3, 5 or 7. Fixed five-year stock audit.
Only trusted locally generated NPZ inputs are supported. Distinct output directory JASIST_sens.
KET es la unión de los patent_id de patentes_ket.csv. Su stock se recupera de los tres NPZ
históricos y los dos NPZ complementarios. Cada ID entra una sola vez a KET y puede tener además
un puntaje propio en Green o Biotechnology. Las seis categorías se conservan para auditar cobertura.

Cambios respecto de la versión 2 (correcciones de la revisión del 1-dic-2026)
- Tipos de documento: por defecto solo patentes de utilidad (ID numérico). Se excluyen del foco y del
  stock las patentes de plantas (PP), reissues (RE), diseños (D), SIR (H), T y X. En v2, 21.306 PP en
  Green (Δ medio −0,021) ocultaban un quiebre del dominio. Ver exclusion_tipos.csv. --tipos para cambiarlo.
- Vecinos de la misma familia: las continuaciones y divisionales son casi idénticas a sus parientes y
  generaban las colas del Δ (familias completas con Δ ±0,12). Ahora se excluyen del k-NN:
  (a) vecinos con coseno >= --umbral-duplicado (por defecto 0,95; 1 o más lo desactiva), y
  (b) opcional, vecinos de la misma familia según --familias (patent_id,family_id) y/o
      --relaciones (patent_id,related_patent_id; p. ej., continuidad de PatentsView ya mapeada a patentes).
  Cada patente informa cuántos vecinos se excluyeron en cada dirección (n_excluded_*, media entre réplicas).
- La etiqueta de la corrida pasa a v3 e incluye tipos y umbral.

Cambios de la versión 2 respecto de la versión 1
- Cortes de stock por tipo de fecha. Por defecto, filing usa stock entre 1976-01-01 y 2018-12-31:
  los bancos solo contienen patentes concedidas, así que las solicitudes recientes están incompletas
  (siguen pendientes) y las anteriores a 1976 no están. Granted usa por defecto el rango observado.
- Cada salida por fecha incluye filing_date, granted_date y grant_lag_days, para controlar el rezago
  a nivel de patente en el paso 03 sobre la muestra completa de cada fecha (no solo la común).
- Guarda las medias por réplica de cada día focal (replicas_por_dia.csv), para medir la incertidumbre
  del sorteo de stock en el paso 03.
- Escribe una auditoría anual del stock (cobertura_stock_anual.csv) con una marca de caída de conteo,
  para elegir los cortes con evidencia.
- La muestra común filing-granted se sigue generando, pero solo para comparar fechas. El análisis
  principal del paso 03 usa la muestra completa por filing.
"""

import argparse
from contextlib import contextmanager, ExitStack
import mmap
import os
import re
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

# Los lotes por día suelen ser pequeños. Evita iniciar muchos hilos por producto.
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd


BANCOS = {
    "green": (
        "embeddings_patent_abstracts_green_p1.npz",
        "embeddings_patent_abstracts_green_p2.npz",
    ),
    "biotech": ("embeddings_patents_biotech.npz",),
}
BANCOS["ket"] = (
    *BANCOS["green"], *BANCOS["biotech"],
    "embeddings_patentes_ket_faltantes_p1.npz",
    "embeddings_patentes_ket_faltantes_p2.npz",
)
CODIGOS_DOMINIO = {"green": 1, "biotech": 2, "ket": 3}
SEMILLA = 20261130
TAMANO_LOTE = 512
RELOJES = {"granted": "patent_date", "filing": "filing_date"}
CORTES_POR_DEFECTO = {
    # filing: antes de 1976 no hay patentes concedidas en los bancos y las solicitudes posteriores a 2018
    # siguen en buena parte pendientes. Ajustar con cobertura_stock_anual.csv.
    "filing": ("1976-01-01", "2018-12-31"),
    "granted": (None, None),
}
CLAVE = ["patent_id", "domain"]
MEDIDAS = ["backward_novelty_5y", "forward_novelty_5y", "delta_backward_minus_forward"]
PARAMETROS = ["k", "candidate_count_per_direction_draw", "replicates", "seed"]
TIPOS_POR_DEFECTO = ("utility",)
UMBRAL_DUPLICADO = 0.95
_PREFIJO = re.compile(r"^([A-Za-z]+)")


def normalizar_ids(serie):
    ids = serie.astype("string").str.strip().str.upper()
    ids = ids.str.replace(r"^([0-9]+)\.0+$", r"\1", regex=True)
    ids = ids.str.replace(r"^0+(?=[0-9]+$)", "", regex=True)
    return ids.mask(ids.isin(("", "NONE", "NAN", "NA", "NULL", "<NA>")))


def tipo_documento(ids):
    """utility si el ID es numérico; si no, su prefijo en mayúsculas (PP, RE, D, H, T, X...)."""
    prefijos = pd.Series(ids, dtype="string").str.extract(_PREFIJO, expand=False).str.upper()
    return prefijos.fillna("utility").to_numpy(dtype=object)


# ---------------------------------------------------------------- familias

class _UnionFind:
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


def leer_familias(args, ids):
    """Código de familia por fila del banco (-1 = sin familia conocida). Combina --familias y --relaciones."""
    if args.familias is None and args.relaciones is None:
        return None
    validos = set(ids)
    uf = _UnionFind()
    if args.familias is not None:
        t = pd.read_csv(args.familias, dtype="string").iloc[:, :2].dropna()
        t.columns = ["patent_id", "family_id"]
        t["patent_id"] = normalizar_ids(t["patent_id"])
        t = t[t["patent_id"].str.strip().isin(validos)]
        for p, f in zip(t["patent_id"].str.strip(), t["family_id"].str.strip()):
            uf.unir("F:" + f, p)
        print(f"  Familias: {len(t):,} patentes del banco con family_id.", flush=True)
    if args.relaciones is not None:
        t = pd.read_csv(args.relaciones, dtype="string").iloc[:, :2].dropna()
        t.columns = ["a", "b"]
        t["a"], t["b"] = normalizar_ids(t["a"]), normalizar_ids(t["b"])
        t = t[t["a"].isin(validos) & t["b"].isin(validos) & (t["a"] != t["b"])]
        for a, b in zip(t["a"], t["b"]):
            uf.unir(a, b)
        print(f"  Relaciones: {len(t):,} pares dentro del banco.", flush=True)
    raices = pd.Series([uf.buscar(p) if p in uf.padre else None for p in ids], dtype="object")
    tamanos = raices.map(raices.value_counts())
    codigo = pd.factorize(raices.where(tamanos >= 2))[0].astype(np.int64)
    print(f"  Patentes en familias de 2 o más dentro del banco: {(codigo >= 0).sum():,}.", flush=True)
    return codigo


# ---------------------------------------------------------------- bancos de embeddings

def normalizar_vectores(lote, ruta):
    normas = np.linalg.norm(lote, axis=1)
    if not (np.isfinite(normas).all() and (normas > 0).all()):
        raise ValueError(f"{ruta.name}: hay vectores nulos o no finitos.")
    lote /= normas[:, None]


def clave_embeddings(archivo, ruta):
    for clave in ("emb", "embeddings"):
        if clave in archivo.files and "patent_id" in archivo.files:
            return clave
    raise ValueError(f"{ruta.name}: se requieren los arrays patent_id y emb (o embeddings).")


def leer_banco(ruta):
    # Los NPZ legados propios pueden guardar patent_id como un array de objetos.
    # Ejecutar este script solo con bancos locales generados por ti o de confianza.
    with np.load(ruta, allow_pickle=True) as banco:
        clave = clave_embeddings(banco, ruta)
        ids = banco["patent_id"]
        matriz = np.asarray(banco[clave], dtype=np.float32)
    if ids.ndim != 1 or matriz.ndim != 2 or len(ids) != len(matriz) or not matriz.size:
        raise ValueError(f"{ruta.name}: filas o dimensiones inválidas.")
    ids = pd.Index(normalizar_ids(pd.Series(ids.astype(str))), name="patent_id")
    if ids.has_duplicates or ids.hasnans:
        raise ValueError(f"{ruta.name}: revisa identificadores duplicados o vacíos.")
    for inicio in range(0, len(ids), 4096):
        normalizar_vectores(matriz[inicio:inicio + 4096], ruta)
    print(f"  {ruta.name}: {len(ids):,} vectores de {matriz.shape[1]} dimensiones.", flush=True)
    return ids, matriz


def cargar_dominio(carpeta, dominio):
    rutas = [carpeta / nombre for nombre in BANCOS[dominio]]
    ids, matriz = leer_banco(rutas[0])
    for ruta in rutas[1:]:
        otros_ids, otros_vectores = leer_banco(ruta)
        if matriz.shape[1] != otros_vectores.shape[1]:
            raise ValueError(f"{dominio}: dimensiones de embeddings distintas entre partes.")
        posiciones = ids.get_indexer(otros_ids)
        repetidos = posiciones >= 0
        if repetidos.any():
            cosenos = np.einsum("ij,ij->i", matriz[posiciones[repetidos]], otros_vectores[repetidos])
            if (cosenos < 0.99999).any():
                raise ValueError(f"{dominio}: un mismo ID tiene embeddings discrepantes entre partes.")
            print(f"  {repetidos.sum():,} IDs coincidentes conservados una sola vez.", flush=True)
        nuevos = ~repetidos
        ids = ids.append(otros_ids[nuevos])
        matriz = np.concatenate((matriz, otros_vectores[nuevos]))
    return ids, matriz


def leer_ids_banco(ruta):
    # Mismo formato de banco local de confianza que en leer_banco; aquí no se carga emb.
    with np.load(ruta, allow_pickle=True) as banco:
        clave_embeddings(banco, ruta)
        ids = banco["patent_id"]
    if ids.ndim != 1 or not len(ids):
        raise ValueError(f"{ruta.name}: patent_id debe ser un vector no vacío.")
    return pd.Index(normalizar_ids(pd.Series(ids.astype(str))), name="patent_id")


def planificar_ket(ruta_ket, ids_bancos, salida):
    cabecera = pd.read_csv(ruta_ket, nrows=0).columns
    if "patent_id" not in cabecera:
        raise ValueError(f"{ruta_ket.name}: falta la columna patent_id.")
    columnas = ["patent_id", "ket"] if "ket" in cabecera else ["patent_id"]
    categorias = pd.read_csv(ruta_ket, usecols=columnas, dtype="string")
    categorias["patent_id"] = normalizar_ids(categorias["patent_id"])
    categorias = categorias.dropna(subset=["patent_id"]).drop_duplicates()
    ids = pd.Index(categorias["patent_id"].unique(), name="patent_id")
    if ids.empty:
        raise ValueError(f"{ruta_ket.name}: no contiene IDs válidos.")
    fuentes = np.full(len(ids), -1, dtype=np.int8)
    n_bancos = np.zeros(len(ids), dtype=np.int8)
    bloques, resumen = [], []
    for i, nombre in enumerate(BANCOS["ket"]):
        ids_archivo = ids_bancos[nombre]
        posiciones = ids.get_indexer(ids_archivo)
        filas = np.flatnonzero(posiciones >= 0)
        celdas = posiciones[filas]
        primera = ~pd.Index(celdas).duplicated()
        n_bancos[celdas[primera]] += 1
        usar = primera & (fuentes[celdas] < 0)
        fuentes[celdas[usar]] = i
        bloques.append((nombre, len(ids_archivo), filas, celdas, usar))
        resumen.append({"banco": nombre, "filas_banco": len(ids_archivo),
                        "patentes_ket_en_banco": int(primera.sum()),
                        "aportadas_al_stock_ket": int(usar.sum())})

    tiene = fuentes >= 0
    nombre_fuente = np.asarray(BANCOS["ket"])[fuentes[tiene]]
    pd.DataFrame({"patent_id": ids[tiene], "embedding_source": nombre_fuente,
                  "n_embedding_banks": n_bancos[tiene]}).to_csv(
        salida / "patentes_ket_fuente_embedding.csv", index=False, encoding="utf-8-sig")
    categorias[categorias["patent_id"].isin(ids[~tiene])].to_csv(
        salida / "patentes_ket_sin_embedding.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(resumen).to_csv(salida / "cobertura_embeddings_ket_por_banco.csv", index=False, encoding="utf-8-sig")
    categorias["con_embedding"] = categorias["patent_id"].isin(ids[tiene])
    if "ket" in categorias:
        por_ket = (categorias.dropna(subset=["ket"]).groupby("ket")["con_embedding"]
                   .agg(n_patentes="size", con_embeddings="sum").reset_index())
    else:
        por_ket = pd.DataFrame(columns=["ket", "n_patentes", "con_embeddings"])
    total = pd.DataFrame([{"ket": "TOTAL_UNICO", "n_patentes": len(ids), "con_embeddings": int(tiene.sum())}])
    por_ket = pd.concat([total, por_ket], ignore_index=True)
    por_ket["sin_embeddings"] = por_ket["n_patentes"] - por_ket["con_embeddings"]
    por_ket["pct_cobertura"] = 100 * por_ket["con_embeddings"] / por_ket["n_patentes"]
    por_ket.to_csv(salida / "cobertura_embeddings_ket_por_categoria.csv", index=False, encoding="utf-8-sig",
                   float_format="%.6f")
    print(f"  KET, antes de filtrar por tipo y fecha: {len(ids):,} IDs; "
          f"{tiene.sum():,} con embedding; {(~tiene).sum():,} faltantes.", flush=True)
    if not tiene.any():
        raise ValueError("Ninguna patente KET aparece en los cinco bancos. Revisa patent_id.")
    indices = np.cumsum(tiene) - 1
    plan = [(nombre, n, filas, indices[celdas], usar)
            for nombre, n, filas, celdas, usar in bloques if len(filas)]
    return ids[tiene], plan


@contextmanager
def cargar_ket(carpeta, ket, temporal):
    """Ensambla el stock KET en disco y mantiene en memoria un NPZ a la vez."""
    ids, plan = ket
    with ExitStack() as recursos:
        matriz = None
        for nombre, n, filas, destinos, usar in plan:
            ruta = carpeta / nombre
            with np.load(ruta, allow_pickle=True) as banco:
                vectores = banco[clave_embeddings(banco, ruta)]
            if vectores.ndim != 2 or len(vectores) != n or not vectores.shape[1]:
                raise ValueError(f"{ruta.name}: patent_id y emb tienen dimensiones incompatibles.")
            if matriz is None:
                forma = (len(ids), vectores.shape[1])
                n_bytes = forma[0] * forma[1] * np.dtype(np.float32).itemsize
                if shutil.disk_usage(temporal).free < n_bytes:
                    raise ValueError(f"El stock temporal KET requiere {n_bytes / 1024**3:.2f} GiB libres en {temporal.parent}.")
                print(f"  Matriz temporal KET: {forma[0]:,} × {forma[1]} ({n_bytes / 1024**3:.2f} GiB).",
                      flush=True)
                archivo = recursos.enter_context((temporal / "stock_ket_float32.bin").open("w+b"))
                archivo.truncate(n_bytes)
                mapa = recursos.enter_context(mmap.mmap(archivo.fileno(), n_bytes))
                matriz = np.ndarray(forma, dtype=np.float32, buffer=mapa)
            if vectores.shape[1] != matriz.shape[1]:
                raise ValueError(f"{ruta.name}: dimensión distinta de los otros bancos KET.")
            for nuevos in (True, False):
                pos = np.flatnonzero(usar == nuevos)
                for inicio in range(0, len(pos), 4096):
                    p = pos[inicio:inicio + 4096]
                    lote = np.asarray(vectores[filas[p]], dtype=np.float32)
                    normalizar_vectores(lote, ruta)
                    destino = destinos[p]
                    if nuevos:
                        matriz[destino] = lote
                    else:
                        coseno = np.einsum("ij,ij->i", matriz[destino], lote)
                        discrepan = coseno < 0.99999
                        if discrepan.any():
                            ejemplos = ", ".join(ids.take(destino[discrepan][:5]))
                            raise ValueError(f"{ruta.name}: los embeddings duplicados discrepan en {ejemplos}. "
                                             "Verifica el modelo y el texto de origen.")
            del vectores
            print(f"  {nombre}: {usar.sum():,} vectores KET incorporados; "
                  f"{(~usar).sum():,} ocurrencias duplicadas verificadas.", flush=True)
        yield ids, matriz


@contextmanager
def abrir_stock(carpeta, dominio, ket, temporal):
    if dominio == "ket":
        with cargar_ket(carpeta, ket, temporal) as stock:
            yield stock
    else:
        yield cargar_dominio(carpeta, dominio)


# ---------------------------------------------------------------- cálculo de novedad

def calcular_dia(matriz, focales, grupos, k, replicas, cuota, generador, familia=None, umbral=None,
                 densidad=None):
    """Novedad media por patente, su SD entre réplicas, la novedad media del día por réplica y
    el número medio de vecinos excluidos (casi duplicados o misma familia) por patente.

    Los candidatos excluidos se reemplazan por -inf antes de elegir los k más cercanos; si quedaran
    menos de k candidatos válidos, se promedian los que haya.
    """
    medias = np.empty((replicas, len(focales)), dtype=np.float32)
    excluidos = np.zeros((replicas, len(focales)), dtype=np.float32)
    usar_umbral = umbral is not None and umbral < 1
    densidades = np.full_like(medias, np.nan) if densidad is not None else None
    for replica in range(replicas):
        filas = np.concatenate([generador.choice(grupo, cuota, replace=False) for grupo in grupos])
        stock = matriz[filas].T
        familia_stock = familia[filas] if familia is not None else None
        corte = len(filas) - k
        for inicio in range(0, len(focales), TAMANO_LOTE):
            tramo = slice(inicio, inicio + TAMANO_LOTE)
            cosenos = np.clip(matriz[focales[tramo]] @ stock, -1, 1)
            mascara = None
            if usar_umbral:
                mascara = cosenos >= umbral
            if familia_stock is not None:
                propia = familia[focales[tramo]]
                misma = (propia[:, None] == familia_stock[None, :]) & (propia[:, None] >= 0)
                mascara = misma if mascara is None else (mascara | misma)
            if densidades is not None:
                if mascara is None:
                    densidades[replica, tramo] = cosenos.mean(axis=1)
                else:
                    cantidad = (~mascara).sum(axis=1)
                    suma = np.where(mascara, 0, cosenos).sum(axis=1)
                    np.divide(suma, cantidad, out=densidades[replica, tramo], where=cantidad > 0)
            if mascara is not None and mascara.any():
                excluidos[replica, tramo] = mascara.sum(axis=1)
                cosenos = np.where(mascara, -np.inf, cosenos)
                vecinos = np.partition(cosenos, corte, axis=1)[:, corte:]
                vecinos = np.where(np.isfinite(vecinos), vecinos, np.nan)
                medias[replica, tramo] = np.nanmean(vecinos, axis=1)
            else:
                vecinos = np.partition(cosenos, corte, axis=1)[:, corte:]
                medias[replica, tramo] = vecinos.mean(axis=1)
    if densidades is not None:
        densidad[:] = densidades.mean(axis=0)
    novedad = 1 - medias.mean(axis=0)
    sd = medias.std(axis=0, ddof=1) if replicas > 1 else np.full(len(focales), np.nan, dtype=np.float32)
    por_replica = 1 - medias.mean(axis=1)
    return novedad, sd, por_replica, excluidos.mean(axis=0)


def resumir(dominio, periodo, datos):
    atras = datos["backward_novelty_5y"]
    adelante = datos["forward_novelty_5y"]
    delta = datos["delta_backward_minus_forward"]
    correlacion_posible = atras.nunique() > 1 and adelante.nunique() > 1
    return {
        "domain": dominio, "patent_year": periodo, "n_paired": len(datos),
        "mean_backward_novelty": atras.mean(), "mean_forward_novelty": adelante.mean(),
        "median_backward_novelty": atras.median(), "median_forward_novelty": adelante.median(),
        "mean_delta": delta.mean(), "median_delta": delta.median(),
        "p10_delta": delta.quantile(0.10), "p90_delta": delta.quantile(0.90),
        "pct_backward_gt_forward": 100 * delta.gt(0).mean(),
        "pct_forward_gt_backward": 100 * delta.lt(0).mean(),
        "pearson": atras.corr(adelante) if correlacion_posible else np.nan,
        "spearman": atras.rank().corr(adelante.rank()) if correlacion_posible else np.nan,
        "mean_n_excluded_backward": datos["n_excluded_backward"].mean() if "n_excluded_backward" in datos else np.nan,
        "mean_n_excluded_forward": datos["n_excluded_forward"].mean() if "n_excluded_forward" in datos else np.nan,
        "pct_with_any_exclusion": (100 * (datos["n_excluded_backward"].gt(0) | datos["n_excluded_forward"].gt(0)).mean()
                                   if "n_excluded_backward" in datos else np.nan),
    }


# ---------------------------------------------------------------- fechas

def leer_fechas(ruta, ids, salida):
    """Lee ambas fechas siempre (se necesitan para el rezago), aunque se calcule un solo reloj."""
    print(f"Leyendo fechas y filtrando por {len(ids):,} IDs de los bancos...", flush=True)
    hdr=pd.read_csv(ruta,nrows=0).columns
    if "patent_date" not in hdr and "granted_date" in hdr:RELOJES["granted"]="granted_date"
    columnas = list(RELOJES.values())
    partes, n_filas = [], 0
    for bloque in pd.read_csv(ruta, usecols=["patent_id", *columnas], dtype="string", chunksize=400_000):
        n_filas += len(bloque)
        bloque["patent_id"] = normalizar_ids(bloque["patent_id"])
        elegidas = bloque.loc[bloque["patent_id"].isin(ids)].copy()
        if len(elegidas):
            for columna in columnas:
                elegidas[columna] = pd.to_datetime(elegidas[columna].str.strip(), format="%Y-%m-%d", errors="coerce")
            partes.append(elegidas)
    if not partes:
        raise ValueError("Ningún ID de los bancos aparece en el CSV de fechas. Revisa el formato de patent_id.")
    tabla = pd.concat(partes, ignore_index=True)
    print(f"  Filas leídas: {n_filas:,} | IDs encontrados: {tabla['patent_id'].nunique():,}.", flush=True)
    series, informes = {}, []
    for reloj, columna in RELOJES.items():
        validas = tabla[["patent_id", columna]].dropna().drop_duplicates()
        ambiguas = validas["patent_id"].duplicated(keep=False)
        conflictos = validas.loc[ambiguas].sort_values(["patent_id", columna])
        conflictos.to_csv(salida / f"conflictos_fechas_{reloj}.csv", index=False, encoding="utf-8-sig")
        series[reloj] = validas.loc[~ambiguas].set_index("patent_id")[columna]
        informes.append({
            "date_basis": reloj, "source_date_column": columna, "bank_ids": len(ids),
            "ids_in_csv": tabla["patent_id"].nunique(),
            "ids_without_valid_date": tabla["patent_id"].nunique() - validas["patent_id"].nunique(),
            "ids_with_conflicting_dates": conflictos["patent_id"].nunique(),
            "ids_with_unambiguous_date": len(series[reloj]),
        })
        print(f"  {reloj}: {len(series[reloj]):,} IDs con fecha | "
              f"{informes[-1]['ids_with_conflicting_dates']:,} con fechas incompatibles.", flush=True)
    pd.DataFrame(informes).to_csv(salida / "cruce_fechas.csv", index=False, encoding="utf-8-sig")
    ambas = pd.concat({"filing_date": series["filing"], "granted_date": series["granted"]}, axis=1)
    negativos = (ambas["granted_date"] < ambas["filing_date"]).sum()
    if negativos:
        print(f"  Aviso: {negativos:,} IDs con concesión anterior a la solicitud; su rezago queda vacío.", flush=True)
    return series, ambas


def auditar_stock(fechas_dominio, dominio, reloj, inicio, fin, umbral):
    """Conteo anual del banco por tipo de fecha y marca de caída frente a la mediana de los 5 años previos."""
    anios = pd.DatetimeIndex(fechas_dominio[~np.isnat(fechas_dominio)]).year
    conteo = pd.Series(anios).value_counts().sort_index()
    conteo = conteo.reindex(range(conteo.index.min(), conteo.index.max() + 1), fill_value=0)
    referencia = conteo.shift(1).rolling(5, min_periods=3).median()
    tabla = pd.DataFrame({"domain": dominio, "date_basis": reloj, "year": conteo.index,
                          "n_bank": conteo.values, "median_prev_5y": referencia.values})
    tabla["ratio_to_prev_median"] = tabla["n_bank"] / tabla["median_prev_5y"]
    tabla["flag_drop"] = tabla["ratio_to_prev_median"].lt(umbral)
    tabla["inside_stock_cut"] = tabla["year"].between(pd.Timestamp(inicio).year, pd.Timestamp(fin).year)
    caidas = tabla.loc[tabla["flag_drop"] & tabla["inside_stock_cut"], "year"].tolist()
    if caidas:
        print(f"  Aviso {reloj}/{dominio}: años dentro del stock con caída de conteo (< {umbral:.0%} de la "
              f"mediana previa): {caidas}. Considera ajustar el corte.", flush=True)
    return tabla


def limites_por_dia(dias, fechas_ordenadas, window):
    # Se incluye el aniversario de cada tramo que está más lejos de la fecha focal.
    # Atrás: [d - j años, d - (j-1) años). Adelante: (d + (j-1) años, d + j años].
    dias_pd = pd.DatetimeIndex(dias)
    aniversarios = np.column_stack([
        (dias_pd + pd.DateOffset(years=j)).to_numpy(dtype="datetime64[D]") for j in range(-window, window+1)
    ])
    atras = fechas_ordenadas.searchsorted(aniversarios[:, :window+1], side="left")
    adelante = fechas_ordenadas.searchsorted(aniversarios[:, window:], side="right")
    return aniversarios, atras, adelante


def corte_efectivo(args, reloj):
    """Prioridad: argumento específico del reloj > argumento general > valor por defecto del reloj."""
    especifico_desde = getattr(args, f"stock_desde_{reloj}")
    especifico_hasta = getattr(args, f"stock_hasta_{reloj}")
    defecto_desde, defecto_hasta = CORTES_POR_DEFECTO[reloj]
    desde = especifico_desde if especifico_desde is not None else (
        args.stock_desde if args.stock_desde is not None else
        (np.datetime64(defecto_desde, "D") if defecto_desde else None))
    hasta = especifico_hasta if especifico_hasta is not None else (
        args.stock_hasta if args.stock_hasta is not None else
        (np.datetime64(defecto_hasta, "D") if defecto_hasta else None))
    return desde, hasta


# ---------------------------------------------------------------- estimación por reloj

def estimar_reloj(ids, matriz, dominio, registro, ambas, reloj, args, auditorias, tipos, familia):
    ruta = args.ruta_salida / reloj / dominio
    ruta.mkdir(parents=True, exist_ok=True)
    fechas = registro[reloj].reindex(ids).to_numpy(dtype="datetime64[D]")
    # Tipos excluidos: fuera del foco y del stock (y de la auditoría de cobertura).
    fechas[~np.isin(tipos, args.tipos)] = np.datetime64("NaT", "D")
    posiciones = np.flatnonzero(~np.isnat(fechas))
    if not len(posiciones):
        print(f"  {reloj}/{dominio}: sin fechas válidas.", flush=True)
        return None
    desde, hasta = corte_efectivo(args, reloj)
    # Las patentes fuera del corte no entran al stock ni son focales.
    if desde is not None:
        posiciones = posiciones[fechas[posiciones] >= desde]
    if hasta is not None:
        posiciones = posiciones[fechas[posiciones] <= hasta]
    if not len(posiciones):
        print(f"  {reloj}/{dominio}: ninguna fecha dentro del corte de stock.", flush=True)
        return None
    orden = posiciones[np.argsort(ids.take(posiciones).to_numpy(), kind="stable")]
    orden = orden[np.argsort(fechas[orden], kind="stable")]
    fechas_ordenadas = fechas[orden]
    dias, inicios, cantidades = np.unique(fechas_ordenadas, return_index=True, return_counts=True)
    aniversario, limites_atras, limites_adelante = limites_por_dia(dias, fechas_ordenadas, args.ventana)
    inicio_stock, fin_stock = dias[0], dias[-1]
    auditorias.append(auditar_stock(fechas, dominio, reloj,
                                    desde if desde is not None else inicio_stock,
                                    hasta if hasta is not None else fin_stock, args.umbral_caida))

    n_atras = np.diff(limites_atras, axis=1)
    n_adelante = np.diff(limites_adelante, axis=1)
    ventana_completa = (aniversario[:, 0] >= inicio_stock) & (aniversario[:, -1] <= fin_stock)
    cuota_completa = (n_atras.min(axis=1) >= args.candidatos_por_anio) & (
        n_adelante.min(axis=1) >= args.candidatos_por_anio)
    elegible = ventana_completa & cuota_completa
    estado = np.select([~ventana_completa, ~cuota_completa],
                       ["ventana_fuera_de_cobertura", "candidatos_insuficientes"], default="ok")
    anios = pd.DatetimeIndex(dias).year.to_numpy()
    pd.DataFrame({
        "domain": dominio, "date_basis": reloj, "patent_date_used": dias, "patent_year": anios,
        "backward_date_from": aniversario[:, 0], "forward_date_to": aniversario[:, -1],
        "stock_date_from": inicio_stock, "stock_date_to": fin_stock,
        "available_backward_by_anniversary_year": ["|".join(map(str, fila)) for fila in n_atras],
        "available_forward_by_anniversary_year": ["|".join(map(str, fila)) for fila in n_adelante],
        "n_focal": cantidades, "n_paired": np.where(elegible, cantidades, 0), "status": estado,
    }).to_csv(ruta / "cobertura_por_dia.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame([{
        "domain": dominio, "date_basis": reloj, "n_embeddings": len(ids),
        "n_excluded_doc_type": int((~np.isin(tipos, args.tipos)).sum()),
        "n_in_stock_cut": len(orden), "n_paired": int(cantidades[elegible].sum()),
        "stock_cut_from": inicio_stock, "stock_cut_to": fin_stock,
        "duplicate_threshold": args.umbral_duplicado,
        "n_in_known_families": int((familia >= 0).sum()) if familia is not None else 0,
    }]).to_csv(ruta / "cruce_dominio.csv", index=False, encoding="utf-8-sig")
    print(f"  {reloj}/{dominio}: stock {inicio_stock} a {fin_stock} | "
          f"{cantidades[elegible].sum():,} patentes elegibles.", flush=True)
    if not elegible.any():
        return None

    dominio_id = CODIGOS_DOMINIO[dominio]
    resumen, puntajes_cohortes, replicas = [], [], []
    archivo_salida = args.parciales / f"patentes_pareadas_{reloj}_{dominio}_k{args.k}.csv"
    with TemporaryDirectory(dir=ruta) as temp:
        parcial = Path(temp) / archivo_salida.name
        with parcial.open("w", encoding="utf-8-sig", newline="") as archivo:
            for anio in np.unique(anios[elegible]):
                por_anio = []
                for i in np.flatnonzero(elegible & (anios == anio)):
                    focales = orden[inicios[i]:inicios[i] + cantidades[i]]
                    pasados = [orden[a:b] for a, b in zip(limites_atras[i, :-1], limites_atras[i, 1:])]
                    futuros = [orden[a:b] for a, b in zip(limites_adelante[i, :-1], limites_adelante[i, 1:])]
                    semilla = [args.semilla, dominio_id, pd.Timestamp(dias[i]).toordinal()]
                    nov_atras, sd_atras, rep_atras, exc_atras = calcular_dia(
                        matriz, focales, pasados, args.k, args.replicas, args.candidatos_por_anio,
                        np.random.default_rng(np.random.SeedSequence(semilla)), familia, args.umbral_duplicado)
                    nov_adelante, sd_adelante, rep_adelante, exc_adelante = calcular_dia(
                        matriz, focales, futuros, args.k, args.replicas, args.candidatos_por_anio,
                        np.random.default_rng(np.random.SeedSequence(semilla + [1])), familia, args.umbral_duplicado)
                    id_focales = ids.take(focales)
                    fechas_focales = ambas.reindex(id_focales)
                    rezago = (fechas_focales["granted_date"] - fechas_focales["filing_date"]).dt.days
                    por_anio.append(pd.DataFrame({
                        "patent_id": id_focales, "domain": dominio, "date_basis": reloj,
                        "patent_date_used": dias[i], "patent_year": anio,
                        "filing_date": fechas_focales["filing_date"].to_numpy(),
                        "granted_date": fechas_focales["granted_date"].to_numpy(),
                        "grant_lag_days": rezago.where(rezago >= 0).to_numpy(),
                        "backward_date_from": aniversario[i, 0], "forward_date_to": aniversario[i, -1],
                        "candidate_count_per_direction_draw": args.ventana * args.candidatos_por_anio,
                        "k": args.k, "replicates": args.replicas, "seed": args.semilla,
                        "backward_novelty_5y": nov_atras, "forward_novelty_5y": nov_adelante,
                        "forward_similarity_5y": 1 - nov_adelante,
                        "delta_backward_minus_forward": nov_atras - nov_adelante,
                        "backward_sd_across_draws": sd_atras, "forward_sd_across_draws": sd_adelante,
                        "n_excluded_backward": exc_atras, "n_excluded_forward": exc_adelante,
                        "doc_type": tipos[focales],
                    }))
                    replicas.append(pd.DataFrame({
                        "domain": dominio, "date_basis": reloj, "patent_date_used": dias[i],
                        "patent_year": anio, "n_focal": len(focales), "replica": np.arange(args.replicas),
                        "mean_backward_novelty": rep_atras, "mean_forward_novelty": rep_adelante,
                    }))
                tabla = pd.concat(por_anio, ignore_index=True)
                tabla.to_csv(archivo, index=False, header=not resumen, float_format="%.8f",
                             date_format="%Y-%m-%d")
                resumen.append(resumir(dominio, int(anio), tabla))
                puntajes_cohortes.append(tabla[MEDIDAS + ["n_excluded_backward", "n_excluded_forward"]])
                print(f"    {anio}: {len(tabla):,} patentes.", flush=True)
        os.replace(parcial, archivo_salida)
    resumen.append(resumir(dominio, "total", pd.concat(puntajes_cohortes, ignore_index=True)))
    pd.DataFrame(resumen).assign(date_basis=reloj).to_csv(
        ruta / "comparacion.csv", index=False, encoding="utf-8-sig", float_format="%.8f")
    pd.concat(replicas, ignore_index=True).to_csv(
        ruta / "replicas_por_dia.csv", index=False, encoding="utf-8-sig", float_format="%.8f",
        date_format="%Y-%m-%d")
    return archivo_salida


# ---------------------------------------------------------------- comparación de relojes (muestra común)

def leer_resultados(ruta, reloj):
    columnas = [*CLAVE, "patent_date_used", *MEDIDAS]
    nombres = {"patent_date_used": f"{reloj}_date", **{m: f"{m}_{reloj}" for m in MEDIDAS}}
    if ruta is None:
        return pd.DataFrame(columns=columnas).rename(columns=nombres), None
    datos = pd.read_csv(ruta, usecols=[*columnas, "date_basis", *PARAMETROS],
                        dtype={"patent_id": "string", "patent_date_used": "string"})
    if datos.empty:
        return datos[columnas].rename(columns=nombres), None
    if not datos["date_basis"].eq(reloj).all() or not datos["domain"].isin(BANCOS).all():
        raise ValueError(f"{ruta.name}: revisa el tipo de fecha y los dominios.")
    configuracion = datos[PARAMETROS].drop_duplicates()
    if len(configuracion) != 1 or configuracion.isna().any().any():
        raise ValueError(f"{ruta.name}: se esperaba una única configuración de puntajes.")
    if datos["patent_date_used"].isna().any() or not np.isfinite(datos[MEDIDAS].to_numpy(dtype=float)).all():
        raise ValueError(f"{ruta.name}: hay fechas o medidas faltantes.")
    return datos[columnas].rename(columns=nombres), configuracion.iloc[0].tolist()


def comparar_relojes(archivos, salida, temporal):
    granted, config_granted = leer_resultados(archivos.get("granted"), "granted")
    filing, config_filing = leer_resultados(archivos.get("filing"), "filing")
    if config_granted is not None and config_filing is not None and config_granted != config_filing:
        raise ValueError("Los CSV de filing y granted tienen distintos k, tamaños de stock, réplicas o semillas.")
    pares = filing.merge(granted, on=CLAVE, how="inner", validate="1:1")
    pares["gap_filing_minus_granted"] = (
        pares["delta_backward_minus_forward_filing"] - pares["delta_backward_minus_forward_granted"])
    config = config_granted if config_granted is not None else config_filing
    if config is None:
        raise ValueError("Los dos CSV están vacíos. No hay resultados para reunir.")
    for nombre, valor in zip(PARAMETROS, config):
        pares[nombre] = valor
    columnas = [
        *CLAVE, "filing_date", "granted_date",
        "backward_novelty_5y_filing", "backward_novelty_5y_granted",
        "forward_novelty_5y_filing", "forward_novelty_5y_granted",
        "delta_backward_minus_forward_filing", "delta_backward_minus_forward_granted",
        "gap_filing_minus_granted", *PARAMETROS,
    ]
    ruta_pares = salida / "patentes_cuatro_metricas.csv"
    parcial = temporal / ruta_pares.name
    pares.to_csv(parcial, columns=columnas, index=False, encoding="utf-8-sig", float_format="%.8f")
    os.replace(parcial, ruta_pares)
    print(f"  Muestra común filing-granted (solo para comparar fechas): {len(pares):,} | {ruta_pares}", flush=True)


def reunir_desde(carpeta):
    carpeta = carpeta.resolve()
    archivos = {}
    for reloj in RELOJES:
        candidatos = list((carpeta / reloj).glob(f"patentes_pareadas_{reloj}_*.csv"))
        if len(candidatos) != 1:
            raise ValueError(f"Se esperaba un CSV pareado de {reloj} en {carpeta / reloj}.")
        archivos[reloj] = candidatos[0]
    with TemporaryDirectory(dir=carpeta) as temp:
        comparar_relojes(archivos, carpeta, Path(temp))


# ---------------------------------------------------------------- interfaz

def fecha_argumento(texto):
    try:
        fecha = pd.to_datetime(texto, format="%Y-%m-%d", errors="raise")
        if pd.isna(fecha):
            raise ValueError("Fecha ausente.")
        return np.datetime64(fecha, "D")
    except (TypeError, ValueError) as error:
        raise argparse.ArgumentTypeError("Usa el formato AAAA-MM-DD.") from error


def main():
    for flujo in (sys.stdout, sys.stderr):
        if hasattr(flujo, "reconfigure"):
            flujo.reconfigure(errors="backslashreplace")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--carpeta", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--csv-fechas", type=Path, help="Por defecto: patentes_con_filing_date.csv.")
    parser.add_argument("--dominio", choices=("todos", "ambos", *BANCOS), default="todos",
                        help="todos = Green, Biotechnology y KET; ambos = Green y Biotechnology.")
    parser.add_argument("--patentes-ket", type=Path, help="Por defecto: patentes_ket.csv en --carpeta.")
    parser.add_argument("--fecha", choices=("granted", "filing", "ambas"), default="ambas")
    parser.add_argument("--reunir-desde", type=Path, help="Combina los CSV existentes de una corrida con ambas fechas.")
    parser.add_argument("--stock-desde", type=fecha_argumento, help="Corte inicial para ambos relojes (si no hay uno específico).")
    parser.add_argument("--stock-hasta", type=fecha_argumento, help="Corte final para ambos relojes (si no hay uno específico).")
    parser.add_argument("--stock-desde-filing", type=fecha_argumento, help="Por defecto 1976-01-01.")
    parser.add_argument("--stock-hasta-filing", type=fecha_argumento, help="Por defecto 2018-12-31.")
    parser.add_argument("--stock-desde-granted", type=fecha_argumento, help="Por defecto, primera fecha observada.")
    parser.add_argument("--stock-hasta-granted", type=fecha_argumento, help="Por defecto, última fecha observada.")
    parser.add_argument("--umbral-caida", type=float, default=0.85,
                        help="Marca años del stock con conteo menor a esta fracción de la mediana de los 5 previos.")
    parser.add_argument("--tipos", default=",".join(TIPOS_POR_DEFECTO),
                        help="Tipos de documento a conservar, separados por coma (utility, PP, RE, D, H...). Por defecto: utility.")
    parser.add_argument("--umbral-duplicado", type=float, default=UMBRAL_DUPLICADO,
                        help="Excluye del k-NN vecinos con coseno >= este valor (casi duplicados). 1 o más lo desactiva.")
    parser.add_argument("--familias", type=Path, help="CSV opcional patent_id,family_id: excluye vecinos de la misma familia.")
    parser.add_argument("--relaciones", type=Path,
                        help="CSV opcional patent_id,related_patent_id (continuaciones, divisionales, etc.); se unen en familias.")
    parser.add_argument("--ventana", type=int, choices=(3,5,7), required=True)
    parser.add_argument("--k", type=int, default=50)
    parser.add_argument("--candidatos-por-anio", type=int, default=200)
    parser.add_argument("--replicas", type=int, default=5)
    parser.add_argument("--semilla", type=int, default=SEMILLA)
    args = parser.parse_args()
    if args.reunir_desde is not None:parser.error("No se permite mezclar corridas en esta variante.")
    if not (0 < args.k <= args.ventana * args.candidatos_por_anio) or args.replicas < 1 or args.semilla < 0:
        parser.error("Revisa k, los candidatos por tramo, las réplicas y la semilla.")
    if not 0 < args.umbral_caida < 1:
        parser.error("--umbral-caida debe estar entre 0 y 1.")
    args.tipos = ["utility" if t.strip().lower() == "utility" else t.strip().upper()
                  for t in args.tipos.split(",") if t.strip()]
    if not args.tipos:
        parser.error("--tipos no puede quedar vacío.")
    if not 0 < args.umbral_duplicado:
        parser.error("--umbral-duplicado debe ser positivo (1 o más lo desactiva).")
    for ruta in (args.familias, args.relaciones):
        if ruta is not None and not ruta.is_file():
            parser.error(f"No existe {ruta}.")
    relojes = tuple(RELOJES) if args.fecha == "ambas" else (args.fecha,)
    for reloj in relojes:
        desde, hasta = corte_efectivo(args, reloj)
        if desde is not None and hasta is not None and desde > hasta:
            parser.error(f"El corte de stock de {reloj} tiene inicio posterior al final.")

    carpeta = args.carpeta.resolve()
    dominios = {"todos": tuple(BANCOS), "ambos": ("green", "biotech")}.get(args.dominio, (args.dominio,))
    csv_fechas = args.csv_fechas or carpeta / "patentes_con_filing_date.csv"
    csv_ket = args.patentes_ket or carpeta / "patentes_ket.csv"
    archivos_npz = tuple(dict.fromkeys(b for d in dominios for b in BANCOS[d]))
    requeridos = [csv_fechas, *(carpeta / b for b in archivos_npz)]
    if "ket" in dominios:
        requeridos.append(csv_ket)
    faltantes = [str(ruta) for ruta in requeridos if not ruta.is_file()]
    if faltantes:
        parser.exit(1, "Archivos faltantes:\n  " + "\n  ".join(faltantes) + "\n")

    def texto_corte(reloj):
        desde, hasta = corte_efectivo(args, reloj)
        return f"{desde if desde is not None else 'inicio'}_{hasta if hasta is not None else 'fin'}"
    cortes = "__".join(f"{r}-{texto_corte(r)}" for r in relojes)
    dup = "nodup" if args.umbral_duplicado >= 1 else f"dup{args.umbral_duplicado:g}"
    fam = "_fam" if (args.familias or args.relaciones) else ""
    etiqueta = (f"v4_{args.fecha}_{args.dominio}_k{args.k}_m{args.ventana*args.candidatos_por_anio}_r{args.replicas}"
                f"_s{args.semilla}_{'-'.join(args.tipos)}_{dup}{fam}")
    args.ruta_salida = carpeta / "JASIST_sens" / f"w{args.ventana}_k{args.k}_m{args.ventana*args.candidatos_por_anio}_{args.dominio}_{args.fecha}"
    if args.ruta_salida.exists():parser.error(f"Ya existe {args.ruta_salida}. Conserva esa corrida por separado.")
    if args.ventana!=5:
        print("Exploratory runs: horizon",args.ventana,"years, each direction")

    try:
        args.ruta_salida.mkdir(parents=True, exist_ok=False)
        (args.ruta_salida/'spec.txt').write_text(f'{etiqueta}__{cortes}\nwindow={args.ventana}\n',encoding='utf8')
        ids_archivos = {nombre: leer_ids_banco(carpeta / nombre) for nombre in archivos_npz}
        ket = planificar_ket(csv_ket, ids_archivos, args.ruta_salida) if "ket" in dominios else None
        ids = pd.Index([], dtype="string")
        for dominio in dominios:
            if dominio == "ket":
                ids = ids.union(ket[0], sort=False)
            else:
                for nombre in BANCOS[dominio]:
                    ids = ids.union(ids_archivos[nombre].dropna().unique(), sort=False)
        del ids_archivos
        registro, ambas = leer_fechas(csv_fechas, ids, args.ruta_salida)
        del ids
        auditorias, exclusiones = [], []
        with TemporaryDirectory(dir=args.ruta_salida) as temp:
            args.parciales = Path(temp)
            por_reloj = {reloj: [] for reloj in relojes}
            for dominio in dominios:
                print(f"\nProcesando {dominio}...", flush=True)
                with abrir_stock(carpeta, dominio, ket, args.parciales) as (ids, matriz):
                    tipos = tipo_documento(ids)
                    conteo = pd.Series(tipos).value_counts()
                    exclusiones.append(pd.DataFrame({"domain": dominio, "doc_type": conteo.index,
                                                     "n_bank": conteo.values,
                                                     "kept": [t in args.tipos for t in conteo.index]}))
                    print("  Tipos de documento: " + ", ".join(f"{t}={n:,}{'' if t in args.tipos else ' (excluido)'}"
                                                             for t, n in conteo.items()), flush=True)
                    familia = leer_familias(args, ids)
                    for reloj in relojes:
                        resultado = estimar_reloj(ids, matriz, dominio, registro, ambas, reloj, args, auditorias,
                                                  tipos, familia)
                        if resultado is not None:
                            por_reloj[reloj].append(resultado)
                del matriz
            if exclusiones:
                pd.concat(exclusiones, ignore_index=True).to_csv(
                    args.ruta_salida / "exclusion_tipos.csv", index=False, encoding="utf-8-sig")
            if auditorias:
                pd.concat(auditorias, ignore_index=True).to_csv(
                    args.ruta_salida / "cobertura_stock_anual.csv", index=False, encoding="utf-8-sig",
                    float_format="%.4f")
            if not any(por_reloj.values()):
                raise ValueError("Ninguna patente cumple ambas ventanas con la cobertura y cuota indicadas.")
            consolidados = {}
            for reloj, archivos in por_reloj.items():
                if not archivos:
                    continue
                with archivos[0].open(encoding="utf-8-sig", newline="") as origen:
                    encabezado = next(origen)
                nombre = f"patentes_pareadas_{reloj}_{args.dominio}_k{args.k}.csv"
                parcial = args.parciales / f"consolidado_{nombre}"
                with parcial.open("w", encoding="utf-8-sig", newline="") as destino:
                    destino.write(encabezado)
                    for archivo in archivos:
                        with archivo.open(encoding="utf-8-sig", newline="") as origen:
                            next(origen)
                            shutil.copyfileobj(origen, destino)
                final = args.ruta_salida / reloj / nombre
                os.replace(parcial, final)
                consolidados[reloj] = final
                print(f"  Patentes pareadas ({reloj}, muestra completa): {final}", flush=True)
            if len(consolidados) == 2:
                comparar_relojes(consolidados, args.ruta_salida, args.parciales)
        if args.ventana!=5:
            # Mark final and intermediate headers accurately. The historical 5-year stock audit is unchanged.
            for archivo in args.ruta_salida.rglob('*.csv'):
                with archivo.open('r+b') as f:
                    head=f.readline()
                    new=head
                    for fld in [b'backward_novelty',b'forward_novelty',b'forward_similarity']:
                        new=new.replace(fld+b'_5y',fld+f'_{args.ventana}y'.encode())
                    if new!=head:
                        if len(new)!=len(head):raise ValueError("Longitud del encabezado distinta")
                        f.seek(0);f.write(new)
        (args.ruta_salida/'COMPLETO.txt').write_text('OK')
        print(f"\nResultados: {args.ruta_salida}", flush=True)
    except (OSError, ValueError, KeyError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
