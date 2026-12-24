"""Paso 03 (v6): análisis de Green, Biotechnology y KET con los resultados del paso 02 (v4).

Cambios de la v6 respecto de la v5 (revisión del 4-dic-2026)
1. Inicio por categoría KET: --inicio-categoria (por defecto "Nanotechnology=1997"). Además, el Bai-Perron de
   cada categoría parte en la primera cohorte desde la cual todas las cohortes tienen al menos
   --n-min-bp-categoria patentes (por defecto 30). Se usa el inicio más tardío de los dos; first_cohort lo informa.
2. Composición fija con n mínimo: una categoría con menos de --n-min-composicion patentes en una cohorte
   (por defecto 30) no entra al agregado de esa cohorte y los shares fijos se renormalizan entre las demás.
   Evita que una patente aislada reciba un peso enorme (w × share_fijo / share_t con share_t ≈ 0).
   ket_composicion_fija informa n_categories_used y categories_dropped.
3. Shift-share sin pct_within (era inestable con cambios totales chicos o componentes de signo opuesto).
   Se reportan los componentes en valores absolutos.
4. Bai-Perron KET: columna instability_without_date = bootstrap rechaza UDmax al 5 % pero el procedimiento
   secuencial no elige fecha (p. ej., fotónica en mediana).
5. Salidas en <corrida>/analisis_v6.

Cambios de la v5 respecto de la v4
- KET por categoría (requiere patentes_ket.csv con patent_id y ket): serie por categoría y reloj, Bai-Perron
  (mediana y media en filing; mediana en granted), participación de cada categoría por cohorte (conteo
  fraccional 1/k para patentes en k categorías), KET agregado con composición fija (mediana ponderada
  reponderada y media) con su Bai-Perron, y descomposición shift-share del cambio de la media entre regímenes.
  Tres figuras nuevas en inglés.
- Agrupamiento corregido en las interacciones: si los dos dominios comparten patentes, se agrupa por cohorte
  (antes Biotech vs Green agrupaba por dominio-año aunque 30 % de Biotech también está en Green).
- Salidas en <corrida>/analisis_v5.

KET se analiza como un dominio agregado con su propio stock. Se incluyen el solapamiento
de patentes con los otros dominios y las interacciones KET × post frente a Green y Biotechnology.

Cambios respecto de la versión 2 (revisión del 1-dic-2026)
1. Tipos de documento: se descartan patentes de plantas (PP), reissues (RE) y otros prefijos no utility,
   también si la corrida del paso 02 es anterior a v3 (--tipos para cambiarlo). En v2 las PP de Green
   (Δ medio −0,021) ocultaban un quiebre del dominio.
2. Estadístico principal = mediana por cohorte. Se reportan también media, media recortada al 10 %,
   p05, p95, asimetría y el porcentaje de patentes en las colas (definidas con los percentiles 5 y 95 del
   período de referencia, por defecto 1985-2005). Bai-Perron se corre sobre mediana, media, media recortada
   y colas, con recorte 0,15 (valores críticos tabulados + bootstrap AR(1)) y 0,20 (solo bootstrap y BIC).
3. Rango limpio corregido: la última cohorte de filing es el mínimo entre (a) el último año de concesión
   completo (según cobertura_stock_anual.csv del paso 02, no el máximo bruto) menos el p95 del rezago y
   (b) la última cohorte con ventana futura completa. En v2 el texto decía 2016 cuando la serie terminaba en 2013.
4. Avalancha GATT/URAA (solicitudes del 1-ene al 8-jun-1995, antes del cambio a 20 años desde la solicitud):
   tabla por período, serie mensual y Bai-Perron excluyendo esas solicitudes. Se incluye la reforma AIA
   (16-mar-2013) como control.
5. Colas: composición (novedad atrás y adelante, rezago) de las patentes en cada cola por tramo y, si la
   corrida es v3, cuántos vecinos se excluyeron por casi duplicados o familia (n_excluded_*).
6. Interacción Biotech × post para varios cortes (por defecto 2001 y 2008), con Δ original y Δ winsorizado
   al 1 % y 99 % por dominio, con y sin control por rezago.
7. Figuras con títulos, ejes y leyendas en inglés.

Se mantienen de v2: mecanismo del rezago, incertidumbre del sorteo, comparación de relojes y anticipación
ajustada (perfiles ahora en inglés: Pioneer, Isolated, Follower, Consolidated).

Dependencias: numpy, pandas, matplotlib. Sin statsmodels ni scipy.
"""

import argparse
from math import erfc, log, sqrt
from pathlib import Path
import re
import sys

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd


RELOJES = ("filing", "granted")
DOMINIOS = {"green": "Green Technologies", "biotech": "Biotechnology", "ket": "Key Enabling Technologies"}
CONTRASTES_DOMINIO = (("biotech", "green"), ("ket", "green"), ("ket", "biotech"))
CLAVE = ["patent_id", "domain"]
MEDIDAS = ["backward_novelty_5y", "forward_novelty_5y", "delta_backward_minus_forward"]
POR_DEFECTO = "resultados_novedad_fecha_exacta"
AZUL, AZUL_OSC, GRIS, ARENA, ROJO = "#2a6fdb", "#173f7a", "#9a9a92", "#f1e6d6", "#c2452d"
COLORES_DOMINIO = {"green": GRIS, "biotech": AZUL, "ket": "#228374"}
GATT_DESDE, GATT_HASTA = pd.Timestamp("1995-01-01"), pd.Timestamp("1995-06-08")
AIA = pd.Timestamp("2013-03-16")
ESTADISTICOS_BP = ("median", "mean", "trim10", "pct_left_tail", "pct_right_tail")
ETIQUETAS_EN = {"median": "median", "mean": "mean", "trim10": "10% trimmed mean",
                "pct_left_tail": "% in left tail", "pct_right_tail": "% in right tail"}
_PREFIJO = re.compile(r"^([A-Za-z]+)")

# Valores críticos asintóticos de Bai y Perron (2003, Journal of Applied Econometrics 18, tablas I y II),
# cambio solo en la media (q = 1, p = 0), recorte epsilon = 0,15, niveles 10 %, 5 % y 1 %.
# Verificados contra la tabla publicada (revisión del 1-dic-2026). Con otro recorte solo se usa el bootstrap.
VC_SUPF = {1: (7.04, 8.58, 12.29), 2: (6.28, 7.22, 9.36), 3: (5.21, 5.96, 7.60),
           4: (4.41, 4.99, 6.19), 5: (3.47, 3.91, 4.91)}
VC_UDMAX = (7.46, 8.88, 12.37)
VC_SECUENCIAL = {0: (7.04, 8.58, 12.29), 1: (8.51, 10.13, 13.89), 2: (9.41, 11.14, 14.80),
                 3: (10.04, 11.83, 15.28), 4: (10.58, 12.25, 15.76)}
NIVELES = ("10%", "5%", "1%")
RECORTE_TABULADO = 0.15


def tipo_documento(ids):
    prefijos = pd.Series(ids, dtype="string").str.extract(_PREFIJO, expand=False).str.upper()
    return prefijos.fillna("utility")


# ================================================================ lectura

def buscar_corrida(base):
    opciones = []
    for carpeta in (base, *(d for d in base.glob("*") if d.is_dir())):
        if carpeta.name.startswith("v4_") and all(
                list((carpeta / r).glob(f"patentes_pareadas_{r}_*.csv")) for r in RELOJES):
            momento = max(p.stat().st_mtime_ns for r in RELOJES for p in (carpeta / r).glob("patentes_pareadas_*.csv"))
            opciones.append((momento, carpeta))
    if not opciones:
        raise ValueError(f"No encontré una corrida v4 con ambas fechas en {base}. Usa --corrida.")
    return max(opciones)[1].resolve()


def filtrar_tipos(datos, tipos, etiqueta, registro):
    if "doc_type" not in datos:
        datos["doc_type"] = tipo_documento(datos["patent_id"]).to_numpy()
    conteo = datos.groupby(["domain", "doc_type"]).size().rename("n").reset_index()
    conteo["kept"] = conteo["doc_type"].isin(tipos)
    registro.append(conteo.assign(source=etiqueta))
    fuera = (~datos["doc_type"].isin(tipos)).sum()
    if fuera:
        print(f"  {etiqueta}: se descartan {fuera:,} patentes de tipos no incluidos "
              f"({', '.join(sorted(set(datos['doc_type']) - set(tipos)))}).", flush=True)
    return datos[datos["doc_type"].isin(tipos)].copy()


def leer_reloj(corrida, reloj, tipos, registro):
    rutas = sorted((corrida / reloj).glob(f"patentes_pareadas_{reloj}_*.csv"))
    if len(rutas) != 1:
        raise ValueError(f"Debe existir un único CSV pareado en {corrida / reloj}.")
    cabecera = pd.read_csv(rutas[0], nrows=0).columns
    columnas = [*CLAVE, "patent_date_used", "patent_year", *MEDIDAS]
    extra = [c for c in ("filing_date", "granted_date", "grant_lag_days", "n_excluded_backward",
                         "n_excluded_forward", "doc_type") if c in cabecera]
    datos = pd.read_csv(rutas[0], usecols=columnas + extra,
                        dtype={"patent_id": "string", "domain": "string", "doc_type": "string"})
    datos["patent_id"] = datos["patent_id"].str.strip()
    datos["domain"] = datos["domain"].str.strip().str.lower()
    if not datos["domain"].isin(DOMINIOS).all() or datos.duplicated(CLAVE).any():
        raise ValueError(f"{rutas[0].name}: dominios inválidos o filas repetidas.")
    for c in ("patent_date_used", "filing_date", "granted_date"):
        if c in datos:
            datos[c] = pd.to_datetime(datos[c], errors="coerce")
    if "grant_lag_days" not in datos and {"filing_date", "granted_date"} <= set(datos):
        datos["grant_lag_days"] = (datos["granted_date"] - datos["filing_date"]).dt.days
    datos = filtrar_tipos(datos, tipos, reloj, registro)
    datos["cohort"] = datos["patent_year"].astype(int)
    datos["delta"] = datos["delta_backward_minus_forward"]
    print(f"  {reloj}: {len(datos):,} patente-dominio ({rutas[0].name}).", flush=True)
    return datos


def completar_fechas(datos, comun):
    """Compatibilidad con salidas v1 sin fechas: las toma de la muestra común cuando existen."""
    if "grant_lag_days" in datos or comun is None:
        return datos
    fechas = comun[[*CLAVE, "filing_date", "granted_date"]]
    datos = datos.merge(fechas, on=CLAVE, how="left")
    datos["grant_lag_days"] = (datos["granted_date"] - datos["filing_date"]).dt.days
    print("  Aviso: el CSV no trae fechas; el rezago se completó desde la muestra común (cobertura parcial).", flush=True)
    return datos


def leer_comun(corrida, tipos, registro):
    ruta = corrida / "patentes_cuatro_metricas.csv"
    if not ruta.is_file():
        return None
    datos = pd.read_csv(ruta, dtype={"patent_id": "string", "domain": "string"})
    datos["patent_id"] = datos["patent_id"].str.strip()
    datos["domain"] = datos["domain"].str.strip().str.lower()
    if not datos["domain"].isin(DOMINIOS).all() or datos.duplicated(CLAVE).any():
        raise ValueError(f"{ruta.name}: dominios inválidos o filas patente–dominio repetidas.")
    datos = filtrar_tipos(datos, tipos, "common", registro)
    for c in ("filing_date", "granted_date"):
        datos[c] = pd.to_datetime(datos[c], errors="coerce")
    datos["lag_years"] = (datos["granted_date"] - datos["filing_date"]).dt.days / 365.25
    datos["fy"] = datos["filing_date"].dt.year
    datos["gy"] = datos["granted_date"].dt.year
    datos["delta_filing"] = datos["delta_backward_minus_forward_filing"]
    datos["delta_granted"] = datos["delta_backward_minus_forward_granted"]
    datos["gap"] = datos["delta_filing"] - datos["delta_granted"]
    return datos


def leer_replicas(corrida):
    partes = [pd.read_csv(r) for r in corrida.glob("*/*/replicas_por_dia.csv")]
    return pd.concat(partes, ignore_index=True) if partes else None


def leer_cobertura(corrida):
    ruta = corrida / "cobertura_stock_anual.csv"
    return pd.read_csv(ruta) if ruta.is_file() else None


# ================================================================ utilidades estadísticas

def p_normal(z):
    return erfc(abs(z) / sqrt(2)) if np.isfinite(z) else np.nan


def media_recortada(x, fraccion=0.10):
    x = np.sort(np.asarray(x, dtype=float))
    c = int(np.floor(fraccion * len(x)))
    return float(x[c:len(x) - c].mean()) if len(x) > 2 * c else np.nan


def ols_cluster(y, X, nombres, cluster, absorber=None):
    """MCO con efectos fijos absorbidos (una dimensión) y errores agrupados (CR1). p-valores normales."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    k_fe = 0
    if absorber is not None:
        codigos = pd.factorize(pd.Series(absorber))[0]
        k_fe = codigos.max() + 1
        def demean(v):
            medias = np.bincount(codigos, weights=v, minlength=k_fe) / np.bincount(codigos, minlength=k_fe)
            return v - medias[codigos]
        y = demean(y)
        X = np.column_stack([demean(X[:, j]) for j in range(X.shape[1])])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    u = y - X @ beta
    grupos = pd.factorize(pd.Series(cluster))[0]
    G = grupos.max() + 1
    n, k = X.shape
    puntajes = np.zeros((G, k))
    np.add.at(puntajes, grupos, X * u[:, None])
    pan = np.linalg.pinv(X.T @ X)
    ajuste = G / (G - 1) * (n - 1) / max(n - k - k_fe, 1)
    V = ajuste * pan @ (puntajes.T @ puntajes) @ pan
    se = np.sqrt(np.diag(V))
    return pd.DataFrame({"term": nombres, "coef": beta, "se": se, "z": beta / se,
                         "p_normal": [p_normal(z) for z in beta / se], "n_obs": n, "n_clusters": G})


# ================================================================ Bai-Perron (cambio en la media)

class BaiPerron:
    """Quiebres múltiples en la media de una serie corta (z = constante, q = 1, p = 0)."""

    def __init__(self, y, recorte=0.15, max_quiebres=5):
        self.y = np.asarray(y, dtype=float)
        self.T = len(self.y)
        self.h = max(int(np.floor(recorte * self.T)), 2)
        self.m_max = int(min(max_quiebres, self.T // self.h - 1))
        c1 = np.concatenate([[0.0], np.cumsum(self.y)])
        c2 = np.concatenate([[0.0], np.cumsum(self.y ** 2)])
        self._c1, self._c2 = c1, c2
        self._resolver()

    def ssr(self, i, j):
        n = j - i
        s = self._c1[j] - self._c1[i]
        return self._c2[j] - self._c2[i] - s * s / n

    def _resolver(self):
        T, h = self.T, self.h
        inf = np.inf
        self.costo = np.full((self.m_max + 1, T + 1), inf)
        self.previo = np.full((self.m_max + 1, T + 1), -1, dtype=int)
        for j in range(h, T + 1):
            self.costo[0, j] = self.ssr(0, j)
        for m in range(1, self.m_max + 1):
            for j in range((m + 1) * h, T + 1):
                mejor, arg = inf, -1
                for k in range(m * h, j - h + 1):
                    v = self.costo[m - 1, k] + self.ssr(k, j)
                    if v < mejor:
                        mejor, arg = v, k
                self.costo[m, j], self.previo[m, j] = mejor, arg

    def particion(self, m):
        cortes, j = [], self.T
        for mm in range(m, 0, -1):
            j = self.previo[mm, j]
            cortes.append(j)
        return sorted(cortes)

    def ssr_m(self, m):
        return self.costo[m, self.T]

    def supF(self, m):
        s0, sm = self.ssr_m(0), self.ssr_m(m)
        return (self.T - (m + 1)) / m * (s0 - sm) / sm if sm > 0 else np.nan

    def supF_secuencial(self, l):
        """sup-F(l+1 | l): mejor quiebre adicional dentro de algún segmento de la partición óptima con l quiebres."""
        bordes = [0, *self.particion(l), self.T]
        s_l = self.ssr_m(l)
        mejor = s_l
        for a, b in zip(bordes[:-1], bordes[1:]):
            if b - a < 2 * self.h:
                continue
            base = self.ssr(a, b)
            for tau in range(a + self.h, b - self.h + 1):
                mejor = min(mejor, s_l - base + self.ssr(a, tau) + self.ssr(tau, b))
        # Varianza del modelo con l+1 quiebres: con l = 0 coincide con sup-F(1).
        sigma2 = mejor / (self.T - (l + 2))
        return (s_l - mejor) / sigma2 if sigma2 > 0 else np.nan

    def criterios(self):
        filas = []
        for m in range(self.m_max + 1):
            p = (m + 1) + m
            s = self.ssr_m(m)
            filas.append({"m": m, "ssr": s,
                          "BIC": log(s / self.T) + p * log(self.T) / self.T,
                          "LWZ": log(s / (self.T - p)) + p * 0.299 * log(self.T) ** 2.1 / self.T})
        return pd.DataFrame(filas)


def bootstrap_ar1(y, recorte, max_quiebres, repeticiones, rng, m_ajuste):
    """Distribución de sup-F(1) y UDmax bajo H0 (sin quiebre) con errores AR(1).

    La autocorrelación se estima con los residuos del modelo con m_ajuste quiebres (elegido por BIC):
    estimarla sobre la serie sin quiebres confunde los cambios de media con persistencia y deja al test sin potencia.
    """
    y = np.asarray(y, dtype=float)
    bp = BaiPerron(y, recorte, max_quiebres)
    bordes = [0, *(bp.particion(m_ajuste) if m_ajuste else []), len(y)]
    e = np.concatenate([y[a:b] - y[a:b].mean() for a, b in zip(bordes[:-1], bordes[1:])])
    rho = float(np.clip(np.dot(e[1:], e[:-1]) / np.dot(e[:-1], e[:-1]), -0.95, 0.95)) if len(e) > 3 else 0.0
    v = e[1:] - rho * e[:-1]
    v = v - v.mean()
    T = len(e)
    sup1, ud = np.empty(repeticiones), np.empty(repeticiones)
    for r in range(repeticiones):
        choques = rng.choice(v, size=T + 50, replace=True)
        serie = np.empty(T + 50)
        serie[0] = choques[0]
        for t in range(1, T + 50):
            serie[t] = rho * serie[t - 1] + choques[t]
        bp = BaiPerron(serie[50:], recorte, max_quiebres)
        sup1[r] = bp.supF(1)
        ud[r] = max(bp.supF(m) for m in range(1, bp.m_max + 1))
    return rho, sup1, ud


def analizar_quiebres(serie, anios, etiqueta, recorte, max_quiebres, bootstrap, rng):
    """Bai-Perron en la media de una serie anual. Con recorte 0,15 usa valores tabulados y procedimiento
    secuencial; con otro recorte decide con BIC y el bootstrap AR(1) (no hay tabla cargada)."""
    serie = np.asarray(serie, dtype=float)
    bp = BaiPerron(serie, recorte, max_quiebres)
    if bp.m_max < 1:
        return [], [], []
    tabulado = abs(recorte - RECORTE_TABULADO) < 1e-9
    filas, regimenes = [], []
    supf = {m: bp.supF(m) for m in range(1, bp.m_max + 1)}
    udmax = max(supf.values())
    m_seq = np.nan
    if tabulado:
        m_seq = 0
        for l in range(0, bp.m_max):
            f = bp.supF_secuencial(l)
            vc = VC_SECUENCIAL.get(l, (np.nan,) * 3)[1]
            if np.isfinite(f) and f > vc:
                m_seq = l + 1
            else:
                break
    crit = bp.criterios()
    m_bic = int(crit.loc[crit["BIC"].idxmin(), "m"])
    m_lwz = int(crit.loc[crit["LWZ"].idxmin(), "m"])
    rho, sup1_b, ud_b = (np.nan, None, None)
    if bootstrap > 0:
        rho, sup1_b, ud_b = bootstrap_ar1(serie, recorte, max_quiebres, bootstrap, rng, m_bic)
    base = {**etiqueta, "trimming": recorte, "T": bp.T, "h_min_segment": bp.h, "first_cohort": int(anios[0]),
            "last_cohort": int(anios[-1]), "m_max_tested": bp.m_max}
    nan3 = (np.nan,) * 3
    for m in range(1, bp.m_max + 1):
        cortes = bp.particion(m)
        vc = VC_SUPF.get(m, nan3) if tabulado else nan3
        vcs = VC_SECUENCIAL.get(m - 1, nan3) if tabulado else nan3
        filas.append({**base, "m": m, "break_first_years": "|".join(str(int(anios[c])) for c in cortes),
                      "supF_m": supf[m], **{f"cv_supF_{n}": v for n, v in zip(NIVELES, vc)},
                      "supF_m_signif_5pct": supf[m] > vc[1] if tabulado else np.nan,
                      "supF_seq_m_given_m_minus_1": bp.supF_secuencial(m - 1),
                      **{f"cv_seq_{n}": v for n, v in zip(NIVELES, vcs)},
                      "BIC": crit.loc[m, "BIC"], "LWZ": crit.loc[m, "LWZ"]})
    boot_p_ud = float(np.mean(ud_b >= udmax)) if ud_b is not None else np.nan
    resumen = {**base, "UDmax": udmax,
               **{f"cv_UDmax_{n}": v for n, v in zip(NIVELES, VC_UDMAX if tabulado else nan3)},
               "UDmax_signif_5pct": (udmax > VC_UDMAX[1]) if tabulado else np.nan,
               "m_sequential_5pct": m_seq, "m_BIC": m_bic, "m_LWZ": m_lwz, "ar1_rho_residuals": rho,
               "supF1": supf[1],
               "boot_cv95_supF1": np.quantile(sup1_b, 0.95) if sup1_b is not None else np.nan,
               "boot_p_supF1": float(np.mean(sup1_b >= supf[1])) if sup1_b is not None else np.nan,
               "boot_cv95_UDmax": np.quantile(ud_b, 0.95) if ud_b is not None else np.nan,
               "boot_p_UDmax": boot_p_ud}
    # Regla de reporte: hay quiebres solo si el bootstrap AR(1) rechaza "sin quiebres" (UDmax) al 5 %.
    # Número de quiebres: secuencial al 5 % si hay tabla (recorte 0,15); si no, BIC.
    rechaza = (not np.isfinite(boot_p_ud)) or boot_p_ud < 0.05
    m_elegido = (int(m_seq) if tabulado else m_bic) if rechaza else 0
    resumen["m_reported"] = m_elegido
    resumen["m_rule"] = ("sequential 5%" if tabulado else "BIC") + " if bootstrap UDmax p < 0.05"
    bordes = [0, *(bp.particion(m_elegido) if m_elegido else []), bp.T]
    resumen["breaks_reported"] = "|".join(str(int(anios[c])) for c in bordes[1:-1])
    for i, (a, b) in enumerate(zip(bordes[:-1], bordes[1:])):
        regimenes.append({**etiqueta, "trimming": recorte, "regime": i + 1, "from_cohort": int(anios[a]),
                          "to_cohort": int(anios[b - 1]), "n_cohorts": b - a,
                          "regime_level": float(np.mean(serie[a:b]))})
    return [resumen], filas, regimenes


# ================================================================ rango limpio

def ultimo_anio_completo(cobertura, umbral):
    """Último año común de concesión con conteo normal (ignora años finales con caída)."""
    if cobertura is None:
        return None, "sin cobertura_stock_anual.csv"
    g = cobertura[cobertura["date_basis"] == "granted"].copy()
    if g.empty:
        return None, "cobertura sin filas granted"
    ultimos = {}
    for dominio, t in g.groupby("domain"):
        t = t.sort_values("year")
        ok = t["ratio_to_prev_median"].fillna(1).ge(umbral).to_numpy()
        anios = t["year"].to_numpy()
        # Recorre desde el final y descarta los años finales con caída.
        i = len(ok) - 1
        while i >= 0 and not ok[i]:
            i -= 1
        ultimos[dominio] = int(anios[i]) if i >= 0 else int(anios[-1])
    return min(ultimos.values()), ", ".join(f"{d} {a}" for d, a in ultimos.items())


def rango_limpio(filing, cobertura, args):
    """Última cohorte de filing = min(último año de concesión completo − p95 del rezago,
    última cohorte con ventana futura completa en todos los dominios)."""
    hasta_ventana = int(filing.groupby("domain")["cohort"].max().min())
    if args.hasta_filing is not None:
        return min(args.hasta_filing, hasta_ventana), f"argumento ({args.hasta_filing}); ventana {hasta_ventana}"
    if "grant_lag_days" not in filing or filing["grant_lag_days"].notna().sum() == 0:
        return hasta_ventana, "sin rezago disponible: se usa la última cohorte con ventana completa"
    completo, detalle = ultimo_anio_completo(cobertura, args.umbral_caida)
    if completo is None:
        completo = int(filing.groupby("domain")["granted_date"].max().dt.year.min()) - 1
        detalle = f"aproximado: concesión máxima − 1 ({detalle})"
    referencia = filing.loc[filing["cohort"] <= completo - 12, "grant_lag_days"].dropna() / 365.25
    if len(referencia) < 100:
        referencia = filing["grant_lag_days"].dropna() / 365.25
    p95 = float(np.quantile(referencia, 0.95))
    hasta_rezago = int(np.floor(completo - p95))
    hasta = min(hasta_rezago, hasta_ventana)
    motivo = (f"min(último año de concesión completo {completo} [{detalle}] − p95 rezago {p95:.2f} = {hasta_rezago}; "
              f"última cohorte con ventana futura completa {hasta_ventana})")
    return hasta, motivo


# ================================================================ estadísticos por cohorte y colas

def estadisticos_cohorte(datos, reloj, ref_desde, ref_hasta):
    filas, umbrales = [], []
    for dominio, g in datos.groupby("domain"):
        ref = g.loc[g["cohort"].between(ref_desde, ref_hasta), "delta"]
        if len(ref) < 100:
            ref = g["delta"]
        lo, hi = float(ref.quantile(0.05)), float(ref.quantile(0.95))
        umbrales.append({"domain": dominio, "date_basis": reloj, "ref_from": ref_desde, "ref_to": ref_hasta,
                         "left_tail_cut_p05": lo, "right_tail_cut_p95": hi})
        lag = g["grant_lag_days"] / 365.25 if "grant_lag_days" in g else pd.Series(np.nan, index=g.index)
        for cohorte, h in g.groupby("cohort"):
            x = h["delta"]
            filas.append({"domain": dominio, "date_basis": reloj, "cohort": cohorte, "n": len(h),
                          "mean": x.mean(), "median": x.median(), "trim10": media_recortada(x),
                          "p05": x.quantile(0.05), "p95": x.quantile(0.95), "sd": x.std(), "skew": x.skew(),
                          "pct_left_tail": 100 * (x < lo).mean(), "pct_right_tail": 100 * (x > hi).mean(),
                          "mean_backward_novelty": h["backward_novelty_5y"].mean(),
                          "mean_forward_novelty": h["forward_novelty_5y"].mean(),
                          "lag_mean_years": lag.loc[h.index].mean(),
                          "lag_p90_years": lag.loc[h.index].quantile(0.9)})
    return pd.DataFrame(filas), pd.DataFrame(umbrales)


def composicion_colas(datos, umbrales, reloj, desde, hasta):
    filas = []
    d = datos[datos["cohort"].between(desde, hasta)]
    tramos = [(desde, 1992), (1993, 2000), (2001, 2008), (2009, hasta)]
    for dominio, g in d.groupby("domain"):
        u = umbrales[(umbrales["domain"] == dominio) & (umbrales["date_basis"] == reloj)].iloc[0]
        grupo = np.select([g["delta"] < u["left_tail_cut_p05"], g["delta"] > u["right_tail_cut_p95"]],
                          ["left_tail", "right_tail"], "center")
        for a, b in tramos:
            if a > b:
                continue
            en = g["cohort"].between(a, b).to_numpy()
            for nombre in ("left_tail", "center", "right_tail"):
                h = g[en & (grupo == nombre)]
                if h.empty:
                    continue
                fila = {"domain": dominio, "date_basis": reloj, "period": f"{a}-{b}", "group": nombre, "n": len(h),
                        "pct_of_period": 100 * len(h) / en.sum(),
                        "mean_backward_novelty": h["backward_novelty_5y"].mean(),
                        "mean_forward_novelty": h["forward_novelty_5y"].mean(),
                        "p05_backward_novelty": h["backward_novelty_5y"].quantile(0.05),
                        "lag_mean_years": (h["grant_lag_days"] / 365.25).mean() if "grant_lag_days" in h else np.nan}
                if "n_excluded_backward" in h:
                    fila["pct_with_excluded_neighbors"] = 100 * (h["n_excluded_backward"].gt(0)
                                                                 | h["n_excluded_forward"].gt(0)).mean()
                    fila["mean_n_excluded_backward"] = h["n_excluded_backward"].mean()
                    fila["mean_n_excluded_forward"] = h["n_excluded_forward"].mean()
                filas.append(fila)
    return pd.DataFrame(filas)


def exclusiones_por_cohorte(datos, reloj):
    if "n_excluded_backward" not in datos:
        return pd.DataFrame()
    g = datos.assign(alguno=datos["n_excluded_backward"].gt(0) | datos["n_excluded_forward"].gt(0))
    return (g.groupby(["domain", "cohort"])
            .agg(n=("delta", "size"), pct_with_excluded_neighbors=("alguno", lambda s: 100 * s.mean()),
                 mean_n_excluded_backward=("n_excluded_backward", "mean"),
                 mean_n_excluded_forward=("n_excluded_forward", "mean"))
            .reset_index().assign(date_basis=reloj))


# ================================================================ GATT y AIA

def efectos_legales(filing):
    if "filing_date" not in filing:
        return pd.DataFrame(), pd.DataFrame()
    f = filing.dropna(subset=["filing_date"])
    filas = []
    cortes = {
        "GATT/URAA": (["1994-01-01", "1995-01-01", "1995-06-09", "1996-01-01", "1997-01-01"],
                      ["1994", "1995 Jan 1-Jun 8 (rush)", "1995 Jun 9-Dec 31", "1996"]),
        "AIA": (["2012-01-01", "2013-01-01", "2013-03-16", "2014-01-01"],
                ["2012", "2013 Jan 1-Mar 15 (rush)", "2013 Mar 16-Dec 31"]),
    }
    for evento, (bordes, etiquetas) in cortes.items():
        bordes = pd.to_datetime(bordes)
        for dominio, g in f.groupby("domain"):
            for a, b, etq in zip(bordes[:-1], bordes[1:], etiquetas):
                h = g[(g["filing_date"] >= a) & (g["filing_date"] < b)]
                if h.empty:
                    continue
                meses = (b - a).days / 30.4375
                filas.append({"event": evento, "domain": dominio, "period": etq, "n": len(h),
                              "filings_per_month": len(h) / meses, "mean_delta": h["delta"].mean(),
                              "median_delta": h["delta"].median(),
                              "mean_backward_novelty": h["backward_novelty_5y"].mean(),
                              "mean_forward_novelty": h["forward_novelty_5y"].mean(),
                              "lag_mean_years": (h["grant_lag_days"] / 365.25).mean()
                              if "grant_lag_days" in h else np.nan})
    mensual = (f[f["filing_date"].between("1993-01-01", "1997-12-31")]
               .assign(month=lambda x: x["filing_date"].dt.to_period("M").dt.to_timestamp())
               .groupby(["domain", "month"])["delta"].agg(n="size", median_delta="median", mean_delta="mean")
               .reset_index())
    return pd.DataFrame(filas), mensual


def es_avalancha_gatt(datos):
    if "filing_date" not in datos:
        return pd.Series(False, index=datos.index)
    return datos["filing_date"].between(GATT_DESDE, GATT_HASTA)


# ================================================================ series, deriva y varianza

def deriva_y_varianza(datos, reloj):
    series, var = [], []
    for dominio, g in datos.groupby("domain"):
        anual = g.groupby("cohort").agg(mean_delta=("delta", "mean"), median_delta=("delta", "median"),
                                        level=("backward_novelty_5y", "mean"))
        nivel = anual["level"].to_dict()
        anual["field_drift"] = [np.mean([nivel[y + 1], nivel[y + 2]]) - np.mean([nivel[y - 1], nivel[y - 2]])
                                if all(a in nivel for a in (y - 2, y - 1, y + 1, y + 2)) else np.nan
                                for y in anual.index]
        ok = anual[["mean_delta", "median_delta", "field_drift"]].dropna()
        centrada = g["delta"] - g.groupby("cohort")["delta"].transform("mean")
        total = g["delta"].var(ddof=0)
        dentro = (centrada ** 2).mean()
        var.append({"domain": dominio, "date_basis": reloj, "n": len(g), "n_cohorts": g["cohort"].nunique(),
                    "pct_within_cohort": 100 * dentro / total, "pct_between_cohorts": 100 * (1 - dentro / total),
                    "r_cohort_mean_delta_vs_field_drift": ok["mean_delta"].corr(ok["field_drift"]) if len(ok) > 5 else np.nan,
                    "r_cohort_median_delta_vs_field_drift": ok["median_delta"].corr(ok["field_drift"]) if len(ok) > 5 else np.nan,
                    "n_cohorts_with_drift": len(ok)})
        series.append(anual.reset_index().assign(domain=dominio, date_basis=reloj))
    return (pd.concat(series, ignore_index=True) if series else pd.DataFrame()), pd.DataFrame(var)


# ================================================================ rezago, interacción, sorteo, relojes

def mecanismo_rezago(comun, filing, desde, hasta):
    filas, bins = [], []
    if comun is not None:
        c = comun[comun["fy"].between(desde, hasta) & comun["lag_years"].ge(0)]
        for dominio, g in c.groupby("domain"):
            for y, nombre in (("gap", "delta_filing_minus_delta_granted"), ("delta_granted", "delta_granted"),
                              ("delta_filing", "delta_filing")):
                r = ols_cluster(g[y], g[["lag_years"]], ["lag_years"], g["fy"], absorber=g["fy"])
                filas.append(r.assign(domain=dominio, outcome=nombre, sample="common sample, filing-year FE"))
            tramos = pd.cut(g["lag_years"], [-0.01, 1, 2, 3, 4, 5, 6, 8, 60],
                            labels=["≤1", "1-2", "2-3", "3-4", "4-5", "5-6", "6-8", ">8"])
            bins.append(g.groupby(tramos, observed=True).agg(n=("gap", "size"), mean_gap=("gap", "mean"),
                                                            median_gap=("gap", "median"))
                        .reset_index().rename(columns={"lag_years": "lag_bin"}).assign(domain=dominio))
    if "grant_lag_days" in filing:
        f = filing[filing["cohort"].between(desde, hasta) & filing["grant_lag_days"].ge(0)].copy()
        f["lag_years"] = f["grant_lag_days"] / 365.25
        for dominio, g in f.groupby("domain"):
            r = ols_cluster(g["delta"], g[["lag_years"]], ["lag_years"], g["cohort"], absorber=g["cohort"])
            filas.append(r.assign(domain=dominio, outcome="delta_filing", sample="full filing sample, filing-year FE"))
    return (pd.concat(filas, ignore_index=True) if filas else pd.DataFrame(),
            pd.concat(bins, ignore_index=True) if bins else pd.DataFrame())


def winsorizar(datos, columna="delta"):
    lo = datos.groupby("domain")[columna].transform(lambda s: s.quantile(0.01))
    hi = datos.groupby("domain")[columna].transform(lambda s: s.quantile(0.99))
    return datos[columna].clip(lo, hi)


def interaccion(datos, reloj, desde, cortes, ultimos, objetivo="biotech", referencia="green"):
    filas = []
    datos = datos[datos["domain"].isin((objetivo, referencia))]
    if datos["domain"].nunique() < 2:
        return pd.DataFrame()
    # v5: si alguna patente pertenece a los dos dominios (p. ej., 30 % de Biotech también está en Green),
    # sus dos observaciones están correlacionadas y deben quedar en el mismo grupo: se agrupa por cohorte.
    ids_obj = set(datos.loc[datos["domain"] == objetivo, "patent_id"])
    ids_ref = set(datos.loc[datos["domain"] == referencia, "patent_id"])
    n_compartidas = len(ids_obj & ids_ref)
    usa_ket = n_compartidas > 0
    if usa_ket:
        comunes = datos.groupby("cohort")["domain"].nunique()
        datos = datos[datos["cohort"].isin(comunes.index[comunes == 2])]
    tiene_rezago = "grant_lag_days" in datos and datos["grant_lag_days"].notna().any()
    datos = datos.assign(delta_w=winsorizar(datos))
    for corte in cortes:
        for hasta in ultimos:
            g = datos[datos["cohort"].between(desde, hasta)]
            if tiene_rezago:
                g = g[g["grant_lag_days"].ge(0)]
            if g["cohort"].max() < corte + 1 or g["cohort"].min() >= corte or g["domain"].nunique() < 2:
                continue
            focal = g["domain"].eq(objetivo).to_numpy(float)
            post = g["cohort"].ge(corte).to_numpy(float)
            if np.unique(2 * focal + post).size < 4:
                continue
            cluster = g["cohort"] if usa_ket else g["domain"] + "_" + g["cohort"].astype(str)
            columnas = [np.ones(len(g)), focal, post, focal * post]
            nombres = ["const", "target", "post", "target_x_post"]
            especificaciones = [("no_lag_control", columnas, nombres)]
            if tiene_rezago:
                lag = g["grant_lag_days"].to_numpy(float) / 365.25
                especificaciones.append(("patent_lag_control", columnas + [lag, focal * lag],
                                         nombres + ["lag_years", "target_x_lag"]))
            for resultado in ("delta", "delta_w"):
                for nombre, cols, noms in especificaciones:
                    r = ols_cluster(g[resultado], np.column_stack(cols), noms, cluster)
                    fila = r.set_index("term").loc["target_x_post"]
                    filas.append({"date_basis": reloj, "target_domain": objetivo, "reference_domain": referencia,
                                  "cluster_by": "cohort" if usa_ket else "domain_cohort",
                                  "n_shared_patents": n_compartidas,
                                  "outcome": "delta" if resultado == "delta" else "delta_winsorized_1_99",
                                  "model": nombre, "first_cohort": desde, "last_cohort": hasta, "post_from": corte,
                                  "coef": fila["coef"], "se": fila["se"], "p_normal": fila["p_normal"],
                                  "n_obs": int(fila["n_obs"]), "n_clusters": int(fila["n_clusters"])})
    return pd.DataFrame(filas)


def solapamiento_dominios(datos, reloj, desde, hasta):
    """Compara el Δ calculado en dos stocks para las mismas patentes."""
    muestra = datos.loc[datos["cohort"].between(desde, hasta), ["patent_id", "domain", "cohort", "delta"]]
    grupos = {d: g.set_index("patent_id") for d, g in muestra.groupby("domain")}
    filas = []
    for objetivo, referencia in CONTRASTES_DOMINIO:
        if objetivo not in grupos or referencia not in grupos:
            continue
        a, b = grupos[objetivo], grupos[referencia]
        pares = a.join(b, how="inner", lsuffix="_objetivo", rsuffix="_referencia", validate="1:1")
        if pares["cohort_objetivo"].ne(pares["cohort_referencia"]).any():
            raise ValueError(f"{reloj}: los mismos IDs tienen distinta cohorte entre {objetivo} y {referencia}.")
        cambio = pares["delta_objetivo"] - pares["delta_referencia"]
        filas.append({"date_basis": reloj, "target_domain": objetivo, "reference_domain": referencia,
                      "first_cohort": desde, "last_cohort": hasta,
                      "n_target": len(a), "n_reference": len(b), "n_shared": len(pares),
                      "pct_shared_of_target": 100 * len(pares) / len(a),
                      "pct_shared_of_reference": 100 * len(pares) / len(b),
                      "mean_paired_delta_target_minus_reference": cambio.mean(),
                      "median_paired_delta_target_minus_reference": cambio.median(),
                      "median_abs_paired_delta_change": cambio.abs().median()})
    return pd.DataFrame(filas)


def incertidumbre_sorteo(replicas):
    if replicas is None or replicas.empty:
        return pd.DataFrame()
    r = replicas.copy()
    r["delta"] = r["mean_backward_novelty"] - r["mean_forward_novelty"]
    r["peso"] = r["n_focal"] * r["delta"]
    anual = r.groupby(["domain", "date_basis", "patent_year", "replica"]).agg(
        n=("n_focal", "sum"), suma=("peso", "sum")).reset_index()
    anual["mean_delta"] = anual["suma"] / anual["n"]
    return anual.groupby(["domain", "date_basis", "patent_year"]).agg(
        n_replicas=("replica", "nunique"), mean_delta=("mean_delta", "mean"),
        sd_delta_across_replicas=("mean_delta", "std")).reset_index()


def comparar_relojes(comun, desde, hasta, top):
    if comun is None:
        return pd.DataFrame()
    filas = []
    c = comun[comun["fy"].between(desde, hasta)].copy()
    for clk in RELOJES:
        c[f"dc_{clk}"] = c[f"delta_{clk}"] - c.groupby(["domain", "fy"])[f"delta_{clk}"].transform("mean")
    for dominio, g in c.groupby("domain"):
        corte_f = g.groupby("fy")["dc_filing"].transform(lambda x: x.quantile(1 - top))
        corte_g = g.groupby("fy")["dc_granted"].transform(lambda x: x.quantile(1 - top))
        a, b = g["dc_filing"] >= corte_f, g["dc_granted"] >= corte_g
        filas.append({
            "domain": dominio, "n_common": len(g), "first_filing_cohort": desde, "last_filing_cohort": hasta,
            "mean_backward_filing_minus_granted": (g["backward_novelty_5y_filing"] - g["backward_novelty_5y_granted"]).mean(),
            "mean_forward_filing_minus_granted": (g["forward_novelty_5y_filing"] - g["forward_novelty_5y_granted"]).mean(),
            "spearman_backward": g["backward_novelty_5y_filing"].corr(g["backward_novelty_5y_granted"], method="spearman"),
            "spearman_delta": g["delta_filing"].corr(g["delta_granted"], method="spearman"),
            "spearman_delta_centered": g["dc_filing"].corr(g["dc_granted"], method="spearman"),
            "pct_sign_flip": 100 * ((g["delta_filing"] * g["delta_granted"]) < 0).mean(),
            f"pct_top{int(round(top * 100))}_retained": 100 * (a & b).sum() / a.sum(),
            f"jaccard_top{int(round(top * 100))}": (a & b).sum() / (a | b).sum(),
        })
    return pd.DataFrame(filas)


def anticipacion_ajustada(datos, reloj, top):
    """A = residuo estandarizado de la similitud futura (−N adelante) sobre la novedad hacia atrás, por dominio-cohorte."""
    d = datos[[*CLAVE, "cohort", "backward_novelty_5y", "forward_novelty_5y", "delta"]].copy()
    grupo = [d["domain"], d["cohort"]]
    x = d["backward_novelty_5y"]
    y = -d["forward_novelty_5y"]
    xc = x - x.groupby(grupo).transform("mean")
    yc = y - y.groupby(grupo).transform("mean")
    pendiente = (xc * yc).groupby(grupo).transform("sum") / (xc ** 2).groupby(grupo).transform("sum")
    resid = yc - pendiente * xc
    d["anticipation_adj"] = resid / resid.groupby(grupo).transform("std")
    d["novelty_z"] = xc / x.groupby(grupo).transform("std")
    d["delta_centered"] = d["delta"] - d["delta"].groupby(grupo).transform("mean")
    alto_n = d["novelty_z"] > 0
    alto_a = d["anticipation_adj"] > 0
    perfiles = ("Pioneer", "Isolated", "Follower", "Consolidated")
    d["profile"] = np.select([alto_n & alto_a, alto_n & ~alto_a, ~alto_n & alto_a], perfiles[:3], perfiles[3])
    qn = d.groupby(["domain", "cohort"])["novelty_z"].transform(lambda s: s.quantile(1 - top))
    qa = d.groupby(["domain", "cohort"])["anticipation_adj"].transform(lambda s: s.quantile(1 - top))
    d["textual_SB_candidate"] = (d["novelty_z"] >= qn) & (d["anticipation_adj"] >= qa)
    d["date_basis"] = reloj
    resumen = pd.DataFrame([{
        "domain": dominio, "date_basis": reloj, "n": len(g),
        "corr_novelty_vs_delta_centered": g["novelty_z"].corr(g["delta_centered"]),
        "corr_novelty_vs_anticipation": g["novelty_z"].corr(g["anticipation_adj"]),
        "corr_delta_centered_vs_anticipation": g["delta_centered"].corr(g["anticipation_adj"]),
        "pct_candidates": 100 * g["textual_SB_candidate"].mean(),
        "pct_candidates_expected_if_independent": 100 * top * top,
        **{f"pct_{p}": 100 * g["profile"].eq(p).mean() for p in perfiles},
    } for dominio, g in d.groupby("domain")])
    return d, resumen


# ================================================================ figuras (en inglés)

def _limpiar(ax):
    for lado in ("top", "right"):
        ax.spines[lado].set_visible(False)


def fig_series(stats, regimenes, hasta_f, dominios):
    fig, ejes = plt.subplots(1, len(dominios), figsize=(6.2 * len(dominios), 4.4), squeeze=False, sharey=True)
    for ax, dominio in zip(ejes[0], dominios):
        f = stats[(stats["domain"] == dominio) & (stats["date_basis"] == "filing")]
        g = stats[(stats["domain"] == dominio) & (stats["date_basis"] == "granted")]
        ax.plot(f["cohort"], f["median"], "-", color=AZUL, lw=2.0, label="Median ΔN (filing cohorts)")
        ax.plot(f["cohort"], f["mean"], "--", color=AZUL, lw=1.1, alpha=0.8, label="Mean ΔN (filing cohorts)")
        ax.plot(g["cohort"], g["median"], ":", color=GRIS, lw=1.6, label="Median ΔN (grant cohorts)")
        reg = regimenes
        if not regimenes.empty:
            reg = regimenes[(regimenes["domain"] == dominio) & (regimenes["date_basis"] == "filing")
                            & (regimenes["stat"] == "median") & (regimenes["sample"] == "main")
                            & np.isclose(regimenes["trimming"], RECORTE_TABULADO)]
        for fila in reg.itertuples():
            ax.hlines(fila.regime_level, fila.from_cohort - 0.5, fila.to_cohort + 0.5, color=AZUL_OSC, lw=3, alpha=0.6,
                      label="Bai-Perron regime (median)" if fila.regime == 1 else None)
            if fila.regime > 1:
                ax.axvline(fila.from_cohort - 0.5, color="#555", ls=":", lw=1)
        xmax = max(hasta_f + 1, stats["cohort"].max())
        ax.axvspan(hasta_f + 0.5, xmax + 0.5, color=ARENA, zorder=0, label="Filing cohorts outside clean range")
        ax.axhline(0, color="#555", lw=0.8)
        ax.set_title(DOMINIOS[dominio], loc="left", fontweight="bold")
        ax.set_xlabel("Cohort year")
        _limpiar(ax)
    ejes[0, 0].set_ylabel("Anticipation ΔN = backward − forward novelty")
    h, l = ejes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=8, loc="lower center", ncol=5)
    fig.suptitle("Anticipation (ΔN) by cohort and Bai-Perron regimes (median, filing clock, utility patents)",
                 x=0.01, ha="left", fontsize=10, fontweight="bold")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    return fig


def fig_colas(stats, hasta_f, dominios):
    fig, ejes = plt.subplots(1, len(dominios), figsize=(6.2 * len(dominios), 3.8), squeeze=False, sharey=True)
    for ax, dominio in zip(ejes[0], dominios):
        f = stats[(stats["domain"] == dominio) & (stats["date_basis"] == "filing")]
        ax.plot(f["cohort"], f["pct_left_tail"], "-", color=ROJO, lw=1.8, label="Left tail (ΔN < reference p5)")
        ax.plot(f["cohort"], f["pct_right_tail"], "-", color=AZUL, lw=1.8, label="Right tail (ΔN > reference p95)")
        ax.axhline(5, color="#555", lw=0.8, ls="--", label="5% (reference period)")
        ax.axvspan(hasta_f + 0.5, max(hasta_f + 1, f["cohort"].max()) + 0.5, color=ARENA, zorder=0)
        ax.set_title(DOMINIOS[dominio], loc="left", fontweight="bold")
        ax.set_xlabel("Filing cohort")
        _limpiar(ax)
    ejes[0, 0].set_ylabel("Share of patents (%)")
    h, l = ejes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=8, loc="lower center", ncol=3)
    fig.suptitle("Tails of the anticipation (ΔN) distribution by filing cohort", x=0.01, ha="left", fontsize=10, fontweight="bold")
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    return fig


def fig_gatt(mensual, dominios):
    fig, ejes = plt.subplots(1, len(dominios), figsize=(6.2 * len(dominios), 3.8), squeeze=False)
    if mensual.empty:
        ejes[0, 0].text(0.5, 0.5, "No filing dates available", ha="center")
        return fig
    for ax, dominio in zip(ejes[0], dominios):
        m = mensual[mensual["domain"] == dominio]
        ax.bar(m["month"], m["n"], width=25, color=GRIS, alpha=0.6, label="Filings per month")
        ax.set_ylabel("Filings per month")
        ax2 = ax.twinx()
        ax2.plot(m["month"], m["median_delta"], "-", color=AZUL, lw=1.6, label="Median ΔN")
        ax2.axhline(0, color="#555", lw=0.6)
        ax2.set_ylabel("Median ΔN")
        ax.axvline(GATT_HASTA, color=ROJO, ls="--", lw=1.2, label="GATT/URAA term change (Jun 8, 1995)")
        ax.set_title(DOMINIOS[dominio], loc="left", fontweight="bold")
        ax.set_xlabel("Filing month")
        ax.spines["top"].set_visible(False)
        ax2.spines["top"].set_visible(False)
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = ax2.get_legend_handles_labels()
    fig.legend(h1 + h2, l1 + l2, frameon=False, fontsize=8, loc="lower center", ncol=3)
    fig.suptitle("Pre-GATT filing rush and anticipation (ΔN), 1993-1997", x=0.01, ha="left", fontsize=10, fontweight="bold")
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    return fig


def fig_rezago(bins, dominios):
    fig, ax = plt.subplots(figsize=(7.6, 3.6))
    if bins.empty:
        ax.text(0.5, 0.5, "No common sample", ha="center")
        return fig
    etiquetas = list(bins["lag_bin"].astype(str).unique())
    x = np.arange(len(etiquetas))
    w = 0.8 / len(dominios)
    for i, dominio in enumerate(dominios):
        b = bins[bins["domain"] == dominio]
        b = b.set_index(b["lag_bin"].astype(str)).reindex(etiquetas)
        ax.bar(x + (i - (len(dominios) - 1) / 2) * w, b["mean_gap"], w,
               color=COLORES_DOMINIO[dominio], label=DOMINIOS[dominio])
    ax.axhline(0, color="#555", lw=0.8)
    ax.set_xticks(x, etiquetas)
    ax.set_xlabel("Filing-to-grant lag (years)")
    ax.set_ylabel("ΔN filing − ΔN granted")
    ax.legend(frameon=False, fontsize=8)
    _limpiar(ax)
    ax.set_title("The grant-date clock penalizes anticipation (ΔN) more as the grant lag grows", loc="left", fontsize=10, fontweight="bold")
    fig.tight_layout()
    return fig


def fig_interaccion(inter, hasta_f, cortes, objetivo, referencia):
    fig, ejes = plt.subplots(1, len(cortes), figsize=(5.4 * len(cortes), 3.8), squeeze=False, sharey=True)
    if inter.empty:
        ejes[0, 0].text(0.5, 0.5, "Not enough cohorts", ha="center")
        return fig
    modelo = "patent_lag_control" if inter["model"].eq("patent_lag_control").any() else "no_lag_control"
    for ax, corte in zip(ejes[0], cortes):
        sub = inter[(inter["model"] == modelo) & (inter["post_from"] == corte)]
        for reloj, resultado, color, off, etq in (
                ("filing", "delta", AZUL, -0.15, "Filing cohorts, ΔN"),
                ("filing", "delta_winsorized_1_99", AZUL_OSC, -0.05, "Filing cohorts, winsorized ΔN"),
                ("granted", "delta", GRIS, 0.05, "Grant cohorts, ΔN"),
                ("granted", "delta_winsorized_1_99", "#5f5f58", 0.15, "Grant cohorts, winsorized ΔN")):
            s = sub[(sub["date_basis"] == reloj) & (sub["outcome"] == resultado)]
            if len(s):
                ax.errorbar(s["last_cohort"] + off, s["coef"], yerr=1.96 * s["se"], fmt="o", color=color, ms=3.5,
                            capsize=2, label=etq)
        if len(sub):
            ax.axvspan(hasta_f + 0.5, sub["last_cohort"].max() + 0.5, color=ARENA, zorder=0)
        ax.axhline(0, color="#555", lw=0.8)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_xlabel("Last cohort included")
        ax.set_title(f"{objetivo.title()} × post-{corte}", loc="left", fontsize=10, fontweight="bold")
        _limpiar(ax)
    ejes[0, 0].set_ylabel("Coefficient (95% CI)")
    h, l = ejes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=8, loc="lower center", ncol=4)
    fig.suptitle(f"Post-period sensitivity: {DOMINIOS[objetivo]} vs {DOMINIOS[referencia]}"
                 + (" (controls for patent-level grant lag)" if modelo == "patent_lag_control" else ""),
                 x=0.01, ha="left", fontsize=10, fontweight="bold")
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    return fig


# ================================================================ KET por categoría (v5)

CATEGORIAS_ORDEN = ("Advanced Manufacturing Technologies", "Advanced materials", "Industrial biotechnology",
                    "Micro- and nanoelectronics", "Nanotechnology", "Photonics")
COLORES_KET = ("#2a6fdb", "#c2452d", "#3b8f5a", "#8a5bb5", "#d18b1f", "#5f5f58", "#228374", "#b5507a")


def normalizar_ids(serie):
    """Igual que el paso 02: mayúsculas, sin '.0' final ni ceros a la izquierda en IDs numéricos."""
    ids = serie.astype("string").str.strip().str.upper()
    ids = ids.str.replace(r"^([0-9]+)\.0+$", r"\1", regex=True)
    ids = ids.str.replace(r"^0+(?=[0-9]+$)", "", regex=True)
    return ids.mask(ids.isin(("", "NONE", "NAN", "NA", "NULL", "<NA>")))


def buscar_csv_ket(corrida, ruta):
    if ruta is not None:
        return ruta if ruta.is_file() else None
    for candidato in (corrida / "patentes_ket.csv", corrida.parent / "patentes_ket.csv",
                      corrida.parent.parent / "patentes_ket.csv"):
        if candidato.is_file():
            return candidato
    return None


def leer_categorias_ket(ruta):
    t = pd.read_csv(ruta, usecols=["patent_id", "ket"], dtype="string")
    t["patent_id"] = normalizar_ids(t["patent_id"])
    t["ket"] = t["ket"].str.strip()
    t = t.dropna().drop_duplicates()
    t["n_categories"] = t.groupby("patent_id")["ket"].transform("size")
    t["w"] = 1.0 / t["n_categories"]
    return t


def mediana_ponderada(x, w):
    x, w = np.asarray(x, dtype=float), np.asarray(w, dtype=float)
    if not len(x) or w.sum() <= 0:
        return np.nan
    orden = np.argsort(x, kind="stable")
    x, w = x[orden], w[orden]
    acumulado = np.cumsum(w)
    return float(x[np.searchsorted(acumulado, 0.5 * acumulado[-1])])


def expandir_ket(datos, categorias, reloj):
    """Una fila por patente KET y categoría; peso 1/(n.º de categorías de la patente)."""
    k = datos.loc[datos["domain"] == "ket"].copy()
    k["patent_id"] = normalizar_ids(k["patent_id"])
    exp = k.merge(categorias, on="patent_id", how="inner")
    lo, hi = k["delta"].quantile(0.01), k["delta"].quantile(0.99)
    exp["delta_w"] = exp["delta"].clip(lo, hi)
    cobertura = {"date_basis": reloj, "n_ket_patents": len(k),
                 "n_matched_to_category": exp["patent_id"].nunique(),
                 "pct_matched": 100 * exp["patent_id"].nunique() / max(len(k), 1),
                 "pct_multi_category": 100 * exp.drop_duplicates("patent_id")["n_categories"].gt(1).mean(),
                 "mean_categories_per_patent": exp.drop_duplicates("patent_id")["n_categories"].mean()}
    return exp, cobertura


def series_categoria_ket(exp, reloj):
    filas = []
    total = exp.groupby("cohort")["w"].sum()
    for (cat, cohorte), h in exp.groupby(["ket", "cohort"]):
        filas.append({"date_basis": reloj, "ket_category": cat, "cohort": cohorte, "n": len(h),
                      "n_fractional": h["w"].sum(), "share_fractional": h["w"].sum() / total[cohorte],
                      "median": h["delta"].median(), "mean": h["delta"].mean(),
                      "wmean_fractional": np.average(h["delta"], weights=h["w"]),
                      "wmean_winsorized_fractional": np.average(h["delta_w"], weights=h["w"]),
                      "mean_backward_novelty": h["backward_novelty_5y"].mean(),
                      "mean_forward_novelty": h["forward_novelty_5y"].mean()})
    return pd.DataFrame(filas)


def composicion_fija(exp, series, desde, hasta, n_min=30):
    """KET agregado observado vs. con composición fija de categorías (shares promedio del rango).

    Mediana: mediana ponderada con pesos 1/k (observada) o 1/k × share_fijo/share_t (composición fija).
    Media: Σ share × media ponderada por categoría, observada vs. con shares fijos (también winsorizada).
    """
    s = series[series["cohort"].between(desde, hasta)]
    fijo = s.groupby("ket_category")["share_fractional"].mean()
    fijo = fijo / fijo.sum()
    e = exp[exp["cohort"].between(desde, hasta)].merge(
        s[["ket_category", "cohort", "share_fractional"]].rename(columns={"ket_category": "ket"}),
        on=["ket", "cohort"], how="left")
    filas = []
    for cohorte, h in e.groupby("cohort"):
        g = s[s["cohort"] == cohorte].set_index("ket_category")
        g_todas = g
        usadas = g.index[g["n"] >= n_min]
        excluidas = sorted(g.index.difference(usadas))
        pesos_fijos = fijo.reindex(usadas).fillna(0)
        pesos_fijos = pesos_fijos / pesos_fijos.sum()
        g = g.loc[usadas]
        h_todas = h
        h = h[h["ket"].isin(usadas)]
        w_fixed = h["w"] * h["ket"].map(pesos_fijos) / h["share_fractional"]
        filas.append({"cohort": cohorte, "n_categories_used": len(usadas),
                      "categories_dropped": "|".join(excluidas),
                      "median_observed": mediana_ponderada(h_todas["delta"], h_todas["w"]),
                      "median_fixed_composition": mediana_ponderada(h["delta"], w_fixed),
                      "mean_observed": (g_todas["share_fractional"] * g_todas["wmean_fractional"]).sum(),
                      "mean_fixed_composition": (pesos_fijos * g["wmean_fractional"]).sum(),
                      "wmean_observed": (g_todas["share_fractional"] * g_todas["wmean_winsorized_fractional"]).sum(),
                      "wmean_fixed_composition": (pesos_fijos * g["wmean_winsorized_fractional"]).sum()})
    t = pd.DataFrame(filas)
    t["median_composition_effect"] = t["median_observed"] - t["median_fixed_composition"]
    t["mean_composition_effect"] = t["mean_observed"] - t["mean_fixed_composition"]
    return t, pd.DataFrame({"ket_category": fijo.index, "fixed_share": fijo.to_numpy()})


def shift_share_periodos(series, periodos, medida="wmean_winsorized_fractional"):
    """Descomposición exacta (punto medio) del cambio de la media KET entre períodos consecutivos:
    Δ = Σ w̄_c Δm_c (dentro de categorías) + Σ m̄_c Δw_c (composición)."""
    resumen = []
    for a, b in periodos:
        h = series[series["cohort"].between(a, b)]
        peso = h.groupby("ket_category")["n_fractional"].sum()
        share = peso / peso.sum()
        media = h.groupby("ket_category").apply(
            lambda x: np.average(x[medida], weights=x["n_fractional"]), include_groups=False)
        resumen.append((f"{a}-{b}", share, media))
    filas = []
    for (p0, w0, m0), (p1, w1, m1) in zip(resumen[:-1], resumen[1:]):
        cats = w0.index.union(w1.index)
        w0, w1 = w0.reindex(cats).fillna(0), w1.reindex(cats).fillna(0)
        m0, m1 = m0.reindex(cats), m1.reindex(cats)
        m0, m1 = m0.fillna(m1), m1.fillna(m0)
        dentro = ((w0 + w1) / 2 * (m1 - m0))
        compos = ((m0 + m1) / 2 * (w1 - w0))
        total = (w1 * m1).sum() - (w0 * m0).sum()
        filas.append({"from_period": p0, "to_period": p1, "measure": medida, "total_change": total,
                      "within_categories": dentro.sum(), "composition": compos.sum(),
                      **{f"within_{c}": v for c, v in dentro.items()},
                      **{f"composition_{c}": v for c, v in compos.items()}})
    return pd.DataFrame(filas)


def bp_series(tabla, columna, anios, etiqueta, args, rng):
    return analizar_quiebres(tabla[columna].to_numpy(), anios, etiqueta, RECORTE_TABULADO,
                             args.max_quiebres, args.bootstrap_ar, rng)


def inicio_categoria(s, cat, desde, args):
    """Primera cohorte del Bai-Perron de una categoría: el máximo entre --inicio-categoria y la primera cohorte
    desde la cual todas las cohortes tienen al menos --n-min-bp-categoria patentes."""
    inicio = max(desde, args.inicios_categoria.get(cat, desde))
    bajo = s.loc[s["n"] < args.n_min_bp_categoria, "cohort"]
    if len(bajo):
        inicio = max(inicio, int(bajo.max()) + 1)
    return inicio


def analisis_ket_categorias(datos, categorias, desde, hasta_f, hasta_g, args, rng):
    salidas = {"cobertura": [], "series": [], "bp": [], "bp_regimenes": []}
    exp_filing = None
    for reloj, hasta in (("filing", hasta_f), ("granted", hasta_g)):
        exp, cob = expandir_ket(datos[reloj], categorias, reloj)
        exp = exp[exp["cohort"].between(desde, hasta)]
        salidas["cobertura"].append(cob)
        series = series_categoria_ket(exp, reloj)
        salidas["series"].append(series)
        stats_bp = ("median", "mean") if reloj == "filing" else ("median",)
        for cat, s in series.groupby("ket_category"):
            s = s.sort_values("cohort")
            s = s[s["cohort"] >= inicio_categoria(s, cat, desde, args)]
            if s["cohort"].nunique() < 10:
                print(f"  Aviso: {cat} ({reloj}) tiene menos de 10 cohortes válidas; sin Bai-Perron.", flush=True)
                continue
            for st in stats_bp:
                r, _, rg = bp_series(s, st, s["cohort"].to_numpy(),
                                     {"ket_category": cat, "date_basis": reloj, "stat": st}, args, rng)
                for fila in r:
                    fila["min_n_per_cohort"] = int(s["n"].min())
                salidas["bp"] += r
                salidas["bp_regimenes"] += rg
        if reloj == "filing":
            exp_filing, series_filing = exp, series
    fija, shares_fijos = composicion_fija(exp_filing, series_filing, desde, hasta_f, args.n_min_composicion)
    anios = fija["cohort"].to_numpy()
    for col in ("median_observed", "median_fixed_composition", "mean_observed", "mean_fixed_composition"):
        r, _, rg = bp_series(fija, col, anios, {"ket_category": "KET aggregate", "date_basis": "filing", "stat": col},
                             args, rng)
        salidas["bp"] += r
        salidas["bp_regimenes"] += rg
    bp = pd.DataFrame(salidas["bp"])
    if not bp.empty:
        bp["instability_without_date"] = bp["boot_p_UDmax"].lt(0.05) & bp["m_reported"].eq(0)
    regs = pd.DataFrame(salidas["bp_regimenes"])
    # Períodos para la descomposición: regímenes de la mediana KET observada (si hay quiebres), si no, tramos fijos.
    obs = regs[(regs["ket_category"] == "KET aggregate") & (regs["stat"] == "median_observed")]
    if len(obs) >= 2:
        periodos = list(zip(obs["from_cohort"], obs["to_cohort"]))
    else:
        periodos = [(desde, 1994), (1995, 2000), (2001, 2008), (2009, hasta_f)]
    shift = pd.concat([shift_share_periodos(series_filing, periodos, m)
                       for m in ("wmean_winsorized_fractional", "wmean_fractional")], ignore_index=True)
    return {"ket_cobertura_categorias": pd.DataFrame(salidas["cobertura"]),
            "ket_series_por_categoria": pd.concat(salidas["series"], ignore_index=True),
            "ket_bai_perron_resumen": bp, "ket_bai_perron_regimenes": regs,
            "ket_composicion_fija": fija, "ket_shares_fijos": shares_fijos, "ket_shift_share": shift}


def _orden_categorias(cats):
    return [c for c in CATEGORIAS_ORDEN if c in cats] + sorted(c for c in cats if c not in CATEGORIAS_ORDEN)


def fig_ket_categorias(series, regimenes, n_min, inicios=None):
    s = series[(series["date_basis"] == "filing") & (series["n"] >= n_min)]
    if inicios:
        s = s[s["cohort"] >= s["ket_category"].map(inicios).fillna(s["cohort"].min())]
    cats = _orden_categorias(s["ket_category"].unique())
    columnas = 3
    filas = int(np.ceil(len(cats) / columnas)) or 1
    fig, ejes = plt.subplots(filas, columnas, figsize=(5.2 * columnas, 3.4 * filas), squeeze=False, sharey=True)
    for i, cat in enumerate(cats):
        ax = ejes[i // columnas, i % columnas]
        c = s[s["ket_category"] == cat]
        ax.plot(c["cohort"], c["median"], "-", color=AZUL, lw=1.8, label="Median ΔN")
        ax.plot(c["cohort"], c["mean"], "--", color=AZUL, lw=1.0, alpha=0.7, label="Mean ΔN")
        reg = regimenes[(regimenes["ket_category"] == cat) & (regimenes["stat"] == "median")
                        & (regimenes["date_basis"] == "filing")]
        for fila in reg.itertuples():
            ax.hlines(fila.regime_level, fila.from_cohort - 0.5, fila.to_cohort + 0.5, color=AZUL_OSC, lw=3,
                      alpha=0.6, label="Bai-Perron regime (median)" if fila.regime == 1 else None)
            if fila.regime > 1:
                ax.axvline(fila.from_cohort - 0.5, color="#555", ls=":", lw=1)
        ax.axhline(0, color="#555", lw=0.8)
        ax.set_title(f"{cat} (n = {int(c['n'].sum()):,})", loc="left", fontsize=9, fontweight="bold")
        ax.set_xlabel("Filing cohort")
        _limpiar(ax)
    for j in range(len(cats), filas * columnas):
        ejes[j // columnas, j % columnas].axis("off")
    for i in range(filas):
        ejes[i, 0].set_ylabel("ΔN (backward − forward novelty)")
    h, l = ejes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=8, loc="lower center", ncol=3)
    fig.suptitle("Anticipation (ΔN) by KET category (filing clock; patents in several categories count in each)",
                 x=0.01, ha="left", fontsize=10, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    return fig


def fig_ket_composicion(series):
    s = series[series["date_basis"] == "filing"]
    tabla = s.pivot(index="cohort", columns="ket_category", values="share_fractional").fillna(0)
    tabla = tabla[_orden_categorias(tabla.columns)]
    fig, ax = plt.subplots(figsize=(8.6, 4.2))
    ax.stackplot(tabla.index, (100 * tabla).T.to_numpy(), labels=tabla.columns,
                 colors=COLORES_KET[:len(tabla.columns)], alpha=0.85)
    ax.set_xlim(tabla.index.min(), tabla.index.max())
    ax.set_ylim(0, 100)
    ax.set_xlabel("Filing cohort")
    ax.set_ylabel("Share of KET patents (%)")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(1.01, 1))
    _limpiar(ax)
    ax.set_title("Composition of KET by category (fractional counts)", loc="left", fontsize=10, fontweight="bold")
    fig.tight_layout()
    return fig


def fig_ket_fija(fija, regimenes):
    fig, ejes = plt.subplots(1, 2, figsize=(12.4, 4.0), sharey=False)
    for ax, (obs, fix, nombre) in zip(ejes, (("median_observed", "median_fixed_composition", "Median ΔN"),
                                            ("mean_observed", "mean_fixed_composition", "Mean ΔN"))):
        ax.plot(fija["cohort"], fija[obs], "-", color=AZUL, lw=2.0, label="Observed composition")
        ax.plot(fija["cohort"], fija[fix], "--", color=ROJO, lw=1.6, label="Fixed composition (average shares)")
        reg = regimenes[(regimenes["ket_category"] == "KET aggregate") & (regimenes["stat"] == fix)]
        for fila in reg.itertuples():
            ax.hlines(fila.regime_level, fila.from_cohort - 0.5, fila.to_cohort + 0.5, color=ROJO, lw=3, alpha=0.35,
                      label="Bai-Perron regime (fixed composition)" if fila.regime == 1 else None)
        ax.axhline(0, color="#555", lw=0.8)
        ax.set_title(nombre, loc="left", fontsize=10, fontweight="bold")
        ax.set_xlabel("Filing cohort")
        _limpiar(ax)
    ejes[0].set_ylabel("ΔN (backward − forward novelty)")
    h, l = ejes[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=8, loc="lower center", ncol=3)
    fig.suptitle("KET aggregate: is the time pattern driven by changing category composition?",
                 x=0.01, ha="left", fontsize=10, fontweight="bold")
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    return fig


# ================================================================ principal

def correr_bp(datos, reloj, dominios, desde, hasta, estadisticos, recortes, muestra, args, rng):
    resumen, detalle, regimenes = [], [], []
    d = datos[datos["cohort"].between(desde, hasta)]
    for dominio in dominios:
        g = d[d["domain"] == dominio]
        if g["cohort"].nunique() < 10:
            continue
        stats, _ = estadisticos_cohorte(g, reloj, args.ref_desde, args.ref_hasta)
        stats = stats.sort_values("cohort")
        for est in estadisticos:
            for recorte in recortes:
                etiqueta = {"domain": dominio, "date_basis": reloj, "sample": muestra, "stat": est}
                r, f, rg = analizar_quiebres(stats[est].to_numpy(), stats["cohort"].to_numpy(), etiqueta,
                                             recorte, args.max_quiebres, args.bootstrap_ar, rng)
                resumen += r
                detalle += f
                regimenes += rg
    return resumen, detalle, regimenes


def main():
    for flujo in (sys.stdout, sys.stderr):
        if hasattr(flujo, "reconfigure"):
            flujo.reconfigure(errors="backslashreplace")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--corrida", type=Path, help="Carpeta del paso 02. Por defecto: la corrida v4 más reciente con ambas fechas.")
    parser.add_argument("--salida", type=Path, help="Carpeta de tablas y figuras (por defecto <corrida>/analisis_v6).")
    parser.add_argument("--tipos", default="utility", help="Tipos de documento a conservar (por defecto solo utility).")
    parser.add_argument("--desde", type=int, default=1985, help="Primera cohorte del análisis principal.")
    parser.add_argument("--hasta-filing", type=int, help="Tope manual de la última cohorte de filing.")
    parser.add_argument("--hasta-granted", type=int, help="Última cohorte de granted (por defecto, la última observada).")
    parser.add_argument("--umbral-caida", type=float, default=0.85,
                        help="Año de concesión 'completo' si su conteo es al menos esta fracción de la mediana previa.")
    parser.add_argument("--ref-desde", type=int, default=1985, help="Inicio del período de referencia de las colas.")
    parser.add_argument("--ref-hasta", type=int, default=2005, help="Fin del período de referencia de las colas.")
    parser.add_argument("--cortes-post", default="2001,2008", help="Años de inicio del período post (interacción).")
    parser.add_argument("--recortes", default="0.15,0.20", help="Recortes de Bai-Perron (0,15 tiene tabla).")
    parser.add_argument("--max-quiebres", type=int, default=5)
    parser.add_argument("--bootstrap-ar", type=int, default=999, help="Réplicas del bootstrap AR(1) bajo H0. 0 lo desactiva.")
    parser.add_argument("--top", type=float, default=0.10, help="Fracción superior para candidatas y estabilidad.")
    parser.add_argument("--semilla", type=int, default=20261201)
    parser.add_argument("--n-min-grafico", type=int, default=500, help="Cohortes con menos patentes no se grafican.")
    parser.add_argument("--patentes-ket", type=Path,
                        help="CSV con patent_id y ket (categoría). Por defecto se busca patentes_ket.csv en la corrida "
                             "o dos carpetas arriba (la carpeta de embeddings del paso 02).")
    parser.add_argument("--n-min-categoria", type=int, default=100,
                        help="Cohortes de una categoría KET con menos patentes no se grafican.")
    parser.add_argument("--inicio-categoria", default="Nanotechnology=1997",
                        help="Primera cohorte por categoría KET, 'Categoría=año' separados por ';' "
                             "(vacío = sin inicios propios).")
    parser.add_argument("--n-min-bp-categoria", type=int, default=30,
                        help="El Bai-Perron de una categoría parte cuando todas las cohortes siguientes tienen este n.")
    parser.add_argument("--n-min-composicion", type=int, default=30,
                        help="Categoría-cohorte con menos patentes queda fuera del agregado con composición fija.")
    args = parser.parse_args()
    try:
        args.inicios_categoria = {c.split("=")[0].strip(): int(c.split("=")[1])
                                  for c in args.inicio_categoria.split(";") if c.strip()}
    except (IndexError, ValueError):
        parser.error("--inicio-categoria debe tener la forma 'Nanotechnology=1997;Photonics=1990'.")
    args.tipos = ["utility" if t.strip().lower() == "utility" else t.strip().upper()
                  for t in args.tipos.split(",") if t.strip()]
    try:
        cortes = sorted({int(x) for x in args.cortes_post.split(",") if x.strip()})
        recortes = sorted({float(x) for x in args.recortes.split(",") if x.strip()})
    except ValueError:
        parser.error("--cortes-post y --recortes deben ser listas separadas por coma.")
    if (not all(0.05 <= r <= 0.25 for r in recortes) or not 0 < args.top < 0.5 or args.max_quiebres < 1
            or not args.tipos or not cortes or not 0 < args.umbral_caida < 1 or args.ref_desde > args.ref_hasta):
        parser.error("Revisa --recortes (0,05-0,25), --top, --max-quiebres, --tipos, --umbral-caida y el período de referencia.")
    if RECORTE_TABULADO not in recortes:
        recortes = [RECORTE_TABULADO, *recortes]

    try:
        base = Path(__file__).resolve().parent / POR_DEFECTO
        corrida = args.corrida.resolve() if args.corrida else buscar_corrida(base)
        print(f"Corrida: {corrida}", flush=True)
        registro_tipos = []
        comun = leer_comun(corrida, args.tipos, registro_tipos)
        datos = {r: completar_fechas(leer_reloj(corrida, r, args.tipos, registro_tipos), comun) for r in RELOJES}
        if any(d.empty for d in datos.values()):
            raise ValueError("Se requieren puntajes de filing y granted después del filtro de tipos.")
        replicas = leer_replicas(corrida)
        cobertura = leer_cobertura(corrida)
        salida = (args.salida or corrida / "analisis_v6").resolve()
        salida.mkdir(parents=True, exist_ok=True)
        rng = np.random.default_rng(args.semilla)
        es_v3 = "n_excluded_backward" in datos["filing"]
        if not es_v3:
            print("Aviso: la corrida no es v3 (sin n_excluded_*): los vecinos casi duplicados o de la misma familia "
                  "siguen dentro del k-NN. Vuelve a correr el paso 02 v3 para la versión corregida.", flush=True)

        dominios_filing = datos["filing"]["domain"].unique()
        cobertura_filing = cobertura.loc[cobertura["domain"].isin(dominios_filing)] if cobertura is not None else None
        hasta_f, motivo = rango_limpio(datos["filing"], cobertura_filing, args)
        hasta_g = args.hasta_granted or int(datos["granted"]["cohort"].max())
        if min(hasta_f, hasta_g) < args.desde:
            raise ValueError("El rango de cohortes elegido no tiene cobertura en ambos relojes. Revisa --desde y los cortes.")
        print(f"Rango limpio filing: {args.desde}-{hasta_f}\n  ({motivo}).\nGranted: {args.desde}-{hasta_g}.", flush=True)
        dominios_granted = datos["granted"]["domain"].unique()
        dominios = [d for d in DOMINIOS if d in dominios_filing or d in dominios_granted]
        por_reloj = pd.concat([
            d.groupby("domain")["cohort"].agg(n="size", first_cohort="min", last_cohort="max")
            .reset_index().assign(date_basis=r) for r, d in datos.items()
        ], ignore_index=True)
        if (corrida / "cobertura_embeddings_ket_por_categoria.csv").is_file():
            sin_ket = [r for r, d in datos.items() if "ket" not in d["domain"].unique()]
            if sin_ket:
                print(f"Aviso: KET no aportó puntajes de {', '.join(sin_ket)}. Revisa la cobertura del paso 02.",
                      flush=True)

        # 1. Estadísticos por cohorte, colas y composición.
        partes = [estadisticos_cohorte(datos[r][datos[r]["cohort"].ge(args.desde)], r, args.ref_desde, args.ref_hasta)
                  for r in RELOJES]
        stats = pd.concat([p[0] for p in partes], ignore_index=True)
        umbrales = pd.concat([p[1] for p in partes], ignore_index=True)
        colas = pd.concat([composicion_colas(datos[r], umbrales, r, args.desde, hasta_f if r == "filing" else hasta_g)
                           for r in RELOJES], ignore_index=True)
        exclusiones = pd.concat([exclusiones_por_cohorte(datos[r], r) for r in RELOJES], ignore_index=True)
        partes = [deriva_y_varianza(datos[r][datos[r]["cohort"].between(args.desde, hasta_f if r == "filing" else hasta_g)], r)
                  for r in RELOJES]
        series_lim = pd.concat([p[0] for p in partes], ignore_index=True)
        varianza = pd.concat([p[1] for p in partes], ignore_index=True)

        # 2. Efectos legales (GATT, AIA).
        legales, mensual = efectos_legales(datos["filing"])

        # 3. Bai-Perron.
        print("Probando quiebres (Bai-Perron)...", flush=True)
        bp = [[], [], []]

        def agregar(res):
            for lista, nuevo in zip(bp, res):
                lista += nuevo

        agregar(correr_bp(datos["filing"], "filing", dominios, args.desde, hasta_f, ESTADISTICOS_BP, recortes,
                          "main", args, rng))
        sin_gatt = datos["filing"][~es_avalancha_gatt(datos["filing"])]
        agregar(correr_bp(sin_gatt, "filing", dominios, args.desde, hasta_f, ("median", "mean"), [RECORTE_TABULADO],
                          "excluding pre-GATT rush", args, rng))
        maximo_f = int(datos["filing"]["cohort"].max())
        for extra in sorted({min(hasta_f + 2, maximo_f), maximo_f} - {hasta_f}):
            agregar(correr_bp(datos["filing"], "filing", dominios, args.desde, extra, ("median", "mean"),
                              [RECORTE_TABULADO], f"through {extra}", args, rng))
        agregar(correr_bp(datos["granted"], "granted", dominios, args.desde, hasta_g, ("median", "mean"),
                          [RECORTE_TABULADO], "main", args, rng))
        resumen_bp, detalle_bp, regimenes = map(pd.DataFrame, bp)

        # 4-5. Rezago e interacción.
        print("Estimando mecanismo del rezago e interacción...", flush=True)
        mecanismo, bins = mecanismo_rezago(comun, datos["filing"], args.desde, hasta_f)
        partes_inter, solapes = [], []
        for r, hasta in (("filing", hasta_f), ("granted", hasta_g)):
            base_reloj = datos[r]
            ultimos = range(min(cortes) + 2, int(base_reloj["cohort"].max()) + 1)
            for objetivo, referencia in CONTRASTES_DOMINIO:
                partes_inter.append(interaccion(base_reloj, r, args.desde, cortes, ultimos, objetivo, referencia))
            solapes.append(solapamiento_dominios(base_reloj, r, args.desde, hasta))
        inter = pd.concat(partes_inter, ignore_index=True)
        solapes = pd.concat(solapes, ignore_index=True)

        # 6-8. Sorteo, comparación de relojes y anticipación ajustada.
        sorteo = incertidumbre_sorteo(replicas)
        relojes = comparar_relojes(comun, args.desde, hasta_f, args.top)
        print("Construyendo anticipación ajustada por novedad...", flush=True)
        medidas, resumen_a = [], []
        for reloj in RELOJES:
            hasta = hasta_f if reloj == "filing" else hasta_g
            d, r = anticipacion_ajustada(datos[reloj][datos[reloj]["cohort"].between(args.desde, hasta)], reloj, args.top)
            medidas.append(d)
            resumen_a.append(r)
        resumen_a = pd.concat(resumen_a, ignore_index=True)
        estabilidad = pd.DataFrame()
        if comun is not None:
            m = medidas[0][[*CLAVE, "anticipation_adj"]].merge(
                medidas[1][[*CLAVE, "anticipation_adj"]], on=CLAVE, suffixes=("_filing", "_granted"))
            estabilidad = pd.DataFrame([{
                "domain": dominio, "n_common": len(g),
                "spearman_anticipation": g["anticipation_adj_filing"].corr(g["anticipation_adj_granted"], method="spearman")}
                for dominio, g in m.groupby("domain")])

        # 9. KET por categoría (v5, ajustes v6).
        tablas_ket = {}
        ruta_ket = buscar_csv_ket(corrida, args.patentes_ket)
        if "ket" in dominios and ruta_ket is not None:
            print(f"Analizando KET por categoría ({ruta_ket})...", flush=True)
            categorias = leer_categorias_ket(ruta_ket)
            tablas_ket = analisis_ket_categorias(datos, categorias, args.desde, hasta_f, hasta_g, args, rng)
        elif "ket" in dominios:
            print("Aviso: no encontré patentes_ket.csv (patent_id, ket); se omite el análisis por categoría. "
                  "Usa --patentes-ket.", flush=True)

        tablas = {
            "tipos_documento": pd.concat(registro_tipos, ignore_index=True),
            "cobertura_cohortes_por_dominio": por_reloj,
            "solapamiento_dominios": solapes,
            "cohortes_estadisticos": stats, "colas_umbrales": umbrales, "colas_composicion": colas,
            "exclusiones_vecinos_por_cohorte": exclusiones,
            "series_rango_limpio": series_lim, "varianza_y_deriva": varianza,
            "efectos_legales_gatt_aia": legales, "gatt_mensual": mensual,
            "bai_perron_resumen": resumen_bp, "bai_perron_por_m": detalle_bp, "bai_perron_regimenes": regimenes,
            "rezago_mecanismo": mecanismo, "rezago_por_tramo": bins, "interaccion_post": inter,
            "incertidumbre_sorteo": sorteo, "comparacion_relojes": relojes,
            "anticipacion_resumen": resumen_a, "anticipacion_estabilidad": estabilidad,
            **tablas_ket,
        }
        for nombre, tabla in tablas.items():
            if tabla is not None and not tabla.empty:
                tabla.to_csv(salida / f"{nombre}.csv", index=False, encoding="utf-8-sig", float_format="%.8f")
        pd.concat(medidas, ignore_index=True).to_csv(salida / "medida_anticipacion_por_patente.csv", index=False,
                                                     encoding="utf-8-sig", float_format="%.6f")

        print("Generando figuras...", flush=True)
        grafico = stats[stats["n"].ge(args.n_min_grafico)]
        figuras = [("01_series_and_breaks", fig_series(grafico, regimenes, hasta_f, dominios)),
                   ("02_tails", fig_colas(grafico, hasta_f, dominios)),
                   ("03_gatt_rush", fig_gatt(mensual, dominios)),
                   ("04_grant_lag_mechanism", fig_rezago(bins, dominios))]
        if not inter.empty:
            for i, (objetivo, referencia) in enumerate(CONTRASTES_DOMINIO, start=5):
                g = inter[inter["target_domain"].eq(objetivo) & inter["reference_domain"].eq(referencia)]
                if not g.empty:
                    nombre = f"{i:02d}_interaction_{objetivo}_vs_{referencia}"
                    figuras.append((nombre, fig_interaccion(g, hasta_f, cortes, objetivo, referencia)))
        if tablas_ket:
            n0 = len(figuras) + 1
            figuras += [(f"{n0:02d}_ket_categories", fig_ket_categorias(tablas_ket["ket_series_por_categoria"],
                                                                       tablas_ket["ket_bai_perron_regimenes"],
                                                                       args.n_min_categoria,
                                                                       args.inicios_categoria)),
                        (f"{n0 + 1:02d}_ket_composition", fig_ket_composicion(tablas_ket["ket_series_por_categoria"])),
                        (f"{n0 + 2:02d}_ket_fixed_composition", fig_ket_fija(tablas_ket["ket_composicion_fija"],
                                                                             tablas_ket["ket_bai_perron_regimenes"]))]
        with PdfPages(salida / "analysis_v6_figures.pdf") as pdf:
            for nombre, figura in figuras:
                pdf.savefig(figura)
                figura.savefig(salida / f"{nombre}.png", dpi=200)
                plt.close(figura)

        principal = resumen_bp
        if not resumen_bp.empty:
            principal = resumen_bp[(resumen_bp["sample"] == "main")
                                   & np.isclose(resumen_bp["trimming"], RECORTE_TABULADO)]
        lineas = [f"  {f.domain:8s} {f.date_basis:8s} {f.stat:15s} quiebres: {f.breaks_reported or 'ninguno'} "
                  f"(bootstrap p UDmax = {f.boot_p_UDmax:.3f})" for f in principal.itertuples()]
        notas = [
            f"Corrida: {corrida}",
            f"Hay columnas de exclusión de vecinos (formato v3 o posterior): {'sí' if es_v3 else 'no'}.",
            f"Tipos de documento conservados: {', '.join(args.tipos)} (ver tipos_documento.csv).",
            f"Dominios con puntajes: {', '.join(dominios)}.",
            "KET es la unión de las categorías IPC. Cada dominio usa su propio stock. Un patent_id puede repetirse entre dominios.",
            f"Rango principal filing: {args.desde}-{hasta_f}. Motivo: {motivo}.",
            f"Granted: {args.desde}-{hasta_g}.",
            "Δ = novedad hacia atrás − novedad hacia adelante = similitud futura − similitud pasada.",
            "Estadístico principal: mediana por cohorte. La media se reporta como sensibilidad: es sensible a las colas.",
            f"Colas: Δ bajo el p5 o sobre el p95 del período {args.ref_desde}-{args.ref_hasta} de cada dominio y reloj.",
            "Bai-Perron: cambio en la media de la serie anual, q = 1. Recorte 0,15: valores críticos de Bai y Perron (2003)",
            "  y procedimiento secuencial al 5 %. Otros recortes: número de quiebres por BIC. En ambos casos se reportan",
            "  quiebres solo si el bootstrap AR(1) rechaza UDmax al 5 % (series de 25-40 cohortes con autocorrelación).",
            "Avalancha GATT: solicitudes del 1-ene al 8-jun-1995 (antes del plazo de 20 años desde la solicitud). La",
            "  muestra 'excluding pre-GATT rush' las saca antes de calcular la serie.",
            "Interacción: OLS con Δ original y winsorizado al 1 %/99 % por dominio.",
            "  Biotech vs Green agrupa por dominio-año. Las comparaciones KET usan cohortes comunes y agrupan por año.",
            "Solapamiento: los cambios pareados de Δ comparan la misma patente con distintos stocks de vecinos.",
            "Anticipación ajustada: residuo estandarizado de −N adelante sobre N atrás dentro de dominio-cohorte.",
            "Interacciones (v5): si los dos dominios comparten patentes (Biotech-Green, y todo contraste con KET),",
            "  se agrupa por cohorte; n_shared_patents informa cuántas comparten.",
            *([f"KET por categoría: {ruta_ket.name}. Una patente en k categorías cuenta en cada una con peso 1/k en",
               "  composición y medias agregadas. 'Composición fija' usa los shares promedio del rango; si los quiebres",
               "  del agregado persisten con composición fija, no se deben a cambios en el peso de las categorías.",
               "  Shift-share: cambio de la media (winsorizada 1/99) entre regímenes = dentro de categorías + composición.",
               f"  v6: inicios por categoría {args.inicios_categoria or 'ninguno'}; Bai-Perron por categoría desde que todas",
               f"  las cohortes tienen n >= {args.n_min_bp_categoria}; composición fija sin categorías-cohorte con n < "
               f"{args.n_min_composicion}.",
               "  La mediana con composición fija es descriptiva: un pico de 3-4 cohortes queda cerca del segmento",
               "  mínimo (h = 4) y Bai-Perron no lo aísla. 'sin fecha' = bootstrap rechaza, pero no se elige quiebre."]
              if tablas_ket else ["KET por categoría: no ejecutado (falta patentes_ket.csv)."]),
            "",
            "Quiebres reportados (muestra principal, recorte 0,15):",
            *lineas,
        ]
        if tablas_ket:
            kb = tablas_ket["ket_bai_perron_resumen"]
            notas += ["", "KET por categoría y agregado con composición fija (filing, recorte 0,15):",
                      *[f"  {f.ket_category[:36]:36s} {f.date_basis:8s} {f.stat:26s} quiebres: "
                        f"{f.breaks_reported or ('sin fecha' if f.instability_without_date else 'ninguno')} "
                        f"(p = {f.boot_p_UDmax:.3f}; desde {f.first_cohort})" for f in kb.itertuples()]]
        (salida / "lectura_de_resultados.txt").write_text("\n".join(notas) + "\n", encoding="utf-8")
        print("\n".join(notas[-len(lineas) - 1:]))
        print(f"\nResultados: {salida}", flush=True)
    except (KeyError, OSError, ValueError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
