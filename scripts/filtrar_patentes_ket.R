# Filtra patentes KET a partir de ipc_data ya cargado en R.
# Uso: resultado_ket <- filtrar_patentes_ket(ipc_data)
# Referencia: Table A15 de Frietsch et al. (2017), remitida a Van de Velde et al. (2013).
# La entrada debe tener una clasificacion IPC por fila; una patente puede tener varias filas.
# Una regla con barra es exacta, incluso /00. Sin barra, una regla de grupo abarca
# sus subgrupos. La jerarquia de los subgrupos no se deduce de un prefijo numerico.

filtrar_patentes_ket <- function(ipc_data, col_id = "patent_id",
                                tamano_bloque = 500000L) {
  columnas_ipc <- c("ipc_subgroup", "ipc_maingroup", "ipc_subclass", "ipc_class")
  if (!is.data.frame(ipc_data)) {
    stop("ipc_data debe ser un data.frame, tibble o data.table.")
  }
  faltantes <- setdiff(c(col_id, columnas_ipc), names(ipc_data))
  if (length(faltantes)) {
    stop("Columnas ausentes en ipc_data: ", paste(faltantes, collapse = ", "),
         ". Si el ID tiene otro nombre, especifica col_id.")
  }
  if (length(tamano_bloque) != 1L || !is.finite(tamano_bloque) || tamano_bloque < 1) {
    stop("tamano_bloque debe ser un entero positivo.")
  }
  tamano_bloque <- floor(tamano_bloque)

  inclusiones <- list(
    "Nanotechnology" = c(
      "B82Y", "Y01N", "B81C", "B82B"
    ),
    "Photonics" = c(
      "F21K", "F21V", "F21Y", "G01D5/26", "G01D5/58", "G01D15/14", "G01G23/32", "G01J",
      "G01L1/24", "G01L3/08", "G01L11/02", "G01L23/06", "G01M11", "G01P3/36", "G01P3/38",
      "G01P3/68", "G01P5/26", "G01Q20/02", "G01Q30/02", "G01Q60/06", "G01Q60/18", "G01R15/22",
      "G01R15/24", "G01R23/17", "G01R31/308", "G01R33/032", "G01R33/26", "G01S7/481", "G01V8",
      "G02B5", "G02B6", "G02B13/14", "G03B42", "G03G21/08", "G06E", "G06F3/042", "G06K9/58",
      "G06K9/74", "G06N3/067", "G08B13/186", "G08C19/36", "G08C23/04", "G08C23/06", "G08G1/04",
      "G11B7/12", "G11B7/125", "G11B7/13", "G11B7/135", "G11B11/03", "G11B11/12", "G11B11/18",
      "G11C11/42", "G11C13/04", "G11C19/30", "H01J3", "H01J5/16", "H01J29/46", "H01J29/82",
      "H01J29/89", "H01J31/50", "H01J37/04", "H01J37/05", "H01J49/04", "H01J49/06",
      "H01L31/052", "H01L31/055", "H01L31/10", "H01L33/06", "H01L33/08", "H01L33/10",
      "H01L33/18", "H01L51/50", "H01L51/52", "H01S3", "H01S5", "H02N6", "H05B33"
    ),
    "Industrial biotechnology" = c(
      "C02F3/34", "C07C29", "C07D475", "C07K2", "C08B3", "C08B7", "C08H1", "C08L89", "C09D11",
      "C09D189", "C09J189", "C12M", "C12P", "C12Q", "C12S", "G01N27/327"
    ),
    "Advanced materials" = c(
      "B32B9", "B32B15", "B32B17", "B32B18", "B32B19", "B32B25", "B32B27", "B82Y30", "C01B31",
      "C01D15", "C01D17", "C01F13", "C01F15", "C01F17", "C03C", "C04B35", "C08F", "C08J5",
      "C08L", "C22C", "C23C", "D21H17", "G02B1", "H01B3", "H01F1/0", "H01F1/12", "H01F1/34",
      "H01F1/42", "H01F1/44", "H01L51/30", "H01L51/46", "H01L51/54"
    ),
    "Micro- and nanoelectronics" = c(
      "G01R31/26", "G01R31/27", "G01R31/28", "G01R31/303", "G01R31/304", "G01R31/317",
      "G01R31/327", "G09G3/14", "G09G3/32", "H01F1/40", "H01F10/193", "H01G9/028", "H01G9/032",
      "H01H47/32", "H01H57", "H01S5", "H01L", "H03B5/32", "H03C3/22", "H03F3/04", "H03F3/06",
      "H03F3/08", "H03F3/10", "H03F3/12", "H03F3/14", "H03F3/16", "H03F3/183", "H03F3/21",
      "H03F3/343", "H03F3/387", "H03F3/55", "H03K17/72", "H05K1", "B82Y25"
    ),
    "Advanced Manufacturing Technologies" = c(
      "B01D15", "B01D67", "B01J10", "B01J12", "B01J13", "B01J14", "B01J15", "B01J16",
      "B01J19/02", "B01J19/08", "B01J19/18", "B01J19/20", "B01J19/22", "B01J19/24", "B01J19/26",
      "B01J19/28", "B01J20/30", "B01J21/20", "B01J23/90", "B01J23/92", "B01J23/94", "B01J23/96",
      "B01J25/04", "B01J27/28", "B01J27/30", "B01J27/32", "B01J29/90", "B01J31/40", "B01J38",
      "B01J39/26", "B01J41/20", "B01J47", "B01J49", "B01J8/06", "B01J8/14", "B01J8/24", "B01L",
      "B04B", "B04C", "B32B37", "B32B38", "B32B39", "B32B41", "B81C3", "B82B3", "B82Y35",
      "B82Y40", "C01B17/20", "C01B17/62", "C01B17/80", "C01B17/96", "C01B21/28", "C01B21/32",
      "C01B21/48", "C01B25/232", "C01B31/24", "C01B9", "C01C1/28", "C01D1/28", "C01D3/14",
      "C01D5/16", "C01D7/22", "C01D9/16", "C01F1", "C01G1", "C02F11/02", "C02F11/04", "C02F3",
      "C03B20", "C03B5/24", "C03B5/173", "C03B5/237", "C03B5/02", "C03C21", "C03C29",
      "C04B11/028", "C04B35/622", "C04B35/624", "C04B35/626", "C04B35/653", "C04B35/657",
      "C04B37", "C04B38/02", "C04B38/10", "C04B40", "C04B7/60", "C04B9/20", "C07C17/38",
      "C07C2/08", "C07C2/46", "C07C2/52", "C07C2/58", "C07C2/80", "C07C201/16", "C07C209/82",
      "C07C213/10", "C07C227/38", "C07C231/22", "C07C249/14", "C07C253/32", "C07C263/18",
      "C07C269/08", "C07C273/14", "C07C277/06", "C07C29/74", "C07C303/42", "C07C315/06",
      "C07C319/26", "C07C37/68", "C07C4/04", "C07C4/06", "C07C4/16", "C07C4/18", "C07C41/34",
      "C07C41/58", "C07C45/78", "C07C45/90", "C07C46/10", "C07C47/058", "C07C47/09",
      "C07C5/333", "C07C5/41", "C07C51/42", "C07C51/573", "C07C51/64", "C07C57/07", "C07C67/48",
      "C07C68/08", "C07C7", "C07D201/16", "C07D209/84", "C07D213/803", "C07D251/62",
      "C07D301/32", "C07D311/40", "C07D499/18", "C07D501/12", "C07F7/20", "C07H1/06", "C07K1",
      "C08B1/10", "C08B17", "C08B30/16", "C08C", "C08F2/01", "C09B41", "C09B67/54", "C09D7/14",
      "C09J5", "C12M", "C12S", "C21C5/52", "C21C5/54", "C21C5/56", "C21C7", "C21D", "C22B11",
      "C22B21", "C22B26", "C22B4", "C22B59", "C22B9", "C22C1", "C22C3", "C22C33", "C22C35",
      "C22C47", "C22F", "C23C14/56", "C23C16/54", "C25B9", "C25B15/02", "C25C", "C25D1",
      "C30B15/20", "C30B35", "C40B60", "D01D10", "D01D11", "D01D13", "D01F9/133", "D01F9/32",
      "D06B23/20", "D21H23/20", "D21H23/70", "D21H23/74", "D21H23/78", "D21H27/22", "F24J1",
      "F25J3", "F25J5", "F27B17", "F27B19", "F27D19", "F27D7/06", "G01C19/5628", "G01C19/5663",
      "G01C19/5769", "G01C25", "G01R3", "G11B7/22", "H01L21", "H01L31/18", "H01L35/34",
      "H01L39/24", "H01L41/22", "H01L43/12", "H01L51/40", "H01L51/48", "H01L51/56", "H01S3/08",
      "H01S3/09", "H01S5/04", "H01S5/06", "H01S5/10", "H05B33/10", "H05K13", "H05K3"
    )
  )

  excluir_bio <- c(
    "A01", "A61", "C07K14/435", "C07K14/47", "C07K14/705", "C07K16/18", "C07K16/28",
    "C12N15/09", "C12N15/11", "C12N15/12", "C12N5/10", "C12P21/08", "C12Q1/68", "G01N33/15",
    "G01N33/50", "G01N33/53", "G01N33/68", "G01N33/566", "C12N1/19", "C12N1/21", "C12N1/15",
    "C12N15/00", "C12N15/10", "C12P21/02"
  )
  excluir_fotonica <- c(
    "G02B1", "G02B3", "G02B6/36", "G02B6/38", "G02B6/40", "G02B6/44", "G02B6/46"
  )

  # "1" y "3" de la nota de Photonics se interpretan como los grupos G02B 1 y
  # G02B 3. Ya quedan fuera de la inclusion G02B 6. Los G02B 6/xx son exactos.
  # Las exclusiones de biotech se aplican a la patente; las de Photonics, al IPC.
  normalizar <- function(x) {
    x <- gsub("[[:space:]\u00A0]+", "", toupper(as.character(x)), perl = TRUE)
    x <- gsub("/{2,}", "/", x, perl = TRUE)
    sub("/0+$", "/00", x, perl = TRUE)
  }

  preparar_regla <- function(x) {
    x <- normalizar(x)
    largo <- nchar(x)
    exacto <- grepl("/", x, fixed = TRUE)
    list(clase = x[largo == 3L], subclase = x[largo == 4L],
         grupo = x[largo > 4L & !exacto], exacto = x[exacto])
  }

  partes_ipc <- function(simbolos) {
    largo <- nchar(simbolos)
    list(clase = substr(simbolos, 1L, 3L),
         subclase = ifelse(largo >= 4L, substr(simbolos, 1L, 4L), ""),
         grupo = ifelse(largo > 4L, sub("/[0-9]+$", "", simbolos), ""),
         exacto = simbolos)
  }

  coincide <- function(regla, llaves) {
    llaves$clase %in% regla$clase | llaves$subclase %in% regla$subclase |
      llaves$grupo %in% regla$grupo | llaves$exacto %in% regla$exacto
  }

  reglas <- lapply(inclusiones, preparar_regla)
  regla_no_bio <- preparar_regla(excluir_bio)
  regla_no_fotonica <- preparar_regla(excluir_fotonica)
  n <- nrow(ipc_data)
  inicios <- if (n > 0L) seq.int(1L, n, by = tamano_bloque) else integer()
  por_bloque <- vector("list", length(inicios))
  filas_sin_codigo <- 0
  filas_sin_id <- 0

  for (b in seq_along(inicios)) {
    desde <- inicios[[b]]
    i <- seq.int(desde, min(n, desde + tamano_bloque - 1))
    id_original <- ipc_data[[col_id]][i]
    ids <- if (is.numeric(id_original)) {
      format(id_original, scientific = FALSE, trim = TRUE)
    } else {
      trimws(as.character(id_original))
    }
    ids[is.na(id_original) | ids == ""] <- NA_character_
    if (any(grepl(";", ipc_data[["ipc_subgroup"]][i], fixed = TRUE))) {
      stop("ipc_subgroup tiene listas con ';'. Se requiere una clasificacion IPC por fila.")
    }

    codigo <- normalizar(ipc_data[["ipc_subgroup"]][i])
    valido <- grepl("^[A-Z][0-9]{2}[A-Z][0-9]{1,4}/[0-9]{1,6}$", codigo, perl = TRUE)
    codigo[!valido] <- NA_character_
    # Al recurrir a ipc_maingroup se conserva solo el grupo. Un /00 derivado no
    # cuenta como evidencia de que la patente tenga ese simbolo IPC exacto.
    patrones <- c("^[A-Z][0-9]{2}[A-Z][0-9]{1,4}(?:/[0-9]{1,6})?$",
                  "^[A-Z][0-9]{2}[A-Z]$", "^[A-Z][0-9]{2}$")
    for (j in 2:4) {
      vacios <- which(is.na(codigo))
      if (!length(vacios)) break
      alternativo <- normalizar(ipc_data[[columnas_ipc[[j]]]][i[vacios]])
      valido <- grepl(patrones[[j - 1L]], alternativo, perl = TRUE)
      codigo[vacios[valido]] <- sub("/[0-9]+$", "", alternativo[valido])
    }

    simbolos <- unique(codigo[!is.na(codigo)])
    llaves <- partes_ipc(simbolos)
    posicion <- match(codigo, simbolos)
    ids_que_cumplen <- function(hay_match) {
      unique(ids[!is.na(ids) & hay_match[posicion] %in% TRUE])
    }
    positivos <- lapply(reglas, coincide, llaves = llaves)
    # Si solo se conoce G02B 6 no se puede evaluar su nota de exclusion.
    fotonica_incierta <- simbolos == "G02B6"
    positivos[["Photonics"]] <- positivos[["Photonics"]] &
      !coincide(regla_no_fotonica, llaves) & !fotonica_incierta
    por_bloque[[b]] <- list(
      positivos = lapply(positivos, ids_que_cumplen),
      veto_bio = ids_que_cumplen(coincide(regla_no_bio, llaves)),
      fotonica_incierta = ids_que_cumplen(fotonica_incierta)
    )
    filas_sin_codigo <- filas_sin_codigo + sum(is.na(codigo))
    filas_sin_id <- filas_sin_id + sum(is.na(ids))
  }

  unir_ids <- function(x) unique(as.character(unlist(x, use.names = FALSE)))
  por_ket <- setNames(lapply(names(reglas), function(nombre) {
    unir_ids(lapply(por_bloque, function(bloque) bloque$positivos[[nombre]]))
  }), names(reglas))

  veto_bio <- unir_ids(lapply(por_bloque, "[[", "veto_bio"))
  bio <- por_ket[["Industrial biotechnology"]]
  por_ket[["Industrial biotechnology"]] <- setdiff(bio, veto_bio)

  fotonica_incierta <- unir_ids(lapply(por_bloque, "[[", "fotonica_incierta"))
  fotonica_sin_resolver <- setdiff(fotonica_incierta, por_ket[["Photonics"]])
  patentes_ket <- data.frame(
    patent_id = as.character(unlist(por_ket, use.names = FALSE)),
    ket = rep(names(por_ket), lengths(por_ket)),
    stringsAsFactors = FALSE
  )

  list(
    patentes_ket = patentes_ket,
    ids_ket = unique(patentes_ket$patent_id),
    resumen_ket = data.frame(ket = names(por_ket), n_patentes = lengths(por_ket),
                             row.names = NULL),
    diagnostico = data.frame(
      filas_ipc = n,
      filas_sin_ipc_utilizable = filas_sin_codigo,
      filas_sin_patent_id = filas_sin_id,
      candidatas_biotech_excluidas = length(intersect(bio, veto_bio)),
      patentes_con_G02B6_sin_subgrupo_ni_otra_evidencia = length(fotonica_sin_resolver)
    )
  )
}

# Ejecuta el filtro revisado, exporta las afiliaciones y guarda evidencia para C5.
# Con referencia, compara pares (patent_id, ket), independientemente del orden.
exportar_patentes_ket <- function(ipc_data, salida = "auditoria_ket",
                                  referencia = NULL, col_id = "patent_id",
                                  tamano_bloque = 500000L) {
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Instala data.table con install.packages('data.table').")
  }
  dir.create(salida, recursive = TRUE, showWarnings = FALSE)
  archivo_ket <- file.path(salida, "patentes_ket.csv")
  if (!is.null(referencia)) {
    anterior <- normalizePath(referencia, winslash = "/", mustWork = TRUE)
    destino <- file.path(normalizePath(salida, winslash = "/", mustWork = TRUE),
                         "patentes_ket.csv")
    if (identical(anterior, destino)) {
      stop("El CSV histórico debe estar fuera de la carpeta de salida.")
    }
  }

  res <- filtrar_patentes_ket(ipc_data, col_id = col_id, tamano_bloque = tamano_bloque)
  pares <- data.table::as.data.table(res$patentes_ket)
  pertenencia <- pares[, .(n_categorias = .N), by = "patent_id"]
  multiples <- sum(pertenencia$n_categorias > 1L)
  n_ids <- nrow(pertenencia)
  resumen <- data.frame(
    patentes_unicas = n_ids,
    pares_patente_categoria = nrow(pares),
    patentes_multicategoria = multiples,
    pct_patentes_multicategoria = if (n_ids > 0L) 100 * multiples / n_ids else NA_real_,
    media_categorias_por_patente = if (n_ids > 0L) nrow(pares) / n_ids else NA_real_
  )
  if (!is.null(referencia)) {
    llave <- c("patent_id", "ket")
    previo <- data.table::fread(
      referencia, select = llave, colClasses = "character", encoding = "UTF-8"
    )
    unicos <- unique(previo, by = llave)
    solo_nuevos <- nrow(pares[!unicos, on = llave])
    solo_previos <- nrow(unicos[!pares, on = llave])
    comparacion <- data.frame(
      referencia = anterior,
      pares_historicos = nrow(unicos),
      pares_recalculados = nrow(pares),
      duplicados_en_referencia = nrow(previo) - nrow(unicos),
      solo_en_referencia = solo_previos,
      solo_en_recalculo = solo_nuevos,
      mismas_afiliaciones = solo_nuevos == 0L && solo_previos == 0L
    )
    data.table::fwrite(comparacion, file.path(salida, "comparacion_ket_referencia.csv"))
    print(comparacion)
  }
  data.table::fwrite(pares, archivo_ket)
  data.table::fwrite(res$diagnostico, file.path(salida, "diagnostico_filtro_ket.csv"))
  data.table::fwrite(res$resumen_ket, file.path(salida, "resumen_ket.csv"))
  data.table::fwrite(resumen, file.path(salida, "resumen_pertenencia_ket.csv"))
  print(res$diagnostico)
  print(resumen)
  message("Archivos escritos en ", normalizePath(salida, winslash = "/"))
  invisible(res)
}

# Al usar source(), llama exportar_patentes_ket(ipc_data, ...).
# Desde terminal: Rscript filtrar_patentes_ket.R ENTRADA SALIDA [OBJETO] [CSV_HISTORICO]
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 2L || length(args) > 4L || args[[1L]] %in% c("-h", "--help")) {
    cat("Uso: Rscript filtrar_patentes_ket.R ENTRADA SALIDA [OBJETO] [CSV_HISTORICO]\n",
        "ENTRADA: .RData/.rda, .rds, .csv o .tsv con una clasificación IPC por fila.\n",
        "OBJETO: ipc_data por defecto (aplica a .RData/.rda).\n", sep = "")
    quit(status = if (length(args) && args[[1L]] %in% c("-h", "--help")) 0L else 1L)
  }
  entrada <- args[[1L]]
  objeto <- if (length(args) >= 3L) args[[3L]] else "ipc_data"
  referencia <- if (length(args) == 4L) args[[4L]] else NULL
  if (!file.exists(entrada)) stop("No existe la tabla IPC: ", entrada)
  extension <- tolower(tools::file_ext(entrada))
  columnas <- c("patent_id", "ipc_subgroup", "ipc_maingroup", "ipc_subclass", "ipc_class")
  if (extension %in% c("rdata", "rda")) {
    e <- new.env(parent = emptyenv())
    disponibles <- load(entrada, envir = e)
    if (!objeto %in% disponibles) {
      stop("Objeto ", objeto, " ausente. Disponibles: ", paste(disponibles, collapse = ", "))
    }
    ipc <- e[[objeto]]
    rm(e)
  } else if (extension == "rds") {
    ipc <- readRDS(entrada)
  } else if (extension %in% c("csv", "tsv")) {
    if (!requireNamespace("data.table", quietly = TRUE)) {
      stop("Instala data.table con install.packages('data.table').")
    }
    ipc <- data.table::fread(
      entrada, select = columnas, colClasses = "character", encoding = "UTF-8"
    )
  } else {
    stop("Formato de tabla IPC no admitido: ", extension)
  }
  exportar_patentes_ket(ipc, salida = args[[2L]], referencia = referencia)
}
