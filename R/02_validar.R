# =============================================================================
# 02_validar.R
# Valida los datos en bruto de pedigree, fenotipo y genotipo y genera:
#   output/incidencias.csv        una fila por incidencia (qué, dónde, regla, acción)
#   output/resumen_reglas.csv     número de incidencias por regla
#   output/indicadores.csv        indicadores generales para el equipo
#   output/h2_antes_despues.csv   heredabilidad estimada con datos sucios y limpios
#   output/incidencias_por_regla.png
# Los datos en bruto NUNCA se modifican: todo se calcula sobre copias.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
})
dir.create("output", showWarnings = FALSE)

leer <- function(f) read_csv(f, col_types = cols(.default = col_character()), na = character())
animal_raw <- leer("data/animal.csv")
pheno_raw  <- leer("data/phenotype.csv")
geno_raw   <- leer("data/genotype.csv")

# ---- Umbrales (documentados y fáciles de cambiar) ----------------------------
CODIGOS_DESCONOCIDO <- c("", "0", "NA", "?", "desconocido")
PESO_MIN_G <- 20;   PESO_MAX_G <- 3000
TALLA_MIN_CM <- 5;  TALLA_MAX_CM <- 60
K_MIN <- 1.0;       K_MAX <- 2.6
Z_ATIPICO <- 3.5                 # z robusto (mediana / MAD) dentro de tanque y generación
CALL_RATE_MIN <- 0.90
MAF_MIN <- 0.01
CONFLICTOS_MAX <- 1              # > 1 SNP en homocigosis opuesta = progenitor incompatible
CONCORDANCIA_DUP <- 0.98

incidencias <- tibble()
anota <- function(df, tabla, regla, severidad, accion) {
  if (nrow(df) == 0) return(invisible())
  incidencias <<- bind_rows(incidencias, tibble(
    tabla = tabla, id = df$id, regla = regla, severidad = severidad,
    detalle = df$detalle, accion_sugerida = accion))
}

# =============================================================================
# 1. PEDIGREE
# =============================================================================
estandariza <- function(x) ifelse(trimws(x) %in% CODIGOS_DESCONOCIDO, NA_character_, trimws(x))
animal <- animal_raw %>%
  mutate(sire = estandariza(sire), dam = estandariza(dam),
         birth_date = as.Date(birth_date), generation = as.integer(generation))

# 1.1 Códigos de "desconocido" no estándar
animal_raw %>%
  pivot_longer(c(sire, dam), names_to = "rol", values_to = "valor") %>%
  filter(valor %in% setdiff(CODIGOS_DESCONOCIDO, "")) %>%
  group_by(id) %>% summarise(detalle = paste0(rol, "='", valor, "'", collapse = "; "), .groups = "drop") %>%
  anota("animal", "codigo_desconocido_no_estandar", "info",
        "Estandarizado a vacío; acordar un único código con las granjas")

# 1.2 IDs duplicados
dups <- animal %>% count(id) %>% filter(n > 1)
animal %>% filter(id %in% dups$id) %>% group_by(id) %>%
  summarise(detalle = paste0(n(), " filas; sexos: ", paste(sex, collapse = "/")), .groups = "drop") %>%
  anota("animal", "id_duplicado", "error", "Revisar el alta y conservar un único registro")

animal_u <- animal %>% distinct(id, .keep_all = TRUE)       # una fila por ID para los cruces

padres <- animal %>%
  select(id, sire, dam) %>%
  pivot_longer(c(sire, dam), names_to = "rol", values_to = "padre") %>%
  filter(!is.na(padre)) %>% distinct()

# 1.3 Progenitor que no existe
padres %>% filter(!padre %in% animal_u$id) %>%
  mutate(detalle = paste0(rol, " ", padre, " no existe en la tabla de animales")) %>%
  anota("animal", "padre_inexistente", "error", "Corregir el ID del progenitor o dejarlo como desconocido")

# 1.4 Sexo incoherente (macho como madre o hembra como padre)
padres %>% inner_join(animal_u %>% select(padre = id, sex_padre = sex), by = "padre") %>%
  filter((rol == "sire" & sex_padre == "F") | (rol == "dam" & sex_padre == "M")) %>%
  mutate(detalle = paste0(rol, " ", padre, " tiene sexo ", sex_padre)) %>%
  anota("animal", "sexo_incoherente", "revisar",
        "Comprobar con genotipos (la dorada es hermafrodita protándrica: puede cambiar de sexo)")

# 1.5 Progenitor nacido el mismo día o después que el hijo
padres %>%
  inner_join(animal_u %>% select(id, nac_hijo = birth_date), by = "id") %>%
  inner_join(animal_u %>% select(padre = id, nac_padre = birth_date), by = "padre") %>%
  filter(nac_padre >= nac_hijo) %>%
  mutate(detalle = paste0(rol, " ", padre, " nació el ", nac_padre, "; el hijo el ", nac_hijo)) %>%
  anota("animal", "progenitor_mas_joven", "error", "Revisar fechas o la asignación de progenitores")

# 1.6 Bucles: un animal que es su propio ancestro
lista_padres <- split(padres$padre, padres$id)
en_bucle <- function(inicio) {
  visitados <- character(); cola <- lista_padres[[inicio]]
  while (length(cola) > 0) {
    x <- cola[1]; cola <- cola[-1]
    if (x == inicio) return(TRUE)
    if (x %in% visitados) next
    visitados <- c(visitados, x)
    cola <- c(cola, lista_padres[[x]])
  }
  FALSE
}
tibble(id = unique(animal_u$id)) %>%
  filter(vapply(id, en_bucle, logical(1))) %>%
  mutate(detalle = "El animal aparece entre sus propios ancestros") %>%
  anota("animal", "bucle_pedigree", "error", "Romper el bucle corrigiendo el progenitor erróneo")

# =============================================================================
# 2. FENOTIPOS
# =============================================================================
pheno <- pheno_raw %>%
  mutate(fila = row_number(),
         weight_g = as.numeric(weight_g), length_cm = as.numeric(length_cm),
         measure_date = as.Date(measure_date),
         k = 100 * weight_g / length_cm^3)

# 2.1 Fenotipo de un animal que no existe
pheno %>% filter(!id %in% animal_u$id) %>%
  mutate(detalle = paste0("Fila ", fila, ": ID no encontrado (¿errata?)")) %>%
  anota("phenotype", "fenotipo_sin_animal", "error", "Buscar el ID correcto en la hoja de campo")

# 2.2 Registros duplicados (fila idéntica)
pheno_raw %>% count(across(everything()), name = "n") %>% filter(n > 1) %>%
  mutate(detalle = paste0("Fila repetida ", n, " veces (", measure_date, ")")) %>%
  anota("phenotype", "registro_duplicado", "error", "Eliminar las copias y conservar una")

# 2.3 Peso fuera de rango biológico
pheno %>% filter(weight_g < PESO_MIN_G | weight_g > PESO_MAX_G) %>%
  mutate(detalle = paste0("Peso = ", weight_g, " g", ifelse(weight_g < 5, " (¿anotado en kg?)", ""))) %>%
  anota("phenotype", "peso_fuera_de_rango", "error", "Confirmar unidades con la hoja de campo")

# 2.4 Talla fuera de rango biológico
pheno %>% filter(length_cm < TALLA_MIN_CM | length_cm > TALLA_MAX_CM) %>%
  mutate(detalle = paste0("Talla = ", length_cm, " cm", ifelse(length_cm > 100, " (¿anotada en mm?)", ""))) %>%
  anota("phenotype", "talla_fuera_de_rango", "error", "Confirmar unidades con la hoja de campo")

en_rango <- pheno %>%
  filter(between(weight_g, PESO_MIN_G, PESO_MAX_G), between(length_cm, TALLA_MIN_CM, TALLA_MAX_CM))

# 2.5 Factor de condición K = 100 * peso / talla^3 incoherente
en_rango %>% filter(k < K_MIN | k > K_MAX) %>%
  mutate(detalle = sprintf("K = %.2f (peso %.1f g, talla %.1f cm)", k, weight_g, length_cm)) %>%
  anota("phenotype", "factor_k_anomalo", "revisar", "Peso y talla no encajan: revisar ambos valores")

# 2.6 Valor atípico dentro de su grupo contemporáneo (tanque y generación)
#     mad() de R ya incluye el factor 1,4826 (equivale a la desviación típica en datos normales)
en_rango %>%
  inner_join(animal_u %>% select(id, generation), by = "id") %>%
  group_by(tank, generation) %>%
  mutate(z = (weight_g - median(weight_g)) / mad(weight_g)) %>%
  ungroup() %>%
  filter(abs(z) > Z_ATIPICO) %>%
  mutate(detalle = sprintf("Peso %.1f g; z robusto = %.1f en tanque %s", weight_g, z, tank)) %>%
  anota("phenotype", "atipico_en_su_grupo", "revisar", "Comprobar si es un error de transcripción")

# 2.7 Medición anterior al nacimiento
pheno %>% inner_join(animal_u %>% select(id, birth_date), by = "id") %>%
  filter(measure_date < birth_date) %>%
  mutate(detalle = paste0("Medido el ", measure_date, ", nacido el ", birth_date)) %>%
  anota("phenotype", "medicion_antes_de_nacer", "error", "Corregir la fecha de medición")

# =============================================================================
# 3. GENOTIPOS
# =============================================================================
geno <- geno_raw %>% mutate(gt = suppressWarnings(as.integer(gt)))

# 3.1 Call rate por SNP y frecuencia del alelo menor (MAF)
por_snp <- geno %>% group_by(snp) %>%
  summarise(call_rate = mean(!is.na(gt)),
            frec = mean(gt, na.rm = TRUE) / 2, .groups = "drop") %>%
  mutate(maf = pmin(frec, 1 - frec))
por_snp %>% filter(call_rate < CALL_RATE_MIN) %>%
  transmute(id = snp, detalle = sprintf("Call rate = %.0f%%", 100 * call_rate)) %>%
  anota("genotype", "call_rate_bajo_snp", "error", "Excluir el SNP de los análisis")
por_snp %>% filter(maf < MAF_MIN) %>%
  transmute(id = snp, detalle = sprintf("MAF = %.3f (no informativo)", maf)) %>%
  anota("genotype", "snp_monomorfico", "info", "Excluir el SNP de los análisis")
snps_ok <- por_snp %>% filter(call_rate >= CALL_RATE_MIN, maf >= MAF_MIN) %>% pull(snp)

# 3.2 Call rate por animal (con los SNPs buenos)
por_animal <- geno %>% filter(snp %in% snps_ok) %>% group_by(id) %>%
  summarise(call_rate = mean(!is.na(gt)), .groups = "drop")
por_animal %>% filter(call_rate < CALL_RATE_MIN) %>%
  mutate(detalle = sprintf("Call rate = %.0f%%", 100 * call_rate)) %>%
  anota("genotype", "call_rate_bajo_animal", "error", "Repetir la extracción de ADN / regenotipar")

M <- geno %>% filter(snp %in% snps_ok) %>%
  pivot_wider(names_from = snp, values_from = gt)
M <- as.matrix(M[, -1]) %>% `rownames<-`(M$id)

# 3.3 Conflictos mendelianos: hijo y progenitor en homocigosis opuesta (0 frente a 2)
conflictos <- function(a, b) {
  ok <- !is.na(M[a, ]) & !is.na(M[b, ])
  c(n = sum(ok), k = sum(abs(M[a, ok] - M[b, ok]) == 2))
}
mejor_candidato <- function(hijo, rol) {
  gen_hijo <- animal_u$generation[animal_u$id == hijo]
  sexo <- ifelse(rol == "sire", "M", "F")
  cand <- animal_u %>% filter(generation == gen_hijo - 1, sex == sexo, id %in% rownames(M)) %>% pull(id)
  if (length(cand) == 0) return("ninguno (no hay generación anterior)")
  k <- vapply(cand, function(cid) conflictos(hijo, cid)[["k"]], numeric(1))
  sprintf("%s (%d conflictos)", names(which.min(k)), as.integer(min(k)))
}
padres_gen <- padres %>% filter(id %in% rownames(M), padre %in% rownames(M))
res <- t(mapply(conflictos, padres_gen$id, padres_gen$padre))
padres_gen %>%
  mutate(n_snps = res[, "n"], k = res[, "k"]) %>%
  filter(k > CONFLICTOS_MAX) %>%
  rowwise() %>%
  mutate(detalle = sprintf("%s %s: %d conflictos en %d SNPs", rol, padre, k, n_snps),
         candidato = mejor_candidato(id, rol)) %>%
  ungroup() %>%
  { anota(., "animal", "conflicto_mendeliano", "error",
          paste0("Progenitor incompatible. Candidato más compatible: ", .$candidato)) }

# 3.4 Muestras duplicadas o intercambiadas (genotipos casi idénticos)
dup_pares <- list()
for (i in seq_len(nrow(M) - 1)) {
  j <- (i + 1):nrow(M)
  iguales <- t(M[j, , drop = FALSE]) == M[i, ]
  n <- colSums(!is.na(iguales)); conc <- colSums(iguales, na.rm = TRUE) / n
  hit <- which(conc >= CONCORDANCIA_DUP & n >= 30)
  if (length(hit) > 0)
    dup_pares[[length(dup_pares) + 1]] <- tibble(a = rownames(M)[i], b = rownames(M)[j[hit]], conc = conc[hit])
}
bind_rows(dup_pares) %>%
  { if (nrow(.) == 0) tibble(id = character(), detalle = character()) else
      bind_rows(transmute(., id = a, detalle = sprintf("Genotipo idéntico a %s (%.0f%%)", b, 100 * conc)),
                transmute(., id = b, detalle = sprintf("Genotipo idéntico a %s (%.0f%%)", a, 100 * conc))) } %>%
  anota("genotype", "muestra_duplicada", "error", "Posible intercambio de muestras: revisar el registro del laboratorio")

# =============================================================================
# 4. SALIDAS
# =============================================================================
orden_sev <- c("error", "revisar", "info")
incidencias <- incidencias %>%
  mutate(severidad = factor(severidad, orden_sev)) %>%
  arrange(severidad, tabla, regla, id) %>%
  mutate(severidad = as.character(severidad))
write_excel_csv(incidencias, "output/incidencias.csv")

resumen <- incidencias %>% count(tabla, regla, severidad, name = "n") %>% arrange(desc(n))
write_excel_csv(resumen, "output/resumen_reglas.csv")

ids_con_error_ped <- incidencias %>% filter(tabla == "animal", severidad != "info") %>% pull(id)
indicadores <- tibble(
  indicador = c("Animales (IDs únicos)", "Filas en la tabla de animales",
                "Animales con ambos progenitores conocidos (%)",
                "Animales con incidencia de pedigree", "Fenotipos (filas)",
                "Fenotipos válidos (%)", "Animales genotipados", "SNPs válidos",
                "Incidencias totales (error / revisar / info)"),
  valor = c(n_distinct(animal$id), nrow(animal),
            round(100 * mean(!is.na(animal_u$sire) & !is.na(animal_u$dam)), 1),
            n_distinct(ids_con_error_ped), nrow(pheno),
            NA,                                          # se calcula abajo
            nrow(M), length(snps_ok),
            NA))
filas_malas <- pheno %>%
  filter(!id %in% animal_u$id | weight_g < PESO_MIN_G | weight_g > PESO_MAX_G |
         length_cm < TALLA_MIN_CM | length_cm > TALLA_MAX_CM) %>% pull(fila)
indicadores$valor[6] <- round(100 * (1 - length(filas_malas) / nrow(pheno)), 1)
indicadores$valor <- as.character(indicadores$valor)
indicadores$valor[9] <- paste(table(factor(incidencias$severidad, orden_sev)), collapse = " / ")
write_excel_csv(indicadores, "output/indicadores.csv")

# ---- Heredabilidad del peso: regresión hijo sobre padre medio ---------------
# Datos "sucios": se usan tal cual. Datos "limpios": se excluyen incidencias.
h2_regresion <- function(ph, ped) {
  ph <- ph %>%
    left_join(animal_u %>% select(id, generation), by = "id") %>%
    group_by(tank, generation) %>% mutate(w = weight_g - mean(weight_g)) %>% ungroup() %>%
    group_by(id) %>% summarise(w = mean(w), .groups = "drop")
  d <- ped %>% filter(!is.na(sire), !is.na(dam)) %>%
    inner_join(ph, by = "id") %>%
    inner_join(ph %>% rename(sire = id, w_sire = w), by = "sire") %>%
    inner_join(ph %>% rename(dam = id, w_dam = w), by = "dam") %>%
    mutate(padre_medio = (w_sire + w_dam) / 2)
  fit <- lm(w ~ padre_medio, data = d)
  c(h2 = unname(coef(fit)[2]), ee = summary(fit)$coefficients[2, 2], n = nrow(d))
}
sucio <- h2_regresion(pheno %>% filter(!is.na(weight_g)), animal_u)

ids_fuera_ped <- incidencias %>%
  filter(tabla == "animal", regla != "codigo_desconocido_no_estandar") %>% pull(id)
ids_fuera_ph  <- incidencias %>% filter(tabla == "phenotype") %>% pull(id)
ids_fuera_gen <- incidencias %>% filter(tabla == "genotype") %>% pull(id)
limpio <- h2_regresion(
  pheno %>% filter(!id %in% c(ids_fuera_ph, ids_fuera_gen)) %>% distinct(id, .keep_all = TRUE),
  animal_u %>% filter(!id %in% c(ids_fuera_ped, ids_fuera_gen)))
h2_real <- read_csv("data/parametros_simulacion.csv", show_col_types = FALSE)$h2_verdadera

h2 <- tibble(datos = c("Sin limpiar", "Limpios", "Valor real de la simulación"),
             h2 = round(c(sucio[["h2"]], limpio[["h2"]], h2_real), 2),
             error_estandar = c(round(sucio[["ee"]], 2), round(limpio[["ee"]], 2), NA),
             n_hijos = c(sucio[["n"]], limpio[["n"]], NA))
write_excel_csv(h2, "output/h2_antes_despues.csv")

# ---- Gráfico -------------------------------------------------------------------
g <- ggplot(resumen, aes(x = reorder(regla, n), y = n,
                         fill = factor(severidad, orden_sev))) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c(error = "#c0392b", revisar = "#e6a23c", info = "#7f8c8d"),
                    name = "Severidad") +
  labs(x = NULL, y = "Incidencias",
       title = "Incidencias detectadas por regla",
       subtitle = sprintf("%d incidencias en %d animales, %d fenotipos y %d genotipos",
                          nrow(incidencias), n_distinct(animal$id), nrow(pheno), nrow(geno))) +
  theme_minimal(base_size = 11)
ggsave("output/incidencias_por_regla.png", g, width = 8, height = 5, dpi = 150, bg = "white")

# ---- Informe en Excel (una hoja por tabla de resultados) -----------------------
writexl::write_xlsx(list(incidencias = incidencias, resumen = resumen,
                         indicadores = indicadores, heredabilidad = h2),
                    "output/informe_calidad.xlsx")

cat(sprintf("Validación terminada: %d incidencias (%s)\n",
            nrow(incidencias), indicadores$valor[9]))
print(as.data.frame(h2), row.names = FALSE)
