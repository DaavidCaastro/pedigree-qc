# =============================================================================
# 04_exportar_sql.R
# Convierte los CSV de data/ en sentencias INSERT (sql/02_cargar_datos.sql)
# para cargarlos en PostgreSQL desde DBeaver sin depender de rutas de archivo.
# =============================================================================
suppressPackageStartupMessages({ library(readr); library(dplyr) })

leer <- function(f) read_csv(f, col_types = cols(.default = col_character()), na = character())
txt <- function(x) paste0("'", gsub("'", "''", x), "'")          # texto tal cual (incluido '')
num <- function(x) ifelse(x == "", "NULL", x)                     # vacío -> NULL
fec <- function(x) ifelse(x == "", "NULL", paste0("DATE '", x, "'"))

inserts <- function(tabla, columnas, filas, lote = 1000) {
  grupos <- split(filas, ceiling(seq_along(filas) / lote))
  vapply(grupos, function(g)
    sprintf("INSERT INTO %s (%s) VALUES\n%s;", tabla, columnas, paste(g, collapse = ",\n")),
    character(1))
}

a <- leer("data/animal.csv")
p <- leer("data/phenotype.csv")
g <- leer("data/genotype.csv")

sql <- c(
  "-- Generado por R/04_exportar_sql.R. Ejecutar después de 01_crear_tablas.sql",
  "SET search_path TO dorada;",
  "TRUNCATE animal_raw, phenotype_raw, genotype_raw;",
  inserts("animal_raw", "id, sire, dam, sex, birth_date, generation, batch",
          sprintf("(%s, %s, %s, %s, %s, %s, %s)", txt(a$id), txt(a$sire), txt(a$dam),
                  txt(a$sex), fec(a$birth_date), num(a$generation), txt(a$batch))),
  inserts("phenotype_raw", "id, measure_date, tank, weight_g, length_cm",
          sprintf("(%s, %s, %s, %s, %s)", txt(p$id), fec(p$measure_date), txt(p$tank),
                  num(p$weight_g), num(p$length_cm))),
  inserts("genotype_raw", "id, snp, gt",
          sprintf("(%s, %s, %s)", txt(g$id), txt(g$snp), num(g$gt))),
  "SELECT 'animal_raw' AS tabla, COUNT(*) FROM animal_raw",
  "UNION ALL SELECT 'phenotype_raw', COUNT(*) FROM phenotype_raw",
  "UNION ALL SELECT 'genotype_raw', COUNT(*) FROM genotype_raw;"
)
dir.create("sql", showWarnings = FALSE)
writeLines(sql, "sql/02_cargar_datos.sql", useBytes = TRUE)
cat("Escrito sql/02_cargar_datos.sql\n")
