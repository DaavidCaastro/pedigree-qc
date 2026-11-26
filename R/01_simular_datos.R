# =============================================================================
# 01_simular_datos.R
# Simula un programa de mejora genética de dorada (Sparus aurata) con
# 3 generaciones, fenotipos y genotipos (60 SNPs), y le introduce errores
# conocidos. La lista de errores se guarda aparte (data/errores_introducidos.csv)
# para comprobar después que la validación los detecta todos.
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr)
})
set.seed(2026)
dir.create("data", showWarnings = FALSE)

N_SNP <- 60
fmt_id <- function(i) sprintf("DOR-%04d", i)
fecha  <- function(base, n, rango) as.Date(base) + sample(0:rango, n, replace = TRUE)

# ---- 1. Pedigree verdadero ---------------------------------------------------
# Generación 0: 30 reproductores fundadores (padres desconocidos)
g0 <- tibble(id = fmt_id(1:30), sire = NA_character_, dam = NA_character_,
             sex = rep(c("M", "F"), each = 15),
             birth_date = fecha("2021-03-01", 30, 40),
             generation = 0L, batch = "F0-2021")

# Generación 1: 170 peces de una puesta masiva de los fundadores
n1 <- 170
g1 <- tibble(id = fmt_id(30 + 1:n1),
             sire = sample(g0$id[g0$sex == "M"], n1, TRUE),
             dam  = sample(g0$id[g0$sex == "F"], n1, TRUE),
             sex  = sample(c("M", "F"), n1, TRUE),
             birth_date = fecha("2023-02-15", n1, 20),
             generation = 1L, batch = "L2023")

# Se eligen 10 machos y 10 hembras de G1 como reproductores
repro_m <- sample(g1$id[g1$sex == "M"], 10)
repro_f <- sample(g1$id[g1$sex == "F"], 10)

# Generación 2: 300 peces
n2 <- 300
g2 <- tibble(id = fmt_id(30 + n1 + 1:n2),
             sire = sample(repro_m, n2, TRUE),
             dam  = sample(repro_f, n2, TRUE),
             sex  = sample(c("M", "F"), n2, TRUE),
             birth_date = fecha("2025-02-20", n2, 20),
             generation = 2L, batch = "L2025")

animal <- bind_rows(g0, g1, g2)
ids <- animal$id
N <- length(ids)

# ---- 2. Genotipos y valores genéticos verdaderos -----------------------------
p  <- runif(N_SNP, 0.2, 0.8)                       # frecuencias alélicas
A1 <- A2 <- matrix(NA_integer_, N, N_SNP,
                   dimnames = list(ids, sprintf("SNP%02d", 1:N_SNP)))
bv <- setNames(numeric(N), ids)                    # valor genético (g)
SD_A <- 40; SD_E <- 50                             # h2 verdadera ~ 0.38

transmite <- function(pid) {                       # un alelo al azar por SNP
  h <- sample(1:2, N_SNP, TRUE)
  ifelse(h == 1, A1[pid, ], A2[pid, ])
}
for (i in seq_len(N)) {
  a <- animal[i, ]
  if (is.na(a$sire)) {
    A1[i, ] <- rbinom(N_SNP, 1, p); A2[i, ] <- rbinom(N_SNP, 1, p)
    bv[i] <- rnorm(1, 0, SD_A)
  } else {
    A1[i, ] <- transmite(a$sire); A2[i, ] <- transmite(a$dam)
    bv[i] <- (bv[a$sire] + bv[a$dam]) / 2 + rnorm(1, 0, SD_A * sqrt(0.5))
  }
}
G <- A1 + A2                                        # 0, 1, 2 copias del alelo

# ---- 3. Fenotipos (peso y talla a ~16 meses) ---------------------------------
efecto_tanque <- c(T1 = -15, T2 = 0, T3 = 10, T4 = -5, T5 = 20, T6 = -10)
pheno <- animal %>%
  filter(generation > 0) %>%
  transmute(id,
            measure_date = birth_date + 480 + sample(0:10, n(), TRUE),
            tank = sample(names(efecto_tanque), n(), TRUE)) %>%
  mutate(weight_g = round(320 + bv[id] + efecto_tanque[tank] + rnorm(n(), 0, SD_E), 1),
         k = rnorm(n(), 1.75, 0.07),                       # factor de condición
         length_cm = round((100 * weight_g / k)^(1 / 3), 1)) %>%
  select(id, measure_date, tank, weight_g, length_cm)

geno <- as_tibble(G, rownames = "id") %>%
  pivot_longer(-id, names_to = "snp", values_to = "gt")

# ---- 4. Introducir errores conocidos -----------------------------------------
errores <- tibble(tabla = character(), id = character(), error = character())
apunta <- function(tabla, id, error) {
  errores <<- bind_rows(errores, tibble(tabla = tabla, id = id, error = error))
}
usados <- character()
toma <- function(pool, n) {                        # ids distintos para cada error
  x <- sample(setdiff(pool, usados), n)
  usados <<- c(usados, x)
  x
}
animal_raw <- animal

# 4.1 Códigos de "desconocido" mezclados en los fundadores (no es error, se estandariza)
cod <- c("", "0", "NA", "?", "desconocido")
animal_raw$sire[animal_raw$generation == 0] <- sample(cod, 30, TRUE)
animal_raw$dam[animal_raw$generation == 0]  <- sample(cod, 30, TRUE)

# 4.2 IDs duplicados (mismo pez dado de alta dos veces con distinto sexo)
x <- toma(g2$id, 2)
animal_raw <- bind_rows(animal_raw,
                        animal_raw %>% filter(id %in% x) %>%
                          mutate(sex = ifelse(sex == "M", "F", "M")))
apunta("animal", x, "id_duplicado")

# 4.3 Un macho registrado como madre
x <- toma(g2$id, 2)
animal_raw$dam[animal_raw$id %in% x] <- repro_m[1]
apunta("animal", x, "sexo_incoherente")

# 4.4 Padre nacido después que su hijo
x <- toma(g1$id, 2)
animal_raw$sire[animal_raw$id %in% x] <- sample(setdiff(g2$id[g2$sex == "M"], usados), 2)
apunta("animal", x, "progenitor_mas_joven")

# 4.5 Progenitores que no existen en la tabla
x <- toma(g2$id, 3)
animal_raw$sire[animal_raw$id == x[1]] <- "DOR-9999"
animal_raw$sire[animal_raw$id == x[2]] <- "DOR-9998"
animal_raw$dam[animal_raw$id == x[3]]  <- "DOR-0000"
apunta("animal", x, "padre_inexistente")

# 4.6 Bucle: un fundador aparece como hijo de su propia nieta
y <- toma(g2$id[g2$sex == "F"], 1)
abuela <- animal$dam[animal$id == animal$dam[animal$id == y]]
animal_raw$dam[animal_raw$id == abuela] <- y
apunta("animal", abuela, "bucle_pedigree")

# 4.7 Padre mal asignado (solo lo delatan los genotipos)
x <- toma(g2$id, 3)
for (o in x) {
  real <- animal$sire[animal$id == o]
  animal_raw$sire[animal_raw$id == o] <- sample(setdiff(repro_m, c(real, repro_m[1])), 1)
}
apunta("animal", x, "conflicto_mendeliano")

pheno_raw <- pheno

# 4.8 Peso anotado en kg en lugar de g (dos son reproductores: sesgan la h2)
x <- c(repro_m[2], repro_f[2], toma(g2$id, 1))
usados <- c(usados, x)
pheno_raw$weight_g[pheno_raw$id %in% x] <- pheno_raw$weight_g[pheno_raw$id %in% x] / 1000
apunta("phenotype", x, "peso_fuera_de_rango")

# 4.9 Talla anotada en mm en lugar de cm
x <- toma(g2$id, 2)
pheno_raw$length_cm[pheno_raw$id %in% x] <- pheno_raw$length_cm[pheno_raw$id %in% x] * 10
apunta("phenotype", x, "talla_fuera_de_rango")

# 4.10 Errata en el ID (letra O en lugar de cero): fenotipo sin animal
x <- toma(g2$id, 2)
x_mal <- sub("DOR-0", "DOR-O", x)
pheno_raw$id[pheno_raw$id %in% x] <- x_mal[match(pheno_raw$id[pheno_raw$id %in% x], x)]
apunta("phenotype", x_mal, "fenotipo_sin_animal")

# 4.11 Medición con fecha anterior al nacimiento
x <- toma(g2$id, 1)
pheno_raw$measure_date[pheno_raw$id == x] <- animal$birth_date[animal$id == x] - 30
apunta("phenotype", x, "medicion_antes_de_nacer")

# 4.12 Registro duplicado (se cargó dos veces la misma fila)
x <- toma(g2$id, 1)
pheno_raw <- bind_rows(pheno_raw, pheno_raw %>% filter(id == x))
apunta("phenotype", x, "registro_duplicado")

# 4.13 Valor atípico (peso x3: error de transcripción)
x <- toma(g2$id, 1)
pheno_raw$weight_g[pheno_raw$id == x] <- pheno_raw$weight_g[pheno_raw$id == x] * 3
apunta("phenotype", x, "atipico_en_su_grupo")

geno_raw <- geno

# 4.14 Muestras con muchos SNPs fallidos (ADN de mala calidad)
x <- toma(g2$id, 2)
for (o in x) {
  fallan <- sample(colnames(G), 25)
  geno_raw$gt[geno_raw$id == o & geno_raw$snp %in% fallan] <- NA
}
apunta("genotype", x, "call_rate_bajo_animal")

# 4.15 Muestra duplicada / intercambiada (B tiene el ADN de A)
ab <- toma(g2$id, 2)
geno_raw$gt[geno_raw$id == ab[2]] <- geno_raw$gt[geno_raw$id == ab[1]]
apunta("genotype", ab[2], "muestra_duplicada")

# 4.16 Un SNP que falla en muchas muestras y otro monomórfico
falla <- sample(ids, round(0.4 * N))
geno_raw$gt[geno_raw$snp == "SNP07" & geno_raw$id %in% falla] <- NA
apunta("genotype", "SNP07", "call_rate_bajo_snp")
geno_raw$gt[geno_raw$snp == "SNP13"] <- 0L
apunta("genotype", "SNP13", "snp_monomorfico")

# ---- 5. Guardar ----------------------------------------------------------------
animal_raw <- animal_raw %>% arrange(id)
write_csv(animal_raw, "data/animal.csv", na = "")
write_csv(pheno_raw %>% arrange(id), "data/phenotype.csv", na = "")
write_csv(geno_raw, "data/genotype.csv", na = "")
write_csv(errores, "data/errores_introducidos.csv")
write_csv(tibble(h2_verdadera = round(SD_A^2 / (SD_A^2 + SD_E^2 + var(efecto_tanque)), 3)),
          "data/parametros_simulacion.csv")

cat(sprintf("Datos simulados: %d filas de animales, %d fenotipos, %d genotipos, %d errores introducidos\n",
            nrow(animal_raw), nrow(pheno_raw), nrow(geno_raw), nrow(errores)))
