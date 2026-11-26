# =============================================================================
# 03_comprobar_deteccion.R
# Compara las incidencias detectadas con los errores introducidos en la
# simulación: ¿se detectaron todos? ¿hubo falsas alarmas?
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr) })

introducidos <- read_csv("data/errores_introducidos.csv", show_col_types = FALSE)
detectadas   <- read_csv("output/incidencias.csv", show_col_types = FALSE)

comprobacion <- introducidos %>%
  left_join(detectadas %>% distinct(id, regla) %>% mutate(detectado = TRUE),
            by = c("id", "error" = "regla")) %>%
  mutate(detectado = coalesce(detectado, FALSE))
write_excel_csv(comprobacion, "output/comprobacion_deteccion.csv")

# Incidencias que no corresponden a ningún error introducido
# (normalmente son consecuencias de otro error: p. ej. un padre mal asignado
#  también genera conflictos mendelianos)
extra <- detectadas %>%
  filter(severidad != "info") %>%
  anti_join(introducidos, by = c("id", "regla" = "error"))
write_excel_csv(extra, "output/incidencias_adicionales.csv")

cat(sprintf("Errores introducidos detectados: %d de %d (%.0f%%)\n",
            sum(comprobacion$detectado), nrow(comprobacion),
            100 * mean(comprobacion$detectado)))
if (any(!comprobacion$detectado)) {
  cat("No detectados:\n"); print(as.data.frame(filter(comprobacion, !detectado)), row.names = FALSE)
}
cat(sprintf("Incidencias adicionales (error/revisar) a revisar: %d\n", nrow(extra)))
