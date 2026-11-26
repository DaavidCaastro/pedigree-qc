# Ejecuta todo el flujo desde la carpeta del proyecto:
#   Rscript run_all.R
for (paso in c("R/01_simular_datos.R", "R/02_validar.R",
               "R/03_comprobar_deteccion.R", "R/04_exportar_sql.R")) {
  cat("\n==>", paso, "\n")
  source(paso, encoding = "UTF-8", local = new.env())
}
