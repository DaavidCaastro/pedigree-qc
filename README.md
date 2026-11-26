# pedigree-qc · Control de calidad de datos genéticos en acuicultura

Validador de datos de **pedigree, fenotipo y genotipo** para un programa de mejora genética de dorada (*Sparus aurata*), escrito en **R** y **SQL (PostgreSQL)**.

> **English summary.** A small data-quality pipeline for a simulated gilthead seabream breeding programme (500 fish, 3 generations, 60 SNPs). It applies 18 validation rules to pedigree, phenotype and genotype tables, both in R (tidyverse) and in PostgreSQL. It writes an issue log with a suggested action for each issue, and finds 28 of 28 deliberately introduced errors. It also shows why this matters: weight heritability estimated from the raw data is −0.05, and from the cleaned data it is 0.39 (true simulated value: 0.38).

## Por qué

En una evaluación genética, un error en los datos no se queda en una fila. Un padre mal asignado mete a un pez en la familia equivocada, y un peso anotado en kg en un reproductor hace que toda su descendencia parezca peor de lo que es. El objetivo es que los datos sean **fiables, estén bien estructurados y sean trazables** antes de usarlos.

## Resultados

| | |
|---|---|
| Datos | 500 animales (30 fundadores, 170 en G1 y 300 en G2), 471 fenotipos y 30.000 genotipos (60 SNPs) |
| Errores introducidos a propósito | 28 errores de 16 tipos |
| **Detectados** | **28 de 28 (100 %)** |
| Incidencias totales | 68 (32 error, 5 revisar, 31 info) |
| R frente a SQL | Mismas 68 incidencias con las dos implementaciones |
| **Heredabilidad del peso** | **−0,05 sin limpiar → 0,39 con datos limpios** (real: 0,38) |

![Incidencias por regla](output/incidencias_por_regla.png)

La heredabilidad se estima por regresión del hijo sobre el padre medio, con los pesos corregidos por tanque y generación. Con los datos sucios sale negativa: dos reproductores con el peso anotado en kg bastan para destruir la estimación.

## Reglas de validación

| Tabla | Regla | Severidad | Qué detecta |
|---|---|---|---|
| Pedigree | `codigo_desconocido_no_estandar` | info | Progenitor desconocido escrito como `0`, `NA`, `?` o `desconocido` → se estandariza |
| Pedigree | `id_duplicado` | error | El mismo ID dado de alta dos veces |
| Pedigree | `padre_inexistente` | error | El progenitor no existe en la tabla |
| Pedigree | `sexo_incoherente` | revisar | Un macho como madre o una hembra como padre (*la dorada es hermafrodita protándrica: puede cambiar de sexo, por eso es "revisar"*) |
| Pedigree | `progenitor_mas_joven` | error | El progenitor nació después que su hijo |
| Pedigree | `bucle_pedigree` | error | El animal aparece entre sus propios ancestros (consulta recursiva) |
| Fenotipo | `fenotipo_sin_animal` | error | Medición de un ID que no existe (¿errata?) |
| Fenotipo | `registro_duplicado` | error | La misma fila cargada dos veces |
| Fenotipo | `peso_fuera_de_rango` | error | Peso < 20 g o > 3.000 g (¿kg en lugar de g?) |
| Fenotipo | `talla_fuera_de_rango` | error | Talla < 5 cm o > 60 cm (¿mm en lugar de cm?) |
| Fenotipo | `factor_k_anomalo` | revisar | K = 100·peso/talla³ fuera de 1,0–2,6: peso y talla no encajan |
| Fenotipo | `atipico_en_su_grupo` | revisar | z robusto (mediana/MAD) > 3,5 dentro de su tanque y generación |
| Fenotipo | `medicion_antes_de_nacer` | error | Fecha de medición anterior al nacimiento |
| Genotipo | `call_rate_bajo_snp` | error | SNP que falla en más del 10 % de las muestras |
| Genotipo | `snp_monomorfico` | info | SNP sin variación (MAF < 1 %) |
| Genotipo | `call_rate_bajo_animal` | error | Muestra con más del 10 % de SNPs fallidos |
| Genotipo | `conflicto_mendeliano` | error | Hijo y progenitor en homocigosis opuesta (0 frente a 2) en más de 1 SNP. Propone el **progenitor más compatible** |
| Genotipo | `muestra_duplicada` | error | Dos animales con genotipos ≥ 98 % idénticos (muestras intercambiadas) |

Todos los umbrales están al principio de `R/02_validar.R` para poder cambiarlos.

### Por qué los conflictos mendelianos son clave en dorada y lubina

Son especies de **puesta masiva**: muchos reproductores desovan juntos y no se sabe de quién es cada huevo. El pedigree se reconstruye **genotipando**. Si un hijo es AA, su padre no puede ser BB. La regla detecta el progenitor incompatible y busca, entre los reproductores de la generación anterior, el que tiene 0 conflictos: es una asignación de parentesco por exclusión.

## Estructura

```
pedigree-qc/
├── run_all.R                     # ejecuta todo el flujo en R
├── R/
│   ├── 01_simular_datos.R        # simula el programa e introduce errores conocidos
│   ├── 02_validar.R              # 18 reglas de calidad -> informe de incidencias
│   ├── 03_comprobar_deteccion.R  # ¿se detectaron todos los errores introducidos?
│   └── 04_exportar_sql.R         # genera los INSERT para PostgreSQL
├── sql/
│   ├── 01_crear_tablas.sql       # esquema "dorada" con las tablas en bruto
│   ├── 02_cargar_datos.sql       # datos (generado por R)
│   ├── 03_validaciones.sql       # las mismas reglas en SQL -> tabla incidencias
│   └── 04_indicadores.sql        # informes: KPIs, candidatos a padre, familias, h2
├── data/                         # CSV en bruto + lista de errores introducidos
└── output/                       # incidencias.csv, informe_calidad.xlsx, gráfico...
```

## Cómo ejecutarlo

### En R

Desde la carpeta del proyecto:

```
Rscript run_all.R
```

Paquetes: `dplyr`, `readr`, `tidyr`, `ggplot2`, `writexl`. El resultado principal es `output/informe_calidad.xlsx`, con hojas de incidencias, resumen, indicadores y heredabilidad.

### En PostgreSQL con DBeaver

1. En DBeaver: **Nueva conexión → PostgreSQL**. Host `localhost`, puerto `5432`, base de datos `postgres`, usuario `postgres` y la contraseña que pusiste al instalar PostgreSQL. Si DBeaver pide descargar el driver, acepta.
2. **Archivo → Abrir archivo** → `sql/01_crear_tablas.sql` → **Ejecutar script (Alt+X)**.
3. Repite con `02_cargar_datos.sql` (tarda unos segundos), `03_validaciones.sql` y `04_indicadores.sql`.
4. En el navegador de la izquierda, en *postgres → Schemas → dorada*, verás las tablas y la tabla `incidencias`.

## Decisiones de diseño

- **Los datos en bruto no se tocan.** Todo se calcula sobre vistas o copias, y cada corrección propuesta queda registrada en `incidencias`.
- **Las tablas en bruto no tienen clave primaria** a propósito: así un duplicado se puede detectar, en vez de que la carga falle sin explicar por qué.
- **Severidades:** `error` (se corrige antes de evaluar), `revisar` (lo decide una persona; p. ej. un pez muy pequeño pero real) e `info` (estandarización).
- **Reproducible:** semilla fija. La misma ejecución da siempre los mismos datos y resultados.

## Siguientes pasos

- Asignación de parentesco por verosimilitud (no solo exclusión), con tasa de error de genotipado.
- Cálculo de consanguinidad (F) y de la matriz de parentesco A.
- Programar la validación para que se ejecute en cada carga (p. ej. una tarea en Azure o Snowflake).
- Panel de calidad por lote y granja.

*Todos los datos son simulados.*
