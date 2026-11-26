-- =============================================================================
-- 03_validaciones.sql  (PostgreSQL)
-- Las mismas reglas de calidad que R/02_validar.R, escritas en SQL.
-- Cada regla inserta sus hallazgos en la tabla "incidencias".
-- Ejecutar el script entero (en DBeaver: Alt+X).
-- =============================================================================
SET search_path TO dorada;
TRUNCATE incidencias;

-- -----------------------------------------------------------------------------
-- Vistas de trabajo (los datos en bruto no se modifican nunca)
-- -----------------------------------------------------------------------------
-- Pedigree con los códigos de "desconocido" estandarizados a NULL
CREATE OR REPLACE VIEW animal_std AS
SELECT id,
       CASE WHEN trim(coalesce(sire, '')) IN ('', '0', 'NA', '?', 'desconocido') THEN NULL ELSE trim(sire) END AS sire,
       CASE WHEN trim(coalesce(dam,  '')) IN ('', '0', 'NA', '?', 'desconocido') THEN NULL ELSE trim(dam)  END AS dam,
       sex, birth_date, generation, batch
FROM animal_raw;

-- Una fila por ID (para los cruces)
CREATE OR REPLACE VIEW animal_u AS
SELECT DISTINCT ON (id) * FROM animal_std ORDER BY id;

-- Relaciones hijo -> progenitor en formato largo
CREATE OR REPLACE VIEW padres AS
SELECT DISTINCT id, 'sire' AS rol, sire AS padre FROM animal_std WHERE sire IS NOT NULL
UNION
SELECT DISTINCT id, 'dam',  dam FROM animal_std WHERE dam IS NOT NULL;

-- Resumen por SNP: call rate y frecuencia alélica
CREATE OR REPLACE VIEW resumen_snp AS
SELECT snp,
       AVG((gt IS NOT NULL)::int)        AS call_rate,
       AVG(gt) / 2.0                     AS frec
FROM genotype_raw
GROUP BY snp;

CREATE OR REPLACE VIEW snps_ok AS
SELECT snp FROM resumen_snp
WHERE call_rate >= 0.90 AND LEAST(frec, 1 - frec) >= 0.01;

-- =============================================================================
-- 1. PEDIGREE
-- =============================================================================
-- 1.1 Códigos de "desconocido" no estándar
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'animal', id, 'codigo_desconocido_no_estandar', 'info',
       concat_ws('; ',
         CASE WHEN sire IN ('0', 'NA', '?', 'desconocido') THEN 'sire=''' || sire || '''' END,
         CASE WHEN dam  IN ('0', 'NA', '?', 'desconocido') THEN 'dam='''  || dam  || '''' END)
FROM animal_raw
WHERE sire IN ('0', 'NA', '?', 'desconocido') OR dam IN ('0', 'NA', '?', 'desconocido');

-- 1.2 IDs duplicados
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'animal', id, 'id_duplicado', 'error',
       COUNT(*) || ' filas; sexos: ' || string_agg(sex, '/')
FROM animal_raw
GROUP BY id
HAVING COUNT(*) > 1;

-- 1.3 Progenitor que no existe en la tabla
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'animal', p.id, 'padre_inexistente', 'error',
       p.rol || ' ' || p.padre || ' no existe en la tabla de animales'
FROM padres p
LEFT JOIN animal_u a ON a.id = p.padre
WHERE a.id IS NULL;

-- 1.4 Sexo incoherente (macho usado como madre o hembra como padre)
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'animal', p.id, 'sexo_incoherente', 'revisar',
       p.rol || ' ' || p.padre || ' tiene sexo ' || a.sex
FROM padres p
JOIN animal_u a ON a.id = p.padre
WHERE (p.rol = 'sire' AND a.sex = 'F') OR (p.rol = 'dam' AND a.sex = 'M');

-- 1.5 Progenitor nacido el mismo día o después que su hijo
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'animal', p.id, 'progenitor_mas_joven', 'error',
       p.rol || ' ' || p.padre || ' nació el ' || pa.birth_date || '; el hijo el ' || h.birth_date
FROM padres p
JOIN animal_u h  ON h.id  = p.id
JOIN animal_u pa ON pa.id = p.padre
WHERE pa.birth_date >= h.birth_date;

-- 1.6 Bucles: un animal que aparece entre sus propios ancestros (consulta recursiva)
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
WITH RECURSIVE ancestros AS (
    SELECT id AS inicio, padre AS ancestro, ARRAY[id, padre] AS camino
    FROM padres
    UNION ALL
    SELECT a.inicio, p.padre, a.camino || p.padre
    FROM ancestros a
    JOIN padres p ON p.id = a.ancestro
    WHERE a.ancestro <> a.inicio                       -- ya cerró el bucle: parar
      AND NOT p.padre = ANY (a.camino[2:])             -- evitar recorrer en círculo
)
SELECT DISTINCT 'animal', inicio, 'bucle_pedigree', 'error',
       'El animal aparece entre sus propios ancestros'
FROM ancestros
WHERE ancestro = inicio;

-- =============================================================================
-- 2. FENOTIPOS
-- =============================================================================
-- 2.1 Fenotipo de un animal que no existe (¿errata en el ID?)
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'phenotype', f.id, 'fenotipo_sin_animal', 'error', 'ID no encontrado (¿errata?)'
FROM phenotype_raw f
LEFT JOIN animal_u a ON a.id = f.id
WHERE a.id IS NULL;

-- 2.2 Registros duplicados (fila idéntica)
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'phenotype', id, 'registro_duplicado', 'error',
       'Fila repetida ' || COUNT(*) || ' veces (' || measure_date || ')'
FROM phenotype_raw
GROUP BY id, measure_date, tank, weight_g, length_cm
HAVING COUNT(*) > 1;

-- 2.3 Peso fuera de rango biológico (20 - 3000 g)
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'phenotype', id, 'peso_fuera_de_rango', 'error',
       'Peso = ' || weight_g || ' g' || CASE WHEN weight_g < 5 THEN ' (¿anotado en kg?)' ELSE '' END
FROM phenotype_raw
WHERE weight_g < 20 OR weight_g > 3000;

-- 2.4 Talla fuera de rango biológico (5 - 60 cm)
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'phenotype', id, 'talla_fuera_de_rango', 'error',
       'Talla = ' || length_cm || ' cm' || CASE WHEN length_cm > 100 THEN ' (¿anotada en mm?)' ELSE '' END
FROM phenotype_raw
WHERE length_cm < 5 OR length_cm > 60;

-- 2.5 Factor de condición K = 100 * peso / talla^3 fuera de 1,0 - 2,6
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'phenotype', id, 'factor_k_anomalo', 'revisar',
       'K = ' || round(100 * weight_g / power(length_cm, 3), 2)
       || ' (peso ' || weight_g || ' g, talla ' || length_cm || ' cm)'
FROM phenotype_raw
WHERE weight_g BETWEEN 20 AND 3000 AND length_cm BETWEEN 5 AND 60
  AND 100 * weight_g / power(length_cm, 3) NOT BETWEEN 1.0 AND 2.6;

-- 2.6 Valor atípico en su grupo contemporáneo (tanque y generación): z robusto > 3,5
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
WITH r AS (
    SELECT f.*, a.generation
    FROM phenotype_raw f
    JOIN animal_u a ON a.id = f.id
    WHERE f.weight_g BETWEEN 20 AND 3000 AND f.length_cm BETWEEN 5 AND 60
), med AS (
    SELECT tank, generation,
           percentile_cont(0.5) WITHIN GROUP (ORDER BY weight_g) AS mediana
    FROM r GROUP BY tank, generation
), mad AS (
    SELECT r.tank, r.generation, m.mediana,
           percentile_cont(0.5) WITHIN GROUP (ORDER BY abs(r.weight_g - m.mediana)) AS mad
    FROM r JOIN med m ON m.tank = r.tank AND m.generation = r.generation
    GROUP BY r.tank, r.generation, m.mediana
)
SELECT 'phenotype', r.id, 'atipico_en_su_grupo', 'revisar',
       'Peso ' || r.weight_g || ' g; z robusto = '
       || round(((r.weight_g - m.mediana) / (1.4826 * m.mad))::numeric, 1) || ' en tanque ' || r.tank
FROM r
JOIN mad m ON m.tank = r.tank AND m.generation = r.generation
WHERE abs((r.weight_g - m.mediana) / (1.4826 * m.mad)) > 3.5;

-- 2.7 Medición anterior al nacimiento
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'phenotype', f.id, 'medicion_antes_de_nacer', 'error',
       'Medido el ' || f.measure_date || ', nacido el ' || a.birth_date
FROM phenotype_raw f
JOIN animal_u a ON a.id = f.id
WHERE f.measure_date < a.birth_date;

-- =============================================================================
-- 3. GENOTIPOS
-- =============================================================================
-- 3.1 SNPs con call rate < 90 %
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'genotype', snp, 'call_rate_bajo_snp', 'error',
       'Call rate = ' || round(100 * call_rate) || '%'
FROM resumen_snp WHERE call_rate < 0.90;

-- 3.2 SNPs monomórficos (MAF < 1 %)
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'genotype', snp, 'snp_monomorfico', 'info',
       'MAF = ' || round(LEAST(frec, 1 - frec), 3) || ' (no informativo)'
FROM resumen_snp WHERE LEAST(frec, 1 - frec) < 0.01;

-- 3.3 Animales con call rate < 90 % (solo SNPs válidos)
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'genotype', id, 'call_rate_bajo_animal', 'error',
       'Call rate = ' || round(100 * AVG((gt IS NOT NULL)::int)) || '%'
FROM genotype_raw
WHERE snp IN (SELECT snp FROM snps_ok)
GROUP BY id
HAVING AVG((gt IS NOT NULL)::int) < 0.90;

-- 3.4 Conflictos mendelianos: hijo y progenitor en homocigosis opuesta (0 frente a 2)
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
SELECT 'animal', p.id, 'conflicto_mendeliano', 'error',
       p.rol || ' ' || p.padre || ': '
       || SUM(CASE WHEN abs(h.gt - g.gt) = 2 THEN 1 ELSE 0 END)
       || ' conflictos en ' || COUNT(*) || ' SNPs'
FROM padres p
JOIN genotype_raw h ON h.id = p.id
JOIN genotype_raw g ON g.id = p.padre AND g.snp = h.snp
WHERE h.gt IS NOT NULL AND g.gt IS NOT NULL
  AND h.snp IN (SELECT snp FROM snps_ok)
GROUP BY p.id, p.rol, p.padre
HAVING SUM(CASE WHEN abs(h.gt - g.gt) = 2 THEN 1 ELSE 0 END) > 1;

-- 3.5 Muestras duplicadas o intercambiadas (>= 98 % de genotipos idénticos)
INSERT INTO incidencias (tabla, id, regla, severidad, detalle)
WITH g AS (
    SELECT id, snp, gt FROM genotype_raw
    WHERE gt IS NOT NULL AND snp IN (SELECT snp FROM snps_ok)
), pares AS (
    SELECT a.id AS id_a, b.id AS id_b, COUNT(*) AS n, AVG((a.gt = b.gt)::int) AS conc
    FROM g a
    JOIN g b ON a.snp = b.snp AND a.id < b.id
    GROUP BY a.id, b.id
)
SELECT 'genotype', id_a, 'muestra_duplicada', 'error',
       'Genotipo idéntico a ' || id_b || ' (' || round(100 * conc) || '%)'
FROM pares WHERE n >= 30 AND conc >= 0.98
UNION ALL
SELECT 'genotype', id_b, 'muestra_duplicada', 'error',
       'Genotipo idéntico a ' || id_a || ' (' || round(100 * conc) || '%)'
FROM pares WHERE n >= 30 AND conc >= 0.98;

-- =============================================================================
-- Resultado
-- =============================================================================
SELECT tabla, regla, severidad, COUNT(*) AS n
FROM incidencias
GROUP BY tabla, regla, severidad
ORDER BY n DESC, regla;
