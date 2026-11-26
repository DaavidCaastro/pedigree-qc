-- =============================================================================
-- 04_indicadores.sql  (PostgreSQL)
-- Consultas de informe para el equipo de genética. Ejecutar después de
-- 03_validaciones.sql. Cada bloque se puede lanzar por separado (Ctrl+Enter).
-- =============================================================================
SET search_path TO dorada;

-- 1. Indicadores generales -----------------------------------------------------
SELECT 'Animales (IDs únicos)'                    AS indicador, COUNT(DISTINCT id)::text AS valor FROM animal_raw
UNION ALL
SELECT 'Con ambos progenitores conocidos (%)',
       round(100.0 * AVG((sire IS NOT NULL AND dam IS NOT NULL)::int), 1)::text FROM animal_u
UNION ALL
SELECT 'Animales con incidencia de pedigree',
       COUNT(DISTINCT id)::text FROM incidencias WHERE tabla = 'animal' AND severidad <> 'info'
UNION ALL
SELECT 'Fenotipos (filas)', COUNT(*)::text FROM phenotype_raw
UNION ALL
SELECT 'Animales genotipados', COUNT(DISTINCT id)::text FROM genotype_raw
UNION ALL
SELECT 'SNPs válidos', COUNT(*)::text FROM snps_ok
UNION ALL
SELECT 'Incidencias (error / revisar / info)',
       COUNT(*) FILTER (WHERE severidad = 'error') || ' / ' ||
       COUNT(*) FILTER (WHERE severidad = 'revisar') || ' / ' ||
       COUNT(*) FILTER (WHERE severidad = 'info') FROM incidencias;

-- 2. Animales por generación y lote --------------------------------------------
SELECT generation, batch, COUNT(*) AS animales,
       COUNT(*) FILTER (WHERE sex = 'M') AS machos,
       COUNT(*) FILTER (WHERE sex = 'F') AS hembras
FROM animal_u
GROUP BY generation, batch
ORDER BY generation;

-- 3. Para cada hijo con conflicto mendeliano: el progenitor candidato más compatible
--    (asignación de parentesco por exclusión: el que tiene menos conflictos)
WITH conflictivos AS (
    SELECT DISTINCT i.id, split_part(i.detalle, ' ', 1) AS rol, a.generation
    FROM incidencias i
    JOIN animal_u a ON a.id = i.id
    WHERE i.regla = 'conflicto_mendeliano' AND a.generation > 0
), candidatos AS (
    SELECT c.id, c.rol, cand.id AS candidato,
           SUM(CASE WHEN abs(h.gt - g.gt) = 2 THEN 1 ELSE 0 END) AS conflictos,
           COUNT(*) AS snps
    FROM conflictivos c
    JOIN animal_u cand ON cand.generation = c.generation - 1
                      AND cand.sex = CASE WHEN c.rol = 'sire' THEN 'M' ELSE 'F' END
    JOIN genotype_raw h ON h.id = c.id
    JOIN genotype_raw g ON g.id = cand.id AND g.snp = h.snp
    WHERE h.gt IS NOT NULL AND g.gt IS NOT NULL AND h.snp IN (SELECT snp FROM snps_ok)
    GROUP BY c.id, c.rol, cand.id
)
SELECT DISTINCT ON (id, rol) id AS hijo, rol, candidato AS mejor_candidato, conflictos, snps
FROM candidatos
ORDER BY id, rol, conflictos;

-- 4. Peso medio por familia (solo datos limpios) --------------------------------
WITH excluidos AS (
    SELECT id FROM incidencias WHERE regla <> 'codigo_desconocido_no_estandar'
)
SELECT a.sire, a.dam, COUNT(*) AS hijos,
       round(AVG(f.weight_g), 1) AS peso_medio_g,
       round(stddev(f.weight_g), 1) AS desv_tipica_g
FROM animal_u a
JOIN phenotype_raw f ON f.id = a.id
WHERE a.generation = 2
  AND a.id NOT IN (SELECT id FROM excluidos)
GROUP BY a.sire, a.dam
HAVING COUNT(*) >= 3
ORDER BY peso_medio_g DESC
LIMIT 10;

-- 5. Heredabilidad del peso: regresión hijo sobre padre medio, antes y después de limpiar
--    (pesos corregidos por tanque y generación)
WITH excluidos AS (
    SELECT id FROM incidencias WHERE regla <> 'codigo_desconocido_no_estandar'
), fen AS (
    SELECT f.id, f.weight_g, f.tank, a.generation,
           f.id IN (SELECT id FROM excluidos) AS excluido
    FROM phenotype_raw f
    LEFT JOIN animal_u a ON a.id = f.id
), ajustado AS (
    SELECT id, excluido,
           AVG(w_sucio) AS w_sucio
    FROM (SELECT id, excluido,
                 weight_g - AVG(weight_g) OVER (PARTITION BY tank, generation) AS w_sucio
          FROM fen) s
    GROUP BY id, excluido
), ajustado_limpio AS (
    SELECT id, AVG(w) AS w
    FROM (SELECT DISTINCT ON (id) id,
                 weight_g - AVG(weight_g) OVER (PARTITION BY tank, generation) AS w
          FROM fen WHERE NOT excluido) s
    GROUP BY id
), trios_sucio AS (
    SELECT h.w_sucio AS hijo, (s.w_sucio + d.w_sucio) / 2 AS padre_medio
    FROM animal_u a
    JOIN ajustado h ON h.id = a.id
    JOIN ajustado s ON s.id = a.sire
    JOIN ajustado d ON d.id = a.dam
), trios_limpio AS (
    SELECT h.w AS hijo, (s.w + d.w) / 2 AS padre_medio
    FROM animal_u a
    JOIN ajustado_limpio h ON h.id = a.id
    JOIN ajustado_limpio s ON s.id = a.sire
    JOIN ajustado_limpio d ON d.id = a.dam
    WHERE a.id NOT IN (SELECT id FROM excluidos)
)
SELECT 'Sin limpiar' AS datos, round(regr_slope(hijo, padre_medio)::numeric, 2) AS h2, COUNT(*) AS n_hijos FROM trios_sucio
UNION ALL
SELECT 'Limpios', round(regr_slope(hijo, padre_medio)::numeric, 2), COUNT(*) FROM trios_limpio;
