-- =============================================================================
-- 01_crear_tablas.sql  (PostgreSQL)
-- Crea el esquema "dorada" con las tablas en bruto tal como llegan de granja
-- y laboratorio. No llevan claves primarias a propósito: los datos en bruto
-- pueden traer duplicados y queremos poder detectarlos, no que la carga falle.
-- =============================================================================
DROP SCHEMA IF EXISTS dorada CASCADE;
CREATE SCHEMA dorada;
SET search_path TO dorada;

-- Pedigree: un animal por fila con su padre (sire) y su madre (dam)
CREATE TABLE animal_raw (
    id          TEXT,
    sire        TEXT,      -- texto: puede venir '', '0', 'NA', '?', 'desconocido'
    dam         TEXT,
    sex         TEXT,      -- 'M' / 'F'
    birth_date  DATE,
    generation  INTEGER,
    batch       TEXT       -- lote de puesta
);

-- Fenotipos: una medición por fila
CREATE TABLE phenotype_raw (
    id            TEXT,
    measure_date  DATE,
    tank          TEXT,
    weight_g      NUMERIC,
    length_cm     NUMERIC
);

-- Genotipos en formato largo: 0, 1 o 2 copias del alelo alternativo; NULL = fallo
CREATE TABLE genotype_raw (
    id   TEXT,
    snp  TEXT,
    gt   SMALLINT
);

-- Registro de incidencias que rellenan las validaciones
CREATE TABLE incidencias (
    tabla      TEXT,
    id         TEXT,
    regla      TEXT,
    severidad  TEXT,
    detalle    TEXT,
    creada_en  TIMESTAMP DEFAULT now()
);
