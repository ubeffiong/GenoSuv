-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: seasonality_lineage  (Lineage mix in the assumed season versus the rest)
-- Serves catalog analytics: season-lineage
-- Output columns: SeasonFlag, Label, NGenomes, ShareInSeason

WITH s AS (
    SELECT d.Month, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM genomics.GenomicDimDate AS d
    WHERE d.IsCurrent = 1 AND d.IsDeleted = 0
    GROUP BY d.Month
),
x AS (
    SELECT s.SeasonFlag, t.Label, SUM(t.NGenomes) AS NGenomes
    FROM genomics.GenomicLineageByPeriod AS t
    JOIN s ON s.Month = t.Period
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY s.SeasonFlag, t.Label
)
SELECT x.SeasonFlag, x.Label, x.NGenomes,
       ROUND(1.0E0 * x.NGenomes / SUM(x.NGenomes) OVER (PARTITION BY x.SeasonFlag), 6) AS ShareInSeason
FROM x
ORDER BY x.SeasonFlag, x.Label;
