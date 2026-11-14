-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: first_detection  (First month each lineage was sequenced, by place)
-- Serves catalog analytics: gen-first-detection
-- Output columns: Place, Label, FirstPeriod

SELECT t.Place, t.Label, MIN(t.Period) AS FirstPeriod
FROM genomics.GenomicLineageByPeriod AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.Pooled = 0 AND t.NGenomes > 0
GROUP BY t.Place, t.Label
ORDER BY t.Place, t.Label;
