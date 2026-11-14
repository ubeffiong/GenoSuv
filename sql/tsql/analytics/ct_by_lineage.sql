-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: ct_by_lineage  (Ct (viral load proxy) by lineage)
-- Serves catalog analytics: gen-ct-by-lineage
-- Output columns: Target, Label, CtBand, NGenomes, ShareOfLabel

SELECT t.Target, t.Label, t.CtBand, SUM(t.NGenomes) AS NGenomes,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Target, t.Label), 6) AS ShareOfLabel
FROM genomics.GenomicCtBandByLineage AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Target, t.Label, t.CtBand
ORDER BY t.Target, t.Label, t.CtBand;
