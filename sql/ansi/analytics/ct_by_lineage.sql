-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: ct_by_lineage  (Ct (viral load proxy) by lineage)
-- Serves catalog analytics: gen-ct-by-lineage
-- Output columns: Target, Label, CtBand, NGenomes, ShareOfLabel

SELECT t.Target, t.Label, t.CtBand, SUM(t.NGenomes) AS NGenomes,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Target, t.Label), 6) AS ShareOfLabel
FROM GenomicCtBandByLineage AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Target, t.Label, t.CtBand
ORDER BY t.Target, t.Label, t.CtBand;
