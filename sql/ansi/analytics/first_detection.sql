-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: first_detection  (First month each lineage was sequenced, by place)
-- Serves catalog analytics: gen-first-detection
-- Output columns: Place, Label, FirstPeriod

SELECT t.Place, t.Label, MIN(t.Period) AS FirstPeriod
FROM GenomicLineageByPeriod AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.Pooled = 0 AND t.NGenomes > 0
GROUP BY t.Place, t.Label
ORDER BY t.Place, t.Label;
