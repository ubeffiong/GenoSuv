-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: negatives_summary  (PCR-negative cohort: what sequencing found)
-- Serves catalog analytics: own-negatives
-- Output columns: Call, NSamples, ControlPresent

SELECT t.Call, SUM(t.NSamples) AS NSamples, MAX(CAST(t.ControlPresent AS INT)) AS ControlPresent
FROM GenomicNegativesAuditSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Call
ORDER BY t.Call;
