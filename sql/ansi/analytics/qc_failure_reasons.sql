-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: qc_failure_reasons  (Why samples did not give a genome)
-- Serves catalog analytics: qc-failure-reasons
-- Output columns: Reason, NSamples, Share

SELECT t.Reason, SUM(t.NSamples) AS NSamples,
       ROUND(1.0E0 * SUM(t.NSamples) / SUM(SUM(t.NSamples)) OVER (), 6) AS Share
FROM GenomicQcFailureReasons AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Reason
ORDER BY NSamples DESC, t.Reason;
