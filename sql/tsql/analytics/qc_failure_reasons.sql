-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: qc_failure_reasons  (Why samples did not give a genome)
-- Serves catalog analytics: qc-failure-reasons
-- Output columns: Reason, NSamples, Share

SELECT t.Reason, SUM(t.NSamples) AS NSamples,
       ROUND(1.0E0 * SUM(t.NSamples) / SUM(SUM(t.NSamples)) OVER (), 6) AS Share
FROM genomics.GenomicQcFailureReasons AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Reason
ORDER BY NSamples DESC, t.Reason;
