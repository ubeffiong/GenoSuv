-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: negatives_summary  (PCR-negative cohort: what sequencing found)
-- Serves catalog analytics: own-negatives
-- Output columns: Call, NSamples, ControlPresent

SELECT t.Call, SUM(t.NSamples) AS NSamples, MAX(CAST(t.ControlPresent AS INT)) AS ControlPresent
FROM genomics.GenomicNegativesAuditSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Call
ORDER BY t.Call;
