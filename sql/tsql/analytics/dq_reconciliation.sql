-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: dq_reconciliation  (Reconciliation: do the tables agree with each other?)
-- Serves catalog analytics: dq-reconciliation
-- Output columns: CheckKind, Detail, Value

SELECT 'failed_check' AS CheckKind, q.CheckId AS Detail, 1 AS Value
FROM genomics.GenomicDataQualityChecks AS q
WHERE q.IsCurrent = 1 AND q.IsDeleted = 0 AND q.Result = 'fail'
UNION ALL
SELECT 'month_difference', l.Period, l.NLineage - s.NSeq
FROM (SELECT t.Period, SUM(t.NGenomes) AS NLineage
      FROM genomics.GenomicLineageByPeriod AS t WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 GROUP BY t.Period) AS l
JOIN (SELECT t.Period, SUM(t.NSequenced) AS NSeq
      FROM genomics.GenomicSequencingByPeriodPlace AS t WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 GROUP BY t.Period) AS s ON s.Period = l.Period
WHERE l.NLineage <> s.NSeq
ORDER BY 1, 2;
