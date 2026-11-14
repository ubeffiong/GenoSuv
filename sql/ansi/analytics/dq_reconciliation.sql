-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: dq_reconciliation  (Reconciliation: do the tables agree with each other?)
-- Serves catalog analytics: dq-reconciliation
-- Output columns: CheckKind, Detail, Value

SELECT 'failed_check' AS CheckKind, q.CheckId AS Detail, 1 AS Value
FROM GenomicDataQualityChecks AS q
WHERE q.IsCurrent = 1 AND q.IsDeleted = 0 AND q.Result = 'fail'
UNION ALL
SELECT 'month_difference', l.Period, l.NLineage - s.NSeq
FROM (SELECT t.Period, SUM(t.NGenomes) AS NLineage
      FROM GenomicLineageByPeriod AS t WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 GROUP BY t.Period) AS l
JOIN (SELECT t.Period, SUM(t.NSequenced) AS NSeq
      FROM GenomicSequencingByPeriodPlace AS t WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 GROUP BY t.Period) AS s ON s.Period = l.Period
WHERE l.NLineage <> s.NSeq
ORDER BY 1, 2;
