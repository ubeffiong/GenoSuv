-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: lineage_by_month  (Lineage composition by collection month)
-- Serves catalog analytics: spread-cases-lineage, turnover-frequency
-- Output columns: Period, Label, NGenomes, PeriodTotal, Share

WITH x AS (
    SELECT t.Period, t.Label, SUM(t.NGenomes) AS NGenomes
    FROM GenomicLineageByPeriod AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Period, t.Label
)
SELECT x.Period, x.Label, x.NGenomes,
       SUM(x.NGenomes) OVER (PARTITION BY x.Period) AS PeriodTotal,
       ROUND(1.0E0 * x.NGenomes / SUM(x.NGenomes) OVER (PARTITION BY x.Period), 6) AS Share
FROM x
ORDER BY x.Period, x.Label;
