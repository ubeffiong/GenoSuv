-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: lineage_by_month  (Lineage composition by collection month)
-- Serves catalog analytics: spread-cases-lineage, turnover-frequency
-- Output columns: Period, Label, NGenomes, PeriodTotal, Share

WITH x AS (
    SELECT t.Period, t.Label, SUM(t.NGenomes) AS NGenomes
    FROM genomics.GenomicLineageByPeriod AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Period, t.Label
)
SELECT x.Period, x.Label, x.NGenomes,
       SUM(x.NGenomes) OVER (PARTITION BY x.Period) AS PeriodTotal,
       ROUND(1.0E0 * x.NGenomes / SUM(x.NGenomes) OVER (PARTITION BY x.Period), 6) AS Share
FROM x
ORDER BY x.Period, x.Label;
