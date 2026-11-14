-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: seasonality_lineage  (Lineage mix in the assumed season versus the rest)
-- Serves catalog analytics: season-lineage
-- Output columns: SeasonFlag, Label, NGenomes, ShareInSeason

WITH s AS (
    SELECT d.Month, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM GenomicDimDate AS d
    WHERE d.IsCurrent = 1 AND d.IsDeleted = 0
    GROUP BY d.Month
),
x AS (
    SELECT s.SeasonFlag, t.Label, SUM(t.NGenomes) AS NGenomes
    FROM GenomicLineageByPeriod AS t
    JOIN s ON s.Month = t.Period
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY s.SeasonFlag, t.Label
)
SELECT x.SeasonFlag, x.Label, x.NGenomes,
       ROUND(1.0E0 * x.NGenomes / SUM(x.NGenomes) OVER (PARTITION BY x.SeasonFlag), 6) AS ShareInSeason
FROM x
ORDER BY x.SeasonFlag, x.Label;
