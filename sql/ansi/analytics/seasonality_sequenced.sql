-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: seasonality_sequenced  (Sequenced samples in the assumed high-transmission season versus the rest)
-- Serves catalog analytics: season-sequenced-by-month
-- Output columns: SeasonFlag, NMonths, NSequenced, MeanPerMonth

WITH m AS (
    SELECT t.Period, SUM(t.NSequenced) AS NSequenced
    FROM GenomicSequencingByPeriodPlace AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Period
),
s AS (
    SELECT d.Month, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM GenomicDimDate AS d
    WHERE d.IsCurrent = 1 AND d.IsDeleted = 0
    GROUP BY d.Month
)
SELECT s.SeasonFlag, COUNT(*) AS NMonths, SUM(m.NSequenced) AS NSequenced,
       ROUND(1.0E0 * SUM(m.NSequenced) / COUNT(*), 6) AS MeanPerMonth
FROM m JOIN s ON s.Month = m.Period
GROUP BY s.SeasonFlag
ORDER BY s.SeasonFlag;
