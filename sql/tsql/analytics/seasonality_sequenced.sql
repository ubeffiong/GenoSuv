-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: seasonality_sequenced  (Sequenced samples in the assumed high-transmission season versus the rest)
-- Serves catalog analytics: season-sequenced-by-month
-- Output columns: SeasonFlag, NMonths, NSequenced, MeanPerMonth

WITH m AS (
    SELECT t.Period, SUM(t.NSequenced) AS NSequenced
    FROM genomics.GenomicSequencingByPeriodPlace AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Period
),
s AS (
    SELECT d.Month, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM genomics.GenomicDimDate AS d
    WHERE d.IsCurrent = 1 AND d.IsDeleted = 0
    GROUP BY d.Month
)
SELECT s.SeasonFlag, COUNT(*) AS NMonths, SUM(m.NSequenced) AS NSequenced,
       ROUND(1.0E0 * SUM(m.NSequenced) / COUNT(*), 6) AS MeanPerMonth
FROM m JOIN s ON s.Month = m.Period
GROUP BY s.SeasonFlag
ORDER BY s.SeasonFlag;
