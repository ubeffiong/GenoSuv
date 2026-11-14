-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: lineage_growth  (Is a lineage growing or shrinking among sequenced genomes?)
-- Serves catalog analytics: turnover-growth
-- Output columns: Label, GrowthRatePerYear, Lo95, Hi95, NGenomes, Reading

SELECT t.Label, t.GrowthRatePerYear, t.Lo95, t.Hi95, t.NGenomes,
       CASE WHEN t.Lo95 > 0 THEN 'interval above zero'
            WHEN t.Hi95 < 0 THEN 'interval below zero'
            ELSE 'interval includes zero' END AS Reading
FROM GenomicGrowthRates AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NGenomes >= t.MinN
ORDER BY t.Label;
