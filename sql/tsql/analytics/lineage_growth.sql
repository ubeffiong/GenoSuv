-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: lineage_growth  (Is a lineage growing or shrinking among sequenced genomes?)
-- Serves catalog analytics: turnover-growth
-- Output columns: Label, GrowthRatePerYear, Lo95, Hi95, NGenomes, Reading

SELECT t.Label, t.GrowthRatePerYear, t.Lo95, t.Hi95, t.NGenomes,
       CASE WHEN t.Lo95 > 0 THEN 'interval above zero'
            WHEN t.Hi95 < 0 THEN 'interval below zero'
            ELSE 'interval includes zero' END AS Reading
FROM genomics.GenomicGrowthRates AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NGenomes >= t.MinN
ORDER BY t.Label;
