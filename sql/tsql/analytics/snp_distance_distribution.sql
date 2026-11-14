-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: snp_distance_distribution  (Pairwise SNP distance distribution)
-- Serves catalog analytics: tx-snp-distribution
-- Output columns: Segment, Scope, BinLabel, NPairs, ShareOfScope

WITH b AS (
    SELECT t.Segment, t.Scope, t.BinLabel, MIN(t.BinLow) AS BinLow, SUM(t.NPairs) AS NPairs
    FROM genomics.GenomicSnpDistanceDistribution AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Segment, t.Scope, t.BinLabel
)
SELECT b.Segment, b.Scope, b.BinLabel, b.NPairs,
       ROUND(1.0E0 * b.NPairs / SUM(b.NPairs) OVER (PARTITION BY b.Segment, b.Scope), 6) AS ShareOfScope
FROM b
ORDER BY b.Segment, b.Scope, b.BinLow;
