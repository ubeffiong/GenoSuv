-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: snp_distance_distribution  (Pairwise SNP distance distribution)
-- Serves catalog analytics: tx-snp-distribution
-- Output columns: Segment, Scope, BinLabel, NPairs, ShareOfScope

WITH b AS (
    SELECT t.Segment, t.Scope, t.BinLabel, MIN(t.BinLow) AS BinLow, SUM(t.NPairs) AS NPairs
    FROM GenomicSnpDistanceDistribution AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Segment, t.Scope, t.BinLabel
)
SELECT b.Segment, b.Scope, b.BinLabel, b.NPairs,
       ROUND(1.0E0 * b.NPairs / SUM(b.NPairs) OVER (PARTITION BY b.Segment, b.Scope), 6) AS ShareOfScope
FROM b
ORDER BY b.Segment, b.Scope, b.BinLow;
