-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: cluster_sizes  (Cluster sizes (no membership))
-- Serves catalog analytics: tx-clusters
-- Output columns: Segment, SizeBand, NGenomes, NClusters, ShareOfGenomes

SELECT t.Segment, t.SizeBand, SUM(t.NGenomes) AS NGenomes, SUM(t.NClusters) AS NClusters,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Segment), 6) AS ShareOfGenomes
FROM GenomicClusterSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Segment, t.SizeBand
ORDER BY t.Segment, t.SizeBand;
