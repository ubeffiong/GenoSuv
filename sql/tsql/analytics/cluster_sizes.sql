-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: cluster_sizes  (Cluster sizes (no membership))
-- Serves catalog analytics: tx-clusters
-- Output columns: Segment, SizeBand, NGenomes, NClusters, ShareOfGenomes

SELECT t.Segment, t.SizeBand, SUM(t.NGenomes) AS NGenomes, SUM(t.NClusters) AS NClusters,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Segment), 6) AS ShareOfGenomes
FROM genomics.GenomicClusterSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Segment, t.SizeBand
ORDER BY t.Segment, t.SizeBand;
