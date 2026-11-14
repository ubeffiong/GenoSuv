-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: depth_bands  (Breadth at 10x: how much of each genome is covered deeply enough)
-- Serves catalog analytics: gen-depth-quality
-- Output columns: Segment, Breadth10xBand, NGenomes, ShareOfSegment

SELECT t.Segment, t.Breadth10xBand, SUM(t.NGenomes) AS NGenomes,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Segment), 6) AS ShareOfSegment
FROM genomics.GenomicDepthBands AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Segment, t.Breadth10xBand
ORDER BY t.Segment, t.Breadth10xBand;
