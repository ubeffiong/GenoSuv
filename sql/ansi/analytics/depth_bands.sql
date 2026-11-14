-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: depth_bands  (Breadth at 10x: how much of each genome is covered deeply enough)
-- Serves catalog analytics: gen-depth-quality
-- Output columns: Segment, Breadth10xBand, NGenomes, ShareOfSegment

SELECT t.Segment, t.Breadth10xBand, SUM(t.NGenomes) AS NGenomes,
       ROUND(1.0E0 * SUM(t.NGenomes) / SUM(SUM(t.NGenomes)) OVER (PARTITION BY t.Segment), 6) AS ShareOfSegment
FROM GenomicDepthBands AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Segment, t.Breadth10xBand
ORDER BY t.Segment, t.Breadth10xBand;
