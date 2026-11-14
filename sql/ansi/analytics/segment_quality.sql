-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: segment_quality  (Genome quality by segment (S and L are never collapsed))
-- Serves catalog analytics: qc-gates, own-segment-quality
-- Output columns: Segment, NGenomes, NPass, NPartial, NFail, PassShare, PassLo, PassHi

SELECT t.Segment, SUM(t.NGenomes) AS NGenomes, SUM(t.NPass) AS NPass, SUM(t.NPartial) AS NPartial, SUM(t.NFail) AS NFail,
       ROUND(1.0E0 * SUM(t.NPass) / SUM(t.NGenomes), 6) AS PassShare,
       ROUND((CASE WHEN (SUM(t.NGenomes)) > 0 THEN (((1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes))) + 3.8416E0 / (2.0E0 * (SUM(t.NGenomes)))) - 1.96E0 * SQRT((1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes))) * (1 - (1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes)))) / (SUM(t.NGenomes)) + 3.8416E0 / (4.0E0 * (SUM(t.NGenomes)) * (SUM(t.NGenomes))))) / (1 + 3.8416E0 / (SUM(t.NGenomes))) END), 6) AS PassLo,
       ROUND((CASE WHEN (SUM(t.NGenomes)) > 0 THEN (((1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes))) + 3.8416E0 / (2.0E0 * (SUM(t.NGenomes)))) + 1.96E0 * SQRT((1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes))) * (1 - (1.0E0 * (SUM(t.NPass)) / (SUM(t.NGenomes)))) / (SUM(t.NGenomes)) + 3.8416E0 / (4.0E0 * (SUM(t.NGenomes)) * (SUM(t.NGenomes))))) / (1 + 3.8416E0 / (SUM(t.NGenomes))) END), 6) AS PassHi
FROM GenomicSegmentSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Segment
ORDER BY t.Segment;
