-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: funnel_by_month  (Sample funnel by month: received, sequenced, passing QC, lineage assigned)
-- Serves catalog analytics: pipe-funnel, life-throughput, lab-sequencing-capacity
-- Output columns: Period, NReceived, NSequenced, NGenomePass, NLineage, SequencedShare, PassShare

SELECT t.Period,
       SUM(CASE WHEN t.Stage = 'received'         THEN t.NSamples END) AS NReceived,
       SUM(CASE WHEN t.Stage = 'sequenced'        THEN t.NSamples END) AS NSequenced,
       SUM(CASE WHEN t.Stage = 'genome_pass'      THEN t.NSamples END) AS NGenomePass,
       SUM(CASE WHEN t.Stage = 'lineage_assigned' THEN t.NSamples END) AS NLineage,
       ROUND(1.0E0 * SUM(CASE WHEN t.Stage = 'sequenced' THEN t.NSamples END) / NULLIF(SUM(CASE WHEN t.Stage = 'received' THEN t.NSamples END), 0), 6) AS SequencedShare,
       ROUND(1.0E0 * SUM(CASE WHEN t.Stage = 'genome_pass' THEN t.NSamples END) / NULLIF(SUM(CASE WHEN t.Stage = 'sequenced' THEN t.NSamples END), 0), 6) AS PassShare
FROM GenomicSampleFunnel AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.Period
ORDER BY t.Period;
