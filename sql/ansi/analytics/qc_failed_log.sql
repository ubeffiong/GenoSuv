-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: qc_failed_log  (Failed genomes by month and lineage (restricted))
-- Serves catalog analytics: qc-failed-log
-- Output columns: CollectionMonth, Lineage, NFailed

SELECT g.CollectionMonth, COALESCE(g.Lineage, 'none') AS Lineage, COUNT(*) AS NFailed
FROM GenomicCaseResults AS g
WHERE g.IsCurrent = 1 AND g.IsDeleted = 0 AND g.GenomeStatus = 'FAIL'
GROUP BY g.CollectionMonth, COALESCE(g.Lineage, 'none')
ORDER BY g.CollectionMonth, Lineage;
