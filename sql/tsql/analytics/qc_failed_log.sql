-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: qc_failed_log  (Failed genomes by month and lineage (restricted))
-- Serves catalog analytics: qc-failed-log
-- Output columns: CollectionMonth, Lineage, NFailed

SELECT g.CollectionMonth, COALESCE(g.Lineage, 'none') AS Lineage, COUNT(*) AS NFailed
FROM genomics_restricted.GenomicCaseResults AS g
WHERE g.IsCurrent = 1 AND g.IsDeleted = 0 AND g.GenomeStatus = 'FAIL'
GROUP BY g.CollectionMonth, COALESCE(g.Lineage, 'none')
ORDER BY g.CollectionMonth, Lineage;
