-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: catalog_status  (How much of the analytics catalog each status covers, by catalog version)
-- Serves catalog analytics: dec-coverage, dec-gap-closure
-- Output columns: CatalogVersion, Status, NAnalytics

SELECT t.CatalogVersion, t.Status, COUNT(*) AS NAnalytics
FROM genomics.GenomicCatalog AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.CatalogVersion, t.Status
ORDER BY t.CatalogVersion, t.Status;
