-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: catalog_status  (How much of the analytics catalog each status covers, by catalog version)
-- Serves catalog analytics: dec-coverage, dec-gap-closure
-- Output columns: CatalogVersion, Status, NAnalytics

SELECT t.CatalogVersion, t.Status, COUNT(*) AS NAnalytics
FROM GenomicCatalog AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.CatalogVersion, t.Status
ORDER BY t.CatalogVersion, t.Status;
