-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: sormas_field_map  (Which SORMAS fields each analytic uses)
-- Serves catalog analytics: sormas-schema-map
-- Output columns: AnalyticId, Status, SormasFields

SELECT t.AnalyticId, t.Status, t.SormasFields
FROM GenomicCatalog AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.SormasFields IS NOT NULL
  AND t.CatalogVersion = (SELECT MAX(x.CatalogVersion) FROM GenomicCatalog AS x WHERE x.IsCurrent = 1 AND x.IsDeleted = 0)
ORDER BY t.AnalyticId;
