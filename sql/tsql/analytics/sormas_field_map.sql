-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: sormas_field_map  (Which SORMAS fields each analytic uses)
-- Serves catalog analytics: sormas-schema-map
-- Output columns: AnalyticId, Status, SormasFields

SELECT t.AnalyticId, t.Status, t.SormasFields
FROM genomics.GenomicCatalog AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.SormasFields IS NOT NULL
  AND t.CatalogVersion = (SELECT MAX(x.CatalogVersion) FROM genomics.GenomicCatalog AS x WHERE x.IsCurrent = 1 AND x.IsDeleted = 0)
ORDER BY t.AnalyticId;
