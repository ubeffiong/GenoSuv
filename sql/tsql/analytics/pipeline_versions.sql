-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: pipeline_versions  (Software and settings behind each run)
-- Serves catalog analytics: pipe-versions, qa-version-history
-- Output columns: RunId, Kind, Component, Version

SELECT t.RunId, t.Kind, t.Component, t.Version
FROM genomics.GenomicPipelineVersions AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
ORDER BY t.RunId, t.Kind, t.Component;
