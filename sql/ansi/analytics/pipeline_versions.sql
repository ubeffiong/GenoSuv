-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: pipeline_versions  (Software and settings behind each run)
-- Serves catalog analytics: pipe-versions, qa-version-history
-- Output columns: RunId, Kind, Component, Version

SELECT t.RunId, t.Kind, t.Component, t.Version
FROM GenomicPipelineVersions AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
ORDER BY t.RunId, t.Kind, t.Component;
