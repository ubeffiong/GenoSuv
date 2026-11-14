-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: metadata_completeness  (How complete are the clinical and epidemiological fields of the sequenced samples?)
-- Serves catalog analytics: sormas-field-coverage, gen-metadata-completeness, dq-completeness-trend
-- Output columns: Field, NRecords, ShareFilled, BelowTarget

SELECT t.Field, SUM(t.NRecords) AS NRecords,
       ROUND(1.0E0 * SUM(t.NRecords * t.ShareFilled) / SUM(t.NRecords), 6) AS ShareFilled,
       CASE WHEN 1.0E0 * SUM(t.NRecords * t.ShareFilled) / SUM(t.NRecords) < 0.8 THEN 1 ELSE 0 END AS BelowTarget
FROM genomics.GenomicMetadataCompleteness AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Field
ORDER BY t.Field;
