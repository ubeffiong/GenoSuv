-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: metadata_completeness  (How complete are the clinical and epidemiological fields of the sequenced samples?)
-- Serves catalog analytics: sormas-field-coverage, gen-metadata-completeness, dq-completeness-trend
-- Output columns: Field, NRecords, ShareFilled, BelowTarget

SELECT t.Field, SUM(t.NRecords) AS NRecords,
       ROUND(1.0E0 * SUM(t.NRecords * t.ShareFilled) / SUM(t.NRecords), 6) AS ShareFilled,
       CASE WHEN 1.0E0 * SUM(t.NRecords * t.ShareFilled) / SUM(t.NRecords) < 0.8 THEN 1 ELSE 0 END AS BelowTarget
FROM GenomicMetadataCompleteness AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.Field
ORDER BY t.Field;
