-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: provenance_footer  (The provenance line for every published chart)
-- Serves catalog analytics: gov-payload-provenance
-- Output columns: RunId, FooterText

WITH newest AS (
    SELECT l.*, ROW_NUMBER() OVER (PARTITION BY l.RunId ORDER BY l.GeneratedAt DESC) AS rn
    FROM IngestLog AS l
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
)
SELECT n.RunId,
       ('GenoSuv payload ' || n.PayloadId || ' (schema ' || n.SchemaVersion || '; settings ' || substr(n.ParamsHash, 1, 12) || ')') AS FooterText
FROM newest AS n
WHERE n.rn = 1
ORDER BY n.RunId;
