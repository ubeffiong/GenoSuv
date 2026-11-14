-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: provenance_footer  (The provenance line for every published chart)
-- Serves catalog analytics: gov-payload-provenance
-- Output columns: RunId, FooterText

WITH newest AS (
    SELECT l.*, ROW_NUMBER() OVER (PARTITION BY l.RunId ORDER BY l.GeneratedAt DESC) AS rn
    FROM genomics.IngestLog AS l
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
)
SELECT n.RunId,
       CONCAT('GenoSuv payload ', n.PayloadId, ' (schema ', n.SchemaVersion, '; settings ', LEFT(n.ParamsHash, 12), ')') AS FooterText
FROM newest AS n
WHERE n.rn = 1
ORDER BY n.RunId;
