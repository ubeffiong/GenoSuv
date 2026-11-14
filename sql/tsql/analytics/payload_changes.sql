-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: payload_changes  (What changed since the previous payload of each run)
-- Serves catalog analytics: dec-changes
-- Output columns: RunId, TableName, PrevRows, NRows, Delta

WITH c AS (
    SELECT l.RunId, l.PayloadId, l.GeneratedAt, k.TableName, k.NRows,
           LAG(k.NRows) OVER (PARTITION BY l.RunId, k.TableName ORDER BY l.GeneratedAt) AS PrevRows,
           ROW_NUMBER() OVER (PARTITION BY l.RunId, k.TableName ORDER BY l.GeneratedAt DESC) AS rn
    FROM genomics.IngestLog AS l
    JOIN genomics.IngestTableCounts AS k ON k.PayloadId = l.PayloadId
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
)
SELECT c.RunId, c.TableName, c.PrevRows, c.NRows, c.NRows - c.PrevRows AS Delta
FROM c
WHERE c.rn = 1 AND c.PrevRows IS NOT NULL
ORDER BY c.RunId, c.TableName;
