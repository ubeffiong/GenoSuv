-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: payload_changes  (What changed since the previous payload of each run)
-- Serves catalog analytics: dec-changes
-- Output columns: RunId, TableName, PrevRows, NRows, Delta

WITH c AS (
    SELECT l.RunId, l.PayloadId, l.GeneratedAt, k.TableName, k.NRows,
           LAG(k.NRows) OVER (PARTITION BY l.RunId, k.TableName ORDER BY l.GeneratedAt) AS PrevRows,
           ROW_NUMBER() OVER (PARTITION BY l.RunId, k.TableName ORDER BY l.GeneratedAt DESC) AS rn
    FROM IngestLog AS l
    JOIN IngestTableCounts AS k ON k.PayloadId = l.PayloadId
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
)
SELECT c.RunId, c.TableName, c.PrevRows, c.NRows, c.NRows - c.PrevRows AS Delta
FROM c
WHERE c.rn = 1 AND c.PrevRows IS NOT NULL
ORDER BY c.RunId, c.TableName;
