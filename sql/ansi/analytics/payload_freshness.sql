-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: payload_freshness  (Is each run's data up to date?)
-- Serves catalog analytics: payload-freshness
-- Output columns: RunId, LastGeneratedAt, DaysSince, Late

WITH p AS (SELECT '2026-05-15' AS AsOf),
newest AS (
    SELECT l.RunId, MAX(l.GeneratedAt) AS LastGeneratedAt
    FROM IngestLog AS l
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
    GROUP BY l.RunId
)
SELECT n.RunId, n.LastGeneratedAt,
       CAST(ROUND(julianday(p.AsOf) - julianday(n.LastGeneratedAt)) AS INTEGER) AS DaysSince,
       CASE WHEN CAST(ROUND(julianday(p.AsOf) - julianday(n.LastGeneratedAt)) AS INTEGER) > 35 THEN 1 ELSE 0 END AS Late
FROM newest AS n CROSS JOIN p
ORDER BY n.RunId;
