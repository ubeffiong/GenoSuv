-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: payload_freshness  (Is each run's data up to date?)
-- Serves catalog analytics: payload-freshness
-- Output columns: RunId, LastGeneratedAt, DaysSince, Late

WITH p AS (SELECT '2026-05-15' AS AsOf),
newest AS (
    SELECT l.RunId, MAX(l.GeneratedAt) AS LastGeneratedAt
    FROM genomics.IngestLog AS l
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
    GROUP BY l.RunId
)
SELECT n.RunId, n.LastGeneratedAt,
       DATEDIFF(day, n.LastGeneratedAt, p.AsOf) AS DaysSince,
       CASE WHEN DATEDIFF(day, n.LastGeneratedAt, p.AsOf) > 35 THEN 1 ELSE 0 END AS Late
FROM newest AS n CROSS JOIN p
ORDER BY n.RunId;
