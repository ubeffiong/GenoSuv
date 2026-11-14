-- Monitoring queries for the DAVT ingest. ANSI / SQLite dialect (executed in tests).

-- M1. Runs whose newest public payload is older than 35 days (late or missing payload). Set the threshold to your sequencing cadence.
SELECT RunId, MAX(GeneratedAt) AS LastGeneratedAt, CAST(ROUND(julianday(datetime('now')) - julianday(MAX(GeneratedAt))) AS INTEGER) AS DaysSince
FROM IngestLog
WHERE Status = 'loaded' AND PayloadKind = 'PublicAggregate'
GROUP BY RunId
HAVING CAST(ROUND(julianday(datetime('now')) - julianday(MAX(GeneratedAt))) AS INTEGER) > 35;

-- M2. Version drift: payloads whose schema minor version differs from the newest seen (a sender upgraded, or a stale sender is still running).
SELECT SchemaVersion, COUNT(*) AS NPayloads, MAX(GeneratedAt) AS LastSeen
FROM IngestLog
WHERE Status = 'loaded'
GROUP BY SchemaVersion
ORDER BY SchemaVersion DESC;

-- M3. Row-count anomalies: a table whose row count moved more than 50 % against the previous payload of the same run (investigate before publishing).
WITH c AS (
    SELECT l.RunId, l.PayloadId, l.GeneratedAt, k.TableName, k.NRows,
           LAG(k.NRows) OVER (PARTITION BY l.RunId, k.TableName ORDER BY l.GeneratedAt) AS PrevRows
    FROM IngestLog AS l
    JOIN IngestTableCounts AS k ON k.PayloadId = l.PayloadId
    WHERE l.Status = 'loaded' AND l.PayloadKind = 'PublicAggregate'
)
SELECT RunId, PayloadId, TableName, PrevRows, NRows
FROM c
WHERE PrevRows IS NOT NULL AND PrevRows > 0
  AND ABS(NRows - PrevRows) * 2 > PrevRows
ORDER BY RunId, TableName;

-- M4. Reconciliation checks that failed in the newest payload of each run (GenoSuv writes one row per check into GenomicDataQualityChecks).
SELECT q.RunId, q.CheckId, q.Description, q.TableName, q.Result, q.Observed, q.Expected
FROM GenomicDataQualityChecks AS q
WHERE q.IsCurrent = 1 AND q.IsDeleted = 0 AND q.Result <> 'pass'
ORDER BY q.RunId, q.CheckId;

-- M5. Rows quarantined on load (defence in depth behind GenoSuv's own disclosure control). Anything here needs a human look.
SELECT PayloadId, TableName, Reason, COUNT(*) AS NRows
FROM IngestQuarantine
GROUP BY PayloadId, TableName, Reason
ORDER BY PayloadId, TableName;
