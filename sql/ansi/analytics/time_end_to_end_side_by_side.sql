-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: time_end_to_end_side_by_side  (Onset to result to genome: the delays side by side, by collection month)
-- Serves catalog analytics: life-latency, time-result-to-sequence
-- Output columns: Period, Source, Metric, N, MedianDays

WITH v AS (
    SELECT substr(c.DateSampleCollected, 1, 7) AS Grp, 'onset_to_collection' AS Metric, CAST(ROUND(julianday(c.DateSampleCollected) - julianday(c.DateOfOnset)) AS INTEGER) AS Val
    FROM vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
    UNION ALL
    SELECT substr(c.DateSampleCollected, 1, 7), 'collection_to_result', CAST(ROUND(julianday(c.PathogenTestDateResultReleased) - julianday(c.DateSampleCollected)) AS INTEGER)
    FROM vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateSampleCollected IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL
),
r AS (
    SELECT v.Grp, v.Metric, v.Val, ROW_NUMBER() OVER (PARTITION BY v.Grp, v.Metric ORDER BY v.Val) AS rn, COUNT(*) OVER (PARTITION BY v.Grp, v.Metric) AS n
    FROM v WHERE v.Val IS NOT NULL AND v.Val >= 0
),
s AS (
    SELECT r.Grp AS Period, 'sormas' AS Source, r.Metric, MAX(r.n) AS N,
           MIN(CASE WHEN r.rn >= (50 * r.n + 99) / 100 THEN r.Val END) AS MedianDays
    FROM r GROUP BY r.Grp, r.Metric HAVING MAX(r.n) >= 5
)
SELECT s.Period, s.Source, s.Metric, s.N, s.MedianDays FROM s
UNION ALL
SELECT t.Period, 'genosuv', t.Stage, t.NSamples, t.MedianDays
FROM GenomicTurnaroundStages AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.Stage = 'collection_to_sequencing'
ORDER BY 1, 2, 3;
