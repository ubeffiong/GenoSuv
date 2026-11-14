-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: time_onset_to_sample  (Delay from symptom onset to sample collection)
-- Serves catalog analytics: time-onset-to-sample
-- Output columns: Period, Metric, N, MedianDays, P90Days

WITH v AS (
SELECT substr(c.DateOfOnset, 1, 7) AS Grp, 'onset_to_sample' AS Metric, CAST(ROUND(julianday(c.DateSampleCollected) - julianday(c.DateOfOnset)) AS INTEGER) AS Val
    FROM vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
),
r AS (
    SELECT v.Grp, v.Metric, v.Val,
           ROW_NUMBER() OVER (PARTITION BY v.Grp, v.Metric ORDER BY v.Val) AS rn,
           COUNT(*) OVER (PARTITION BY v.Grp, v.Metric) AS n
    FROM v WHERE v.Val IS NOT NULL AND v.Val >= 0
)
SELECT r.Grp AS Period, r.Metric, MAX(r.n) AS N,
       MIN(CASE WHEN r.rn >= (50 * r.n + 99) / 100 THEN r.Val END) AS MedianDays,
       MIN(CASE WHEN r.rn >= (90 * r.n + 99) / 100 THEN r.Val END) AS P90Days
FROM r
GROUP BY r.Grp, r.Metric
HAVING MAX(r.n) >= 5
ORDER BY r.Grp, r.Metric;
