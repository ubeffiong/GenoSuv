-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: time_onset_to_sample  (Delay from symptom onset to sample collection)
-- Serves catalog analytics: time-onset-to-sample
-- Output columns: Period, Metric, N, MedianDays, P90Days

WITH v AS (
SELECT CONVERT(char(7), c.DateOfOnset, 23) AS Grp, 'onset_to_sample' AS Metric, DATEDIFF(day, c.DateOfOnset, c.DateSampleCollected) AS Val
    FROM genomics.vw_SormasLassaCases AS c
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
