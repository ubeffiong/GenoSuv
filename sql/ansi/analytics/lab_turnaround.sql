-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: lab_turnaround  (Laboratory turnaround: collection to receipt to result)
-- Serves catalog analytics: lab-turnaround, time-sample-to-result
-- Output columns: LabFacility, Metric, N, MedianDays, P90Days

WITH v AS (
SELECT lr.LabFacility AS Grp, 'collection_to_receipt' AS Metric, CAST(ROUND(julianday(c.DateReceivedInTheLaboratory) - julianday(c.DateSampleCollected)) AS INTEGER) AS Val
    FROM vw_SormasLassaCases AS c JOIN vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.DateSampleCollected IS NOT NULL AND c.DateReceivedInTheLaboratory IS NOT NULL
    UNION ALL
    SELECT lr.LabFacility, 'receipt_to_result', CAST(ROUND(julianday(c.PathogenTestDateResultReleased) - julianday(c.DateReceivedInTheLaboratory)) AS INTEGER)
    FROM vw_SormasLassaCases AS c JOIN vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.DateReceivedInTheLaboratory IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL
    UNION ALL
    SELECT lr.LabFacility, 'collection_to_result', CAST(ROUND(julianday(c.PathogenTestDateResultReleased) - julianday(c.DateSampleCollected)) AS INTEGER)
    FROM vw_SormasLassaCases AS c JOIN vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.DateSampleCollected IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL
),
r AS (
    SELECT v.Grp, v.Metric, v.Val,
           ROW_NUMBER() OVER (PARTITION BY v.Grp, v.Metric ORDER BY v.Val) AS rn,
           COUNT(*) OVER (PARTITION BY v.Grp, v.Metric) AS n
    FROM v WHERE v.Val IS NOT NULL AND v.Val >= 0
)
SELECT r.Grp AS LabFacility, r.Metric, MAX(r.n) AS N,
       MIN(CASE WHEN r.rn >= (50 * r.n + 99) / 100 THEN r.Val END) AS MedianDays,
       MIN(CASE WHEN r.rn >= (90 * r.n + 99) / 100 THEN r.Val END) AS P90Days
FROM r
GROUP BY r.Grp, r.Metric
HAVING MAX(r.n) >= 5
ORDER BY r.Grp, r.Metric;
