-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: vw_SormasLabResults  (Latest laboratory result per case, and the first positive sample date)
-- Serves catalog analytics: (a view used by other recipes)

CREATE VIEW vw_SormasLabResults AS
WITH r AS (
    SELECT t.*, ROW_NUMBER() OVER (PARTITION BY t.CaseId ORDER BY t.SampleDate DESC, t.Id DESC) AS rn
    FROM SORMASCasesTestResults AS t
),
fp AS (
    SELECT CaseId, MIN(SampleDate) AS FirstPositiveSampleDate
    FROM SORMASCasesTestResults
    WHERE Result = 'POSITIVE'
    GROUP BY CaseId
)
SELECT r.CaseId, r.SampleDate AS LatestSampleDate, r.LabFacility, r.Result AS LatestResult, r.ReceivedDate,
       fp.FirstPositiveSampleDate,
       CAST(ROUND(julianday(r.ReceivedDate) - julianday(r.SampleDate)) AS INTEGER) AS SampleToReceiptDays
FROM r
LEFT JOIN fp ON fp.CaseId = r.CaseId
WHERE r.rn = 1;
