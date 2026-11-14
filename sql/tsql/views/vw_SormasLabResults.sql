-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: vw_SormasLabResults  (Latest laboratory result per case, and the first positive sample date)
-- Serves catalog analytics: (a view used by other recipes)

GO
CREATE OR ALTER VIEW genomics.vw_SormasLabResults AS
WITH r AS (
    SELECT t.*, ROW_NUMBER() OVER (PARTITION BY t.CaseId ORDER BY t.SampleDate DESC, t.Id DESC) AS rn
    FROM dbo.SORMASCasesTestResults AS t
),
fp AS (
    SELECT CaseId, MIN(SampleDate) AS FirstPositiveSampleDate
    FROM dbo.SORMASCasesTestResults
    WHERE Result = 'POSITIVE'
    GROUP BY CaseId
)
SELECT r.CaseId, r.SampleDate AS LatestSampleDate, r.LabFacility, r.Result AS LatestResult, r.ReceivedDate,
       fp.FirstPositiveSampleDate,
       DATEDIFF(day, r.SampleDate, r.ReceivedDate) AS SampleToReceiptDays
FROM r
LEFT JOIN fp ON fp.CaseId = r.CaseId
WHERE r.rn = 1;
GO
