-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: vw_SormasLassaCases  (Current Lassa cases from SORMAS (one row per case))
-- Serves catalog analytics: (a view used by other recipes)

GO
CREATE OR ALTER VIEW genomics.vw_SormasLassaCases AS
WITH ranked AS (
    SELECT c.*, ROW_NUMBER() OVER (PARTITION BY c.CaseId ORDER BY c.IngestedAt DESC) AS rn
    FROM dbo.SORMASIndividualCases AS c
    WHERE c.Disease = 'Lassa'
)
SELECT CaseId, EpidNumber, DateOfReport, DateOfOnset, COALESCE(DateOfOnset, DateOfReport) AS EpiDate,
       ResponsibleRegion, ResponsibleDistrict, Sex, AgeGroup, Age, CaseOutcome, CaseOutcomeDate, CaseClassification,
       FieldSampleNumber, SampleUuid, DateSampleCollected, DateSentToLaboratory, DateReceivedInTheLaboratory,
       PathogenTestResult, PathogenTestType, PathogenTestDateResultReleased,
       RodentsAroundHouse, TouchedRodents, HuntedRodents, AteRodents,
       Fever, Headache, Bleeding, Vomiting, Diarrhea, SoreThroat, IngestedAt
FROM ranked
WHERE rn = 1 AND IsDeleted = 0;
GO
