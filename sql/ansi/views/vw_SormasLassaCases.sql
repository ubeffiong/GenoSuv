-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: vw_SormasLassaCases  (Current Lassa cases from SORMAS (one row per case))
-- Serves catalog analytics: (a view used by other recipes)

CREATE VIEW vw_SormasLassaCases AS
WITH ranked AS (
    SELECT c.*, ROW_NUMBER() OVER (PARTITION BY c.CaseId ORDER BY c.IngestedAt DESC) AS rn
    FROM SORMASIndividualCases AS c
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
