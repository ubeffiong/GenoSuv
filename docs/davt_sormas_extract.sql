-- Minimal SORMAS extract for GenoSuv (to be run by the DAVT database administrator on SecureNigeria).
-- Purpose: let GenoSuv join genomic results to cases WITHOUT ever receiving a direct identifier.
-- Rules: whitelisted columns only; Lassa only; no names, phone numbers, addresses, street, house number, GPS, birth day or month, person ids.
-- Export each SELECT to CSV (UTF-8, header row) and give GenoSuv the files. GenoSuv's reader keeps only these columns and drops anything else.
-- Dates: export full dates; GenoSuv shows month level only in public tables.

-- 1. Cases (one row per case)
SELECT c.CaseId,
       c.EpidNumber,
       c.Disease,
       c.DateOfReport,
       c.DateOfOnset,
       c.ResponsibleRegion,
       c.ResponsibleDistrict,
       c.Sex,
       c.AgeGroup,
       c.Age,                         -- drop this line if only the age group may leave SORMAS
       c.CaseOutcome,
       c.CaseOutcomeDate,
       c.CaseClassification,
       c.FieldSampleNumber,
       c.SampleUuid,
       c.DateSampleCollected,
       c.DateSentToLaboratory,
       c.DateReceivedInTheLaboratory,
       c.PathogenTestResult,
       c.PathogenTestType,
       c.PathogenTestDateResultReleased,
       c.VaccinationStatus,
       c.RodentsAroundHouse,          -- optional exposure fields (self-reported)
       c.TouchedRodents,
       c.HuntedRodents,
       c.AteRodents,
       c.IsDeleted,
       c.LastUpdated
FROM   SecureNigeria.dbo.SORMASIndividualCases AS c
WHERE  c.Disease = 'Lassa'            -- check the exact Disease value used in your SORMAS (for example 'LASSA' or 'Lassa fever')
  AND  c.IsDeleted = 0;

-- 2. Test results (one row per test)
SELECT t.CaseId,
       t.SampleDate,
       t.SampleReason,
       t.LabFacility,
       t.Result,
       t.ReceivedDate
FROM   SecureNigeria.dbo.SORMASCasesTestResults AS t
WHERE  t.CaseId IN (SELECT CaseId FROM SecureNigeria.dbo.SORMASIndividualCases WHERE Disease = 'Lassa' AND IsDeleted = 0);

-- 3. Immunisation: NOT requested. There is no licensed Lassa vaccine and the table holds other diseases' vaccines.

-- Columns that must never be exported to GenoSuv (listed so a reader can refuse them):
--   FirstName, LastName, Nickname, PhoneNumber, CareGiverPhoneNumber, Address, Street, HouseNumber, City, PostalCode,
--   GpsLat, GpsLong, GpsAccuracy, BirthDay, BirthMonth, PersonId, PersonUuid, free-text fields (OtherConditions, *Details).

-- ====================================================================================================================
-- FUTURE: contacts   (NOT ACTIVE. SORMAS is being extended with contact tracing.)
-- The table and column names below are PLACEHOLDERS until DAVT confirms the real SORMAS contact schema. When the
-- real names are known, replace them, remove the comment markers and add the file to GenoSuv's extract reader
-- (it feeds GenomicClusterConcordanceSummary and GenomicContactLinkConcordance; see docs/davt_contract.md).
-- Keep to contact PAIRS and classification fields: no contact person names, phone numbers or addresses.
-- ====================================================================================================================
-- SELECT k.CaseId,                       -- the source case
--        k.ContactId,                    -- the contact's own case id when the contact became a case; NULL otherwise
--        k.ContactClassification,
--        k.ContactProximity,             -- or ContactCategory
--        k.ContactStatus,
--        k.LastContactDate,
--        k.RelationToCase,
--        k.FollowUpStatus,
--        k.IsDeleted,
--        k.LastUpdated
-- FROM   SecureNigeria.dbo.SORMASContacts AS k            -- placeholder table name
-- WHERE  k.CaseId IN (SELECT CaseId FROM SecureNigeria.dbo.SORMASIndividualCases WHERE Disease = 'Lassa' AND IsDeleted = 0)
--   AND  k.IsDeleted = 0;
