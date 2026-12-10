-- The list to send back to the laboratory (SECURE SIDE ONLY: it holds EPID and lab numbers). One row per problem; a result can appear more than once.
-- Types: EPID_NOT_IN_SORMAS, LAB_NUMBER_NOT_IN_SORMAS, EPID_AND_LAB_NUMBER_DISAGREE, LAB_NUMBER_AMBIGUOUS, NOT_A_LASSA_CASE, GENOME_FOR_NEGATIVE_CASE,
-- COLLECTION_MONTH_DIFFERS. Needs 00_linked_cases.sql. Pitfall: these are prompts to check the record, not proof of an error on either side.
SELECT 'EPID_NOT_IN_SORMAS' AS ExceptionType, v.CaseKey, v.LabNumber, 'EPID number given, no Lassa case with it in SORMAS' AS Detail
FROM genomics_restricted.vw_LinkedCases AS v
WHERE v.Joinable = 1 AND v.CaseKeyKind = 'EpidNumber'
  AND NOT EXISTS (SELECT 1 FROM dbo.SORMASIndividualCases AS c WHERE c.EpidNumber = v.CaseKey AND c.IsDeleted = 0 AND c.Disease = 'Lassa')
  AND NOT EXISTS (SELECT 1 FROM dbo.SORMASIndividualCases AS c WHERE c.EpidNumber = v.CaseKey AND c.IsDeleted = 0 AND c.Disease <> 'Lassa')
UNION ALL
SELECT 'NOT_A_LASSA_CASE', v.CaseKey, v.LabNumber, 'the EPID number belongs to a SORMAS case of disease ' + MIN(c.Disease)
FROM genomics_restricted.vw_LinkedCases AS v
JOIN dbo.SORMASIndividualCases AS c ON c.EpidNumber = v.CaseKey AND c.IsDeleted = 0 AND c.Disease <> 'Lassa'
WHERE v.Joinable = 1 AND NOT EXISTS (SELECT 1 FROM dbo.SORMASIndividualCases AS l WHERE l.EpidNumber = v.CaseKey AND l.IsDeleted = 0 AND l.Disease = 'Lassa')
GROUP BY v.CaseKey, v.LabNumber
UNION ALL
SELECT 'LAB_NUMBER_NOT_IN_SORMAS', v.CaseKey, v.LabNumber, 'lab number given, no SORMAS case has it as FieldSampleNumber'
FROM genomics_restricted.vw_LinkedCases AS v
WHERE v.LabNumber IS NOT NULL AND v.LinkedBy = 'none'
  AND NOT EXISTS (SELECT 1 FROM dbo.SORMASIndividualCases AS c WHERE LTRIM(RTRIM(c.FieldSampleNumber)) = v.LabNumber AND c.IsDeleted = 0)
UNION ALL
SELECT 'LAB_NUMBER_AMBIGUOUS', v.CaseKey, v.LabNumber, 'the lab number matches more than one SORMAS case, so it was not used'
FROM genomics_restricted.vw_LinkedCases AS v
WHERE v.LabNumber IS NOT NULL AND v.LinkedBy = 'none'
  AND (SELECT COUNT(DISTINCT c.CaseId) FROM dbo.SORMASIndividualCases AS c WHERE LTRIM(RTRIM(c.FieldSampleNumber)) = v.LabNumber AND c.IsDeleted = 0 AND c.Disease = 'Lassa') > 1
UNION ALL
SELECT 'EPID_AND_LAB_NUMBER_DISAGREE', v.CaseKey, v.LabNumber, 'linked by EPID to one case, but the lab number is the sample number of a different case'
FROM genomics_restricted.vw_LinkedCases AS v
WHERE v.LinkedBy = 'epid' AND v.LabNumber IS NOT NULL
  AND EXISTS (SELECT 1 FROM dbo.SORMASIndividualCases AS c WHERE LTRIM(RTRIM(c.FieldSampleNumber)) = v.LabNumber AND c.IsDeleted = 0 AND c.CaseId <> v.CaseId)
  AND NOT EXISTS (SELECT 1 FROM dbo.SORMASIndividualCases AS c WHERE LTRIM(RTRIM(c.FieldSampleNumber)) = v.LabNumber AND c.CaseId = v.CaseId)
UNION ALL
SELECT 'GENOME_FOR_NEGATIVE_CASE', v.CaseKey, v.LabNumber, 'SORMAS records a negative pathogen test for this case'
FROM genomics_restricted.vw_LinkedCases AS v
JOIN dbo.SORMASIndividualCases AS c ON c.CaseId = v.CaseId
WHERE v.GenomeStatus IN ('PASS', 'PARTIAL') AND UPPER(c.PathogenTestResult) IN ('NEGATIVE', 'NEG')
UNION ALL
SELECT 'COLLECTION_MONTH_DIFFERS', v.CaseKey, v.LabNumber,
       'sheet collection month ' + v.CollectionMonth + ' vs SORMAS sample date month ' + CONVERT(VARCHAR(7), c.DateSampleCollected, 126)
FROM genomics_restricted.vw_LinkedCases AS v
JOIN dbo.SORMASIndividualCases AS c ON c.CaseId = v.CaseId
WHERE v.CollectionMonth IS NOT NULL AND c.DateSampleCollected IS NOT NULL AND CONVERT(VARCHAR(7), c.DateSampleCollected, 126) <> v.CollectionMonth
ORDER BY ExceptionType, CaseKey;
