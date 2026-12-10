-- Shared first step for the restricted recipes (SECURE SIDE ONLY). Creates the view genomics_restricted.vw_LinkedCases: one row per genome result with the
-- SORMAS case it links to, using DAVT's rule: EPID number first; for rows not linked that way, the lab number against SORMAS FieldSampleNumber.
-- A lab number that matches more than one SORMAS case is NOT used (ambiguous). Run once per database; re-running replaces the view.
-- Assumes the SORMAS extract table dbo.SORMASIndividualCases (docs/davt_sormas_extract.sql) in the same database as the genomics schemas.
-- Readable only by genomics_restricted_reader. Never grant this view to the public reader or the analyst role.
CREATE OR ALTER VIEW genomics_restricted.vw_LinkedCases AS
WITH cr AS (
    SELECT * FROM genomics_restricted.GenomicCaseResults WHERE IsCurrent = 1
), lassa AS (
    SELECT * FROM dbo.SORMASIndividualCases WHERE IsDeleted = 0 AND Disease = 'Lassa'
), by_epid AS (
    SELECT cr.RunId, cr.CaseKey, MIN(l.CaseId) AS CaseId
    FROM cr JOIN lassa AS l ON cr.Joinable = 1 AND cr.CaseKeyKind = 'EpidNumber' AND l.EpidNumber = cr.CaseKey
    GROUP BY cr.RunId, cr.CaseKey
), by_lab AS (
    SELECT cr.RunId, cr.CaseKey, MIN(l.CaseId) AS CaseId
    FROM cr JOIN lassa AS l ON cr.LabNumber IS NOT NULL AND LTRIM(RTRIM(l.FieldSampleNumber)) = cr.LabNumber
    WHERE NOT EXISTS (SELECT 1 FROM by_epid AS e WHERE e.RunId = cr.RunId AND e.CaseKey = cr.CaseKey)
    GROUP BY cr.RunId, cr.CaseKey
    HAVING COUNT(DISTINCT l.CaseId) = 1
)
SELECT cr.RunId, cr.CaseKey, cr.CaseKeyKind, cr.Joinable, cr.LabNumber, cr.GenomeStatus, cr.Lineage, cr.CollectionMonth, cr.CtGpc, cr.CtL,
       COALESCE(e.CaseId, b.CaseId) AS CaseId,
       CASE WHEN e.CaseId IS NOT NULL THEN 'epid' WHEN b.CaseId IS NOT NULL THEN 'lab_number' ELSE 'none' END AS LinkedBy
FROM cr
LEFT JOIN by_epid AS e ON e.RunId = cr.RunId AND e.CaseKey = cr.CaseKey
LEFT JOIN by_lab  AS b ON b.RunId = cr.RunId AND b.CaseKey = cr.CaseKey;
GO
