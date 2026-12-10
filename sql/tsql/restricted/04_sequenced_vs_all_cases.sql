-- Who got sequenced? Reported Lassa cases by report month against genome-linked cases, and the deaths among each. If sequenced cases differ from all cases
-- (for example survivors are sequenced more often), every lineage-by-outcome result is biased by that. Counts of 1 to k-1 are NULL (Withheld = 1).
-- Needs 00_linked_cases.sql. 'Confirmed' is the CaseClassification value for a confirmed case: edit to your SORMAS value.
DECLARE @K INT = 5;
WITH cases AS (
    SELECT CaseId, CONVERT(VARCHAR(7), DateOfReport, 126) AS ReportMonth,
           CASE WHEN CaseOutcome IN ('Deceased', 'Dead', 'Died', 'DECEASED') THEN 1 ELSE 0 END AS Died
    FROM dbo.SORMASIndividualCases
    WHERE IsDeleted = 0 AND Disease = 'Lassa' AND CaseClassification IN ('Confirmed', 'CONFIRMED') AND DateOfReport IS NOT NULL
), seq AS (
    SELECT DISTINCT CaseId FROM genomics_restricted.vw_LinkedCases WHERE CaseId IS NOT NULL AND GenomeStatus IN ('PASS', 'PARTIAL')
), m AS (
    SELECT c.ReportMonth, COUNT(*) AS NCases, SUM(c.Died) AS NDeadAll,
           SUM(CASE WHEN s.CaseId IS NOT NULL THEN 1 ELSE 0 END) AS NSequenced,
           SUM(CASE WHEN s.CaseId IS NOT NULL THEN c.Died ELSE 0 END) AS NDeadSequenced
    FROM cases AS c LEFT JOIN seq AS s ON s.CaseId = c.CaseId
    GROUP BY c.ReportMonth
)
SELECT ReportMonth, NCases,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE NSequenced END AS NSequenced,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE CAST(NSequenced AS FLOAT) / NULLIF(NCases, 0) END AS ShareSequenced,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE NDeadAll END AS NDeadAll,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE NDeadSequenced END AS NDeadSequenced,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE CAST(NDeadAll AS FLOAT) / NULLIF(NCases, 0) END AS DeathShareAllCases,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE CAST(NDeadSequenced AS FLOAT) / NULLIF(NSequenced, 0) END AS DeathShareSequenced,
       w.Withheld
FROM m
CROSS APPLY (SELECT CASE WHEN NCases < @K OR (NSequenced BETWEEN 1 AND @K - 1) OR (NCases - NSequenced BETWEEN 1 AND @K - 1)
                           OR (NDeadAll BETWEEN 1 AND @K - 1) OR (NDeadSequenced BETWEEN 1 AND @K - 1)
                         THEN 1 ELSE 0 END AS Withheld) AS w
ORDER BY ReportMonth;
