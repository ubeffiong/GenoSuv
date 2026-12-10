-- Link quality by collection month: how many genome results carry a key, how many were linked to a SORMAS case, and by which route.
-- Counts of 1 to k-1, or a linked/unlinked split with a side of 1 to k-1, are returned as NULL (Withheld = 1). Needs 00_linked_cases.sql.
-- Pitfall: a low share usually means the laboratory typed a number differently; return the unmatched list (02) to the laboratory, never guess a match.
DECLARE @K INT = 5;
WITH m AS (
    SELECT CollectionMonth,
           COUNT(*) AS NResults,
           SUM(CASE WHEN Joinable = 1 THEN 1 ELSE 0 END) AS NWithKey,
           SUM(CASE WHEN LabNumber IS NOT NULL THEN 1 ELSE 0 END) AS NWithLabNumber,
           SUM(CASE WHEN LinkedBy = 'epid' THEN 1 ELSE 0 END) AS NLinkedByEpid,
           SUM(CASE WHEN LinkedBy = 'lab_number' THEN 1 ELSE 0 END) AS NLinkedByLabNumber,
           SUM(CASE WHEN LinkedBy <> 'none' THEN 1 ELSE 0 END) AS NLinked
    FROM genomics_restricted.vw_LinkedCases
    GROUP BY CollectionMonth
)
SELECT CollectionMonth, NResults,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE NWithKey END AS NWithKey,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE NWithLabNumber END AS NWithLabNumber,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE NLinkedByEpid END AS NLinkedByEpid,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE NLinkedByLabNumber END AS NLinkedByLabNumber,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE NLinked END AS NLinked,
       CASE WHEN w.Withheld = 1 THEN NULL ELSE CAST(NLinked AS FLOAT) / NULLIF(NResults, 0) END AS ShareLinked,
       w.Withheld
FROM m
CROSS APPLY (SELECT CASE WHEN NResults < @K
                           OR (NLinked BETWEEN 1 AND @K - 1) OR (NResults - NLinked BETWEEN 1 AND @K - 1)
                           OR (NLinkedByEpid BETWEEN 1 AND @K - 1) OR (NLinkedByLabNumber BETWEEN 1 AND @K - 1)
                           OR (NWithKey BETWEEN 1 AND @K - 1) OR (NWithLabNumber BETWEEN 1 AND @K - 1)
                         THEN 1 ELSE 0 END AS Withheld) AS w
ORDER BY CollectionMonth;
