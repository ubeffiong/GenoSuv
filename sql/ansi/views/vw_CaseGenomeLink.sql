-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: vw_CaseGenomeLink  (Genomic result next to its SORMAS case (restricted tier))
-- Serves catalog analytics: (a view used by other recipes)

CREATE VIEW vw_CaseGenomeLink AS
SELECT g.RunId, g.CaseKey, g.CaseKeyKind, g.GenomeStatus, g.Lineage, g.RefGroup, g.NextcladeClade, g.ClusterLabel, g.GpcVariants, g.CollectionMonth,
       g.CompletenessS, g.CompletenessL, g.CompletenessPrimary,
       c.CaseId AS MatchedCaseId, c.EpidNumber AS MatchedEpidNumber
FROM GenomicCaseResults AS g
LEFT JOIN vw_SormasLassaCases AS c
       ON (g.CaseKeyKind = 'EpidNumber' AND c.EpidNumber = g.CaseKey)
       OR (g.CaseKeyKind = 'CaseId'     AND c.CaseId     = g.CaseKey)
WHERE g.IsCurrent = 1 AND g.IsDeleted = 0;
