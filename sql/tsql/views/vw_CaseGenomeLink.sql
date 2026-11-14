-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: vw_CaseGenomeLink  (Genomic result next to its SORMAS case (restricted tier))
-- Serves catalog analytics: (a view used by other recipes)

GO
CREATE OR ALTER VIEW genomics_restricted.vw_CaseGenomeLink AS
SELECT g.RunId, g.CaseKey, g.CaseKeyKind, g.GenomeStatus, g.Lineage, g.RefGroup, g.NextcladeClade, g.ClusterLabel, g.GpcVariants, g.CollectionMonth,
       g.CompletenessS, g.CompletenessL, g.CompletenessPrimary,
       c.CaseId AS MatchedCaseId, c.EpidNumber AS MatchedEpidNumber
FROM genomics_restricted.GenomicCaseResults AS g
LEFT JOIN genomics.vw_SormasLassaCases AS c
       ON (g.CaseKeyKind = 'EpidNumber' AND c.EpidNumber = g.CaseKey)
       OR (g.CaseKeyKind = 'CaseId'     AND c.CaseId     = g.CaseKey)
WHERE g.IsCurrent = 1 AND g.IsDeleted = 0;
GO
