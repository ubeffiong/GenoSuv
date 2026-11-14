-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: vw_KeyMatchRate  (Share of genomic results that matched a SORMAS case)
-- Serves catalog analytics: (a view used by other recipes)

GO
CREATE OR ALTER VIEW genomics_restricted.vw_KeyMatchRate AS
SELECT l.RunId, l.CaseKeyKind, COUNT(*) AS NResults,
       SUM(CASE WHEN l.MatchedCaseId IS NOT NULL THEN 1 ELSE 0 END) AS NMatched,
       1.0E0 * SUM(CASE WHEN l.MatchedCaseId IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*) AS ShareMatched
FROM genomics_restricted.vw_CaseGenomeLink AS l
GROUP BY l.RunId, l.CaseKeyKind;
GO
