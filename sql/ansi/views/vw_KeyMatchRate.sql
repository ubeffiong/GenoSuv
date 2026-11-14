-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: vw_KeyMatchRate  (Share of genomic results that matched a SORMAS case)
-- Serves catalog analytics: (a view used by other recipes)

CREATE VIEW vw_KeyMatchRate AS
SELECT l.RunId, l.CaseKeyKind, COUNT(*) AS NResults,
       SUM(CASE WHEN l.MatchedCaseId IS NOT NULL THEN 1 ELSE 0 END) AS NMatched,
       1.0E0 * SUM(CASE WHEN l.MatchedCaseId IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*) AS ShareMatched
FROM vw_CaseGenomeLink AS l
GROUP BY l.RunId, l.CaseKeyKind;
