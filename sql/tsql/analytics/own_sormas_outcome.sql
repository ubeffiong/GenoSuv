-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: own_sormas_outcome  (Outcome of sequenced cases by lineage, from SORMAS (restricted))
-- Serves catalog analytics: own-sormas-outcome
-- Output columns: Lineage, CaseOutcome, NCases

SELECT COALESCE(l.Lineage, l.RefGroup, 'none') AS Lineage, c.CaseOutcome, COUNT(*) AS NCases
FROM genomics_restricted.vw_CaseGenomeLink AS l
JOIN genomics.vw_SormasLassaCases AS c ON c.CaseId = l.MatchedCaseId
GROUP BY COALESCE(l.Lineage, l.RefGroup, 'none'), c.CaseOutcome
HAVING COUNT(*) >= 5
ORDER BY Lineage, c.CaseOutcome;
