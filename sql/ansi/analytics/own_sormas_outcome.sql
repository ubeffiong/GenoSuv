-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: own_sormas_outcome  (Outcome of sequenced cases by lineage, from SORMAS (restricted))
-- Serves catalog analytics: own-sormas-outcome
-- Output columns: Lineage, CaseOutcome, NCases

SELECT COALESCE(l.Lineage, l.RefGroup, 'none') AS Lineage, c.CaseOutcome, COUNT(*) AS NCases
FROM vw_CaseGenomeLink AS l
JOIN vw_SormasLassaCases AS c ON c.CaseId = l.MatchedCaseId
GROUP BY COALESCE(l.Lineage, l.RefGroup, 'none'), c.CaseOutcome
HAVING COUNT(*) >= 5
ORDER BY Lineage, c.CaseOutcome;
