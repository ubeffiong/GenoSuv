-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: own_case_results  (Genomic result next to its SORMAS case (restricted list))
-- Serves catalog analytics: own-case-results
-- Output columns: RunId, CaseKey, MatchedCaseId, GenomeStatus, Lineage

SELECT l.RunId, l.CaseKey, l.MatchedCaseId, l.GenomeStatus, l.Lineage
FROM vw_CaseGenomeLink AS l
ORDER BY l.RunId, l.CaseKey;
