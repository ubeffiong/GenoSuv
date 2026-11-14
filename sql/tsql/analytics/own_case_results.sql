-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: own_case_results  (Genomic result next to its SORMAS case (restricted list))
-- Serves catalog analytics: own-case-results
-- Output columns: RunId, CaseKey, MatchedCaseId, GenomeStatus, Lineage

SELECT l.RunId, l.CaseKey, l.MatchedCaseId, l.GenomeStatus, l.Lineage
FROM genomics_restricted.vw_CaseGenomeLink AS l
ORDER BY l.RunId, l.CaseKey;
