-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: lab_concordance_pcr_seq  (PCR result against sequencing outcome)
-- Serves catalog analytics: lab-concordance-pcr-seq
-- Output columns: PathogenTestResult, SequencingStatus, NCases

SELECT c.PathogenTestResult, COALESCE(l.GenomeStatus, 'NOT_SEQUENCED') AS SequencingStatus, COUNT(*) AS NCases
FROM genomics.vw_SormasLassaCases AS c
LEFT JOIN genomics_restricted.vw_CaseGenomeLink AS l ON l.MatchedCaseId = c.CaseId
WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.PathogenTestResult IS NOT NULL
GROUP BY c.PathogenTestResult, COALESCE(l.GenomeStatus, 'NOT_SEQUENCED')
HAVING COUNT(*) >= 5
ORDER BY c.PathogenTestResult, SequencingStatus;
