-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: lab_concordance_pcr_seq  (PCR result against sequencing outcome)
-- Serves catalog analytics: lab-concordance-pcr-seq
-- Output columns: PathogenTestResult, SequencingStatus, NCases

SELECT c.PathogenTestResult, COALESCE(l.GenomeStatus, 'NOT_SEQUENCED') AS SequencingStatus, COUNT(*) AS NCases
FROM vw_SormasLassaCases AS c
LEFT JOIN vw_CaseGenomeLink AS l ON l.MatchedCaseId = c.CaseId
WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.PathogenTestResult IS NOT NULL
GROUP BY c.PathogenTestResult, COALESCE(l.GenomeStatus, 'NOT_SEQUENCED')
HAVING COUNT(*) >= 5
ORDER BY c.PathogenTestResult, SequencingStatus;
