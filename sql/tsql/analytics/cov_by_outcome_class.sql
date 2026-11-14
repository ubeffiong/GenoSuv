-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: cov_by_outcome_class  (Sequencing coverage by case classification and outcome)
-- Serves catalog analytics: cov-by-outcome-class
-- Output columns: CaseClassification, CaseOutcome, NCases, NSequenced, Coverage

WITH x AS (
    SELECT c.CaseClassification, c.CaseOutcome,
           CASE WHEN EXISTS (SELECT 1 FROM genomics_restricted.vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
)
SELECT x.CaseClassification, x.CaseOutcome, COUNT(*) AS NCases, SUM(x.Seq) AS NSequenced,
       ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage
FROM x
GROUP BY x.CaseClassification, x.CaseOutcome
HAVING COUNT(*) >= 5
ORDER BY x.CaseClassification, x.CaseOutcome;
