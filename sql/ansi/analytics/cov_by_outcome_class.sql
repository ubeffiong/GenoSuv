-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: cov_by_outcome_class  (Sequencing coverage by case classification and outcome)
-- Serves catalog analytics: cov-by-outcome-class
-- Output columns: CaseClassification, CaseOutcome, NCases, NSequenced, Coverage

WITH x AS (
    SELECT c.CaseClassification, c.CaseOutcome,
           CASE WHEN EXISTS (SELECT 1 FROM vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
)
SELECT x.CaseClassification, x.CaseOutcome, COUNT(*) AS NCases, SUM(x.Seq) AS NSequenced,
       ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage
FROM x
GROUP BY x.CaseClassification, x.CaseOutcome
HAVING COUNT(*) >= 5
ORDER BY x.CaseClassification, x.CaseOutcome;
