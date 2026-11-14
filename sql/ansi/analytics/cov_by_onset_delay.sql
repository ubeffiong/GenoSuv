-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: cov_by_onset_delay  (Does sequencing favour early or late presentation?)
-- Serves catalog analytics: cov-by-onset-delay
-- Output columns: DelayBand, NCases, NSequenced, Coverage

WITH x AS (
    SELECT c.CaseId, CAST(ROUND(julianday(c.DateSampleCollected) - julianday(c.DateOfOnset)) AS INTEGER) AS Delay,
           CASE WHEN EXISTS (SELECT 1 FROM vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
)
SELECT CASE WHEN x.Delay <= 3 THEN '0-3' WHEN x.Delay <= 6 THEN '4-6' ELSE '7+' END AS DelayBand,
       COUNT(*) AS NCases, SUM(x.Seq) AS NSequenced, ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage
FROM x
WHERE x.Delay >= 0
GROUP BY CASE WHEN x.Delay <= 3 THEN '0-3' WHEN x.Delay <= 6 THEN '4-6' ELSE '7+' END
HAVING COUNT(*) >= 5
ORDER BY DelayBand;
