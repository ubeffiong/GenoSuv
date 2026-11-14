-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: cov_by_onset_delay  (Does sequencing favour early or late presentation?)
-- Serves catalog analytics: cov-by-onset-delay
-- Output columns: DelayBand, NCases, NSequenced, Coverage

WITH x AS (
    SELECT c.CaseId, DATEDIFF(day, c.DateOfOnset, c.DateSampleCollected) AS Delay,
           CASE WHEN EXISTS (SELECT 1 FROM genomics_restricted.vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
)
SELECT CASE WHEN x.Delay <= 3 THEN '0-3' WHEN x.Delay <= 6 THEN '4-6' ELSE '7+' END AS DelayBand,
       COUNT(*) AS NCases, SUM(x.Seq) AS NSequenced, ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage
FROM x
WHERE x.Delay >= 0
GROUP BY CASE WHEN x.Delay <= 3 THEN '0-3' WHEN x.Delay <= 6 THEN '4-6' ELSE '7+' END
HAVING COUNT(*) >= 5
ORDER BY DelayBand;
