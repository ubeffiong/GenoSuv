-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: cov_by_lab  (Sequencing coverage by submitting laboratory)
-- Serves catalog analytics: cov-by-lab
-- Output columns: LabFacility, NPositiveCases, NSequenced, Coverage, CoverageLo, CoverageHi

WITH x AS (
    SELECT lr.LabFacility,
           CASE WHEN EXISTS (SELECT 1 FROM vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM vw_SormasLassaCases AS c
    JOIN vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.PathogenTestResult = 'POSITIVE'
)
SELECT x.LabFacility, COUNT(*) AS NPositiveCases, SUM(x.Seq) AS NSequenced,
       ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage,
       ROUND((CASE WHEN (COUNT(*)) > 0 THEN (((1.0E0 * (SUM(x.Seq)) / (COUNT(*))) + 3.8416E0 / (2.0E0 * (COUNT(*)))) - 1.96E0 * SQRT((1.0E0 * (SUM(x.Seq)) / (COUNT(*))) * (1 - (1.0E0 * (SUM(x.Seq)) / (COUNT(*)))) / (COUNT(*)) + 3.8416E0 / (4.0E0 * (COUNT(*)) * (COUNT(*))))) / (1 + 3.8416E0 / (COUNT(*))) END), 6) AS CoverageLo,
       ROUND((CASE WHEN (COUNT(*)) > 0 THEN (((1.0E0 * (SUM(x.Seq)) / (COUNT(*))) + 3.8416E0 / (2.0E0 * (COUNT(*)))) + 1.96E0 * SQRT((1.0E0 * (SUM(x.Seq)) / (COUNT(*))) * (1 - (1.0E0 * (SUM(x.Seq)) / (COUNT(*)))) / (COUNT(*)) + 3.8416E0 / (4.0E0 * (COUNT(*)) * (COUNT(*))))) / (1 + 3.8416E0 / (COUNT(*))) END), 6) AS CoverageHi
FROM x
GROUP BY x.LabFacility
HAVING COUNT(*) >= 5
ORDER BY x.LabFacility;
