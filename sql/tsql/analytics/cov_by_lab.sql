-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: cov_by_lab  (Sequencing coverage by submitting laboratory)
-- Serves catalog analytics: cov-by-lab
-- Output columns: LabFacility, NPositiveCases, NSequenced, Coverage, CoverageLo, CoverageHi

WITH x AS (
    SELECT lr.LabFacility,
           CASE WHEN EXISTS (SELECT 1 FROM genomics_restricted.vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM genomics.vw_SormasLassaCases AS c
    JOIN genomics.vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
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
