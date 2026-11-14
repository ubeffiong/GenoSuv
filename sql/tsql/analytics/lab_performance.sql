-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: lab_performance  (Laboratory workload and positivity)
-- Serves catalog analytics: lab-performance, lab-positive-rate
-- Output columns: LabFacility, NTests, NPositive, PositiveShare, PositiveLo, PositiveHi, NIndeterminate

SELECT t.LabFacility, COUNT(*) AS NTests,
       SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END) AS NPositive,
       ROUND(1.0E0 * SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END) / COUNT(*), 6) AS PositiveShare,
       ROUND((CASE WHEN (COUNT(*)) > 0 THEN (((1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*))) + 3.8416E0 / (2.0E0 * (COUNT(*)))) - 1.96E0 * SQRT((1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*))) * (1 - (1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*)))) / (COUNT(*)) + 3.8416E0 / (4.0E0 * (COUNT(*)) * (COUNT(*))))) / (1 + 3.8416E0 / (COUNT(*))) END), 6) AS PositiveLo,
       ROUND((CASE WHEN (COUNT(*)) > 0 THEN (((1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*))) + 3.8416E0 / (2.0E0 * (COUNT(*)))) + 1.96E0 * SQRT((1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*))) * (1 - (1.0E0 * (SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END)) / (COUNT(*)))) / (COUNT(*)) + 3.8416E0 / (4.0E0 * (COUNT(*)) * (COUNT(*))))) / (1 + 3.8416E0 / (COUNT(*))) END), 6) AS PositiveHi,
       SUM(CASE WHEN t.Result = 'INDETERMINATE' THEN 1 ELSE 0 END) AS NIndeterminate
FROM dbo.SORMASCasesTestResults AS t
JOIN genomics.vw_SormasLassaCases AS c ON c.CaseId = t.CaseId
GROUP BY t.LabFacility
HAVING COUNT(*) >= 5
ORDER BY t.LabFacility;
