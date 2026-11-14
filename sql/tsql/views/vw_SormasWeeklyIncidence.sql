-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: vw_SormasWeeklyIncidence  (Reported Lassa cases per week and place (the input of Rt, phase and early-warning recipes))
-- Serves catalog analytics: (a view used by other recipes)

GO
CREATE OR ALTER VIEW genomics.vw_SormasWeeklyIncidence AS
SELECT d.IsoWeek, MAX(d.IsoWeekStart) AS IsoWeekStart, MAX(d.EpiWeekSun) AS EpiWeekSun, MAX(d.EpiWeekSunStart) AS EpiWeekSunStart,
       LOWER(c.ResponsibleRegion) AS PlaceKeyLower, MAX(c.ResponsibleRegion) AS ResponsibleRegion, COUNT(*) AS NCases
FROM genomics.vw_SormasLassaCases AS c
JOIN genomics.vw_GenomicDateMap AS d ON d.DateKey = CAST(c.EpiDate AS DATE)
WHERE c.CaseClassification <> 'NOT_A_CASE'
GROUP BY d.IsoWeek, LOWER(c.ResponsibleRegion);
GO
