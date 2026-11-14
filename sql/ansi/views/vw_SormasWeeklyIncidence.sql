-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: vw_SormasWeeklyIncidence  (Reported Lassa cases per week and place (the input of Rt, phase and early-warning recipes))
-- Serves catalog analytics: (a view used by other recipes)

CREATE VIEW vw_SormasWeeklyIncidence AS
SELECT d.IsoWeek, MAX(d.IsoWeekStart) AS IsoWeekStart, MAX(d.EpiWeekSun) AS EpiWeekSun, MAX(d.EpiWeekSunStart) AS EpiWeekSunStart,
       LOWER(c.ResponsibleRegion) AS PlaceKeyLower, MAX(c.ResponsibleRegion) AS ResponsibleRegion, COUNT(*) AS NCases
FROM vw_SormasLassaCases AS c
JOIN vw_GenomicDateMap AS d ON d.DateKey = c.EpiDate
WHERE c.CaseClassification <> 'NOT_A_CASE'
GROUP BY d.IsoWeek, LOWER(c.ResponsibleRegion);
