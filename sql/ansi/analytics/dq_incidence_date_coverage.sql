-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: dq_incidence_date_coverage  (Cases whose date falls outside the genomic date range)
-- Serves catalog analytics: (a view used by other recipes)
-- Output columns: NCases, NInRange, NOutOfRange

SELECT COUNT(*) AS NCases,
       SUM(CASE WHEN d.DateKey IS NOT NULL THEN 1 ELSE 0 END) AS NInRange,
       SUM(CASE WHEN d.DateKey IS NULL THEN 1 ELSE 0 END) AS NOutOfRange
FROM vw_SormasLassaCases AS c
LEFT JOIN vw_GenomicDateMap AS d ON d.DateKey = c.EpiDate
WHERE c.CaseClassification <> 'NOT_A_CASE';
