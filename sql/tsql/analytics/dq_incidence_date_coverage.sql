-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: dq_incidence_date_coverage  (Cases whose date falls outside the genomic date range)
-- Serves catalog analytics: (a view used by other recipes)
-- Output columns: NCases, NInRange, NOutOfRange

SELECT COUNT(*) AS NCases,
       SUM(CASE WHEN d.DateKey IS NOT NULL THEN 1 ELSE 0 END) AS NInRange,
       SUM(CASE WHEN d.DateKey IS NULL THEN 1 ELSE 0 END) AS NOutOfRange
FROM genomics.vw_SormasLassaCases AS c
LEFT JOIN genomics.vw_GenomicDateMap AS d ON d.DateKey = CAST(c.EpiDate AS DATE)
WHERE c.CaseClassification <> 'NOT_A_CASE';
