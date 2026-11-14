-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: season_incidence_overlay  (Seasonal incidence of reported cases with the sequencing overlay)
-- Serves catalog analytics: season-incidence-overlay
-- Output columns: MonthOfYear, SeasonFlag, NCases, NSequenced

WITH cs AS (
    SELECT MONTH(c.EpiDate) AS MonthOfYear, COUNT(*) AS NCases
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY MONTH(c.EpiDate)
),
sq AS (
    SELECT CAST(RIGHT(t.Period, 2) AS INT) AS MonthOfYear, SUM(t.NSequenced) AS NSequenced
    FROM genomics.GenomicSequencingByPeriodPlace AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY CAST(RIGHT(t.Period, 2) AS INT)
),
sf AS (
    SELECT MONTH(d.DateKey) AS MonthOfYear, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM genomics.vw_GenomicDateMap AS d
    GROUP BY MONTH(d.DateKey)
)
SELECT cs.MonthOfYear, sf.SeasonFlag, cs.NCases, COALESCE(sq.NSequenced, 0) AS NSequenced
FROM cs
LEFT JOIN sq ON sq.MonthOfYear = cs.MonthOfYear
LEFT JOIN sf ON sf.MonthOfYear = cs.MonthOfYear
ORDER BY cs.MonthOfYear;
