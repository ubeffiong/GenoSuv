-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: season_incidence_overlay  (Seasonal incidence of reported cases with the sequencing overlay)
-- Serves catalog analytics: season-incidence-overlay
-- Output columns: MonthOfYear, SeasonFlag, NCases, NSequenced

WITH cs AS (
    SELECT CAST(substr(c.EpiDate, 6, 2) AS INTEGER) AS MonthOfYear, COUNT(*) AS NCases
    FROM vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY CAST(substr(c.EpiDate, 6, 2) AS INTEGER)
),
sq AS (
    SELECT CAST(substr(t.Period, 6, 2) AS INTEGER) AS MonthOfYear, SUM(t.NSequenced) AS NSequenced
    FROM GenomicSequencingByPeriodPlace AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY CAST(substr(t.Period, 6, 2) AS INTEGER)
),
sf AS (
    SELECT CAST(substr(d.DateKey, 6, 2) AS INTEGER) AS MonthOfYear, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM vw_GenomicDateMap AS d
    GROUP BY CAST(substr(d.DateKey, 6, 2) AS INTEGER)
)
SELECT cs.MonthOfYear, sf.SeasonFlag, cs.NCases, COALESCE(sq.NSequenced, 0) AS NSequenced
FROM cs
LEFT JOIN sq ON sq.MonthOfYear = cs.MonthOfYear
LEFT JOIN sf ON sf.MonthOfYear = cs.MonthOfYear
ORDER BY cs.MonthOfYear;
