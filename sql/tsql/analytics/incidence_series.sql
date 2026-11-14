-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: incidence_series  (Weekly reported incidence: the input of Rt, nowcast and early-warning methods)
-- Serves catalog analytics: rt-incidence, rt-nowcast-incidence
-- Output columns: IsoWeek, IsoWeekStart, NCases

WITH wk AS (
    SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart
    FROM genomics.vw_GenomicDateMap AS d
    GROUP BY d.IsoWeek
),
inc AS (
    SELECT i.IsoWeek, SUM(i.NCases) AS NCases
    FROM genomics.vw_SormasWeeklyIncidence AS i
    GROUP BY i.IsoWeek
)
SELECT wk.IsoWeek, wk.IsoWeekStart, COALESCE(inc.NCases, 0) AS NCases
FROM wk
LEFT JOIN inc ON inc.IsoWeek = wk.IsoWeek
ORDER BY wk.IsoWeekStart;
