-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: incidence_series  (Weekly reported incidence: the input of Rt, nowcast and early-warning methods)
-- Serves catalog analytics: rt-incidence, rt-nowcast-incidence
-- Output columns: IsoWeek, IsoWeekStart, NCases

WITH wk AS (
    SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart
    FROM vw_GenomicDateMap AS d
    GROUP BY d.IsoWeek
),
inc AS (
    SELECT i.IsoWeek, SUM(i.NCases) AS NCases
    FROM vw_SormasWeeklyIncidence AS i
    GROUP BY i.IsoWeek
)
SELECT wk.IsoWeek, wk.IsoWeekStart, COALESCE(inc.NCases, 0) AS NCases
FROM wk
LEFT JOIN inc ON inc.IsoWeek = wk.IsoWeek
ORDER BY wk.IsoWeekStart;
