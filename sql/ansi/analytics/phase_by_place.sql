-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: phase_by_place  (Epidemic phase indicator by place (rule based))
-- Serves catalog analytics: phase-by-lga
-- Output columns: Place, NRecent, NPrior, Ratio, Phase

WITH wk AS (
    SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart
    FROM vw_GenomicDateMap AS d GROUP BY d.IsoWeek
),
rk AS (
    SELECT wk.IsoWeek, ROW_NUMBER() OVER (ORDER BY wk.IsoWeekStart) AS WeekNo FROM wk
),
mx AS (SELECT MAX(rk.WeekNo) AS Last FROM rk),
p AS (
    SELECT i.ResponsibleRegion AS Place,
           SUM(CASE WHEN rk.WeekNo BETWEEN mx.Last - 5 AND mx.Last - 2 THEN i.NCases ELSE 0 END) AS NRecent,
           SUM(CASE WHEN rk.WeekNo BETWEEN mx.Last - 9 AND mx.Last - 6 THEN i.NCases ELSE 0 END) AS NPrior
    FROM vw_SormasWeeklyIncidence AS i
    JOIN rk ON rk.IsoWeek = i.IsoWeek
    CROSS JOIN mx
    GROUP BY i.ResponsibleRegion
)
SELECT p.Place, p.NRecent, p.NPrior,
       ROUND(1.0E0 * p.NRecent / NULLIF(p.NPrior, 0), 6) AS Ratio,
       CASE WHEN p.NRecent + p.NPrior < 10 THEN 'too few'
            WHEN p.NPrior = 0 THEN 'growing'
            WHEN 1.0E0 * p.NRecent / p.NPrior >= 1.25 THEN 'growing'
            WHEN 1.0E0 * p.NRecent / p.NPrior <= 0.8 THEN 'declining'
            ELSE 'plateau' END AS Phase
FROM p
ORDER BY p.Place;
