-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: phase_by_place  (Epidemic phase indicator by place (rule based))
-- Serves catalog analytics: phase-by-lga
-- Output columns: Place, NRecent, NPrior, Ratio, Phase

WITH wk AS (
    SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart
    FROM genomics.vw_GenomicDateMap AS d GROUP BY d.IsoWeek
),
rk AS (
    SELECT wk.IsoWeek, ROW_NUMBER() OVER (ORDER BY wk.IsoWeekStart) AS WeekNo FROM wk
),
mx AS (SELECT MAX(rk.WeekNo) AS Last FROM rk),
p AS (
    SELECT i.ResponsibleRegion AS Place,
           SUM(CASE WHEN rk.WeekNo BETWEEN mx.Last - 5 AND mx.Last - 2 THEN i.NCases ELSE 0 END) AS NRecent,
           SUM(CASE WHEN rk.WeekNo BETWEEN mx.Last - 9 AND mx.Last - 6 THEN i.NCases ELSE 0 END) AS NPrior
    FROM genomics.vw_SormasWeeklyIncidence AS i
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
