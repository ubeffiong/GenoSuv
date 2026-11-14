-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: ews_lead_time  (Lead time of the genomic signal over the reported-cases signal)
-- Serves catalog analytics: ews-lead-time
-- Output columns: FirstGenomicSignalWeek, FirstReportedSignalWeek, LeadDays

WITH inc AS (
    SELECT wk.IsoWeek, wk.IsoWeekStart, COALESCE(s.NCases, 0) AS NCases
    FROM (SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart FROM genomics.vw_GenomicDateMap AS d GROUP BY d.IsoWeek) AS wk
    LEFT JOIN (SELECT i.IsoWeek, SUM(i.NCases) AS NCases FROM genomics.vw_SormasWeeklyIncidence AS i GROUP BY i.IsoWeek) AS s ON s.IsoWeek = wk.IsoWeek
),
b AS (
    SELECT inc.IsoWeek, inc.IsoWeekStart, inc.NCases,
           COUNT(*) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS NB,
           AVG(1.0E0 * inc.NCases) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS M,
           AVG(1.0E0 * inc.NCases * inc.NCases) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS M2
    FROM inc
),
t AS (
    SELECT b.IsoWeekStart, b.NCases, b.M,
           CASE WHEN b.M2 - b.M * b.M > 0 THEN SQRT(b.M2 - b.M * b.M) ELSE 0.0E0 END AS Sd,
           SQRT(CASE WHEN b.M > 1 THEN b.M ELSE 1.0E0 END) AS PoisSd
    FROM b WHERE b.NB = 7
),
rep AS (
    SELECT MIN(t.IsoWeekStart) AS FirstReported
    FROM t
    WHERE t.NCases >= 5 AND t.NCases > t.M + 3.0E0 * CASE WHEN t.Sd > t.PoisSd THEN t.Sd ELSE t.PoisSd END
),
gen AS (
    SELECT MIN(g.WeekStart) AS FirstGenomic
    FROM genomics.GenomicEarlyWarningSignals AS g
    WHERE g.IsCurrent = 1 AND g.IsDeleted = 0 AND g.Suppressed = 0 AND g.Signal = 1
)
SELECT gen.FirstGenomic AS FirstGenomicSignalWeek, rep.FirstReported AS FirstReportedSignalWeek,
       DATEDIFF(day, gen.FirstGenomic, rep.FirstReported) AS LeadDays
FROM gen CROSS JOIN rep
WHERE gen.FirstGenomic IS NOT NULL AND rep.FirstReported IS NOT NULL;
