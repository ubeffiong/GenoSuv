-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: ews_sormas_rules  (Early-warning rule on reported weekly cases (EARS C2 style))
-- Serves catalog analytics: ews-weekly-rules
-- Output columns: IsoWeek, NCases, BaselineMean, Threshold, Signal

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
    SELECT b.IsoWeek, b.IsoWeekStart, b.NCases, b.M,
           CASE WHEN b.M2 - b.M * b.M > 0 THEN SQRT(b.M2 - b.M * b.M) ELSE 0.0E0 END AS Sd,
           SQRT(CASE WHEN b.M > 1 THEN b.M ELSE 1.0E0 END) AS PoisSd
    FROM b WHERE b.NB = 7
)
SELECT t.IsoWeek, t.NCases, ROUND(t.M, 6) AS BaselineMean,
       ROUND(t.M + 3.0E0 * CASE WHEN t.Sd > t.PoisSd THEN t.Sd ELSE t.PoisSd END, 6) AS Threshold,
       CASE WHEN t.NCases >= 5 AND t.NCases > t.M + 3.0E0 * CASE WHEN t.Sd > t.PoisSd THEN t.Sd ELSE t.PoisSd END THEN 1 ELSE 0 END AS Signal
FROM t
ORDER BY t.IsoWeekStart;
