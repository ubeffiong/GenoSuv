-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: reporting_delay_cdf  (How quickly cases are reported: share reported within d days of onset)
-- Serves catalog analytics: time-reporting-completeness
-- Output columns: WithinDays, NReportedWithin, NAll, Share

WITH d AS (
    SELECT CAST(ROUND(julianday(c.DateOfReport) - julianday(c.DateOfOnset)) AS INTEGER) AS Delay
    FROM vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND CAST(ROUND(julianday(c.DateOfReport) - julianday(c.DateOfOnset)) AS INTEGER) >= 0
),
days AS (
    SELECT 0 AS D UNION ALL SELECT 1 UNION ALL SELECT 2 UNION ALL SELECT 3 UNION ALL SELECT 4 UNION ALL SELECT 5 UNION ALL SELECT 6 UNION ALL SELECT 7
    UNION ALL SELECT 8 UNION ALL SELECT 9 UNION ALL SELECT 10 UNION ALL SELECT 11 UNION ALL SELECT 12 UNION ALL SELECT 13 UNION ALL SELECT 14
)
SELECT days.D AS WithinDays,
       SUM(CASE WHEN d.Delay <= days.D THEN 1 ELSE 0 END) AS NReportedWithin,
       COUNT(*) AS NAll,
       ROUND(1.0E0 * SUM(CASE WHEN d.Delay <= days.D THEN 1 ELSE 0 END) / COUNT(*), 6) AS Share
FROM days CROSS JOIN d
GROUP BY days.D
ORDER BY days.D;
