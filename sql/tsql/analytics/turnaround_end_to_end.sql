-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: turnaround_end_to_end  (Time from onset to a sequenced genome (by stage))
-- Serves catalog analytics: time-end-to-end
-- Output columns: Stage, NMonths, TotalSamples, ApproxMedianDays, MaxP90Days

SELECT t.Stage, COUNT(*) AS NMonths, SUM(t.NSamples) AS TotalSamples,
       ROUND(1.0E0 * SUM(t.NSamples * t.MedianDays) / SUM(t.NSamples), 6) AS ApproxMedianDays,
       MAX(t.P90Days) AS MaxP90Days
FROM genomics.GenomicTurnaroundStages AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NSamples > 0
GROUP BY t.Stage
ORDER BY t.Stage;
