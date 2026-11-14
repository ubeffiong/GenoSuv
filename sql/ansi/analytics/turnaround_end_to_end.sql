-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: turnaround_end_to_end  (Time from onset to a sequenced genome (by stage))
-- Serves catalog analytics: time-end-to-end
-- Output columns: Stage, NMonths, TotalSamples, ApproxMedianDays, MaxP90Days

SELECT t.Stage, COUNT(*) AS NMonths, SUM(t.NSamples) AS TotalSamples,
       ROUND(1.0E0 * SUM(t.NSamples * t.MedianDays) / SUM(t.NSamples), 6) AS ApproxMedianDays,
       MAX(t.P90Days) AS MaxP90Days
FROM GenomicTurnaroundStages AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NSamples > 0
GROUP BY t.Stage
ORDER BY t.Stage;
