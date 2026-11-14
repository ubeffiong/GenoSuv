-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: ews_signals  (Early-warning weeks flagged by GenoSuv)
-- Serves catalog analytics: ews-aberration, ews-active, ews-history
-- Output columns: Place, WeekStart, Method, Observed, UpperLimit, Signal

SELECT t.Place, t.WeekStart, t.Method, t.Observed, t.UpperLimit, t.Signal
FROM GenomicEarlyWarningSignals AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
ORDER BY t.WeekStart DESC, t.Place, t.Method;
