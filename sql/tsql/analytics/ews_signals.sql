-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: ews_signals  (Early-warning weeks flagged by GenoSuv)
-- Serves catalog analytics: ews-aberration, ews-active, ews-history
-- Output columns: Place, WeekStart, Method, Observed, UpperLimit, Signal

SELECT t.Place, t.WeekStart, t.Method, t.Observed, t.UpperLimit, t.Signal
FROM genomics.GenomicEarlyWarningSignals AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
ORDER BY t.WeekStart DESC, t.Place, t.Method;
