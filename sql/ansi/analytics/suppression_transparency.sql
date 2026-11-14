-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: suppression_transparency  (What was pooled or withheld, and how much)
-- Serves catalog analytics: dq-suppression-transparency
-- Output columns: TableName, Rule, NCellsPooled, NCellsSuppressed, KAnonymity

SELECT t.TableName, t.[Rule], SUM(t.NCellsPooled) AS NCellsPooled, SUM(t.NCellsSuppressed) AS NCellsSuppressed, MAX(t.KAnonymity) AS KAnonymity
FROM GenomicSuppressionReport AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.TableName, t.[Rule]
ORDER BY t.TableName, t.[Rule];
