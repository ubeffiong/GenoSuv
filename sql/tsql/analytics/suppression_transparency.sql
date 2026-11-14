-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: suppression_transparency  (What was pooled or withheld, and how much)
-- Serves catalog analytics: dq-suppression-transparency
-- Output columns: TableName, Rule, NCellsPooled, NCellsSuppressed, KAnonymity

SELECT t.TableName, t.[Rule], SUM(t.NCellsPooled) AS NCellsPooled, SUM(t.NCellsSuppressed) AS NCellsSuppressed, MAX(t.KAnonymity) AS KAnonymity
FROM genomics.GenomicSuppressionReport AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.TableName, t.[Rule]
ORDER BY t.TableName, t.[Rule];
