-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: evolution_screens  (Reassortment and recombination screens (counts))
-- Serves catalog analytics: gen-evolution-screens
-- Output columns: Screen, Result, NTested, NResult, Share

SELECT t.Screen, t.Result, SUM(t.NTested) AS NTested, SUM(t.NResult) AS NResult,
       ROUND(1.0E0 * SUM(t.NResult) / SUM(t.NTested), 6) AS Share
FROM genomics.GenomicEvolutionScreenSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NTested > 0
GROUP BY t.Screen, t.Result
ORDER BY t.Screen, t.Result;
