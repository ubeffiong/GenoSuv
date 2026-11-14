-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: evolution_screens  (Reassortment and recombination screens (counts))
-- Serves catalog analytics: gen-evolution-screens
-- Output columns: Screen, Result, NTested, NResult, Share

SELECT t.Screen, t.Result, SUM(t.NTested) AS NTested, SUM(t.NResult) AS NResult,
       ROUND(1.0E0 * SUM(t.NResult) / SUM(t.NTested), 6) AS Share
FROM GenomicEvolutionScreenSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NTested > 0
GROUP BY t.Screen, t.Result
ORDER BY t.Screen, t.Result;
