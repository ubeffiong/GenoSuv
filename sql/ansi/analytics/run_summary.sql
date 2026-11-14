-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: run_summary  (Run summary: sequenced, passing QC and the pass share with its 95 % interval)
-- Serves catalog analytics: own-run-summary
-- Output columns: RunId, NSamples, NSequenced, NPass, PassShare, PassLo, PassHi

SELECT t.RunId, t.NSamples, t.NSequenced, t.NPass,
       ROUND(1.0E0 * t.NPass / t.NSequenced, 6) AS PassShare,
       ROUND((CASE WHEN (t.NSequenced) > 0 THEN (((1.0E0 * (t.NPass) / (t.NSequenced)) + 3.8416E0 / (2.0E0 * (t.NSequenced))) - 1.96E0 * SQRT((1.0E0 * (t.NPass) / (t.NSequenced)) * (1 - (1.0E0 * (t.NPass) / (t.NSequenced))) / (t.NSequenced) + 3.8416E0 / (4.0E0 * (t.NSequenced) * (t.NSequenced)))) / (1 + 3.8416E0 / (t.NSequenced)) END), 6) AS PassLo,
       ROUND((CASE WHEN (t.NSequenced) > 0 THEN (((1.0E0 * (t.NPass) / (t.NSequenced)) + 3.8416E0 / (2.0E0 * (t.NSequenced))) + 1.96E0 * SQRT((1.0E0 * (t.NPass) / (t.NSequenced)) * (1 - (1.0E0 * (t.NPass) / (t.NSequenced))) / (t.NSequenced) + 3.8416E0 / (4.0E0 * (t.NSequenced) * (t.NSequenced)))) / (1 + 3.8416E0 / (t.NSequenced)) END), 6) AS PassHi
FROM GenomicRunSummary AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NSequenced > 0
ORDER BY t.RunId;
