-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: diversity_divergence  (Diversity and divergence by group)
-- Serves catalog analytics: own-diversity, gen-divergence
-- Output columns: Segment, GroupLabel, NGenomes, PiPerSite, TajimasD, MedianContainment

SELECT d.Segment, d.GroupLabel, d.NGenomes, d.PiPerSite, d.TajimasD, v.MedianContainment
FROM GenomicDiversityByGroup AS d
LEFT JOIN GenomicDivergenceFromReference AS v
       ON v.RunId = d.RunId AND v.Segment = d.Segment AND v.Label = d.GroupLabel AND v.IsCurrent = 1 AND v.IsDeleted = 0
WHERE d.IsCurrent = 1 AND d.IsDeleted = 0 AND d.Suppressed = 0
ORDER BY d.Segment, d.GroupLabel;
