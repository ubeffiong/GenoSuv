-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: diversity_divergence  (Diversity and divergence by group)
-- Serves catalog analytics: own-diversity, gen-divergence
-- Output columns: Segment, GroupLabel, NGenomes, PiPerSite, TajimasD, MedianContainment

SELECT d.Segment, d.GroupLabel, d.NGenomes, d.PiPerSite, d.TajimasD, v.MedianContainment
FROM genomics.GenomicDiversityByGroup AS d
LEFT JOIN genomics.GenomicDivergenceFromReference AS v
       ON v.RunId = d.RunId AND v.Segment = d.Segment AND v.Label = d.GroupLabel AND v.IsCurrent = 1 AND v.IsDeleted = 0
WHERE d.IsCurrent = 1 AND d.IsDeleted = 0 AND d.Suppressed = 0
ORDER BY d.Segment, d.GroupLabel;
