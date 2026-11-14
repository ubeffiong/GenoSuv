-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: demographics_age_sex  (Age and sex of sequenced cases)
-- Serves catalog analytics: equity-age, gen-age-sex-lineage
-- Output columns: AgeBand, Sex, NSequenced, Share

SELECT t.AgeBand, t.Sex, SUM(t.NSequenced) AS NSequenced,
       ROUND(1.0E0 * SUM(t.NSequenced) / SUM(SUM(t.NSequenced)) OVER (), 6) AS Share
FROM GenomicSequencedDemographics AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.AgeBand, t.Sex
ORDER BY t.AgeBand, t.Sex;
