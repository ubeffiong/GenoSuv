-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: demographics_age_sex  (Age and sex of sequenced cases)
-- Serves catalog analytics: equity-age, gen-age-sex-lineage
-- Output columns: AgeBand, Sex, NSequenced, Share

SELECT t.AgeBand, t.Sex, SUM(t.NSequenced) AS NSequenced,
       ROUND(1.0E0 * SUM(t.NSequenced) / SUM(SUM(t.NSequenced)) OVER (), 6) AS Share
FROM genomics.GenomicSequencedDemographics AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY t.AgeBand, t.Sex
ORDER BY t.AgeBand, t.Sex;
