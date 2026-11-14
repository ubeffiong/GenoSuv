-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: vw_GenomicDateMap  (Calendar day to month, ISO week, Sunday-start epi week and season)
-- Serves catalog analytics: (a view used by other recipes)

GO
CREATE OR ALTER VIEW genomics.vw_GenomicDateMap AS
SELECT t.DateKey, MAX(t.Month) AS Month, MAX(t.Quarter) AS Quarter, MAX(t.Year) AS Year,
       MAX(t.IsoWeek) AS IsoWeek, MAX(t.IsoWeekStart) AS IsoWeekStart,
       MAX(t.EpiWeekSun) AS EpiWeekSun, MAX(t.EpiWeekSunStart) AS EpiWeekSunStart,
       MAX(CAST(t.SeasonFlag AS INT)) AS SeasonFlag
FROM genomics.GenomicDimDate AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.DateKey;
GO
