-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: vw_GenomicDateMap  (Calendar day to month, ISO week, Sunday-start epi week and season)
-- Serves catalog analytics: (a view used by other recipes)

CREATE VIEW vw_GenomicDateMap AS
SELECT t.DateKey, MAX(t.Month) AS Month, MAX(t.Quarter) AS Quarter, MAX(t.Year) AS Year,
       MAX(t.IsoWeek) AS IsoWeek, MAX(t.IsoWeekStart) AS IsoWeekStart,
       MAX(t.EpiWeekSun) AS EpiWeekSun, MAX(t.EpiWeekSunStart) AS EpiWeekSunStart,
       MAX(CAST(t.SeasonFlag AS INT)) AS SeasonFlag
FROM GenomicDimDate AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.DateKey;
