-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: vw_GenomicPlaceMap  (Genomic place keys mapped to SORMAS place names (lower case))
-- Serves catalog analytics: (a view used by other recipes)

CREATE VIEW vw_GenomicPlaceMap AS
SELECT t.PlaceKey,
       MAX(LOWER(t.SormasName)) AS SormasKey,
       MAX(t.GeopoliticalZone)  AS GeopoliticalZone,
       MAX(t.MatchStatus)       AS MatchStatus
FROM GenomicDimPlace AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.PlaceKey;
