-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: vw_GenomicPlaceMap  (Genomic place keys mapped to SORMAS place names (lower case))
-- Serves catalog analytics: (a view used by other recipes)

GO
CREATE OR ALTER VIEW genomics.vw_GenomicPlaceMap AS
SELECT t.PlaceKey,
       MAX(LOWER(t.SormasName)) AS SormasKey,
       MAX(t.GeopoliticalZone)  AS GeopoliticalZone,
       MAX(t.MatchStatus)       AS MatchStatus
FROM genomics.GenomicDimPlace AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.PlaceKey;
GO
