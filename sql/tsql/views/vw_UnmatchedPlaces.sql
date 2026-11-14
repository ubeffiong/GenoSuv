-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: vw_UnmatchedPlaces  (Places that do not line up between GenoSuv and SORMAS)
-- Serves catalog analytics: (a view used by other recipes)

GO
CREATE OR ALTER VIEW genomics.vw_UnmatchedPlaces AS
SELECT 'genomic_unmatched' AS Issue, p.PlaceKey AS Place, CAST(NULL AS INT) AS NCases
FROM genomics.vw_GenomicPlaceMap AS p
WHERE p.MatchStatus = 'unmatched'
UNION ALL
SELECT 'sormas_without_genomic' AS Issue, MAX(c.ResponsibleRegion) AS Place, COUNT(*) AS NCases
FROM genomics.vw_SormasLassaCases AS c
LEFT JOIN genomics.vw_GenomicPlaceMap AS p ON p.SormasKey = LOWER(c.ResponsibleRegion)
WHERE p.PlaceKey IS NULL AND c.CaseClassification <> 'NOT_A_CASE'
GROUP BY LOWER(c.ResponsibleRegion);
GO
