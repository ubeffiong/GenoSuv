-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: vw_UnmatchedPlaces  (Places that do not line up between GenoSuv and SORMAS)
-- Serves catalog analytics: (a view used by other recipes)

CREATE VIEW vw_UnmatchedPlaces AS
SELECT 'genomic_unmatched' AS Issue, p.PlaceKey AS Place, CAST(NULL AS INT) AS NCases
FROM vw_GenomicPlaceMap AS p
WHERE p.MatchStatus = 'unmatched'
UNION ALL
SELECT 'sormas_without_genomic' AS Issue, MAX(c.ResponsibleRegion) AS Place, COUNT(*) AS NCases
FROM vw_SormasLassaCases AS c
LEFT JOIN vw_GenomicPlaceMap AS p ON p.SormasKey = LOWER(c.ResponsibleRegion)
WHERE p.PlaceKey IS NULL AND c.CaseClassification <> 'NOT_A_CASE'
GROUP BY LOWER(c.ResponsibleRegion);
