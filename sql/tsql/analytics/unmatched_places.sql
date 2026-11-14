-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: unmatched_places  (Places that do not line up between GenoSuv and SORMAS)
-- Serves catalog analytics: (a view used by other recipes)
-- Output columns: Issue, Place, NCases

SELECT u.Issue, u.Place, u.NCases
FROM genomics.vw_UnmatchedPlaces AS u
ORDER BY u.Issue, u.Place;
