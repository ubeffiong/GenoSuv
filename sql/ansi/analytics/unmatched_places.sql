-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: unmatched_places  (Places that do not line up between GenoSuv and SORMAS)
-- Serves catalog analytics: (a view used by other recipes)
-- Output columns: Issue, Place, NCases

SELECT u.Issue, u.Place, u.NCases
FROM vw_UnmatchedPlaces AS u
ORDER BY u.Issue, u.Place;
