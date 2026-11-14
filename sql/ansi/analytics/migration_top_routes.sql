-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: migration_top_routes  (The best-supported movements between places on the tree)
-- Serves catalog analytics: tx-migration
-- Output columns: RunId, Segment, RankNo, FromPlace, ToPlace, ExpectedChanges

WITH r AS (
    SELECT t.RunId, t.Segment, t.FromPlace, t.ToPlace, t.ExpectedChanges,
           ROW_NUMBER() OVER (PARTITION BY t.RunId, t.Segment ORDER BY t.ExpectedChanges DESC, t.FromPlace, t.ToPlace) AS Rnk
    FROM GenomicPhylogeographyTransitions AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
)
SELECT r.RunId, r.Segment, r.Rnk AS RankNo, r.FromPlace, r.ToPlace, r.ExpectedChanges
FROM r
WHERE r.Rnk <= 3
ORDER BY r.RunId, r.Segment, r.Rnk;
