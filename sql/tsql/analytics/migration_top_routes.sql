-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: migration_top_routes  (The best-supported movements between places on the tree)
-- Serves catalog analytics: tx-migration
-- Output columns: RunId, Segment, RankNo, FromPlace, ToPlace, ExpectedChanges

WITH r AS (
    SELECT t.RunId, t.Segment, t.FromPlace, t.ToPlace, t.ExpectedChanges,
           ROW_NUMBER() OVER (PARTITION BY t.RunId, t.Segment ORDER BY t.ExpectedChanges DESC, t.FromPlace, t.ToPlace) AS Rnk
    FROM genomics.GenomicPhylogeographyTransitions AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
)
SELECT r.RunId, r.Segment, r.Rnk AS RankNo, r.FromPlace, r.ToPlace, r.ExpectedChanges
FROM r
WHERE r.Rnk <= 3
ORDER BY r.RunId, r.Segment, r.Rnk;
