-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: cov_representativeness  (Are sequenced cases like all reported cases? (age and sex))
-- Serves catalog analytics: cov-representativeness
-- Output columns: AgeBand, Sex, NSequenced, ShareSequenced, NCases, ShareCases, DiffPoints

WITH g AS (
    SELECT t.AgeBand, LOWER(LEFT(t.Sex, 1)) AS SexKey, SUM(t.NSequenced) AS NSequenced
    FROM genomics.GenomicSequencedDemographics AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.AgeBand, LOWER(LEFT(t.Sex, 1))
),
cs AS (
    SELECT c.AgeGroup AS AgeBand, LOWER(LEFT(c.Sex, 1)) AS SexKey, COUNT(*) AS NCases
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY c.AgeGroup, LOWER(LEFT(c.Sex, 1))
)
SELECT g.AgeBand, g.SexKey AS Sex, g.NSequenced,
       ROUND(1.0E0 * g.NSequenced / SUM(g.NSequenced) OVER (), 6) AS ShareSequenced,
       cs.NCases,
       ROUND(1.0E0 * cs.NCases / SUM(cs.NCases) OVER (), 6) AS ShareCases,
       ROUND(100.0E0 * (1.0E0 * g.NSequenced / SUM(g.NSequenced) OVER () - 1.0E0 * cs.NCases / SUM(cs.NCases) OVER ()), 6) AS DiffPoints
FROM g
JOIN cs ON cs.AgeBand = g.AgeBand AND cs.SexKey = g.SexKey
WHERE cs.NCases >= 5
ORDER BY g.AgeBand, g.SexKey;
