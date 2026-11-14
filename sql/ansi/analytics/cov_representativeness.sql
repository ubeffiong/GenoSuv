-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: cov_representativeness  (Are sequenced cases like all reported cases? (age and sex))
-- Serves catalog analytics: cov-representativeness
-- Output columns: AgeBand, Sex, NSequenced, ShareSequenced, NCases, ShareCases, DiffPoints

WITH g AS (
    SELECT t.AgeBand, LOWER(substr(t.Sex, 1, 1)) AS SexKey, SUM(t.NSequenced) AS NSequenced
    FROM GenomicSequencedDemographics AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.AgeBand, LOWER(substr(t.Sex, 1, 1))
),
cs AS (
    SELECT c.AgeGroup AS AgeBand, LOWER(substr(c.Sex, 1, 1)) AS SexKey, COUNT(*) AS NCases
    FROM vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY c.AgeGroup, LOWER(substr(c.Sex, 1, 1))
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
