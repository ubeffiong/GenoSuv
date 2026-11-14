-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: coverage_share_of_cases  (Share of reported cases that were sequenced, by month and place)
-- Serves catalog analytics: spread-share-of-cases
-- Output columns: Period, Place, NSequenced, NCases, Coverage, CoverageLo, CoverageHi

WITH seq AS (
    SELECT t.Period, pm.SormasKey, MAX(t.Place) AS Place, SUM(t.NSequenced) AS NSequenced
    FROM GenomicSequencingByPeriodPlace AS t
    JOIN vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.Pooled = 0 AND pm.SormasKey IS NOT NULL
    GROUP BY t.Period, pm.SormasKey
),
cs AS (
    SELECT substr(c.EpiDate, 1, 7) AS Period, LOWER(c.ResponsibleRegion) AS SormasKey, COUNT(*) AS NCases
    FROM vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY substr(c.EpiDate, 1, 7), LOWER(c.ResponsibleRegion)
)
SELECT seq.Period, seq.Place, seq.NSequenced, cs.NCases,
       ROUND(1.0E0 * seq.NSequenced / cs.NCases, 6) AS Coverage,
       ROUND((CASE WHEN (cs.NCases) > 0 THEN (((1.0E0 * (seq.NSequenced) / (cs.NCases)) + 3.8416E0 / (2.0E0 * (cs.NCases))) - 1.96E0 * SQRT((1.0E0 * (seq.NSequenced) / (cs.NCases)) * (1 - (1.0E0 * (seq.NSequenced) / (cs.NCases))) / (cs.NCases) + 3.8416E0 / (4.0E0 * (cs.NCases) * (cs.NCases)))) / (1 + 3.8416E0 / (cs.NCases)) END), 6) AS CoverageLo,
       ROUND((CASE WHEN (cs.NCases) > 0 THEN (((1.0E0 * (seq.NSequenced) / (cs.NCases)) + 3.8416E0 / (2.0E0 * (cs.NCases))) + 1.96E0 * SQRT((1.0E0 * (seq.NSequenced) / (cs.NCases)) * (1 - (1.0E0 * (seq.NSequenced) / (cs.NCases))) / (cs.NCases) + 3.8416E0 / (4.0E0 * (cs.NCases) * (cs.NCases)))) / (1 + 3.8416E0 / (cs.NCases)) END), 6) AS CoverageHi
FROM seq
JOIN cs ON cs.Period = seq.Period AND cs.SormasKey = seq.SormasKey
WHERE cs.NCases >= 5
ORDER BY seq.Period, seq.Place;
