-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: coverage_share_of_cases  (Share of reported cases that were sequenced, by month and place)
-- Serves catalog analytics: spread-share-of-cases
-- Output columns: Period, Place, NSequenced, NCases, Coverage, CoverageLo, CoverageHi

WITH seq AS (
    SELECT t.Period, pm.SormasKey, MAX(t.Place) AS Place, SUM(t.NSequenced) AS NSequenced
    FROM genomics.GenomicSequencingByPeriodPlace AS t
    JOIN genomics.vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.Pooled = 0 AND pm.SormasKey IS NOT NULL
    GROUP BY t.Period, pm.SormasKey
),
cs AS (
    SELECT CONVERT(char(7), c.EpiDate, 23) AS Period, LOWER(c.ResponsibleRegion) AS SormasKey, COUNT(*) AS NCases
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY CONVERT(char(7), c.EpiDate, 23), LOWER(c.ResponsibleRegion)
)
SELECT seq.Period, seq.Place, seq.NSequenced, cs.NCases,
       ROUND(1.0E0 * seq.NSequenced / cs.NCases, 6) AS Coverage,
       ROUND((CASE WHEN (cs.NCases) > 0 THEN (((1.0E0 * (seq.NSequenced) / (cs.NCases)) + 3.8416E0 / (2.0E0 * (cs.NCases))) - 1.96E0 * SQRT((1.0E0 * (seq.NSequenced) / (cs.NCases)) * (1 - (1.0E0 * (seq.NSequenced) / (cs.NCases))) / (cs.NCases) + 3.8416E0 / (4.0E0 * (cs.NCases) * (cs.NCases)))) / (1 + 3.8416E0 / (cs.NCases)) END), 6) AS CoverageLo,
       ROUND((CASE WHEN (cs.NCases) > 0 THEN (((1.0E0 * (seq.NSequenced) / (cs.NCases)) + 3.8416E0 / (2.0E0 * (cs.NCases))) + 1.96E0 * SQRT((1.0E0 * (seq.NSequenced) / (cs.NCases)) * (1 - (1.0E0 * (seq.NSequenced) / (cs.NCases))) / (cs.NCases) + 3.8416E0 / (4.0E0 * (cs.NCases) * (cs.NCases)))) / (1 + 3.8416E0 / (cs.NCases)) END), 6) AS CoverageHi
FROM seq
JOIN cs ON cs.Period = seq.Period AND cs.SormasKey = seq.SormasKey
WHERE cs.NCases >= 5
ORDER BY seq.Period, seq.Place;
