-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: equity_sequencing_place  (Sequencing equity: coverage by SORMAS place over the whole period)
-- Serves catalog analytics: equity-sequencing
-- Output columns: Place, NCases, NSequencedVisible, CoverageLowerBound, Status

WITH seq AS (
    SELECT pm.SormasKey, SUM(t.NSequenced) AS NSequenced
    FROM genomics.GenomicSequencingByPeriodPlace AS t
    JOIN genomics.vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.Pooled = 0 AND pm.SormasKey IS NOT NULL
    GROUP BY pm.SormasKey
),
cs AS (
    SELECT LOWER(c.ResponsibleRegion) AS SormasKey, MAX(c.ResponsibleRegion) AS Place, COUNT(*) AS NCases
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY LOWER(c.ResponsibleRegion)
)
SELECT cs.Place, cs.NCases, COALESCE(seq.NSequenced, 0) AS NSequencedVisible,
       ROUND(1.0E0 * COALESCE(seq.NSequenced, 0) / cs.NCases, 6) AS CoverageLowerBound,
       CASE WHEN EXISTS (SELECT 1 FROM genomics.vw_GenomicPlaceMap AS p WHERE p.SormasKey = cs.SormasKey) THEN 'lower bound' ELSE 'no genomes sequenced' END AS Status
FROM cs
LEFT JOIN seq ON seq.SormasKey = cs.SormasKey
ORDER BY cs.Place;
