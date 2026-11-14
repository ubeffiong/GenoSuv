-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: own_rodent_exposure  (Rodent exposure of sequenced and unsequenced cases)
-- Serves catalog analytics: own-rodent-exposure
-- Output columns: Group, RodentsAroundHouse, NCases, Share

WITH x AS (
    SELECT c.RodentsAroundHouse,
           CASE WHEN EXISTS (SELECT 1 FROM genomics_restricted.vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 'sequenced' ELSE 'not sequenced' END AS GrpName
    FROM genomics.vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.RodentsAroundHouse IS NOT NULL
),
g AS (
    SELECT x.GrpName AS GroupName, x.RodentsAroundHouse, COUNT(*) AS NCases FROM x GROUP BY x.GrpName, x.RodentsAroundHouse
)
SELECT g.GroupName AS "Group", g.RodentsAroundHouse, g.NCases,
       ROUND(1.0E0 * g.NCases / SUM(g.NCases) OVER (PARTITION BY g.GroupName), 6) AS Share
FROM g
WHERE g.NCases >= 5
ORDER BY g.GroupName, g.RodentsAroundHouse;
