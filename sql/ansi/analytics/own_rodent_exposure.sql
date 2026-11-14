-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: own_rodent_exposure  (Rodent exposure of sequenced and unsequenced cases)
-- Serves catalog analytics: own-rodent-exposure
-- Output columns: Group, RodentsAroundHouse, NCases, Share

WITH x AS (
    SELECT c.RodentsAroundHouse,
           CASE WHEN EXISTS (SELECT 1 FROM vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 'sequenced' ELSE 'not sequenced' END AS GrpName
    FROM vw_SormasLassaCases AS c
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
