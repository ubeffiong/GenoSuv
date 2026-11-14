-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: desc_sequenced_vs_unsequenced  (Sequenced against unsequenced reported cases: who is missing?)
-- Serves catalog analytics: desc-sequenced-vs-unsequenced
-- Output columns: Dimension, Level, NSequenced, NNotSequenced, ShareSequenced, ShareNotSequenced

WITH x AS (
    SELECT c.CaseId, c.AgeGroup, c.Sex, c.CaseOutcome,
           CASE WHEN EXISTS (SELECT 1 FROM vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
),
u AS (
    SELECT 'AgeGroup' AS Dimension, x.AgeGroup AS Level, x.Seq FROM x
    UNION ALL SELECT 'Sex', x.Sex, x.Seq FROM x
    UNION ALL SELECT 'CaseOutcome', x.CaseOutcome, x.Seq FROM x
),
g AS (
    SELECT u.Dimension, u.Level, SUM(u.Seq) AS NSequenced, SUM(1 - u.Seq) AS NNotSequenced
    FROM u GROUP BY u.Dimension, u.Level
)
SELECT g.Dimension, g.Level, g.NSequenced, g.NNotSequenced,
       ROUND(1.0E0 * g.NSequenced / SUM(g.NSequenced) OVER (PARTITION BY g.Dimension), 6) AS ShareSequenced,
       ROUND(1.0E0 * g.NNotSequenced / SUM(g.NNotSequenced) OVER (PARTITION BY g.Dimension), 6) AS ShareNotSequenced
FROM g
WHERE g.NSequenced >= 5 AND g.NNotSequenced >= 5
ORDER BY g.Dimension, g.Level;
