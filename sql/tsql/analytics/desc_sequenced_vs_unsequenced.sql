-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: desc_sequenced_vs_unsequenced  (Sequenced against unsequenced reported cases: who is missing?)
-- Serves catalog analytics: desc-sequenced-vs-unsequenced
-- Output columns: Dimension, Level, NSequenced, NNotSequenced, ShareSequenced, ShareNotSequenced

WITH x AS (
    SELECT c.CaseId, c.AgeGroup, c.Sex, c.CaseOutcome,
           CASE WHEN EXISTS (SELECT 1 FROM genomics_restricted.vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM genomics.vw_SormasLassaCases AS c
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
