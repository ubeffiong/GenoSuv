-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: clin_symptoms_by_label  (Symptom profile by lineage (descriptive))
-- Serves catalog analytics: clin-symptoms-by-label
-- Output columns: Symptom, Lineage, NCases, NYes, ShareYes

WITH j AS (
    SELECT COALESCE(l.Lineage, l.RefGroup, 'none') AS Lineage, c.Fever, c.Headache, c.Bleeding, c.Vomiting, c.SoreThroat
    FROM genomics_restricted.vw_CaseGenomeLink AS l
    JOIN genomics.vw_SormasLassaCases AS c ON c.CaseId = l.MatchedCaseId
),
u AS (
    SELECT 'Fever' AS Symptom, j.Lineage, j.Fever AS V FROM j
    UNION ALL SELECT 'Headache', j.Lineage, j.Headache FROM j
    UNION ALL SELECT 'Bleeding', j.Lineage, j.Bleeding FROM j
    UNION ALL SELECT 'Vomiting', j.Lineage, j.Vomiting FROM j
    UNION ALL SELECT 'SoreThroat', j.Lineage, j.SoreThroat FROM j
)
SELECT u.Symptom, u.Lineage, COUNT(*) AS NCases, SUM(CASE WHEN u.V = 'YES' THEN 1 ELSE 0 END) AS NYes,
       ROUND(1.0E0 * SUM(CASE WHEN u.V = 'YES' THEN 1 ELSE 0 END) / COUNT(*), 6) AS ShareYes
FROM u
GROUP BY u.Symptom, u.Lineage
HAVING COUNT(*) >= 5
ORDER BY u.Symptom, u.Lineage;
