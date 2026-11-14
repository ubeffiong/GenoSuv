-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: clin_symptoms_by_label  (Symptom profile by lineage (descriptive))
-- Serves catalog analytics: clin-symptoms-by-label
-- Output columns: Symptom, Lineage, NCases, NYes, ShareYes

WITH j AS (
    SELECT COALESCE(l.Lineage, l.RefGroup, 'none') AS Lineage, c.Fever, c.Headache, c.Bleeding, c.Vomiting, c.SoreThroat
    FROM vw_CaseGenomeLink AS l
    JOIN vw_SormasLassaCases AS c ON c.CaseId = l.MatchedCaseId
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
