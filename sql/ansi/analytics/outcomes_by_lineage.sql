-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: outcomes_by_lineage  (Outcome among sequenced cases by lineage (descriptive))
-- Serves catalog analytics: own-outcomes
-- Output columns: Label, NKnown, NDied, DiedShare, DiedLo, DiedHi, UnknownShare

WITH o AS (
    SELECT t.Label,
           SUM(CASE WHEN t.Outcome <> 'Unknown' THEN t.NGenomes END) AS NKnown,
           COALESCE(SUM(CASE WHEN t.Outcome = 'Died' THEN t.NGenomes END), 0) AS NDied,
           COALESCE(SUM(CASE WHEN t.Outcome = 'Unknown' THEN t.NGenomes END), 0) AS NUnknown,
           SUM(t.NGenomes) AS NAll
    FROM GenomicOutcomeByLineage AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
    GROUP BY t.Label
)
SELECT o.Label, o.NKnown, o.NDied,
       ROUND(1.0E0 * o.NDied / o.NKnown, 6) AS DiedShare,
       ROUND((CASE WHEN (o.NKnown) > 0 THEN (((1.0E0 * (o.NDied) / (o.NKnown)) + 3.8416E0 / (2.0E0 * (o.NKnown))) - 1.96E0 * SQRT((1.0E0 * (o.NDied) / (o.NKnown)) * (1 - (1.0E0 * (o.NDied) / (o.NKnown))) / (o.NKnown) + 3.8416E0 / (4.0E0 * (o.NKnown) * (o.NKnown)))) / (1 + 3.8416E0 / (o.NKnown)) END), 6) AS DiedLo,
       ROUND((CASE WHEN (o.NKnown) > 0 THEN (((1.0E0 * (o.NDied) / (o.NKnown)) + 3.8416E0 / (2.0E0 * (o.NKnown))) + 1.96E0 * SQRT((1.0E0 * (o.NDied) / (o.NKnown)) * (1 - (1.0E0 * (o.NDied) / (o.NKnown))) / (o.NKnown) + 3.8416E0 / (4.0E0 * (o.NKnown) * (o.NKnown)))) / (1 + 3.8416E0 / (o.NKnown)) END), 6) AS DiedHi,
       ROUND(1.0E0 * o.NUnknown / o.NAll, 6) AS UnknownShare
FROM o
WHERE o.NKnown > 0
ORDER BY o.Label;
