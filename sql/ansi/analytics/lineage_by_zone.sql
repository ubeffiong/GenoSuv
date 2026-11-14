-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: lineage_by_zone  (Lineage by geopolitical zone)
-- Serves catalog analytics: own-lineage-place
-- Output columns: Zone, Label, NGenomes

SELECT COALESCE(pm.GeopoliticalZone, 'Pooled or unmatched') AS Zone, t.Label, SUM(t.NGenomes) AS NGenomes
FROM GenomicLineageByPeriod AS t
LEFT JOIN vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY COALESCE(pm.GeopoliticalZone, 'Pooled or unmatched'), t.Label
ORDER BY Zone, t.Label;
