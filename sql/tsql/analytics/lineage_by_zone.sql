-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: lineage_by_zone  (Lineage by geopolitical zone)
-- Serves catalog analytics: own-lineage-place
-- Output columns: Zone, Label, NGenomes

SELECT COALESCE(pm.GeopoliticalZone, 'Pooled or unmatched') AS Zone, t.Label, SUM(t.NGenomes) AS NGenomes
FROM genomics.GenomicLineageByPeriod AS t
LEFT JOIN genomics.vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
GROUP BY COALESCE(pm.GeopoliticalZone, 'Pooled or unmatched'), t.Label
ORDER BY Zone, t.Label;
