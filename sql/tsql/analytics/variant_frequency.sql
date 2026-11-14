-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: variant_frequency  (Amino-acid substitution frequency by quarter)
-- Serves catalog analytics: escape-baseline, escape-log
-- Output columns: Period, Variant, NGenomes, NCarriers, Frequency, Lo95, Hi95

SELECT t.Period, t.Variant, SUM(t.NGenomes) AS NGenomes, SUM(t.NCarriers) AS NCarriers,
       ROUND(1.0E0 * SUM(t.NCarriers) / SUM(t.NGenomes), 6) AS Frequency,
       ROUND((CASE WHEN (SUM(t.NGenomes)) > 0 THEN (((1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes))) + 3.8416E0 / (2.0E0 * (SUM(t.NGenomes)))) - 1.96E0 * SQRT((1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes))) * (1 - (1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes)))) / (SUM(t.NGenomes)) + 3.8416E0 / (4.0E0 * (SUM(t.NGenomes)) * (SUM(t.NGenomes))))) / (1 + 3.8416E0 / (SUM(t.NGenomes))) END), 6) AS Lo95,
       ROUND((CASE WHEN (SUM(t.NGenomes)) > 0 THEN (((1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes))) + 3.8416E0 / (2.0E0 * (SUM(t.NGenomes)))) + 1.96E0 * SQRT((1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes))) * (1 - (1.0E0 * (SUM(t.NCarriers)) / (SUM(t.NGenomes)))) / (SUM(t.NGenomes)) + 3.8416E0 / (4.0E0 * (SUM(t.NGenomes)) * (SUM(t.NGenomes))))) / (1 + 3.8416E0 / (SUM(t.NGenomes))) END), 6) AS Hi95
FROM genomics.GenomicVariantFrequencyByPeriod AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0 AND t.NGenomes > 0
GROUP BY t.Period, t.Variant
ORDER BY t.Variant, t.Period;
