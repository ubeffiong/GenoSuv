-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: dq_date_consistency  (Date logic across SORMAS: what is impossible?)
-- Serves catalog analytics: dq-date-consistency
-- Output columns: RuleName, NViolations, NChecked

SELECT 'onset_after_report' AS RuleName, SUM(CASE WHEN c.DateOfOnset > c.DateOfReport THEN 1 ELSE 0 END) AS NViolations, COUNT(*) AS NChecked
FROM genomics.vw_SormasLassaCases AS c WHERE c.DateOfOnset IS NOT NULL AND c.DateOfReport IS NOT NULL
UNION ALL
SELECT 'sample_before_onset', SUM(CASE WHEN c.DateSampleCollected < c.DateOfOnset THEN 1 ELSE 0 END), COUNT(*)
FROM genomics.vw_SormasLassaCases AS c WHERE c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
UNION ALL
SELECT 'sent_before_collected', SUM(CASE WHEN c.DateSentToLaboratory < c.DateSampleCollected THEN 1 ELSE 0 END), COUNT(*)
FROM genomics.vw_SormasLassaCases AS c WHERE c.DateSampleCollected IS NOT NULL AND c.DateSentToLaboratory IS NOT NULL
UNION ALL
SELECT 'received_before_sent', SUM(CASE WHEN c.DateReceivedInTheLaboratory < c.DateSentToLaboratory THEN 1 ELSE 0 END), COUNT(*)
FROM genomics.vw_SormasLassaCases AS c WHERE c.DateSentToLaboratory IS NOT NULL AND c.DateReceivedInTheLaboratory IS NOT NULL
UNION ALL
SELECT 'result_before_received', SUM(CASE WHEN c.PathogenTestDateResultReleased < c.DateReceivedInTheLaboratory THEN 1 ELSE 0 END), COUNT(*)
FROM genomics.vw_SormasLassaCases AS c WHERE c.DateReceivedInTheLaboratory IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL;
