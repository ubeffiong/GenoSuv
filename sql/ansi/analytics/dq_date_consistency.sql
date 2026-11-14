-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: dq_date_consistency  (Date logic across SORMAS: what is impossible?)
-- Serves catalog analytics: dq-date-consistency
-- Output columns: RuleName, NViolations, NChecked

SELECT 'onset_after_report' AS RuleName, SUM(CASE WHEN c.DateOfOnset > c.DateOfReport THEN 1 ELSE 0 END) AS NViolations, COUNT(*) AS NChecked
FROM vw_SormasLassaCases AS c WHERE c.DateOfOnset IS NOT NULL AND c.DateOfReport IS NOT NULL
UNION ALL
SELECT 'sample_before_onset', SUM(CASE WHEN c.DateSampleCollected < c.DateOfOnset THEN 1 ELSE 0 END), COUNT(*)
FROM vw_SormasLassaCases AS c WHERE c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
UNION ALL
SELECT 'sent_before_collected', SUM(CASE WHEN c.DateSentToLaboratory < c.DateSampleCollected THEN 1 ELSE 0 END), COUNT(*)
FROM vw_SormasLassaCases AS c WHERE c.DateSampleCollected IS NOT NULL AND c.DateSentToLaboratory IS NOT NULL
UNION ALL
SELECT 'received_before_sent', SUM(CASE WHEN c.DateReceivedInTheLaboratory < c.DateSentToLaboratory THEN 1 ELSE 0 END), COUNT(*)
FROM vw_SormasLassaCases AS c WHERE c.DateSentToLaboratory IS NOT NULL AND c.DateReceivedInTheLaboratory IS NOT NULL
UNION ALL
SELECT 'result_before_received', SUM(CASE WHEN c.PathogenTestDateResultReleased < c.DateReceivedInTheLaboratory THEN 1 ELSE 0 END), COUNT(*)
FROM vw_SormasLassaCases AS c WHERE c.DateReceivedInTheLaboratory IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL;
