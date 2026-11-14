-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: dq_sormas_id_match  (Share of genomic results that matched a SORMAS case)
-- Serves catalog analytics: dq-sormas-id-match
-- Output columns: RunId, CaseKeyKind, NResults, NMatched, ShareMatched, MatchLo, MatchHi

SELECT m.RunId, m.CaseKeyKind, m.NResults, m.NMatched,
       ROUND(m.ShareMatched, 6) AS ShareMatched,
       ROUND((CASE WHEN (m.NResults) > 0 THEN (((1.0E0 * (m.NMatched) / (m.NResults)) + 3.8416E0 / (2.0E0 * (m.NResults))) - 1.96E0 * SQRT((1.0E0 * (m.NMatched) / (m.NResults)) * (1 - (1.0E0 * (m.NMatched) / (m.NResults))) / (m.NResults) + 3.8416E0 / (4.0E0 * (m.NResults) * (m.NResults)))) / (1 + 3.8416E0 / (m.NResults)) END), 6) AS MatchLo,
       ROUND((CASE WHEN (m.NResults) > 0 THEN (((1.0E0 * (m.NMatched) / (m.NResults)) + 3.8416E0 / (2.0E0 * (m.NResults))) + 1.96E0 * SQRT((1.0E0 * (m.NMatched) / (m.NResults)) * (1 - (1.0E0 * (m.NMatched) / (m.NResults))) / (m.NResults) + 3.8416E0 / (4.0E0 * (m.NResults) * (m.NResults)))) / (1 + 3.8416E0 / (m.NResults)) END), 6) AS MatchHi
FROM genomics_restricted.vw_KeyMatchRate AS m
ORDER BY m.RunId, m.CaseKeyKind;
