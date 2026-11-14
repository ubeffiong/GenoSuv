-- TRANSLATED FOR SQL SERVER, NOT EXECUTED: this project had no SQL Server. It is generated from the same source as the ANSI file next to it
-- (sql/ansi/...), which IS executed in tests against a synthetic bundle. Differences: see the translation table in genosuv/davt/sqlgen.py
-- and docs/davt/03_analytics_cookbook.md. Run the DAVT self-check (docs/davt/testdata/) against your database before trusting a number.
-- Recipe: rt_latest  (Latest reproduction-number estimate per place and basis)
-- Serves catalog analytics: rt-sequenced, rt-table
-- Output columns: Place, Basis, WindowEnd, Rt, RtLo95, RtHi95, Provisional, Reading

WITH r AS (
    SELECT t.*, ROW_NUMBER() OVER (PARTITION BY t.RunId, t.Place, t.Basis ORDER BY t.WindowEnd DESC) AS rn
    FROM genomics.GenomicRtEstimates AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
)
SELECT r.Place, r.Basis, r.WindowEnd, r.Rt, r.RtLo95, r.RtHi95, r.Provisional,
       CASE WHEN r.RtLo95 > 1 THEN 'interval above 1'
            WHEN r.RtHi95 < 1 THEN 'interval below 1'
            ELSE 'interval includes 1' END AS Reading
FROM r
WHERE r.rn = 1
ORDER BY r.Place, r.Basis;
