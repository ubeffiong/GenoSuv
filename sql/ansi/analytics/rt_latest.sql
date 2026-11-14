-- ANSI / SQLite dialect. Executed in tests (tests/test_davt_reference.py) against a synthetic bundle; the result equals the pure-Python reference.
-- The SQL Server version is the file with the same name under sql/tsql/ (translated, not executed).
-- Recipe: rt_latest  (Latest reproduction-number estimate per place and basis)
-- Serves catalog analytics: rt-sequenced, rt-table
-- Output columns: Place, Basis, WindowEnd, Rt, RtLo95, RtHi95, Provisional, Reading

WITH r AS (
    SELECT t.*, ROW_NUMBER() OVER (PARTITION BY t.RunId, t.Place, t.Basis ORDER BY t.WindowEnd DESC) AS rn
    FROM GenomicRtEstimates AS t
    WHERE t.IsCurrent = 1 AND t.IsDeleted = 0 AND t.Suppressed = 0
)
SELECT r.Place, r.Basis, r.WindowEnd, r.Rt, r.RtLo95, r.RtHi95, r.Provisional,
       CASE WHEN r.RtLo95 > 1 THEN 'interval above 1'
            WHEN r.RtHi95 < 1 THEN 'interval below 1'
            ELSE 'interval includes 1' END AS Reading
FROM r
WHERE r.rn = 1
ORDER BY r.Place, r.Basis;
