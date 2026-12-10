-- Is death associated with one lineage, after allowing for age group and sex? Mantel-Haenszel odds ratio of death, lineage @Lineage versus all other lineages,
-- stratified by SORMAS AgeGroup x Sex (Robins-Breslow-Greenland 95 percent interval). SECURE SIDE: returns one aggregate row, safe to show only when Publishable = 1.
-- Association only: it does not adjust for treatment, delay to presentation or care quality, and the sequenced cases are not all cases (see 04). Needs 00.
-- Outcome values: death = Deceased / Dead / Died; survival = Recovered / Alive / Discharged. Edit the two lists to your SORMAS values; other outcomes are excluded.
DECLARE @Lineage NVARCHAR(128) = N'III', @K INT = 5;
WITH x AS (
    SELECT v.Lineage, c.AgeGroup, c.Sex,
           CASE WHEN c.CaseOutcome IN ('Deceased', 'Dead', 'Died', 'DECEASED') THEN 1
                WHEN c.CaseOutcome IN ('Recovered', 'Alive', 'Discharged', 'RECOVERED') THEN 0 END AS Died,
           CASE WHEN v.Lineage = @Lineage THEN 1 ELSE 0 END AS Exposed
    FROM genomics_restricted.vw_LinkedCases AS v
    JOIN dbo.SORMASIndividualCases AS c ON c.CaseId = v.CaseId
    WHERE v.Lineage IS NOT NULL AND v.GenomeStatus IN ('PASS', 'PARTIAL')
), s AS (
    SELECT AgeGroup, Sex,
           SUM(CASE WHEN Exposed = 1 AND Died = 1 THEN 1 ELSE 0 END) AS a, SUM(CASE WHEN Exposed = 1 AND Died = 0 THEN 1 ELSE 0 END) AS b,
           SUM(CASE WHEN Exposed = 0 AND Died = 1 THEN 1 ELSE 0 END) AS c, SUM(CASE WHEN Exposed = 0 AND Died = 0 THEN 1 ELSE 0 END) AS d
    FROM x WHERE Died IS NOT NULL GROUP BY AgeGroup, Sex
), t AS (
    SELECT *, CAST(a + b + c + d AS FLOAT) AS n FROM s WHERE a + b + c + d > 0
), q AS (
    SELECT SUM(a + b) AS NExposed, SUM(a) AS NExposedDead, SUM(c + d) AS NOther, SUM(c) AS NOtherDead, COUNT(*) AS NStrata,
           SUM(a * d / n) AS R, SUM(b * c / n) AS S,
           SUM((a + d) / n * (a * d / n)) AS PR, SUM((a + d) / n * (b * c / n) + (b + c) / n * (a * d / n)) AS PSQR, SUM((b + c) / n * (b * c / n)) AS QS
    FROM t
)
SELECT @Lineage AS Lineage, NExposed, NExposedDead, NOther, NOtherDead, NStrata,
       R / NULLIF(S, 0) AS MantelHaenszelOR,
       EXP(LOG(R / NULLIF(S, 0)) - 1.96 * SQRT(PR / (2 * R * R) + PSQR / (2 * R * S) + QS / (2 * S * S))) AS Lo95,
       EXP(LOG(R / NULLIF(S, 0)) + 1.96 * SQRT(PR / (2 * R * R) + PSQR / (2 * R * S) + QS / (2 * S * S))) AS Hi95,
       CASE WHEN NExposed >= @K AND NOther >= @K AND NExposedDead >= @K AND NOtherDead >= @K AND NExposed - NExposedDead >= @K AND NOther - NOtherDead >= @K
            THEN 1 ELSE 0 END AS Publishable
FROM q WHERE R > 0 AND S > 0;
