"""Recipes that join GenoSuv payload tables with SORMAS tables, on the DAVT side, in SQL.

Conventions
  * SORMAS cases come from vw_SormasLassaCases (current, not deleted, Lassa) and weekly counts from vw_SormasWeeklyIncidence
  * 'reported case' = a current Lassa case whose classification is not NOT_A_CASE
  * case-level genomic links use the restricted view vw_CaseGenomeLink; a result derived from it is only published after small-cell suppression
    (HAVING COUNT(*) >= {K}); complementary suppression is the publisher's job (docs/davt/04_governance_disclosure.md)
  * delays are whole days; a negative delay is a data error, kept out of percentiles and counted by dq_date_consistency
  * percentiles use the nearest-rank rule so both SQL dialects agree exactly; a group with fewer than k values is not reported
"""
from . import Recipe, add

REPORTED = "c.CaseClassification <> 'NOT_A_CASE'"


def pctl(v_sql: str, grp: str) -> str:
    """WITH v AS (...) + the nearest-rank median and 90th percentile per (group, metric). `v_sql` selects Grp, Metric, Val (days)."""
    return ("WITH v AS (\n" + v_sql.strip() + "\n),\n"
            "r AS (\n"
            "    SELECT v.Grp, v.Metric, v.Val,\n"
            "           ROW_NUMBER() OVER (PARTITION BY v.Grp, v.Metric ORDER BY v.Val) AS rn,\n"
            "           COUNT(*) OVER (PARTITION BY v.Grp, v.Metric) AS n\n"
            "    FROM v WHERE v.Val IS NOT NULL AND v.Val >= 0\n"
            ")\n"
            f"SELECT r.Grp AS {grp}, r.Metric, MAX(r.n) AS N,\n"
            "       MIN(CASE WHEN r.rn >= (50 * r.n + 99) / 100 THEN r.Val END) AS MedianDays,\n"
            "       MIN(CASE WHEN r.rn >= (90 * r.n + 99) / 100 THEN r.Val END) AS P90Days\n"
            "FROM r\n"
            "GROUP BY r.Grp, r.Metric\n"
            "HAVING MAX(r.n) >= {K}\n"
            f"ORDER BY r.Grp, r.Metric;")


DELAY_PITFALLS = ["Right truncation: recent cases that are not yet sampled or reported are missing, so recent months look faster than they are. Leave out the latest months, or show them as provisional.",
                  "Medians of different groups cannot be pooled: compute the percentile on the combined values (as this recipe does), never average medians.",
                  "Negative delays are errors in the source and are excluded here; the count is in dq_date_consistency."]
JOIN_PITFALLS = ["The join key is EpidNumber, CaseId or FieldSampleNumber as GenoSuv's CaseKeyKind says: read vw_KeyMatchRate before trusting a share.",
                 "Denominators are SORMAS reported cases; numerators are genomes that matched a SORMAS case. Genomes that matched no case are in dq_sormas_id_match, not here."]

# ---------------------------------------------------------------- coverage and representativeness
add(Recipe(
    id="coverage_share_of_cases", title="Share of reported cases that were sequenced, by month and place", serves=["spread-share-of-cases"],
    tables=["GenomicSequencingByPeriodPlace", "vw_GenomicPlaceMap", "vw_SormasLassaCases"], sormas=["EpidNumber", "DateOfOnset", "DateOfReport", "ResponsibleRegion", "CaseClassification"],
    columns=["Period", "Place", "NSequenced", "NCases", "Coverage", "CoverageLo", "CoverageHi"],
    reads=("Per month and place: genomes sequenced (visible cells only) over reported cases, with the Wilson 95 % interval. This is the denominator for every other genomic result: "
           "a lineage share means something only where coverage is known. Rows exist only where the genomic cell is visible and the place maps to a SORMAS region."),
    pitfalls=["Pooled ('Other') and withheld cells are not allocated to a place, so coverage is a LOWER BOUND for places whose small months are pooled.",
              "The numerator is by collection month and the denominator by onset month (EpiDate): a case sampled in the next month falls in a different row. Use quarters when months are small.",
              "Coverage above 1 means the two sides count different things (check the case definition and the place mapping), never 'more than everyone'."] + JOIN_PITFALLS,
    visual="Heat map of place by month (sequential single hue) with the value printed; hatch cells with no visible genomic data; caption 'lower bound where small months are pooled'.",
    qa=["Coverage is between 0 and 1.", "Sum over places of NSequenced is below or equal to the month's total in funnel_by_month."], min_n="Only cells with NCases >= 5 are published.",
    sql="""WITH seq AS (
    SELECT t.Period, pm.SormasKey, MAX(t.Place) AS Place, SUM(t.NSequenced) AS NSequenced
    FROM {G}GenomicSequencingByPeriodPlace AS t
    JOIN {G}vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
    WHERE {CUR:t} AND t.Suppressed = 0 AND t.Pooled = 0 AND pm.SormasKey IS NOT NULL
    GROUP BY t.Period, pm.SormasKey
),
cs AS (
    SELECT {MONTH:c.EpiDate} AS Period, LOWER(c.ResponsibleRegion) AS SormasKey, COUNT(*) AS NCases
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY {MONTH:c.EpiDate}, LOWER(c.ResponsibleRegion)
)
SELECT seq.Period, seq.Place, seq.NSequenced, cs.NCases,
       ROUND(1.0E0 * seq.NSequenced / cs.NCases, 6) AS Coverage,
       ROUND({WLO:seq.NSequenced,cs.NCases}, 6) AS CoverageLo,
       ROUND({WHI:seq.NSequenced,cs.NCases}, 6) AS CoverageHi
FROM seq
JOIN cs ON cs.Period = seq.Period AND cs.SormasKey = seq.SormasKey
WHERE cs.NCases >= {K}
ORDER BY seq.Period, seq.Place;"""))

add(Recipe(
    id="equity_sequencing_place", title="Sequencing equity: coverage by SORMAS place over the whole period", serves=["equity-sequencing"],
    tables=["GenomicSequencingByPeriodPlace", "vw_GenomicPlaceMap", "vw_SormasLassaCases"], sormas=["ResponsibleRegion", "CaseClassification", "DateOfOnset", "DateOfReport"],
    columns=["Place", "NCases", "NSequencedVisible", "CoverageLowerBound", "Status"],
    reads=("Per SORMAS place: reported cases, genomes visible in genomic cells for that place, and the coverage they give (a lower bound). Status 'no genomes sequenced' means GenoSuv has "
           "no genomic place that maps to this SORMAS place at all: a true coverage gap. 'lower bound' means some sequencing may be hidden in pooled cells."),
    pitfalls=["A place with a low number may simply have many small months pooled: do not call it 'neglected' without checking the pooled total.", "Equity of sequencing is about who gets sequenced, not who has the disease."] + JOIN_PITFALLS,
    visual="Dot plot of coverage by place sorted ascending, with the status as a symbol; no map unless every place has a visible value.", qa=["Every SORMAS place with cases appears."], min_n="Places with fewer than 5 cases are shown as 'too few'.",
    sql="""WITH seq AS (
    SELECT pm.SormasKey, SUM(t.NSequenced) AS NSequenced
    FROM {G}GenomicSequencingByPeriodPlace AS t
    JOIN {G}vw_GenomicPlaceMap AS pm ON pm.PlaceKey = t.Place
    WHERE {CUR:t} AND t.Suppressed = 0 AND t.Pooled = 0 AND pm.SormasKey IS NOT NULL
    GROUP BY pm.SormasKey
),
cs AS (
    SELECT LOWER(c.ResponsibleRegion) AS SormasKey, MAX(c.ResponsibleRegion) AS Place, COUNT(*) AS NCases
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY LOWER(c.ResponsibleRegion)
)
SELECT cs.Place, cs.NCases, COALESCE(seq.NSequenced, 0) AS NSequencedVisible,
       ROUND(1.0E0 * COALESCE(seq.NSequenced, 0) / cs.NCases, 6) AS CoverageLowerBound,
       CASE WHEN EXISTS (SELECT 1 FROM {G}vw_GenomicPlaceMap AS p WHERE p.SormasKey = cs.SormasKey) THEN 'lower bound' ELSE 'no genomes sequenced' END AS Status
FROM cs
LEFT JOIN seq ON seq.SormasKey = cs.SormasKey
ORDER BY cs.Place;"""))

add(Recipe(
    id="cov_representativeness", title="Are sequenced cases like all reported cases? (age and sex)", serves=["cov-representativeness"],
    tables=["GenomicSequencedDemographics", "vw_SormasLassaCases"], sormas=["AgeGroup", "Sex", "CaseClassification"],
    columns=["AgeBand", "Sex", "NSequenced", "ShareSequenced", "NCases", "ShareCases", "DiffPoints"],
    reads=("Share of sequenced cases and of all reported cases in each age band and sex, and the difference in percentage points. A band with a large positive difference is over-sequenced, "
           "a negative one under-sequenced. Sex is compared on its first letter, upper or lower case, so 'M', 'Male' and 'MALE' agree."),
    pitfalls=["Age bands and sex codes must be mapped between GenoSuv and SORMAS (they are written alike in the self-check bundle; check yours).", "Shares add to 1 inside each source; do not compare counts."] + JOIN_PITFALLS,
    visual="Paired bars (sequenced vs all cases) per band, or a dumbbell plot of the difference.", qa=["Shares add to 1 in each source."], min_n="Show a band only when NCases >= 5 and the sequenced cell is visible.",
    sql="""WITH g AS (
    SELECT t.AgeBand, LOWER({LEFTN:t.Sex,1}) AS SexKey, SUM(t.NSequenced) AS NSequenced
    FROM {G}GenomicSequencedDemographics AS t
    WHERE {CUR:t} AND t.Suppressed = 0
    GROUP BY t.AgeBand, LOWER({LEFTN:t.Sex,1})
),
cs AS (
    SELECT c.AgeGroup AS AgeBand, LOWER({LEFTN:c.Sex,1}) AS SexKey, COUNT(*) AS NCases
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY c.AgeGroup, LOWER({LEFTN:c.Sex,1})
)
SELECT g.AgeBand, g.SexKey AS Sex, g.NSequenced,
       ROUND(1.0E0 * g.NSequenced / SUM(g.NSequenced) OVER (), 6) AS ShareSequenced,
       cs.NCases,
       ROUND(1.0E0 * cs.NCases / SUM(cs.NCases) OVER (), 6) AS ShareCases,
       ROUND(100.0E0 * (1.0E0 * g.NSequenced / SUM(g.NSequenced) OVER () - 1.0E0 * cs.NCases / SUM(cs.NCases) OVER ()), 6) AS DiffPoints
FROM g
JOIN cs ON cs.AgeBand = g.AgeBand AND cs.SexKey = g.SexKey
WHERE cs.NCases >= {K}
ORDER BY g.AgeBand, g.SexKey;"""))

add(Recipe(
    id="cov_by_outcome_class", title="Sequencing coverage by case classification and outcome", serves=["cov-by-outcome-class"], tier="restricted",
    tables=["vw_SormasLassaCases", "vw_CaseGenomeLink"], sormas=["CaseClassification", "CaseOutcome", "CaseId", "EpidNumber"],
    columns=["CaseClassification", "CaseOutcome", "NCases", "NSequenced", "Coverage"],
    reads="For each classification and outcome of reported cases: how many were sequenced (matched to a genomic result) and the share. Shows whether sequencing favours some kinds of case.",
    pitfalls=["Uses the restricted link: publish only the aggregate below, with small groups removed.", "Deaths are often sampled late or not at all: low coverage among deaths is a sampling fact, not a lineage fact."] + JOIN_PITFALLS,
    visual="Table with coverage and interval; no per-case display.", qa=["NSequenced <= NCases."], min_n="Rows with NCases < 5 are dropped.",
    sql="""WITH x AS (
    SELECT c.CaseClassification, c.CaseOutcome,
           CASE WHEN EXISTS (SELECT 1 FROM {R}vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
)
SELECT x.CaseClassification, x.CaseOutcome, COUNT(*) AS NCases, SUM(x.Seq) AS NSequenced,
       ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage
FROM x
GROUP BY x.CaseClassification, x.CaseOutcome
HAVING COUNT(*) >= {K}
ORDER BY x.CaseClassification, x.CaseOutcome;"""))

add(Recipe(
    id="cov_by_onset_delay", title="Does sequencing favour early or late presentation?", serves=["cov-by-onset-delay"], tier="restricted",
    tables=["vw_SormasLassaCases", "vw_CaseGenomeLink"], sormas=["DateOfOnset", "DateSampleCollected", "CaseId"],
    columns=["DelayBand", "NCases", "NSequenced", "Coverage"],
    reads="Among cases with a sample, coverage by days from onset to sample collection (0-3, 4-6, 7 or more). A falling coverage with delay suggests late samples are less likely to be sequenced (often lower viral load).",
    pitfalls=["Cases without a sample date are left out: say how many in the chart caption.", "Delay and Ct are linked: do not read this as a laboratory preference without looking at Ct."] + JOIN_PITFALLS,
    visual="Bars of coverage by band with intervals.", qa=["Bands cover every case with both dates and a non-negative delay."], min_n="Bands with fewer than 5 cases are dropped.",
    sql="""WITH x AS (
    SELECT c.CaseId, {DAYS:c.DateOfOnset,c.DateSampleCollected} AS Delay,
           CASE WHEN EXISTS (SELECT 1 FROM {R}vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
)
SELECT CASE WHEN x.Delay <= 3 THEN '0-3' WHEN x.Delay <= 6 THEN '4-6' ELSE '7+' END AS DelayBand,
       COUNT(*) AS NCases, SUM(x.Seq) AS NSequenced, ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage
FROM x
WHERE x.Delay >= 0
GROUP BY CASE WHEN x.Delay <= 3 THEN '0-3' WHEN x.Delay <= 6 THEN '4-6' ELSE '7+' END
HAVING COUNT(*) >= {K}
ORDER BY DelayBand;"""))

add(Recipe(
    id="cov_by_lab", title="Sequencing coverage by submitting laboratory", serves=["cov-by-lab"], tier="restricted",
    tables=["vw_SormasLassaCases", "vw_SormasLabResults", "vw_CaseGenomeLink"], sormas=["LabFacility", "Result", "CaseId", "PathogenTestResult"],
    columns=["LabFacility", "NPositiveCases", "NSequenced", "Coverage", "CoverageLo", "CoverageHi"],
    reads="For each laboratory that reported the latest result of a PCR-positive case: how many of those cases were sequenced, with a Wilson interval. A laboratory with a low coverage may send fewer samples to sequencing or lose them in transport.",
    pitfalls=["Laboratory names are free text in SORMAS: map spelling variants first.", "Do not rank laboratories publicly from a single period: small numbers and different case mixes distort it."] + JOIN_PITFALLS,
    visual="Dot and interval per laboratory, sorted; internal use.", qa=["A laboratory name appears once."], min_n="Laboratories with fewer than 5 positive cases are dropped.",
    sql="""WITH x AS (
    SELECT lr.LabFacility,
           CASE WHEN EXISTS (SELECT 1 FROM {R}vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM {G}vw_SormasLassaCases AS c
    JOIN {G}vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.PathogenTestResult = 'POSITIVE'
)
SELECT x.LabFacility, COUNT(*) AS NPositiveCases, SUM(x.Seq) AS NSequenced,
       ROUND(1.0E0 * SUM(x.Seq) / COUNT(*), 6) AS Coverage,
       ROUND({WLO:SUM(x.Seq),COUNT(*)}, 6) AS CoverageLo,
       ROUND({WHI:SUM(x.Seq),COUNT(*)}, 6) AS CoverageHi
FROM x
GROUP BY x.LabFacility
HAVING COUNT(*) >= {K}
ORDER BY x.LabFacility;"""))

add(Recipe(
    id="desc_sequenced_vs_unsequenced", title="Sequenced against unsequenced reported cases: who is missing?", serves=["desc-sequenced-vs-unsequenced"], tier="restricted",
    tables=["vw_SormasLassaCases", "vw_CaseGenomeLink"], sormas=["AgeGroup", "Sex", "CaseOutcome", "CaseId"],
    columns=["Dimension", "Level", "NSequenced", "NNotSequenced", "ShareSequenced", "ShareNotSequenced"],
    reads=("Age group, sex and outcome profile of sequenced and unsequenced reported cases side by side. Where the two shares differ a lot, genomic results describe a selected part of the epidemic."),
    pitfalls=["This is the selection-bias check: read it before any genomic conclusion about severity or age.", "Outcome is incomplete for recent cases."] + JOIN_PITFALLS,
    visual="Dumbbell plot per level; one panel per dimension.", qa=["Shares add to 1 within a dimension and group."], min_n="Levels with fewer than 5 cases in either group are dropped.",
    sql="""WITH x AS (
    SELECT c.CaseId, c.AgeGroup, c.Sex, c.CaseOutcome,
           CASE WHEN EXISTS (SELECT 1 FROM {R}vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 1 ELSE 0 END AS Seq
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
),
u AS (
    SELECT 'AgeGroup' AS Dimension, x.AgeGroup AS Level, x.Seq FROM x
    UNION ALL SELECT 'Sex', x.Sex, x.Seq FROM x
    UNION ALL SELECT 'CaseOutcome', x.CaseOutcome, x.Seq FROM x
),
g AS (
    SELECT u.Dimension, u.Level, SUM(u.Seq) AS NSequenced, SUM(1 - u.Seq) AS NNotSequenced
    FROM u GROUP BY u.Dimension, u.Level
)
SELECT g.Dimension, g.Level, g.NSequenced, g.NNotSequenced,
       ROUND(1.0E0 * g.NSequenced / SUM(g.NSequenced) OVER (PARTITION BY g.Dimension), 6) AS ShareSequenced,
       ROUND(1.0E0 * g.NNotSequenced / SUM(g.NNotSequenced) OVER (PARTITION BY g.Dimension), 6) AS ShareNotSequenced
FROM g
WHERE g.NSequenced >= {K} AND g.NNotSequenced >= {K}
ORDER BY g.Dimension, g.Level;"""))

add(Recipe(
    id="own_rodent_exposure", title="Rodent exposure of sequenced and unsequenced cases", serves=["own-rodent-exposure"], tier="restricted",
    tables=["vw_SormasLassaCases", "vw_CaseGenomeLink"], sormas=["RodentsAroundHouse", "CaseId"],
    columns=["Group", "RodentsAroundHouse", "NCases", "Share"],
    reads="Share of cases reporting rodents around the house, among sequenced and among unsequenced cases. Self-reported and often missing: read 'UNKNOWN' as its own category.",
    pitfalls=["Self-reported exposure is subject to recall and to what the interviewer asked: it does not identify the source of infection.", "Do not infer 'rodent versus human transmission' from this table."] + JOIN_PITFALLS,
    visual="Two 100 % bars (sequenced, unsequenced) with 'unknown' in grey.", qa=["Shares add to 1 within a group."], min_n="Cells with fewer than 5 cases are dropped.",
    sql="""WITH x AS (
    SELECT c.RodentsAroundHouse,
           CASE WHEN EXISTS (SELECT 1 FROM {R}vw_CaseGenomeLink AS l WHERE l.MatchedCaseId = c.CaseId) THEN 'sequenced' ELSE 'not sequenced' END AS GrpName
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.RodentsAroundHouse IS NOT NULL
),
g AS (
    SELECT x.GrpName AS GroupName, x.RodentsAroundHouse, COUNT(*) AS NCases FROM x GROUP BY x.GrpName, x.RodentsAroundHouse
)
SELECT g.GroupName AS "Group", g.RodentsAroundHouse, g.NCases,
       ROUND(1.0E0 * g.NCases / SUM(g.NCases) OVER (PARTITION BY g.GroupName), 6) AS Share
FROM g
WHERE g.NCases >= {K}
ORDER BY g.GroupName, g.RodentsAroundHouse;"""))

add(Recipe(
    id="own_sormas_outcome", title="Outcome of sequenced cases by lineage, from SORMAS (restricted)", serves=["own-sormas-outcome"], tier="restricted",
    tables=["vw_CaseGenomeLink", "vw_SormasLassaCases"], sormas=["CaseOutcome", "CaseId", "EpidNumber"],
    columns=["Lineage", "CaseOutcome", "NCases"],
    reads="Counts of SORMAS outcomes among sequenced cases by lineage, joined at case level. Unlike the public outcome table, the outcome here is SORMAS's own and can be updated as outcomes become known.",
    pitfalls=["Descriptive only: no tests, no 'CFR'.", "An outcome not yet recorded is 'UNKNOWN', not 'survived'."] + JOIN_PITFALLS,
    visual="Internal table; if published, aggregate to lineage level with intervals as in outcomes_by_lineage.", qa=["Totals equal the matched genomes in vw_KeyMatchRate."], min_n="Cells with fewer than 5 cases are dropped.",
    sql="""SELECT COALESCE(l.Lineage, l.RefGroup, 'none') AS Lineage, c.CaseOutcome, COUNT(*) AS NCases
FROM {R}vw_CaseGenomeLink AS l
JOIN {G}vw_SormasLassaCases AS c ON c.CaseId = l.MatchedCaseId
GROUP BY COALESCE(l.Lineage, l.RefGroup, 'none'), c.CaseOutcome
HAVING COUNT(*) >= {K}
ORDER BY Lineage, c.CaseOutcome;"""))

add(Recipe(
    id="clin_symptoms_by_label", title="Symptom profile by lineage (descriptive)", serves=["clin-symptoms-by-label"], tier="restricted",
    tables=["vw_CaseGenomeLink", "vw_SormasLassaCases"], sormas=["Fever", "Headache", "Bleeding", "Vomiting", "SoreThroat", "CaseId"],
    columns=["Symptom", "Lineage", "NCases", "NYes", "ShareYes"],
    reads="For five symptoms: among sequenced cases of each lineage, how many report it. Descriptive only.",
    pitfalls=["Symptoms are recorded at different times and by different interviewers: differences between lineages are weak evidence of anything.", "Many comparisons with small groups produce false patterns: do not report a difference without a test and a correction, which this recipe does not do."] + JOIN_PITFALLS,
    visual="Dot plot per symptom, one dot per lineage; intervals on request.", qa=["NYes <= NCases."], min_n="Lineage groups with fewer than 5 cases are dropped.",
    sql="""WITH j AS (
    SELECT COALESCE(l.Lineage, l.RefGroup, 'none') AS Lineage, c.Fever, c.Headache, c.Bleeding, c.Vomiting, c.SoreThroat
    FROM {R}vw_CaseGenomeLink AS l
    JOIN {G}vw_SormasLassaCases AS c ON c.CaseId = l.MatchedCaseId
),
u AS (
    SELECT 'Fever' AS Symptom, j.Lineage, j.Fever AS V FROM j
    UNION ALL SELECT 'Headache', j.Lineage, j.Headache FROM j
    UNION ALL SELECT 'Bleeding', j.Lineage, j.Bleeding FROM j
    UNION ALL SELECT 'Vomiting', j.Lineage, j.Vomiting FROM j
    UNION ALL SELECT 'SoreThroat', j.Lineage, j.SoreThroat FROM j
)
SELECT u.Symptom, u.Lineage, COUNT(*) AS NCases, SUM(CASE WHEN u.V = 'YES' THEN 1 ELSE 0 END) AS NYes,
       ROUND(1.0E0 * SUM(CASE WHEN u.V = 'YES' THEN 1 ELSE 0 END) / COUNT(*), 6) AS ShareYes
FROM u
GROUP BY u.Symptom, u.Lineage
HAVING COUNT(*) >= {K}
ORDER BY u.Symptom, u.Lineage;"""))

add(Recipe(
    id="own_case_results", title="Genomic result next to its SORMAS case (restricted list)", serves=["own-case-results"], tier="restricted",
    tables=["vw_CaseGenomeLink"], sormas=["EpidNumber", "CaseId"],
    columns=["RunId", "CaseKey", "MatchedCaseId", "GenomeStatus", "Lineage"],
    reads="One row per genomic result with the SORMAS case it matched (or NULL). This is the list the SORMAS record is updated from, on DAVT's secure side only.",
    pitfalls=["Never publish or export this list. Write results back to SORMAS only through SORMAS's own interfaces and its own permissions."] + JOIN_PITFALLS,
    visual="No chart: a secured table.", qa=["Every row has a CaseKey; unmatched rows are listed, not hidden."], min_n="Not applicable (case level).",
    sql="""SELECT l.RunId, l.CaseKey, l.MatchedCaseId, l.GenomeStatus, l.Lineage
FROM {R}vw_CaseGenomeLink AS l
ORDER BY l.RunId, l.CaseKey;"""))

add(Recipe(
    id="dq_sormas_id_match", title="Share of genomic results that matched a SORMAS case", serves=["dq-sormas-id-match"],
    tables=["vw_KeyMatchRate"], columns=["RunId", "CaseKeyKind", "NResults", "NMatched", "ShareMatched", "MatchLo", "MatchHi"],
    reads="Per run and key kind: results, matched, share and Wilson interval. Unmatched results usually mean a wrong or missing key at the laboratory, a case not yet entered in SORMAS, or a case deleted in SORMAS.",
    pitfalls=["Do not drop unmatched genomes from analyses silently: report the share next to every case-level result."], visual="Single number per run with the interval.", qa=["ShareMatched >= 0.9 before any case-level analysis."], min_n="Not applicable.", tier="internal",
    sql="""SELECT m.RunId, m.CaseKeyKind, m.NResults, m.NMatched,
       ROUND(m.ShareMatched, 6) AS ShareMatched,
       ROUND({WLO:m.NMatched,m.NResults}, 6) AS MatchLo,
       ROUND({WHI:m.NMatched,m.NResults}, 6) AS MatchHi
FROM {R}vw_KeyMatchRate AS m
ORDER BY m.RunId, m.CaseKeyKind;"""))

# ---------------------------------------------------------------- timeliness
add(Recipe(
    id="time_onset_to_sample", title="Delay from symptom onset to sample collection", serves=["time-onset-to-sample"],
    tables=["vw_SormasLassaCases"], sormas=["DateOfOnset", "DateSampleCollected"], columns=["Period", "Metric", "N", "MedianDays", "P90Days"],
    reads="Per onset month: the median and 90th percentile of days from onset to sample collection (nearest rank). Late sampling lowers detection and delays response.",
    pitfalls=DELAY_PITFALLS + ["Only cases with both dates count: say what share that is."], visual="Line of the median with a band to the 90th percentile by onset month; recent months drawn dashed.",
    qa=["No month with fewer than 5 cases."], min_n="Months with fewer than 5 cases are not reported.",
    sql=pctl("""    SELECT {MONTH:c.DateOfOnset} AS Grp, 'onset_to_sample' AS Metric, {DAYS:c.DateOfOnset,c.DateSampleCollected} AS Val
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL""", "Period")))

add(Recipe(
    id="time_notification_delay", title="Delay from symptom onset to report in SORMAS", serves=["time-notification-delay"],
    tables=["vw_SormasLassaCases"], sormas=["DateOfOnset", "DateOfReport"], columns=["Period", "Metric", "N", "MedianDays", "P90Days"],
    reads="Per onset month: median and 90th percentile of days from onset to the report date. This is the reporting delay that makes recent weeks incomplete.",
    pitfalls=DELAY_PITFALLS, visual="Line with band by onset month.", qa=["Median is below the 90th percentile."], min_n="Months with fewer than 5 cases are not reported.",
    sql=pctl("""    SELECT {MONTH:c.DateOfOnset} AS Grp, 'onset_to_report' AS Metric, {DAYS:c.DateOfOnset,c.DateOfReport} AS Val
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL""", "Period")))

add(Recipe(
    id="lab_turnaround", title="Laboratory turnaround: collection to receipt to result", serves=["lab-turnaround", "time-sample-to-result"],
    tables=["vw_SormasLassaCases", "vw_SormasLabResults"], sormas=["LabFacility", "DateSampleCollected", "DateSentToLaboratory", "DateReceivedInTheLaboratory", "PathogenTestDateResultReleased"],
    columns=["LabFacility", "Metric", "N", "MedianDays", "P90Days"],
    reads=("Per laboratory, three intervals in days: collection to receipt, receipt to result released, and collection to result. Receipt delay is mostly transport; result delay is mostly laboratory workload. "
           "Percentiles use the nearest-rank rule and are computed on all values of the laboratory, never by averaging monthly medians."),
    pitfalls=DELAY_PITFALLS + ["Laboratory names are free text: map spelling variants before comparing laboratories.", "Do not publish a league table: different laboratories handle different case mixes and distances."],
    visual="Dot plot per laboratory for the 90th percentile of collection to result; label medians.", qa=["Collection to result is at least the receipt delay for the same laboratory."], min_n="A laboratory needs at least 5 values per interval.",
    sql=pctl("""    SELECT lr.LabFacility AS Grp, 'collection_to_receipt' AS Metric, {DAYS:c.DateSampleCollected,c.DateReceivedInTheLaboratory} AS Val
    FROM {G}vw_SormasLassaCases AS c JOIN {G}vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.DateSampleCollected IS NOT NULL AND c.DateReceivedInTheLaboratory IS NOT NULL
    UNION ALL
    SELECT lr.LabFacility, 'receipt_to_result', {DAYS:c.DateReceivedInTheLaboratory,c.PathogenTestDateResultReleased}
    FROM {G}vw_SormasLassaCases AS c JOIN {G}vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.DateReceivedInTheLaboratory IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL
    UNION ALL
    SELECT lr.LabFacility, 'collection_to_result', {DAYS:c.DateSampleCollected,c.PathogenTestDateResultReleased}
    FROM {G}vw_SormasLassaCases AS c JOIN {G}vw_SormasLabResults AS lr ON lr.CaseId = c.CaseId
    WHERE c.DateSampleCollected IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL""", "LabFacility")))

add(Recipe(
    id="time_end_to_end_side_by_side", title="Onset to result to genome: the delays side by side, by collection month", serves=["life-latency", "time-result-to-sequence"], tier="restricted",
    tables=["vw_SormasLassaCases", "GenomicTurnaroundStages"], sormas=["DateOfOnset", "DateSampleCollected", "PathogenTestDateResultReleased"],
    columns=["Period", "Source", "Metric", "N", "MedianDays"],
    reads=("Per collection month, the median of each measured interval: SORMAS's onset to collection and collection to result, and GenoSuv's collection to sequencing. "
           "They are shown side by side and NOT subtracted: a result-to-sequencing median cannot be obtained by subtracting medians. For an exact interval you need case-level dates on both sides (restricted tier)."),
    pitfalls=DELAY_PITFALLS + ["The three sources describe different subsets (all tested cases vs the sequenced ones)."], visual="Three lines or a small multiple per interval; recent months dashed.",
    qa=["Same months on every line."], min_n="Months with fewer than 5 values are not reported.",
    sql="""WITH v AS (
    SELECT {MONTH:c.DateSampleCollected} AS Grp, 'onset_to_collection' AS Metric, {DAYS:c.DateOfOnset,c.DateSampleCollected} AS Val
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
    UNION ALL
    SELECT {MONTH:c.DateSampleCollected}, 'collection_to_result', {DAYS:c.DateSampleCollected,c.PathogenTestDateResultReleased}
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateSampleCollected IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL
),
r AS (
    SELECT v.Grp, v.Metric, v.Val, ROW_NUMBER() OVER (PARTITION BY v.Grp, v.Metric ORDER BY v.Val) AS rn, COUNT(*) OVER (PARTITION BY v.Grp, v.Metric) AS n
    FROM v WHERE v.Val IS NOT NULL AND v.Val >= 0
),
s AS (
    SELECT r.Grp AS Period, 'sormas' AS Source, r.Metric, MAX(r.n) AS N,
           MIN(CASE WHEN r.rn >= (50 * r.n + 99) / 100 THEN r.Val END) AS MedianDays
    FROM r GROUP BY r.Grp, r.Metric HAVING MAX(r.n) >= {K}
)
SELECT s.Period, s.Source, s.Metric, s.N, s.MedianDays FROM s
UNION ALL
SELECT t.Period, 'genosuv', t.Stage, t.NSamples, t.MedianDays
FROM {G}GenomicTurnaroundStages AS t
WHERE {CUR:t} AND t.Suppressed = 0 AND t.Stage = 'collection_to_sequencing'
ORDER BY 1, 2, 3;"""))

add(Recipe(
    id="reporting_delay_cdf", title="How quickly cases are reported: share reported within d days of onset", serves=["time-reporting-completeness"],
    tables=["vw_SormasLassaCases"], sormas=["DateOfOnset", "DateOfReport"], columns=["WithinDays", "NReportedWithin", "NAll", "Share"],
    reads=("The empirical share of cases reported within 0 to 14 days of onset. It is the input of a nowcast: if 70 % of cases are reported within a week, the count for the latest week is only about "
           "70 % complete. The nowcast itself (correcting recent counts) belongs in R or Python: see genosuv/davt/reference.py (nowcast_counts)."),
    pitfalls=["The delay distribution changes with workload, holidays and reporting rules: re-estimate it often and do not reuse an old one.", "This describes cases that were eventually reported; cases never reported are invisible."] + DELAY_PITFALLS[:1],
    visual="Step curve of share by days with the 50 / 80 / 95 % reference lines.", qa=["Share is non-decreasing in days."], min_n="At least 50 cases with both dates before using it for a nowcast.",
    needs_python="Nowcasting (dividing recent counts by the reported share and adding uncertainty) is implemented in genosuv/davt/reference.py: nowcast_counts.",
    sql="""WITH d AS (
    SELECT {DAYS:c.DateOfOnset,c.DateOfReport} AS Delay
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.DateOfOnset IS NOT NULL AND {DAYS:c.DateOfOnset,c.DateOfReport} >= 0
),
days AS (
    SELECT 0 AS D UNION ALL SELECT 1 UNION ALL SELECT 2 UNION ALL SELECT 3 UNION ALL SELECT 4 UNION ALL SELECT 5 UNION ALL SELECT 6 UNION ALL SELECT 7
    UNION ALL SELECT 8 UNION ALL SELECT 9 UNION ALL SELECT 10 UNION ALL SELECT 11 UNION ALL SELECT 12 UNION ALL SELECT 13 UNION ALL SELECT 14
)
SELECT days.D AS WithinDays,
       SUM(CASE WHEN d.Delay <= days.D THEN 1 ELSE 0 END) AS NReportedWithin,
       COUNT(*) AS NAll,
       ROUND(1.0E0 * SUM(CASE WHEN d.Delay <= days.D THEN 1 ELSE 0 END) / COUNT(*), 6) AS Share
FROM days CROSS JOIN d
GROUP BY days.D
ORDER BY days.D;"""))

# ---------------------------------------------------------------- laboratory
add(Recipe(
    id="lab_performance", title="Laboratory workload and positivity", serves=["lab-performance", "lab-positive-rate"],
    tables=["vw_SormasLassaCases"], sormas=["LabFacility", "Result", "CaseId"],
    columns=["LabFacility", "NTests", "NPositive", "PositiveShare", "PositiveLo", "PositiveHi", "NIndeterminate"],
    reads="Per laboratory: tests on current Lassa cases, how many were positive, the positive share with a Wilson interval and the number of indeterminate results.",
    pitfalls=["Positivity depends on who is tested (a laboratory receiving suspected cases only will show a higher share): it is not a quality measure.", "Repeat tests on one case are counted as tests, not as cases."],
    visual="Table with a dot-and-interval column; no ranking.", qa=["NPositive + NIndeterminate <= NTests."], min_n="Laboratories with fewer than 5 tests are dropped.",
    sql="""SELECT t.LabFacility, COUNT(*) AS NTests,
       SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END) AS NPositive,
       ROUND(1.0E0 * SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END) / COUNT(*), 6) AS PositiveShare,
       ROUND({WLO:SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END),COUNT(*)}, 6) AS PositiveLo,
       ROUND({WHI:SUM(CASE WHEN t.Result = 'POSITIVE' THEN 1 ELSE 0 END),COUNT(*)}, 6) AS PositiveHi,
       SUM(CASE WHEN t.Result = 'INDETERMINATE' THEN 1 ELSE 0 END) AS NIndeterminate
FROM {S}SORMASCasesTestResults AS t
JOIN {G}vw_SormasLassaCases AS c ON c.CaseId = t.CaseId
GROUP BY t.LabFacility
HAVING COUNT(*) >= {K}
ORDER BY t.LabFacility;"""))

add(Recipe(
    id="lab_concordance_pcr_seq", title="PCR result against sequencing outcome", serves=["lab-concordance-pcr-seq"], tier="restricted",
    tables=["vw_SormasLassaCases", "vw_CaseGenomeLink"], sormas=["PathogenTestResult", "PathogenTestType", "CaseId"],
    columns=["PathogenTestResult", "SequencingStatus", "NCases"],
    reads="Counts of reported cases by PCR result and sequencing outcome (PASS, PARTIAL, FAIL, or not sequenced). A positive PCR that fails sequencing usually means low viral load; a negative PCR that is sequenced would be a surprise to investigate.",
    pitfalls=["Sequencing is only attempted on a selected subset: 'not sequenced' is not 'failed'.", "Ct is the better explanatory variable for failure; use gen-ct-by-lineage next to this."] + JOIN_PITFALLS,
    visual="Cross-tab as a table with counts, or a mosaic.", qa=["Totals equal the reported cases."], min_n="Cells with fewer than 5 cases are dropped.",
    sql="""SELECT c.PathogenTestResult, COALESCE(l.GenomeStatus, 'NOT_SEQUENCED') AS SequencingStatus, COUNT(*) AS NCases
FROM {G}vw_SormasLassaCases AS c
LEFT JOIN {R}vw_CaseGenomeLink AS l ON l.MatchedCaseId = c.CaseId
WHERE c.CaseClassification <> 'NOT_A_CASE' AND c.PathogenTestResult IS NOT NULL
GROUP BY c.PathogenTestResult, COALESCE(l.GenomeStatus, 'NOT_SEQUENCED')
HAVING COUNT(*) >= {K}
ORDER BY c.PathogenTestResult, SequencingStatus;"""))

# ---------------------------------------------------------------- incidence-based epidemiology
add(Recipe(
    id="incidence_series", title="Weekly reported incidence: the input of Rt, nowcast and early-warning methods", serves=["rt-incidence", "rt-nowcast-incidence"],
    tables=["vw_SormasWeeklyIncidence", "vw_GenomicDateMap"], sormas=["DateOfOnset", "DateOfReport", "ResponsibleRegion", "CaseClassification", "IsDeleted"],
    columns=["IsoWeek", "IsoWeekStart", "NCases"],
    reads=("A complete weekly national series of reported Lassa cases (zero weeks filled in) by the ISO week of EpiDate. Feed it to a renewal-equation method for Rt "
           "(genosuv/davt/reference.py: rt_cori) and to a nowcast. Rt is NOT computed in SQL: the method needs a serial-interval distribution and a Bayesian or likelihood fit."),
    pitfalls=["The last weeks are incomplete (reporting delay): estimate Rt only up to the last complete week, or nowcast first.", "The serial interval for Lassa is uncertain (and person-to-person chains are a minority of cases): state it and its source next to any published Rt.",
              "National Rt hides place differences; compute it per place only where weekly counts are large enough (about 20 cases per window)."],
    visual="Bar chart of weekly cases with the incomplete weeks hatched; Rt as a separate line chart with a reference line at 1.", qa=["The series has no gaps.", "The sum equals the number of reported cases with a date in the data range."], min_n="Do not estimate Rt with fewer than 20 cases in the window.",
    needs_python="Rt: genosuv/davt/reference.py rt_cori (Cori-type sliding-window gamma posterior with an explicit serial interval). Nowcast: nowcast_counts.",
    sql="""WITH wk AS (
    SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart
    FROM {G}vw_GenomicDateMap AS d
    GROUP BY d.IsoWeek
),
inc AS (
    SELECT i.IsoWeek, SUM(i.NCases) AS NCases
    FROM {G}vw_SormasWeeklyIncidence AS i
    GROUP BY i.IsoWeek
)
SELECT wk.IsoWeek, wk.IsoWeekStart, COALESCE(inc.NCases, 0) AS NCases
FROM wk
LEFT JOIN inc ON inc.IsoWeek = wk.IsoWeek
ORDER BY wk.IsoWeekStart;"""))

add(Recipe(
    id="phase_by_place", title="Epidemic phase indicator by place (rule based)", serves=["phase-by-lga"],
    tables=["vw_SormasWeeklyIncidence", "vw_GenomicDateMap"], sormas=["DateOfOnset", "ResponsibleRegion", "CaseClassification"],
    columns=["Place", "NRecent", "NPrior", "Ratio", "Phase"],
    reads=("For each place: cases in the four most recent complete weeks against the four weeks before (the latest two weeks are left out as incomplete). Ratio >= 1.25 reads 'growing', <= 0.8 'declining', "
           "otherwise 'plateau'; fewer than 10 cases in total reads 'too few'. The thresholds are operational defaults, not validated."),
    pitfalls=["A rule on four weeks of counts is a prompt to look, not a forecast.", "Places with few cases flip phase on one or two cases: the 'too few' rule exists for that.", "The two excluded weeks are a reporting-delay guard: change it to match your delay (reporting_delay_cdf)."],
    visual="One row per place with a three-state symbol and the two counts; never colour by phase alone.", qa=["Every place with cases has a row."], min_n="At least 10 cases in the eight weeks.",
    sql="""WITH wk AS (
    SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart
    FROM {G}vw_GenomicDateMap AS d GROUP BY d.IsoWeek
),
rk AS (
    SELECT wk.IsoWeek, ROW_NUMBER() OVER (ORDER BY wk.IsoWeekStart) AS WeekNo FROM wk
),
mx AS (SELECT MAX(rk.WeekNo) AS Last FROM rk),
p AS (
    SELECT i.ResponsibleRegion AS Place,
           SUM(CASE WHEN rk.WeekNo BETWEEN mx.Last - 5 AND mx.Last - 2 THEN i.NCases ELSE 0 END) AS NRecent,
           SUM(CASE WHEN rk.WeekNo BETWEEN mx.Last - 9 AND mx.Last - 6 THEN i.NCases ELSE 0 END) AS NPrior
    FROM {G}vw_SormasWeeklyIncidence AS i
    JOIN rk ON rk.IsoWeek = i.IsoWeek
    CROSS JOIN mx
    GROUP BY i.ResponsibleRegion
)
SELECT p.Place, p.NRecent, p.NPrior,
       ROUND(1.0E0 * p.NRecent / NULLIF(p.NPrior, 0), 6) AS Ratio,
       CASE WHEN p.NRecent + p.NPrior < 10 THEN 'too few'
            WHEN p.NPrior = 0 THEN 'growing'
            WHEN 1.0E0 * p.NRecent / p.NPrior >= 1.25 THEN 'growing'
            WHEN 1.0E0 * p.NRecent / p.NPrior <= 0.8 THEN 'declining'
            ELSE 'plateau' END AS Phase
FROM p
ORDER BY p.Place;"""))

add(Recipe(
    id="ews_sormas_rules", title="Early-warning rule on reported weekly cases (EARS C2 style)", serves=["ews-weekly-rules"],
    tables=["vw_SormasWeeklyIncidence", "vw_GenomicDateMap"], sormas=["DateOfReport", "DateOfOnset", "ResponsibleRegion", "CaseClassification"],
    columns=["IsoWeek", "NCases", "BaselineMean", "Threshold", "Signal"],
    reads=("For each week with a full baseline: the mean of the seven weeks ending three weeks earlier, a threshold of mean + 3 x the larger of the baseline standard deviation and the Poisson standard deviation "
           "(square root of max(mean, 1)), and a Signal when cases exceed it and number at least 5. The two-week guard keeps the last weeks out of the baseline. The standard deviation here is the population one."),
    pitfalls=["A signal is a prompt to look: with weekly checks a 95 % style rule flags about one normal week in twenty.", "Seasonal rises trigger the rule every year: compare with the same weeks of earlier years before alarming.",
              "For counts that are rare (a few per week) a Poisson or negative-binomial rule is better than a normal-based one; those belong in R or Python (reference.py: poisson_upper)."],
    visual="Weekly line with the threshold as a step line and flagged weeks as filled dots.", qa=["No signal in the first 10 weeks (no baseline)."], min_n="A week needs at least 5 cases to signal.",
    needs_python="Exact Poisson and negative-binomial upper limits: genosuv/davt/reference.py poisson_upper.",
    sql="""WITH inc AS (
    SELECT wk.IsoWeek, wk.IsoWeekStart, COALESCE(s.NCases, 0) AS NCases
    FROM (SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart FROM {G}vw_GenomicDateMap AS d GROUP BY d.IsoWeek) AS wk
    LEFT JOIN (SELECT i.IsoWeek, SUM(i.NCases) AS NCases FROM {G}vw_SormasWeeklyIncidence AS i GROUP BY i.IsoWeek) AS s ON s.IsoWeek = wk.IsoWeek
),
b AS (
    SELECT inc.IsoWeek, inc.IsoWeekStart, inc.NCases,
           COUNT(*) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS NB,
           AVG(1.0E0 * inc.NCases) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS M,
           AVG(1.0E0 * inc.NCases * inc.NCases) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS M2
    FROM inc
),
t AS (
    SELECT b.IsoWeek, b.IsoWeekStart, b.NCases, b.M,
           CASE WHEN b.M2 - b.M * b.M > 0 THEN SQRT(b.M2 - b.M * b.M) ELSE 0.0E0 END AS Sd,
           SQRT(CASE WHEN b.M > 1 THEN b.M ELSE 1.0E0 END) AS PoisSd
    FROM b WHERE b.NB = 7
)
SELECT t.IsoWeek, t.NCases, ROUND(t.M, 6) AS BaselineMean,
       ROUND(t.M + 3.0E0 * CASE WHEN t.Sd > t.PoisSd THEN t.Sd ELSE t.PoisSd END, 6) AS Threshold,
       CASE WHEN t.NCases >= 5 AND t.NCases > t.M + 3.0E0 * CASE WHEN t.Sd > t.PoisSd THEN t.Sd ELSE t.PoisSd END THEN 1 ELSE 0 END AS Signal
FROM t
ORDER BY t.IsoWeekStart;"""))

add(Recipe(
    id="ews_lead_time", title="Lead time of the genomic signal over the reported-cases signal", serves=["ews-lead-time"],
    tables=["GenomicEarlyWarningSignals", "ews_sormas_rules"], sormas=["DateOfReport", "DateOfOnset"],
    columns=["FirstGenomicSignalWeek", "FirstReportedSignalWeek", "LeadDays"],
    reads=("The first week GenoSuv flagged an early-warning signal against the first week the reported-cases rule signalled (ews_sormas_rules). LeadDays is positive when the genomic signal came first. "
           "One pair of dates is an anecdote, not a performance measure: collect many signal episodes before claiming a lead time."),
    pitfalls=["The two signals may describe different things (sequenced samples versus all cases): compare them with the same place and the same week definition.", "Never report a mean lead time from fewer than five episodes."],
    visual="Timeline with the two first signals as markers.", qa=["Both dates exist."], min_n="At least five episodes.",
    sql="""WITH inc AS (
    SELECT wk.IsoWeek, wk.IsoWeekStart, COALESCE(s.NCases, 0) AS NCases
    FROM (SELECT d.IsoWeek, MIN(d.IsoWeekStart) AS IsoWeekStart FROM {G}vw_GenomicDateMap AS d GROUP BY d.IsoWeek) AS wk
    LEFT JOIN (SELECT i.IsoWeek, SUM(i.NCases) AS NCases FROM {G}vw_SormasWeeklyIncidence AS i GROUP BY i.IsoWeek) AS s ON s.IsoWeek = wk.IsoWeek
),
b AS (
    SELECT inc.IsoWeek, inc.IsoWeekStart, inc.NCases,
           COUNT(*) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS NB,
           AVG(1.0E0 * inc.NCases) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS M,
           AVG(1.0E0 * inc.NCases * inc.NCases) OVER (ORDER BY inc.IsoWeekStart ROWS BETWEEN 9 PRECEDING AND 3 PRECEDING) AS M2
    FROM inc
),
t AS (
    SELECT b.IsoWeekStart, b.NCases, b.M,
           CASE WHEN b.M2 - b.M * b.M > 0 THEN SQRT(b.M2 - b.M * b.M) ELSE 0.0E0 END AS Sd,
           SQRT(CASE WHEN b.M > 1 THEN b.M ELSE 1.0E0 END) AS PoisSd
    FROM b WHERE b.NB = 7
),
rep AS (
    SELECT MIN(t.IsoWeekStart) AS FirstReported
    FROM t
    WHERE t.NCases >= 5 AND t.NCases > t.M + 3.0E0 * CASE WHEN t.Sd > t.PoisSd THEN t.Sd ELSE t.PoisSd END
),
gen AS (
    SELECT MIN(g.WeekStart) AS FirstGenomic
    FROM {G}GenomicEarlyWarningSignals AS g
    WHERE {CUR:g} AND g.Suppressed = 0 AND g.Signal = 1
)
SELECT gen.FirstGenomic AS FirstGenomicSignalWeek, rep.FirstReported AS FirstReportedSignalWeek,
       {DAYS:gen.FirstGenomic,rep.FirstReported} AS LeadDays
FROM gen CROSS JOIN rep
WHERE gen.FirstGenomic IS NOT NULL AND rep.FirstReported IS NOT NULL;"""))

add(Recipe(
    id="season_incidence_overlay", title="Seasonal incidence of reported cases with the sequencing overlay", serves=["season-incidence-overlay"],
    tables=["vw_SormasLassaCases", "vw_GenomicDateMap", "GenomicSequencingByPeriodPlace"], sormas=["DateOfOnset", "DateOfReport", "CaseClassification", "IsDeleted"],
    columns=["MonthOfYear", "SeasonFlag", "NCases", "NSequenced"],
    reads="By calendar month (all years together): reported cases, sequenced samples and whether the month is in the assumed high-transmission season. Compare the shape, not the totals.",
    pitfalls=["With one or two years of data a single outbreak can look like a season.", "The season months are a setting, not a finding.", "Months present in only some years are over- or under-represented: show the number of years per month."],
    visual="Calendar-month bars for cases with sequencing as a line; season shaded.", qa=["Twelve rows when the data cover a full year."], min_n="Do not state a season from fewer than two years.",
    sql="""WITH cs AS (
    SELECT {MOY:c.EpiDate} AS MonthOfYear, COUNT(*) AS NCases
    FROM {G}vw_SormasLassaCases AS c
    WHERE c.CaseClassification <> 'NOT_A_CASE'
    GROUP BY {MOY:c.EpiDate}
),
sq AS (
    SELECT {MOYSTR:t.Period} AS MonthOfYear, SUM(t.NSequenced) AS NSequenced
    FROM {G}GenomicSequencingByPeriodPlace AS t
    WHERE {CUR:t} AND t.Suppressed = 0
    GROUP BY {MOYSTR:t.Period}
),
sf AS (
    SELECT {MOY:d.DateKey} AS MonthOfYear, MAX(CAST(d.SeasonFlag AS INT)) AS SeasonFlag
    FROM {G}vw_GenomicDateMap AS d
    GROUP BY {MOY:d.DateKey}
)
SELECT cs.MonthOfYear, sf.SeasonFlag, cs.NCases, COALESCE(sq.NSequenced, 0) AS NSequenced
FROM cs
LEFT JOIN sq ON sq.MonthOfYear = cs.MonthOfYear
LEFT JOIN sf ON sf.MonthOfYear = cs.MonthOfYear
ORDER BY cs.MonthOfYear;"""))

# ---------------------------------------------------------------- data quality
add(Recipe(
    id="dq_date_consistency", title="Date logic across SORMAS: what is impossible?", serves=["dq-date-consistency"],
    tables=["vw_SormasLassaCases"], sormas=["DateOfOnset", "DateOfReport", "DateSampleCollected", "DateSentToLaboratory", "DateReceivedInTheLaboratory", "PathogenTestDateResultReleased"],
    columns=["RuleName", "NViolations", "NChecked"],
    reads="Counts of current Lassa cases that break a basic date rule: onset after report, sample before onset, sample sent before collection, received before sent, result before receipt. Every violation is a data-entry error to correct at source.",
    pitfalls=["Negative delays are excluded from every timeliness recipe: this is where they are counted.", "A high count in one facility points to a data-entry problem there, not to a delay."],
    visual="Table of rules with counts; red when above zero.", qa=["The rules count only current, not-deleted Lassa cases."], min_n="Not applicable.", tier="internal",
    sql="""SELECT 'onset_after_report' AS RuleName, SUM(CASE WHEN c.DateOfOnset > c.DateOfReport THEN 1 ELSE 0 END) AS NViolations, COUNT(*) AS NChecked
FROM {G}vw_SormasLassaCases AS c WHERE c.DateOfOnset IS NOT NULL AND c.DateOfReport IS NOT NULL
UNION ALL
SELECT 'sample_before_onset', SUM(CASE WHEN c.DateSampleCollected < c.DateOfOnset THEN 1 ELSE 0 END), COUNT(*)
FROM {G}vw_SormasLassaCases AS c WHERE c.DateOfOnset IS NOT NULL AND c.DateSampleCollected IS NOT NULL
UNION ALL
SELECT 'sent_before_collected', SUM(CASE WHEN c.DateSentToLaboratory < c.DateSampleCollected THEN 1 ELSE 0 END), COUNT(*)
FROM {G}vw_SormasLassaCases AS c WHERE c.DateSampleCollected IS NOT NULL AND c.DateSentToLaboratory IS NOT NULL
UNION ALL
SELECT 'received_before_sent', SUM(CASE WHEN c.DateReceivedInTheLaboratory < c.DateSentToLaboratory THEN 1 ELSE 0 END), COUNT(*)
FROM {G}vw_SormasLassaCases AS c WHERE c.DateSentToLaboratory IS NOT NULL AND c.DateReceivedInTheLaboratory IS NOT NULL
UNION ALL
SELECT 'result_before_received', SUM(CASE WHEN c.PathogenTestDateResultReleased < c.DateReceivedInTheLaboratory THEN 1 ELSE 0 END), COUNT(*)
FROM {G}vw_SormasLassaCases AS c WHERE c.DateReceivedInTheLaboratory IS NOT NULL AND c.PathogenTestDateResultReleased IS NOT NULL;"""))

add(Recipe(
    id="dq_incidence_date_coverage", title="Cases whose date falls outside the genomic date range", serves=[],
    tables=["vw_SormasLassaCases", "vw_GenomicDateMap"], sormas=["DateOfOnset", "DateOfReport"], columns=["NCases", "NInRange", "NOutOfRange"],
    reads="Cases whose EpiDate is not in vw_GenomicDateMap (the days covered by the loaded payloads) are silently dropped by the weekly views. Run this before publishing weekly incidence: it counts them.",
    pitfalls=["Load payloads that cover the whole period you publish, or extend the date table."], visual="One line of text.", qa=["NOutOfRange is zero for the period you publish."], min_n="Not applicable.", tier="internal",
    sql="""SELECT COUNT(*) AS NCases,
       SUM(CASE WHEN d.DateKey IS NOT NULL THEN 1 ELSE 0 END) AS NInRange,
       SUM(CASE WHEN d.DateKey IS NULL THEN 1 ELSE 0 END) AS NOutOfRange
FROM {G}vw_SormasLassaCases AS c
LEFT JOIN {G}vw_GenomicDateMap AS d ON d.DateKey = {DATE:c.EpiDate}
WHERE c.CaseClassification <> 'NOT_A_CASE';"""))
