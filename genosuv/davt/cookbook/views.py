"""Conformed views: the SORMAS Lassa cases, lab results, the place and date maps, and the key join to the restricted tier.

These are created once and every analytic reads them, so a rule (what is a current case, which date is the epidemiological date) lives in one place.
"""
from . import Recipe, add

add(Recipe(
    id="vw_SormasLassaCases", kind="view", view_name="vw_SormasLassaCases", tier="internal",
    title="Current Lassa cases from SORMAS (one row per case)", tables=["SORMASIndividualCases"],
    sormas=["CaseId", "Disease", "IsDeleted", "IngestedAt", "DateOfOnset", "DateOfReport"],
    reads=("One row per CaseId: the latest ingested version (highest IngestedAt), kept only if that latest version is not deleted and the disease is Lassa. "
           "EpiDate = COALESCE(DateOfOnset, DateOfReport): the epidemiological date used to place a case in time. Onset is the better date for transmission "
           "(Rt, phase, seasonality); report date is the better date for workload and for timeliness analytics, and is the fallback when onset is missing."),
    pitfalls=["The disease value is a string: check what your SORMAS stores ('Lassa', 'LASSA' or 'Lassa fever') and change it in this one view.",
              "A case deleted in its latest version disappears, even if an older version was not deleted; a case restored later reappears. That is intended.",
              "NOT_A_CASE is kept in the view and removed in the analytics that count reported cases (so the choice is visible where it matters)."],
    sql="""{GO}
{CREATE_VIEW:vw_SormasLassaCases}
WITH ranked AS (
    SELECT c.*, ROW_NUMBER() OVER (PARTITION BY c.CaseId ORDER BY c.IngestedAt DESC) AS rn
    FROM {S}SORMASIndividualCases AS c
    WHERE c.Disease = 'Lassa'
)
SELECT CaseId, EpidNumber, DateOfReport, DateOfOnset, COALESCE(DateOfOnset, DateOfReport) AS EpiDate,
       ResponsibleRegion, ResponsibleDistrict, Sex, AgeGroup, Age, CaseOutcome, CaseOutcomeDate, CaseClassification,
       FieldSampleNumber, SampleUuid, DateSampleCollected, DateSentToLaboratory, DateReceivedInTheLaboratory,
       PathogenTestResult, PathogenTestType, PathogenTestDateResultReleased,
       RodentsAroundHouse, TouchedRodents, HuntedRodents, AteRodents,
       Fever, Headache, Bleeding, Vomiting, Diarrhea, SoreThroat, IngestedAt
FROM ranked
WHERE rn = 1 AND IsDeleted = 0;
{GO}""",
))

add(Recipe(
    id="vw_SormasLabResults", kind="view", view_name="vw_SormasLabResults", tier="internal",
    title="Latest laboratory result per case, and the first positive sample date", tables=["SORMASCasesTestResults"],
    sormas=["CaseId", "SampleDate", "LabFacility", "Result", "ReceivedDate"],
    reads=("One row per case: the latest test (by SampleDate, ties broken by Id), its laboratory, result and receipt date, plus the date of the first POSITIVE sample. "
           "SampleToReceiptDays is the delay between collecting a sample and the laboratory receiving it."),
    pitfalls=["A retest after a positive can be negative; the view keeps both facts (latest result and first positive date) so analytics choose deliberately.",
              "Result values are SORMAS enumerations (for example POSITIVE, NEGATIVE, INDETERMINATE, PENDING): list the distinct values in your table before relying on them."],
    sql="""{GO}
{CREATE_VIEW:vw_SormasLabResults}
WITH r AS (
    SELECT t.*, ROW_NUMBER() OVER (PARTITION BY t.CaseId ORDER BY t.SampleDate DESC, t.Id DESC) AS rn
    FROM {S}SORMASCasesTestResults AS t
),
fp AS (
    SELECT CaseId, MIN(SampleDate) AS FirstPositiveSampleDate
    FROM {S}SORMASCasesTestResults
    WHERE Result = 'POSITIVE'
    GROUP BY CaseId
)
SELECT r.CaseId, r.SampleDate AS LatestSampleDate, r.LabFacility, r.Result AS LatestResult, r.ReceivedDate,
       fp.FirstPositiveSampleDate,
       {DAYS:r.SampleDate,r.ReceivedDate} AS SampleToReceiptDays
FROM r
LEFT JOIN fp ON fp.CaseId = r.CaseId
WHERE r.rn = 1;
{GO}""",
))

add(Recipe(
    id="vw_GenomicPlaceMap", kind="view", view_name="vw_GenomicPlaceMap", tier="internal",
    title="Genomic place keys mapped to SORMAS place names (lower case)", tables=["GenomicDimPlace"],
    reads=("One row per place string used in the genomic tables: its geopolitical zone and SormasKey, the lower-case name to join to LOWER(ResponsibleRegion) "
           "(or ResponsibleDistrict when the run used LGA detail). MatchStatus is matched, unmatched (GenoSuv could not recognise the name) or pooled (the 'Other' row)."),
    pitfalls=["Join on the lower-case key: SORMAS spells some places in capitals. A trailing 'State' is already removed in SormasName.",
              "Pooled rows ('Other') and unmatched places have no SormasKey: they can never be joined to SORMAS and must be reported as withheld or unmapped, not dropped silently."],
    sql="""{GO}
{CREATE_VIEW:vw_GenomicPlaceMap}
SELECT t.PlaceKey,
       MAX(LOWER(t.SormasName)) AS SormasKey,
       MAX(t.GeopoliticalZone)  AS GeopoliticalZone,
       MAX(t.MatchStatus)       AS MatchStatus
FROM {G}GenomicDimPlace AS t
WHERE {CUR:t}
GROUP BY t.PlaceKey;
{GO}""",
))

add(Recipe(
    id="vw_GenomicDateMap", kind="view", view_name="vw_GenomicDateMap", tier="internal",
    title="Calendar day to month, ISO week, Sunday-start epi week and season", tables=["GenomicDimDate"],
    reads=("One row per calendar day present in any current payload: Month (YYYY-MM), IsoWeek (Monday start, YYYY-Www), EpiWeekSun (Sunday start, YYYY-SWww) and SeasonFlag. "
           "Join SORMAS dates to DateKey to put a case in a week or month the same way the genomic tables do."),
    pitfalls=["Choose the week definition your published numbers use (NCDC and WHO reports are usually Sunday-start; ISO is Monday-start) and use the same one for cases and genomes.",
              "Only days inside the data range exist. A SORMAS date outside it joins to nothing: use the date-coverage check (dq_incidence_date_coverage) before publishing."],
    sql="""{GO}
{CREATE_VIEW:vw_GenomicDateMap}
SELECT t.DateKey, MAX(t.Month) AS Month, MAX(t.Quarter) AS Quarter, MAX(t.Year) AS Year,
       MAX(t.IsoWeek) AS IsoWeek, MAX(t.IsoWeekStart) AS IsoWeekStart,
       MAX(t.EpiWeekSun) AS EpiWeekSun, MAX(t.EpiWeekSunStart) AS EpiWeekSunStart,
       MAX(CAST(t.SeasonFlag AS INT)) AS SeasonFlag
FROM {G}GenomicDimDate AS t
WHERE {CUR:t}
GROUP BY t.DateKey;
{GO}""",
))

add(Recipe(
    id="vw_UnmatchedPlaces", kind="view", view_name="vw_UnmatchedPlaces", tier="internal",
    title="Places that do not line up between GenoSuv and SORMAS", tables=["GenomicDimPlace", "SORMASIndividualCases"],
    reads=("Two kinds of row. genomic_unmatched: a place string GenoSuv could not map to a state (fix it by hand or in the mapping rule). "
           "sormas_without_genomic: SORMAS has cases in a place where no genome was sequenced (a coverage gap, not an error)."),
    sql="""{GO}
{CREATE_VIEW:vw_UnmatchedPlaces}
SELECT 'genomic_unmatched' AS Issue, p.PlaceKey AS Place, CAST(NULL AS INT) AS NCases
FROM {G}vw_GenomicPlaceMap AS p
WHERE p.MatchStatus = 'unmatched'
UNION ALL
SELECT 'sormas_without_genomic' AS Issue, MAX(c.ResponsibleRegion) AS Place, COUNT(*) AS NCases
FROM {G}vw_SormasLassaCases AS c
LEFT JOIN {G}vw_GenomicPlaceMap AS p ON p.SormasKey = LOWER(c.ResponsibleRegion)
WHERE p.PlaceKey IS NULL AND c.CaseClassification <> 'NOT_A_CASE'
GROUP BY LOWER(c.ResponsibleRegion);
{GO}""",
))

add(Recipe(
    id="vw_SormasWeeklyIncidence", kind="view", view_name="vw_SormasWeeklyIncidence", tier="internal",
    title="Reported Lassa cases per week and place (the input of Rt, phase and early-warning recipes)",
    tables=["vw_SormasLassaCases", "GenomicDimDate"], sormas=["EpiDate", "ResponsibleRegion", "CaseClassification"],
    reads=("Cases per place and week by EpiDate, NOT_A_CASE excluded, both week definitions side by side (IsoWeek and EpiWeekSun). "
           "This is the series that Rt estimation, nowcasting and early-warning rules start from; weeks with no cases are absent (add zeros when you need a full series)."),
    pitfalls=["Absent weeks are zero cases: when you compute rolling sums or exceedance baselines, generate the calendar of weeks from vw_GenomicDateMap and left-join this view.",
              "The most recent weeks are incomplete because of reporting delay: never read the last weeks as a fall in incidence (see time_reporting_completeness)."],
    sql="""{GO}
{CREATE_VIEW:vw_SormasWeeklyIncidence}
SELECT d.IsoWeek, MAX(d.IsoWeekStart) AS IsoWeekStart, MAX(d.EpiWeekSun) AS EpiWeekSun, MAX(d.EpiWeekSunStart) AS EpiWeekSunStart,
       LOWER(c.ResponsibleRegion) AS PlaceKeyLower, MAX(c.ResponsibleRegion) AS ResponsibleRegion, COUNT(*) AS NCases
FROM {G}vw_SormasLassaCases AS c
JOIN {G}vw_GenomicDateMap AS d ON d.DateKey = {DATE:c.EpiDate}
WHERE c.CaseClassification <> 'NOT_A_CASE'
GROUP BY d.IsoWeek, LOWER(c.ResponsibleRegion);
{GO}""",
))

add(Recipe(
    id="vw_CaseGenomeLink", kind="view", view_name="vw_CaseGenomeLink", tier="restricted",
    title="Genomic result next to its SORMAS case (restricted tier)", tables=["GenomicCaseResults", "vw_SormasLassaCases"],
    sormas=["EpidNumber", "CaseId"],
    reads=("Case-level join of GenoSuv's restricted table to the current SORMAS case, by CaseKey and CaseKeyKind (EpidNumber or CaseId). Rows with no SORMAS case have MatchedCaseId NULL "
           "and are counted by vw_KeyMatchRate, never dropped. Lives in the genomics_restricted schema: only the restricted reader role may query it."),
    pitfalls=["Never join this view into anything published without the disclosure rules in docs/davt/04_governance_disclosure.md (aggregate, suppress small cells, no case rows).",
              "CaseKeyKind = SampleRef rows cannot be joined (GenoSuv had no SORMAS key): they stay unmatched by design."],
    sql="""{GO}
{CREATE_RVIEW:vw_CaseGenomeLink}
SELECT g.RunId, g.CaseKey, g.CaseKeyKind, g.GenomeStatus, g.Lineage, g.RefGroup, g.NextcladeClade, g.ClusterLabel, g.GpcVariants, g.CollectionMonth,
       g.CompletenessS, g.CompletenessL, g.CompletenessPrimary,
       c.CaseId AS MatchedCaseId, c.EpidNumber AS MatchedEpidNumber
FROM {R}GenomicCaseResults AS g
LEFT JOIN {G}vw_SormasLassaCases AS c
       ON (g.CaseKeyKind = 'EpidNumber' AND c.EpidNumber = g.CaseKey)
       OR (g.CaseKeyKind = 'CaseId'     AND c.CaseId     = g.CaseKey)
WHERE {CUR:g};
{GO}""",
))

add(Recipe(
    id="vw_KeyMatchRate", kind="view", view_name="vw_KeyMatchRate", tier="restricted",
    title="Share of genomic results that matched a SORMAS case", tables=["vw_CaseGenomeLink"],
    reads="Per run and key kind: how many genomic results there are, how many found a SORMAS case, and the share. Read it before trusting any restricted join.",
    sql="""{GO}
{CREATE_RVIEW:vw_KeyMatchRate}
SELECT l.RunId, l.CaseKeyKind, COUNT(*) AS NResults,
       SUM(CASE WHEN l.MatchedCaseId IS NOT NULL THEN 1 ELSE 0 END) AS NMatched,
       1.0E0 * SUM(CASE WHEN l.MatchedCaseId IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*) AS ShareMatched
FROM {R}vw_CaseGenomeLink AS l
GROUP BY l.RunId, l.CaseKeyKind;
{GO}""",
))
