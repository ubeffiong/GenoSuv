# Joining GenoSuv payloads with SORMAS on the DAVT side

Generated from the recipe registry by `genosuv davt-cookbook --docs-dir docs/davt`. Do not edit by hand. The SQL below is the T-SQL rendering, **translated and not executed** by GenoSuv
(no SQL Server was available); the ANSI rendering of the same source is executed in SQLite in the tests (`sql/ansi/views/`). Run the self-check bundle (`docs/davt/testdata/`) against your
database to verify yours.

## Principles

1. **The joins happen in your database.** SORMAS (database `SecureNigeria`) never leaves DAVT, and GenoSuv never receives a SORMAS identifier. GenoSuv ships dimension tables, fact tables and, in the
   restricted tier only, a case key. The views below are where the two meet.
2. **One rule, one place.** What counts as a current case, which date places a case in time, how a place name is matched: each lives in one view, so a change is made once.
3. **Nothing is dropped silently.** Rows that cannot be joined (a pooled place, an unmatched key, a date outside the data range) are counted by a report view, never discarded.
4. **Read current rows only** from payload tables: `IsCurrent = 1 AND IsDeleted = 0`.

## Which date to use

| Question | Date | Why |
|---|---|---|
| How is transmission changing (Rt, phase, seasonality, early warning on incidence) | `DateOfOnset`, falling back to `DateOfReport` (`EpiDate`) | Onset is closest to infection; the fallback keeps cases without onset in the series. |
| How fast is the system (notification delay, workload) | `DateOfReport` | It is when the system learned of the case. |
| Laboratory timeliness | `DateSampleCollected`, `DateSentToLaboratory`, `DateReceivedInTheLaboratory`, `PathogenTestDateResultReleased` | Each interval is between two recorded events. |
| Which genomes belong to which month | GenoSuv's `Period` = **collection month** | To compare with SORMAS use `DateSampleCollected`, or accept a small mismatch at month boundaries (the recipes say where). |

## Week definitions

`GenomicDimDate` carries two. **ISO** (`IsoWeek`, Monday start, `YYYY-Www`) is what the GenoSuv week tables use. **Sunday start** (`EpiWeekSun`, MMWR style, `YYYY-SWww`, week 1 is the first week with at least
four days in the year) is what many NCDC and WHO reports use. Pick the one your published numbers use and use it for cases and genomes alike; never compare an ISO week count with a Sunday-week count.

## Code mapping you must check once

GenoSuv sends `Sex`, `AgeBand` and `Place` as they are in the laboratory's sample table; SORMAS has its own codes. The recipes compare the first letter of `Sex` in lower case (so `M`, `Male` and `MALE` agree)
and expect `AgeBand` to equal SORMAS `AgeGroup` text. Check yours with the **mapping checklist** below and add a mapping CTE when they differ.

## Views

### vw_SormasLassaCases

**Current Lassa cases from SORMAS (one row per case)** (tier: internal). Files: `sql/ansi/views/vw_SormasLassaCases.sql` (executed in tests), `sql/tsql/views/vw_SormasLassaCases.sql` (translated, not executed).

One row per CaseId: the latest ingested version (highest IngestedAt), kept only if that latest version is not deleted and the disease is Lassa. EpiDate = COALESCE(DateOfOnset, DateOfReport): the epidemiological date used to place a case in time. Onset is the better date for transmission (Rt, phase, seasonality); report date is the better date for workload and for timeliness analytics, and is the fallback when onset is missing.

SORMAS columns used: CaseId, Disease, IsDeleted, IngestedAt, DateOfOnset, DateOfReport.

```sql
GO
CREATE OR ALTER VIEW genomics.vw_SormasLassaCases AS
WITH ranked AS (
    SELECT c.*, ROW_NUMBER() OVER (PARTITION BY c.CaseId ORDER BY c.IngestedAt DESC) AS rn
    FROM dbo.SORMASIndividualCases AS c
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
GO
```

Pitfalls:

- The disease value is a string: check what your SORMAS stores ('Lassa', 'LASSA' or 'Lassa fever') and change it in this one view.
- A case deleted in its latest version disappears, even if an older version was not deleted; a case restored later reappears. That is intended.
- NOT_A_CASE is kept in the view and removed in the analytics that count reported cases (so the choice is visible where it matters).

### vw_SormasLabResults

**Latest laboratory result per case, and the first positive sample date** (tier: internal). Files: `sql/ansi/views/vw_SormasLabResults.sql` (executed in tests), `sql/tsql/views/vw_SormasLabResults.sql` (translated, not executed).

One row per case: the latest test (by SampleDate, ties broken by Id), its laboratory, result and receipt date, plus the date of the first POSITIVE sample. SampleToReceiptDays is the delay between collecting a sample and the laboratory receiving it.

SORMAS columns used: CaseId, SampleDate, LabFacility, Result, ReceivedDate.

```sql
GO
CREATE OR ALTER VIEW genomics.vw_SormasLabResults AS
WITH r AS (
    SELECT t.*, ROW_NUMBER() OVER (PARTITION BY t.CaseId ORDER BY t.SampleDate DESC, t.Id DESC) AS rn
    FROM dbo.SORMASCasesTestResults AS t
),
fp AS (
    SELECT CaseId, MIN(SampleDate) AS FirstPositiveSampleDate
    FROM dbo.SORMASCasesTestResults
    WHERE Result = 'POSITIVE'
    GROUP BY CaseId
)
SELECT r.CaseId, r.SampleDate AS LatestSampleDate, r.LabFacility, r.Result AS LatestResult, r.ReceivedDate,
       fp.FirstPositiveSampleDate,
       DATEDIFF(day, r.SampleDate, r.ReceivedDate) AS SampleToReceiptDays
FROM r
LEFT JOIN fp ON fp.CaseId = r.CaseId
WHERE r.rn = 1;
GO
```

Pitfalls:

- A retest after a positive can be negative; the view keeps both facts (latest result and first positive date) so analytics choose deliberately.
- Result values are SORMAS enumerations (for example POSITIVE, NEGATIVE, INDETERMINATE, PENDING): list the distinct values in your table before relying on them.

### vw_GenomicPlaceMap

**Genomic place keys mapped to SORMAS place names (lower case)** (tier: internal). Files: `sql/ansi/views/vw_GenomicPlaceMap.sql` (executed in tests), `sql/tsql/views/vw_GenomicPlaceMap.sql` (translated, not executed).

One row per place string used in the genomic tables: its geopolitical zone and SormasKey, the lower-case name to join to LOWER(ResponsibleRegion) (or ResponsibleDistrict when the run used LGA detail). MatchStatus is matched, unmatched (GenoSuv could not recognise the name) or pooled (the 'Other' row).

```sql
GO
CREATE OR ALTER VIEW genomics.vw_GenomicPlaceMap AS
SELECT t.PlaceKey,
       MAX(LOWER(t.SormasName)) AS SormasKey,
       MAX(t.GeopoliticalZone)  AS GeopoliticalZone,
       MAX(t.MatchStatus)       AS MatchStatus
FROM genomics.GenomicDimPlace AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.PlaceKey;
GO
```

Pitfalls:

- Join on the lower-case key: SORMAS spells some places in capitals. A trailing 'State' is already removed in SormasName.
- Pooled rows ('Other') and unmatched places have no SormasKey: they can never be joined to SORMAS and must be reported as withheld or unmapped, not dropped silently.

### vw_GenomicDateMap

**Calendar day to month, ISO week, Sunday-start epi week and season** (tier: internal). Files: `sql/ansi/views/vw_GenomicDateMap.sql` (executed in tests), `sql/tsql/views/vw_GenomicDateMap.sql` (translated, not executed).

One row per calendar day present in any current payload: Month (YYYY-MM), IsoWeek (Monday start, YYYY-Www), EpiWeekSun (Sunday start, YYYY-SWww) and SeasonFlag. Join SORMAS dates to DateKey to put a case in a week or month the same way the genomic tables do.

```sql
GO
CREATE OR ALTER VIEW genomics.vw_GenomicDateMap AS
SELECT t.DateKey, MAX(t.Month) AS Month, MAX(t.Quarter) AS Quarter, MAX(t.Year) AS Year,
       MAX(t.IsoWeek) AS IsoWeek, MAX(t.IsoWeekStart) AS IsoWeekStart,
       MAX(t.EpiWeekSun) AS EpiWeekSun, MAX(t.EpiWeekSunStart) AS EpiWeekSunStart,
       MAX(CAST(t.SeasonFlag AS INT)) AS SeasonFlag
FROM genomics.GenomicDimDate AS t
WHERE t.IsCurrent = 1 AND t.IsDeleted = 0
GROUP BY t.DateKey;
GO
```

Pitfalls:

- Choose the week definition your published numbers use (NCDC and WHO reports are usually Sunday-start; ISO is Monday-start) and use the same one for cases and genomes.
- Only days inside the data range exist. A SORMAS date outside it joins to nothing: use the date-coverage check (dq_incidence_date_coverage) before publishing.

### vw_UnmatchedPlaces

**Places that do not line up between GenoSuv and SORMAS** (tier: internal). Files: `sql/ansi/views/vw_UnmatchedPlaces.sql` (executed in tests), `sql/tsql/views/vw_UnmatchedPlaces.sql` (translated, not executed).

Two kinds of row. genomic_unmatched: a place string GenoSuv could not map to a state (fix it by hand or in the mapping rule). sormas_without_genomic: SORMAS has cases in a place where no genome was sequenced (a coverage gap, not an error).

```sql
GO
CREATE OR ALTER VIEW genomics.vw_UnmatchedPlaces AS
SELECT 'genomic_unmatched' AS Issue, p.PlaceKey AS Place, CAST(NULL AS INT) AS NCases
FROM genomics.vw_GenomicPlaceMap AS p
WHERE p.MatchStatus = 'unmatched'
UNION ALL
SELECT 'sormas_without_genomic' AS Issue, MAX(c.ResponsibleRegion) AS Place, COUNT(*) AS NCases
FROM genomics.vw_SormasLassaCases AS c
LEFT JOIN genomics.vw_GenomicPlaceMap AS p ON p.SormasKey = LOWER(c.ResponsibleRegion)
WHERE p.PlaceKey IS NULL AND c.CaseClassification <> 'NOT_A_CASE'
GROUP BY LOWER(c.ResponsibleRegion);
GO
```

### vw_SormasWeeklyIncidence

**Reported Lassa cases per week and place (the input of Rt, phase and early-warning recipes)** (tier: internal). Files: `sql/ansi/views/vw_SormasWeeklyIncidence.sql` (executed in tests), `sql/tsql/views/vw_SormasWeeklyIncidence.sql` (translated, not executed).

Cases per place and week by EpiDate, NOT_A_CASE excluded, both week definitions side by side (IsoWeek and EpiWeekSun). This is the series that Rt estimation, nowcasting and early-warning rules start from; weeks with no cases are absent (add zeros when you need a full series).

SORMAS columns used: EpiDate, ResponsibleRegion, CaseClassification.

```sql
GO
CREATE OR ALTER VIEW genomics.vw_SormasWeeklyIncidence AS
SELECT d.IsoWeek, MAX(d.IsoWeekStart) AS IsoWeekStart, MAX(d.EpiWeekSun) AS EpiWeekSun, MAX(d.EpiWeekSunStart) AS EpiWeekSunStart,
       LOWER(c.ResponsibleRegion) AS PlaceKeyLower, MAX(c.ResponsibleRegion) AS ResponsibleRegion, COUNT(*) AS NCases
FROM genomics.vw_SormasLassaCases AS c
JOIN genomics.vw_GenomicDateMap AS d ON d.DateKey = CAST(c.EpiDate AS DATE)
WHERE c.CaseClassification <> 'NOT_A_CASE'
GROUP BY d.IsoWeek, LOWER(c.ResponsibleRegion);
GO
```

Pitfalls:

- Absent weeks are zero cases: when you compute rolling sums or exceedance baselines, generate the calendar of weeks from vw_GenomicDateMap and left-join this view.
- The most recent weeks are incomplete because of reporting delay: never read the last weeks as a fall in incidence (see time_reporting_completeness).

### vw_CaseGenomeLink

**Genomic result next to its SORMAS case (restricted tier)** (tier: restricted). Files: `sql/ansi/views/vw_CaseGenomeLink.sql` (executed in tests), `sql/tsql/views/vw_CaseGenomeLink.sql` (translated, not executed).

Case-level join of GenoSuv's restricted table to the current SORMAS case, by CaseKey and CaseKeyKind (EpidNumber or CaseId). Rows with no SORMAS case have MatchedCaseId NULL and are counted by vw_KeyMatchRate, never dropped. Lives in the genomics_restricted schema: only the restricted reader role may query it.

SORMAS columns used: EpidNumber, CaseId.

```sql
GO
CREATE OR ALTER VIEW genomics_restricted.vw_CaseGenomeLink AS
SELECT g.RunId, g.CaseKey, g.CaseKeyKind, g.GenomeStatus, g.Lineage, g.RefGroup, g.NextcladeClade, g.ClusterLabel, g.GpcVariants, g.CollectionMonth,
       g.CompletenessS, g.CompletenessL, g.CompletenessPrimary,
       c.CaseId AS MatchedCaseId, c.EpidNumber AS MatchedEpidNumber
FROM genomics_restricted.GenomicCaseResults AS g
LEFT JOIN genomics.vw_SormasLassaCases AS c
       ON (g.CaseKeyKind = 'EpidNumber' AND c.EpidNumber = g.CaseKey)
       OR (g.CaseKeyKind = 'CaseId'     AND c.CaseId     = g.CaseKey)
WHERE g.IsCurrent = 1 AND g.IsDeleted = 0;
GO
```

Pitfalls:

- Never join this view into anything published without the disclosure rules in docs/davt/04_governance_disclosure.md (aggregate, suppress small cells, no case rows).
- CaseKeyKind = SampleRef rows cannot be joined (GenoSuv had no SORMAS key): they stay unmatched by design.

### vw_KeyMatchRate

**Share of genomic results that matched a SORMAS case** (tier: restricted). Files: `sql/ansi/views/vw_KeyMatchRate.sql` (executed in tests), `sql/tsql/views/vw_KeyMatchRate.sql` (translated, not executed).

Per run and key kind: how many genomic results there are, how many found a SORMAS case, and the share. Read it before trusting any restricted join.

```sql
GO
CREATE OR ALTER VIEW genomics_restricted.vw_KeyMatchRate AS
SELECT l.RunId, l.CaseKeyKind, COUNT(*) AS NResults,
       SUM(CASE WHEN l.MatchedCaseId IS NOT NULL THEN 1 ELSE 0 END) AS NMatched,
       1.0E0 * SUM(CASE WHEN l.MatchedCaseId IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*) AS ShareMatched
FROM genomics_restricted.vw_CaseGenomeLink AS l
GROUP BY l.RunId, l.CaseKeyKind;
GO
```


## Mapping checklist

Run these once per SORMAS version and whenever SORMAS changes a column. Every value the recipes test for (`'Lassa'`, `'POSITIVE'`, `'NOT_A_CASE'`, `'MALE'`, `'DECEASED'`, ...) must appear in your lists, or be changed
in the one view or recipe that uses it.

```sql
SELECT DISTINCT Disease FROM dbo.SORMASIndividualCases;                       -- the exact Lassa spelling (vw_SormasLassaCases)
SELECT DISTINCT CaseClassification FROM dbo.SORMASIndividualCases;            -- NOT_A_CASE spelling
SELECT DISTINCT CaseOutcome FROM dbo.SORMASIndividualCases;                   -- DECEASED / RECOVERED / UNKNOWN or your codes
SELECT DISTINCT Sex, AgeGroup FROM dbo.SORMASIndividualCases;                 -- against GenomicSequencedDemographics
SELECT DISTINCT Result FROM dbo.SORMASCasesTestResults;                       -- POSITIVE / NEGATIVE / INDETERMINATE
SELECT DISTINCT LabFacility FROM dbo.SORMASCasesTestResults;                  -- spelling variants of the same laboratory
SELECT DISTINCT ResponsibleRegion FROM dbo.SORMASIndividualCases;             -- against genomics.vw_GenomicPlaceMap (SormasKey)
SELECT COUNT(*) FROM dbo.SORMASIndividualCases WHERE IngestedAt IS NULL;      -- the latest-version rule needs IngestedAt
```

The recipes also need these SORMAS columns beyond the minimal extract GenoSuv's own reader uses: `IngestedAt`, `IsDeleted`, and (for the clinical recipes) `Fever`, `Headache`, `Bleeding`, `Vomiting`, `SoreThroat`. DAVT
holds the full table, so they are available; GenoSuv never asks for them.

## Case-level link to GenoSuv results (restricted tier)

`vw_CaseGenomeLink` joins `GenomicCaseResults` to the current SORMAS case by `CaseKey` and `CaseKeyKind` (`EpidNumber` or `CaseId`; `SampleRef` cannot be joined). `vw_KeyMatchRate` reports, per run and key kind,
how many results found a case. Read it before any case-level analysis: below about 90 % a key or a data-entry problem is more likely than a biological one. The views live in schema `genomics_restricted`;
only the restricted reader role may query them (`docs/davt/04_governance_disclosure.md`).

## Future: contact tracing (placeholder, not executable)

SORMAS is being extended with contact tracing. `sql/tsql/views/FUTURE_contacts_placeholder.sql` holds a commented placeholder view that would feed `GenomicClusterConcordanceSummary` and
`GenomicContactLinkConcordance` (they exist in the contract and carry no rows). **Every table and column name in it is a placeholder** until DAVT confirms the real SORMAS contact schema. Do not
run it; when the real names are known, replace them, remove the comment markers and add a recipe.
