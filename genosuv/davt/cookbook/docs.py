"""Generate docs/davt/03_analytics_cookbook.md from the recipe registry and the catalog (so the text and the SQL cannot drift apart)."""
from __future__ import annotations

import re

from .. import catalog as catalog_mod, sqlgen
from . import REGISTRY, load_all

RT_SECTION = """## Reproduction number (Rt), nowcast and early-warning limits: what to do outside SQL

Some methods need a fit or a distribution that SQL does not have. DAVT should compute them in R or Python from the **weekly incidence series** that SQL provides
(recipe `incidence_series`) and GenoSuv already ships results for the sequenced samples (`GenomicRtEstimates`, `GenomicGrowthRates`, `GenomicEarlyWarningSignals`).
A tested reference implementation is in `genosuv/davt/reference_sormas.py`; it has no dependencies, so DAVT can read it, port it, or call it as a check on its own tool.

**Rt from SORMAS counts (Cori-type, `rt_cori`).**
1. Take weekly counts `I(t)` from `incidence_series` up to the last *complete* week (see `reporting_delay_cdf` for how many weeks are incomplete).
2. Choose a serial interval distribution `w(s)` and write its source next to every published number. The reference uses a gamma distribution with mean 8 and standard deviation 4 days
   as a **placeholder**, not an estimate for Lassa fever; a serial interval from your own contact tracing or the literature must replace it. Lassa is mostly rodent-to-human, so a
   renewal-equation Rt describes the part of transmission that looks like person-to-person chains and says little about spillover.
3. Infectiousness `L(t) = sum over s of w(s) * I(t - s)`. For a window of the last `tau` weeks the posterior of `R` is gamma with shape `a + sum I` and rate `1/b + sum L`
   (prior shape `a` = 1, scale `b` = 5). Report the median and the 2.5 % and 97.5 % quantiles. The reference uses windows of 4 weeks.
4. Publish only where the window holds about 20 cases or more; hatch the most recent window as provisional; never present a sample-based Rt (from `GenomicRtEstimates` with
   `Basis = sample_table`) as the Rt of the outbreak.

**Nowcast (`nowcast_counts`).** Divide the count of each recent week by the share of cases already reported for that age of week (the cumulative distribution from
`reporting_delay_cdf`, converted to weeks). The result is a point estimate; an honest interval needs a count model (negative binomial) and belongs in R or Python.
Report the nowcast next to the raw count and label it 'estimated'.

**Early-warning limits beyond the normal rule (`poisson_upper`).** For weekly counts of a few cases, the normal-based rule in `ews_sormas_rules` is too tolerant of random
spikes; use the exact Poisson upper limit of the expected range (`poisson_upper(mean)` returns the smallest integer exceeded with probability at most 5 %) or a negative-binomial limit
when counts are over-dispersed. A Farrington-flexible model (regression with trend and seasonality, reweighting past outbreaks) is the standard in surveillance and lives in the R package
`surveillance`; do not rebuild it in SQL.

**Logistic growth of a lineage.** Use GenoSuv's `GenomicGrowthRates` (logistic regression of the label against the rest by month, with a 95 % interval). If DAVT refits it with its own
coverage corrections, state the model and compare the interval.
"""

ROLES = [("Genomic epidemiologist", "what a lineage, a cluster or a divergence can and cannot say"),
         ("Biostatistician", "intervals, minimum n, and why medians are not averaged"),
         ("Laboratory QA specialist", "quality gates, turnaround and laboratory comparisons"),
         ("Surveillance epidemiologist", "denominators, case definitions, delay and right truncation"),
         ("Data engineer", "joins, keys, views and refresh"),
         ("Privacy and ethics officer", "small cells, tiers, wording")]


def _translation_table() -> str:
    lines = [ln for ln in sqlgen.__doc__.splitlines() if ln.startswith("|")]
    return "\n".join(lines)


def _fence(sql: str) -> str:
    return "```sql\n" + sql.strip() + "\n```"


def generate() -> str:
    load_all()
    cat = catalog_mod.load()
    by_id = {r["id"]: r for r in cat["analytics"]}
    out = ["# DAVT analytics cookbook", "",
           "Generated from the recipe registry (`genosuv/davt/cookbook/`) and the catalog by `genosuv davt-cookbook --markdown docs/davt/03_analytics_cookbook.md`. Do not edit by hand.", "",
           "One recipe per analytic. Every recipe is written once and rendered to two dialects:", "",
           "- **ANSI / SQLite** (`sql/ansi/analytics/<recipe>.sql`): **executed** in the tests against a synthetic bundle; the result equals the pure-Python reference exactly.",
           "- **T-SQL for SQL Server** (`sql/tsql/analytics/<recipe>.sql`, shown below): **translated, not executed** by GenoSuv (no SQL Server was available). "
           "Run the self-check bundle (`docs/davt/testdata/`) against your database and compare with `expected/` before trusting a number.", "",
           "Written by a team: " + "; ".join(f"**{a}** ({b})" for a, b in ROLES) + ".", "",
           "## Before you start", "",
           "1. Load payloads with the procedure in `docs/davt/01_ingestion.md` (current rows are `IsCurrent = 1 AND IsDeleted = 0`).",
           "2. Create the conformed views in `docs/davt/02_sormas_joins.md` (SORMAS Lassa cases, lab results, place and date maps, weekly incidence).",
           "3. Read `docs/davt/04_governance_disclosure.md`: anything you derive from the restricted join, or by combining public tables with SORMAS, needs the disclosure rules there.", "",
           "Five rules every recipe follows: read current rows only; a Suppressed row means *withheld*, never zero; a Pooled row is not additive with the rows it absorbed; counts are summed over current runs "
           "(right only if runs hold different samples); medians are never averaged.", "",
           "## Translation table (ANSI to T-SQL)", "", _translation_table(), "",
           "Both dialects use the nearest-rank percentile rule (`rank >= (p x n + 99) / 100` with integer division) so that medians and 90th percentiles agree exactly; "
           "`PERCENTILE_CONT` interpolates and would give different numbers.", ""]
    out += ["## Recipe index", "", "| Recipe | Answers (catalog ids) | Tier | Reads |", "|---|---|---|---|"]
    for r in REGISTRY.values():
        if r.kind == "analytic":
            out.append(f"| [{r.id}](#{r.id}) | {', '.join(r.serves) or '(support)'} | {r.tier} | {', '.join(r.tables)} |")
    for r in REGISTRY.values():
        if r.kind == "internal":
            out.append(f"| [{r.id}](#{r.id}) | {', '.join(r.serves)} | {r.tier} | (a GenoSuv page or file, no SQL) |")
    out.append("")
    out += ["## Recipes", ""]
    for r in REGISTRY.values():
        if r.kind != "analytic":
            continue
        first = next((by_id[i] for i in r.serves if i in by_id), None)
        out += [f"### {r.id}", "", f"**{r.title}**", ""]
        if r.serves:
            out.append("Answers: " + "; ".join(f"`{i}` ({by_id[i]['status']}, {by_id[i]['tier']})" for i in r.serves if i in by_id) + ".")
        out.append(f"Tier: **{r.tier}**. Refresh: {r.refresh}. Files: `sql/ansi/analytics/{r.id}.sql` (executed in tests), `sql/tsql/analytics/{r.id}.sql` (translated, not executed).")
        out.append("")
        if first:
            out += [f"- **Question.** {first['question']}", f"- **Definition.** {first['definition']}"]
        out += [f"- **Reads.** {', '.join(r.tables)}" + (f"; SORMAS fields: {', '.join(r.sormas)}" if r.sormas else ""),
                f"- **Output columns.** {', '.join(r.columns)}", f"- **How to read it.** {r.reads}"]
        if r.needs_python:
            out.append(f"- **Outside SQL.** {r.needs_python}")
        out += ["", "T-SQL (SQL Server), translated and not executed here:", "", _fence(r.render("tsql")), ""]
        if r.pitfalls:
            out += ["**Pitfalls**", ""] + [f"- {p}" for p in r.pitfalls] + [""]
        out += [f"- **Minimum n and suppression.** {r.min_n or 'Not applicable.'}", f"- **Recommended visual.** {r.visual}"]
        if r.qa:
            out.append("- **QA checks.** " + " ".join(r.qa))
        if first:
            out.append(f"- **Method and assumptions (catalog).** {first['statistical_method']} Assumptions: {first['assumptions']} Known biases: {first['known_biases']}")
        out.append("")
    out += [RT_SECTION, "## Appendix A. Analytics shown from a GenoSuv page or file (no SQL)", ""]
    for r in REGISTRY.values():
        if r.kind == "internal":
            out += [f"### {r.id}", "", f"**{r.title}** (answers `{', '.join(r.serves)}`, tier {r.tier})", "", r.note, ""]
    out += ["## Appendix B. Blocked or future analytics", "",
            "Not computed by any recipe because the data are not available yet. The catalog says exactly what is missing.", "",
            "| Id | Status | Why | Needs |", "|---|---|---|---|"]
    for r in cat["analytics"]:
        if r["status"] in ("needs_input", "future_support", "not_possible"):
            need = r.get("future_support_needs") or ""
            out.append(f"| {r['id']} | {r['status']} | {(r.get('needs') or '').replace('|', '/')} | {need.replace('|', '/')} |")
    out.append("")
    return "\n".join(out)


JOINS_TEXT = """# Joining GenoSuv payloads with SORMAS on the DAVT side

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

__VIEWS__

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
"""


def joins_markdown() -> str:
    load_all()
    parts = []
    for r in REGISTRY.values():
        if r.kind != "view":
            continue
        parts += [f"### {r.id}", "", f"**{r.title}** (tier: {r.tier}). Files: `sql/ansi/views/{r.id}.sql` (executed in tests), `sql/tsql/views/{r.id}.sql` (translated, not executed).", "", r.reads, ""]
        if r.sormas:
            parts += [f"SORMAS columns used: {', '.join(r.sormas)}.", ""]
        parts += ["```sql", r.render("tsql").strip(), "```", ""]
        if r.pitfalls:
            parts += ["Pitfalls:", ""] + [f"- {p}" for p in r.pitfalls] + [""]
    return JOINS_TEXT.replace("__VIEWS__", "\n".join(parts).rstrip() + "\n")
