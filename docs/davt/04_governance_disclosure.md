# Governance and disclosure control for DAVT analytics

For the privacy and ethics officer, and for every analyst who publishes. GenoSuv applies disclosure control **before** it sends a public payload. That protects only what GenoSuv sends. As soon as DAVT combines GenoSuv's
tables with SORMAS, or derives a new table, the risk is DAVT's, and the rules below apply to what DAVT publishes.

## 1. Tiers and roles

| Tier | What it holds | Who may query | Where it goes |
|---|---|---|---|
| **Public** (`genomics.*`) | Aggregates only: state level unless the run used LGA detail, small cells pooled or withheld, no identifiers, month-level dates | Analysts (`genomics_analyst`); the public visualisation reads **published views only** | May feed public charts after the rules in section 3 |
| **Restricted** (`genomics_restricted.*`, enabled Dec 2026, see `09_restricted_tier_enabled.md`) | One row per sequenced sample, keyed by the SORMAS case key (`EpidNumber` or `CaseId`) | Named people in `genomics_restricted_reader`; nobody else, including analysts and the public layer | Never published, never exported. Aggregate it (section 3) before anything leaves the secure side |
| **Internal** | Pipeline and operations information | Data engineers | Operations pages |

Rules for the roles (see `sql/tsql/ingest/00_permissions.sql`, generated, not executed): the analyst role is denied `genomics_restricted` and `IngestQuarantine`; the public reader is denied both schemas and sees only
the published views; the loader executes the procedures and has no interactive use. Review the membership of `genomics_restricted_reader` every quarter and when someone changes role. Log every query on the restricted schema (SQL Server audit).

## 2. Suppressed is not zero

| In a GenoSuv table | Meaning | What to show |
|---|---|---|
| `Suppressed = 1`, count NULL | Withheld because it was below k | "withheld" (hatched), never 0, never a blank that reads as none |
| `Pooled = 1` | Several small categories combined ('Other') | "Other places (pooled)"; do not add it to the rows it absorbed |
| Count is NULL and `Suppressed = 0` | Not applicable or not available | "not available" |
| Count is 0 | Really zero | 0 |

Never sum a column and present the sum as a total without saying how many cells were withheld: write "among visible cells". A recipe that needs a denominator uses visible cells only and says so.

## 3. Rules for anything DAVT derives

Apply all of them; one is not enough.

1. **Small-cell rule.** No count below k = 5 in a published cell, including counts of cases, sequenced samples and people. Use `HAVING COUNT(*) >= {K}` as the recipes do. Raise k, never lower it, for rare conditions or small places.
2. **Complementary suppression.** If a row or column total is published and one cell in it is withheld, a second cell must be withheld too (the next smallest), or the total must go. Otherwise the hidden cell is total minus the visible ones.
   Example: a month's total is 23, three cells show 8, 7 and 5, one cell is withheld: it is 3. Withhold the 5 as well, or drop the total.
3. **No subtraction attacks across overlapping aggregates.** Two published tables that overlap (all places by month, and each place by quarter) let a reader subtract one from the other. Before publishing a new cut, ask whether
   it can be subtracted from one already online; if so, coarsen it. Never publish the same population at two geographic or time resolutions in the same dashboard without checking.
4. **Minimum denominators.** Do not publish a proportion, interval or growth rate whose denominator is below the minimum n in the recipe (usually 20). A share of 3 over 4 is not information.
5. **Place by week by lineage is too fine.** Never publish a cell defined by place, week and lineage together: at Lassa case counts almost every cell is a handful of people. Publish place by quarter, or lineage by month,
   not both at the finest level.
6. **Never publish case-level rows.** No row per person, no row per sample, no list a reader could match to a news report or a health facility. A scatter plot of one point per case with age, place and date is a case-level
   table drawn as a picture.
7. **Geographic detail.** State level by default. LGA or health-facility detail only with the ethics committee's agreement and only where every cell clears the rules above; never a map that shows a single case.
8. **Time resolution.** Month for genomic results; ISO or epi week for incidence; never an exact onset or collection date. For outcomes, publish after the reporting window has passed so that recent cases do not stand out.
9. **Clinical free text and exact ages never leave SORMAS.** Use bands.
10. **Join risk.** Joining the restricted table to SORMAS creates case-level rows that carry age, sex, place and dates. Do that on the secure side and aggregate immediately; keep no intermediate case-level table with an exposed name.

## 4. Wording

- Say **"consistent with"**, **"among sequenced cases"**, **"among visible cells"**. Do not say "caused by", "spread from A to B", "the Lassa death rate", "outbreak" (unless a public-health body has declared one).
- Never attribute a case, a death or a cluster to a person, a household, a facility or a community. Never name a place as "the source".
- A lineage label is a lineage only when `LabelIsLineage = 1`; otherwise write "nearest-reference group".
- Describe what was sequenced, not what happened: sequencing is selective. Print the coverage (recipe `coverage_share_of_cases`) next to any lineage chart.
- Lassa is mostly rodent-to-human. A transmission chain, an Rt or a cluster is a hypothesis about part of the picture, never the whole.
- Pre-vaccine baselines are baselines, not "escape". There is no licensed Lassa vaccine.
- Every published chart carries the **provenance footer** (recipe `provenance_footer`: PayloadId, schema version, the first 12 characters of the settings hash) and the **caveat line** of its recipe.

## 5. Misuse risks to think about before publishing

| Risk | Example | Mitigation |
|---|---|---|
| Stigmatising a place | A map shaded dark for one LGA, widely shared as "the Lassa district" | State level; show coverage; name the denominator; no "hotspot" wording |
| Stigmatising a group | Age or occupation shown as a risk factor from a selected sample | Describe selection (recipe `cov_representativeness`) next to any profile; no causal wording |
| False reassurance | A low count in a place with little sequencing | Show coverage and "no genomes sequenced" status (recipe `equity_sequencing_place`) |
| Rankings | A league table of laboratories | Do not publish; internal feedback only |
| Over-reading small numbers | A lineage "rising" from 2 to 5 genomes | Minimum n; intervals; grey low-n months |
| Re-identification by a journalist | A rare lineage in a small place in a given month | Rules 1 to 7; raise k for rare lineages |

## 6. Consent and scope

GenoSuv builds the public tier from the **anonymised public release** only and only after the laboratory has confirmed that consent and ethics cover public release (`confirm_release` and a salt file). DAVT must
not widen that: do not use a payload for a purpose that its consent scope does not cover, and keep the record of which approval covered which payload next to its PayloadId. Restricted results are covered by their own
approval and their own retention rule. When SORMAS contact-tracing data arrive, add them only after a new review: contact data are more sensitive than case data.

## 7. Retention and reproducibility

- Keep every payload's rows and envelope for as long as a published chart cites its PayloadId (section 5 of `01_ingestion.md`). A published number that cannot be reproduced is a liability.
- Restricted data: the shortest period the approval allows; delete by `DELETE` on the restricted tables when it ends and record the date.
- Pin the **cookbook version** and the **catalog version** with the payload: a recipe change that alters a number is a new minor version recorded in `docs/davt_changelog.md`.
- Re-run the self-check bundle after every database or procedure change and file the result.

## 8. Incidents

| What happened | Do |
|---|---|
| A small cell or a case-level row was published | Take the chart offline at once; set `IsDeleted = 1` on the payload's rows only if the data themselves were wrong; tell the data steward and the privacy officer the same day; record what was exposed, to whom, for how long; fix the rule that failed and add a test |
| A restricted query was run by someone outside the role | Revoke, check the audit log for what was read, tell the data steward |
| A payload was quarantined or failed a check | Do not publish from it; ask the sender to rebuild; keep the quarantine rows |
| A mapping was wrong (a place, a code) | Withdraw affected charts, correct the mapping in the one view, re-run, re-publish with a note |
| A credential was exposed | Rotate it, then check the push log for any use |

## 9. Accessibility and plain language for public visuals

- Write for a reader without statistics or genomics training: short sentences, no jargon on the chart (say "share of sequenced cases", not "proportion of genomes"), define a term once on the page.
- Every chart has a title that states the finding or the question, a one-line caption with the denominator and the period, and the caveat line.
- Colour: use a colour-blind-safe palette (single hue for ordered values; for categories use a validated set and direct labels); never colour alone, add a shape, a label or a pattern. Contrast at least 4.5 to 1 for text.
- Withheld cells are hatched or labelled "withheld", not left blank.
- Provide the numbers as a table behind every chart (screen readers cannot read a plot) and alternative text that states the main pattern, not "a chart".
- Intervals are drawn, not hidden, whenever the denominator is under 100; say what the interval is ("95 % range").
- Dates and weeks state their definition (ISO or Sunday start); units are on the axis; no dual axes without need; start bars at zero.
- Test the page on a phone and with the browser zoomed to 200 %.

## 10. Publishing checklist

1. The recipe is `available` or `needs_sormas` in the catalog and its self-check passes on your database.
2. Rules 1 to 10 of section 3 hold for the table that feeds the chart.
3. Coverage (or the selection check) is on the page.
4. The wording passes section 4; no individual, household, facility or community is identified.
5. The footer carries the PayloadId and settings hash; the caveat line is present.
6. Someone other than the author has read the numbers against the recipe's QA checks.
7. The approval that covered the payload is recorded next to its PayloadId.
