# Genomic surveillance on DAVT: implementation plan for the DAVT team

Hand-over document, written for the DAVT developers. Maintained by hand (not generated). The GenoSuv-side facts it cites are in `docs/davt_contract.md` and `docs/analytics_catalog.md`.

Audience: the DAVT team (SQL Server, database `SecureNigeria`, which already holds SORMAS). GenoSuv is a data supplier here. Nothing in this plan asks DAVT to run
bioinformatics. DAVT loads what GenoSuv sends, joins it to SORMAS in SQL, and publishes charts.

## 1. Goal and what DAVT does and does not do

Goal: give surveillance epidemiologists genomic answers next to the case data they already use: what is circulating, where, how fast, whether cases are linked,
whether sampling is good enough to trust any of it, and what to sequence next.

| DAVT does | DAVT does not |
|---|---|
| Load GenoSuv payloads, keep history, mark the current one | Process reads, build trees, call lineages or run models |
| Join genomic tables to SORMAS by place, date, outcome, age band | Receive patient identifiers from GenoSuv (public tier) |
| Compute the SQL analytics in the cookbook (denominators, shares, delays, concordance) | Re-derive counts that GenoSuv suppressed (small cells) |
| Publish public charts with disclosure control and stated caveats | Present a genomic result as proof; every recipe has a Pitfalls note |

## 2. What GenoSuv sends (the contract you build against)

Everything is in the GenoSuv repository under `docs/davt/` and `docs/davt_*.md`; the rules below are summarised so you can plan without reading it all first.

- **Transport.** One JSON envelope per payload, `POST /v1/payloads`, `Idempotency-Key: <PayloadId>`, bearer token, https only, optional gzip. Reply `201 accepted`, `200 duplicate`, `4xx` errors, `422` with an error list. A reference receiver (`genosuv davt-mock-server`) is the conformance target.
- **Versioning.** Schema 1.0.0 today. Additive changes (new table, new nullable column) are minor versions; a receiver must ignore tables and columns it does not know. Breaking change means `/v2/`.
- **Tiers.** `PublicAggregate` (aggregates, month-level dates, state-level places, small cells pooled or withheld) and `RestrictedCaseLevel` (`GenomicCaseResults`, keyed by `EpidNumber`/`CaseId`; secure side only, separate endpoint and token, never mixed with public tables).
- **Tables (public).** Six dimensions (`GenomicDimPlace`, `Date`, `Lineage`, `Segment`, `Lab`, `Assay`) and the facts: run and sample funnel, sequencing by period and place, lineage by month and by ISO week and place, completeness, QC failures, turnaround stages, Ct band, age and sex, sequenced demographics, outcome by lineage, variant frequency, clusters, SNP distances, growth rates, divergence, diversity, depth, assay mismatch, negatives audit, evolution screens, phylogeography transitions, TMRCA skygrid, Rt estimates, early-warning signals; plus `GenomicCatalog`, `GenomicPipelineVersions`, `GenomicMetadataCompleteness`, `GenomicSuppressionReport`, `GenomicDataQualityChecks`. Reserved and empty until contact tracing exists: `GenomicClusterConcordanceSummary`, `GenomicContactLinkConcordance`.
- **Meanings you must keep.** `NULL` = not applicable or not available. `Suppressed = true` = withheld, never zero. `LabelIsLineage = false` means the label is a nearest-reference group, not a lineage. `Period` is a collection month, not an onset month.
- **What is generated for you.** Data dictionary (`genosuv/data/davt/data_dictionary.json`, `docs/davt_data_dictionary.md`), JSON Schemas (`genosuv/data/davt/schema/v1/`), ANSI and T-SQL DDL, load procedure `genomics.usp_LoadPayload`, permissions, monitoring queries, 8 conformed views, 61 analytic recipes (ANSI executed against a synthetic bundle; T-SQL translated but never run on SQL Server), test vectors in `docs/davt/testdata/`.

## 3. Phased plan

### Phase 0: environment and agreement (week 1)
1. Create schema `genomics` and roles in `SecureNigeria`; apply the generated T-SQL DDL (`genosuv davt-ddl --dialect tsql`), review permissions with the DBA and security officer.
2. Stand up the public endpoint `/v1/payloads` (https, token from a secrets store, 401/403/413/422 handling, idempotency by `PayloadId`). Validate it against `genosuv davt-mock-server` conformance cases. Build the restricted endpoint after the public one is stable (`09_restricted_tier_enabled.md`).
3. **Run the T-SQL self-check on real SQL Server**: load `docs/davt/testdata`, run every recipe, compare with `expected/`. This is the first time the T-SQL runs; budget time for dialect fixes and send them back to GenoSuv as issues.
4. Decisions to record: geo level (state or LGA), k-anonymity (default 5), retention of archived payloads, who owns each recipe (the catalog has an `owner_role` per analytic).

### Phase 1: ingest and conform (weeks 2-3)
1. Implement ingestion: `OPENJSON` load per table, `IngestedAt`, `IsCurrent` (supersede by run and `GeneratedAt`), `IsDeleted`; reject payloads that fail the schema; log accepted, duplicate and rejected payloads.
2. Build the conformed views that join GenoSuv to SORMAS: current Lassa cases, laboratory results, places (`GenomicDimPlace.SormasName` to `ResponsibleRegion`/`ResponsibleDistrict`), dates (`GenomicDimDate`, ISO and Sunday-start weeks). Resolve **unmatched places** (`MatchStatus = unmatched`) with a mapping table owned by DAVT.
3. Monitoring: payload freshness, row-count drift, suppression counts, `GenomicDataQualityChecks` failures surfaced on an operations page.
4. Gate: two consecutive real payloads load, supersede correctly, and every data-quality check is reviewed by a person.

### Phase 2: core genomic surveillance, public (weeks 4-7)
Build in this order; each row names the question the epidemiologist asks and the tables it reads. Recipes already exist for most of these.

| # | Analytic | Question | Reads | SORMAS join |
|---|---|---|---|---|
| 1 | Sequencing coverage and equity | Are we sequencing enough, and where? Who is missed? | SequencingByPeriodPlace, SequencedDemographics | reported cases by place, age, sex, outcome (denominators) |
| 2 | Run and sample funnel, QC failures, completeness | Is the genome good enough to act on? Where do samples drop out? | SampleFunnel, QcFailureReasons, CompletenessByPeriod, DepthBands | sample dates, laboratory result |
| 3 | Turnaround | How long from onset to sequence, and which stage delays? | TurnaroundStages | DateOfOnset, DateSampleCollected, DateOfReport |
| 4 | Lineage and variant trends | What is circulating, and is a lineage gaining share? | LineageByPeriod, LineageByWeekPlace, GrowthRates, VariantFrequencyByPeriod | none (add reported-case context) |
| 5 | Geographic spread | Where did lineages appear first, which places link? | LineageByWeekPlace, PhylogeographyTransitions | place |
| 6 | Cluster and chain signals | How many clusters, how large, is growth real or a sampling artefact? | ClusterSummary, SnpDistanceDistribution | place, period |
| 7 | Reproduction number and early warning | How fast is it spreading; is a signal real? | RtEstimates, EarlyWarningSignals | incidence by onset date (SORMAS) for incidence-based Rt and nowcast |
| 8 | Outcomes by lineage | Is a lineage associated with outcome? (association only) | OutcomeByLineage | CaseOutcome |
| 9 | Divergence, diversity, evolution screens, TMRCA | Is something diverging or recombining; how old is the outbreak? | DivergenceFromReference, DiversityByGroup, EvolutionScreenSummary, TmrcaSkygrid | none |
| 10 | Assay and drug-target relevance | Do diagnostic assays still match what circulates? | AssayMismatchSummary | none |
| 11 | Data quality and provenance | Can I trust this release? | MetadataCompleteness, PipelineVersions, NegativesAuditSummary, DataQualityChecks | none |

Gate per analytic: recipe output equals the reference on the test bundle; epidemiologist signs the wording; privacy officer signs the disclosure rule; chart shows `Suppressed` rows as hatched, not zero.

### Phase 3: dashboards (weeks 6-9, overlaps Phase 2)
- Four pages: **Situation** (coverage, lineages, Rt, signals), **Where** (place and week), **Quality** (funnel, turnaround, completeness, provenance), **Methods and limits** (every caveat in plain language).
- Rules: every chart carries its caveat line from `GenomicCatalog`; show "among visible cells" where cells were pooled; the newest Rt window is hatched as provisional; a sample-based Rt is never labelled incidence-based Rt.
- Use `docs/dashboard_framework.md` and `docs/dashboard_mock.html` as the layout reference.
- **Lineage overview page (Banyan-style):** `docs/davt/banyan_mock.html` is the reference design. Open it in a browser; it needs no server and uses synthetic data only. It shows lineage cards with trends and derived status, a mutation list, state cards, bubble map and lineage-by-state matrix, a synthetic tree, a time brush, and drill-down by lineage or state. A link such as `banyan_mock.html#lin=VII&state=Edo&view=map&last=12` opens a chosen view. Its last section maps every component to a DAVT table and flags what is missing (a national roll-up, carriers by lineage, and a decision on the tree).

### Phase 4: analytics that need data DAVT must supply (weeks 8-12)
These are `needs_sormas` or `needs_input` in the catalog. They become possible only when DAVT provides the inputs.
- **Incidence-based Rt, nowcast, weekly early-warning rules**: weekly case counts by onset date and report date from SORMAS (the `case_counts` file or a SQL view); needs a reporting-delay distribution.
- **Lead time of genomic over epidemiological detection**: SORMAS report dates and at least several archived payloads.
- **Sequenced share of reported cases, representativeness, sequencing favours early or late presentation**: SORMAS denominators.
- **Skygrid against reported cases**: BEAST payload plus case counts.
- **Deposition and ethics status**: a register DAVT or the lab maintains (accession numbers, approvals); GenoSuv only records consent.

### Phase 5: later capabilities, request from GenoSuv as additive schema 1.1.0 tables
GenoSuv has built these analytics but they are not yet in the payload. DAVT should ask for them once Phases 1-3 are stable; each is a new public table, so loading them is additive.

| Analytic | Question | Notes for DAVT |
|---|---|---|
| Wastewater lineage abundance | What circulates in the community beyond clinical testing? | Place and week only, never a site; k applies to sites; join to clinical lineages by place and ISO week for lead-time and gap analyses |
| Importation summary | How many separate introductions into a place; how much is local spread? | Counts depend on who was sampled; show with sampling coverage beside it |
| Cluster rule-in and rule-out summary | Are cases close enough, for the days between them, to be one chain, and is closeness informative here? | Only counts per period and place; pair-level verdicts are case-level and belong to the restricted tier |
| Superspreading summary | Do a few cases cause most onward spread? | Hypothesis from inferred chains; show interval |
| Sampling completeness | How much diversity is unseen; what share of cases is sequenced? | Chao1 is a lower bound |
| Sampling plan | Where should the next sequencing capacity go? | A recommendation for a person, not a schedule |
| Outside-signal lead | Does a syndromic, mobility, search or wastewater series lead the genomic one? | DAVT must name and supply the outside series first |

DAVT-side work per item: new table in DDL, one view, one recipe with pitfalls, one chart, catalog entry. Contact-tracing concordance and the restricted case-link table wait on DAVT confirming the SORMAS contact schema (current contact field names are placeholders).

## 4. Governance and safety (applies to every phase)
- The restricted tier is **enabled** (decision of the programme owner, December 2026): DAVT limits access to named users. Restricted payloads still never share a table, endpoint or token with public ones; see `09_restricted_tier_enabled.md` for the conditions.
- No identifiers, exact dates, coordinates or free text in public tables; month-level dates, state-level places.
- Never subtract or re-aggregate to recover a suppressed cell; never present a withheld cell as zero.
- Wording rules: "supported" is not "proven"; a lineage share is a share of what was sequenced, not a growth rate; outcome by lineage is association, not cause; an Rt from sequenced samples is not incidence-based Rt.
- Keep `docs/davt/04_governance_disclosure.md` as the checklist; every published chart has an owner who can answer "what does this not tell us".

## 5. Roles
Data engineer (Phases 0-1), SQL developer (recipes, views), surveillance epidemiologist (wording, case definitions, which date to use), genomic epidemiologist (what a lineage or cluster can say), biostatistician (intervals, minimum n), laboratory QA (quality and turnaround), privacy and ethics officer (disclosure, restricted tier), dashboard developer (Phase 3).

## 6. Acceptance criteria
1. Payload round trip with the reference sender: accepted, then duplicate on resend, bad payload rejected with a readable error.
2. T-SQL recipes on real SQL Server equal `docs/davt/testdata/expected/` for every recipe published.
3. No public table contains an identifier, a count between 1 and k-1 or an exact date (checked by SQL monitoring queries and by a person).
4. Each published chart shows its caveat and its data cut-off month and generation date.
5. Two consecutive payloads superseded correctly; a late-arriving older payload does not overwrite a newer one.
6. A named owner and refresh cadence per analytic.

## 7. Risks and how to handle them
| Risk | Handling |
|---|---|
| T-SQL never executed on SQL Server | Phase 0 step 3; log every dialect fix and return it to GenoSuv |
| Place names do not match SORMAS | DAVT-owned mapping table; show unmatched places on the operations page |
| Sequenced cases are not representative of all cases | Always display coverage and representativeness beside lineage and outcome charts |
| Small numbers (Lassa has few cases per place) | Pooled and withheld cells are expected; use month and state, not week and LGA, by default |
| Contact schema not final | Keep the reserved tables empty; do not invent field names |
| Pathogen coverage differs (Lassa is the primary profile) | Scope the first release to Lassa; add pathogens by profile id |

## 8. What the DAVT team should confirm before starting
- Geo level and k-anonymity value.
- Who owns the SORMAS extract and the weekly case-count view.
- Whether wastewater and any outside series (syndromic, mobility, search) will exist on DAVT, and at what place level.
- Date of the first real payload from GenoSuv.
- Whether bacterial pathogens are in scope; the GenoSuv toolkit is viral, so bacterial typing (MLST, cgMLST) is not supplied.
