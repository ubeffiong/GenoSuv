# Dashboard framework (packs and panels)

`genosuv dashboard RESULTS --kind lineage|assays|...|all` writes ONE self-contained HTML file (no network, works offline) from a results folder, plus the restricted `dashboard_id_map.tsv`.
Python computes every number; the page only draws them. Code: `genosuv/dashboard/` (Python), `genosuv/data/dashboard/` (`template.html`, `style.css`, `core.js`, `pack_<kind>.js`).

## Add a pack
1. Python: write `build(R, **opts) -> dict` returning `common.pack_payload(id, title, tabs, panels, rules)` (`R` is a `common.Results`). Register it: put `PACK = {"kind": "assays", "build": build, "js": "pack_assays.js"}` in a module listed in `dashboard.OPTIONAL_PACK_MODULES`, or call `dashboard.register(kind, build, js_file)`.
2. JS: `genosuv/data/dashboard/pack_<kind>.js` calls `GS.pack({id, title, tabs:[{id, panels:[{id, wide, render?}]}]})`. `wide` = grid columns of 12. `render(el, data, ctx)` is optional: without it the shared renderer for `data.type` runs. New drawing code goes in `GS.renderer('mytype', (el, data, ctx) => ...)`.
3. Add the new file name to `pyproject.toml` package-data if it is outside `data/dashboard/*`. Add a test that builds the pack on a fixture and checks each panel's status.

## Add a panel
Write `def p_xxx(S): ...` returning `common.ok(id, title, caption, type=..., ..., table=common.table_of(cols, rows), note=...)`, `common.not_assessed(id, title, need, setting)` or `common.insufficient(id, title, n, minimum)`. Rules: no invented data; every `ok` panel carries `table` (the numbers plotted: it becomes the Table view and the CSV); wrap risky panels so an exception turns into `not_assessed`.

`tests/test_disclosure.py` is the rule for the dashboard as a whole, not pack by pack: it builds every pack from its fixture and checks that no table names a person or a place on disk, that no count of people by a person attribute falls between 1 and k-1, that a `<k` cell in a row that is a partition cannot be recovered by subtracting the other parts from the total, and that every public page says somewhere that small counts are withheld (an internal page instead says it is internal). Laboratory measurements of a sample (QC tiers, failure reasons, Ct bands, screen outcomes) are outside the pooling rule, as this document already states, and so are counts of things that are not people: pairs in a distance bin, positions, or the sample sizes along a rarefaction curve.

## Privacy rules (non-negotiable)
* Sample rows use `R.labels(sample_id)` (S001...). The page is public-safe: identifiers are never shown, `show_ids` is accepted and ignored by `dashboard.build` (`meta.show_ids` is always false), and the key goes to `dashboard_id_map.tsv` only.
* Any count of people by place, period, lineage or other person attribute below `R.k` is pooled with `pool_small`/`compose` (never hidden next to a shown total). Lab-operational counts (QC tiers, failure reasons) are not about persons and are not pooled.
* State level by default; LGA only when `geo_level = lga`. Dates to the month at most. No free text.
* Honesty: a clustering label is never called a lineage (`R.lineage_field()`); segments are never collapsed; thresholds are captioned as operational defaults; screens are called screens.

## JSON contract (`dashboard.build`)
`{schema:1, meta:{run, pathogen:{id,name,segments}, generated, version, n_samples, k, geo_level, show_ids, params_hash, versions[], banner}, packs:[{id, title, strip:[{l,v}], cats:[...], tabs:[{id, title, kpis:[{l,v,n}], panels:[panel ids]}], panels:{id: panel}, rules:[{title,text}], shared:{...}}]}`.
`panel = {id, title, caption, status: ok|not_assessed|insufficient, type, table:{columns,rows}, note, need, setting, n, minimum, ...type fields}`. Categories take their colour from `pack.cats` order (max 7 + 'Other'): never from rank.

## Front-end helpers (`ctx`, and `GS.draw.*` for pack code)
`ctx.H/S` (HTML/SVG element), `ctx.svg(el,w,h,label)`, `ctx.linear/band/ticks/extent`, `ctx.axisX/axisY/gridY`, `ctx.legend`, `ctx.table`, `ctx.tip` and `ctx.hover(node, html)`, `ctx.catColor`, `ctx.fmt`, `ctx.notAssessed`, `ctx.csvDownload/svgDownload/pngDownload`, `ctx.kpi`. Shared drawing: `GS.draw.hbars/heat/scatter/lineBand/layoutTree/drawTree`. Shared renderer types: `bars barspct barsn barsgrid heat matrix stackpct stackperiod table rarefaction profile hist forest scatter clock tiers sampleqc pipeperf mantel casesseq module tree tangle tiles drill cards_div novelty`.
Look (shared with the PlasBench report): deep green header with an eyebrow line (`Genomic surveillance dashboard · <pack title>`), the pathogen as the title and a `Run:` line; below it a sticky white pill bar of tabs, the pack `strip` as metric cards with a green top stripe, and `meta.banner` as a "Read this first" callout. Serif for reading text (captions, notes, live readings, help), sans for controls, tables and charts. Pack code colours with tokens, never hex: `--bar` (single-series bars), `--track` (the empty part of a bar), `--c1..--c8` (categories), `--s100..--s700` (sequential, green), `--ok/--warn/--bad` (+`-bg`). The header's Colour-blind safe button sets `data-cvd="1"` on the root, which swaps `--c*`, `--bar` and `--s*` to an Okabe-Ito set; dark mode has its own values for every token.
Packs and tiers: every pack carries `pack["tier"]` = `public` or `internal`. `kind="all"` builds the public packs and puts the **overview** pack first (`overview.build(R, packs=...)` summarises the statuses the other packs reported, so it is built last and shown first); **operations** is `internal`, never in `all` and never in a DAVT export, and is written only when it is named in `dashboard_kinds`. Panels about people are pooled at k as usual; operational counts (tasks, libraries, QC gates) are not, because they describe laboratory work rather than persons. `R.primary()` gives one row per patient (the sample table may hold repeat libraries; `R.table` is already the primary set), `R.run_file(rel)` reads run-level JSON beside the results folder, and `R.genome_ready()` counts samples meeting the completeness and depth gates.
Every panel's Table view is sortable (click or Enter on a heading, `aria-sort` follows) and, from eight rows up, filterable; `R.genome_ready()` reports the gate it actually applied (`rule`, `depth_applied`) and `R.genome_ok(row)` applies that same gate to one row, so every 'usable genome' count on every page means the same thing. The lineage pack adds a frozen baseline (`baseline_window`, two months): substitutions inside the window are the comparison set, so 'new since' does not drift as samples are added.
Setup panels: a panel whose answer depends on a choice carries a `<details class="setup">` table of selects and segmented buttons (group by, colour by, split by, show as, threshold, linkage), and every combination it offers is precomputed and pooled at k in Python, so a choice can never reveal a small cell. The lineage `explore` panel and the alignment `clusterscan` panel both work this way; clicking a point in the scan opens that threshold.
Comparing runs: `genosuv/runrecord.py` writes one small aggregate record per run (`results/pipeline_info/run_record.json`, written when a job ends) holding counts, durations, per-process task statistics, the watched settings and a settings fingerprint, with every string passed through `scrub()` so no path, host or identifier reaches it. `dashboard --runs-root FOLDER` (or `runs_root=` in `build`) turns on the internal operations pack's third tab: run history, where runs stop, step time per run and settings drift. Runs are labelled `Run 1..n` in order, never by folder name, and a run without a record is reconstructed from its folder and marked as such.
AMR target map (`amr_track`): each drug-target protein to scale on one residue axis, with annotated regions on sub-lanes above it, a lollipop per marker (carriers over readable genomes, Wilson interval, hollow and dashed where the count is withheld, shaded by evidence level) and the readable fraction per residue underneath, hatched where nothing was read. Clicking a marker pins it and emits `amr_marker` on the shared bus; the rest of the pack highlights rows and labels that name it. The payload comes from `30_amr/amr_track.tsv`, one aggregate row per screened residue.
AMR marker screen (`amr_grid`): markers against groups (place, quarter, lineage) with three views computed from one set of counts (share, rescaled within the marker, rank), three cell states (shown, `<k`, too small to assess), and a Fisher comparison of the two largest groups with Holm adjustment. Clicking a marker name pins it on the same `amr_marker` bus the target map uses.
AMR novel variation (`amr_novel`): an entropy or conservation landscape per residue with a readable band underneath, a click-to-open sequence logo (letter height = information, residues below k pooled as `other`), a ranked table of substitutions absent from the marker table, and per-region statistics that wait for ten readable residues.
AMR minority variants (`amr_minor`): coverage bars separating "below the depth gate" from "no reading at all", frequency bands per marker as aggregates with small bands withheld, a depth-against-frequency grid, the gate each reading met, and binomial detection-power curves that use no sample data and so show even when no within-host table exists.
AMR spread (`amr_spread`): carrier shares per lineage with Wilson intervals, and a dumbbell of carriers against the fewest parsimony origins per marker (from `30_amr/amr_origins.tsv`, written when `genosuv amr --tree` is given). `phylo.fitch_states` takes a `prefer` state for the tie-break, which the screen sets to the non-carrier so an ambiguous ancestor is never resolved as a carrier.
AMR time and place (`amr_spacetime`): a marker selector driving a choropleth (only the places the run holds, from the bundled GRID3 boundaries), a ranking with intervals, a quarterly trend that waits for four eligible quarters and reports no trend test, and a place-by-quarter table. A group below the gates is marked not shown everywhere, never drawn as zero.
`genosuv posmap` (Nextflow process `POSMAP`, step `posmap`, outputs `31_posmap/`) writes the per-position evidence map: a run-length track per genome, a per-sample summary, and a site matrix that carries no sample identifier. It anchors positions to a reference record where the alignment holds one and says so when it has to fall back to a sample. The alignment pack reads the alignments for its comparisons and the step's aggregates for its coverage counts.
Views shared by every pack: `heat` panels carry Raw value / Score 0-100 / Rank / Z-score buttons (all within each column), row and column clustering (average linkage on column z-scores) and a "Mark highest (and tied)" outline; `stackpct` panels switch between stacked bars and rings (`GS.draw`-level helper `ring(svg, ctx, cx, cy, r, parts, cats, opts)`). Lineage tabs may include a question / informs / limitation brief before their KPIs and panels. The per-sample `sampleqc` view makes overall status, per-segment completeness, mean depth, read yield and mapped share searchable, sortable and paged; its supporting detail table remains collapsed and its state badges follow the dashboard key. The `pipeperf` view combines `stage_plan.tsv` (planned, auto-added, switched-off, skipped and unavailable stages) with `pipeline_info/trace.txt` (task status, median/P90 duration, summed task time, CPU and peak memory by process, and retries when recorded). Process labels omit parenthesized task/sample suffixes. `pipeperf` answers a run-operations question; task hours are not wall-clock time or sample turnaround. The lineage `tree` panel opens in a rotatable 3D phylogeny and also offers a 2D tree and local relatedness graph. Search dims unmatched tips; lineage/state colour, clickable legend isolation, reference visibility, support threshold, branch/tooltips, zoom and selected-tip details remain local to the report. Its summary cards read IQ-TREE model-fit fields, alignment size, support summaries and total tree length when recorded; sample detail cards add consensus completeness and mean sequencing depth from the run table. The panel consumes existing tree/alignment summaries and does not display nucleotide identities or mutation positions. The lineage pack's `tiles` panel uses bundled GRID3 Nigeria operational ADM1 and ADM2 boundary geometry (CC BY 4.0), with state rings at capital coordinates and a click-through LGA view; LGA values are available only when `geo_level = lga` and are pooled at k before they reach the page. The `explore` type places Setup beside its visual, with controls for group, colour, split, bars/rings/table, percent/count and sort; every cross-tabulation is precomputed and pooled at k in Python (`pairs`, `inner`), so the page never holds a cell below k. Supporting tables start collapsed; a panel's Table button opens its full table view. The report-level key table defines semantic status colours; chart category colours are always explained by that chart's own legend. Tables can opt specific columns into status badges with `table_status_cols`; declared values such as pass, partial, fail and not assessed reuse the same status colours. See the [synthetic interactive mock report](https://htmlpreview.github.io/?https://github.com/ubeffiong/GenoSuv/blob/main/docs/dashboard_mock.html).

Every panel with an interpretation card has an **info button beside its title**. It opens a panel-specific popup with the research question, method, settings and source columns/files, a result-driven reading, value significance, practical use and cautions. The compact first reading is also shown below the chart; `interp.attach` builds the popup content from the result data and recorded provenance. For the sample QC panel, the reading reports per-segment pass/partial/not-assessed counts plus observed median completeness and depth; pass counts require both configured rules.

The sample QC detail includes the dashboard group call and Nextclade call when available, with exact-label agreement state. Its detail actions jump to the matching anonymous tree tip, aggregate cross-tool comparison or QC row; tree-tip details link back to QC and show the parent IQ-TREE support where recorded. These links use the same anonymous sample labels within the report.
Packs now registered: lineage, coverage, negatives, assays, evolution, outcomes, phylodynamics, cohort (public), amr (public, reads `30_amr/` from the optional `genosuv amr` step), alignment (public, reference-anchored coverage and relatedness via `genosuv.posmap`) and operations (internal). `genosuv.posmap` classes every reference position per genome (called_ref, called_alt, ambiguous, masked, gap_deletion, absent), and `posmap.pair_matrix` computes every pairwise comparison once over positions both genomes called; a pair without enough shared callable sequence is refused rather than given a distance.
Shared renderers added for these packs (available to every pack): `dotwhisker` (one estimate per row with its interval), `funnel` (steps as a share of the first, with what was lost named), `ctsummary`, `delaydist`, `metadata_table`, `demux`, `qcdist`, `pipeperf`, `plan`. `GS.draw` also exports `dotwhisker`, `funnel`, `ring`, `gridX`/`gridY` for pack code.
Nextflow: `workflows/modules/dashboard.nf` process `DASHBOARD` takes a `kind` value. Browser check: `node tools/check_dashboard.js dashboard.html <screenshot prefix>`.

Every panel states the research question it answers. A pack declares them beside its interpretation text as `QUESTIONS = {panel id: "...?"}` in `interp/<pack>.py` (with `QUESTION_PREFIXES` for families of panels whose id carries an assay or segment name); `interp.attach` copies it onto the panel, the page prints it under the panel title, the card opens with it, and `tests/test_interpretation.py` fails any panel whose question is missing, too short or not a question.
## Reported cases as a denominator
`common.case_counts(R)` reads the file named by the `case_counts` setting (CSV or TSV; a date column named
date, week, month, period, onset_date or report_date, a count column named cases, n, count, confirmed or
reported, and optionally a place column named place, state, lga, province, region or area). It returns the
counts by period and, where the file says so, by place, together with the rows it could not use and why, so a
panel reports a partly readable file rather than silently halving it.

Two lineage panels divide by it. `cases_vs_seq` puts genomes per period against reported cases and shows the
share sequenced with a Wilson interval; a period whose genome count is withheld shows no share either, because
a share beside a visible case count hands the withheld count straight back. `cases_by_place` does the same by
place, matching names ignoring case, spacing and hyphens, and naming the places it could not match instead of
counting them as zero. The sample table counts genomes and never counts cases, so without this file neither
panel is drawn and both say what they need.

`common.wilson(pos, total)` is now the single implementation; the alignment, amr, cohort and operations packs
call it rather than keeping their own copies.

## The gene of interest on its structure
`genosuv structure --pdb <file>` (setting `pdb_file`, process `GPC_STRUCTURE`) also writes
`gpc_structure_trace.tsv` and `gpc_structure_status.json`: the alpha carbon of each residue of one chain,
centred on the chain, joined to the per-position substitution frequencies, with counts below k withheld and
shares kept. `genosuv/pdbio.py` reads PDB and mmCIF, taking ATOM records of the first model and one position
per residue; a residue with an insertion code is reported and left out rather than renumbered.

The lineage pack's `gpc_structure` panel draws it with the `structure3d` renderer: a backbone trace the
reader turns by dragging, residues coloured by the share of genomes carrying a substitution and sized by
depth, with the view (turn, tilt, what to draw) carried in the address. No structure library and no network -
only the coordinates the builder put in the file.

## Models, and the gates that stop them
The modelling programme's Phase 1 ships four estimators, each a pure-Python module with a `run(inputs, params)`
entry point, a gate that returns `insufficient` with a sentence saying what to add, and simulate-and-recover
tests against planted truth with a calibration check. Every output carries `exploratory: True`.

- **`sparse.zero_carrier_bound`** - the exact (Clopper-Pearson) upper limit a count of zero is consistent
  with, plus how many readable genomes it would take to rule out 1% or 5%. It appears beside every zero on the
  AMR marker table, because "0 of 48" and "0 of 500" are different statements and neither is absence.
- **`sparse.shrink`** - a beta-binomial fitted across groups, giving each group's share pulled toward the
  common rate by as much as its own count allows, with a likelihood-ratio test of whether the spread is more
  than sampling noise. Surfaced as `amr_pooled`. The observed x/n stays beside every pooled value, and a
  group whose count is withheld has its pooled value withheld too.
- **`recovery`** - the chance of a usable genome against Ct, with the sequencing run held as a separate
  penalised effect, reporting the Ct at which that chance passes a half and four in five. Surfaced as
  `recovery_curve` in the cohort pack. A cut-off outside the Ct range the run holds is labelled an
  extrapolation; where recovery does not fall with Ct, no cut-off is reported at all.
- **`callrisk`** - callability against the reference sequence itself (GC, longest homopolymer, distance from
  the ends), fitted on the run's own evidence map. Surfaced as `al_callrisk`. Its output is a prediction and
  is labelled as one: a reason to check a site, never a reason to discount what was read there.

Phase 2 adds four more, in the same shape:

- **`isnvmodel`** - the background non-reference rate from control libraries, per substitution class, and the
  floor it justifies; plus a one-against-two beta mixture per sample, with a second population claimed only
  when it sits well above the noise band, and a plate-neighbour check that prefers contamination as the
  cheaper explanation. Surfaced as `isnv_floor`. The measured floor needs per-base control observations,
  which this pipeline does not yet write, so the panel keeps the 3% convention and says exactly why.
- **`burden`** - a negative binomial with the callable bases as offset, so the model is about the rate of
  within-host variants per readable base rather than their number. Coefficients come back as incidence-rate
  ratios; the central test plants varying depth and no real effect, and asserts the model reports none.
- **`cooccur`** - whether two markers travel together, tested against a null that shuffles carriers within
  clades. Descent alone gives a naive p of 0 and a tree-aware p of 1; a pairing that holds within clades
  survives. Surfaced as `amr_cooccur`. Without a usable tree only the naive test is shown, flagged.
- (with Phase 1's four, the modelling programme's M1 tier now covers the sparse-count, recovery, risk,
  noise, burden and co-occurrence models.)

Phase 3 begins with two sensitivity models:

- **`bias`** - E-values: how strong an association an unmeasured difference would need with both the group and
  the outcome to account for the whole effect, with the bound for the interval limit reported beside the one
  for the estimate. The outcome is common among these cases, so an odds ratio is converted to a risk ratio
  before the bound is computed rather than being read as one. Surfaced as `o_evalue`, which also carries the
  two extremes the unrecorded outcomes allow.
- **`signal`** - Fritz-Purvis D: how clustered a marker's carriers are on the tree, scaled between two nulls
  simulated on that same tree - carriers labelled at random, and the change arising once and inherited. Both
  p-values are reported, because D is a position on a scale and means nothing without its ends. Surfaced as
  `amr_signal`.

Two more from Phase 3:

- **`growth`** - a multinomial logistic fit of lineage share on quarter, against the most common lineage, with
  a likelihood-ratio test of whether the shares move at all. Surfaced as `lineage_advantage`. It yields slopes
  and intervals and deliberately nothing else: a share of what was sequenced is not a growth rate, and the
  panel says why.
- **`survival`** - Kaplan-Meier with Greenwood intervals, a log-rank between the two largest groups, and a
  fatality share recomputed against the cases that have had time to resolve. Surfaced as `o_survival`. A case
  unresolved at its last recorded date is censored there rather than dropped, and the delay adjustment
  declines when too few onset-to-outcome times have been observed to estimate from.

- **`spatial`** - Kulldorff's space-time permutation scan with a Monte Carlo null, Moran's I against a
  permutation null, and empirical-Bayes smoothing of a rate toward its neighbourhood. Surfaced as
  `case_clusters` and `place_structure`. The scan's p-value is about the whole scan rather than one window,
  which is the entire point: a plain test on the darkest area of a map calls nearly every map significant,
  and the test measures that type-I error rather than asserting it. Neighbours come from the bundled
  administrative layer by shared boundary; with no population denominator held, the panel shows counts and
  says so.

- **`ancestry`** - Fitch parsimony per site, with the consistency and retention indices and each site's own
  shuffled null. Surfaced as `recurrent_sites`. A site costing exactly its minimum arose once and was
  inherited; one costing more arose again, and the null separates that from a site whose carriers the tree
  does not group at all. Counts are minima, and on a tree with multifurcations they are upper bounds, which
  the panel states.
- **`treesupport`** - splits of a tree counted over a sample of trees. Surfaced as `tree_support`. Where the
  tree step wrote branch support those values are read rather than recomputed; where it wrote none, a sample
  is rebuilt by resampling the alignment's columns and the panel says which of the two it used. `across`
  recomputes any tree statistic over the sample, which is how a single-tree number gets an interval.

- **`reassortment`** - the topological distance between two segments' trees, measured against the distance
  one segment's own two halves produce. Surfaced as `reassortment_strength`. Both sides are half against
  half, because comparing a full-alignment distance against a half-alignment baseline makes every pair look
  concordant. Where more genomes are available than the trees can be rebuilt on, a fixed-seed subsample is
  taken and the panel says so.

- **`clusterdynamics`** - each cluster's share of what was sequenced in the same quarter, fitted over time by
  logistic regression. Surfaced as `pg_cluster_trend`. Fitted on share rather than count, because a cluster's
  size rises when sequencing rises; and the quarters inside the collection-to-sequencing delay are set aside,
  because the most recent one is always incomplete and every cluster would otherwise end in a decline the
  calendar produced. Where the run supplies no delay the model drops one quarter and says it assumed it.

- **`dispersal`** - position as a continuous trait: ancestral coordinates by the two-pass Brownian
  reconstruction, the distance travelled along the branches per unit of branch length, and a null from
  shuffling the same coordinates across the tips. Surfaced as `pg_dispersal`. The branch lengths are
  substitutions, so the result is distance per substitution and says so rather than calling itself a
  velocity; every genome from one state sits at that state's centroid.
- **`scoring`** - the share fit walked forward one period at a time and scored by Brier and log score,
  against persistence and climatology on exactly the same periods. Surfaced as `forecast_skill`. A model
  that cannot beat carrying the last period forward has no claim on the next one, and the panel prints that
  rather than leaving it out.

- **`seasonality`** - a Poisson fit of counts per month with a trend and one annual harmonic, tested by
  likelihood ratio against the same fit without the harmonic. Surfaced as `seasonal_pattern`. The gate comes
  before the model: under two years of months the answer is that seasonality cannot be assessed, because a
  single epidemic that began in one month looks exactly like a season until the pattern has had a second
  year to repeat in. Where an exposure is supplied the fit carries it as an offset, which is what separates
  a seasonal pathogen from a seasonal laboratory.

- **`variantscore`** - a protein language model's score for every substitution, precomputed offline by
  `tools/esm_precompute.py` and shipped as a table beside the catalogue. Surfaced as `amr_variant_rank`.
  Nothing in a run loads a model and the install stays `numpy` alone. Scores never enter `markers.tsv`, and
  the ranking is shown only where the positions the catalogue already names score above the rest of that
  protein - a rank-based AUC against a permutation null. Where they do not, the ranking is withheld rather
  than printed under a caveat.

- **`qcanomaly`** - each genome's robust Mahalanobis distance from the middle of its own run, across its
  sequencing measures together, with each genome left out of the estimate it is measured against. Surfaced
  as `qc_outliers` on the internal operations pack. Where runs are recorded, the flagged genomes are tested
  for concentration in one of them by standardised excess over batch size, because the obvious statistic -
  what share of the flagged came from one batch - is maximised by whichever batch is biggest. Ct is
  deliberately not a feature, and the blind spot is stated: a group large enough to redefine the middle is
  not flagged at all.

## The questions the plan named, and the panels that answer them
`tests/test_plan_register.py` holds the plan's panel register: for each pack, the panels the dashboard plan
named, asserted to exist, to sit on a tab, and to carry a research question ending in a question mark. It does
not assert a panel is `ok` — whether a panel has data depends on the run, and a panel that honestly reports
what it needs is still delivered. Adding a panel needs no entry here; removing one the plan named does.

Panels added to close that register: **alignment** — `al_discordant` (abundant by PCR, poorly recovered, with
the reason taken from the evidence map), `al_segments` (each segment against the Ct of its own assay, plus how
often one segment arrived alone), `al_batch` (recovery by run and quarter, with a permutation test of whether
near-identical genomes share a run), `al_mixed` (positions called as a change while reads still read the
reference), `al_reference` (identity to the reference by lineage), `al_oligo` (what share of genomes read each
primer and probe window at all) and `al_carriers` (are a marker's carriers closer to each other than to
readable non-carriers); **phylodynamics** — `pg_onset_sensitivity` (the same date summaries from onset and from
collection dates, with the delay between them); **evolution** — `isnv_load` (within-host diversity by Ct, inside
bins of similar depth); **outcomes** — `o_tipping` (how many unrecorded outcomes would have to be deaths to level
a group difference); **overview** — `gate_sensitivity` (the usable-genome count recomputed at several QC gates).

## Announcing what changed
The page carries one polite live region (`#live`), and `GS.announce(text)` writes to it. The controls the
framework owns call it, so a pack gets this without doing anything: pinning or clearing a carried selection,
paging a table, filtering it, sorting it, and switching tab. Announcements describe the result rather than the
control ("Rows 61–120 of 148", "Showing Bauchi; linked panels updated"), because a screen-reader user needs to
know what the page now shows, not which button moved.

## The screen's readings against the evidence map
The AMR pack's `amr_evidence` panel is the one place the page takes a denominator from outside the AMR step.
It crosses the screen's own per-marker readability (from the codon found in the target gene) with the
per-position evidence map's view of how much of the reference each genome could be read at all
(`31_posmap/posmap_summary.tsv`), weighting segments by their own lengths rather than averaging their shares.
The cell it exists for is "read over less than half the reference, readable at every marker", which the note
and the reading name in words. Counts below k are withheld along with the row total, so a withheld cell cannot
be recovered by subtraction. Without the posmap step the panel asks for it rather than falling back to the
screen's own numbers.

**A panel the builder computes but the layout never places is invisible**, and nothing else notices: the
builder's tests check the payload, not the page. `tests/test_panels_are_placed.py` holds every pack's Python
panel ids against the ids in its `pack_<kind>.js` tab list, in both directions, and checks no panel is placed
in two tabs. A pack whose panel names depend on the user's data (the assay pack) builds its layout from the
payload and is skipped with that reason.

## Bacterial resistance elements in incidental sequence
`genosuv amrfinder-summary` (Nextflow processes `AMRFINDER` and `AMRFINDER_MERGE`, step `amrfinder`, gated on
`run_amrfinder` and needing the de novo assembly, outputs `32_amrfinder/`) pools AMRFinderPlus reports from a
run. The denominator is the samples the tool was actually run on, written down by the step: a sample with no
assembly was not searched and is never counted as one without resistance genes. An element carried by fewer
than k samples is withheld, as is the count of samples carrying any element; the pooled tables hold no sample
identifier. Both AMRFinderPlus column spellings are accepted and a file in neither is an error, not an empty
result. The AMR pack panel `amr_bacterial_genes` shows the elements as a share of the searched samples and
says in full what a hit is not: these libraries are probe-captured for a virus, so the bacteria are incidental
and nothing here is a susceptibility result.

## Selection read at the drug-target residues
The AMR pack's `amr_selection` panel lays the HyPhy per-site fit (`21_gpc_selection/selection_sites.tsv`)
beside the marker positions. It joins only when `dnds.tsv` names the fitted gene as the gene the targets are
in, and it converts positions with the target table's own numbering offset (`mature:<n>`); otherwise it names
both genes and joins nothing, because a codon number from one gene says nothing about another. A codon the fit
did not cover is reported as not covered, never as not under selection.

## Where a marker catalogue comes from
`genosuv/amrcatalog.py` registers public sources and, for HIVDB, parses one. `genosuv fetch-catalogue
--source hivdb` reads Stanford's own mutation list from `hivdb/hivfacts` (The Unlicense): `drms_hiv1.csv` for
the gene, position and amino acid, `genes_hiv1.json` for the reference residue at that position and the
protein length, `drug-classes_hiv1.json` for the class names. A mutation listed for two drug classes becomes
one marker carrying both. The list states no per-row evidence, so every row is written with the evidence tier
`catalogue_listed` — a tier that exists so the fetcher never has to choose between inventing "clinical" and
throwing a real catalogue away — and with status `draft` until a person checks it. A release that changes
shape raises rather than returning a short list.

Two more sources are parsed, each against its own published shape. **CoV-RDB** (`hivdb/covid-drdb-payload`,
CC BY-SA 4.0) is read only through `tables/invitro_selection_results/*.csv`, which name a single substitution
selected in culture under a named antiviral; its fold-change tables describe whole isolates carrying many
substitutions at once, so reading a fold change as belonging to one of them would invent a claim the source
does not make. Gene synonyms are resolved (`3CLpro`, `nsp5` and `_3CLpro` are one gene) and the wildtype
residue comes from `tables/ref_amino_acid.csv`. **HCV-GLUE** (`giffordlabcvr/HCV-GLUE`) is read through the
geno2pheno rule table; rules naming two substitutions, a deletion or any residue at a position come back as
problems rather than being split into markers the source never stated.

**Influenza** (`BU-ISCIII/flu_resistance`, GPL-3.0) is read from `data/mutations_data.json`: one record per
observed substitution under a named antiviral. A record filling two gene columns, or a cell reading
`E119D + H275Y`, describes substitutions seen together and is reported as a problem rather than split. The
evidence tier comes from the record's own `mutation_origin` - clinical samples, serial passaging, reverse
genetics - and the inhibition level is passed through as the source's own code, never expanded.

**Licences decide shipping, not fetching.** Each source records `redistributable`. A source whose licence does
not clearly permit redistribution - HCV-GLUE states none - can be fetched to a folder the user names, and
`write_catalogue` refuses to write it into the catalogue GenoSuv ships, saying why. The written `SOURCES.md`
repeats whether the copy may be passed on, and the CLI listing and the AMR catalogue panel both show it.

`amrcatalog.tier_of(pathogen)` derives a tier from what the build holds: **A** when a reviewed row ships,
**B** when sourced rows ship unreviewed or a registered source can be fetched, **C** when neither. The AMR
pack's "Where a marker table can come from" panel prints the tier with its reason, and `fetch-catalogue
--list` groups every pathogen profile by tier.

## The view is in the address, the tables leave in one file, and the page has a size budget
The URL hash is `#<pack>/<tab>` followed, when anything is chosen, by `?key=value` pairs. A panel records a
choice with `GS.option(key, value)` (one argument reads it back, `null` clears it); choices that travel on the
bus and change what the whole page shows — a pinned AMR marker, a drilled group, listed in `GS.carry` — are
written to the address by `GS.emit` itself and read back into `GS.state` before the first panel draws. So a
link reproduces a view, and Back and Forward step through views rather than reloading the file.

The header's **CSV (all tables)** button writes every pooled table on the open page into one file
(`GS.draw.csvBundle`), each block headed by its tab, panel and research question. It holds exactly what the
page holds: a panel with no rows contributes nothing, and nothing per-sample exists to export.

A table of eight rows or more is drawn a page at a time (60 rows) under its filter box, with Previous / Next
and a live row count. Paging is about what the browser lays out, not about what the reader may see: the CSV
still carries every row, and printing lays the whole table out before the page breaks are computed.

`dashboard.write` returns `size`: the bytes of markup and style, of script, of the embedded data, and of each
pack's own data (largest first), against `dashboard.BUDGET_BYTES` (12 MB). Over budget is a warning naming the
heaviest pack, not a refusal. `tests/test_page_state.py` checks all of this, running the shipped `core.js` in
Node against a stub of the browser objects it touches at load.

## Interpretation cards (an info button beside every panel title)
Every panel carries `panel.interp`, built by `genosuv/dashboard/interp/` when `dashboard.build` runs. The button next to the panel title opens it in the shared pop-up (the same dialog the per-tab help uses; one element for the whole page). Sections: what it shows, why this analysis, how it is computed (with the settings the panel read, their live values and a default/changed marker), where the data come from, what the values say now, significance (how to read the size of the values), what it can inform, cautions. Under the caption an ok panel also shows one live sentence (`interp.reading[0]`). Printing appends a compact block per visible panel; the page-level Help offers "Download interpretation (all panels, .md)".
* **Where the data come from is recorded, not typed.** `common.Results` reports every result file, sample-table column and setting a builder touches; `common.ok / not_assessed / insufficient` attach what was touched since the previous panel (`panel["_prov"]`, removed again before output). Reads made while a pack is set up are shown on its first panel. Files are mapped to the pipeline step and program in `interp/provenance.STEP_OF`. A missing file is listed as "looked for, not found".
* **What the values say now is generated from the panel's own numbers.** `interp.generic.analyse(table)` recognises the shape of the table (counts by group, wide composition, time series, estimates with intervals, matrix, paired numbers, values, list) and writes neutral sentences with the exact n, Wilson 95% intervals for shares and Fisher-z intervals for correlations, and a note when cells were withheld. A pack registers its own `reading(panel, ctx)` for panels whose meaning needs more.
* **Static text lives in `interp/<pack id>.py`** (`PACK` defaults and `ENTRIES[panel id]`; format in the module docstring of `interp/__init__.py`). A panel without an entry still gets a complete card from generic text keyed by its renderer type. Setting values are never typed in the text: list the names in `settings`.
* **Safety net.** `interp.safe_text` rewrites any count between 1 and k-1 next to a unit ("3 genomes", "4 of 74 genomes") as "fewer than k": a small cell is withheld, never spelled out. Long strings repeated in several cards are shared through `page["interp_strings"]` (cards hold an integer index; the page resolves it).
* **Language rules** (tests/test_interpretation.py enforces them): no "significant", "proves", "caused", "confirmed" (for screens), "CFR", "protect"; no lab IDs; intervals and exact n; "the interval includes 0" not "no effect"; "can inform", never "should act".
* JSON: `interp` per panel = `{what, why, how[], sources[{path, found, kind, step, program}], columns[], settings[{name, label, value, is_default, note}], reading[], significance[], informs, cautions[], shape, state?, need?, setting?}`; page level `interp_strings[]` and `meta.interp = {version, cards}`.
* Browser check: `node tools/check_interp.js dashboard.html <prefix> [--dark] [--width 360]` opens every panel's pop-up (all sections present, Esc closes, focus returns), checks the print blocks and the markdown download.
