# Design: wastewater and other environmental surveillance (deconvolution core built; the rest not built)

**Status: proposal for review. Only the deconvolution core is implemented (see "What is built (2026-12-10)" at the end); nothing in GenoSuv has been run on real wastewater data.** The repository's
analyses assume one consensus genome per person. Wastewater gives a mixture of many people's virus in one sample, so most of the existing
steps (a single consensus, a tree of samples, per-case counts) do not apply. Build only after this design is reviewed and a real dataset is in hand.

## The question it would answer
Which lineages (and which target-site variants) circulate in a catchment, and how does their share change week to week, where no
individual cases are sequenced.

## Inputs it would need
* Reads per sample (Illumina amplicon or capture), as the existing `reads` entry point accepts.
* A **sample table of its own** (not the patient table): site id, catchment name, population served (if known), collection date and window
  (grab or composite), sample type, flow or volume, concentration method, extraction batch, and a quantification of the target (copies per litre
  from RT-qPCR or ddPCR) with its normalisation target (for example a faecal indicator virus), plus negative and positive controls per batch.
* A **lineage reference set** for the pathogen (defining mutations or a barcode) that matches the profile's lineage scheme. Pathogens with
  no lineage scheme (profile `lineage.pattern` null) can be reported only as presence/absence of a target.

## What it would compute (to evaluate, not to assume)
1. Per-sample coverage and depth at the defining positions; samples below a depth floor are `insufficient`, not zero.
2. **Lineage abundance deconvolution**: estimate lineage proportions from allele frequencies at defining positions. Existing tools do this
   (Freyja is one; others exist); choose by running candidates on the same mock mixtures before adopting any. Report proportions with an
   interval (bootstrap over positions or reads), never a bare point.
3. Detection limit per lineage from depth and the mixture model, shown beside every "absent".
4. Time series per site with the sample-level quality state; no trend claim from fewer than a stated number of samples.

## What must be validated first
* **Mock mixtures** with known proportions (synthetic reads from `genosuv/readsim.py`, then wet-lab spike-ins if available): recovery error
  per lineage and per depth. The existing simulate-and-recover habit applies.
* **Controls**: the negative-control audit (`14_negatives_audit`) concept extends to extraction and PCR blanks per batch.
* **Concordance** with clinical sequencing in the same period and place, kept visible when it disagrees. Wastewater and clinical series
  differ by shedding, sampling and catchment; disagreement is not automatically an error.

## Disclosure
A catchment is not a person, but a small catchment with one known case is. The one floor (`genosuv/disclosure.py`) applies to any count
of people or cases; also withhold or pool catchments below a stated population, and never publish site-level results for a catchment
whose population served is unknown and may be small.

## Where it would sit in the code
A separate entry point (`--input_type wastewater`) and its own results folder and dashboard pack, so the per-person analyses are never run
on mixtures by accident. The stage registry (`genosuv/data/studies.json`) would mark which existing stages are not applicable.

## Open questions for the reviewer
* Which pathogens first, given that only some have a lineage scheme and a usable barcode?
* Which normalisation target and which quantification method do partner laboratories actually run?
* Where do the site and population tables come from, and who owns them?
* Is the output a dashboard pack, an export to a public-health platform, or both?

## What is built (2026-12-10)
Gap G16, the part that can be built and checked without real wastewater data. Usage: `docs/WASTEWATER.md`.

**Implemented**
* `genosuv/wastewater.py` (stdlib + numpy): Lawson-Hanson NNLS written here; a sum-to-one, depth-weighted fit of allele frequencies on a
  lineage signature matrix, with an explicit `unassigned` column (virus that looks like the reference at every signature site);
  seeded percentile bootstrap over sites; gates (`min_depth` 50 per site, `min_sites` 10 usable sites, `min_lineage_sites` 3 sites separating a
  lineage from its nearest neighbour) that return status `insufficient` with a what-to-add sentence; a detection limit
  `max(0.5%, 3 * sqrt(e(1-e) / (depth * sites)))` beside every row, and no lineage reported below it. Readers for VCF (AD, or DP+AF), mpileup
  and a counts table; a signature reader and a builder from a lineage-labelled alignment.
* `genosuv wastewater-deconvolve` (`genosuv/cli_wastewater.py`) writes `wastewater_abundance.tsv` and `wastewater_status.json`;
  `genosuv wastewater-check` runs the validation. No dashboard pack and no Nextflow step were added (no real inputs flow into the pipeline).
* Disclosure: output is aggregate. No per-site file unless `--per-site`, and then alternative-allele counts under k are masked by
  `genosuv/disclosure.py`. The status file says whether site-level results may be published: not when the population served is unknown or
  below a stated minimum (default 10000, a placeholder for a policy value, not a recommendation).
* Wording: "estimated abundance"; the status file and docs say it is not prevalence and not an infection rate.

**What the simulation validation shows** (`genosuv/data/model_validation.json`, key `wastewater_deconvolution`; criteria written in
`genosuv/wastewater_check.py` before the run and not changed afterwards). Status: **failed** (first run; see the revision paragraph below for the second, also failed). Gated cells (depth >= 500, >= 50 sites, 480
replicates): bias under 0.002 for every present lineage (criterion met); interval coverage 0.902 (criterion >= 0.90, met narrowly; the
largest signature (200 sites) under-covers the dominant lineage, 0.72-0.93); 1% component reported in 98% of replicates (met); the
unassigned fraction of a reference-like novel lineage recovered with bias -0.001 (met); gates returned `insufficient` in every shallow or
small-signature replicate (met); no reported value below its limit (met). **The false-positive rate for a lineage that is in the
signature but absent from the sample was 0.054, above the 0.05 criterion**, so the record says `failed`. It comes from the
500-read, 50-site cells (0.12 clean, 0.27 with the reference-like novel lineage); it is 0.02-0.03 at 2000 reads, 0 at 200 sites, and up to 0.38 in the
ungated shallower or smaller cells. A novel lineage that
carries signature alleles (a descendant of A with 25% of alleles changed) is not reported as unassigned: it is absorbed by the nearest
lineage and produces false positives for absent lineages in about 60% of replicates and badly under-covered intervals for A. The
`poor_fit` flag in the status file is the only warning of that. This is a limitation of the method, shown, not hidden.

**Still needs real wastewater data** (none of this exists in the code)
* A sample table (site, catchment, population served, collection date and window, sample type, flow or volume, concentration and extraction
  batch, controls) and its joins; time series per site with a minimum number of samples before any trend statement.
* Flow normalisation and PMMoV (or another faecal-indicator) normalisation of target quantity; abundance here is a within-sample share only.
* A real-data validation: mock mixtures sequenced in a laboratory, and concordance with clinical sequencing for the same place and period.
  Amplicon dropout, primer-site mutations, degraded RNA, overdispersion and lineage-specific shedding are not modelled and are not in the simulation.
* Comparison with Freyja and other deconvolution tools on the same mixtures before adopting this one.
* Extraction and PCR blank audit per batch, and a decision on the minimum catchment population for release.

**Revision after the failed validation (same day).** The first run's record is kept in the `history` list. The gates were revised afterwards: a
minimum of 100,000 reads in total (mean depth x usable sites, `min_reads`), chosen from the failure analysis (false positives tracked total
reads and came only from thin cells), not by searching. Criteria C1-C7 are unchanged. Re-run with a new base seed (4242): bias <= 0.0016,
false-positive rate 0.004 (met), 1% sensitivity 0.996, unassigned bias -0.0007, gates and detection-limit rule met, but **interval coverage
0.893 against 0.90: failed again**. The status remains `failed`. The limitation that a novel lineage carrying signature alleles is absorbed
by the nearest signature lineage (false positives for absent lineages 61-74% in simulation) is unchanged and listed in the status JSON.

**Second revision (interval method), stated before the re-run.** Coverage failed (0.893) because the bootstrap over sites mixes in design
variability and ignores the bias sequencing error puts on the estimate at depth. The interval is now an error-corrected parametric bootstrap over
reads (error rate estimated from sites predicted all-reference or all-alternative; frequencies corrected; alt counts redrawn from fitted
frequencies). C1-C7 unchanged, new base seed 777, earlier records kept in `history`. The novel-lineage limitation is unchanged.

**Result of the third run (2026-12-10, base seed 777, error-corrected parametric bootstrap): FAILED C2, and worse.** Pooled coverage 0.667 against 0.90
(249 gated replicates). Other criteria: bias A +0.0040, B +0.0002, C -0.0013, D -0.0020, E -0.0025 (all within 0.01 / 0.005, met); false-positive rate
0.004 (met); 1% sensitivity 0.924 (met); unassigned bias +0.0014 (met); gates all insufficient (met); zero values below the detection limit (met).
Coverage collapsed at 2000 reads x 200 sites (A 0.10-0.30, E 0.22-0.40): the interval is now narrow but the point estimate still carries a bias
of a few 0.001 (the error-rate estimate is noisy and the correction clips at zero), which a read-only interval cannot cover. The revision made the
calibration worse, so it was not the right fix. Status stays `failed`; the three records are in the validation record (current + `history`).
Nothing was tuned afterwards. A further attempt would need a new stated revision (for example a bias-aware interval, or reverting to the site bootstrap
widened by a stated variance inflation) and a new seed.

**Revision 3: development / hold-out protocol (written before any run).** Revision 2 was worse than revision 1 (0.667 against 0.893): the point estimate keeps
a small bias that a read-noise-only interval is too narrow to cover, and the error-rate estimate it needs is noisy. To fix this without tuning to the test:
(1) five interval methods are compared ONLY on development seeds 100-199 (base seed 100, 100 replicates; `genosuv wastewater-check --develop`, which writes
`genosuv/data/wastewater_development.json`): the site bootstrap (revision 1), the error-corrected parametric bootstrap (revision 2), a two-stage bootstrap
(resample sites, then redraw reads within each site), and basic (reflected) bootstrap intervals of the site and two-stage kinds, which correct the
bootstrap's own bias. (2) The rule, fixed in advance: among the methods meeting C1, C3, C4, C5, C6 and C7 on the development run, take the highest
development coverage (ties within 0.005 go to the earlier method listed); if none qualifies, the highest coverage. (3) The chosen method is run ONCE
on the fresh hold-out base seed 31337 with C1-C7 unchanged and the result recorded whatever it is; there is no second hold-out run. (4) Earlier
failed records stay in `history`. The novel-lineage limitation is unchanged.

**Result of revision 3 (hold-out base seed 31337, run once, method `two_stage`): PASSED, status `validated_on_simulation`.** Development (seeds 100-199, 100
replicates) pooled coverage: site_bootstrap 0.890, parametric_corrected 0.647, two_stage 0.973, site_basic 0.888, two_stage_basic 0.977; the rule picked
two_stage (two_stage_basic was within the 0.005 tie band, and the earlier method wins). Hold-out, 231 gated replicates, every criterion with its number:
C1 bias A -0.0016, B -0.0003, C +0.0001, D +0.0003 (limit 0.01), E +0.0005 (limit 0.005): met. C2 coverage 0.975 (needs 0.90): met. C3 false-positive
rate for the absent lineage F 0.026 (limit 0.05): met. C4 sensitivity for the 1% lineage 0.996 (needs 0.80): met. C5 every replicate below the gates
insufficient: met. C6 reported values below their detection limit 0: met. C7 unassigned bias -0.0009 (limit 0.02): met. The earlier failed runs (seeds 2026, 4242, 777)
are in the record's `history`. **This is simulation-only validation**: the interval is conservative (0.975 against a nominal 0.95, because the two-stage
bootstrap counts read noise twice), the sequencing-error model is symmetric and is the simulator's own, and real wastewater (amplicon dropout, degraded
RNA, primer-site mutations, overdispersion, shedding) is not modelled. **The novel-lineage limitation is unchanged and serious**: a novel lineage that
carries signature alleles is absorbed by the nearest signature lineage; in the hold-out's non-gated scenario it produced false positives for absent
lineages in 64% of replicates and A's intervals covered the truth in 0-3% of replicates.
