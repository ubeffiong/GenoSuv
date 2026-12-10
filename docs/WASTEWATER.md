# Wastewater lineage deconvolution (partial; the simulation check is recorded as FAILED, three times)

Estimates the abundance of each lineage in ONE mixed sample from allele counts. Read `docs/design_wastewater.md` ("What is built") for what
is and is not implemented.

## Interpretation
Results are **estimated abundance** of a lineage in the sequenced sample. They are **not prevalence**, not an infection rate and not a count of
people. Lineages differ in shedding, and without flow, concentration and faecal-indicator (for example PMMoV) normalisation, which this tool
does not use, abundances are not comparable between sites or dates. Nothing here is an outbreak statement.

## Inputs
* `--counts`: per-site allele counts. A VCF (`AD` per sample, else INFO `DP` and `AF`; make it with all sites, for example
  `bcftools mpileup -a AD --all-sites`, because a position absent from a VCF is treated as no data, not zero reads), an mpileup file
  (`chrom pos ref depth bases [quals]`), or a TSV with `position, ref, alt` and `ref_count`+`alt_count` or `depth`+`alt_count`.
* The signature, either `--signature` (TSV: `position, ref, alt`, then one 0/1 column per lineage; 1 = the lineage carries `alt`) or
  `--alignment` (aligned FASTA) with `--labels` (TSV with `sample_id`, `lineage`) and optionally `--ref-id` to fix coordinates and reference
  alleles. A built signature is written to `wastewater_signature.tsv`. Sites with more than two alleles across lineages are dropped.

## Run
```
genosuv wastewater-deconvolve --counts sample.vcf --signature signature.tsv --outdir out --sample-id S1 \
    [--population-served 52000] [--boot 200] [--seed 1] [--per-site]
genosuv wastewater-check [--write]        # simulate-and-recover validation, about 4 minutes
```

## Outputs
* `wastewater_abundance.tsv`: lineage, estimated_abundance, ci_low, ci_high (95% bootstrap over sites), detection_limit, informative_sites,
  status. The `unassigned` row is the share that looks like the reference at every signature site. Status is `estimated`,
  `below_detection_limit` (no number is given) or `not_estimable` (fewer than 3 sites separate the lineage from its nearest neighbour).
* `wastewater_status.json`: `ok` or `insufficient` (with a sentence saying what to add), site counts and depth, a `poor_fit` flag, the
  detection-limit table by depth and informative sites, parameters, the disclosure block, the validation label and the interpretation note.

Detection limit: `max(0.5%, 3 * sqrt(e (1 - e) / (depth * informative_sites)))`, with the assumed error rate e = 0.5%.
Examples: 100 reads and 10 sites, 0.0067; 500 reads and 20 sites, 0.005 (the floor).

## Limits that matter
* **Most important: a lineage that is not in the signature but carries some of its alleles is absorbed by the nearest signature lineage, and
  can make absent lineages appear.** In simulation (a novel lineage derived from A) absent lineages were reported in about 60-74% of replicates
  and A's intervals almost never covered the truth. Only the `poor_fit` flag hints at it, and `wastewater_status.json` lists this under `limitations`.
* A lineage that is not in the signature but carries some of its alleles is assigned to the nearest signature lineage, which can also make
  absent lineages appear. In simulation this happened in about 60% of replicates. Only the `poor_fit` flag hints at it.
* The simulation check is recorded as `failed` (see the next section). The status label printed in `wastewater_status.json` says so. It has never been run on real wastewater data; amplicon dropout, primer-site mutations,
  degraded RNA and overdispersion are not modelled.

## Validation history (kept, not overwritten)
Criteria C1-C7 are in `genosuv/wastewater_check.py` and have never changed. Both runs are in `model_validation.json` (the first under `history`).
1. **2026-12-10, base seed 2026, original gates (50 reads per site, 10 sites): FAILED C3.** False-positive rate for an absent signature lineage
   0.054 against a criterion of 0.05 (480 gated replicates). Everything else met. The false positives came from the 500-read, 50-site cells
   (0.12 and 0.27) and shallower or smaller cells; they were 0.02-0.03 at 100,000 total reads and 0 at 500 x 200.
2. **The gates were revised AFTER that failed validation.** The failure analysis showed false positives tracking total informative reads (mean depth x
   usable sites), so a third gate was added: at least 100,000 reads in total (`min_reads`), a round number at the point where the false positives
   vanished, chosen before the re-run and not searched for. Thin data now returns `insufficient`. C1-C7 are unchanged.
3. **2026-12-10, new base seed 4242, revised gates: FAILED C2.** False-positive rate fell to 0.004 (C3 met) and bias (|bias| <= 0.0016), 1% sensitivity
   (0.996), unassigned bias (-0.0007), gates and the detection-limit rule all met, but pooled interval coverage was 0.893 against 0.90 (246 gated
   replicates; only about half of the 500-read x 200-site replicates pass the 100,000-read gate because depth varies). The dominant lineage A
   under-covers at 200 sites (0.68-0.89). Percentile bootstrap over sites is too narrow when one lineage dominates. The status stays `failed`; the
   criterion was not relaxed and the bootstrap was not changed to pass it.

4. **Interval method revised before the third run (seed 777).** The failure of run 3 was coverage only, and it was a method problem. The
   bootstrap over sites mixes in design variability that the estimate does not have (the truth is conditional on the signature; only read
   sampling is random), and at depth the standard error is smaller than the bias that sequencing error puts on the point estimate. The new interval
   estimates the error rate from sites the first-pass fit says are all-reference or all-alternative, corrects the allele frequencies for it, and
   takes percentiles of a parametric bootstrap over reads (alt counts redrawn from the fitted frequencies). C1-C7 are unchanged; the earlier
   records stay in `history`. The error model is symmetric and is the one the simulation uses, so passing says little about real error profiles.

**Result of the third run (2026-12-10, base seed 777, error-corrected parametric bootstrap): FAILED C2, and worse.** Pooled coverage 0.667 against 0.90
(249 gated replicates). Other criteria: bias A +0.0040, B +0.0002, C -0.0013, D -0.0020, E -0.0025 (all within 0.01 / 0.005, met); false-positive rate
0.004 (met); 1% sensitivity 0.924 (met); unassigned bias +0.0014 (met); gates all insufficient (met); zero values below the detection limit (met).
Coverage collapsed at 2000 reads x 200 sites (A 0.10-0.30, E 0.22-0.40): the interval is now narrow but the point estimate still carries a bias
of a few 0.001 (the error-rate estimate is noisy and the correction clips at zero), which a read-only interval cannot cover. The revision made the
calibration worse, so it was not the right fix. Status stays `failed`; the three records are in the validation record (current + `history`).
Nothing was tuned afterwards. A further attempt would need a new stated revision (for example a bias-aware interval, or reverting to the site bootstrap
widened by a stated variance inflation) and a new seed.

## Disclosure
The output is aggregate by design, but a small catchment can identify individuals. No per-site file is written unless `--per-site`; then
alternative-allele counts below k are masked by the project rule (`genosuv/disclosure.py`, `-k`, default the project setting). Any count of
people or cases that is added later falls under the same rule. `wastewater_status.json` sets `ok_to_publish_site_level` false when
`--population-served` is not given or is under `--min-population` (default 10000, a placeholder for a policy value). Do not publish site-level
results for a catchment whose population is unknown.
