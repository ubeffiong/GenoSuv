# GenoSuv tutorial: learning genomic surveillance on a simulated outbreak

Everything here uses synthetic data with a **known truth**, so you can check every result against the answer.
Nothing in the simulation is real patient or viral data, and passing on simulated data shows the code recovers planted
signals, not that real data behave the same.

```bash
pip install -e .[test]
genosuv simulate --outdir sim            # 70 PCR-positive + 26 PCR-negative samples, truth in sim/truth*.tsv
genosuv benchmark --simdir sim --outdir sim_out     # runs every analysis and scores it (see sim_out/benchmark.html)
```

## What was planted (read `sim/truth.tsv`, `sim/truth_meta.json`)
| Planted signal | Analysis that should find it |
|---|---|
| 3 lineages (II, III, I), 8 outbreak clusters sharing LGA/time | `lineage`, `cluster` |
| 3 reassortants (L from another lineage), 1 S-segment recombinant | `discordance`, `recomb` |
| 3' primer mismatches that raise Ct (and hide 4 true infections from PCR) | `assays`, `ct-mismatch`, `negatives-audit` |
| GPC D200N raising fatality | `gpc`, `variant-outcome` |
| 6 PCR-negatives with yellow-fever reads + a contaminated negative control | `pathogen`, `codetect` |
| a conserved region shared by all lineages | `conservation` |
| minor variants with real signal vs strand-bias / low-depth artefacts | `isnv` |

## Step by step (each step prints what it found)
```bash
genosuv prepare --run-dir sim --samplesheet sim/SampleSheet.csv --metadata sim/metadata.xlsx --outdir out/prepare
#  -> the SampleSheet says 151 cycles but the run has 145 (a real error type); NTC1 has no metadata (it is the control)
genosuv consensus-qc sim/consensus.fasta --out out/cqc.tsv
genosuv lineage sim/consensus.fasta --refs sim/refs.fasta --out out/lin.tsv
genosuv assays sim/consensus.fasta --assays sim/assays.tsv --outdir out/assays
genosuv gpc sim/consensus.fasta --ref-protein sim/ref_gpc.faa --epitopes sim/epitopes.tsv --outdir out/gpc
genosuv summarize --metadata out/prepare/metadata.clean.tsv --crosswalk out/prepare/crosswalk.tsv \
   --consensus-qc out/cqc.tsv --lineage out/lin.tsv --assay-summary out/assays/assay_summary.tsv \
   --mapstats sim/mapstats.tsv --run-id SIM --out out/table.tsv
genosuv ct-mismatch out/table.tsv out/assays/assay_summary.tsv --out out/ct_mismatch.tsv
genosuv negatives-audit out/table.tsv --mapstats sim/mapstats.tsv --ntc NTC1 --out out/neg_audit.tsv
genosuv variant-outcome out/gpc/gpc_mutations.tsv out/table.tsv --out out/variant_outcome.tsv
```

## Exercises
1. In `neg_audit.tsv`, which negatives are `LIKELY_MISSED_LASV`? Compare with `truth.tsv` (`true_lasv`). Re-run without `--ntc NTC1`: what changes in the `notes` column, and why does that matter?
2. In `variant_outcome.tsv`, the top variant is significant. Why do we also report `fisher_q_bh` and the adjusted odds ratio? Try `--min-carriers 20`.
3. Lower `--factor` in `genosuv discordance` (e.g. 2) and `--window` in `genosuv recomb`. How do false positives change?
4. Re-run `genosuv simulate --seed 5` and the benchmark. Which checks are stable across seeds?
5. Edit `sim/assays.tsv` so the forward primer is IUPAC-degenerate at its 3' base. What happens to the HIGH-risk calls?

## Cautions to keep in mind (and to repeat in reports)
* A pathogen detected in a PCR-negative is not necessarily the cause of illness.
* A primer mismatch is a hypothesis; it needs wet-lab re-testing with a corrected primer.
* Close genomes suggest relatedness, not proof of person-to-person transmission.
* Outcome is known for a non-random subset: associations only.
* The reassortment and recombination tools are screens; confirm with independent trees and read-level evidence.
* The forecasting module is exploratory: reported cases reflect testing and sequencing effort, not incidence.
