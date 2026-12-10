# Nanopore reads: how to use the filter

Status: written and tested on **synthetic reads only**. Not validated on real nanopore data. iSNV calling and host depletion are not supported for nanopore. (`docs/NANOPORE.md` is the design note about primer schemes.)

Set `read_platform = 'nanopore'` (default `illumina`). The workflow then replaces fastp with a length window and a mean-quality filter and maps with minimap2 preset `map-ont` instead of `sr`.

| Setting | Default | Meaning |
|---|---|---|
| `nano_min_len` | 200 | shortest read kept, in bases |
| `nano_max_len` | 0 | longest read kept; 0 = no limit |
| `nano_min_q` | 10 | lowest mean Phred quality; the mean is taken over error probabilities, not over Phred values |

To filter reads yourself: `genosuv nanopore-filter --sample S1 --in reads.fastq.gz --out kept.fastq.gz --stats S1.nano.tsv --min-len 200 --min-q 10`. The stats file counts reads in, kept, too short, too long and low quality.

Pick the thresholds from your amplicon length and chemistry; the defaults are a starting point, not a recommendation for any kit.
