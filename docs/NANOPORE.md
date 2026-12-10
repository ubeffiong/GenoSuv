# Nanopore / amplicon data: design note

Status: GenoSuv does **not** do nanopore basecalling, and it has no validated nanopore consensus caller (no medaka or `artic minion` step).
A read filter and a minimap2 `map-ont` mapping path now exist and are tested on synthetic reads only; see [NANOPORE_USAGE.md](NANOPORE_USAGE.md)
for how to use them. This note records what was verified on 2026-12-10, what is built, and the decisions still open.

## What is built (Illumina-style, any platform that gives a BAM)

* `genosuv primer-scheme <folder>` (`genosuv/primer_scheme.py`) reads an ARTIC-style scheme folder, validates the primer BED and writes the
  amplicon coordinates. The BED it validates is the file passed as `--primer-bed`, which the existing primer clipping
  (`samtools ampliconclip`, `workflows/modules/processes.nf`) and the iSNV primer filter already use.
* `--fetch NAME --version V` downloads a scheme into a cache and records SHA-256 of every file (`scheme_provenance.json`).

## Verified references

| Fact | Source (read 2026-12-10) |
|---|---|
| Legacy layout `<Virus>/V<version>/`, files `.primer.bed`, `.insert.bed`, `.reference.fasta`, `.tsv`; 0-based half-open; columns chrom, chromStart, chromEnd, name, primerPool (int), strand | https://github.com/artic-network/primer-schemes (README.md) |
| Per-version URLs and SHA-256 checksums (base names differ per scheme: `ZaireEbola`, `NiV_6_Malaysia`, `nCoV-2019`, `SARS-CoV-2`) | https://raw.githubusercontent.com/artic-network/primer-schemes/master/schemes_manifest.json |
| Current layout `<schemename>/<ampliconsize>/<version>`, files `primer.bed`, `reference.fasta`, `info.json`; index with URLs and MD5 | https://github.com/quick-lab/primerschemes and its `index.json` |
| `artic minion` fetches schemes from the Quick-lab repository with `--scheme-name`, `--scheme-version`, `--scheme-length`; cache `--scheme-directory` (default `./primer-schemes`); or `--bed` and `--ref` for local files; `--normalise`, `--min-depth` (default 20) exist | https://github.com/artic-network/fieldbioinformatics (docs/minion.md) and https://artic.readthedocs.io/en/latest/minion/ |

Schemes checked against real files: ZaireEbola V3, nCoV-2019 V1, V3, V5.3.2 (the manifest checksums were reproduced; derived amplicon inserts
matched nCoV-2019 V3's published `.insert.bed` on all 98 amplicons) and one Quick-lab scheme (artic-chikv-ecsa/400/v1.0.0, MD5 reproduced).

## Not verified

* The BED specification page named by the Quick-lab README (https://primerschemes.github.io/primerscheme-specs/) returned HTTP 404, so the v3.0
  column rules and pool naming beyond positive integers are not encoded (the 7th primer-sequence column and the `# artic-bed-version v3.0`
  header are accepted because the files show them).
* The pages read give no complete `artic minion` synopsis (positional sample argument, read-file option, Medaka model option, required flags) and
  no statement of the scheme folder files `artic minion` needs. A command line built from them would be a guess, so none is built or tested.
* Basecaller (Dorado), demultiplexing and Medaka model selection: no official page was read.

## Open decisions (for a person)

1. Which tool owns consensus for nanopore reads: `artic minion` (needs its synopsis read from `artic minion --help` of the pinned version), or
   a minimap2 + bcftools route that reuses the existing consensus step with ONT-appropriate settings?
2. Where basecalling happens (sequencer-side, or a GPU step in the workflow) and what the input becomes (FASTQ with barcodes, or POD5).
3. Which scheme versions are accepted per pathogen, pinned by manifest checksum.
4. What validation data would justify claiming support (real nanopore runs with known truth); none is in the repository.
