# Changelog

What changed, and what each change does or does not let you claim. Dates are the day the work landed on
`main`. Every analytic added here reports itself as exploratory until it has been validated on real data;
`docs/research_plan.md` records what each one measures and what it cannot.

This file starts at the point it was created, so it does not reach back over the whole history. Earlier work
is in the git log and in the sixty-three addenda of `docs/research_plan.md`.

## Unreleased

### Added — checklist gaps (2026-12-10)

Seven commands, each tested against planted truth and none validated on real outbreaks: `cluster-link` (rule cases in or out against a clock),
`cluster-kmer` (reference-free split k-mer distance), `transmission-superspread` (offspring dispersion k), `epi-sampling-plan` (adaptive allocation),
`epi-completeness` (Chao1 and coverage), `epi-importation` (introductions into a place), `epi-signal-lag` (does an outside signal lead). See `docs/COVERAGE.md`,
which also lists what is out of scope (bacterial typing).

### Added — sequence to decision (2026-12-10, plan package P3)

- `genosuv/rtadjust.py`: Rt with serial-interval uncertainty and reporting-delay adjustment, written to `rt_adjusted.tsv` only when
  `rt_delay_adjust` or an interval width is set. Widths are supplied by the user; no real serial interval is shipped. `rt.tsv` is unchanged.
- Phylodynamics panel `pg_sampling_bias`: genomes against reported cases by place, with a chi-square test. A place with 1 to k-1 genomes
  is left out of table and test. A non-significant result is not read as "representative".
- Two ledger rows (`rt_adjusted`, `sampling_representativeness`), both `simulated`.
- Not done: Nextflow does not read the image digests, `containers/image-digests.json` is not written (needs a real build), and the CI
  digest step and drill job have not run on GitHub.

### Added — trust and sharing (2026-12-10, from the strategic review)

All of these are tested on planted or synthetic data only; the validation ledger says so (`genosuv validation`).

- **Analysis validation ledger.** `genosuv/data/validation_ledger.json`, `genosuv validation [--check]` and a generated README table say how
  far each analysis has been checked. A row can claim real-data validation only with a source and an evidence file; an analysis not in the
  ledger counts as not validated.
- **Image pinning.** `tools/pin_images.py` writes `containers/image-digests.json` from a real build; `genosuv verify` and the reproducibility
  record report an image that is not the pinned one. The workflow config does not read the file (that cannot be tested without a Nextflow
  run), and no pin file is shipped: it has to come from a real build.
- **Sharing destinations.** A policy destination may name a format. GISAID and AGARI are declared `not_available` (their rules have not been
  supplied) and a release to them is refused with the reason; ENA and Pathoplexus are marked as built by `genosuv submit-package`.
- **Frozen baseline.** `genosuv baseline-lock RUN` writes a hashed lock; the "new since the baseline" panel then uses the locked set, says it is
  locked, and reports when samples dated inside the window have changed since. An existing lock is never replaced without `--force`.
- **CI.** The workflow-smoke job records the image digest; a drill job runs the readiness drill and the ledger check. Both are written, never run.

### Added — analytics

Ten models, each a pure-Python module with its own gates, uncertainty and simulate-and-recover tests.

- **`spatial`** — Kulldorff space-time permutation scan, Moran's I against a permutation null, and
  empirical-Bayes smoothing. Panels `case_clusters`, `place_structure`. The scan's p-value covers the whole
  scan, not one window, and the type-I error on random data is measured rather than asserted.
- **`ancestry`** — Fitch parsimony per site with the consistency and retention indices and a per-site
  shuffled null. Panel `recurrent_sites`. Separates a change that arose once and was inherited from one that
  arose repeatedly.
- **`treesupport`** — splits counted over a sample of trees, reading the tree step's own branch support where
  it exists and resampling the alignment's columns where it does not. Panel `tree_support`.
- **`reassortment`** — topological distance between two segments' trees against the distance one segment's
  own two halves produce. Panel `reassortment_strength`.
- **`clusterdynamics`** — each cluster's share of what was sequenced, fitted over time, with the quarters
  inside the sequencing delay set aside. Panel `pg_cluster_trend`.
- **`dispersal`** — ancestral coordinates by the two-pass Brownian reconstruction and distance travelled
  along the branches against a shuffled null. Panel `pg_dispersal`.
- **`scoring`** — the share fit walked forward one period at a time and scored by Brier and log score against
  persistence and climatology. Panel `forecast_skill`. Prints that a fit has no claim on the next period when
  it cannot beat carrying the last one forward.
- **`survival`**, **`growth`**, **`bias`**, **`signal`** — Kaplan-Meier with a delay-adjusted fatality share,
  multinomial lineage share, E-value bias bounds, and Fritz-Purvis D. Panels `o_survival`,
  `lineage_advantage`, `o_evalue`, `amr_signal`.
- **`seasonality`** — a Poisson fit with a trend and one annual harmonic, tested against the same fit without
  it. Panel `seasonal_pattern`. Refuses on less than two years, because a single epidemic that began in one
  month looks exactly like a season until the pattern has had a second year to repeat in.

### Added — machine learning, kept to what the data supports

- **`variantscore`** — protein language-model scores for every substitution, precomputed offline by
  `tools/esm_precompute.py` and shipped beside the catalogue. Panel `amr_variant_rank`. Nothing in a run
  loads a model and the only runtime dependency is still `numpy`. Scores never enter `markers.tsv`, and the
  ranking is shown only where the positions the catalogue already names score above the rest of that
  protein.
- **`qcanomaly`** — each genome's robust distance from the middle of its run across its sequencing measures
  together, with each genome left out of the estimate it is measured against. Panel `qc_outliers` on the
  internal operations pack. Flagged genomes are tested for concentration in one batch by standardised excess
  over batch size.

### Added — a drug-target catalogue that ships

- 260 HIV-1 rows from the Stanford HIV Drug Resistance Database (The Unlicense) and 107 SARS-CoV-2 rows from
  CoV-RDB (CC BY-SA 4.0), each carrying its citation, evidence tier, licence and fetch date. Both pathogens
  move from catalogue tier C to tier B.
- **Every row ships as `draft`.** Review is a person reading the source, not a step in a download, and
  `tests/test_amrcatalog_shipped.py` fails if any shipped row says `reviewed`.
- `genosuv/data/amr/*/*` added to package data. Without that line a non-editable install shipped the code
  that reads the catalogue and none of its rows, so every pathogen silently dropped back to tier C.
- HCV-GLUE and the influenza tables are parsed but not shipped: their licences do not clearly permit
  redistribution, so they are fetched to a folder of your choosing with `genosuv fetch-catalogue --dest`.

### Added — release and verification scaffolding

- `.github/workflows/tests.yml`: the suite on Linux across Python 3.10 and 3.12, a stale-generated-file
  check, and a wheel build that looks inside the wheel for the data folders the code reads. This workflow
  has not yet run anywhere; expect to adjust it from a real run.
- This changelog, and `CITATION.cff`.
- **Apache-2.0** as the code licence: `LICENSE` (the canonical text, fetched rather than retyped), a
  `NOTICE` naming every bundled third-party dataset and its separate terms, an SPDX `license` expression in
  `pyproject.toml` with `license-files`, and the matching field in `CITATION.cff`. The build floor moves to
  `setuptools>=77`, which is what reads a PEP 639 licence expression. The Apache licence covers the code and
  not the reference data: the HIV-1 rows are public domain, the SARS-CoV-2 rows are CC BY-SA 4.0 and stay
  that way if you pass them on, and the boundary files are CC BY 4.0.

### Changed — installation

- **No version numbers, ever.** Run the installer from a clone and it installs that working copy, editable;
  run the one-liner and it resolves whatever GitHub currently calls the latest release, at install time.
  There is no version flag in either script and no tag written into them, and a test fails if one appears.
  `GENOSUV_REPO` installs from a fork.
- **The analysis tools are installed alongside GenoSuv by default** — the pinned environment from
  `containers/environment.yml`, about 3 GB. `--no-tools` / `-NoTools` opts out. On Windows they go inside
  WSL, since they cannot run natively; where WSL is missing the installer says so and leaves it to the
  setup page. A failed tools install no longer reads as a failed install: the program still works and the
  message says how to retry or to use Docker.
- **Fixed: the conda tool environment never contained GenoSuv.** `envinfo.tools_env_ready()` proves the
  environment by looking for both `minimap2` and `genosuv` inside it, and in conda engine mode the
  pipeline's steps call `genosuv` from in there — but nothing installed it, because the environment file
  lists tools only and the `sed` that once rewrote a pip entry had no entry left to rewrite. A complete
  3 GB environment therefore reported itself as missing, forever. `tools/setup_conda_env.sh` now installs
  GenoSuv into the environment the way the Dockerfile does.
- `install.ps1` gained the same two behaviours, and the README has an **Install** section covering the
  one-liners, the clone route, both conda routes, what lands where, and why the private repository makes
  the anonymous one-liner answer 404.

### Added — the setup page manages tools, not just installs them

- Every installed tool now carries **Update** and **Remove** on the "Set up this computer" card, with bulk
  actions for several at once, run as the same streamed background job that installs do.
- `installer.removable()` classifies each item: Python and numpy are never removed, because that leaves the
  program installed and unable to start; WSL is a Windows feature whose removal takes Docker and the whole
  pipeline with it, so the reason names what to use instead. The flag travels on `/api/setup`, so the page
  draws the button from the same judgement rather than its own guess.
- `installer.uninstall_plan()` refuses to remove something an installed item still depends on, refuses to
  remove what is not installed, orders dependents first, and returns a `deletes` list naming every path and
  what it costs to rebuild. `/api/setup/uninstall` without `confirm` returns that list and starts nothing,
  which is what the page shows in its confirmation; the same function then performs it.
- `installer.update_plan()` and `/api/setup/update` update what is installed and never install what is not.
  Updating reuses the install step, so the two cannot drift; winget and the WSL kernel get their own verbs.

### Known gaps before a release

- **The copyright owner is unnamed.** `NOTICE` says "GenoSuv contributors" and `CITATION.cff` carries a git
  username rather than an author. Both are placeholders for a decision, not answers.
- **Not validated on real data.** Twenty modules report `exploratory: True`, which by this project's own
  rule is where they stay until `tools/validate_real.py` has been run and the result reviewed. No such
  record exists in `docs/`.
- **Version is `0.1.0`** in both `pyproject.toml` and `genosuv/__init__.py`, which is accurate.
