# GenoSuv — genomic surveillance toolkit + pipeline (Lassa virus first)

Reusable, run-agnostic tooling for turning an Illumina run + clinical metadata into
consensus genomes, lineage/QC calls, diagnostic-gap analyses, surveillance tables and
privacy-safe exports. Built for IHVN/ATBU Lassa runs (e.g. `261031_NS500300_0008_AHV7NWBGY2`) but nothing is hard-wired to one run.

Two layers:

| Layer | What | Needs |
|---|---|---|
| `genosuv/` Python toolkit (standard library + NumPy) | run preparation, ID crosswalk, metadata QC, consensus QC, nearest-reference screen, primer/probe mismatch, SNP clusters, GPC analysis, pathogen-call rules, surveillance stats, HTML report, exports | Python ≥ 3.10, NumPy |
| `workflows/` Nextflow pipeline | BCL→FASTQ→fastp→host depletion→Kraken2→mapping/consensus→trees→all of the above | Nextflow, Docker/Singularity (`containers/Dockerfile`), Illumina BCL Convert |



## Documentation

The full map is in [docs/README.md](docs/README.md). The most-used pages: [command reference](docs/COMMANDS.md) (every command and option, generated from the code), [setup and troubleshooting](docs/SETUP.md), [tutorial](docs/tutorial.md), [dashboard framework](docs/dashboard_framework.md), [validation and benchmarking](docs/BENCHMARKING.md), [model validation](docs/MODEL_VALIDATION.md), and the [gap analysis](docs/gap_analysis.md) of what is still missing.

## NCBI access (optional)

Reference downloads, profile checks and `tools/validate_real.py` ask NCBI questions. An NCBI API key raises the limit from about 3 to
10 requests a second. Add it in the page under "Set up this computer" -> "NCBI access" (or set `NCBI_API_KEY`). It is stored in
`~/.genosuv/ncbi.json` in your user profile, outside every working folder and repository, is never shown again or put in a run folder,
and is only given to commands the app starts on this computer (the pipeline's containers do not receive it). `genosuv` works without one.

## Other pathogens

The pipeline is Lassa virus first, and one engine serves other organisms through a **pathogen profile** (`genosuv/data/pathogens/`):
choose it in the first step of the page, or pass `--pathogen <id>` (29 viruses, listed by `genosuv pathogens list`, plus `other`) to Nextflow (any `genosuv` command
also accepts `--pathogen`). A profile sets the segments, expected genome lengths, lineage scheme and QC thresholds, the serotype/subtype variants, the surveillance target region (a sample covering only measles N450 is REGION_ONLY, not failed) and the gene of interest. Its values were checked against NCBI and the Nextclade index (`genosuv pathogens check <id>`). For tiled-amplicon protocols give the scheme's primer BED (`--primer_bed`).
<!-- facts:validation -->
How far each profile has been checked on real sequencing reads (computed from `genosuv/data/validation_records.json` by the fixed
criteria in `genosuv/validation.py`; regenerate with `python tools/gen_facts.py --write`):

* **whole genomes recovered from real reads; lineage and negative control not yet checked** (9): Dengue virus (serotypes 1 to 4), Ebola virus (Zaire ebolavirus), Hepatitis C virus, Influenza B virus, Lassa virus, Mumps virus, Rabies virus, Respiratory syncytial virus (A and B), SARS-CoV-2
* **run on real reads, incomplete result** (9): Crimean-Congo haemorrhagic fever virus, Mpox virus, Nipah virus, Norovirus (genogroup II), Poliovirus (serotypes 1 to 3), Sudan virus (Sudan ebolavirus), West Nile virus, Yellow fever virus, Zika virus
* **no usable public real-read run yet** (9): Chikungunya virus, Hepatitis B virus, Hepatitis E virus, HIV-1, Influenza A virus, Marburg virus (Marburg marburgvirus), MERS coronavirus, Rift Valley fever virus, Rubella virus
* **profile only: validate first** (3): Bundibugyo virus (Bundibugyo ebolavirus), Measles virus, Other virus (single segment)

A profile counts as validated only when real reads gave a whole genome, lineage calls agreed with an external tool on at least 5 samples (90%), and a negative control stayed clean. **No profile has met all three yet.**
<!-- /facts:validation -->
<!-- facts:ledger -->
How far each analysis has been checked (from `genosuv/data/validation_ledger.json`; `genosuv validation` prints it, `genosuv validation --check` verifies it):

* **tested on simulated or synthetic data only** (12): Small-count masking (one floor, k >= 3) on every public dashboard pack; Sharing policy, tiers and the tamper-evident release ledger; Reproducibility record and drift check; Container images pinned by content and checked; Readiness drill on a synthetic outbreak; Nanopore read filtering step; Antiviral drug-target site screen; Reproduction number (Cori) model; Monthly forecast scoring against simple baselines; Frozen baseline for 'new since the baseline' comparisons; Rt with serial-interval uncertainty and reporting-delay adjustment; Genomes against reported cases by place (chi-square)
<!-- /facts:ledger -->
Validate any profile on a public dataset before relying on its results (`tools/validate_real.py`). See Addendum 27 and 31 in `docs/research_plan.md`.

## Quick start (toolkit)
```bash
pip install -e .[test]
pytest                                       # <!-- facts:tests -->over 2,900<!-- /facts:tests --> tests; the end-to-end benchmark on simulated truth runs with `pytest -m slow`
genosuv demo --outdir tests/data --fastq     # synthetic dataset (nothing real)

# real run: validate/repair the SampleSheet, clean metadata, reconcile IDs
genosuv prepare --run-dir <RUN_FOLDER> --metadata <metadata.xlsx> --outdir runs/<RUN>/prepare
#   -> SampleSheet.fixed.csv  metadata.clean.tsv  crosswalk.tsv  metadata_qc.tsv  prepare_report.html
```
Other subcommands: `consensus-qc`, `lineage`, `assays`, `cluster`, `gpc`, `pathogen`, `sample-stats`,
`summarize`, `surveillance`, `report`, `export`, plus the second-release analyses:

| Command | Purpose |
|---|---|
| `negatives-audit` | control-adjusted "was LASV missed?" check for PCR-negatives (+ timing, mismatch context) |
| `ct-mismatch` | Ct vs primer/probe mismatch burden; GPC-vs-L Ct discordance |
| `codetect` | non-LASV detections by PCR result and outcome |
| `diversity` | pi, Tajima's D, windows, regions, within/between-lineage distances |
| `variant-outcome` | GPC variant vs outcome (Fisher + adjusted ridge-logistic, BH-corrected) |
| `discordance`, `recomb` | S-vs-L reassortment screen; window-wise recombination screen |
| `isnv` | intrahost variants from VCFs (depth, frequency, strand-bias filters; ribavirin flag) |
| `build-refs`, `fetch-refs` | format/filter a lineage-annotated reference panel; NCBI download (network) |
| `auspice` | Auspice v2 JSON (NJ divergence tree) |
| `conservation` | conserved windows ranked as candidate RT-qPCR/RT-LAMP targets (+ off-target check) |
| `forecast` | exploratory monthly forecasts, always backtested against naive baselines |
| `structure`, `codon-align` | ChimeraX/PyMOL colouring scripts; codon alignment for selection analysis |
| `simulate`, `benchmark` | synthetic outbreak with known truth; scores every analysis (see `docs/tutorial.md` / `docs/tutorial.ipynb`) |
| `lineage-concordance`, `training-table` | compare the lineage screen with Nextclade/CLASV; pair sequences with curated labels for classifier retraining |

`tools/nf_lint.py` statically checks the Nextflow wiring (included/called processes, input counts, `.out.<emit>` names, declared params, `genosuv` subcommands). It does not replace `nextflow run -preview`.

## Illumina BaseSpace: everything, with troubleshooting built in

The **Illumina BaseSpace** card/panel (and `genosuv bs <action>` on the command line) covers the whole BaseSpace side, not only BCL Convert:

- **Health check** (run it *before* spending credits): CLI and version, sign-in, network, the app (BCL Convert version), your uploaded run (status, sequencing
  statistics, file count and size against the run folder), the sample sheet against the run's real cycles (wrong OverrideCycles, duplicate or illegal Sample_IDs,
  duplicate / near-identical indexes, v1 sheets), free disk space for the download, and earlier sessions. Each problem comes with its fix and a button.
- **Error catalog** built from real BaseSpace messages: license not accepted, run statistics unreadable (the `GetSequencingStatistics` NullReferenceException seen in a
  real failed session), cycle mismatch, index collisions, bad Sample_IDs, sheet format, no samples, credits/quota, sign-in expired, permissions, archived runs, rate limits,
  network drops, disk full, not found, out of memory/time, generic return codes. Each says what it means, why, what to do, and offers one-click actions.
- **Diagnosis of a failed session:** status and summary, then the app's own log files are fetched and read; the matching finding and the key log lines are shown in the
  panel, the run report and the console. A failed session is relaunched on Resume (never waited on); a corrected sheet launches a *new* session (an old finished one made with
  the old sheet is never adopted).
- **Fixes:** corrected sheet from RunInfo (and an i5 reverse-complement variant for runs where most reads end up undetermined), re-uploaded and relaunched; the license page opens
  in your browser (accepting is a legal step: always you); abort a credit-consuming session; delete to the BaseSpace trash only by typing the item's id.
- **Any app:** search the account's apps, get the launch form from BaseSpace's own option schema (text, numbers, selects, checkboxes, run/project/sample/file ids), validate,
  launch, wait, diagnose on failure, download. Required agreements (such as a labs disclaimer) are never ticked for you; a repeated launch adopts the session instead of
  launching twice. On your account: DRAGEN Metagenomics Pipeline, DRAGEN Microbial Enrichment Plus (panels RPIP/UPIP/RVOP/VSP/VSP2), DRAGEN 16S Plus, FASTQ Toolkit.
- **FASTQ upload** so those apps can analyse local reads: files renamed to Illumina's pattern with hard links (no copy), empty samples skipped, project reused.
- **Account view:** runs, app sessions (with Diagnose / Abort) and projects.
- **Robust transfers:** retries with back-off (also on rate limits), pause-while-offline upload, downloads verified against BaseSpace's listing (names and sizes) and
  re-fetched if short, resumable at every stage.
- **Corrected a real-service mismatch:** an app session's state is in `ExecutionStatus` (`Status` is empty), a listing is a summary (the upload-completed date needs `get run`),
  a one-item result is an object, not an array; a completed upload flagged "Needs Attention" is a warning, not a failure.

Command line: `genosuv bs status | doctor | apps | options | launch | sessions | account | diagnose | abort | trash | license | upload-fastq | fix-sheet | login`
(`--json` for machine output). `GENOSUV_BS_CLI` overrides where the CLI is found (the tests use a fake). Verified against the live service: app listing, launch option
schemas, run records, log listing and download of a real failed session, download filters. Not verified live: a completed BCL Convert session's outputs and a downloaded
report layout (the parser is defensive), and launching other apps (their forms are read from the service, but no session has been run).

## Reports: Illumina-equivalent demultiplexing reports, a full comparison, and a report for every run

**Demultiplexing reports.** `genosuv demux` now writes `Reports/` with the same files and column names as Illumina's BCL Convert:
`Demultiplex_Stats.csv` (per lane and sample: reads, perfect / one-mismatch / two-mismatch index reads, % of reads, Undetermined row),
`Quality_Metrics.csv` (yield, bases >= Q30, quality-score sum, mean quality, % Q30 per sample and read), `Top_Unknown_Barcodes.csv` (index 2 in
sample-sheet orientation) and `Index_Hopping_Counts.csv` (unassigned reads whose i7 and i5 belong to two different samples), plus
`demux_run_summary.json`. The statistics are saved in the checkpoints, so a resumed run reports exactly what an uninterrupted one would. Not
done: adapter trimming/masking and UMI handling (fastp trims later), and per-lane FASTQ output.

**Comparison with Illumina (`genosuv demux-compare`, run automatically by "Both").** Checks, each pass / warn / fail with the measured value:
same samples; total assigned reads; per-sample counts; undetermined share; perfect vs one-mismatch composition; quality (% Q30, mean score);
most frequent unknown barcodes (both orientations of index 2 tried); index hopping (informational); read identity of the first N reads per
sample. Verdict AGREE / REVIEW / DIFFERENT. Missing or truncated Illumina files give "skipped", never a crash. For "Both" the BaseSpace step
downloads only the report files plus a few samples' reads (setting *What to download from BaseSpace*), not the whole 160 GB.

**BCL Convert needs its license accepted once.** Illumina refuses to launch the app from the command line until the license agreement is
accepted on the Sequence Hub site (a legal agreement: it has to be the user). The workflow says so, with the link, keeps everything done so
far, and continues from the launch step on Resume.

**Run reports.** Every run writes `session_report.html` and `session_report.json` next to its files, rebuilt automatically whenever a run
finishes, fails or is cancelled. In the page, *Run reports* (per-run row, *Report* button) opens an inline, minimisable, collapsible report:
overview and "Needs attention" first, then timeline (every attempt, per-step durations, why a step failed), inputs (sample sheet / metadata), local
demultiplexing, Illumina demultiplexing, the comparison, pipeline results, the settings used (changed ones flagged) and a file inventory.
Sections with problems open by default; Expand all / Collapse all, Refresh, Copy summary and a standalone HTML link are built in.

**Dashboard mock preview.** [Open the interactive synthetic dashboard in GitHub preview](https://htmlpreview.github.io/?https://github.com/ubeffiong/GenoSuv/blob/main/docs/dashboard_mock.html). It includes six question-led lineage sections—Overview, Molecular evolution, Genome quality, Place and time, Metadata and QC, and Workflow performance—plus the separate rule-coverage example. The mock shows lineage rings, an interactive 3D phylogeny with a 2D tree and relatedness graph, Nigeria state-to-LGA drilldown, side-by-side explorer setup, heatmaps, a searchable sample-by-sample sequencing QC view, and aggregate Nextflow task performance. In the QC panel, filter/sort by sample label or group call, compare available lineage and Nextclade calls, inspect segment completeness and depth, and review read yield and mapped share; detail buttons connect the sample to its tree tip and cross-tool comparison. Workflow performance summarizes a synthetic stage plan and task statuses, P90 duration, CPU and peak memory by process, without task/sample labels. In the tree panel, drag to rotate, scroll to zoom, search labels, set a branch-support threshold, select a legend key, and click tips or internal nodes to inspect details or jump back to sample QC. IQ-TREE model-fit summaries appear when present. Every count and result is fictional; only the administrative map boundaries are real. Select *Rule coverage example*, open the *Rule detail* tab, then press *Show table* to see the green / amber / grey status keys.

## Any input, any computer

- **Your data can be a BCL run, FASTQ files or FASTA genomes.** Point the page (or `genosuv detect PATH`) at a folder or file; GenoSuv recognises paired/single-end reads with any
  naming, merges lanes, and for FASTA tells S from L segments. No SampleSheet is needed for FASTQ/FASTA; an optional sample-information table (xlsx/csv/tsv) is column-mapped on screen.
  Command line: `genosuv ingest --input PATH --outdir RUN [--metadata FILE] [--map "Their column=lab_id"]`.
- **Windows, WSL, Linux, macOS.** `genosuv doctor` says what this computer is and how to run here. See **Install** below. The pipeline's tools run from Docker **or** a conda
  environment (setting "How the analysis tools run": auto/docker/conda); conda mode needs no Docker. On Windows the pipeline runs inside WSL2; macOS is supported by design but not
  yet verified on hardware.
- **WSL memory and CPUs** (Windows): the setup panel has a card to read and change your `.wslconfig` limits (memory, CPUs, swap, give-back-idle-memory). Other lines and comments are kept, a backup is made, and restarting WSL (needed to apply) is refused while anything is running inside it.

## Install

**One command, no version number.** You never name a release and never need to know which one is current:
the installer resolves whatever GitHub calls the latest release at the moment you run it.

Linux, macOS or WSL:

```bash
curl -fsSL https://raw.githubusercontent.com/ubeffiong/GenoSuv/main/install.sh | bash
```

Windows PowerShell:

```powershell
iwr -useb https://raw.githubusercontent.com/ubeffiong/GenoSuv/main/install.ps1 | iex
```

From a clone — installs that working copy, editable, so your edits take effect without reinstalling:

```bash
cd GenoSuv && ./install.sh
```

```powershell
powershell -ExecutionPolicy Bypass -File .\install.ps1
```

Afterwards, `./run.sh` (or `run.bat`) starts the web page, and `genosuv doctor` reports what this computer
can run.

### The analysis tools come with it

GenoSuv itself is Python plus NumPy; on its own that gives you the toolkit, the web page and the dashboards.
The analysis pipeline also needs fastp, minimap2, samtools, bcftools, mosdepth, kraken2, mafft, iqtree,
treetime, nextclade and hyphy. **The installer installs those too, by default** — from
`containers/environment.yml` with every version pinned, about 3 GB and roughly ten minutes — because an
install that cannot run the pipeline it documents is not an install.

* `--no-tools` (shell) or `-NoTools` (PowerShell) skips them: use it for a viewer-only install, or if you
  intend to run the tools from Docker.
* On Windows the tools cannot run natively, so they are installed **inside WSL**. The installer does that
  for you when WSL is working; when WSL is missing it says so and leaves the job to **Set up this computer**,
  which installs WSL first.
* If the tools step fails, the program install still stands: GenoSuv is installed and usable, and the
  message says how to retry or to use Docker instead.

### Installing with conda

The default route uses `python3 -m venv`. Two conda paths exist instead:

**The installer's own conda mode** — downloads micromamba into `~/.genosuv`, so it works where `python3` is
missing, too old, or has no `venv` module. It touches no existing conda installation:

```bash
./install.sh --conda
```

**Your own conda** — if you would rather keep GenoSuv in an environment you manage:

```bash
conda create -n genosuv -c conda-forge python=3.11 numpy pip -y
```

```bash
conda activate genosuv && pip install -e /path/to/GenoSuv
```

Either way, the pipeline's tool environment is the same pinned one, and can be (re)built on its own:

```bash
bash tools/setup_conda_env.sh /path/to/GenoSuv
```

That writes `~/.genosuv/envs/genosuv-tools`. It installs the **tools only** — GenoSuv itself comes from one
of the steps above.

### Where things go

| Path | What |
| --- | --- |
| `~/.genosuv/venv` or `~/.genosuv/pyenv` | the Python environment GenoSuv runs in |
| `~/.genosuv/envs/genosuv-tools` | the pinned bioinformatics tools |
| `~/.genosuv/bin/micromamba` | the environment manager, when conda mode is used |
| `~/.genosuv/src/` | the release source, when installed from a release rather than a clone |

Nothing needs sudo, and nothing is installed outside your home directory.

### A note on the private repository

While `ubeffiong/GenoSuv` is private, the one-liners above cannot fetch a release anonymously: GitHub answers
404, which looks identical to a repository that has no releases yet. The installer says both possibilities
and how to resolve either — sign in with `gh auth login`, or set `GITHUB_TOKEN`, or clone and install from
the clone. Set `GENOSUV_REPO` to install from a fork.

## Set up this computer, and Git, from the page

**Set up this computer** is the first card. It checks Python, numpy, WSL2, Docker Desktop, Java + Nextflow and the container image
(required) plus Git, the GitHub CLI and the Illumina BaseSpace CLI (optional). Tick what you want and press **Install selected**, or use
the per-item *Install* buttons; items already installed are skipped. Installs run through winget, pip, the WSL script in `tools/` or a
vendor download, with the live log in the footer console; Windows shows its own administrator prompt where one is needed. Order and
dependencies are handled (WSL > Docker > container image; WSL > Nextflow): WSL and Docker need a restart, the page says so, and pressing
the same button afterwards continues with what is left. If a required item is missing the panel opens by itself.

The same card **updates and removes** tools, not only installs them. Each installed item carries *Update* and
*Remove* beside it, with **Update selected** and **Remove selected** for several at once. Updating reuses the
install step rather than a second code path: the conda scripts install over the existing environment, a
container image rebuilds, and only winget needs a different verb. Removing is treated as the destructive
thing it is:

* **Three things are never removed from here**, and each says why rather than leaving a button that fails.
  Python and numpy would leave GenoSuv installed and unable to start, which is worse than either end of the
  operation. WSL is a Windows feature whose removal takes Docker, the tool environments and the whole
  pipeline with it, so the card points at Settings > Apps > Optional features and `wsl --unregister`.
* **Nothing is removed out from under something that needs it.** Removing Docker while the container image
  is still there would leave an image with no Docker; the card refuses unless the image is going too, and
  names what is holding it.
* **Nothing is removed that was not there.** A remove step that runs on an absent tool still reports
  success, which teaches you to trust a message that means nothing.
* **You are told exactly what will be deleted before anything is**, with sizes and what it costs to get
  back — "about 3 GB; rebuilding it takes roughly ten minutes" — from the same code that does the deleting,
  so the confirmation cannot drift from the action. Dependents are removed first, and no step contains a
  wildcard: a remove step that expands a pattern can delete something nobody named.

GenoSuv itself is never removed by this card; only the tools around it.

**Version control (Git)** opens as an inline panel that can be minimised. It works on the project folder by default (any folder can be chosen):
*Start tracking with Git* (adds a protective `.gitignore` for run data, FASTQ/BAM/BCL, spreadsheets, logs, credentials), or clone an existing
repository. **Track changes:** a live count of changed files (badge and summary, refreshed every few seconds), staged / changed / new files with
status letters, a coloured diff for any file, and a History tab with the diff of every commit. Stage, unstage, commit, create/switch branches,
set the remote, fetch, pull (fast-forward only) and push; with the GitHub CLI you can sign in and create the repository from the page.
Guards: every commit is scanned for patient-data-like files, secrets and files over GitHub's 100 MB limit; a blocked commit can only be forced
(except the size limit) by typing a confirmation sentence; push needs a confirmation naming the remote; addresses with embedded passwords/tokens
are refused; there is no force-push or history rewriting in the UI.

**Panels.** The setup window, the installer and the Git panel are inline sections of the main page: *Minimise* collapses them to one line
(the setup window keeps showing live run status), *Close* hides them.

## Working folder (any disk)

All run data (run folders, FASTQ, results, logs, the folder tree) lives in one **working folder** that the user chooses: this PC's disk,
an external/USB drive or a network location. Click the folder button in the header (or *Change...* on the Working folder card);
`genosuv serve --workdir D:\GenoSuvData` or `GENOSUV_WORKDIR` set it from the command line (precedence: `--workdir` > `GENOSUV_WORKDIR`
> the folder saved in `~/.genosuv/config.json` > `<repo>/runs`). The window checks a folder *before* it is used: it must exist or be
creatable, really be writable, not be a system folder, and it reports the drive type, free space (a full run writes about 160 GB) and warnings
(inside OneDrive/Dropbox sync folders, external drive that must stay plugged in, network speed, very long paths, a drive WSL cannot
see yet). Nothing is created by checking. Switching is refused while a run is active; old runs stay where they were.

If the saved folder is missing at start (drive unplugged) or disappears mid-session, GenoSuv does **not** fall back to another folder:
a banner says so, every data operation is refused with a clear message, and *Retry* resumes as soon as the drive is back (interrupted runs
can then be resumed). Personal defaults and the remembered choice are stored in `~/.genosuv/`, outside any working folder. On Windows the
Nextflow step runs through WSL, so the drive must be visible there: drive letters work (a USB drive plugged in after WSL started may need
`wsl --shutdown`); `\\server\share` paths cannot be used for the pipeline step (map the share to a drive letter).

**Stale servers.** The setup page is now read once per server process and carries the server's API level; a window connected to an older
server says so plainly instead of showing "unknown endpoint", and *Restart GenoSuv* restarts the server in place (refused while a run is active).

## Setup window (no command line needed)

```
genosuv serve            # opens an app-style window (1/2 screen width x 3/4 height, centred; maximise with the normal button)
                         # --no-window to use your own browser tab instead: http://127.0.0.1:8765/
```

The pop-up wizard (1) checks the computer (Python, WSL2, Docker, Nextflow + Java, container image) and can install Java/Nextflow and
build the container image with one click; (2) lets you pick the sequencing run folder with a folder browser and auto-detects the
RunInfo, SampleSheet and metadata; (3) offers *Check my files only*, *Quick test run* (first 2 tiles) or *Full run*, shows the
estimated FASTQ size against free disk space, and can download a reference panel from NCBI; (4) runs everything with a live
log, progress bar and Cancel, and links the report. On Windows the Nextflow step runs through WSL automatically (it writes and
launches the script for you). The older forms are at `/classic`.

Always visible: a **Working folder** tree of `runs/` (expand folders, open files), and a **footer console** with the live output of the
current/last run (switch runs in the dropdown, drag the top edge to resize, Copy) plus a **Session log** tab. Everything is also
saved on disk in `runs/.genosuv/`: `session_log.txt` / `.jsonl` (server start/stop, every run start/end/cancel with duration),
`job_logs/<run>.log` (full output of each run) and `folder_tree.txt` (snapshot refreshed after each run). Only operational
facts are logged, no sample IDs or file contents.

**Advanced settings.** The Options step has an *Advanced settings* section with 30 settings in groups (splitting reads, genome
calling, iSNV, clusters/trees, reporting, other-pathogen screening, structure, performance, optional input files). Every one is
pre-filled with its default; change any of them, undo one with its "default" link, reset all, or **Save as my defaults** to change
the starting point (stored in `runs/.genosuv/user_defaults.json`). Values are validated (ranges, choices, file existence) and
unknown or unsafe values are refused. Each run records its effective settings in `runs/<run>/params_used.json`.

**Resume.** Every run saves its settings and status in `runs/<run>/run_state.json`. If a run fails, is cancelled, or the server/PC
stops, the main page shows *Pick up where you left off*: **Resume** continues (demultiplexing restarts after the last finished
tile: output files are rolled back to the last checkpoint; Nextflow reuses finished tasks via `-resume`; a completed demultiplex is
skipped if inputs and settings are unchanged), **Start over** ignores saved progress. Restart `genosuv serve` after a PC restart.
Docker must be running again before resuming the pipeline step.

## Two ways to split reads: local, or Illumina BaseSpace (both integrated)

`genosuv serve` > Options > *How should reads be split by sample?* (or `demux_method` in Advanced settings):

| | Local (`genosuv demux`, default) | Illumina BaseSpace (`genosuv basespace`) |
|---|---|---|
| Where | this computer | Illumina cloud (BCL Convert app) |
| Data leaves the PC | no | yes: the whole raw run (needs your approval; asked every time) |
| Cost | none | iCredits / cloud storage |
| Validation | simulated truth + identical to its own earlier version on the real run; **not** compared with BCL Convert | Illumina's own software |
| Speed on this setup | est. 2-4 h for the whole run (measured ~25 s per tile per worker; full-run time not measured) | upload alone ~20 h for 117 GB at the 13 Mbit/s observed, plus cloud compute plus a ~160 GB download |
| Resume | per-tile checkpoints | per-stage state; `bs` cannot resume an upload, so an existing run is reused, never duplicated |
| Reports | demultiplex stats, quality, unknown barcodes, index hopping (same files and columns) | the originals |

`both` runs the two and then `genosuv demux-compare` checks per-sample read counts (and optionally the first N reads of every
sample) agree. BaseSpace stages: upload (internet watchdog pauses the CLI while offline, PC kept awake) > corrected sample sheet
uploaded (the sheet sent with the run may carry wrong cycle counts) > launch BCL Convert (an earlier session of the same name is
adopted) > wait > download (finished files skipped on retry) > rename to `<Sample_ID>_R1/R2.fastq.gz`. A failed BCL Convert session
is relaunched on resume without re-uploading. Tested against a simulated `bs`; read-only calls were checked against the real service
(app list, launch options, run listing). **Not yet verified live:** completed-session status strings, downloaded file layout, and
the `sample_sheet` launch option, because no BCL Convert session has been run yet.

## Demultiplexing without BCL Convert (`genosuv demux`)

```
genosuv demux --run-dir <run folder> --samplesheet SampleSheet.fixed.csv --outdir fastq [--max-tiles 2 --lanes 1 --workers N]
```

Open-source reader for NextSeq `.bcl.bgzf` runs (dual index, <=1 mismatch per index read, i5 orientation auto-detected, ties go
to undetermined, valid empty FASTQs for zero-read samples). Speed design: lazy bgzf block index so any tile range is read
independently; all lane-tiles split evenly across worker processes (memory-aware default); one vectorised table lookup for
index assignment (all <=1-mismatch variants precomputed); prefetch thread overlaps reading with processing; numpy FASTQ assembly
via lookup tables. Output is byte-identical (after decompression) to the earlier implementation on a real 2-tile pilot (384 files).
**Validated** on a simulated BCL run with planted truth and on the real run; **not** compared with BCL Convert output. Read headers
carry a cluster ordinal, not x:y. Measured on a 15 GB / 12-thread laptop: ~25 s per tile per worker, parallel scaling ~2x with
4 workers while the machine was busy with other work, so a full run is expected to take hours, not minutes.
Reference panel: `tools/fetch_lasv_panel.py` (NCBI download + `tools/build_lasv_panel.py`): diverse, data-driven groups, not curated lineages.

## Web UI

```
genosuv serve            # http://127.0.0.1:8765/  (python -m genosuv serve also works)
```

The whole workflow runs from the page; nothing needs the command line. It is **local-only** (binds 127.0.0.1, same-origin POSTs, path-traversal guarded,
reports served sandboxed) and has **no login**: run folders hold patient-level data, so do not expose it on a network.

**How a run begins.** **New run** opens a pop-up that asks for three things: the **pathogen**, the **data** (a sequencing run folder, FASTQ reads or FASTA
genomes) and the **sample sheet and metadata**. When you finish, the run is *created*: its folder is made with those answers saved, the pop-up goes, and you
carry on with the rest of the workflow in the left panel. Those three answers define the run and its workflow, so they are fixed once it exists (the three steps
show them read-only). For different inputs, start another run. Start only ever starts the created run, and a repeated click or request for the same thing is one
run, not two.

**Layout.** *Left:* the workflow, with one spinner on the step that is working and a tick on each step that finished, taken from the pipeline's own task log (so
two steps are never shown running together; a step that failed is the one that failed). *Middle (the workspace):* Overview and Dashboard tabs, then every page,
step, report, diff or file you open as its own tab; it scrolls by itself, and the tab strip scrolls sideways only. *Right (the project panel):* **Study folder**
(the current study on top, earlier studies below, each closed until opened), **Run** (each tool that ran, its report as a tab, its files) and **Git**.

**Current study.** Click a run in *Runs & results* (after a confirmation) to make it the current study; the Study folder, Run tab, Dashboard and Git panel follow
it. Nothing is moved on disk. **Tidy up** lists older runs that repeat a newer one (same settings, often a double click) for you to choose from; runs with results
or reads are never ticked for you, and deleting asks you to type the run's name.

**Dashboard tab.** The analytics of the current study (or the latest finished run), built automatically for a finished run. It runs its own scripts in an isolated
frame with no network and no access to the rest of the app.

**Open results in other programs.** In the Run tab, a file offers **Open with…**: alignments in AliView, trees in FigTree or TreeViewer (IGV for BAM/VCF is a
manual download). A missing tool is installed from the same menu: downloaded from its publisher, checked against a pinned SHA-256, unpacked into your own folder,
no administrator rights, nothing registered with Windows. FigTree needs Java. Windows only for now.

**Reference files from NCBI.** The host (human) reference, the gene-of-interest protein and off-target genomes each have a **Fetch/Download from NCBI** button
beside their field; each says what it fetched and checks what it can (checksum, or identity with the protein the profile already carries).

**Engine.** *How the analysis tools run* (Review & run) is **auto**, **docker** or **conda**; conda needs no Docker.

**Help.** Every page, step and window has a small **?** icon beside its title that opens a popup (what it is, what you do, what you
get, what to watch out for). The **Help** button in the top bar (or the `?` key) opens a searchable Help centre. Each generated
dashboard has the same: a **?** beside every tab title and a **Help** button for the whole page. The text lives in one place,
`genosuv/data/help_src.json` (handwritten) plus one topic per pipeline step taken from `genosuv/pipeline_steps.py`; after editing
either run `python tools/gen_help.py`. A test fails if `help.json` is stale or a step has no help.

## Quick start (pipeline)
```bash
docker build -f containers/Dockerfile -t genosuv:0.1.0 .
# BCL Convert is Illumina-licensed: provide your own image/binary and set --bclconvert_container
nextflow run workflows/main.nf -profile docker -params-file configs/params_261031.json \
    --refs refs/lasv_refs.fasta --assays my_verified_assays.tsv --ref_protein ref_gpc.faa
nextflow run workflows/main.nf -profile test,docker      # synthetic smoke test
```
Resulting folders: `00_prepare … 13_exports`, plus `genosuv_report.html`.

## What you must supply (deliberately not hard-coded)
* **Reference panel** `refs/lasv_refs.fasta` with ids `accession|lineage|segment` (S/L), covering lineages I–VII from curated GenBank sequences.
* **Assay table** (primers/probes) — only sequences verified against the source papers/kit inserts (`genosuv/data/assays_template.tsv`).
* **Epitope/vaccine-insert tables** curated from the literature (`epitopes_template.tsv`).
* Kraken2 DB + taxon names matching it; Nextclade LASV datasets (S, L, GPC); human reference (T2T-CHM13) for host depletion.
* **Negative controls** (NTC/extraction blanks) on the run, otherwise pathogen "detections" cannot be control-adjusted.

## Drug-target catalogue (what ships, and what you fetch)

A resistance marker is a citable claim about a drug and a residue, so GenoSuv ships none that were written
from memory. What ships is fetched from public databases, with every row carrying its citation, evidence
tier, licence and fetch date:

| Pathogen | Rows | Source | Licence |
| --- | --- | --- | --- |
| `hiv-1` | 260 | Stanford HIV Drug Resistance Database | The Unlicense (public domain) |
| `sars-cov-2` | 107 | Stanford CoV-RDB | CC BY-SA 4.0 |

**Every shipped row is `draft`.** Review means a person reading the source and setting `reviewed`; it is not
a step in a download, and a test fails if any shipped row claims otherwise. Those two pathogens are therefore
catalogue **tier B** — sourced, not yet checked here — and the dashboard badges draft rows and keeps them out
of any headline.

HCV-GLUE and the influenza antiviral tables are parsed but not shipped, because their licences do not clearly
permit redistribution. Fetch them to a folder of your own:

```bash
genosuv fetch-catalogue --list                        # sources, licences, what each covers
genosuv fetch-catalogue --source hcv-glue --dest DIR  # draft rows for review
```

Every other pathogen has no catalogue, and the AMR page says so rather than implying the virus has no
resistance. Supply your own table with the `resistance_markers` setting; it goes through the same validator.

## Design rules
* Every judgement is explicit and rule-based (completeness PASS ≥90% / PARTIAL ≥70% called bases; assay risk HIGH if any 3′ mismatch or ≥4 mismatches on one oligo; pathogen detection needs reads, RPM and NTC-fold thresholds set *before* looking).
* Lineage screen in the toolkit is alignment-free and screening-grade; authoritative calls come from Nextclade/CLASV.
* Public release metadata hashes IDs with a private salt, generalises dates to month and age to bands. Never commit `runs/` (git-ignored): it holds patient-level data.
* Outcome analyses are descriptive: outcome is known for a non-random subset.

## Workstreams

The research plan (`docs/research_plan.md`) is organised as workstreams. Each is a pipeline step that writes a numbered folder under
`<working folder>/<run>/results/`, and most have a command of their own (`python -m genosuv --help`). A step runs only when its inputs exist
(for example forecasting and TreeTime need collection dates; the negatives audit needs PCR-negative samples).

| Workstream | How it is built | Output folder / command |
|---|---|---|
| **0-1 Run QC, splitting reads** | SampleSheet repair and ID crosswalk; two ways to split reads (GenoSuv's own demultiplexer, or BCL Convert in Illumina BaseSpace) and a compare step | `00_prepare`, `01_fastq`; `prepare`, `demux`, `basespace`, `demux-compare` |
| **2-3 Read QC, host removal** | fastp, host depletion, Kraken2 taxonomy, MultiQC | `02_qc`, `03_taxonomy` |
| **4 Pathogen screen** | Kraken2 reports run through a pre-set detection rule | `03_taxonomy`; `pathogen` |
| **A. Genomes and lineage** | Map reads, consensus, genome QC, lineage by Nextclade and a built-in nearest-reference screen, per-segment alignment and tree | `04_consensus`, `05_genome_qc`, `06_nextclade`, `07_phylo` |
| **Clusters** | SNP distances and clusters | `08_clusters`; `cluster` |
| **B. Assay mismatch** | Primer/probe mismatch per genome; Ct versus mismatch burden | `09_assays`, `17_assay_targets`; `assays`, `ct-mismatch` |
| **C. Negatives** | Was the target missed in PCR-negatives; what else was detected | `14_negatives_audit`; `negatives-audit`, `codetect` |
| **D. Time and place** | TreeTime dated tree, phylogeography, clock signal, forecast | `20_treetime`, `22_phylogeo`, `22_phylo_signal`, `19_forecast` |
| **E. Antigen (GPC)** | Mutations, glycosites, selection (HyPhy), structure colouring | `10_gpc`, `21_gpc_selection`; `gpc`, `hyphy-summary` |
| **F. Diversity and within-host** | Diversity, S-vs-L discordance, recombination screen, iSNV | `15_evolution`, `16_isnv`; `diversity`, `discordance`, `recomb`, `isnv` |
| **G. Outcomes** | Variant versus outcome (Fisher and adjusted logistic) | `variant-outcome` |
| **H. Reports and exports** | Summary table, surveillance tables, HTML report; SORMAS/DHIS2 line lists and a privacy-reduced public release; Auspice export | `11_summary`, `12_surveillance`, `13_exports`, `18_auspice` |
| **D2. BEAST skygrid (alternative to TreeTime)** | BEAST 1.10 GMRF skygrid on each segment alignment; refuses when too few samples are dated; flags ESS below 200. Off by default (`--run_beast`) | `23_beast`; `beast-xml`, `beast-run`, `beast-summary` |
| **D3. Transmission trees** | TransPhylo (from the TreeTime dated tree) or outbreaker2; hypothesis only (Lassa is mostly rodent spillover); timing settings are placeholders. Off by default (`--run_transmission`) | `24_transmission`; `transmission-prepare`, `transmission-run`, `transmission-summary` |
| **A2. De novo assembly** | SPAdes (rnaviral mode) or MEGAHIT on samples the reference route handled badly; contigs placed on the panel; never added to the tree. Off by default (`--run_denovo`) | `25_denovo`; `denovo-select`, `denovo-annotate`, `denovo-run` |
| **E2. Epitope and glycosylation prediction** | MHC class I binding of reference vs sample peptides (MHCflurry, or your own licensed NetMHCpan) and N-glycosylation sequon changes. Off by default (`--run_epitope`) | `26_epitopes`; `epitope-predict`, `glyco-scan` |
| **I. Case-count models** | Rt, nowcasting, unusual-week signals and a SEIR scenario, ported from REACH and re-validated on simulated epidemics. Off by default (`--run_epi_models`) | `29_epi_models`; `epi-rt`, `epi-nowcast`, `epi-anomaly`, `epi-seir`, `epi-models` |
| **H2. Quarto report** | Editable `report.qmd` (pure markdown) rendered to HTML and Word. Off by default (`--run_quarto`) | `27_quarto`; `qreport` |
| **H3. ENA / Pathoplexus package** | One folder per repository from the anonymised public release only; never uploads. Lassa is not a Pathoplexus organism (checked 2026-11-13). Off by default (`--run_submission`) | `28_submission`; `submit-package` |

Every optional step above is off until you switch it on in the setup window (workflow panel, "Optional modules" and "Results") or with its `--run_...` flag.
Their tools are not in the main container image: **Set up this computer** lists each tool group as an optional item (a container image in Docker mode,
a conda environment in conda mode; `containers/Dockerfile.extras`, `tools/setup_extras.sh`), and the pre-run check tells you when a switched-on step is missing its tools.
The models are checked against simulated truth, not against real data; each writes its own caveats.


## Status / honesty
* **The biology has not been confirmed by an orthogonal method.** A pilot pipeline run used about 0.3% of the
  real run's reads (2 tiles): it exercises the plumbing, nothing more. Runs on public real reads (Addendum 31) recovered whole genomes
  for several pathogens; the list above says which, and that no profile has met every validation criterion. No conclusion in any
  output of this repository has been confirmed against an orthogonal method.
* Toolkit: tested (`pytest`, <!-- facts:tests -->over 2,900<!-- /facts:tests --> tests on synthetic data; the benchmark scores checks against
  planted truth). CI (`.github/workflows/tests.yml`) runs the suite on Linux across Python 3.10 and
  3.12, builds a wheel and checks the data folders are really inside it; that workflow is new and has
  not yet been seen to pass anywhere. The WSL-dependent tests - the setup checker, the input plan,
  resume and the launcher - pass on Windows with WSL working; they fail outright when WSL cannot
  spawn a process, which is a statement about the machine rather than about the code. **The benchmark is partly circular**: the simulator and the analyses share
  assumptions (uniform depth, no indels, no host background, no capture bias), so a passing
  benchmark demonstrates internal consistency, not that the pipeline is right on real reads. A
  read-level simulation is still outstanding.
* Nextflow pipeline (incl. `modules/extras.nf`) + Dockerfile: executed end to end with
  Nextflow 26.10.5 + Docker (WSL2) on synthetic FASTQs (`tools/smoke_test.sh`) **before the
  2026-11-12 audit fixes** (lane merging, boolean parameters, the rewritten mapping/consensus
  step). That code has passed the static linter and shell-level tests but has NOT been re-run by
  Nextflow: re-run `tools/smoke_test.sh` and `tools/smoke_inputs.py` after rebuilding the image
  before trusting it. BCL Convert is untested (Illumina-licensed); Nextflow does not run on
  native Windows (use WSL2).
* **"Lineage" vs `ref_group`**: the built-in k-mer screen reports the nearest reference in the
  supplied panel. When that panel carries curated lineage designations (I-VII), the label is
  reported as `lineage`. When it carries data-driven group labels (G1, G3, ...), they are
  reported as `ref_group` and `lineage` stays empty - those groups are clustering artefacts and
  must never be presented as LASV lineages. Authoritative calls come from Nextclade or CLASV.
* Reference sequences are **context, not samples**: `include_refs_in_tree` defaults to false, and
  the pipeline refuses to build a tree when too few of the run's own genomes pass QC.
* Several thresholds (completeness 0.9/0.7, iSNV 100x/3%, clusters at 5 SNPs, 4 mismatches,
  reassortment tau, Jaccard) are **operational defaults, not validated cut-offs**. Fix them in
  advance for any analysis you intend to report, and state the values used.
* No published primer, epitope or lineage-reference sequences are bundled; adding unverified ones
  would risk wrong conclusions. Empty epitope/assay templates mean the vaccine and mAb coverage
  outputs are empty - that is "not assessed", not "no escape found".
* Patient-level data (metadata workbooks, `metadata.clean.tsv`, `crosswalk.tsv`, run folders and
  `lassa_upload/`) must never be committed; `.gitignore` and the commit scanner both block them.

See `docs/research_plan.md` for the research plan, gap analysis and the full list of genomic-surveillance analyses.

## Licence, citation and changelog

The code is **Apache-2.0** (`LICENSE`). The reference data bundled with it is not: each dataset keeps the
licence of the database it came from, and `NOTICE` lists them.

* `genosuv/data/amr/hiv-1/` — The Unlicense (public domain).
* `genosuv/data/amr/sars-cov-2/` — CC BY-SA 4.0. Attribution and share-alike travel with **that data** if
  you redistribute it; this does not place the code under CC BY-SA.
* `genosuv/data/dashboard/ng_admin*.geojson` — CC BY 4.0 (see `BOUNDARIES.md`).

HCV-GLUE and the influenza tables (GPL-3.0) are fetched into a folder you choose, never bundled, so their
terms apply to your copy rather than to this one.

* `CITATION.cff` — how to cite this. The author block still needs a real name and ORCID before release.
* `CHANGELOG.md` — what changed and what each change does or does not let you claim.
* `NOTICE` — the copyright line reads "GenoSuv contributors"; replace it with the legal owner before
  release.

