# Setting up, checking and troubleshooting GenoSuv

Three commands cover a normal setup. Each is safe to repeat: it skips what is already done and changes nothing without asking.

| Command | What it does |
|---|---|
| `genosuv preflight` | Checks this computer and says what is missing and how to fix it. Changes nothing. |
| `genosuv setup` | Shows a plan, asks, then installs what is missing (Java, Nextflow, the tools environment, optional groups) and verifies. |
| `genosuv verify` | Starts every pipeline tool and compares its version with `containers/environment.yml`. |

`preflight` and `setup` accept `--workdir <folder>` (checked for space, speed and write access) and `--mode conda|docker`. `setup` also takes `--dry-run`, `--yes`, `--with-extras`, `--install ID ...`, `--force` and `--no-verify`.

## Exit codes

| Code | Meaning |
|---|---|
| 0 | done / nothing wrong |
| 1 | a step failed |
| 2 | a wrong option |
| 3 | a blocking problem setup cannot fix itself (disk, network, a failed check) |
| 20 | something only a person can do (restart Windows, approve a prompt) |
| 21 | consent needed: re-run with `--yes` |

A killed step (exit 137) is almost always memory. The log of each setup is in `~/.genosuv/logs/`.

## How the tools run

`genosuv runtime status` shows the saved choice and what is installed; `genosuv runtime use <mode>` changes it.

- **conda** (default): tools live in `~/.genosuv/envs/genosuv-tools`. No administrator and no Docker.
- **docker**: needs a running Docker engine. On Windows, Docker Desktop with WSL integration for your distribution.
- **apptainer / singularity**: image files (`.sif`) for clusters, where Docker is not available. `genosuv runtime sif` prints the commands that build them.

## Windows and WSL

`genosuv wsl status` shows the `.wslconfig` limits. `genosuv wsl config --memory 8 --swap 4 --processors 6 --reclaim gradual` writes them (the old file is backed up). They apply after WSL restarts. `genosuv wsl shutdown --yes` restarts WSL, and refuses while analyses are running because it would stop them.

## Running on a cluster

Untested on a real cluster: the generated files follow each scheduler's documented syntax, but run the first submission as a test.

1. `genosuv hpc check` — which scheduler and container engine this machine has (and whether it looks like a login node).
2. `genosuv hpc init mysite --scheduler slurm --queue <partition> --account <project> --sif-dir <shared folder> --module apptainer` — saves a site description (`slurm`, `pbspro`, `sge`, `lsf`).
3. `genosuv runtime sif` — build the `.sif` images once and put them in the shared folder (or set `GENOSUV_SIF_DIR`).
4. `genosuv hpc config mysite` — the Nextflow config that sends tasks to the scheduler.
5. `genosuv hpc script mysite --run <run folder>` — the head job that runs Nextflow under the scheduler, so the run survives a closed laptop.
6. `genosuv hpc submit mysite --run <run folder>` — a dry run; add `--yes` to submit.

Do not run the pipeline on a login node.

## When something fails

`genosuv diagnose <run folder or log>` reads the log and gives the cause and next step (out of memory, disk full, session lock, Docker down, network, Windows line endings, missing tool, scheduler limits, ...). Commands that delete things are shown, never run.

| Command | Use |
|---|---|
| `genosuv fix line-endings [--apply]` | Windows line endings (CRLF) in shell scripts break bash. |
| `genosuv lock [dir] [--clear]` | A stale Nextflow session lock; clear it only when nothing runs in that folder. |
| `genosuv disk` | Free space and what is using it. |
| `genosuv clean [--apply]` | Remove finished runs' intermediate `nfwork` folders (dry run by default; results are kept). |
| `genosuv ops-selftest` | Quick offline checks of the setup, cluster and diagnosis parts. |
| `genosuv support-bundle` | A zip of the checks and recent setup logs, redacted, to send when asking for help. Read it first. It holds no sequence data or sample metadata. |

## More documentation

| Topic | Page |
|---|---|
| Every command, option and exit code (generated from the live parser) | [COMMANDS.md](COMMANDS.md) |
| Sharing policy, release files and the ledger | [SHARING.md](SHARING.md) |
| Run records, drift check and the Python lock file | [REPRODUCIBILITY.md](REPRODUCIBILITY.md) |
| The readiness drill on a synthetic outbreak | [DRILL.md](DRILL.md) |
| Every failure cause `genosuv diagnose` knows (generated) | [TROUBLESHOOTING.md](TROUBLESHOOTING.md) |
| Nanopore read filter and settings | [NANOPORE_USAGE.md](NANOPORE_USAGE.md) |
