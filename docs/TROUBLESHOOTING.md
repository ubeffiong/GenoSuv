# Troubleshooting

`genosuv diagnose <run folder or log>` reads the newest logs and names the cause and next step. This page lists every cause it knows, in the order it checks them. It is generated from the rules in `genosuv/diagnose.py` by `tools/gen_troubleshooting.py`; a test fails when it is out of date. Run `genosuv support-bundle` to collect redacted logs when asking for help.

### `oom`

**What it means:** A process was killed for lack of memory (Windows/WSL, Docker or the scheduler ended it).

**What to do:** Give it more memory: raise the WSL limit (genosuv wsl config --memory 10), lower `max_cpus` so fewer tasks run at once, or close other programs. Then resume.

**Command:** `genosuv wsl status`

### `disk_full`

**What it means:** The disk is full (Nextflow's work folder, the WSL virtual disk or a quota).

**What to do:** Free space, or move the work folder to a bigger drive (setting `nf_workdir` = run). `genosuv disk` shows what is using it.

**Command:** `genosuv disk`

### `lock`

**What it means:** Another Nextflow run holds this folder's session lock (a run still going, or one that was killed).

**What to do:** Check nothing is running in this folder, then remove only the lock with `genosuv lock --clear`.

**Command:** `genosuv lock`

### `docker_down`

**What it means:** Docker is not reachable.

**What to do:** Start Docker Desktop and enable WSL integration, or switch to conda (genosuv runtime use conda).

**Command:** `genosuv runtime status`

### `image_missing`

**What it means:** The container image is not on this computer.

**What to do:** Build or pull it: `genosuv install --install image`, or use conda mode.

**Command:** `genosuv setup --install image`

### `sif_missing`

**What it means:** A Singularity/Apptainer image (.sif) was not found.

**What to do:** Set GENOSUV_SIF_DIR to the folder that holds them, or build them: `genosuv runtime sif`.

**Command:** `genosuv runtime sif --list`

### `network`

**What it means:** A download failed: no internet, a proxy or a firewall.

**What to do:** Run `genosuv preflight` to see which service is unreachable. Behind a proxy set HTTPS_PROXY. Resume after it is fixed.

**Command:** `genosuv preflight --only network`

### `crlf`

**What it means:** A shell script has Windows line endings (CRLF), which bash cannot read.

**What to do:** Convert them: `genosuv fix line-endings`.

**Command:** `genosuv fix line-endings`

### `java_old`

**What it means:** Java is too old for this Nextflow.

**What to do:** Install Java 17 or newer: `genosuv setup --install nextflow`.

**Command:** `genosuv setup --install nextflow`

### `cmd_not_found`

**What it means:** A tool is not on the PATH of the process.

**What to do:** Check the environment: `genosuv verify`. In conda mode rebuild it: `genosuv setup --install tools_env`.

**Command:** `genosuv verify`

### `perm`

**What it means:** A file or folder cannot be written (permissions, a read-only mount, a cloud-sync folder).

**What to do:** Use a work folder you own on a normal local disk (not OneDrive/Dropbox, not a read-only mount).

**Command:** `genosuv preflight --only workdir`

### `path_long`

**What it means:** A path is too long.

**What to do:** Use a shorter run folder name, or enable Windows long paths (preflight shows how).

**Command:** `genosuv preflight --only longpaths`

### `scheduler_limit`

**What it means:** The scheduler stopped a job for exceeding its time or memory request.

**What to do:** Raise the limits in the site (genosuv hpc init --time/--max-mem-gb), regenerate the config and resume.

**Command:** `genosuv hpc config`

### `stale_cache`

**What it means:** The resume cache is damaged or does not match this folder.

**What to do:** Start fresh in this folder (the old work is kept until you delete it). Deleting the cache is destructive, so it is only shown: rm -rf .nextflow work

**Command:** `rm -rf .nextflow work` (shown, never run for you)

### `bad_input`

**What it means:** The input files or sample sheet do not match what was asked for.

**What to do:** Open the run's Check step: it lists each problem with the line.

**Command:** `genosuv doctor`

### `wsl_vm`

**What it means:** WSL itself stopped (memory pressure, a crash).

**What to do:** Restart WSL when nothing is running (it ends everything inside it): wsl --shutdown. Only shown, never run for you.

**Command:** `wsl --shutdown` (shown, never run for you)
