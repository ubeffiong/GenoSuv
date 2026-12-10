"""Turn a failed run's log into a cause and a next step.

A rule is a regex over the log text, a plain-language cause, what to do, and (optionally) a command. Commands that
change or delete anything are marked `destructive` and are only ever shown, never run. The rules are data, so a new
failure seen in the field is one more row plus one test. Order matters: the first matching rule is the headline,
all matches are listed.
"""
from __future__ import annotations

import re
from pathlib import Path

# (id, regex, cause, fix, command, destructive)
RULES = [
    ("oom", r"exit status:? 137|\bkilled\b.*memory|out of memory|oom-kill|java\.lang\.OutOfMemoryError|cannot allocate memory",
     "A process was killed for lack of memory (Windows/WSL, Docker or the scheduler ended it).",
     "Give it more memory: raise the WSL limit (genosuv wsl config --memory 10), lower `max_cpus` so fewer tasks run at once, or close other programs. Then resume.", "genosuv wsl status", False),
    ("disk_full", r"no space left on device|disk quota exceeded|errno 28|not enough space",
     "The disk is full (Nextflow's work folder, the WSL virtual disk or a quota).",
     "Free space, or move the work folder to a bigger drive (setting `nf_workdir` = run). `genosuv disk` shows what is using it.", "genosuv disk", False),
    ("lock", r"unable to acquire lock on session|\.nextflow/cache.*lock|lock file",
     "Another Nextflow run holds this folder's session lock (a run still going, or one that was killed).",
     "Check nothing is running in this folder, then remove only the lock with `genosuv lock --clear`.", "genosuv lock", False),
    ("docker_down", r"cannot connect to the docker daemon|docker: error during connect|is the docker daemon running|docker\.sock",
     "Docker is not reachable.", "Start Docker Desktop and enable WSL integration, or switch to conda (genosuv runtime use conda).", "genosuv runtime status", False),
    ("image_missing", r"unable to find image|pull access denied|manifest unknown|image .* not found|no such image",
     "The container image is not on this computer.", "Build or pull it: `genosuv install --install image`, or use conda mode.", "genosuv setup --install image", False),
    ("sif_missing", r"failed to (?:open|retrieve).*\.sif|\.sif.*(?:no such file|not found)|unable to (?:open|find).*\.sif",
     "A Singularity/Apptainer image (.sif) was not found.", "Set GENOSUV_SIF_DIR to the folder that holds them, or build them: `genosuv runtime sif`.", "genosuv runtime sif --list", False),
    ("network", r"could not resolve host|temporary failure in name resolution|connection (?:timed out|refused|reset)|unable to access .*https?://|ssl.*(?:error|certificate)|network is unreachable",
     "A download failed: no internet, a proxy or a firewall.", "Run `genosuv preflight` to see which service is unreachable. Behind a proxy set HTTPS_PROXY. Resume after it is fixed.", "genosuv preflight --only network", False),
    ("crlf", r"\r: command not found|syntax error near unexpected token|\$'\\r'|bad interpreter.*\r|/usr/bin/env: .bash\r",
     "A shell script has Windows line endings (CRLF), which bash cannot read.", "Convert them: `genosuv fix line-endings`.", "genosuv fix line-endings", False),
    ("java_old", r"requires java\s*(?:11|17|1[0-9])|unsupported class file major version|java version .* is not supported|nextflow requires.*java",
     "Java is too old for this Nextflow.", "Install Java 17 or newer: `genosuv setup --install nextflow`.", "genosuv setup --install nextflow", False),
    ("cmd_not_found", r"command not found|no such file or directory.*\b(?:fastp|minimap2|samtools|bcftools|mafft|iqtree2?|kraken2|treetime|nextclade|hyphy|mosdepth|multiqc)\b|\b(?:fastp|minimap2|samtools|bcftools|mafft|iqtree2?|kraken2|treetime|nextclade|hyphy|mosdepth|multiqc): (?:command )?not found",
     "A tool is not on the PATH of the process.", "Check the environment: `genosuv verify`. In conda mode rebuild it: `genosuv setup --install tools_env`.", "genosuv verify", False),
    ("perm", r"permission denied|operation not permitted|read-only file system",
     "A file or folder cannot be written (permissions, a read-only mount, a cloud-sync folder).", "Use a work folder you own on a normal local disk (not OneDrive/Dropbox, not a read-only mount).", "genosuv preflight --only workdir", False),
    ("path_long", r"file name too long|path.*too long|filename too long",
     "A path is too long.", "Use a shorter run folder name, or enable Windows long paths (preflight shows how).", "genosuv preflight --only longpaths", False),
    ("scheduler_limit", r"slurmstepd: error: .*(?:exceeded|due to time limit)|job \d+ .*time limit|cancelled due to time limit|\bwalltime\b.*exceeded|killed by .*pbs",
     "The scheduler stopped a job for exceeding its time or memory request.", "Raise the limits in the site (genosuv hpc init --time/--max-mem-gb), regenerate the config and resume.", "genosuv hpc config", False),
    ("stale_cache", r"missing cache|cache.*corrupt|unable to resume|cannot resume|session .* not found",
     "The resume cache is damaged or does not match this folder.", "Start fresh in this folder (the old work is kept until you delete it). Deleting the cache is destructive, so it is only shown: rm -rf .nextflow work", "rm -rf .nextflow work", True),
    ("bad_input", r"fastq.*not found|no files? match|no fastq|samplesheet.*(?:missing|invalid|error)|duplicate sample",
     "The input files or sample sheet do not match what was asked for.", "Open the run's Check step: it lists each problem with the line.", "genosuv doctor", False),
    ("wsl_vm", r"wsl.*(?:0x80070|e_fail|catastrophic)|the virtual machine or container.*(?:exited|not running)|vmmem",
     "WSL itself stopped (memory pressure, a crash).", "Restart WSL when nothing is running (it ends everything inside it): wsl --shutdown. Only shown, never run for you.", "wsl --shutdown", True),
]
COMPILED = [(i, re.compile(rx, re.I), cause, fix, cmd, d) for i, rx, cause, fix, cmd, d in RULES]


def diagnose_text(text: str) -> dict:
    """Matches in rule order. `headline` is the first. Pure."""
    found = []
    for i, rx, cause, fix, cmd, d in COMPILED:
        m = rx.search(text or "")
        if m:
            start = max(0, text.rfind("\n", 0, m.start()) + 1)
            end = text.find("\n", m.end())
            found.append({"id": i, "cause": cause, "fix": fix, "command": cmd, "destructive": d,
                          "evidence": text[start:end if end != -1 else None].strip()[:240]})
    return {"matches": found, "headline": found[0] if found else None}


def candidate_logs(path: Path) -> list:
    """Files worth reading for a run folder, newest first: Nextflow's own log, task stderr, setup logs."""
    p = Path(path)
    if p.is_file():
        return [p]
    pats = [".nextflow.log", "nextflow.log", "pipeline_info/*.log", "*.log", "hpc-logs/*"]
    out = []
    for g in pats:
        out += [f for f in p.glob(g) if f.is_file()]
    return sorted(set(out), key=lambda f: f.stat().st_mtime, reverse=True)[:6]


def tail(path: Path, limit: int = 400_000) -> str:
    with open(path, "rb") as f:
        f.seek(0, 2)
        n = f.tell()
        f.seek(max(0, n - limit))
        return f.read().decode("utf-8", errors="replace")


def run(target: str) -> dict:
    files = candidate_logs(Path(target))
    if not files:
        return {"files": [], "matches": [], "headline": None}
    seen, matches = set(), []
    for f in files:
        for m in diagnose_text(tail(f))["matches"]:
            if m["id"] not in seen:
                seen.add(m["id"])
                matches.append({**m, "file": f.name})
    return {"files": [f.name for f in files], "matches": matches, "headline": matches[0] if matches else None}


def render(res: dict) -> str:
    if not res["files"]:
        return "No log found there. Give the run folder or a log file."
    if not res["matches"]:
        return f"Read {', '.join(res['files'])}: no known failure pattern. Send `genosuv support-bundle` to whoever helps you."
    L = [f"Read: {', '.join(res['files'])}", ""]
    for n, m in enumerate(res["matches"], 1):
        L += [f"{n}. {m['cause']}  [{m['id']}]", f"   Do: {m['fix']}"]
        if m["command"]:
            L.append(f"   {'Shown, not run' if m['destructive'] else 'Run'}: {m['command']}")
        L.append(f"   Seen in {m['file']}: {m['evidence']}")
    return "\n".join(L)
