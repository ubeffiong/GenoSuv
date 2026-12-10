"""Running GenoSuv's pipeline on a shared cluster (Slurm, PBS Pro, SGE, LSF) with Apptainer/Singularity.

A cluster is not a laptop: there is no Docker daemon, no administrator rights, a login node you must not run
jobs on, a scheduler that wants a queue and a time limit, and a shared file system that is fast for big files
and slow for many small ones. This module turns a small *site description* into the three things needed:

    * a Nextflow config that sends every task to the scheduler (executor, queue, account, limits, modules,
      container engine, scratch work directory);
    * a head-job script that runs Nextflow itself under the scheduler, so the run survives a closed laptop;
    * a list of problems with the description, before anything is submitted.

Everything here is pure text generation and validation, so it is tested without a cluster. Nothing is
submitted unless `genosuv hpc submit --yes` is used. What is NOT verified: no cluster was available while this
was written, so the generated files follow each scheduler's documented syntax but have not been run on a real
Slurm/PBS/SGE/LSF system. Treat the first submission as a test: `hpc submit` defaults to a dry run.
"""
from __future__ import annotations

import json
import os
import re
import shlex
import shutil
from pathlib import Path

from . import workspace

SCHEDULERS = {
    "slurm":  {"label": "Slurm", "submit": "sbatch", "executor": "slurm", "probe": "sbatch"},
    "pbspro": {"label": "PBS Pro / OpenPBS", "submit": "qsub", "executor": "pbspro", "probe": "qsub"},
    "sge":    {"label": "Sun/Univa Grid Engine", "submit": "qsub", "executor": "sge", "probe": "qconf"},
    "lsf":    {"label": "IBM LSF", "submit": "bsub", "executor": "lsf", "probe": "bsub"},
    "local":  {"label": "No scheduler (this machine only)", "submit": "", "executor": "local", "probe": ""},
}
ENGINES = ("apptainer", "singularity", "conda", "none")
SHARED_FS = ("nfs", "nfs4", "lustre", "gpfs", "beegfs", "panfs", "cephfs", "wekafs", "ceph", "fuse.glusterfs")
FIELDS = ("name", "scheduler", "queue", "account", "time", "cpus", "mem_gb", "engine", "sif_dir", "scratch", "modules",
          "extra_options", "max_queue", "submit_rate", "max_cpus", "max_mem_gb", "max_time", "head_time", "head_mem_gb")
DEFAULT_SITE = {"name": "cluster", "scheduler": "slurm", "queue": "", "account": "", "time": "48:00:00", "cpus": 2, "mem_gb": 8,
                "engine": "apptainer", "sif_dir": "", "scratch": "", "modules": [], "extra_options": "", "max_queue": 50, "submit_rate": "5 / 10 sec",
                "max_cpus": 32, "max_mem_gb": 256, "max_time": "72h", "head_time": "72:00:00", "head_mem_gb": 8}
_SAFE = re.compile(r"^[A-Za-z0-9_.:/@%+=,\- ]*$")                   # what may be written into a scheduler directive
_TIME = re.compile(r"^(\d+-)?\d{1,3}:\d{2}(:\d{2})?$")


def sites_dir() -> Path:
    d = workspace.home_dir() / "hpc"
    d.mkdir(exist_ok=True)
    return d


def detect(which=shutil.which, environ=None, mounts: str = "") -> dict:
    """What this login/compute environment offers. Pure given its inputs (tests pass fakes)."""
    environ = os.environ if environ is None else environ
    found = {k: bool(which(v["probe"])) for k, v in SCHEDULERS.items() if v["probe"]}
    inside = next((k for k, var in (("slurm", "SLURM_JOB_ID"), ("pbspro", "PBS_JOBID"), ("sge", "SGE_ROOT"), ("lsf", "LSB_JOBID")) if environ.get(var)), "")
    fs = sorted({m.split()[2] for m in mounts.splitlines() if len(m.split()) > 2 and m.split()[2] in SHARED_FS})
    return {"schedulers": [k for k, v in found.items() if v],
            "inside_job": inside,
            "apptainer": bool(which("apptainer")), "singularity": bool(which("singularity")),
            "module_system": bool(environ.get("MODULESHOME") or which("module")),
            "shared_filesystems": fs, "nextflow": bool(which("nextflow")), "java": bool(which("java")),
            "login_node_hint": "this looks like a login node: do not run the pipeline here, submit it" if (found and not inside) else ""}


def validate(site: dict) -> list:
    """Problems with a site description, each {field, level, message}. An empty list means it can be used."""
    out = []

    def bad(field, msg, level="error"):
        out.append({"field": field, "level": level, "message": msg})

    s = {**DEFAULT_SITE, **(site or {})}
    if s["scheduler"] not in SCHEDULERS:
        bad("scheduler", f"unknown scheduler '{s['scheduler']}' (use one of: {', '.join(SCHEDULERS)})")
    if s["engine"] not in ENGINES:
        bad("engine", f"unknown container engine '{s['engine']}' (use one of: {', '.join(ENGINES)})")
    if s["scheduler"] != "local":
        if not s.get("queue"):
            bad("queue", "no queue/partition named: most clusters refuse a job without one (ask your cluster's documentation)", "warn")
        if not _TIME.match(str(s["time"])):
            bad("time", f"'{s['time']}' is not a time limit like 48:00:00 or 2-00:00:00")
        if not _TIME.match(str(s["head_time"])):
            bad("head_time", f"'{s['head_time']}' is not a time limit like 72:00:00")
    for k in ("cpus", "mem_gb", "max_cpus", "max_mem_gb", "head_mem_gb", "max_queue"):
        try:
            if int(s[k]) < 1:
                raise ValueError
        except (TypeError, ValueError):
            bad(k, f"{k} must be a whole number of 1 or more")
    for k in ("queue", "account", "extra_options", "scratch", "sif_dir", "submit_rate"):
        if s.get(k) and not _SAFE.match(str(s[k])):
            bad(k, f"{k} has characters that are not allowed in a scheduler directive (letters, digits and _ . : / @ % + = , - space only)")
    for m in s.get("modules") or []:
        if not re.fullmatch(r"[A-Za-z0-9_.+/\-]+", str(m)):
            bad("modules", f"module name '{m}' has unexpected characters")
    if s["engine"] in ("apptainer", "singularity") and not s.get("sif_dir"):
        bad("sif_dir", "no folder for the container images (.sif): set one on shared storage that compute nodes can read", "warn")
    if s.get("scratch") and str(s["scratch"]).startswith(("~", "$")):
        bad("scratch", "write the scratch path out in full (no ~ or $VAR): the scheduler may not expand it", "warn")
    if s["scheduler"] != "local" and s["engine"] == "none":
        bad("engine", "engine 'none' needs every tool on the compute nodes' PATH (module load ...); containers or conda are more reliable", "warn")
    return out


def load(name: str) -> dict:
    p = sites_dir() / f"{name}.json"
    if not re.fullmatch(r"[A-Za-z0-9_.\-]+", name or ""):
        raise ValueError("a site name is letters, digits, dash, dot and underscore")
    if not p.is_file():
        raise ValueError(f"no site called '{name}' (create one with: genosuv hpc init {name})")
    return {**DEFAULT_SITE, **json.loads(p.read_text(encoding="utf-8"))}


def save(site: dict) -> Path:
    s = {k: site.get(k, DEFAULT_SITE.get(k)) for k in FIELDS}
    if not re.fullmatch(r"[A-Za-z0-9_.\-]+", str(s["name"])):
        raise ValueError("a site name is letters, digits, dash, dot and underscore")
    errs = [p for p in validate(s) if p["level"] == "error"]
    if errs:
        raise ValueError("; ".join(f"{p['field']}: {p['message']}" for p in errs))
    p = sites_dir() / f"{s['name']}.json"
    p.write_text(json.dumps(s, indent=2), encoding="utf-8")
    return p


def sites() -> list:
    return sorted(p.stem for p in sites_dir().glob("*.json"))


def _duration(v) -> str:
    """72h / 3d / 90m / 72 -> Nextflow duration literal (72.h, 3.d, 90.min)."""
    m = re.fullmatch(r"(\d+)\s*(h|d|m|min|s)?", str(v).strip())
    if not m:
        return "72.h"
    return f"{m.group(1)}.{ {'m': 'min'}.get(m.group(2) or 'h', m.group(2) or 'h') }"


def _gb(n) -> str:
    return f"{int(n)} GB"


def nextflow_config(site: dict) -> str:
    """The `-c` file that sends tasks to the scheduler. Generated, never hand-merged: regenerate after changing the site."""
    s = {**DEFAULT_SITE, **site}
    sch = SCHEDULERS[s["scheduler"]]
    L = [f"// Generated by `genosuv hpc config` for site '{s['name']}' - regenerate rather than editing.", "process {", f"    executor = '{sch['executor']}'"]
    if s.get("queue") and s["scheduler"] != "local":
        L.append(f"    queue = '{s['queue']}'")
    opts = []
    if s["scheduler"] == "slurm" and s.get("account"):
        opts.append(f"--account={s['account']}")
    elif s["scheduler"] in ("pbspro", "sge") and s.get("account"):
        opts.append(f"-A {s['account']}" if s["scheduler"] == "pbspro" else f"-P {s['account']}")
    elif s["scheduler"] == "lsf" and s.get("account"):
        opts.append(f"-P {s['account']}")
    if s.get("extra_options"):
        opts.append(s["extra_options"])
    if opts:
        L.append(f"    clusterOptions = '{' '.join(opts)}'")
    mods = [m for m in (s.get("modules") or [])]
    if mods:
        L.append("    beforeScript = 'module load " + " ".join(mods) + "'")
    L.append(f"    resourceLimits = [cpus: {int(s['max_cpus'])}, memory: {int(s['max_mem_gb'])}.GB, time: {_duration(s['max_time'])}]")
    L.append("}")
    L += ["executor {", f"    queueSize = {int(s['max_queue'])}", f"    submitRateLimit = '{s['submit_rate']}'", "    pollInterval = '30 sec'", "    queueStatInterval = '1 min'", "}"]
    if s["engine"] in ("apptainer", "singularity"):
        eng = s["engine"]
        cache = s.get("sif_dir") or "${System.getenv('HOME')}/.genosuv/sif"
        L += [f"{eng} {{", "    enabled = true", "    autoMounts = true", f"    cacheDir = '{cache}'", "}"]
        d = s.get("sif_dir") or ""
        L += ["params {", f"    sif_dir = '{d}'", "}"]
    elif s["engine"] == "conda":
        L += ["conda { enabled = true }"]
    if s.get("scratch"):
        L += [f"workDir = '{s['scratch'].rstrip('/')}/genosuv-work'"]
    return "\n".join(L) + "\n"


def _directives(s: dict, name: str, log_dir: str) -> list:
    t, c, m = s["head_time"], 2, int(s["head_mem_gb"])
    sch = s["scheduler"]
    q, a = s.get("queue", ""), s.get("account", "")
    if sch == "slurm":
        d = [f"#SBATCH --job-name={name}", f"#SBATCH --time={t}", f"#SBATCH --cpus-per-task={c}", f"#SBATCH --mem={m}G",
             f"#SBATCH --output={log_dir}/%x-%j.out", f"#SBATCH --error={log_dir}/%x-%j.err"]
        d += [f"#SBATCH --partition={q}"] if q else []
        d += [f"#SBATCH --account={a}"] if a else []
    elif sch == "pbspro":
        d = [f"#PBS -N {name}", f"#PBS -l walltime={t}", f"#PBS -l select=1:ncpus={c}:mem={m}gb", f"#PBS -o {log_dir}/{name}.out", f"#PBS -e {log_dir}/{name}.err"]
        d += [f"#PBS -q {q}"] if q else []
        d += [f"#PBS -A {a}"] if a else []
    elif sch == "sge":
        d = [f"#$ -N {name}", f"#$ -l h_rt={t}", f"#$ -pe smp {c}", f"#$ -l h_vmem={m}G", f"#$ -o {log_dir}/{name}.out", f"#$ -e {log_dir}/{name}.err", "#$ -cwd"]
        d += [f"#$ -q {q}"] if q else []
        d += [f"#$ -P {a}"] if a else []
    elif sch == "lsf":
        hh = t.split(":")
        d = [f"#BSUB -J {name}", f"#BSUB -W {hh[0]}:{hh[1]}" if "-" not in hh[0] else f"#BSUB -W {int(hh[0].split('-')[0]) * 24 + int(hh[0].split('-')[1])}:{hh[1]}",
             f"#BSUB -n {c}", f"#BSUB -R rusage[mem={m * 1024}]", f"#BSUB -o {log_dir}/{name}.out", f"#BSUB -e {log_dir}/{name}.err"]
        d += [f"#BSUB -q {q}"] if q else []
        d += [f"#BSUB -P {a}"] if a else []
    else:
        d = []
    return d


def head_script(site: dict, nf_args: str, name: str, workdir: str, config_path: str, nextflow: str = "nextflow") -> str:
    """The job that runs Nextflow under the scheduler. `nf_args` is the part after `nextflow run`, already shell-quoted."""
    s = {**DEFAULT_SITE, **site}
    log_dir = f"{workdir.rstrip('/')}/hpc-logs"
    lines = ["#!/usr/bin/env bash", *_directives(s, name, log_dir),
             "set -uo pipefail", f"mkdir -p {shlex.quote(log_dir)}", f"cd {shlex.quote(workdir)}"]
    for m in s.get("modules") or []:
        lines.append(f"module load {m}")
    lines += ['export NXF_OPTS="${NXF_OPTS:--Xms512m -Xmx' + str(max(1, int(s["head_mem_gb"]) - 2)) + 'g}"',
              "export NXF_ANSI_LOG=false",
              f'echo "genosuv hpc: head job started on $(hostname) at $(date -Is)"',
              f"{shlex.quote(nextflow)} run {nf_args} -c {shlex.quote(config_path)} -resume",
              "rc=$?", 'echo "genosuv hpc: finished with exit code $rc at $(date -Is)"', "exit $rc"]
    return "\n".join(lines) + "\n"


def submit_argv(site: dict, script_path: str) -> list:
    sub = SCHEDULERS[site["scheduler"]]["submit"]
    if not sub:
        return ["bash", script_path]
    return [sub, "<", script_path] if site["scheduler"] == "lsf" else [sub, script_path]


def sif_names(version: str = "0.1.0") -> dict:
    """The image files the apptainer/singularity profile looks for in sif_dir."""
    return {"main": f"genosuv_{version}.sif", "phylodyn": f"genosuv-phylodyn_{version}.sif", "denovo": f"genosuv-denovo_{version}.sif",
            "epitope": f"genosuv-epitope_{version}.sif", "quarto": f"genosuv-quarto_{version}.sif"}
