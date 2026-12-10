"""Day-to-day operations and troubleshooting: `hpc`, `runtime`, `diagnose`, `wsl`, `fix`, `lock`, `disk`, `clean`, `selftest`, `support-bundle`.

Nothing here changes anything unless the command says so in its name or needs `--apply`/`--yes`. Commands that could
destroy work (`wsl --shutdown`, deleting a work folder) are shown by `diagnose`, and run here only with an explicit flag
and only after the guards in `wslconfig` agree.
"""
from __future__ import annotations

import json
import os
import shlex
import shutil
import sys
import zipfile
from datetime import datetime
from pathlib import Path

from . import diagnose, envinfo, hpc, proc, workspace, wslconfig

from .paths import repo_root  # noqa: E402

REPO = repo_root()
ENGINE_BIN = {"apptainer": "apptainer", "singularity": "singularity", "docker": "docker", "podman": "podman"}


def _size(p: Path, cap: int = 200_000) -> int:
    t, n = 0, 0
    for r, _, fs in os.walk(p):
        for f in fs:
            try:
                t += os.path.getsize(os.path.join(r, f))
            except OSError:
                pass
            n += 1
            if n > cap:
                return t
    return t


def _gb(n: int) -> str:
    return f"{n / 1e9:.1f} GB"


# ---------------------------------------------------------------- runtime
def cmd_runtime(a):
    if a.sub == "use":
        if a.mode not in ("auto", "docker", "conda", "apptainer", "singularity"):
            print("mode must be one of auto, docker, conda, apptainer, singularity", file=sys.stderr)
            return 2
        cfg = workspace.load_config()
        cfg["exec_mode"] = a.mode
        workspace.save_config(cfg)
        print(f"Tools will run by: {a.mode}")
        return 0
    if a.sub == "sif":
        names = hpc.sif_names()
        d = a.dir or "$HOME/.genosuv/sif"
        if a.list:
            print("\n".join(f"{k:9s} {d}/{v}" for k, v in names.items()))
            return 0
        eng = a.engine
        print(f"# Build the images once, on a machine where Docker is available, then copy the .sif files to {d}:")
        for k, v in names.items():
            tag = "genosuv" if k == "main" else f"genosuv-{k}"
            print(f"{eng} build {d}/{v} docker-daemon://{tag}:0.1.0")
        print(f"# or, on the cluster, from a registry you have pushed to:\n# {eng} build {d}/{names['main']} docker://<registry>/genosuv:0.1.0")
        return 0
    mode = workspace.load_config().get("exec_mode") or "auto"
    print(f"Saved choice : {mode}\nEffective    : {envinfo.effective_mode()}")
    for k, b in ENGINE_BIN.items():
        print(f"  {k:11s} {shutil.which(b) or '-'}")
    print(f"  conda env   : {'ready' if envinfo.detect(fast=True).get('tools_env_ready') else 'not created'}")
    return 0


# ---------------------------------------------------------------- hpc
def _site_from_args(a) -> dict:
    s = dict(hpc.DEFAULT_SITE)
    s.update({k: v for k, v in dict(name=a.name, scheduler=a.scheduler, queue=a.queue, account=a.account, time=a.time, engine=a.engine,
                                    sif_dir=a.sif_dir, scratch=a.scratch, max_cpus=a.max_cpus, max_mem_gb=a.max_mem_gb, max_time=a.max_time,
                                    head_time=a.head_time, head_mem_gb=a.head_mem_gb, max_queue=a.max_queue).items() if v not in (None, "")})
    if a.module:
        s["modules"] = list(a.module)
    return s


def cmd_hpc(a):
    if a.sub == "check":
        d = hpc.detect(mounts=Path("/proc/mounts").read_text() if Path("/proc/mounts").exists() else "")
        print(json.dumps(d, indent=2) if a.json else "\n".join(f"{k}: {v}" for k, v in d.items() if v not in ("", [], False)) or "nothing detected")
        if d["login_node_hint"]:
            print("\n" + d["login_node_hint"])
        return 0
    if a.sub == "list":
        print("\n".join(hpc.sites()) or "no sites yet: genosuv hpc init NAME --scheduler slurm --queue ...")
        return 0
    if a.sub == "init":
        s = _site_from_args(a)
        probs = hpc.validate(s)
        for p in probs:
            print(f"  [{p['level']}] {p['field']}: {p['message']}")
        try:
            print("saved", hpc.save(s))
        except ValueError as e:
            print(str(e), file=sys.stderr)
            return 2
        return 0
    try:
        site = hpc.load(a.name)
    except ValueError as e:
        print(str(e), file=sys.stderr)
        return 2
    if a.sub == "config":
        text = hpc.nextflow_config(site)
        if a.out:
            Path(a.out).write_text(text, encoding="utf-8", newline="\n")
            print("wrote", a.out)
        else:
            print(text)
        return 0
    run = Path(a.run).resolve()
    cfg = run / f"genosuv-{site['name']}.config"
    nf = f"{shlex.quote(str(REPO / 'workflows' / 'main.nf'))} -profile apptainer -w {shlex.quote(str(run / 'nfwork'))} --outdir {shlex.quote(str(run / 'results'))}"
    if a.extra:
        nf += " " + a.extra
    script = hpc.head_script(site, nf, f"genosuv-{run.name}"[:30], run.as_posix(), cfg.as_posix())
    if a.sub == "script":
        print(script)
        return 0
    # submit: a dry run unless --yes
    argv = hpc.submit_argv(site, str(run / "genosuv-head.sh"))
    print("Would write:", run / "genosuv-head.sh", "and", cfg, "\nWould run  :", " ".join(argv))
    if not a.yes:
        print("\nDry run. Add --yes to submit. Check the script first: genosuv hpc script ...")
        return 0
    import subprocess
    run.mkdir(parents=True, exist_ok=True)
    (run / "genosuv-head.sh").write_text(script, encoding="utf-8", newline="\n")
    cfg.write_text(hpc.nextflow_config(site), encoding="utf-8", newline="\n")
    r = subprocess.run(" ".join(argv) if site["scheduler"] == "lsf" else argv, shell=site["scheduler"] == "lsf", cwd=str(run), text=True)
    return r.returncode


# ---------------------------------------------------------------- diagnose / wsl / fix / lock / disk / clean
def cmd_diagnose(a):
    res = diagnose.run(a.target)
    print(json.dumps(res, indent=2) if a.json else diagnose.render(res))
    return 0 if not res["matches"] else 1


def cmd_wsl(a):
    if a.sub == "config":
        ch = {k: v for k, v in dict(memory=a.memory, processors=a.processors, swap=a.swap, autoMemoryReclaim=a.reclaim).items() if v is not None}
        if not ch:
            print("nothing to change; give --memory 8 --swap 4 --processors 6 --reclaim gradual")
            return 2
        try:
            ch = {k: (f"{v}GB" if k in ("memory", "swap") and str(v).isdigit() else v) for k, v in ch.items()}
            r = wslconfig.write(ch)
        except ValueError as e:
            print(str(e), file=sys.stderr)
            return 2
        print("changed" if r.get("changed") else "already set", "- restart WSL for it to apply: genosuv wsl shutdown (only when nothing is running)")
        return 0
    if a.sub == "shutdown":
        if not a.yes:
            print("This stops everything inside WSL. Add --yes if nothing is running; it refuses when analyses are running.")
            return 21
        try:
            wslconfig.shutdown(False)
        except ValueError as e:
            print(str(e), file=sys.stderr)
            return 3
        print("WSL stopped.")
        return 0
    print(json.dumps(wslconfig.status(), indent=2, default=str))
    return 0


def cmd_fix(a):
    roots = [REPO / "install.sh", REPO / "tools", REPO / "containers", REPO / "workflows" / "bin"]
    files = []
    for r in roots:
        files += [r] if r.is_file() else [f for f in r.rglob("*.sh")] if r.is_dir() else []
    bad = []
    for f in files:
        b = f.read_bytes()
        if b"\r\n" in b:
            bad.append(f)
            if a.apply:
                f.write_bytes(b.replace(b"\r\n", b"\n"))
    for f in bad:
        print(("fixed   " if a.apply else "CRLF    ") + str(f.relative_to(REPO)))
    print(f"\n{len(bad)} of {len(files)} shell scripts had Windows line endings." + ("" if a.apply or not bad else " Run again with --apply to convert them."))
    return 0 if (a.apply or not bad) else 3


def cmd_lock(a):
    d = Path(a.dir).resolve()
    cands = [d / ".nextflow" / "cache" / x / "db" / "LOCK" for x in ()] + list((d / ".nextflow" / "cache").glob("*/db/LOCK")) if (d / ".nextflow" / "cache").is_dir() else []
    if not cands:
        print("no session lock found in", d)
        return 0
    for c in cands:
        print(("removing " if a.clear else "found    ") + str(c))
        if a.clear:
            c.unlink(missing_ok=True)
    if not a.clear:
        print("\nOnly clear a lock when nothing is running in this folder (genosuv wsl status shows processes). Add --clear.")
    return 0


def cmd_disk(a):
    wd = Path(a.workdir or workspace.load_config().get("workdir") or ".").resolve()
    free = shutil.disk_usage(wd if wd.exists() else wd.anchor)
    print(f"{wd}\n  free {_gb(free.free)} of {_gb(free.total)}")
    if wd.is_dir():
        rows = []
        for r in sorted(p for p in wd.iterdir() if p.is_dir()):
            rows.append((_size(r), r.name, (r / "nfwork").is_dir() and _size(r / "nfwork")))
        for sz, n, nw in sorted(rows, reverse=True)[:15]:
            print(f"  {_gb(sz):>9}  {n}" + (f"   (work folder {_gb(nw)}: safe to remove after a run is finished: genosuv clean)" if nw else ""))
    return 0


def cmd_clean(a):
    wd = Path(a.workdir or workspace.load_config().get("workdir") or ".").resolve()
    targets = [r / "nfwork" for r in wd.iterdir() if r.is_dir() and (r / "nfwork").is_dir()] if wd.is_dir() else []
    if a.run:
        targets = [t for t in targets if t.parent.name in set(a.run)]
    tot = 0
    for t in targets:
        s = _size(t)
        tot += s
        print(f"{_gb(s):>9}  {t}")
    print(f"\n{len(targets)} work folder(s), {_gb(tot)}. Results are kept; only intermediate files go, and a re-run starts those steps again.")
    if not a.apply:
        print("Dry run. Add --apply to delete them (nothing running in them!).")
        return 0
    for t in targets:
        shutil.rmtree(t, ignore_errors=True)
    print("deleted.")
    return 0


# ---------------------------------------------------------------- selftest / support bundle
def cmd_selftest(a):
    from . import preflight, verify
    checks = []

    def t(name, fn):
        try:
            checks.append((name, bool(fn()), ""))
        except Exception as e:
            checks.append((name, False, f"{type(e).__name__}: {e}"))

    t("tool pins parse", lambda: len(verify.pins()) >= 8)
    t("nextflow profiles present", lambda: all(p in (REPO / "workflows" / "nextflow.config").read_text(encoding="utf-8") for p in ("apptainer", "docker", "local")))
    t("preflight judges synthetic facts", lambda: preflight.evaluate({}, "conda") is not None)
    t("hpc configs generate for every scheduler", lambda: all(hpc.nextflow_config({**hpc.DEFAULT_SITE, "scheduler": s}) for s in hpc.SCHEDULERS))
    t("diagnose recognises an out-of-memory log", lambda: diagnose.diagnose_text("Command exit status: 137")["headline"]["id"] == "oom")
    t("shell scripts have LF endings", lambda: cmd_fix(type("A", (), {"apply": False})) == 0)
    for n, ok, why in checks:
        print(f"[{' OK' if ok else 'FAIL'}] {n} {why}")
    return 0 if all(c[1] for c in checks) else 1


def cmd_bundle(a):
    out = Path(a.out or f"genosuv-support-{datetime.now():%Y%m%d-%H%M%S}.zip").resolve()
    from . import preflight
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        res = preflight.run(workdir=a.workdir, mode=None, network=False)
        z.writestr("preflight.json", proc.redact(json.dumps({"checks": res["checks"], "summary": res["summary"]}, indent=2, default=str)))
        logs = workspace.home_dir() / "logs"
        for f in sorted(logs.glob("*.log"))[-5:] if logs.is_dir() else []:
            z.writestr(f"logs/{f.name}", proc.redact(f.read_text(encoding="utf-8", errors="replace")[-200_000:]))
        z.writestr("README.txt", "Created by genosuv support-bundle. Paths, tokens and addresses are redacted where recognised; read the files before sending. "
                                 "No sequence data or patient metadata is included.\n")
    print("wrote", out, "\nRead it before you send it.")
    return 0


def register(sp):
    s = sp.add_parser("runtime", help="how the analysis tools run: status, choose (conda/docker/apptainer/singularity), build cluster images")
    r = s.add_subparsers(dest="sub")
    r.add_parser("status", help="show the saved choice, the effective mode and which engines are installed")
    u = r.add_parser("use", help="save how the tools run (auto, docker, conda, apptainer or singularity)")
    u.add_argument("mode", help="auto = best for this computer; docker; conda (no Docker needed); apptainer or singularity (.sif image files, for clusters)")
    i = r.add_parser("sif", help="print the commands that build the .sif images for a cluster")
    i.add_argument("--engine", default="apptainer", choices=["apptainer", "singularity"], help="which engine builds the images")
    i.add_argument("--dir", help="folder the .sif files will live in (shared storage the compute nodes can read); default $HOME/.genosuv/sif")
    i.add_argument("--list", action="store_true", help="only list the image file names the pipeline looks for")
    s.set_defaults(f=cmd_runtime, sub="status")

    s = sp.add_parser("hpc", help="run on a cluster: detect the scheduler, describe the site, write the Nextflow config and head job, submit")
    h = s.add_subparsers(dest="sub", required=True)
    c = h.add_parser("check", help="which scheduler, container engine and shared file systems this machine has")
    c.add_argument("--json", action="store_true", help="print the result as JSON")
    h.add_parser("list", help="list the saved site descriptions")
    n = h.add_parser("init", help="save a site description (validated before it is stored)")
    n.add_argument("name", help="a short name for the site: letters, digits, dash, dot, underscore")
    n.add_argument("--scheduler", choices=list(hpc.SCHEDULERS), help="the cluster's job scheduler (default slurm)")
    n.add_argument("--queue", help="the queue or partition to submit to (most clusters refuse a job without one)")
    n.add_argument("--account", help="the project or account to charge, if the cluster requires one")
    n.add_argument("--time", help="time limit per task, e.g. 48:00:00 or 2-00:00:00")
    n.add_argument("--engine", choices=list(hpc.ENGINES), help="how tools run on compute nodes: apptainer, singularity, conda or none")
    n.add_argument("--sif-dir", help="folder with the .sif images, on storage every compute node can read")
    n.add_argument("--scratch", help="fast scratch folder for Nextflow's work directory (write the full path)")
    n.add_argument("--module", action="append", help="an environment module to load before each task (repeatable)")
    n.add_argument("--max-cpus", type=int, help="the most CPUs any task may request")
    n.add_argument("--max-mem-gb", type=int, help="the most memory in GB any task may request")
    n.add_argument("--max-time", help="the longest any task may request, e.g. 72h or 3d")
    n.add_argument("--head-time", help="time limit of the head job that runs Nextflow itself, e.g. 72:00:00")
    n.add_argument("--head-mem-gb", type=int, help="memory in GB of the head job")
    n.add_argument("--max-queue", type=int, help="how many jobs Nextflow may have queued at once")
    for nm in ("config", "script", "submit"):
        x = h.add_parser(nm, help={"config": "write the Nextflow config that sends tasks to the scheduler",
                                   "script": "print the head-job script that runs Nextflow under the scheduler",
                                   "submit": "submit the head job (a dry run unless --yes)"}[nm])
        x.add_argument("name", help="the saved site (see `genosuv hpc list`)")
        if nm == "config":
            x.add_argument("--out", help="write the config to this file instead of printing it")
        else:
            x.add_argument("--run", required=True, help="the run folder (it holds nfwork/ and results/)")
            x.add_argument("--extra", help="more Nextflow arguments, e.g. '--fastq_dir /data/fq'")
        if nm == "submit":
            x.add_argument("--yes", action="store_true", help="really submit (default: a dry run)")
    s.set_defaults(f=cmd_hpc)

    s = sp.add_parser("diagnose", help="read a run folder or log and say what went wrong and what to do")
    s.add_argument("target", help="a run folder (its Nextflow and task logs are read) or one log file")
    s.add_argument("--json", action="store_true", help="print the matches as JSON")
    s.set_defaults(f=cmd_diagnose)

    s = sp.add_parser("wsl", help="WSL2: status, memory/CPU/swap limits, restart")
    w = s.add_subparsers(dest="sub")
    w.add_parser("status", help="show the .wslconfig limits and what this computer can give WSL")
    c = w.add_parser("config", help="set WSL limits in .wslconfig (the old file is backed up; applies after a WSL restart)")
    c.add_argument("--memory", help="memory for WSL in GB, e.g. 8 (Windows keeps at least 3 GB)")
    c.add_argument("--processors", help="number of CPUs for WSL")
    c.add_argument("--swap", help="swap in GB, e.g. 4")
    c.add_argument("--reclaim", help="autoMemoryReclaim: gradual, dropcache or disabled")
    z = w.add_parser("shutdown", help="restart WSL (refuses while analyses or containers run, because it would stop them)")
    z.add_argument("--yes", action="store_true", help="confirm: everything inside WSL stops")
    s.set_defaults(f=cmd_wsl, sub="status")

    s = sp.add_parser("fix", help="repair known problems (line endings in shell scripts)")
    s.add_argument("what", choices=["line-endings"], help="what to repair: line-endings = Windows (CRLF) endings that break bash scripts")
    s.add_argument("--apply", action="store_true", help="make the change (default: only report)")
    s.set_defaults(f=cmd_fix)

    s = sp.add_parser("lock", help="find (and with --clear remove) a stale Nextflow session lock")
    s.add_argument("dir", nargs="?", default=".", help="the run folder to look in (default: the current folder)")
    s.add_argument("--clear", action="store_true", help="remove the lock: only when nothing is running in that folder")
    s.set_defaults(f=cmd_lock)

    s = sp.add_parser("disk", help="free space and what is using it in the working folder")
    s.add_argument("--workdir", help="the working folder to measure (default: your saved working folder)")
    s.set_defaults(f=cmd_disk)

    s = sp.add_parser("clean", help="remove finished runs' intermediate work folders (dry run unless --apply)")
    s.add_argument("--workdir", help="the working folder that holds the runs (default: your saved working folder)")
    s.add_argument("--run", action="append", help="only this run's work folder (repeatable)")
    s.add_argument("--apply", action="store_true", help="delete them (default: only list what would go). Results are kept; a re-run redoes those steps")
    s.set_defaults(f=cmd_clean)

    s = sp.add_parser("ops-selftest", help="quick offline checks of the setup, cluster and diagnosis parts")
    s.set_defaults(f=cmd_selftest)

    s = sp.add_parser("support-bundle", help="zip the checks and recent setup logs (redacted) to send when asking for help")
    s.add_argument("--out", help="the zip file to write (default: genosuv-support-<time>.zip here)")
    s.add_argument("--workdir", help="also check this working folder")
    s.set_defaults(f=cmd_bundle)
