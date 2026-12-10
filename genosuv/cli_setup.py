"""`genosuv preflight`, `genosuv setup` and `genosuv verify`: check this computer, install what is missing, prove it works.

    genosuv preflight [--workdir F:\\GenoSuvData] [--json] [--no-network] [--mode conda|docker]
    genosuv setup [--install ID ...] [--with-extras] [--yes] [--dry-run] [--mode conda]
    genosuv verify

`setup` is what install.sh and install.ps1 call after the program itself is installed. It checks first, shows the
plan, asks (or takes --yes), runs each step with a heartbeat and a log, retries a download that failed for a network
reason, and ends by verifying every tool starts.

Exit codes: 0 done, 1 a step failed, 2 a wrong option, 3 a blocking problem setup cannot fix (disk, network, ...),
20 something only a person can do (restart Windows, approve a prompt), 21 consent needed (re-run with --yes).
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import threading
import time
from datetime import datetime
from pathlib import Path

from . import envinfo, installer, preflight, proc, verify, workspace

NETWORK_FAIL = re.compile(r"could not resolve|temporary failure|timed out|timeout|connection (reset|refused|closed)|curl: \((6|7|18|28|35|52|55|56)\)|"
                          r"http(?: error)? 5\d\d|ssl|unexpected eof|rpc error|network is unreachable|failed to download", re.I)
RETRY_ITEMS = {"nextflow", "tools_env", "extras_phylodyn", "extras_denovo", "extras_epitope", "extras_quarto", "image"}
EXPLAIN = {124: "it timed out", 126: "it could not be started (permission)", 127: "a program it needs was not found", 130: "it was interrupted",
           137: "it was killed, most likely out of memory (Windows or WSL ended it): give WSL more memory, close programs and run it again",
           139: "it crashed", 143: "it was terminated", 6: "a folder or disk problem", 20: "it needs you to do something by hand"}


def explain_exit(rc: int) -> str:
    return EXPLAIN.get(rc, f"it exited with code {rc}")


def _log_path() -> Path:
    d = workspace.home_dir() / "logs"
    d.mkdir(exist_ok=True)
    return d / f"setup-{datetime.now().strftime('%Y%m%d-%H%M%S')}.log"


def _run_step(step: dict, log, heartbeat: int = 30) -> tuple:
    """Run one installer step, streaming its output to the screen and the log. Returns (exit code, tail of output)."""
    argv = [str(a) for a in step["argv"]]
    log(f"$ {' '.join(argv)[:300]}")
    p = subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=proc.env(), creationflags=proc.NO_WINDOW if os.name == "nt" else 0)
    tail, last = [], [time.time()]
    t0 = time.time()

    def pump():
        for raw in iter(p.stdout.readline, b""):
            line = raw.decode("utf-8", errors="replace").replace("\x00", "").rstrip()
            last[0] = time.time()
            tail.append(line)
            del tail[:-60]
            log("    " + proc.redact(line))

    th = threading.Thread(target=pump, daemon=True)
    th.start()
    while th.is_alive():
        th.join(timeout=heartbeat)
        if th.is_alive() and time.time() - last[0] >= heartbeat:
            log(f"    ... still working ({int(time.time() - t0)} s, quiet for {int(time.time() - last[0])} s; large downloads and the conda solve are silent)")
    p.wait()
    return p.returncode, "\n".join(tail)


def cmd_preflight(a):
    res = preflight.run(workdir=a.workdir, mode=a.mode, network=not a.no_network)
    checks = res["checks"]
    if a.only:
        checks = [c for c in checks if c["id"] in set(a.only)]
    if a.json:
        print(json.dumps({"checks": checks, "summary": res["summary"]}, indent=2, default=str))
    else:
        print(preflight.render(checks, a.quiet_ok))
    bad = [c for c in checks if c["level"] == "fail" or (a.strict and c["level"] == "warn")]
    return 3 if bad else 0


def _select(a, mode: str, st: list) -> list:
    if a.install:
        return list(a.install)
    sel = [i["id"] for i in st if i["group"] == "required" and not i["ok"]]
    if mode == "conda":
        sel = [i for i in sel if i not in ("docker", "image")]
        if "tools_env" not in sel and not next(i for i in st if i["id"] == "tools_env")["ok"]:
            sel.append("tools_env")
    if a.with_extras:
        sel += [i["id"] for i in st if i["id"].startswith("extras_") and not i["ok"]]
    return sel


def cmd_setup(a):
    logf = _log_path()
    fh = open(logf, "a", encoding="utf-8")

    def log(msg=""):
        try:
            print(msg, flush=True)
        except UnicodeEncodeError:   # a console that cannot show a character (e.g. cp1252) must not stop the install
            enc = getattr(sys.stdout, "encoding", None) or "ascii"
            print(msg.encode(enc, "replace").decode(enc, "replace"), flush=True)
        fh.write(msg + "\n")
        fh.flush()

    mode = a.mode or workspace.load_config().get("exec_mode") or "conda"
    log(f"GenoSuv setup  ({datetime.now():%Y-%m-%d %H:%M})  log: {logf}")
    log(f"Tools will run by: {mode} (change with --mode docker|conda)\n")
    res = preflight.run(workdir=a.workdir, mode=mode, network=not a.skip_network)
    log(preflight.render(res["checks"], quiet_ok=True))
    stoppers = [c for c in res["checks"] if c["level"] == "fail" and not c["item"]]
    if stoppers and not a.force:
        log("\nSetup cannot continue until these are fixed (they are not something setup can install):")
        for c in stoppers:
            log(f"  - {c['label']}: {c['fix'] or c['detail']}")
        log("Fix them and run again, or add --force to try anyway.")
        return 3
    st = installer.status()
    try:
        selected = _select(a, mode, st)
        plan = installer.plan(selected, st)
    except ValueError as e:
        print(str(e), file=sys.stderr)
        return 2
    log("\nPlan:")
    if not selected:
        log("  nothing to install: everything required is already in place.")
    for s in plan["steps"]:
        log(f"  * {s['title']}")
    for s in plan["skipped"]:
        log(f"  - skipped {s['id']}: {s['reason']}")
    if a.dry_run:
        log("\nDry run: nothing was changed.")
        return 0
    if plan["steps"] and not a.yes:
        if sys.stdin.isatty():
            try:
                answer = input("\nRun these steps now? [y/N] ").strip().lower()
            except EOFError:
                answer = ""
            if answer not in ("y", "yes"):
                log("Stopped; nothing was changed.")
                return 21
        else:
            log("\nNo consent given. Re-run with --yes to run these steps.")
            return 21
    worst, results = 0, []
    items = list(zip(plan["ids"], plan["steps"]))
    for n, (iid, step) in enumerate(items, 1):
        log(f"\n[{n}/{len(items)}] {step['title']}  ({datetime.now():%H:%M:%S})")
        attempts = 3 if iid in RETRY_ITEMS else 1
        for k in range(1, attempts + 1):
            rc, tail = _run_step(step, log)
            if rc == 0 or k == attempts or not NETWORK_FAIL.search(tail):
                break
            wait = 20 * k
            log(f"    the download failed for a network reason; trying again in {wait} s (attempt {k + 1} of {attempts})")
            time.sleep(wait)
        results.append((iid, rc))
        if rc != 0:
            log(f"    FAILED: {explain_exit(rc)}")
            worst = 1
            if iid in ("wsl", "docker") or "restart" in step["title"].lower():
                worst = 20
            break
        log(f"    done ({iid})")
    if plan["needs_restart"]:
        log("\nA restart is needed before the next items can install. Restart Windows, then run this again: it skips what is done.")
        worst = worst or 20
    if worst in (0,) and mode == "conda" and not a.no_verify:
        log("\nVerifying the tools ...")
        v = verify.run()
        log(verify.render(v))
        if not v["ok"]:
            worst = 1
    log("\nSummary: " + (", ".join(f"{i} {'ok' if rc == 0 else 'FAILED'}" for i, rc in results) or "nothing to do") + f"\nLog: {logf}")
    fh.close()
    return worst


def cmd_verify(a):
    v = verify.run(a.env)
    if a.json:
        print(json.dumps(v, indent=2))
    else:
        print(verify.render(v))
    return 0 if v["ok"] else 3


def register(sp):
    s = sp.add_parser("preflight", help="check this computer before (or after) installing: WSL, memory, disk, Java, Nextflow, Docker, network ...")
    s.add_argument("--workdir", help="the folder run data will live in (checked for space, speed, writability)")
    s.add_argument("--mode", choices=["conda", "docker"], help="how the analysis tools run (default: your saved choice)")
    s.add_argument("--only", action="append", help="show only this check id (repeatable)")
    s.add_argument("--no-network", action="store_true", help="skip the internet checks")
    s.add_argument("--quiet-ok", action="store_true", help="hide the passing lines")
    s.add_argument("--strict", action="store_true", help="treat warnings as failures (exit 3)")
    s.add_argument("--json", action="store_true", help="print the checks as JSON")
    s.set_defaults(f=cmd_preflight)

    s = sp.add_parser("setup", help="check this computer, install what is missing (Java, Nextflow, the tool environment, optional groups), then verify")
    s.add_argument("--install", nargs="+", metavar="ID", help="install only these items (see the setup page for ids: nextflow, tools_env, extras_denovo, ...)")
    s.add_argument("--with-extras", action="store_true", help="also install the optional groups (BEAST+R, SPAdes+MEGAHIT, MHCflurry, Quarto)")
    s.add_argument("--mode", choices=["conda", "docker"], help="how the analysis tools run (default: your saved choice, else conda: no administrator needed)")
    s.add_argument("--workdir", help="the folder run data will live in")
    s.add_argument("--yes", action="store_true", help="do not ask before running the steps")
    s.add_argument("--dry-run", action="store_true", help="check and show the plan; change nothing")
    s.add_argument("--force", action="store_true", help="carry on even when a blocking problem was found")
    s.add_argument("--skip-network", action="store_true", help="do not probe the internet during the checks")
    s.add_argument("--no-verify", action="store_true", help="do not start each tool to check it after installing")
    s.set_defaults(f=cmd_setup)

    s = sp.add_parser("verify", help="does every pipeline tool start, and is it the pinned version?")
    s.add_argument("--env", default=envinfo.TOOLS_ENV_NAME, help="the conda environment to check (default: the pipeline's tools environment)")
    s.add_argument("--json", action="store_true", help="print the result as JSON")
    s.set_defaults(f=cmd_verify)
