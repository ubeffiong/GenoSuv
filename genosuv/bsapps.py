"""Everything else you do with BaseSpace besides the BCL Convert workflow: any app, FASTQ upload, account overview, abort / delete.

  search_apps / app_schema / validate_options / launch_app / run_app
        pick any app (DRAGEN Metagenomics, Microbial Enrichment Plus, 16S Plus, FASTQ Toolkit, ...), get its option form from the live
        `bs launch application --list` schema, validate what the user entered, launch, wait (diagnosing a failure from the app's own
        log), and download the outputs. Option TYPES handled: TextBox/TextArea, Numeric, Select/RadioButton, CheckBox,
        Run/Project/Sample/File choosers (ids). Legal acceptances (a required checkbox such as a labs disclaimer) are never ticked for the user.
  stage_fastq / upload_fastq
        give our <Sample>_R1/R2.fastq.gz Illumina names (hard links, no copy) and upload them as a FASTQ dataset so BaseSpace apps can read them.
  list_account / abort_session / trash
        what is in the account, stop a running (credit-consuming) session, move items to the BaseSpace trash (explicit typed confirmation).

Everything that sends data or spends credits needs confirm_cloud=True; nothing is deleted permanently (trash only).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
import time
import webbrowser
from pathlib import Path

from . import basespace as B
from . import bsdoctor
from . import util

ID_RE = re.compile(r"^[A-Za-z0-9._-]+$")
CHOOSERS = {"RunChooser": "run", "ProjectChooser": "project", "SampleChooser": "sample", "FileChooser": "file"}
KIND = {"TextBox": "text", "TextArea": "textarea", "Numeric": "number", "Select": "select", "RadioButton": "radio", "CheckBox": "check", **CHOOSERS}
TRASH_KINDS = {"run": "run", "appsession": "appsession", "project": "project", "dataset": "dataset"}


# ---------------------------------------------------------------- apps
def search_apps(bs: B.BS, term: str = "", limit: int = 60) -> list[dict]:
    """Apps in the account whose name contains `term` (case-insensitive), newest version of each, sorted by name."""
    apps = B.as_list(bs.json("list", "applications"))
    best: dict = {}
    for a in apps:
        n = a.get("Name", "")
        if term and term.lower() not in n.lower():
            continue
        ver = [int(x) if x.isdigit() else 0 for x in re.split(r"\D+", str(a.get("VersionNumber", "0")))]
        if n not in best or ver > best[n][0]:
            best[n] = (ver, a)
    rows = [{"id": a["Id"], "name": a["Name"], "version": a.get("VersionNumber"), "category": a.get("Category")} for _, a in best.values()]
    return sorted(rows, key=lambda r: r["name"].lower())[:limit]


def app_schema(bs: B.BS, app_id: str) -> list[dict]:
    """The launch form of an app: [{name, kind, type, help, required, multiselect, default, choices}] (section markers dropped)."""
    if not ID_RE.match(str(app_id)):
        raise B.BSError("bad application id")
    raw = B.as_list(bs.json("launch", "application", "-i", app_id, "--list"))
    out = []
    for o in raw:
        name = o.get("Option", "")
        if name.startswith("checkbox-dummy") or (o.get("Type") == "CheckBox" and o.get("Choices") is None):
            continue                                                        # layout markers, not options
        choices = o.get("Choices")
        kind = KIND.get(o.get("Type"), "text")
        default = "" if o.get("Default") in (None, "<unknown>") else o.get("Default")
        out.append({"name": name, "type": o.get("Type"), "kind": kind, "help": o.get("Help") or "", "required": bool(o.get("Required")),
                    "multiselect": bool(o.get("Multiselect")), "default": default,
                    "choices": None if kind in ("text", "textarea", "number", "run", "project", "sample", "file") else (choices or [])})
    return out


def validate_options(schema: list[dict], given: dict, app_name: str = "app") -> tuple[dict, list[str]]:
    """(clean {option: value-string}, errors). Unknown options are refused; required ones must be present; ids/choices/numbers are checked.
    A required checkbox (a legal acceptance) must be ticked by the user explicitly: it is never filled in here."""
    by = {s["name"]: s for s in schema}
    errs, clean = [], {}
    for k in given:
        if k not in by:
            errs.append(f"'{k}' is not an option of this app")
    given = dict(given)
    if "app-session-name" in by and not str(given.get("app-session-name") or "").strip():
        given["app-session-name"] = f"GenoSuv {app_name} {time.strftime('%Y-%m-%d %H:%M')}"
    for name, spec in by.items():
        v = given.get(name)
        empty = v is None or v == "" or v == [] or v is False
        if empty:
            if spec["required"] and not spec["default"] and spec["kind"] != "check":
                errs.append(f"'{name}' is required")
            if spec["required"] and spec["kind"] == "check" and not spec["default"]:
                errs.append(f"'{name}' must be ticked" + (f" (it reads: {spec['help']})" if spec["help"] else "") + ": GenoSuv never accepts agreements for you")
            continue
        kind = spec["kind"]
        if kind == "check":
            ticked = v is True or str(v).lower() in ("1", "true", "yes", "on", "checked", "accepted")
            if ticked:
                clean[name] = (spec["choices"] or ["1"])[0]
            elif spec["required"] and not spec["default"]:
                errs.append(f"'{name}' must be ticked")
        elif kind in ("select", "radio"):
            if str(v) not in [str(c) for c in (spec["choices"] or [])]:
                errs.append(f"'{name}': choose one of {', '.join(map(str, spec['choices'] or []))}")
            else:
                clean[name] = str(v)
        elif kind == "number":
            try:
                float(str(v))
                clean[name] = str(v)
            except ValueError:
                errs.append(f"'{name}': '{v}' is not a number")
        elif kind in CHOOSERS.values():
            items = [x.strip() for x in (v if isinstance(v, list) else str(v).split(",")) if str(x).strip()]
            if len(items) > 1 and not spec["multiselect"]:
                errs.append(f"'{name}' takes one value")
            if not items or any(not ID_RE.match(x) for x in items):
                errs.append(f"'{name}': give BaseSpace {kind} id(s) (letters, digits, . _ -)")
            else:
                clean[name] = ",".join(items)
        else:
            if "\n" in str(v) and kind == "text":
                errs.append(f"'{name}' must be a single line")
            else:
                clean[name] = str(v).replace("\r", "")
    return clean, errs


def launch_app(bs: B.BS, app_id: str, clean: dict) -> dict:
    if not ID_RE.match(str(app_id)):
        raise B.BSError("bad application id")
    opts = []
    for k, v in clean.items():
        opts += ["-o", f"{k}:{v}"]
    try:
        res = bs.json("launch", "application", "-i", app_id, *opts)
    except B.BSError as e:
        if "UNSIGNED_LICENSE" in str(e) or "license agreement" in str(e).lower():
            raise B.BSError("BaseSpace needs the license agreement for this app accepted before it can be launched from here. It is a legal agreement, so it has to be you. "
                            "In your browser: sign in at https://basespace.illumina.com, open the Apps tab, choose the app, click Launch Application, read the agreement and "
                            "click Accept (you can close the launch window without launching). Then launch again.", [f for f in bsdoctor.explain(str(e)) if f["code"] == "LICENSE"]) from e
        raise
    rec = res[0] if isinstance(res, list) and res else res
    if not isinstance(rec, dict) or not rec.get("Id"):
        raise B.BSError("the app was launched but its session id could not be read: " + json.dumps(res)[:200])
    return rec


def open_license(app_id: str) -> str:
    """Open the app's license page in the default browser (the only URL ever opened here is on basespace.illumina.com)."""
    if not ID_RE.match(str(app_id)):
        raise ValueError("bad application id")
    url = bsdoctor.LICENSE_URL.format(app_id=app_id)
    webbrowser.open(url)
    return url


def wait_session(bs: B.BS, sid: str, outdir: Path | None = None, poll: int = 60, max_hours: float = 48, log=print, sleep=time.sleep) -> dict:
    """Block until the session ends. A failed session is diagnosed from its own logs and raised with the explanation."""
    t0, last = time.time(), None
    while True:
        try:
            rec = bs.json("get", "appsession", "-i", sid)
            rec = rec[0] if isinstance(rec, list) and rec else rec
        except B.BSError as e:
            log(f"could not read the session ({str(e).splitlines()[0]}); will retry")
            sleep(poll)
            continue
        es, label = B.session_state(rec), rec.get("ExecutionStatus") or rec.get("Status") or "?"
        if es == "ok":
            log(f"session {sid} finished ({label}, {rec.get('RunningDuration', '?')} s)")
            return rec
        if es == "failed":
            diag = bsdoctor.diagnose_session(bs, sid, outdir)
            raise B.BSError(f"session {sid} ended with status {label}: {rec.get('StatusSummary', '')}"
                            + (("\n-> " + bsdoctor.headline(diag["findings"])) if diag["findings"] else "\n-> No known cause matched: read the log lines above or open the session in BaseSpace."),
                            diag["findings"])
        if (label, rec.get("StatusSummary")) != last:
            log(f"session {sid}: {label} {rec.get('StatusSummary', '')}")
            last = (label, rec.get("StatusSummary"))
        if time.time() - t0 > max_hours * 3600:
            raise B.BSError("gave up waiting for the session; run the command again to keep waiting")
        sleep(poll)


def run_app(bs: B.BS, app_id: str, options: dict, outdir: Path, *, app_name: str = "", wait: bool = True, download: bool = True,
            poll: int = 60, confirm_cloud: bool = False, log=print, sleep=time.sleep) -> dict:
    """Validate, launch, (wait,) (download). State is kept in <outdir>/bs_apps.json so a repeated call adopts the session instead of launching twice."""
    if not confirm_cloud:
        raise B.BSError("refusing to start: this sends work to Illumina's cloud and may use iCredits. Confirm explicitly (confirm_cloud / --confirm-cloud).")
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    schema = app_schema(bs, app_id)
    clean, errs = validate_options(schema, options, app_name or app_id)
    if errs:
        raise B.BSError("check the options:\n- " + "\n- ".join(errs))
    sf = outdir / "bs_apps.json"
    try:
        state = json.loads(sf.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        state = {"sessions": []}
    key = clean.get("app-session-name", "")
    prev = next((s for s in state["sessions"] if s["app_id"] == str(app_id) and s["name"] == key and s["state"] != "failed"), None)
    if prev:
        log(f"adopting the session already launched under the name '{key}' (id {prev['id']}): not launching twice")
    else:
        rec = launch_app(bs, app_id, clean)
        prev = {"id": rec["Id"], "app_id": str(app_id), "app": app_name, "name": key, "options": clean, "state": "running", "launched": time.strftime("%Y-%m-%d %H:%M:%S")}
        state["sessions"].append(prev)
        util.atomic_write_json(sf, state)
        log(f"launched {app_name or app_id} (session {prev['id']})")
    if wait:
        try:
            wait_session(bs, prev["id"], outdir, poll, log=log, sleep=sleep)
            prev["state"] = "ok"
        except B.BSError:
            prev["state"] = "failed"
            util.atomic_write_json(sf, state)
            raise
        if download:
            dest = outdir / f"outputs_{prev['id']}"
            dest.mkdir(exist_ok=True)
            for attempt in range(1, 6):
                try:
                    bs.run("download", "appsession", "-i", prev["id"], "-o", str(dest), "--no-progress-bars", "--no-metadata", timeout=24 * 3600, retries=1)
                    break
                except B.BSError as e:
                    if attempt == 5:
                        raise
                    log(f"download interrupted ({str(e).splitlines()[0]}); retrying (finished files are skipped)")
                    sleep(min(300, 15 * attempt))
            prev["downloaded"] = str(dest)
            log(f"outputs downloaded to {dest}")
    util.atomic_write_json(sf, state)
    return prev


# ---------------------------------------------------------------- FASTQ upload
def _has_reads(p: Path) -> bool:
    """True if the gzip holds any data (an empty FASTQ is a valid 20-byte gzip: BaseSpace rejects it)."""
    import gzip
    try:
        with gzip.open(p, "rb") as f:
            return bool(f.read(1))
    except (OSError, EOFError):
        return False


def stage_fastq(src: Path, dst: Path, samples: list[str] | None = None) -> dict:
    """<Sample>_R1/R2.fastq.gz -> <Sample>_S<n>_L001_R1/R2_001.fastq.gz in dst, as hard links (no 160 GB copy; falls back to copying).
    Samples with no reads (empty files) or a missing mate are skipped and reported.

    The staging directory is made to match the current selection exactly. It used to be
    additive: files from an earlier attempt (a sample since removed, or a FASTQ that has been
    re-demultiplexed) stayed behind and were uploaded with the rest, so BaseSpace analysed
    stale reads under the right sample name."""
    src, dst = Path(src), Path(dst)
    dst.mkdir(parents=True, exist_ok=True)
    ids = sorted({re.sub(r"_R[12]\.fastq\.gz$", "", p.name) for p in src.glob("*_R[12].fastq.gz")})
    if samples:
        ids = [i for i in ids if i in set(samples)]
    staged, skipped, removed = [], [], []
    wanted: set = set()
    for n, sid in enumerate(ids, 1):
        r1, r2 = src / f"{sid}_R1.fastq.gz", src / f"{sid}_R2.fastq.gz"
        if not (r1.exists() and r2.exists()):
            skipped.append((sid, "missing mate"))
            continue
        if not (_has_reads(r1) and _has_reads(r2)):
            skipped.append((sid, "no reads"))
            continue
        if not ID_RE.match(sid):
            skipped.append((sid, "sample name has characters BaseSpace rejects"))
            continue
        for mate, f in ((1, r1), (2, r2)):
            out = dst / f"{sid}_S{n}_L001_R{mate}_001.fastq.gz"
            wanted.add(out.name)
            if out.exists():
                # A link from an earlier attempt is only reused when it still points at the
                # current source file; otherwise it is stale and is replaced.
                try:
                    if out.stat().st_size == f.stat().st_size and out.stat().st_mtime >= f.stat().st_mtime:
                        continue
                except OSError:
                    pass
                out.unlink(missing_ok=True)
            try:
                os.link(f, out)
            except OSError:
                shutil.copy2(f, out)
        staged.append(sid)
    for old in sorted(dst.glob("*.fastq.gz")):
        if old.name not in wanted:
            old.unlink(missing_ok=True)
            removed.append(old.name)
    return {"staged": staged, "skipped": skipped, "removed_stale": removed, "dir": str(dst)}


def upload_fastq(bs: B.BS, src: Path, project_name: str, staging: Path, *, samples: list[str] | None = None, confirm_cloud: bool = False, log=print) -> dict:
    """Upload local FASTQs as a BaseSpace FASTQ dataset (creating or reusing the project) so apps can analyse them."""
    if not confirm_cloud:
        raise B.BSError("refusing to start: this uploads sequencing reads to Illumina's cloud. Confirm explicitly (confirm_cloud / --confirm-cloud).")
    if not re.fullmatch(r"[A-Za-z0-9 _.\-]{1,80}", project_name or ""):
        raise B.BSError("project name: letters, digits, space, . _ - (at most 80)")
    st = stage_fastq(src, staging, samples)
    if not st["staged"]:
        raise B.BSError("no sample has reads to upload" + (": " + "; ".join(f"{s} ({w})" for s, w in st["skipped"][:5]) if st["skipped"] else ""))
    log(f"{len(st['staged'])} samples staged"
        + (f", {len(st['skipped'])} skipped ({st['skipped'][0][1]}...)" if st["skipped"] else "")
        + (f", {len(st['removed_stale'])} stale file(s) from an earlier attempt removed" if st.get("removed_stale") else ""))
    # the name is limited to [A-Za-z0-9 _.-], so it is safe as a filter; an exact match is required below
    proj = next((p for p in B.as_list(bs.json("list", "projects", "--filter-term", project_name)) if p.get("Name") == project_name), None)
    if not proj:
        proj = B.as_list(bs.json("create", "project", "-n", project_name))[0]
    log(f"uploading to project '{project_name}' ({proj['Id']}) ...")
    bs.run("upload", "dataset", "-t", "illumina.fastq.v1.8", "-p", proj["Id"], "-l", f"GenoSuv {time.strftime('%Y-%m-%d %H:%M')}", "--recursive",
           "--skip-invalid-files", str(staging), timeout=48 * 3600, retries=1)
    samples_bs = [b.get("BioSampleName") or b.get("Name") for b in B.as_list(bs.json("list", "biosamples", "--project-id", proj["Id"]))]
    log(f"uploaded: BaseSpace now lists {len(samples_bs)} samples in the project")
    return {"project_id": proj["Id"], "project": project_name, "staged": st["staged"], "skipped": st["skipped"], "biosamples": samples_bs}


# ---------------------------------------------------------------- account overview, abort, trash
def _row(x: dict, kind: str) -> dict:
    state = x.get("ExecutionStatus") or x.get("Status") or ""
    return {"id": x.get("Id"), "name": x.get("ExperimentName") or x.get("Name") or "", "detail": x.get("Name") or "", "state": state, "summary": x.get("StatusSummary") or "",
            "date": (x.get("DateCreated") or "")[:19].replace("T", " "), "app": (x.get("Application") or {}).get("Name", ""), "kind": kind}


def list_account(bs: B.BS, limit: int = 30) -> dict:
    out = {}
    for key, kind, cmd in (("runs", "run", "runs"), ("sessions", "appsession", "appsessions"), ("projects", "project", "projects")):
        try:
            rows = [_row(x, kind) for x in B.as_list(bs.json("list", cmd))]
            out[key] = sorted(rows, key=lambda r: r["date"], reverse=True)[:limit]
        except B.BSError as e:
            out[key] = []
            out[key + "_error"] = str(e).splitlines()[0]
    return out


def abort_session(bs: B.BS, sid: str) -> None:
    if not ID_RE.match(str(sid)):
        raise B.BSError("bad session id")
    bs.run("kill", "appsession", "-i", sid)


def trash(bs: B.BS, kind: str, item_id: str, confirm: str) -> None:
    """Move an item to the BaseSpace trash (recoverable there). The caller must pass the exact id as `confirm`."""
    if kind not in TRASH_KINDS or not ID_RE.match(str(item_id)):
        raise B.BSError("unknown item")
    if confirm != str(item_id):
        raise B.BSError(f"to confirm, type the id ({item_id}) exactly")
    bs.run("delete", TRASH_KINDS[kind], "-i", item_id)


# ---------------------------------------------------------------- command line:  genosuv bs <action>
def _bs(a) -> B.BS:
    exe = B.find_bs(getattr(a, "bs", "") or "")
    if not exe:
        print("BaseSpace CLI (bs) not found. Install it from Set up this computer, or give its path with --bs.", file=sys.stderr)
        raise SystemExit(2)
    return B.BS(exe)


def _out(a, obj):
    print(json.dumps(obj, indent=1, default=str) if getattr(a, "json", False) else _text(obj))


def _text(obj) -> str:
    if isinstance(obj, list):
        return "\n".join(json.dumps(x, default=str) if isinstance(x, dict) else str(x) for x in obj)
    return json.dumps(obj, indent=1, default=str) if isinstance(obj, dict) else str(obj)


def cmd_bs(a) -> int:
    act = a.action
    try:
        if act == "login":
            import subprocess
            return subprocess.call([*B.find_bs(a.bs or ""), "auth"])
        bs = _bs(a)
        if act == "status":
            from . import bsdoctor as D
            _out(a, {"logged_in": bs.logged_in(), "network": D._online(), "cli": bs.exe[0]})
        elif act == "apps":
            _out(a, search_apps(bs, a.term or ""))
        elif act == "options":
            _out(a, app_schema(bs, a.app))
        elif act == "launch":
            opts = json.loads(Path(a.options_file).read_text(encoding="utf-8")) if a.options_file else {}
            for kv in a.option or []:
                k, _, v = kv.partition("=")
                opts[k] = v
            r = run_app(bs, a.app, opts, Path(a.outdir), app_name=a.app_name or "", wait=not a.no_wait, download=not a.no_download,
                        poll=a.poll_seconds, confirm_cloud=a.confirm_cloud, log=lambda m: print(m, flush=True))
            _out(a, r)
        elif act == "sessions":
            _out(a, list_account(bs, a.limit)["sessions"])
        elif act == "account":
            _out(a, list_account(bs, a.limit))
        elif act == "diagnose":
            _out(a, bsdoctor.diagnose_session(bs, a.id, a.outdir))
        elif act == "abort":
            abort_session(bs, a.id)
            print(f"session {a.id} aborted (no further credits are used)")
        elif act == "trash":
            trash(bs, a.kind, a.id, a.confirm or "")
            print(f"{a.kind} {a.id} moved to the BaseSpace trash (restorable there)")
        elif act == "license":
            print(open_license(a.app) if a.open else bsdoctor.LICENSE_URL.format(app_id=a.app))
        elif act == "upload-fastq":
            _out(a, upload_fastq(bs, Path(a.src), a.project, Path(a.staging or (Path(a.src) / "_bs_upload")), confirm_cloud=a.confirm_cloud, log=lambda m: print(m, flush=True)))
        elif act in ("doctor", "fix-sheet"):
            cfg = {"run_dir": a.run_dir, "samplesheet_name": a.samplesheet_name, "experiment_name": a.name, "outdir": a.outdir,
                   "corrected_sheet": a.corrected_sheet, "app_name": a.app_name or "BCL Convert", "download_bytes": int(a.download_bytes or 0)}
            m = re.search(r'<Run Id="([^"]+)"', (Path(a.run_dir) / "RunInfo.xml").read_text(errors="replace")) if a.run_dir and (Path(a.run_dir) / "RunInfo.xml").exists() else None
            cfg["run_id"] = m.group(1) if m else None
            if act == "doctor":
                _out(a, bsdoctor.doctor(bs, cfg))
            else:
                cfg.update(confirm_cloud=a.confirm_cloud)
                w = B.Workflow(cfg, bs, log=lambda m: print(m, flush=True))
                w.fix_sheet(a.variant)
    except (B.BSError, ValueError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    return 0


def register(sp):
    s = sp.add_parser("bs", help="Illumina BaseSpace tools: status, doctor, apps, launch, sessions, diagnose, abort, trash, license, upload-fastq, fix-sheet")
    s.add_argument("action", choices=["status", "login", "doctor", "fix-sheet", "apps", "options", "launch", "sessions", "account", "diagnose", "abort", "trash", "license", "upload-fastq"])
    s.add_argument("--bs"); s.add_argument("--json", action="store_true")
    s.add_argument("--term"); s.add_argument("--app"); s.add_argument("--app-name"); s.add_argument("--id"); s.add_argument("--kind", choices=sorted(TRASH_KINDS))
    s.add_argument("--confirm", help="for trash: the exact id"); s.add_argument("--open", action="store_true")
    s.add_argument("--option", action="append", help="name=value (repeatable)"); s.add_argument("--options-file")
    s.add_argument("--outdir", default="."); s.add_argument("--limit", type=int, default=30)
    s.add_argument("--no-wait", action="store_true"); s.add_argument("--no-download", action="store_true"); s.add_argument("--poll-seconds", type=int, default=60)
    s.add_argument("--confirm-cloud", action="store_true", help="REQUIRED for anything that sends data or spends credits")
    s.add_argument("--src"); s.add_argument("--project"); s.add_argument("--staging")
    s.add_argument("--run-dir"); s.add_argument("--samplesheet-name", default="SampleSheet.csv"); s.add_argument("--corrected-sheet")
    s.add_argument("--name"); s.add_argument("--variant", choices=["fixed", "i5rc"], default="fixed"); s.add_argument("--download-bytes", type=int, default=0)
    s.set_defaults(f=cmd_bs)
