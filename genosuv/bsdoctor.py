"""BaseSpace troubleshooting: understand errors, check everything BEFORE credits are spent, and diagnose a failed session.

Three tools:
  explain(text)          turn raw BaseSpace/CLI/log text into findings: what it means, why it happens, what to do, and which one-click
                         action (if any) fixes it. The catalog is built from real messages (the license refusal, a real failed FASTQ
                         Generation session's NullReferenceException) plus the failure modes BCL Convert is known for.
  doctor(bs, cfg)        a health check: CLI, sign-in, network, the app, the run in BaseSpace, its statistics and upload integrity,
                         the sample sheet against the run's real geometry, free disk space, earlier sessions of this run.
  diagnose_session(...)  for a failed app session: status, summary, the app's own log files, and what they mean.

Nothing here spends credits or changes the account; actions that do (fix the sheet and re-upload, relaunch, abort, delete to trash)
are separate, explicit steps in basespace.py / bsapps.py.
"""
from __future__ import annotations

import json
import re
import shutil
import socket
import subprocess
from pathlib import Path

from . import proc, samplesheet

API_HOST = "api.basespace.illumina.com"
LICENSE_URL = "https://basespace.illumina.com/apps"   # the Apps tab; there is no stable per-app address to link to

# ---------------------------------------------------------------- the catalog
# code, title, regex (case-insensitive, searched in the combined text), cause, fix, actions[(id, label)], severity
CATALOG = [
    dict(code="LICENSE", title="The app's license agreement has not been accepted",
         rx=r"UNSIGNED_LICENSE|sign the license agreement|license agreement associated",
         cause="Illumina requires each user to accept an app's license once, in the browser, before it can be launched from the command line. It is a legal agreement, so it has to be you.",
         fix="In your browser: sign in at https://basespace.illumina.com, open the Apps tab, choose the app, click Launch Application, read the agreement and click Accept (you may close the launch window without launching). Then press Retry. Nothing done so far is lost.", actions=[("open_license", "Open the license page"), ("retry", "I accepted it: retry")], severity="bad"),
    dict(code="RUN_STATS_MISSING", title="BaseSpace could not read the run's sequencing statistics",
         rx=r"GetSequencingStatistics|RunResourceRepository|NullReferenceException",
         cause="The uploaded run has no usable sequencing statistics (typically the InterOp folder or RunInfo.xml/RunParameters.xml did not upload, or the run record was created without them). This is what happened to an earlier FASTQ Generation session in this account.",
         fix="Run the health check: it compares the uploaded files with the run folder and shows what is missing. Re-upload the run if InterOp or the run XML files are missing.", actions=[("doctor", "Run the health check")], severity="bad"),
    dict(code="CYCLES", title="The sample sheet's cycle settings do not match the run",
         rx=r"OverrideCycles|Read[12]Cycles|Index[12]Cycles|number of cycles|cycles? (does|do) not match|cycle.{0,20}mismatch|exceeds? the (number|count) of cycles",
         cause="OverrideCycles (or the [Reads] section) describes a different read layout than RunInfo.xml. A sheet written for 151 cycles on a 145-cycle run fails exactly like this.",
         fix="Create a corrected sheet from the run's real geometry and re-upload it.", actions=[("fix_sheet", "Fix the sheet and re-upload"), ("retry", "Retry")], severity="bad"),
    dict(code="INDEX_COLLISION", title="Two samples have indexes that are too similar (or identical)",
         rx=r"collision|barcode.{0,30}(similar|overlap|too close|ambigu)|index.{0,30}(duplicate|identical|same)|mismatch threshold",
         cause="With the allowed number of index mismatches, two samples could receive each other's reads, so BCL Convert refuses to run.",
         fix="Remove or correct the duplicate/near-identical index pairs in the sample sheet, or lower the mismatch threshold in [BCLConvert_Settings].", actions=[("doctor", "Run the health check")], severity="bad"),
    dict(code="SAMPLE_ID", title="A Sample_ID contains characters BCL Convert rejects",
         rx=r"Sample_?ID.{0,40}(invalid|illegal|not allowed|character|duplicate)|invalid sample (id|name)",
         cause="Sample IDs may contain only letters, digits, hyphen and underscore, and must be unique.",
         fix="Rename the affected samples in the sheet (keep a mapping so results can be joined back to the metadata).", actions=[("doctor", "Run the health check")], severity="bad"),
    dict(code="SHEET_FORMAT", title="The sample sheet could not be read as a v2 sheet",
         rx=r"sample ?sheet.{0,60}(parse|invalid|format|missing|not found|could not|unable)|BCLConvert_Data|FileFormatVersion",
         cause="BCL Convert needs a v2 sample sheet (with [BCLConvert_Settings] and [BCLConvert_Data]); a v1 or damaged sheet fails to parse.",
         fix="Use the corrected sheet GenoSuv prepares (Fix the sheet and re-upload).", actions=[("fix_sheet", "Fix the sheet and re-upload")], severity="bad"),
    dict(code="NO_SAMPLES", title="No samples were found for the selected lanes/tiles",
         rx=r"no samples?|zero samples|lane.{0,30}not (found|present)|tile.{0,40}(invalid|not found|no match)",
         cause="The sheet lists lanes that do not exist, or the tiles filter matches nothing.",
         fix="Check the Lane column (leave it out for all lanes) and clear the tiles filter.", actions=[("doctor", "Run the health check")], severity="bad"),
    dict(code="CREDITS", title="Not enough iCredits or storage quota",
         rx=r"insufficient|i-?credits?|quota|payment|billing|subscription|out of credits|credit balance",
         cause="BCL Convert and storage use iCredits; the account or workgroup is out of credits or over its storage quota.",
         fix="Check the balance in BaseSpace (Account > Billing), top up or ask the workgroup admin, then retry.", actions=[("retry", "Retry")], severity="bad"),
    dict(code="AUTH", title="You are not signed in (or the sign-in expired)",
         rx=r"\b401\b|unauthori[sz]ed|access[ _-]?token|not (logged|signed) in|authenticat|token (has )?expired|invalid token|please (log ?in|sign ?in)",
         cause="The BaseSpace CLI has no valid token.",
         fix="Sign in again (a browser window opens), then retry.", actions=[("bs_login", "Sign in"), ("retry", "Retry")], severity="bad"),
    dict(code="PERMISSION", title="You do not have access to this run, project or app",
         rx=r"\b403\b|forbidden|not authori[sz]ed to|permission|access denied|does not have access|not a member",
         cause="The item belongs to another user or workgroup, or your role cannot launch apps.",
         fix="Ask the owner to share it with you (or work in the right workgroup), then retry.", actions=[], severity="bad"),
    dict(code="ARCHIVED", title="The run's files are archived",
         rx=r"archiv",
         cause="BaseSpace moved the data to archive storage; apps cannot read archived runs.",
         fix="Restore the run (unarchive) and retry; restoring can take hours.", actions=[("unarchive", "Unarchive the run")], severity="warn"),
    dict(code="RATE_LIMIT", title="BaseSpace is rate-limiting requests",
         rx=r"\b429\b|too many requests|rate.?limit|throttl",
         cause="Too many API calls in a short time.", fix="GenoSuv waits and retries automatically; no action needed.", actions=[], severity="info"),
    dict(code="NETWORK", title="A network problem interrupted the transfer",
         rx=r"timed? ?out|connection (reset|refused|aborted|closed)|EOF|dial tcp|no such host|unreachable|TLS handshake|temporary failure|broken pipe",
         cause="The internet connection dropped or is too unstable.", fix="GenoSuv retries automatically and resumes downloads (finished files are skipped). Check the connection if it keeps failing.", actions=[("retry", "Retry")], severity="warn"),
    dict(code="DISK", title="The computer ran out of disk space",
         rx=r"no space left|disk (is )?full|not enough (disk )?space|ENOSPC|insufficient disk",
         cause="The working folder's disk is full.", fix="Free space or choose another working folder with more room, then Resume (downloaded files are kept).", actions=[("change_workspace", "Change the working folder")], severity="bad"),
    dict(code="NOT_FOUND", title="BaseSpace cannot find that item",
         rx=r"\b404\b|not found|does not exist|no (such )?(run|project|appsession|dataset)|unknown (run|project)",
         cause="The id is wrong, the item was deleted (it may be in the BaseSpace trash), or you cannot see it.",
         fix="Check the id/name in BaseSpace; restore it from the trash if it was deleted.", actions=[("doctor", "Run the health check")], severity="bad"),
    dict(code="RESOURCES", title="The app ran out of memory or time",
         rx=r"OutOfMemory|out of memory|killed|oom|exceeded .{0,20}(limit|time)|walltime|timed out after",
         cause="The job needed more resources than the app allows (very large runs).", fix="Run a subset of tiles first (tiles filter), then the rest; or contact Illumina support with the session id.", actions=[], severity="bad"),
    dict(code="GENERIC_FAIL", title="The app ended with an error",
         rx=r"return code [1-9]|exit(ed)? (with )?(code|status) [1-9]|Exception caught|Native App Plugin threw",
         cause="The app stopped with a non-zero return code; the log lines below show where.", fix="Read the highlighted log lines; run the health check to rule out input problems.", actions=[("doctor", "Run the health check")], severity="bad"),
]
def _alternatives(rx: str) -> list[str]:
    """Split a regex on its top-level | (not inside parentheses): earlier alternatives are the more specific evidence."""
    out, depth, cur = [], 0, ""
    for ch in rx:
        depth += ch == "("
        depth -= ch == ")"
        if ch == "|" and depth == 0:
            out.append(cur); cur = ""
        else:
            cur += ch
    return out + [cur]


for _c in CATALOG:
    _c["_rx"] = re.compile(_c["rx"], re.I)
    _c["_alts"] = [re.compile(a, re.I) for a in _alternatives(_c["rx"])]


def explain(text: str, limit: int = 5) -> list[dict]:
    """Findings for a piece of error/log text, most specific first (catalog order). Each has the matching evidence line."""
    out, seen = [], set()
    lines = [l.strip() for l in (text or "").splitlines() if l.strip()]
    for c in CATALOG:
        if c["code"] == "GENERIC_FAIL" and out:       # the generic entry only when nothing specific matched
            continue
        hit = next((l for alt in c["_alts"] for l in lines if alt.search(l)), None)      # most specific alternative first
        if hit is None and c["_rx"].search(text or ""):
            hit = (text or "").strip()[:200]
        if hit and c["code"] not in seen:
            seen.add(c["code"])
            out.append({"code": c["code"], "title": c["title"], "cause": c["cause"], "fix": c["fix"], "severity": c["severity"],
                        "actions": [{"id": a, "label": l} for a, l in c["actions"]], "evidence": re.sub(r"\x1b\[[0-9;]*m", "", hit)[:240]})
        if len(out) >= limit:
            break
    return out


def headline(findings: list[dict]) -> str:
    if not findings:
        return ""
    f = findings[0]
    return f"{f['title']}. {f['fix']}"


# ---------------------------------------------------------------- sample-sheet checks for BCL Convert
def sheet_checks(sheet_path: str | Path, runinfo_path: str | Path | None = None, app_version: str = "") -> list[dict]:
    """Everything that makes BCL Convert fail on a sheet, checked before any credits are spent."""
    p = Path(sheet_path)
    if not p.exists():
        return [{"level": "ERROR", "code": "NO_SHEET", "message": f"sample sheet not found: {p}", "fix": "choose the sample sheet"}]
    try:
        ss = samplesheet.SampleSheet.read(p)
    except Exception as e:  # noqa: BLE001
        return [{"level": "ERROR", "code": "SHEET_FORMAT", "message": f"cannot read the sample sheet: {e}", "fix": ""}]
    ri = None
    if runinfo_path and Path(runinfo_path).exists():
        try:
            ri = samplesheet.read_run_info(runinfo_path)
        except Exception:  # noqa: BLE001
            ri = None
    out = []
    if "BCLConvert_Data" not in ss.sections:
        v1 = ss.format() == "v1"
        out.append({"level": "ERROR", "code": "SHEET_FORMAT",
                    "message": ("this is a v1 sample sheet ([Data]); BCL Convert needs a v2 sheet" if v1
                                else "no [BCLConvert_Data] section: BCL Convert needs a v2 sample sheet"),
                    "fix": "fix_sheet" if v1 else "use the corrected v2 sheet"})
        return out
    if ss.settings("Header").get("FileFormatVersion", "2") not in ("2", "2.0"):
        out.append({"level": "ERROR", "code": "SHEET_FORMAT", "message": "FileFormatVersion is not 2", "fix": "use a v2 sample sheet"})
    for i in samplesheet.validate(ss, ri):
        out.append({"level": i.level, "code": i.code, "message": i.message,
                    "fix": "fix_sheet" if i.code in ("CYCLE_MISMATCH", "READS_MISMATCH") else ""})
    sw = ss.settings("BCLConvert_Settings").get("SoftwareVersion", "")
    if sw and app_version:
        out.append({"level": "INFO", "code": "SOFTWARE_VERSION", "message": f"sheet is written for BCL Convert {sw}; the app is {app_version} (newer apps read older sheets)", "fix": ""})
    if ri is None:
        out.append({"level": "WARN", "code": "NO_RUNINFO", "message": "RunInfo.xml was not available, so cycle settings could not be compared with the run", "fix": ""})
    return out


# ---------------------------------------------------------------- the health check
def _chk(id_, title, status, detail="", fix="", actions=None):
    return {"id": id_, "title": title, "status": status, "detail": detail, "fix": fix, "actions": [{"id": a, "label": l} for a, l in (actions or [])]}


def _online(timeout=4.0) -> bool:
    try:
        with socket.create_connection((API_HOST, 443), timeout=timeout):
            return True
    except OSError:
        return False


def doctor(bs, cfg: dict, log=print) -> dict:
    """cfg: run_dir, samplesheet (as in the run folder), corrected_sheet (optional), experiment_name, run_id, app_name, outdir, download_bytes (est.)."""
    from . import basespace as B
    checks: list[dict] = []
    add = checks.append
    # 1 CLI
    try:
        rc, text = proc.run([*bs.exe, "--version"], timeout=30)
        if rc in (124, 126, 127):                      # timed out / not executable / not found
            raise OSError(text)
        v = text.strip().splitlines()
        add(_chk("cli", "BaseSpace CLI", "pass", v[0] if v else "found"))
    except OSError as e:
        add(_chk("cli", "BaseSpace CLI", "fail", str(e), "Install it from Set up this computer.", [("install_bs", "Install the BaseSpace CLI")]))
        return _finish(checks)
    # 2 network
    add(_chk("network", "Internet access to BaseSpace", "pass" if _online() else "fail", API_HOST + ":443",
             "" if _online() else "Check your internet connection (uploads/downloads pause and resume automatically)."))
    # 3 sign-in
    if not bs.logged_in():
        add(_chk("login", "Signed in to BaseSpace", "fail", "the CLI has no valid token", "Sign in (a browser window opens).", [("bs_login", "Sign in")]))
        return _finish(checks)
    add(_chk("login", "Signed in to BaseSpace", "pass"))
    # 4 app
    app = None
    try:
        app = bs.app(cfg.get("app_name", "BCL Convert"))
        add(_chk("app", f"{app['Name']} is available", "pass", f"version {app.get('VersionNumber')}, id {app['Id']}"))
        add(_chk("license", "App license", "info", "cannot be checked without launching: if BaseSpace refuses the launch it will ask you to accept the license in the browser (once).",
                 "", [("open_license", "Open the license page")]))
        cfg = dict(cfg, _app=app)
    except B.BSError as e:
        add(_chk("app", "BCL Convert is available", "fail", str(e), "Ask your workgroup admin to enable the app.", []))
    # 5 run
    run = None
    try:
        r = bs.find_run(cfg.get("experiment_name", ""), cfg.get("run_id"))
        run = bs.get_run(r["Id"]) if r else None
    except B.BSError as e:
        add(_chk("run", "Run in BaseSpace", "fail", str(e), "", []))
    if cfg.get("run_dir") and run is None and not any(c["id"] == "run" for c in checks):
        add(_chk("run", "Run in BaseSpace", "fail", "no run with this name or run id", "Upload the run first.", [("upload", "Upload the run")]))
    if run:
        stt = B.run_state(run)
        st_txt = run.get("Status", "")
        needs = st_txt.lower().replace(" ", "") == "needsattention"
        add(_chk("run", "Run in BaseSpace", "pass" if (stt == "ready" and not needs) else "warn" if stt == "ready" else "warn",
                 f"id {run.get('Id')}, status '{st_txt}', {int(run.get('TotalSize') or 0) / 1e9:.1f} GB" + (", upload still in progress" if stt == "uploading" else ""),
                 "'Needs Attention' with a completed upload means BaseSpace could not read some run metadata (for example the cycle counts); BCL Convert can still work with a correct sample sheet." if needs else ""))
        ss = run.get("SequencingStats") or {}
        if ss.get("Clusters"):
            add(_chk("stats", "Sequencing statistics recorded", "pass", f"{ss.get('Clusters'):,} clusters, {ss.get('ClustersPf', 0):,} passing filter"))
        else:
            add(_chk("stats", "Sequencing statistics recorded", "fail", "the run has no sequencing statistics",
                     "This is the cause of the 'GetSequencingStatistics' failure. Check that the InterOp folder was uploaded; re-upload if not.", [("recheck", "Re-check after fixing")]))
        if any(int(run.get(k) or 0) == 0 for k in ("NumCyclesRead1", "NumCyclesRead2")):
            add(_chk("cycles_meta", "Cycle counts on the run record", "info", "BaseSpace shows 0 cycles for the reads (it did not parse them); the sample sheet's OverrideCycles must carry the real geometry."))
        # upload integrity
        try:
            have = len(B.as_list(bs.json("content", "run", "-i", run["Id"])))
            if cfg.get("run_dir") and Path(cfg["run_dir"]).exists():
                files = B.local_files(Path(cfg["run_dir"]))
                want, size = len(files), sum(f.stat().st_size for f in files)
                tot = int(run.get("TotalSize") or 0)
                # every file matters (a missing tile is silently missing data): same exact-count rule
                # as the workflow's own upload verification
                ok = have >= want and (not tot or abs(tot - size) <= 0.02 * size)
                add(_chk("integrity", "Upload matches the run folder", "pass" if ok else "fail",
                         f"BaseSpace lists {have:,} files / {tot / 1e9:.1f} GB; the run folder has {want:,} files / {size / 1e9:.1f} GB",
                         "" if ok else "Files are missing or incomplete: re-upload the run (delete the broken one in BaseSpace first).", [] if ok else [("upload", "Re-upload")]))
        except B.BSError as e:
            add(_chk("integrity", "Upload matches the run folder", "warn", f"could not list the uploaded files: {e}"))
    # 6 sample sheet
    sheet = cfg.get("corrected_sheet") if (cfg.get("corrected_sheet") and Path(cfg["corrected_sheet"]).exists()) else (
        str(Path(cfg["run_dir"]) / cfg["samplesheet_name"]) if cfg.get("run_dir") and cfg.get("samplesheet_name") else None)
    if sheet:
        ri = Path(cfg["run_dir"]) / "RunInfo.xml" if cfg.get("run_dir") else None
        iss = sheet_checks(sheet, ri, (app or {}).get("VersionNumber", ""))
        errs = [i for i in iss if i["level"] == "ERROR"]
        warns = [i for i in iss if i["level"] == "WARN"]
        detail = "; ".join(i["message"] for i in (errs + warns)[:4]) or next((i["message"] for i in iss if i["code"] == "N_SAMPLES"), "")
        fixable = any(i["fix"] == "fix_sheet" for i in errs)
        add(_chk("sheet", f"Sample sheet ({Path(sheet).name})", "fail" if errs else "warn" if warns else "pass", detail,
                 "Create a corrected sheet from the run's geometry and re-upload it." if fixable else ("Edit the sheet and check again." if errs else ""),
                 [("fix_sheet", "Fix the sheet and re-upload")] if fixable else []))
        used_orig = not (cfg.get("corrected_sheet") and Path(cfg["corrected_sheet"]).exists())
        if used_orig and cfg.get("run_dir"):
            orig = [i for i in sheet_checks(Path(cfg["run_dir"]) / cfg["samplesheet_name"], ri) if i["level"] == "ERROR"]
            if orig:
                add(_chk("sheet_in_run", "The sheet uploaded with the run", "warn", "has errors that would make BCL Convert fail: " + "; ".join(i["message"] for i in orig[:2]),
                         "GenoSuv uploads the corrected sheet and tells BCL Convert to use it.", []))
    # 7 disk
    try:
        out = Path(cfg.get("outdir") or ".")
        anc = out
        while not anc.exists() and anc.parent != anc:
            anc = anc.parent
        free = shutil.disk_usage(anc).free
        need = int(cfg.get("download_bytes", 0))
        add(_chk("disk", "Free disk space for the download", "pass" if free > 1.1 * need else "fail", f"{free / 1e9:.0f} GB free; this download needs about {need / 1e9:.1f} GB",
                 "" if free > 1.1 * need else "Choose another working folder or download reports only.", [] if free > 1.1 * need else [("change_workspace", "Change the working folder")]))
    except OSError:
        pass
    # 8 earlier sessions
    try:
        if run:
            sess = [s for s in B.as_list(bs.json("list", "appsessions", "--filter-term", "GenoSuv demux")) if (cfg.get("experiment_name") or "") in s.get("Name", "")]
            for s in sess[:3]:
                es = B.session_state(s)
                add(_chk("session_" + str(s.get("Id")), f"Earlier session: {s.get('Name')}", {"ok": "pass", "failed": "warn"}.get(es, "info"),
                         f"{s.get('ExecutionStatus') or s.get('Status')}: {s.get('StatusSummary', '')}",
                         "Diagnose it to see why it failed." if es == "failed" else "", [("diagnose:" + str(s.get("Id")), "Diagnose")] if es == "failed" else []))
    except B.BSError:
        pass
    add(_chk("credits", "iCredits", "info", "BCL Convert and storage use iCredits. GenoSuv cannot see the balance: check Account > Billing in BaseSpace before a large run."))
    return _finish(checks)


def _finish(checks: list[dict]) -> dict:
    sts = [c["status"] for c in checks]
    return {"checks": checks, "ok": "fail" not in sts, "summary": {"pass": sts.count("pass"), "warn": sts.count("warn"), "fail": sts.count("fail"), "info": sts.count("info")}}


# ---------------------------------------------------------------- diagnosing a session
ERR_LINE = re.compile(r"error|exception|fail|fatal|invalid|cannot|unable|denied|not found|killed|abort|return code", re.I)


def diagnose_session(bs, session_id: str, outdir: str | Path | None = None, max_logs: int = 3) -> dict:
    """Status + log analysis of one app session. Logs are downloaded into outdir/diagnostics/<id>/ (small text files only)."""
    from . import basespace as B
    rec = bs.json("get", "appsession", "-i", session_id)
    rec = rec[0] if isinstance(rec, list) and rec else rec
    es = B.session_state(rec)
    res = {"id": session_id, "name": rec.get("Name"), "app": (rec.get("Application") or {}).get("Name"), "state": es,
           "execution_status": rec.get("ExecutionStatus") or rec.get("Status"), "summary": rec.get("StatusSummary"),
           "duration_s": rec.get("RunningDuration"), "logs": [], "log_lines": [], "findings": []}
    text = f"{rec.get('StatusSummary') or ''}\n"
    try:
        listing = B.as_list(bs.json("logs", "appsession", session_id))
    except B.BSError:
        listing = []
    pick = [f for f in listing if re.match(r"(output|error|stderr|stdout).*\.(log|txt)$", str(f.get("Path", "")), re.I) and int(f.get("Size") or 0) < 2_000_000][:max_logs]
    res["logs"] = [{"name": f.get("Path"), "size": f.get("Size")} for f in listing]
    d = Path(outdir or ".") / "diagnostics" / str(session_id)
    for f in pick:
        d.mkdir(parents=True, exist_ok=True)
        try:
            bs.run("download", "file", "-i", f["Id"], "-o", str(d), "--no-progress-bars", "--no-metadata", retries=2)
            for p in d.glob(Path(str(f["Path"])).stem + "*"):
                if p.suffix.lower() in (".log", ".txt"):
                    text += p.read_text(encoding="utf-8", errors="replace")[-60000:] + "\n"
        except B.BSError:
            pass
    res["log_lines"] = [re.sub(r"\x1b\[[0-9;]*m", "", l.strip())[:300] for l in text.splitlines()
                        if ERR_LINE.search(l) or any(c["_rx"].search(l) for c in CATALOG)][-12:]
    res["findings"] = explain(text)
    if outdir:
        d.mkdir(parents=True, exist_ok=True)
        (d / "diagnosis.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    return res
