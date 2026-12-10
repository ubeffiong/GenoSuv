"""Local web UI: `genosuv serve`.

Standard library only. Binds to 127.0.0.1 by default because run folders hold patient-level data; there is no
authentication, so do not expose it on a network. State-changing requests must come from the same origin.
"""
from __future__ import annotations

import html
import json
import secrets
import os
import mimetypes
import re
import shutil
import subprocess
import sys
import threading
import time
from email.parser import BytesParser
from email.policy import HTTP
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, quote, unquote, urlparse

from . import (__version__, basespace, bsapps, bsdoctor, gitops, installer, sessionlog, sessionreport,
               terminal, wizard, workspace)
from . import paths, pathguard, proc as proc_mod

MAX_UPLOAD = 200 * 1024 * 1024
MAX_API_BODY = 4 * 1024 * 1024        # an API call is a small JSON document, never an upload

# A per-session token. The UI is a local web page with no login, so without it any page the
# user happens to have open (or any other local process) can drive this server. The token is
# generated per run, handed to the page that the user actually opened, and required on every
# API call and on access to run files.
# A restarted server must keep the token the open page already holds, or every call from that page
# is refused (403). _restart() hands it over through this variable; it is consumed here so it is
# not inherited by the jobs this process starts.
SESSION_TOKEN = os.environ.pop("GENOSUV_RESTART_TOKEN", "") or secrets.token_urlsafe(24)
FILE_LINK_TTL = 900     # seconds a signed file link stays valid


def file_sig(path: str, exp: int) -> str:
    """Signature that lets ONE file be opened without the session cookie until `exp`. A sandboxed frame (the dashboard runs scripts with no access to
    this app) counts as another site, so the browser sends it no cookie; it carries this instead. It names the exact path, so it opens nothing else."""
    import hashlib
    import hmac
    return hmac.new(SESSION_TOKEN.encode(), f"{path}|{exp}".encode("utf-8"), hashlib.sha256).hexdigest()[:32]


def file_link_ok(path: str, query: dict) -> bool:
    v = (query.get("v") or [""])[0]
    exp, _, sig = v.partition(".")
    return bool(path.startswith("/files/") and exp.isdigit() and int(exp) > time.time() and sig and secrets.compare_digest(sig, file_sig(path, int(exp))))
# Serving run files (patient-level) with a strict CSP: SVG and XML are served same-origin, so
# a crafted file could otherwise script against this origin.
FILE_CSP = ("default-src 'none'; img-src 'self' data:; style-src 'unsafe-inline'; "
            "sandbox allow-same-origin; frame-ancestors 'self'")   # 'self': the page shows reports in its own panel
# The analytical dashboard is interactive (its own inline script draws the charts), so it needs scripts. They run in an opaque origin
# (sandbox WITHOUT allow-same-origin): the page cannot read this app's session, call its API or reach the run's other files, and
# default-src 'none' means it cannot make any network request. Downloads (CSV/PNG export) and print dialogs are allowed.
DASH_CSP = ("default-src 'none'; img-src data: blob:; style-src 'unsafe-inline'; script-src 'unsafe-inline'; "
            "sandbox allow-scripts allow-downloads allow-modals; frame-ancestors 'self'")
DASH_META = b"script-src 'unsafe-inline'; img-src data: blob:"      # in the dashboard template's own policy (genosuv/data/dashboard/template.html)
# Per-workflow reports a run can hold: (path relative to the run folder, workflow it belongs to, title, kind).
# Only files that exist are offered. html opens in the viewer frame; the rest as plain text.
REPORT_CATALOGUE = [
    ("session_report.html", "Overview", "Session report", "html"),
    ("prepare/prepare_report.html", "Prepare", "Prepare report", "html"),
    ("prepare/metadata_qc.tsv", "Prepare", "Metadata quality", "text"),
    ("prepare/crosswalk.tsv", "Prepare", "Sample ID crosswalk", "text"),
    ("demux/demux_summary.txt", "Demultiplex", "Demultiplex summary", "text"),
    ("demux/demux_run_summary.json", "Demultiplex", "Demultiplex run summary (JSON)", "text"),
    ("results/02_qc/multiqc_report.html", "Read QC", "MultiQC read quality", "html"),
    ("results/multiqc_report.html", "Read QC", "MultiQC read quality", "html"),
    ("results/consensus_qc.tsv", "Genome QC", "Consensus genome QC", "text"),
    ("results/07_phylo/tree_input_status.tsv", "Tree", "Tree input status", "text"),
    ("results/phylo_signal_status.tsv", "Tree", "Phylogenetic signal", "text"),
    ("results/treetime_summary.tsv", "Evolution", "TreeTime summary", "text"),
    ("results/assay_summary.tsv", "Assays", "Diagnostic assay summary", "text"),
    ("results/gpc_summary.tsv", "GPC", "GPC summary", "text"),
    ("results/sample_table.tsv", "Results", "Sample table", "text"),
    ("results/dashboard.html", "Results", "Analytical dashboard", "html"),
    ("results/genosuv_report.html", "Results", "Pipeline report", "html"),
    ("genosuv_report.html", "Results", "Pipeline report", "html"),
    ("results/27_quarto/report.html", "Results", "Editable report (Quarto)", "html"),
    ("results/25_denovo/denovo_summary.tsv", "Genome QC", "De novo assembly summary", "text"),
    ("results/25_denovo/denovo_decisions.tsv", "Genome QC", "De novo assembly decisions", "text"),
    ("results/23_beast/beast_status.tsv", "Evolution", "BEAST skygrid status", "text"),
    ("results/24_transmission/transmission_status.tsv", "Evolution", "Transmission trees status", "text"),
    ("results/26_epitopes/epitope_status.txt", "GPC", "Epitope prediction status", "text"),
    ("results/26_epitopes/glyco_scan.tsv", "GPC", "Glycosylation sequon scan", "text"),
    ("results/29_epi_models/rt.tsv", "Case-count models", "Effective reproduction number (Rt)", "text"),
    ("results/29_epi_models/nowcast.tsv", "Case-count models", "Nowcast of recent weeks", "text"),
    ("results/29_epi_models/anomalies.tsv", "Case-count models", "Unusual weeks", "text"),
    ("results/29_epi_models/seir_scenarios.tsv", "Case-count models", "SEIR scenarios", "text"),
    ("results/29_epi_models/caveats.txt", "Case-count models", "Caveats of the case-count models", "text"),
    ("results/28_submission/validation_report.tsv", "Submission", "Submission validation report", "text"),
    ("results/davt/CHANGELOG.tsv", "DAVT", "DAVT payload changelog", "text"),
    ("results/pipeline_info/report.html", "Run", "Nextflow execution report", "html"),
]


def run_reports(run: Path) -> list[dict]:
    """The reports that exist for one run, in workflow order, each with a size and a modified time."""
    out, seen = [], set()
    for rel, wf, title, kind in REPORT_CATALOGUE:
        f = run / rel
        if f.is_file() and (wf, title) not in seen:
            seen.add((wf, title))
            st = f.stat()
            out.append({"path": rel, "workflow": wf, "title": title, "kind": kind, "bytes": st.st_size, "modified": int(st.st_mtime),
                        "interactive": rel.endswith("dashboard.html")})        # the dashboard's own scripts run (isolated, see DASH_CSP); other reports stay inert
    return out


def is_dashboard_page(data: bytes) -> bool:
    """True for a page GenoSuv's own dashboard writer produced (it carries the writer's exact content policy in its first bytes). Only such a page may run scripts."""
    return data[:3000].lstrip().lower().startswith(b"<!doctype html") and DASH_META in data[:3000]


INPUT_STEPS = ("pathogen", "data", "sheet")      # the three steps whose answers define a run; they are fixed when the run is created
FREE_KEYS = ("params", "mode", "kind", "run_name", "fresh", "use_run", "resume", "refs")   # what may still change between creating a run and starting it
RECENT_STARTS: dict = {}     # setup fingerprint -> (job id, run name, time): a repeated request for the same thing is the same run, not a second one
DUP_WINDOW = 20              # seconds: a second identical request this soon after the first is a double click


def start_fingerprint(body: dict) -> str:
    import hashlib
    return hashlib.sha1(json.dumps(body, sort_keys=True, default=str).encode("utf-8")).hexdigest()


def recent_start(key: str):
    """(job id, run name) of an identical start that is still running or began within DUP_WINDOW seconds, else None."""
    with LOCK:
        hit = RECENT_STARTS.get(key)
        if hit and (JOBS.get(hit[0], {}).get("state") == "running" or time.time() - hit[2] < DUP_WINDOW):
            return hit[0], hit[1]
    return None


def remember_start(key: str, jid: str, run: str) -> None:
    with LOCK:
        RECENT_STARTS[key] = (jid, run, time.time())
        for k in [k for k, v in RECENT_STARTS.items() if time.time() - v[2] > 3600 and JOBS.get(v[0], {}).get("state") != "running"]:
            RECENT_STARTS.pop(k, None)


NAME_RE = re.compile(r"[^A-Za-z0-9_.-]+")
JOBS: dict[str, dict] = {}
SLOG = None   # SessionLog of the active working folder (None while it is unavailable)
TERM = None   # PowerShell terminal rooted in the working folder (None while unavailable)
ALLOW_TERMINAL = True   # set False when the server listens on a non-loopback address
WS = None     # workspace.Workspace: the active working folder
API_LEVEL = 25   # bump whenever an endpoint the page depends on is added, AND the 'genosuv-need-api' meta in data/wizard.html: the page asks for it, so a page newer than its server is caught
PAGE = b""      # wizard.html, read ONCE per server process so the page and the API code always come from the same version
BUILD = ""
SERVER_ARGV: list[str] = []
LOCK = threading.Lock()
GIT_LOCK = threading.Lock()

CSS = """body{font:15px system-ui,sans-serif;margin:0;background:#f6f7f9;color:#1c2330}
header{background:#14365d;color:#fff;padding:14px 24px}header h1{margin:0;font-size:19px}
main{max-width:980px;margin:20px auto;padding:0 16px}
section{background:#fff;border:1px solid #dde1e8;border-radius:8px;padding:16px 20px;margin-bottom:16px}
h2{margin:0 0 10px;font-size:16px}label{display:block;margin:8px 0 2px;font-weight:600;font-size:13px}
input[type=text],input[type=file],input[type=number]{width:100%;box-sizing:border-box;padding:6px}
button{margin-top:12px;background:#14365d;color:#fff;border:0;border-radius:6px;padding:8px 16px;cursor:pointer}
table{border-collapse:collapse;width:100%}td,th{border-bottom:1px solid #e6e9ee;padding:5px 8px;text-align:left;font-size:13px}
pre{background:#0f1722;color:#d8e1ee;padding:12px;border-radius:6px;overflow:auto;max-height:420px;font-size:12px}
.note{color:#5a6577;font-size:13px}.err{color:#b3261e}.ok{color:#1b7a3a}a{color:#14529e}"""


def page(title: str, body: str, refresh: int = 0) -> bytes:
    meta = f'<meta http-equiv="refresh" content="{refresh}">' if refresh else ""
    return (f"<!doctype html><html><head><meta charset=utf-8><meta name=viewport content='width=device-width,initial-scale=1'>"
            f"{meta}<title>{html.escape(title)}</title><style>{CSS}</style></head><body>"
            f"<header><h1>GenoSuv <small>v{__version__}</small></h1></header><main>{body}</main></body></html>").encode()


def safe_name(s: str, default: str = "run") -> str:
    s = NAME_RE.sub("_", (s or "").strip()).strip("._")
    return s[:60] or default


def parse_multipart(headers, raw: bytes):
    """Return (fields, files) from a multipart/form-data body. Works on Python 3.13+ (no cgi)."""
    msg = BytesParser(policy=HTTP).parsebytes(b"Content-Type: " + headers["Content-Type"].encode() + b"\r\n\r\n" + raw)
    fields, files = {}, {}
    for part in msg.iter_parts():
        name = part.get_param("name", header="content-disposition")
        fn = part.get_filename()
        data = part.get_payload(decode=True) or b""
        if fn:
            files[name] = (Path(fn).name, data)
        elif name:
            fields[name] = data.decode("utf-8", "replace")
    return fields, files


def _env():
    env = dict(os.environ)
    pkg = str(Path(__file__).resolve().parent.parent)
    env["PYTHONPATH"] = pkg + os.pathsep + env.get("PYTHONPATH", "")
    # Everything a job prints is read as UTF-8. Python children on Windows would otherwise write the console code page,
    # and tools such as micromamba and Nextflow print UTF-8 box-drawing characters that showed up as "â”€â”€".
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONUTF8"] = "1"
    from . import ncbi
    return ncbi.child_env(env)             # the NCBI key, when the user has set one: for commands that look things up at NCBI


def _err(e: Exception) -> str:
    """Expected errors (bad input, git/BaseSpace problems) are shown as plain sentences; unexpected ones keep their class name."""
    plain = (ValueError, gitops.GitError, FileNotFoundError, PermissionError)
    try:
        from .basespace import BSError
        plain += (BSError,)
    except ImportError:
        pass
    return str(e) if isinstance(e, plain) else f"{type(e).__name__}: {e}"


# Markers of the work a job starts INSIDE the WSL distribution. Killing wsl.exe on the
# Windows side leaves these running: a cancelled pipeline kept nextflow and its Docker
# containers alive, holding the run directory and the .nextflow lock.
WSL_JOB_MARKERS = ["nextflow", "genosuv", "bcl-convert"]


def _job_markers(run_path) -> list:
    """Patterns that identify THIS job's processes inside WSL: its run folder.

    The generic WSL_JOB_MARKERS ('nextflow', 'genosuv', ...) match every such process in the
    distribution, including another run's. A run folder path is on the command line of the
    nextflow and genosuv processes the job started (-w / --outdir / cwd arguments)."""
    if not run_path:
        return []
    try:
        w = wizard.win_to_wsl(str(run_path))
    except Exception:  # noqa: BLE001
        w = None
    return [w] if w else []


def _kill_tree(job_proc, run_path=None):
    """Stop a job and everything it started, on both sides of WSL. See genosuv.proc.

    With a run path only that run's WSL processes are signalled; without one (unknown job) the
    broad markers are used, because leaving a pipeline running after Cancel is the worse error."""
    return proc_mod.kill_tree(job_proc, wsl_markers=_job_markers(run_path) or WSL_JOB_MARKERS)


def _persist(job: dict, state: str | None = None):
    """Write runs/<run>/run_state.json: config + status of the latest attempt, so it can be resumed after a failure or restart."""
    try:
        run = Path(job["run_path"])
        st = wizard.read_state(run) or {"history": []}
        st.update(kind=(job.get("cfg") or {}).get("kind"), cfg=job.get("cfg") or {}, state=state or job["state"],
                  step=job.get("step", ""), started=job["started"], finished=job.get("finished"))
        hist = [h for h in st.get("history", []) if h.get("job") != job["id"]]
        hist.append({"job": job["id"], "state": st["state"], "started": job["started"], "finished": job.get("finished"),
                     "step": job.get("step", ""), "steps": job.get("steps_done", [])})
        st["history"] = hist[-20:]
        wizard.write_state(run, st)
    except Exception:  # noqa: BLE001  (bookkeeping must never break a run)
        pass


def _finish(job_id: str, job: dict):
    job["finished"] = time.time()
    # A setup job installs Docker/Nextflow/the image: drop the cached environment probe so the
    # page shows the new state at once instead of up to ENV_CACHE_SECONDS of stale "missing".
    wizard._ENV_CACHE.update(at=0.0, value=None)
    slog = job.get("slog")
    _persist(job, "cancelled" if job.get("cancel") else None)
    if job.get("cfg") is not None:                       # every finished/failed/cancelled session gets an up-to-date report
        try:
            sessionreport.write(job["run_path"], slog.dir if slog else None)
        except Exception:  # noqa: BLE001  (a report problem must never break the run)
            pass
        try:
            from . import runrecord          # a small aggregate record, so runs can be compared without opening them
            runrecord.write(job["run_path"])
        except Exception:  # noqa: BLE001  (bookkeeping must never break the run)
            pass
    if slog:
        try:
            slog.event("job_end", job=job_id, state=job["state"], seconds=int(job["finished"] - job["started"]))
            slog.save_job_log(job_id, job["log"])
            slog.snapshot_tree()
        except Exception:  # noqa: BLE001  (logging must never break a job)
            pass


def exit_meaning(rc: int) -> str:
    """What an exit code usually means, in words (the number alone tells a user nothing)."""
    if rc in (137, -9):
        return "the program was killed, usually because it ran out of memory (raise the memory limit of Docker or WSL, or run a smaller test)"
    if rc in (143, -15):
        return "the program was terminated"
    if rc == 124:
        return "the program timed out"
    if rc == 127:
        return "a program the step needs was not found (see Set up this computer)"
    if rc == 126:
        return "a program could not be run (permission)"
    if rc < 0:
        return f"the program was stopped by signal {-rc}"
    if rc == 2:
        return "the command was given settings it does not accept"
    return "the step reported a failure"


def _fail(job: dict, rec: dict | None, title: str, why: str, tail_from: int | None = None):
    """Record a failed run IN THE LOG, where the console shows it: a run must never stop without saying why (errors in red, last output repeated
    so the reason is at the bottom, not only somewhere above)."""
    if rec is not None and rec.get("finished") is None:
        rec["finished"] = time.time()
    job["state"] = "failed"
    tail = [x for x in (job["log"][tail_from or 0:] if tail_from is not None else job["log"]).splitlines() if x.strip()][-6:]
    job["log"] += f'\nERROR: step "{title}" {why}\n'
    if tail:
        job["log"] += "ERROR: the last lines of output were:\n" + "\n".join("    " + x[:240] for x in tail) + "\n"
    job["log"] += "ERROR: the run has stopped. The first line marked ERROR above is usually the cause; nothing after it was run.\n"


def run_job(job_id: str, steps: list[dict], cwd: Path):
    """Run steps one after another in a background thread, streaming output into the job log.

    Whatever goes wrong - a program that fails, one that cannot start, a bug in this function - ends with the job marked failed and an ERROR in
    the log (the console shows it in red). A thread that died silently used to leave the run 'in progress' for ever."""
    job = JOBS[job_id]
    title, rec = "", None
    try:
        job["steps"] = [s["title"] for s in steps]
        for n, st in enumerate(steps, 1):
            title = st["title"]
            job.update(step_no=n, step=title, progress_file=st.get("progress"))
            job["log"] += "\n=== " + title + " ===\n$ " + " ".join(map(str, st["argv"]))[:300] + "\n"
            mark = len(job["log"])
            rec = {"title": title, "started": time.time(), "finished": None, "rc": None}
            job.setdefault("steps_done", []).append(rec)
            try:
                proc = subprocess.Popen([str(x) for x in st["argv"]], cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                        text=True, encoding="utf-8", errors="replace", env=_env(),
                                        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
                                        # own session/process group on POSIX: Cancel signals the group, and
                                        # without this the job shares the SERVER's group and Cancel would
                                        # signal the server itself
                                        start_new_session=(os.name != "nt"))
            except Exception as e:  # noqa: BLE001
                rec.update(rc=-1)
                _fail(job, rec, title, f"could not start: {type(e).__name__}: {e}", mark)
                return
            job["proc"] = proc
            try:
                for line in proc.stdout:
                    job["log"] += line.replace("\x00", "")
                    if len(job["log"]) > 400000:
                        cut = len(job["log"]) - 200000
                        job["log"] = job["log"][-200000:]
                        mark = max(0, mark - cut)
                rc = proc.wait()
            except Exception as e:  # noqa: BLE001
                rec.update(rc=-1)
                _fail(job, rec, title, f"stopped while its output was being read: {type(e).__name__}: {e}", mark)
                return
            rec.update(finished=time.time(), rc=rc)
            if job.get("cancel"):
                job["state"] = "failed"
                job["log"] += "\nWARNING: cancelled by you. The run was stopped; nothing after this step was run.\n"
                return
            if rc != 0:
                _fail(job, rec, title, f"stopped with exit code {rc}: {exit_meaning(rc)}", mark)
                return
        job["state"] = "done"
    except Exception as e:  # noqa: BLE001
        import traceback
        _fail(job, rec, title or "(starting)", f"stopped because GenoSuv itself hit a problem: {type(e).__name__}: {e}")
        job["log"] += "\n" + traceback.format_exc() + "\n"
    finally:
        try:
            _finish(job_id, job)
        except Exception as e:  # noqa: BLE001
            job["log"] += f"\nERROR: the run's record could not be saved: {type(e).__name__}: {e}\n"
            job["state"] = job["state"] if job["state"] != "running" else "failed"


def start_job(label: str, steps, run_dir: Path, cwd: Path, cfg: dict | None = None) -> str:
    """steps: list of dicts {title, argv, progress} or legacy lists of genosuv sub-command arguments."""
    norm = [st if isinstance(st, dict) else {"title": "genosuv " + st[0], "argv": [sys.executable, "-m", "genosuv", *st]}
            for st in steps]
    job_id = f"{int(time.time() * 1000)}-{safe_name(label)}"
    with LOCK:
        JOBS[job_id] = {"id": job_id, "slog": SLOG, "cfg": cfg, "run_path": str(run_dir),
                        "label": label, "state": "running", "log": "", "run": run_dir.name, "started": time.time(),
                        "steps": [], "step_no": 0, "step": "", "progress_file": None}
    if cfg is not None:
        _persist(JOBS[job_id])
    if SLOG:
        SLOG.event("job_start", job=job_id, label=label, run=run_dir.name, steps=" > ".join(st["title"] for st in norm))
    # The server's --root is only the directory jobs start in. If it does not exist (a mistyped --root, a
    # drive that is gone) Popen fails with "WinError 267: the directory name is invalid" and the job dies
    # before it starts, which reads like a bug in the job. The run folder always exists by now.
    cwd = cwd if cwd and Path(cwd).is_dir() else run_dir
    threading.Thread(target=run_job, args=(job_id, norm, cwd), daemon=True).start()
    return job_id


def job_json(job_id: str, runs: Path) -> dict | None:
    j = JOBS.get(job_id)
    if not j:
        return None
    prog = None
    if j.get("progress_file"):
        try:
            prog = json.loads(Path(j["progress_file"]).read_text(encoding="utf-8", errors="replace"))
        except Exception:  # noqa: BLE001
            prog = None
    run = runs / j["run"]
    rep = next((n for n in ("results/genosuv_report.html", "genosuv_report.html", "prepare/prepare_report.html") if (run / n).exists()), "")
    refs = run / "refs" / "lasv_refs.fasta"
    try:
        from . import nftrack
        tasks = nftrack.progress(run)                      # per-process task counts: the left panel's spinners and ticks follow these
    except Exception:  # noqa: BLE001
        tasks = {}
    return {"label": j["label"], "state": j["state"], "log": j["log"][-30000:], "run": j["run"], "step": j["step"], "tasks": tasks,
            "step_no": j["step_no"], "steps": len(j["steps"]), "progress": prog,
            # `started` lets the page tick the clock itself: an elapsed figure that only moves
            # when a poll succeeds freezes the moment one fails.
            "started": j["started"], "finished": j.get("finished"), "now": time.time(),
            "elapsed": int((j["finished"] if j.get("finished") else time.time()) - j["started"]), "report": rep,
            "refs": str(refs) if refs.exists() else "",
            # where a "fetch by accession" / "fetch context" job left its files (the page offers them as the input)
            "fetched": _fetched(run / "fetched"), "context": str(run / "context" / "context.fasta") if (run / "context" / "context.fasta").exists() else ""}


def _fetched(d: Path) -> dict:
    """What `genosuv fetch` wrote into d: {'input': folder, 'metadata': file, 'kind': 'fasta'|'fastq', 'n': samples} or {}."""
    try:
        prov = json.loads((d / "fetch.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    sub = "genomes" if prov.get("kind") == "fasta" else "reads"
    return {"input": str(d / sub), "metadata": str(d / "metadata.tsv"), "kind": prov.get("kind"), "n": len(prov.get("items", [])), "warnings": prov.get("warnings", [])}


PAGE_SRC = Path(__file__).parent / "data" / "wizard.html"
_PAGE_MTIME = 0.0


def _build_page():
    """Read the page and stamp its build id into it."""
    global PAGE, BUILD, _PAGE_MTIME
    import hashlib
    raw = PAGE_SRC.read_bytes()
    help_block = _help_block()                      # help.css + help.json + help.js, inlined: the page works offline
    BUILD = hashlib.sha1(raw + help_block + str(API_LEVEL).encode() + __version__.encode()).hexdigest()[:10]
    PAGE = raw.replace(b"<!--GENOSUV_HELP-->", help_block).replace(b"__BUILD__", BUILD.encode()).replace(b"__API__", str(API_LEVEL).encode())
    _PAGE_MTIME = _page_mtime()


HELP_FILES = ("help.css", "help.json", "help.js")


def _help_block() -> bytes:
    """The help UI as one block of HTML. Missing files only mean the page has no help icons: they never stop the page."""
    d = PAGE_SRC.parent
    try:
        css, js = (d / "help.css").read_text(encoding="utf-8"), (d / "help.js").read_text(encoding="utf-8")
        data = (d / "help.json").read_text(encoding="utf-8").replace("</", "<\\/")
    except OSError:
        return b""
    return f'<style id="gs-help-css">{css}</style><script type="application/json" id="gs-help-data">{data}</script><script id="gs-help-js">{js}</script>'.encode("utf-8")


def _page_mtime() -> float:
    """The newest change among the page and its help files (so editing any of them shows up without a restart)."""
    try:
        return max([PAGE_SRC.stat().st_mtime] + [(PAGE_SRC.parent / n).stat().st_mtime for n in HELP_FILES if (PAGE_SRC.parent / n).exists()])
    except OSError:
        return 0.0


def current_page() -> bytes:
    """The page, re-read when the file on disk has changed.

    Without this, the server holds the copy it read at startup: the Reload button says it
    ignores caches, but the stalest cache was the server's own, and the only way to see an
    updated page was to stop and start the server."""
    try:
        if _page_mtime() != _PAGE_MTIME:
            _build_page()
    except OSError:
        pass
    return PAGE


def _activate():
    """(Re)initialise per-workspace state: session log, terminal, interrupted-run marking, tree snapshot.
    Safe when the folder is unavailable."""
    global SLOG, TERM
    if not WS.available():
        SLOG = TERM = None
        return
    SLOG = sessionlog.SessionLog(WS.path)
    TERM = terminal.Terminal(WS.path, log=SLOG, allow=ALLOW_TERMINAL)
    SLOG.event("server_start", version=__version__, root=str(WS.path))
    for d in sorted(p for p in WS.path.iterdir() if p.is_dir() and not p.name.startswith(".")):
        st = wizard.read_state(d)
        if st and st.get("state") == "running":      # the previous server/PC stopped while this run was in progress
            st["state"] = "interrupted"
            st["finished"] = st.get("finished") or time.time()
            wizard.write_state(d, st)
            SLOG.event("job_interrupted", run=d.name, step=st.get("step", ""))
    SLOG.snapshot_tree()


def _restart():
    """Start a fresh server with the same arguments, then exit. The new process retries binding the port until this one lets go."""
    args = [sys.executable, "-m", "genosuv", *SERVER_ARGV]
    if "--no-window" not in args:
        args.append("--no-window")          # the page that asked for the restart reconnects by itself
    child_env = dict(os.environ, GENOSUV_RESTART_TOKEN=SESSION_TOKEN)   # same token: the open page keeps working
    subprocess.Popen(args, creationflags=(getattr(subprocess, "DETACHED_PROCESS", 0) | getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)) if os.name == "nt" else 0,
                     stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL, close_fds=True,
                     start_new_session=(os.name != "nt"), env=child_env)
    time.sleep(0.5)
    os._exit(0)


class ExclusiveHTTPServer(ThreadingHTTPServer):
    """A server that REFUSES to share its port.

    http.server sets allow_reuse_address = 1, which on Windows means SO_REUSEADDR: a second
    process can bind a port that is already being listened on, and the two then split incoming
    connections unpredictably. In practice that meant `genosuv serve` silently started
    alongside an older server and the page talked to whichever accepted first - which looked
    like "this GenoSuv server is out of date", because sometimes it was.

    Refusing the bind turns that into a clear message instead. On POSIX, allow_reuse_address
    only permits rebinding a port in TIME_WAIT, which is harmless, but a running listener is
    still refused there, so the behaviour is now the same on both."""

    allow_reuse_address = False

    def server_bind(self):
        if os.name == "nt":
            import socket
            # Windows' own flag for "nobody else may bind this port", the opposite of SO_REUSEADDR
            try:
                self.socket.setsockopt(socket.SOL_SOCKET, getattr(socket, "SO_EXCLUSIVEADDRUSE", -5), 1)
            except OSError:
                pass
        return super().server_bind()


def make_handler(root: Path, workdir: str | None = None, use_config: bool = False):
    """root: legacy base (default working folder = <root>/runs). workdir/use_config: explicit or saved user choice."""
    global WS, PAGE, BUILD
    root = Path(root).resolve()
    _build_page()
    WS = workspace.resolve_start(root, workdir, use_config)
    if not WS.available() and (WS.source == "default" or (WS.source in ("cli", "env") and workspace.check(str(WS.path), probe_wsl=False)["ok"])):
        WS.path.mkdir(parents=True, exist_ok=True)           # the default, or a folder the user explicitly named and that is creatable
    _activate()

    class H(BaseHTTPRequestHandler):
        server_version = "GenoSuv"

        @property
        def runs(self) -> Path:
            return WS.path

        def log_message(self, *a):  # quiet
            pass

        # ---------------------------------------------------------- helpers
        def send(self, code: int, body: bytes, ctype="text/html; charset=utf-8", cookie: bool = False,
                 csp: str | None = None, no_store: bool = False):
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Content-Security-Policy", csp or "frame-ancestors 'none'")
            self.send_header("Referrer-Policy", "no-referrer")
            if no_store:
                # the app shell changes with the program: never let a browser keep an old one
                self.send_header("Cache-Control", "no-store, must-revalidate")
            if cookie and not getattr(self.server, "no_token", False):
                # So the page's own fetches carry the token without it sitting in every URL.
                self.send_header("Set-Cookie",
                                 f"{self.cookie_name()}={SESSION_TOKEN}; Path=/; SameSite=Strict; HttpOnly")
            self.end_headers()
            self.wfile.write(body)

        def cookie_name(self) -> str:
            """One cookie per port. Browsers share cookies across ports of the same host, so two GenoSuv servers on 127.0.0.1 (an older one still
            running, a second started on another port) overwrote each other's key and every page then sent the other server's key: 'Failed to fetch'."""
            try:
                return f"genosuv_token_{self.server.server_address[1]}"
            except (AttributeError, IndexError, TypeError):
                return "genosuv_token"

        def redirect(self, to: str):
            self.send_response(303)
            self.send_header("Location", to)
            self.end_headers()

        def same_origin(self) -> bool:
            host = self.headers.get("Host", "")
            org = self.headers.get("Origin")
            return org is None or urlparse(org).netloc == host

        # ---------------------------------------------------------- GET
        NO_WS = ("/api/workspace", "/api/env", "/api/browse", "/api/detect", "/api/params", "/api/defaults", "/api/ncbi", "/api/fetch", "/api/setup", "/api/envinfo", "/api/wslconfig", "/api/git", "/api/bs", "/api/inputs")

        def unavailable_msg(self) -> str:
            return (f"The working folder {WS.path} is not available (drive disconnected or folder removed). Reconnect it and press Retry, "
                    "or choose another working folder.")

        def jsend(self, code: int, obj):
            self.send(code, json.dumps(obj).encode(), "application/json; charset=utf-8")

        def token_ok(self) -> bool:
            """True when the request carries this session's token.

            Accepted in the X-GenoSuv-Token header (API calls from the page) or a `t` query
            parameter / cookie (links the page builds). Loopback access alone is not
            authentication: any local program can reach 127.0.0.1."""
            if getattr(self.server, "no_token", False):
                return True
            tok = (self.headers.get("X-GenoSuv-Token")
                   or parse_qs(urlparse(self.path).query).get("t", [""])[0])
            if not tok:
                cookie = self.headers.get("Cookie") or ""
                for part in cookie.split(";"):
                    k, _, v = part.strip().partition("=")
                    if k == self.cookie_name():
                        tok = v
                        break
            if tok and secrets.compare_digest(tok, SESSION_TOKEN):
                return True
            u = urlparse(self.path)
            return file_link_ok(unquote(u.path), parse_qs(u.query))                # a signed link to this one file

        def host_ok(self) -> bool:
            """Refuse requests whose Host header is not a loopback name (DNS-rebinding protection)."""
            h = (self.headers.get("Host") or "").rsplit(":", 1)[0].strip("[]").lower()
            return h in ("127.0.0.1", "localhost", "::1") or getattr(self.server, "allow_remote", False)

        def do_GET(self):
            if not self.host_ok():
                return self.send(403, page("Forbidden", "<section>Unexpected Host header.</section>"))
            u = urlparse(self.path)
            path = unquote(u.path)
            # Everything except the bare health check needs this session's token: the UI has no
            # login, and "it is only on localhost" is not access control - every program on the
            # machine can reach a loopback port.
            if path not in ("/healthz",) and not self.token_ok():
                return self.send(403, page("Forbidden",
                                           "<section>Open GenoSuv from the link printed by "
                                           "<code>genosuv serve</code> (or from the GenoSuv window): this "
                                           "address needs the session key that was printed with it.</section>"))
            if path == "/healthz":                      # public and empty: lets a second start find this window (see running_instance)
                return self.send(200, b"ok", "text/plain; charset=utf-8")
            if path == "/":
                return self.send(200, current_page(), cookie=True, no_store=True)
            if path == "/classic":
                return self.send(200, page("GenoSuv", self.home()), cookie=True)
            if path.startswith("/api/"):
                if not self.token_ok():
                    return self.jsend(403, {"error": "this request did not come from the GenoSuv page "
                                                     "open on this computer (missing or wrong session token)"})
                if not WS.available() and not path.startswith(self.NO_WS):
                    return self.jsend(503, {"error": self.unavailable_msg(), "workspace": WS.describe()})
                try:
                    return self.api_get(path, parse_qs(u.query))
                except pathguard.PathBlocked as e:
                    return self.jsend(403, {"error": str(e), "blocked": True})
                except Exception as e:  # noqa: BLE001
                    return self.jsend(400, {"error": _err(e)})
            if path.startswith("/job/"):
                j = JOBS.get(path[5:])
                if not j:
                    return self.send(404, page("Not found", "<section>Unknown job.</section>"))
                cls = {"running": "", "done": "ok", "failed": "err"}[j["state"]]
                body = (f"<section><h2>{html.escape(j['label'])} — <span class='{cls}'>{j['state']}</span></h2>"
                        f"<pre>{html.escape(j['log'][-60000:])}</pre>"
                        f"<p><a href='/files/{quote(j['run'])}/'>Open run folder</a> · <a href='/'>Home</a></p></section>")
                return self.send(200, page("Job", body, refresh=2 if j["state"] == "running" else 0))
            if path.startswith("/files/") or path == "/classic":
                if not WS.available():
                    return self.send(503, page("Unavailable", f"<section class=err>{html.escape(self.unavailable_msg())}</section>"))
            if path.startswith("/files/"):
                return self.files(path[7:])
            self.send(404, page("Not found", "<section>Not found.</section>"))

        def home(self) -> str:
            rows = ""
            for d in sorted(p for p in self.runs.iterdir() if p.is_dir() and not p.name.startswith(".")):
                rep = [n for n in ("genosuv_report.html", "prepare_report.html", "results/genosuv_report.html",
                                   "prepare/prepare_report.html") if (d / n).exists()]
                link = f" · <a href='/files/{quote(d.name)}/{quote(rep[0])}'>report</a>" if rep else ""
                rows += f"<tr><td>{html.escape(d.name)}</td><td><a href='/files/{quote(d.name)}/'>files</a>{link}</td></tr>"
            jobs = "".join(f"<tr><td><a href='/job/{quote(k)}'>{html.escape(v['label'])}</a></td><td>{v['state']}</td></tr>"
                           for k, v in reversed(list(JOBS.items())))
            return f"""
<section><h2>1. Prepare a run</h2>
<p class=note>Validates the SampleSheet against RunInfo cycles, cleans the metadata and reconciles sample IDs.</p>
<form method=post action=/prepare enctype=multipart/form-data>
<label>Run name</label><input type=text name=run placeholder="261031">
<label>SampleSheet (.csv)</label><input type=file name=samplesheet accept=.csv required>
<label>Metadata (.xlsx)</label><input type=file name=metadata accept=.xlsx required>
<label>RunInfo.xml (optional, enables cycle check and repaired sheet)</label><input type=file name=runinfo accept=.xml>
<button>Run prepare</button></form></section>
<section><h2>2. Try the synthetic demo</h2>
<p class=note>Generates a synthetic dataset and runs prepare, QC, lineage screen, summary and report. No real data.</p>
<form method=post action=/demo><label>Samples</label><input type=number name=n value=24 min=6 max=200>
<button>Run demo</button></form></section>
<section><h2>Runs</h2><table>{rows or '<tr><td class=note>No runs yet.</td></tr>'}</table></section>
<section><h2>Jobs</h2><table>{jobs or '<tr><td class=note>No jobs yet.</td></tr>'}</table></section>
<p class=note>The full read-level pipeline (Nextflow + Docker) is launched from the command line; see README. Local use
only: this server has no login and run folders hold patient-level data.</p>"""

        def files(self, rel: str):
            base = Path(os.path.realpath(self.runs))
            target = Path(os.path.realpath(self.runs / rel))
            if target != base and base not in target.parents:
                return self.send(403, page("Forbidden", "<section>Forbidden.</section>"))
            # Dot-folders hold the session log and (in older installs) a browser profile with
            # cookies; they are not run output and are not served or listed. The one exception is
            # the folder-tree snapshot the UI links to.
            hidden = [x for x in target.relative_to(base).parts if x.startswith(".")] if target != base else []
            if hidden and target.name != "folder_tree.txt":
                return self.send(404, page("Not found", "<section>Not found.</section>"))
            if target.is_dir():
                items = "".join(
                    f"<tr><td><a href='/files/{quote(str(c.relative_to(base)).replace(chr(92), '/'))}{'/' if c.is_dir() else ''}'>"
                    f"{html.escape(c.name)}{'/' if c.is_dir() else ''}</a></td><td>{'' if c.is_dir() else c.stat().st_size}</td></tr>"
                    for c in sorted((c for c in target.iterdir() if not c.name.startswith(".")), key=lambda c: (not c.is_dir(), c.name)))
                return self.send(200, page("Files", f"<section><h2>{html.escape(rel or 'runs')}</h2><table>{items}</table>"
                                                    f"<p><a href='/'>Home</a></p></section>"))
            if not target.is_file():
                return self.send(404, page("Not found", "<section>Not found.</section>"))
            ctype = mimetypes.guess_type(target.name)[0] or "application/octet-stream"
            if ctype.startswith("text/html"):  # reports: serve inert-sandboxed
                data = target.read_bytes()
                self.send_response(200)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(data)))
                self.send_header("X-Content-Type-Options", "nosniff")
                self.send_header("Content-Security-Policy", DASH_CSP if (target.name == "dashboard.html" and is_dashboard_page(data)) else FILE_CSP)
                self.end_headers()
                self.wfile.write(data)
                return
            if ctype.startswith("text/") or target.suffix in (".tsv", ".csv", ".json", ".fasta", ".fa", ".txt", ".vcf"):
                ctype = "text/plain; charset=utf-8"
            return self.send_file(target, ctype)

        CHUNK = 1 << 20

        def send_file(self, target, ctype: str):
            """Stream a run file, honouring Range requests.

            Run folders hold multi-gigabyte FASTQ and BAM files; reading one into memory to
            answer a request could use more RAM than the machine has, and without Range a
            viewer could not seek or resume. The body is streamed in chunks instead."""
            size = target.stat().st_size
            rng = (self.headers.get("Range") or "").strip()
            start, end = 0, size - 1
            partial = False
            if rng.startswith("bytes=") and "," not in rng and size:
                spec = rng[6:].strip()
                try:
                    a, _, b = spec.partition("-")
                    if a == "":                      # suffix range: last N bytes
                        start, end = max(0, size - int(b)), size - 1
                    else:
                        start = int(a)
                        end = int(b) if b else size - 1
                    if start >= size or start > end:
                        self.send_response(416)
                        self.send_header("Content-Range", f"bytes */{size}")
                        self.send_header("Content-Length", "0")
                        self.end_headers()
                        return
                    end = min(end, size - 1)
                    partial = True
                except ValueError:
                    start, end, partial = 0, size - 1, False
            length = (end - start + 1) if size else 0
            self.send_response(206 if partial else 200)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(length))
            self.send_header("Accept-Ranges", "bytes")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Content-Security-Policy", FILE_CSP)
            if partial:
                self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
            self.end_headers()
            if self.command == "HEAD" or not length:
                return
            with open(target, "rb") as fh:
                fh.seek(start)
                left = length
                while left > 0:
                    buf = fh.read(min(self.CHUNK, left))
                    if not buf:
                        break
                    try:
                        self.wfile.write(buf)
                    except (BrokenPipeError, ConnectionResetError):
                        return           # the viewer navigated away mid-download
                    left -= len(buf)

        # ---------------------------------------------------------- POST
        def api_get(self, path: str, q: dict):
            if path == "/api/davt/state":                          # the saved contact details and, for one run, the payloads built so far
                from .davt import submitter as _sub
                name = wizard.run_name({"run_name": (q.get("run") or [""])[0]})
                prof = _sub.load_profile()
                rows = []
                cl = self.runs / name / "results" / "davt" / "CHANGELOG.tsv"
                if cl.is_file():
                    lines = cl.read_text(encoding="utf-8", errors="replace").splitlines()
                    hdr = lines[0].split(chr(9)) if lines else []
                    rows = [dict(zip(hdr, ln.split(chr(9)))) for ln in lines[1:]][-10:]
                return self.jsend(200, {"profile": {k: prof.get(k, "") for k in _sub.FIELDS}, "consent": bool(prof.get("consent", True)), "saved": bool(prof),
                                        "env_url": bool(os.environ.get("GENOSUV_DAVT_URL")), "payloads": rows})
            if path == "/api/runs":
                out = []
                for d in sorted(p for p in self.runs.iterdir() if p.is_dir() and not p.name.startswith(".")):
                    rep = next((n for n in ("results/genosuv_report.html", "genosuv_report.html", "prepare/prepare_report.html")
                                if (d / n).exists()), "")
                    out.append({"name": d.name, "report": rep})
                return self.jsend(200, {"runs": out, "version": __version__, "api_level": API_LEVEL, "build": BUILD})
            if path == "/api/wslconfig":
                from . import wslconfig
                return self.jsend(200, wslconfig.status())
            if path == "/api/envinfo":
                from . import envinfo
                info = envinfo.detect(fast=(q.get("full") or ["0"])[0] != "1")
                rec = envinfo.recommend(info)
                return self.jsend(200, {"info": info, "recommendation": rec, "mode": envinfo.effective_mode(info),
                                        "saved": workspace.load_config().get("exec_mode") or "auto", "report": envinfo.report(info)})
            if path == "/api/env":
                return self.jsend(200, {"checks": wizard.env_check()})
            if path == "/api/browse":
                return self.jsend(200, wizard.browse((q.get("path") or [""])[0], self.runs))
            if path == "/api/detect":
                return self.jsend(200, wizard.detect_run(str(pathguard.check((q.get("path") or [""])[0], self.runs))))
            if path == "/api/tree":
                rel = (q.get("path") or [""])[0].strip("/\\")
                base = Path(os.path.realpath(self.runs))
                target = Path(os.path.realpath(self.runs / rel))
                if target != base and base not in target.parents:
                    return self.jsend(403, {"error": "outside the working folder"})
                if not target.is_dir():
                    return self.jsend(404, {"error": "not a folder"})
                return self.jsend(200, {"path": rel, "root": str(self.runs), **sessionlog.children(target)})
            if path == "/api/terminal":
                if TERM is None:
                    return self.jsend(200, {"enabled": False, "shell": "", "shells": [], "cwd": "",
                                            "prompt": "", "history": [],
                                            "note": "no working folder is available"})
                return self.jsend(200, TERM.state())
            if path == "/api/sessions":
                return self.jsend(200, {"events": SLOG.tail(int((q.get("limit") or ["300"])[0])), "session": SLOG.session,
                                        "file": str(SLOG.txt)})
            if path == "/api/console":
                jid = (q.get("job") or [""])[0]
                jobs = [{"id": k, "label": v["label"], "state": v["state"], "run": v["run"]} for k, v in JOBS.items()]
                if not jid:
                    run = [k for k, v in JOBS.items() if v["state"] == "running"]
                    jid = (run or list(JOBS)[-1:] or [""])[-1]
                j = JOBS.get(jid)
                return self.jsend(200, {"jobs": jobs[-30:], "job": jid, "run": j["run"] if j else "", "state": j["state"] if j else "",
                                        "text": j["log"][-12000:] if j else "", "step": j.get("step", "") if j else ""})
            if path == "/api/inputs/detect":
                src = str(pathguard.check((q.get("path") or [""])[0], self.runs))
                meta = (q.get("metadata") or [""])[0]
                return self.jsend(200, wizard.detect_files(src, (q.get("type") or ["auto"])[0], str(pathguard.metadata_ok(meta, self.runs)) if meta else None))
            if path == "/api/inputs/metadata":
                return self.jsend(200, wizard.metadata_preview(str(pathguard.metadata_ok((q.get("path") or [""])[0], self.runs))))
            if path == "/api/browse/roots":
                return self.jsend(200, {"roots": [str(r) for r in pathguard.user_roots()]})
            if path.startswith("/api/bs/"):
                return self.jsend(200, self.bs_get(path[len("/api/bs/"):], q))
            if path == "/api/report":
                name = wizard.run_name({"run_name": (q.get("run") or [""])[0]})
                run = self.runs / name
                if not run.is_dir():
                    return self.jsend(404, {"error": "unknown run"})
                return self.jsend(200, sessionreport.write(run, SLOG.dir if SLOG else None))
            if path == "/api/filelink":                         # a signed link to one run file, for a sandboxed frame
                rel = (q.get("path") or [""])[0].strip("/")
                f = self.runs / rel
                if not rel or not paths.inside(f, self.runs) or not f.is_file():
                    return self.jsend(404, {"error": "no such file in the working folder"})
                exp = int(time.time()) + FILE_LINK_TTL
                url = "/files/" + "/".join(quote(x) for x in rel.split("/"))
                return self.jsend(200, {"url": f"{url}?v={exp}.{file_sig('/files/' + rel, exp)}", "expires": exp})
            if path == "/api/viewers":
                from . import viewers
                return self.jsend(200, {"tools": viewers.status(), "allowed": ALLOW_TERMINAL})
            if path == "/api/run_outputs":                        # one run's outputs by pipeline step, for the Run tab
                from . import runoutputs
                name = wizard.run_name({"run_name": (q.get("run") or [""])[0]})
                run = self.runs / name
                if not paths.inside(run, self.runs) or not run.is_dir():
                    return self.jsend(404, {"error": "unknown run"})
                return self.jsend(200, runoutputs.outputs(run))
            if path == "/api/run/cfg":                          # a run's saved setup, so the page can show (and lock) the inputs it was created with
                name = wizard.run_name({"run_name": (q.get("run") or [""])[0]})
                run = self.runs / name
                st = wizard.read_state(run) if paths.inside(run, self.runs) and run.is_dir() else None
                if not st or not st.get("cfg"):
                    return self.jsend(404, {"error": "that run has no saved setup"})
                return self.jsend(200, {"run": name, "state": st.get("state") or "-", "cfg": {k: v for k, v in st["cfg"].items() if not k.startswith("_")}})
            if path == "/api/runs/duplicates":
                from . import runtidy
                with LOCK:
                    running = {v["run"] for v in JOBS.values() if v["state"] == "running"}
                return self.jsend(200, runtidy.duplicates(self.runs, running))
            if path == "/api/run_reports":
                name = wizard.run_name({"run_name": (q.get("run") or [""])[0]})
                run = self.runs / name
                if not run.is_dir():
                    return self.jsend(404, {"error": "unknown run"})
                return self.jsend(200, {"run": name, "reports": run_reports(run)})
            if path == "/api/reports":
                out = []
                for d in sorted(p for p in self.runs.iterdir() if p.is_dir() and not p.name.startswith(".")):
                    st = wizard.read_state(d) or {}
                    sm = (sessionreport._json(d / "session_report.json") or {}).get("summary") or {}
                    out.append({"name": d.name, "state": st.get("state") or ("prepared" if (d / "prepare").exists() else "-"),
                                "problems": sm.get("problems"), "warnings": sm.get("warnings"), "verdict": sm.get("verdict"),
                                "has_report": (d / "session_report.html").exists(), "reports": len(run_reports(d)),
                                "dashboard": (d / "results" / "dashboard.html").is_file(), "has_results": (d / "results" / "11_summary").is_dir(),
                                "dashboard_when": int((d / "results" / "dashboard.html").stat().st_mtime) if (d / "results" / "dashboard.html").is_file() else 0,
                                "when": int(max((x.stat().st_mtime for x in (d / "run_state.json", d / "results") if x.exists()), default=d.stat().st_mtime))})
                return self.jsend(200, {"runs": out})
            if path == "/api/fetch/search":
                from . import fetchacc, pathogens
                try:
                    prof = pathogens.load((q.get("pathogen") or [pathogens.DEFAULT])[0])
                    return self.jsend(200, fetchacc.search(prof, (q.get("kind") or ["genome"])[0], (q.get("country") or [""])[0], (q.get("since") or [""])[0],
                                                           (q.get("until") or [""])[0], int((q.get("limit") or ["15"])[0] or 15)))
                except (fetchacc.FetchError, pathogens.ProfileError, ValueError) as e:
                    return self.jsend(400, {"error": str(e)})
                except Exception as e:  # noqa: BLE001
                    return self.jsend(502, {"error": f"the archive could not be searched ({type(e).__name__}); try again in a moment"})
            if path == "/api/fetch/preview":
                from . import fetchacc, pathogens
                try:
                    prof = pathogens.load((q.get("pathogen") or [pathogens.DEFAULT])[0])
                    return self.jsend(200, fetchacc.preview((q.get("acc") or [""])[0].strip(), prof))
                except (fetchacc.FetchError, pathogens.ProfileError) as e:
                    return self.jsend(400, {"error": str(e)})
                except Exception as e:  # noqa: BLE001
                    return self.jsend(502, {"error": f"the archive could not be asked ({type(e).__name__})"})
            if path == "/api/fetchref":
                from . import fetchref, pathogens
                try:
                    prof = pathogens.load((q.get("pathogen") or [pathogens.DEFAULT])[0])
                except pathogens.ProfileError as e:
                    return self.jsend(400, {"error": str(e)})
                a = prof.antigen or {}
                return self.jsend(200, {"dest": str(self.runs / "references"), "organisms": fetchref.SUGGESTED_OFFTARGETS, "pathogen": prof.name,
                                        "antigen": {"product": a.get("product", ""), "gene": a.get("gene", ""), "from": a.get("derived_from", ""), "length": a.get("protein_length", 0)}})
            if path == "/api/hostref":
                from . import hostref
                ref = self.runs / "references"
                have = {k: str(ref / (v["stem"] + ".fna")) for k, v in hostref.HOSTS.items()
                        if (ref / (v["stem"] + ".fna")).is_file() and (ref / (v["stem"] + ".fna.verified")).is_file()}
                return self.jsend(200, {"options": hostref.options(), "dest": str(ref), "have": have})
            if path == "/api/ncbi":
                from . import ncbi
                return self.jsend(200, ncbi.status())                  # whether a key is set and where from: never the key
            if path == "/api/setup":
                st = installer.status()
                for i in st:
                    can, why = installer.removable(i["id"], st)
                    i["removable"], i["remove_reason"] = can, why
                req = [i for i in st if i["group"] == "required"]
                return self.jsend(200, {"items": st, "required_ok": sum(1 for i in req if i["ok"]), "required_total": len(req),
                                        "platform": "windows" if os.name == "nt" else sys.platform})
            if path.startswith("/api/git/"):
                repo = self.git_repo(q)
                what = path[len("/api/git/"):]
                if what == "status":
                    i = gitops.info(repo)
                    i["gh_logged_in"] = gitops.gh_logged_in() if i.get("gh") else False
                    i["default_repo"] = str(installer.REPO)
                    i["project"] = str(WS.path)             # the page compares it with the project directory it knows: a change of project means a different repository
                    return self.jsend(200, i)
                if what == "log":
                    return self.jsend(200, {"log": gitops.log(repo, int((q.get("n") or ["40"])[0]))})
                if what == "branches":
                    return self.jsend(200, {"branches": gitops.branches(repo)})
                if what == "diff":
                    return self.jsend(200, {"diff": gitops.diff(repo, (q.get("path") or [""])[0], (q.get("staged") or ["0"])[0] == "1")})
                if what == "show":
                    return self.jsend(200, {"text": gitops.show(repo, (q.get("rev") or [""])[0])})
                if what == "commit":                    # one commit for its own tab: message, labels, files changed, patch
                    try:
                        return self.jsend(200, gitops.commit_detail(repo, (q.get("rev") or [""])[0]))
                    except ValueError as e:
                        return self.jsend(400, {"error": str(e)})
                if what == "files":                     # what git tracks here (read-only ls-files)
                    return self.jsend(200, gitops.files(repo))
                if what == "file":                      # one text file inside the repository, for a tab (secrets and binaries are refused)
                    try:
                        return self.jsend(200, gitops.read_file(repo, (q.get("path") or [""])[0]))
                    except ValueError as e:
                        return self.jsend(400, {"error": str(e)})
                if what == "ignore":                    # the .gitignore: the user's own rules and the managed block (read-only)
                    return self.jsend(200, gitops.read_ignore(repo))
                if what == "ignored":                   # is this path ignored, and by which rule?
                    try:
                        return self.jsend(200, gitops.check_ignored(repo, (q.get("path") or [""])[0]))
                    except ValueError as e:
                        return self.jsend(400, {"error": str(e)})
                if what == "filestate":                 # one file's state, for a diff tab
                    try:
                        return self.jsend(200, gitops.file_state(repo, (q.get("path") or [""])[0]))
                    except ValueError as e:
                        return self.jsend(400, {"error": str(e)})
                if what == "scan":
                    return self.jsend(200, {"findings": gitops.scan_staged(repo)})
                return self.jsend(404, {"error": "unknown endpoint"})
            if path == "/api/workspace":
                return self.jsend(200, WS.describe())
            if path == "/api/workspace/check":
                return self.jsend(200, workspace.check((q.get("path") or [""])[0]))
            if path == "/api/params":
                from . import pathogens, pipeline_steps
                return self.jsend(200, {"params": wizard.PARAMS, "saved": self.user_defaults(),
                                        "pathogens": pathogens.describe(), **pipeline_steps.describe()})
            if path == "/api/resumable":
                return self.jsend(200, {"runs": wizard.resumable(self.runs)})
            if path == "/api/disk":
                return self.jsend(200, {"free": wizard.free_bytes(self.runs)})
            if path.startswith("/api/job/"):
                jid = path[9:]
                j = job_json(jid, self.runs)
                if j:
                    return self.jsend(200, j)
                # The job is not in memory: the server was restarted while it ran (or since it
                # finished). Answering 404 and nothing else left the page showing "In progress"
                # for ever, frozen at whatever percentage it last saw. The run's own saved
                # state is the answer.
                run = (q.get("run") or [""])[0]
                st = wizard.read_state(self.runs / run) if run else None
                if st:
                    return self.jsend(200, {"label": st.get("kind") or "run", "state": st.get("state") or "interrupted",
                                            "log": "", "run": run, "step": st.get("step", ""), "step_no": 0,
                                            "steps": 0, "progress": None, "started": st.get("started"),
                                            "finished": st.get("finished"), "now": time.time(),
                                            "elapsed": int((st.get("finished") or time.time()) - (st.get("started") or time.time())),
                                            "report": "", "refs": "", "from_saved_state": True,
                                            "note": "this run is no longer being watched by the server "
                                                    "(it was restarted). Its saved state is shown; press Resume "
                                                    "to continue from the last finished step."})
                return self.jsend(404, {"error": "unknown job", "hint": "the server was restarted since this job ran"})
            self.jsend(404, {"error": "unknown endpoint"})

        def saved_cfg(self, body: dict, run: Path) -> dict:
            """What is stored for resume: the request plus the full effective settings, so a later resume is exact."""
            cfg = {k: v for k, v in body.items() if not k.startswith("_")}
            try:
                cfg["params"] = json.loads((run / "params_used.json").read_text(encoding="utf-8"))
            except (OSError, ValueError):
                pass
            return cfg

        def latest_session(self) -> Path | None:
            """The most recent run session folder in the working folder, if there is one."""
            try:
                sessions = [p for p in self.runs.iterdir()
                            if p.is_dir() and not p.name.startswith(".") and (p / wizard.STATE_FILE).exists()]
            except OSError:
                return None
            return max(sessions, key=lambda p: p.stat().st_mtime, default=None)

        def git_repo(self, src) -> Path:
            """The folder git operates on.

            It is a run session folder inside the working folder - that is what a user wants
            under version control: the settings, reports and tables of one run. It used to
            default to the GenoSuv source checkout, so pressing Initialise in the Git panel
            acted on the program's own code rather than on their data.

            Anything outside the working folder is refused: opening an arbitrary directory as a
            repository means reading a .git/config somebody else may have written."""
            raw = (src.get("repo") or [""])[0] if isinstance(src.get("repo"), list) else (src.get("repo") or "")
            if not raw:
                saved = workspace.load_config().get("git_repo") or ""
                if saved and WS.available() and paths.inside(saved, WS.path) and Path(saved).is_dir():
                    raw = saved
            if not raw:
                latest = self.latest_session()
                raw = str(latest) if latest else str(WS.path)
            return gitops.valid_repo(raw, allowed_roots=[WS.path] if WS.available() else None)

        def bs_client(self):
            exe = basespace.find_bs("")
            if not exe:
                raise ValueError("The BaseSpace CLI is not installed. Install it from Set up this computer.")
            return basespace.BS(exe)

        def bs_get(self, what: str, q: dict) -> dict:
            if what == "status":
                exe = basespace.find_bs("")
                if not exe:
                    return {"found": False}
                b = basespace.BS(exe)
                ver = ""
                try:
                    ver = (proc_mod.run([*exe, "--version"], timeout=20)[1] or "").strip().splitlines()[0]
                except Exception:  # noqa: BLE001
                    pass
                return {"found": True, "cli": exe[0], "version": ver, "logged_in": b.logged_in(), "network": bsdoctor._online()}
            b = self.bs_client()
            if what == "apps":
                return {"apps": bsapps.search_apps(b, (q.get("term") or [""])[0])}
            if what == "options":
                return {"schema": bsapps.app_schema(b, (q.get("app") or [""])[0])}
            if what == "account":
                return bsapps.list_account(b, int((q.get("limit") or ["30"])[0]))
            if what == "state":
                name = (q.get("run") or [""])[0]
                cfg = wizard.bs_cfg_for_run(self.runs, name)
                return {"state": basespace.status(Path(cfg["outdir"])), "cfg": {k: cfg[k] for k in ("experiment_name", "run_dir", "outdir")}}
            if what == "diagnose":
                sid = (q.get("id") or [""])[0]
                run = (q.get("run") or [""])[0]
                out = (self.runs / wizard.run_name({"run_name": run})) if run and WS.available() else workspace.home_dir() / "setup"
                return bsdoctor.diagnose_session(b, sid, out)
            return {"error": "unknown endpoint"}

        def bs_op(self, body: dict) -> dict:
            """Quick actions run now; anything that sends data, spends credits or takes long runs as a job (output in the console)."""
            op = body.get("op", "")
            home = workspace.home_dir() / "setup"
            home.mkdir(exist_ok=True)
            exe = basespace.find_bs("")
            if op == "open_license":
                return {"url": bsapps.open_license(str(body.get("app_id", "")))}
            if not exe:
                raise ValueError("The BaseSpace CLI is not installed. Install it from Set up this computer.")
            b = basespace.BS(exe)
            if op == "login":
                jid = start_job("bs login", [{"title": "Sign in to BaseSpace (a browser window opens)", "argv": [*exe, "auth"], "progress": None}], home, root)
                return {"id": jid}
            if op == "doctor":
                cfg = wizard.bs_cfg_for_run(self.runs, body["run"]) if body.get("run") else {
                    "run_dir": body.get("run_dir"), "samplesheet_name": body.get("samplesheet_name") or "SampleSheet.csv",
                    "experiment_name": body.get("name") or "", "outdir": str(workspace.home_dir() / "setup"), "corrected_sheet": None}
                from . import samplesheet
                cfg = dict(cfg, run_id=samplesheet.run_id_of(cfg.get("run_dir")), download_bytes=int(body.get("download_bytes") or 0), app_name=body.get("app_name") or "BCL Convert")
                return bsdoctor.doctor(b, cfg)
            if op in ("fix_sheet", "resume_basespace"):
                cfg = wizard.bs_cfg_for_run(self.runs, body["run"])
                args = ["bs", "fix-sheet", "--variant", body.get("variant") if body.get("variant") in ("fixed", "i5rc") else "fixed"] if op == "fix_sheet" else None
                if args is None:
                    raise ValueError("use Resume on the run (it continues the BaseSpace steps from where they stopped)")
                args += ["--run-dir", cfg["run_dir"], "--samplesheet-name", cfg["samplesheet_name"], "--outdir", cfg["outdir"], "--name", cfg["experiment_name"],
                         "--confirm-cloud"] + (["--corrected-sheet", cfg["corrected_sheet"]] if cfg.get("corrected_sheet") else [])
                jid = start_job("bs fix sheet " + cfg["run"], [wizard.genosuv_step("Create and upload the corrected sample sheet", *args)], self.runs / cfg["run"], root)
                return {"id": jid}
            if op == "launch_app":
                if not body.get("confirm_cloud"):
                    raise ValueError("Confirm that this may send work to Illumina's cloud and use iCredits.")
                app_id = str(body.get("app_id", ""))
                schema = bsapps.app_schema(b, app_id)
                clean, errs = bsapps.validate_options(schema, body.get("options") or {}, body.get("app_name") or app_id)
                if errs:
                    raise ValueError("Check the options: " + "; ".join(errs))
                tag = re.sub(r"[^A-Za-z0-9_.-]+", "_", (clean.get("app-session-name") or app_id))[:50]
                base = (self.runs / "basespace_apps" / tag) if WS.available() else home / tag
                base.mkdir(parents=True, exist_ok=True)
                (base / "options.json").write_text(json.dumps(body.get("options") or {}), encoding="utf-8")
                step = wizard.genosuv_step(f"Run {body.get('app_name') or app_id} on BaseSpace", "bs", "launch", "--app", app_id, "--app-name", body.get("app_name") or "",
                                           "--options-file", base / "options.json", "--outdir", base, "--confirm-cloud")
                return {"id": start_job("bs app " + tag, [step], base, root), "dir": str(base)}
            if op == "abort":
                if not body.get("confirm"):
                    raise ValueError("Aborting stops the session for good; confirm to continue.")
                bsapps.abort_session(b, str(body.get("id", "")))
                return {"ok": True}
            if op == "trash":
                bsapps.trash(b, str(body.get("kind", "")), str(body.get("id", "")), str(body.get("confirm", "")))
                return {"ok": True}
            if op == "upload_fastq":
                if not body.get("confirm_cloud"):
                    raise ValueError("Confirm that these reads may be uploaded to Illumina's cloud.")
                src = Path(str(body.get("src", "")))
                if not src.is_dir():
                    raise ValueError("choose the folder with the FASTQ files")
                step = wizard.genosuv_step("Upload FASTQ files to BaseSpace", "bs", "upload-fastq", "--src", src, "--project", str(body.get("project", "")),
                                           "--staging", (self.runs / "basespace_upload_staging" if WS.available() else home / "upload_staging"), "--confirm-cloud")
                return {"id": start_job("bs upload fastq", [step], home, root)}
            raise ValueError("unknown BaseSpace action")

        def git_op(self, body: dict) -> dict:
            """All git actions. Quick ones run now; fetch/pull/push/clone/GitHub run as jobs so the console shows their output."""
            op = body.get("op", "")
            repo = self.git_repo(body) if op != "clone" else None
            if op == "repo_set":
                cfg = workspace.load_config()
                cfg["git_repo"] = str(repo)
                workspace.save_config(cfg)
                return {"repo": str(repo)}
            with GIT_LOCK:
                if op == "init":
                    kind = body.get("kind") or ("runs" if paths.inside(repo, WS.path) else gitops.default_kind(repo))     # a run folder holds patient data: it gets the runs rules
                    return gitops.init(repo, body.get("branch") or "main", bool(body.get("first_commit")), body.get("message") or "Initial commit", kind)
                if op == "ignore_save":
                    return gitops.write_ignore(repo, body.get("text") if body.get("text") is not None else "")
                if op == "identity":
                    gitops.set_identity(repo, body.get("name"), body.get("email"), body.get("scope") or "local")
                    return {"ok": True}
                if op == "stage":
                    gitops.stage(repo, body.get("paths") or None)
                    return {"ok": True}
                if op == "unstage":
                    gitops.unstage(repo, body.get("paths") or None)
                    return {"ok": True}
                if op == "commit":
                    return gitops.commit(repo, body.get("message", ""), body.get("override", ""))
                if op == "branch_create":
                    gitops.create_branch(repo, body.get("name", ""), bool(body.get("switch", True)))
                    return {"ok": True}
                if op == "checkout":
                    gitops.checkout(repo, body.get("name", ""))
                    return {"ok": True}
                if op == "remote_set":
                    gitops.set_remote(repo, body.get("name") or "origin", body.get("url", ""))
                    return {"ok": True}
                if op == "remote_remove":
                    gitops.remove_remote(repo, body.get("name", ""))
                    return {"ok": True}
            if op in ("fetch", "pull", "push", "clone", "gh_login", "gh_setup_git", "gh_create"):
                if op == "push" and not body.get("confirm"):
                    i = gitops.info(repo)
                    raise ValueError(f"confirm the push: {i.get('ahead', 0)} commit(s) on '{i.get('branch')}' will be sent to "
                                     + (i["remotes"][0]["url"] if i.get("remotes") else "the remote"))
                if any(v["state"] == "running" and v.get("kind") == "git" for v in JOBS.values()):
                    raise ValueError("another git operation is still running: wait for it to finish")
                cmd = gitops.argv(op, repo if op != "clone" else None, url=body.get("url"), dest=body.get("dest"),
                                  name=body.get("name"), visibility=body.get("visibility"))
                jrun = Path(body.get("dest")) if op == "clone" else (repo or workspace.home_dir())
                jid = start_job(f"git {op}", [{"title": f"git {op}", "argv": cmd, "progress": None}], workspace.home_dir() / "setup", root)
                JOBS[jid]["kind"] = "git"
                if op == "clone":
                    cfg = workspace.load_config()
                    cfg["git_repo"] = str(body.get("dest"))
                    workspace.save_config(cfg)
                return {"id": jid}
            raise ValueError("unknown git action")

        def change_workspace(self, body: dict, retry: bool = False) -> dict:
            """Switch the working folder (validated, never while a run is active). retry=True just re-checks the current one."""
            global WS
            with LOCK:
                busy = [v["label"] for v in JOBS.values() if v["state"] == "running"]
                if busy:
                    raise ValueError("a run is in progress (" + busy[0] + "). Wait for it or cancel it before changing the working folder.")
                if retry:
                    if not WS.available():
                        raise ValueError(self.unavailable_msg())
                    _activate()
                    return WS.describe()
                rep = workspace.check(body.get("path", ""))
                if not rep["ok"]:
                    raise ValueError(rep["errors"][0] if rep["errors"] else "that folder cannot be used")
                p = Path(rep["path"])
                if not p.exists():
                    if not body.get("create"):
                        raise ValueError("that folder does not exist yet: confirm to create it")
                    p.mkdir(parents=True, exist_ok=True)
                workspace.remember(p)
                old = str(WS.path)
                WS = workspace.Workspace(p, "saved")
                cfg = workspace.load_config()               # the Git repository follows the project directory: forget one that belongs to the old project
                if cfg.get("git_repo") and not paths.inside(cfg["git_repo"], p):
                    cfg.pop("git_repo", None)
                    workspace.save_config(cfg)
                _activate()
                if SLOG:
                    SLOG.event("workspace_changed", previous=old, now=str(p))
                return dict(WS.describe(), warnings=rep["warnings"])

        def user_defaults(self) -> dict:
            try:
                return json.loads((workspace.home_dir() / "user_defaults.json").read_text(encoding="utf-8"))
            except (OSError, ValueError):
                return {}

        def api_post(self, path: str, raw: bytes):
            body = json.loads(raw or b"{}")
            if path == "/api/validate":
                from . import setupcheck
                with LOCK:
                    running = [v["run"] for v in JOBS.values() if v["state"] == "running"]
                try:
                    env = wizard.env_check() if body.get("env", True) else None
                except Exception:  # noqa: BLE001
                    env = None
                f = setupcheck.check(body, self.runs, user_defaults=self.user_defaults(), running=running, env=env)
                return self.jsend(200, {"findings": f, **setupcheck.summarise(f)})
            if path in ("/api/terminal/run", "/api/terminal/cd"):
                if TERM is None:
                    raise ValueError("no working folder is available, so there is nowhere to run a command")
                try:
                    if path.endswith("/cd"):
                        if body.get("shell"):
                            TERM.use_shell(str(body["shell"]))
                        if body.get("path") is not None:
                            TERM.set_cwd(str(body.get("path") or ""))
                        return self.jsend(200, TERM.state())
                    res = TERM.run(str(body.get("command") or ""),
                                   timeout=float(body.get("timeout") or terminal.DEFAULT_TIMEOUT))
                    return self.jsend(200, {**res, **TERM.state()})
                except terminal.TerminalError as e:
                    return self.jsend(400, {"error": str(e)})
            if path == "/api/run/delete":
                # Deleting a run folder destroys results that may be the only copy, so this is
                # deliberate: the caller names the run and confirms, a run that is still going
                # is refused, and what was removed is written to the session log.
                name = str(body.get("run") or "").strip()
                if not name or name != wizard.run_name({"run_name": name}):
                    raise ValueError("name a run to delete")
                target = self.runs / name
                if not paths.inside(target, self.runs) or not target.is_dir():
                    raise ValueError("no such run in the working folder")
                if not body.get("confirm"):
                    raise ValueError("deleting a run cannot be undone: confirm it first")
                with LOCK:
                    busy = [v for v in JOBS.values() if v["state"] == "running" and v["run"] == name]
                if busy:
                    raise ValueError(f"'{name}' is running: cancel it before deleting it")
                size = 0
                files = 0
                for f in target.rglob("*"):
                    if f.is_file():
                        files += 1
                        try:
                            size += f.stat().st_size
                        except OSError:
                            pass
                shutil.rmtree(target, ignore_errors=False)
                if SLOG:
                    SLOG.event("run_deleted", run=name, files=files, bytes=size)
                return self.jsend(200, {"deleted": name, "files": files, "bytes": size})
            if path == "/api/run/create":
                # A new run begins with its inputs: pathogen, data, sample sheet and metadata. They are checked now, and the run's folder is made with them
                # saved. Nothing is started. They cannot change afterwards: a different pathogen or data means a different run.
                from . import setupcheck, tool_params
                body = dict(body, kind="all")
                body.pop("use_run", None)
                fp = "create|" + start_fingerprint(body)
                dup = recent_start(fp)
                if dup:
                    return self.jsend(200, {"run": dup[1], "duplicate": True})
                running = [v["run"] for v in JOBS.values() if v["state"] == "running"]
                chk = dict(body, mode=body.get("mode") or "pilot", _user_defaults=self.user_defaults())
                # only the three input steps are judged here, and they do not depend on this computer's tools: no machine probe, so creating is quick
                findings = [f for f in setupcheck.check(chk, self.runs, user_defaults=self.user_defaults(), running=running, env=None) if f.get("step") in INPUT_STEPS]
                if any(f["level"] == "error" for f in findings):
                    raise setupcheck.SetupError(findings)
                run = wizard.session_dir(self.runs, body)
                cfg = {k: v for k, v in body.items() if not k.startswith("_")}
                wizard.write_state(run, {"state": "created", "kind": "all", "cfg": cfg, "created": time.time(), "history": []})
                if SLOG:
                    SLOG.event("run_created", run=run.name)
                remember_start(fp, "", run.name)
                return self.jsend(200, {"run": run.name, "session": run.name, "findings": [f for f in findings if f["level"] != "error"]})
            if path == "/api/start":
                resume_dir = None
                if body.get("use_run"):                   # start a run that was created from its inputs: they are taken from what was saved, not from this request
                    from . import tool_params
                    name = wizard.run_name({"run_name": str(body["use_run"])})
                    d = self.runs / name
                    st = wizard.read_state(d) if paths.inside(d, self.runs) and d.is_dir() else None
                    if not st or st.get("state") != "created" or not st.get("cfg"):
                        raise ValueError("that run was already started (or does not exist): use New run to set up another")
                    saved = st["cfg"]
                    sp = dict(saved.get("params") or {})
                    locked = {k: v for k, v in saved.items() if k not in FREE_KEYS}
                    params = {k: v for k, v in (body.get("params") or {}).items() if k not in tool_params.BY_STEP["pathogen"]}
                    params.update({k: sp[k] for k in tool_params.BY_STEP["pathogen"] if k in sp})
                    body = dict({k: v for k, v in body.items() if k in FREE_KEYS and k != "use_run"}, **locked, params=params, run_name=saved.get("run_name", ""))
                    resume_dir = d
                if body.get("resume") and resume_dir is None:                  # re-run a failed/interrupted run with its saved settings
                    resume_dir = self.runs / wizard.run_name({"run_name": body["resume"]})
                    st = wizard.read_state(resume_dir)
                    if not st or not st.get("cfg"):
                        raise ValueError("no saved settings for that run")
                    # Resuming continues in the folder the run started in; it is not a new session.
                    body = dict(st["cfg"], fresh=bool(body.get("fresh")))
                fp = start_fingerprint(body)
                dup = recent_start(fp)
                if dup:                                  # a double click, or Start pressed again for something already running: show that run, make no second one
                    return self.jsend(200, {"id": dup[0], "run": dup[1], "session": dup[1], "resumed": bool(resume_dir), "duplicate": True})
                nm = wizard.run_name(body)
                if any(v["state"] == "running" and v["run"] == nm for v in JOBS.values()):   # before any file is touched
                    raise ValueError(f"'{nm}' already has a run in progress. Wait for it, cancel it, "
                                     "or use a different run name.")
                body = dict(body, _user_defaults=self.user_defaults())
                if body.get("kind") in ("prepare", "demux", "all"):
                    # the same checks the setup window shows: a setup with errors does not start, whoever asks
                    from . import setupcheck
                    with LOCK:
                        running = [v["run"] for v in JOBS.values() if v["state"] == "running"]
                    # a run that is being resumed is expected to exist: its name is not a finding then
                    chk = dict(body, mode="pilot" if body.get("mode") == "pilot" else body.get("mode") or ("check" if body["kind"] == "prepare" else "full"))
                    try:
                        env = wizard.env_check()
                    except Exception:  # noqa: BLE001
                        env = None
                    findings = setupcheck.check(chk, self.runs, user_defaults=self.user_defaults(), running=running, env=env)
                    if any(f["level"] == "error" for f in findings):
                        raise setupcheck.SetupError(findings)
                # Every analysis run gets its own session folder, so a second run of the same
                # name cannot overwrite the first one's results.
                run = wizard.session_dir(self.runs, body, resume=resume_dir)
                run, steps = wizard.build_plan(body, self.runs, run=run)
                jid = start_job(f"{body.get('kind')} {run.name}", steps, run, root,
                                cfg=self.saved_cfg(body, run))
                remember_start(fp, jid, run.name)
                return self.jsend(200, {"id": jid, "run": run.name, "session": run.name,
                                        "resumed": bool(resume_dir)})
            if path.startswith("/api/cancel/"):
                with LOCK:                      # JOBS is written by the job threads
                    j = JOBS.get(path[12:])
                    if not j:
                        return self.jsend(404, {"error": "unknown job"})
                    j["cancel"] = True
                    child = j.get("proc")
                    run_path = j.get("run_path")
                if SLOG:
                    SLOG.event("job_cancel", job=path[12:])
                killed = _kill_tree(child, run_path) if child else {}
                return self.jsend(200, {"ok": True, "stopped": killed})
            if path == "/api/wslconfig":
                from . import wslconfig
                r = wslconfig.write(body.get("values") or {})
                return self.jsend(200, dict(wslconfig.status(), changed=r["changed"]))
            if path == "/api/wslconfig/shutdown":
                from . import wslconfig
                with LOCK:
                    busy = any(j["state"] == "running" for j in JOBS.values())
                return self.jsend(200, wslconfig.shutdown(busy))
            if path == "/api/setup/install":
                st = installer.status()
                plan = installer.plan(list(body.get("ids") or []), st)
                if not plan["steps"]:
                    return self.jsend(200, {"id": None, "skipped": plan["skipped"], "needs_restart": plan["needs_restart"]})
                home = workspace.home_dir() / "setup"
                home.mkdir(exist_ok=True)
                jid = start_job("install " + ", ".join(body.get("ids") or []), plan["steps"], home, root)
                return self.jsend(200, {"id": jid, "skipped": plan["skipped"], "needs_restart": plan["needs_restart"]})
            if path == "/api/setup/uninstall":
                # Removing is destructive, so the page asks first and the answer travels with the request.
                # A plan is also returned WITHOUT confirm, which is how the page knows what to show: the
                # same code decides what would be deleted and what actually is.
                st = installer.status()
                plan = installer.uninstall_plan(list(body.get("ids") or []), st)
                if not body.get("confirm"):
                    return self.jsend(200, {"id": None, "preview": True, "deletes": plan["deletes"],
                                            "skipped": plan["skipped"]})
                if not plan["steps"]:
                    return self.jsend(200, {"id": None, "deletes": [], "skipped": plan["skipped"]})
                home = workspace.home_dir() / "setup"
                home.mkdir(exist_ok=True)
                jid = start_job("remove " + ", ".join(body.get("ids") or []), plan["steps"], home, root)
                return self.jsend(200, {"id": jid, "deletes": plan["deletes"], "skipped": plan["skipped"]})
            if path == "/api/setup/update":
                st = installer.status()
                plan = installer.update_plan(list(body.get("ids") or []), st)
                if not plan["steps"]:
                    return self.jsend(200, {"id": None, "skipped": plan["skipped"]})
                home = workspace.home_dir() / "setup"
                home.mkdir(exist_ok=True)
                jid = start_job("update " + ", ".join(body.get("ids") or []), plan["steps"], home, root)
                return self.jsend(200, {"id": jid, "skipped": plan["skipped"]})
            if path == "/api/viewers/install":
                from . import viewers
                tool = str(body.get("tool") or "")
                if tool not in viewers.TOOLS or "windows" not in viewers.TOOLS[tool] and not viewers.TOOLS[tool].get(viewers.platform_key()):
                    raise ValueError("that tool cannot be installed automatically: use the publisher's download page")
                with LOCK:
                    if any(v["state"] == "running" and v["label"] == "install viewer " + tool for v in JOBS.values()):
                        raise ValueError("it is already being installed: wait for it to finish")
                home = workspace.home_dir() / "viewers"
                home.mkdir(parents=True, exist_ok=True)
                step = {"title": "Install " + viewers.TOOLS[tool]["label"], "argv": [sys.executable, "-m", "genosuv", "install-viewer", "--tool", tool]}
                return self.jsend(200, {"id": start_job("install viewer " + tool, [step], home, root), "tool": tool})
            if path == "/api/viewers/open":
                from . import viewers
                if not ALLOW_TERMINAL:
                    raise ValueError("opening programs is only allowed when the server runs on this computer alone (it is listening on a network address)")
                tool = str(body.get("tool") or "")
                name = wizard.run_name({"run_name": str(body.get("run") or "")})
                rel = str(body.get("path") or "")
                run = self.runs / name
                f = (run / rel)
                if tool not in viewers.TOOLS or not paths.inside(f, run) or not f.is_file():
                    raise ValueError("choose an existing file of a run, and a known tool")
                if tool not in viewers.tools_for(f.name):
                    raise ValueError(f"{viewers.TOOLS[tool]['label']} does not open this kind of file")
                pid = viewers.launch(tool, f)
                if SLOG:
                    SLOG.event("viewer_opened", tool=tool, run=name, file=f.name)
                return self.jsend(200, {"opened": True, "tool": viewers.TOOLS[tool]["label"], "pid": pid})
            if path == "/api/dashboard/build":                    # (re)build the analytical dashboard of a finished run: a job, like any other
                name = wizard.run_name({"run_name": str(body.get("run") or "")})
                run = self.runs / name
                res = run / "results"
                if not paths.inside(run, self.runs) or not (res / "11_summary").is_dir():
                    raise ValueError("that run has no results yet: finish a run first")
                with LOCK:
                    if any(v["state"] == "running" and v["run"] == name for v in JOBS.values()):
                        raise ValueError(f"'{name}' has a job in progress: wait for it to finish")
                kinds = "all"
                pj = run / "params_used.json"
                try:
                    kinds = str(json.loads(pj.read_text(encoding="utf-8")).get("dashboard_kinds") or "all") if pj.is_file() else "all"
                except (OSError, ValueError):
                    pass
                if not re.fullmatch(r"[a-z, ]{1,60}", kinds):
                    kinds = "all"
                step = {"title": "Build the analytical dashboard", "argv": [sys.executable, "-m", "genosuv", "dashboard", str(res), "--kind", kinds.replace(" ", "")]}
                return self.jsend(200, {"id": start_job("dashboard " + name, [step], run, root), "run": name})
            if path == "/api/davt/submitter":
                from .davt import submitter as _sub
                if body.get("clear"):
                    return self.jsend(200, {"cleared": _sub.clear_profile()})
                d = {k: str(body.get(k) or "").strip() for k in _sub.FIELDS}
                d["consent"] = bool(body.get("consent", True))
                bad = _sub.problems(d)
                if bad:
                    raise ValueError("; ".join(bad))
                _sub.save_profile(d)
                return self.jsend(200, {"saved": True})
            if path in ("/api/davt/export", "/api/davt/push"):
                name = wizard.run_name({"run_name": str(body.get("run") or "")})
                run = self.runs / name
                res = run / "results"
                if not paths.inside(run, self.runs) or not (res / "11_summary").is_dir():
                    raise ValueError("that run has no results yet: finish a run first")
                with LOCK:
                    if any(v["state"] == "running" and v["run"] == name for v in JOBS.values()):
                        raise ValueError(f"'{name}' has a job in progress: wait for it to finish")
                if path == "/api/davt/export":
                    step = {"title": "Build the DAVT payload", "argv": [sys.executable, "-m", "genosuv", "davt-export", str(res), "--out", str(res / "davt"), "--tier", "public",
                                                                    "--run-dir", str(run), "--interface", "web interface"]}
                    label = "davt export " + name
                else:
                    send = bool(body.get("send"))
                    step = {"title": "Send the payload to DAVT" if send else "Check the payload against DAVT's address (nothing is sent)",
                            "argv": [sys.executable, "-m", "genosuv", "davt-push", str(res / "davt")] + (["--send"] if send else [])}
                    label = ("davt send " if send else "davt dry run ") + name
                return self.jsend(200, {"id": start_job(label, [step], run, root), "run": name})
            if path == "/api/hostref":
                from . import hostref
                which = str(body.get("which") or "t2t")
                if which not in hostref.HOSTS:
                    raise ValueError("choose one of: " + ", ".join(hostref.HOSTS))
                dest = Path(str(body.get("dest") or "").strip() or (self.runs / "references"))
                if not dest.is_absolute():
                    raise ValueError("the folder must be a full path, for example D:\\GenoSuvData\\references")
                with LOCK:
                    if any(v["state"] == "running" and v["label"].startswith("host reference") for v in JOBS.values()):
                        raise ValueError("a host reference is already downloading: wait for it to finish")
                dest.mkdir(parents=True, exist_ok=True)
                step = {"title": "Download the human reference from NCBI", "argv": [sys.executable, "-m", "genosuv", "fetch-host", "--which", which, "--dest", str(dest)]}
                jid = start_job("host reference " + which, [step], dest, root)
                return self.jsend(200, {"id": jid, "dest": str(dest)})
            if path == "/api/fetchref":
                from . import fetchref, pathogens
                what = str(body.get("what") or "")
                if what not in ("protein", "offtarget"):
                    raise ValueError("choose what to fetch: protein or offtarget")
                dest = Path(str(body.get("dest") or "").strip() or (self.runs / "references"))
                if not dest.is_absolute():
                    raise ValueError("the folder must be a full path, for example D:\\GenoSuvData\\references")
                argv = [sys.executable, "-m", "genosuv", "fetch-ref", "--what", what, "--dest", str(dest)]
                if what == "protein":
                    acc = str(body.get("accession") or "").strip()
                    if acc and not re.fullmatch(r"[A-Za-z0-9_.]{4,30}", acc):
                        raise ValueError("an accession has letters, digits, '_' and '.' only, for example NP_694870.1")
                    pid = str(body.get("pathogen") or pathogens.DEFAULT)
                    pathogens.load(pid)
                    argv += ["--pathogen", pid] + (["--accession", acc] if acc else [])
                else:
                    orgs = [o.strip() for o in str(body.get("organisms") or "").replace("\n", ";").split(";") if o.strip()]
                    if len(orgs) > 30 or any(not re.fullmatch(r"[A-Za-z0-9 ._()/:'-]{3,120}", o) for o in orgs):
                        raise ValueError("give up to 30 plain organism names, separated by ';' or new lines")
                    argv += ["--organisms", ";".join(orgs)] if orgs else []
                with LOCK:
                    if any(v["state"] == "running" and v["label"].startswith("reference " + what) for v in JOBS.values()):
                        raise ValueError("this is already being fetched: wait for it to finish")
                dest.mkdir(parents=True, exist_ok=True)
                jid = start_job("reference " + what, [{"title": "Fetch from NCBI: " + what, "argv": argv}], dest, root)
                return self.jsend(200, {"id": jid, "dest": str(dest)})
            if path == "/api/bs/op":
                return self.jsend(200, self.bs_op(body))
            if path == "/api/git/op":
                return self.jsend(200, self.git_op(body))
            if path == "/api/restart":
                busy = [v["label"] for v in JOBS.values() if v["state"] == "running"]
                if busy:
                    raise ValueError("a run is in progress (" + busy[0] + "). Restarting would interrupt it: wait for it or cancel it first.")
                self.jsend(200, {"restarting": True})
                threading.Timer(0.8, _restart).start()
                return
            if path in ("/api/workspace/set", "/api/workspace/retry"):
                return self.jsend(200, self.change_workspace(body, retry=path.endswith("retry")))
            if path in ("/api/ncbi", "/api/ncbi/test"):
                from . import ncbi
                if path.endswith("/test"):
                    return self.jsend(200, ncbi.test_key())
                if body.get("clear"):
                    ncbi.clear_key()
                else:
                    try:
                        ncbi.set_key(str(body.get("key") or ""))
                    except ValueError as e:
                        return self.jsend(400, {"error": str(e)})
                if SLOG:
                    SLOG.event("ncbi_key_" + ("removed" if body.get("clear") else "saved"))      # the event, never the key
                return self.jsend(200, ncbi.status())
            if path == "/api/browse/roots":            # let the picker open one more folder (or forget it)
                if body.get("remove"):
                    pathguard.remove_root(body["remove"])
                    return self.jsend(200, {"roots": [str(r) for r in pathguard.user_roots()]})
                added = pathguard.add_root(body.get("path") or "")
                SLOG.event("browse_root_added")                # the event only: the path may name a person or site
                return self.jsend(200, {"added": str(added), "roots": [str(r) for r in pathguard.user_roots()]})
            if path == "/api/defaults":                # remember the user's own defaults (validated; {} resets to built-in)
                vals = wizard.validate_params(body.get("params"))
                keep = {k: v for k, v in vals.items() if v != wizard.PARAM_BY_ID[k]["default"] and k not in wizard.NO_SAVE}
                (workspace.home_dir() / "user_defaults.json").write_text(json.dumps(keep, indent=1), encoding="utf-8")
                SLOG.event("defaults_saved", changed=",".join(sorted(keep)) or "none")
                return self.jsend(200, {"saved": keep})
            if path == "/api/reveal":
                extra = []
                for j in JOBS.values():
                    extra.append((j.get("cfg") or {}).get("run_dir"))
                for d in self.runs.iterdir():
                    st = wizard.read_state(d) if d.is_dir() else None
                    extra.append(((st or {}).get("cfg") or {}).get("run_dir"))
                rel = body.get("rel")
                target = str(self.runs / rel) if rel is not None else body.get("path", "")
                return self.jsend(200, {"opened": wizard.reveal(target, self.runs, extra)})
            self.jsend(404, {"error": "unknown endpoint"})

        def do_POST(self):
            # An API client gets JSON, a browser form gets a page: a caller that asked for JSON
            # and received an HTML error cannot report what went wrong.
            api_call = self.path.startswith("/api/")
            if not self.host_ok():
                return (self.jsend(403, {"error": "unexpected Host header"}) if api_call else
                        self.send(403, page("Forbidden", "<section>Unexpected Host header.</section>")))
            if not self.token_ok():
                msg = ("this request did not come from the GenoSuv page open on this computer "
                       "(missing or wrong session key)")
                return (self.jsend(403, {"error": msg}) if api_call else
                        self.send(403, page("Forbidden", f"<section>{html.escape(msg)}</section>")))
            if self.path.startswith("/api/"):
                if not self.token_ok():
                    return self.jsend(403, {"error": "this request did not come from the GenoSuv page "
                                                     "open on this computer (missing or wrong session token)"})
                if not WS.available() and not self.path.startswith(self.NO_WS):
                    return self.jsend(503, {"error": self.unavailable_msg(), "workspace": WS.describe()})
                if not self.same_origin() or self.headers.get("Origin") is None and "application/json" not in (self.headers.get("Content-Type") or ""):
                    return self.jsend(403, {"error": "cross-origin request refused"})
                nbody = int(self.headers.get("Content-Length") or 0)
                if nbody > MAX_API_BODY:
                    return self.jsend(413, {"error": f"request body too large ({nbody} bytes); "
                                                     f"the limit for API calls is {MAX_API_BODY}"})
                try:
                    return self.api_post(urlparse(self.path).path, self.rfile.read(nbody))
                except pathguard.PathBlocked as e:
                    return self.jsend(403, {"error": str(e), "blocked": True})
                except Exception as e:  # noqa: BLE001
                    payload = {"error": _err(e)}
                    if getattr(e, "findings", None):              # a refused setup: send what was wrong, step by step
                        payload["findings"] = e.findings
                    return self.jsend(400, payload)
            if not self.same_origin():
                return self.send(403, page("Forbidden", "<section>Cross-origin request refused.</section>"))
            n = int(self.headers.get("Content-Length") or 0)
            if n > MAX_UPLOAD:
                return self.send(413, page("Too large", "<section class=err>Upload too large.</section>"))
            raw = self.rfile.read(n)
            path = urlparse(self.path).path
            try:
                if path == "/prepare":
                    return self.prepare(raw)
                if path == "/demo":
                    return self.demo(raw)
            except Exception as e:  # noqa: BLE001
                return self.send(400, page("Error", f"<section class=err>{html.escape(type(e).__name__)}: {html.escape(str(e))}</section>"))
            self.send(404, page("Not found", "<section>Not found.</section>"))

        def prepare(self, raw: bytes):
            fields, files = parse_multipart(self.headers, raw)
            if "samplesheet" not in files or "metadata" not in files:
                raise ValueError("SampleSheet and metadata files are required")
            name = safe_name(fields.get("run", ""), time.strftime("run_%Y%m%d_%H%M%S"))
            d = self.runs / name
            (d / "input").mkdir(parents=True, exist_ok=True)
            ss, md = d / "input" / "SampleSheet.csv", d / "input" / "metadata.xlsx"
            ss.write_bytes(files["samplesheet"][1]); md.write_bytes(files["metadata"][1])
            step = ["prepare", "--samplesheet", str(ss), "--metadata", str(md), "--outdir", str(d / "prepare")]
            if "runinfo" in files and files["runinfo"][1]:
                ri = d / "input" / "RunInfo.xml"
                ri.write_bytes(files["runinfo"][1])
                step += ["--run-dir", str(d / "input")]
            jid = start_job(f"prepare {name}", [step], d, root)
            self.redirect(f"/job/{quote(jid)}")

        def demo(self, raw: bytes):
            fields, _ = parse_multipart(self.headers, raw) if "multipart" in (self.headers.get("Content-Type") or "") else (
                {k: v[0] for k, v in __import__("urllib.parse", fromlist=["parse_qs"]).parse_qs(raw.decode()).items()}, {})
            n = max(6, min(200, int(fields.get("n") or 24)))
            name = time.strftime("demo_%Y%m%d_%H%M%S")
            d = self.runs / name
            ins, out = d / "input", d / "results"
            steps = [
                ["demo", "--outdir", str(ins), "--n", str(n)],
                ["prepare", "--run-dir", str(ins), "--samplesheet", str(ins / "SampleSheet.csv"),
                 "--metadata", str(ins / "metadata.xlsx"), "--outdir", str(d / "prepare")],
                ["consensus-qc", str(ins / "consensus.fasta"), "--out", str(out / "consensus_qc.tsv")],
                ["lineage", str(ins / "consensus.fasta"), "--refs", str(ins / "refs.fasta"), "--out", str(out / "lineage.tsv")],
                ["summarize", "--metadata", str(d / "prepare" / "metadata.clean.tsv"), "--crosswalk", str(d / "prepare" / "crosswalk.tsv"),
                 "--consensus-qc", str(out / "consensus_qc.tsv"), "--lineage", str(out / "lineage.tsv"),
                 "--run-id", name, "--out", str(out / "sample_table.tsv")],
                ["report", str(out / "sample_table.tsv"), "--out", str(out / "genosuv_report.html"), "--run-id", name],
            ]
            jid = start_job(f"demo {name}", steps, d, root)
            self.redirect(f"/job/{quote(jid)}")

    return H


def _instance_file() -> Path:
    return workspace.home_dir() / "server.json"


def running_instance(root: str | Path = "."):
    """The URL of a GenoSuv window already serving this folder, or None. The record holds this session's key, so it is private (0600)."""
    try:
        info = json.loads(_instance_file().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if Path(info.get("root", "")).resolve() != Path(root).resolve():
        return None
    try:
        import urllib.request
        with urllib.request.urlopen(f"http://127.0.0.1:{int(info['port'])}/healthz", timeout=2) as r:
            if r.status == 200:
                return info["url"]
    except (OSError, ValueError, KeyError):
        return None
    return None


def startup_checks() -> list:
    """What this computer has, as plain lines for the console and the session log. Never raises: a failed check is a line, not a crash."""
    lines = []
    try:
        from . import envinfo, installer
        info = envinfo.detect(fast=True)
        rec = envinfo.recommend(info)
        lines.append(f"computer: {info.get('os_label') or info.get('os') or sys.platform}; Python {sys.version.split()[0]}")
        for k in ("docker", "wsl", "git", "nextflow"):
            v = info.get(k)
            if isinstance(v, dict):
                lines.append(f"{k}: {'found' if v.get('ok') or v.get('installed') or v.get('available') else 'not found'}")
        if rec and rec.get("summary"):
            lines.append("advice: " + str(rec["summary"])[:160])
    except Exception as e:  # noqa: BLE001
        lines.append(f"computer check could not run ({type(e).__name__})")
    try:
        lines.append(f"working folder: {WS.path}" + ("" if WS.available() else "  [NOT AVAILABLE: reconnect the drive or choose another folder]"))
    except Exception:  # noqa: BLE001
        pass
    from . import ncbi
    lines.append("NCBI key: " + ("set" if ncbi.status().get("set") else "not set (NCBI is asked more slowly)"))
    return lines


def serve(host: str = "127.0.0.1", port: int = 8765, root: str | Path = ".", window: bool = True, workdir: str | None = None,
          new_instance: bool = False):
    global SERVER_ARGV
    SERVER_ARGV = ["serve", "--host", host, "--port", str(port), "--root", str(root)] + (["--workdir", workdir] if workdir else [])
    from . import appwindow
    # One window per folder: a second start (a second click on the desktop icon) brings the first back instead of fighting for the port.
    existing = None if (new_instance or os.environ.get("GENOSUV_RESTART_TOKEN")) else running_instance(root)
    if existing:
        print(f"GenoSuv is already running: {existing}", flush=True)
        if window:
            print("opened:", appwindow.open_app_window(existing, workspace.home_dir() / "app_profile"), flush=True)
        return 0
    handler = make_handler(Path(root), workdir, use_config=True)
    srv = None
    restarting = bool(os.environ.get("GENOSUV_RESTART_TOKEN"))
    last_err = None
    # After a restart the old process may hold the port for a moment: wait for it. Otherwise (another program, or a second GenoSuv that
    # was asked for the same port) take the next free port instead of stopping.
    for candidate in ([port] * 20 if restarting else range(port, port + 20)):
        try:
            srv = ExclusiveHTTPServer((host, candidate), handler)
            port = candidate
            break
        except OSError as e:
            last_err = e
            if restarting:
                time.sleep(0.5)
    if srv is None:
        raise SystemExit(f"no free port between {port} and {port + 19} on {host}: {last_err}\n"
                         "  * if a GenoSuv window is already open, use that one (a second start brings it back);\n"
                         f"  * or start this one elsewhere:  genosuv serve --port {port + 100}")
    SERVER_ARGV[SERVER_ARGV.index("--port") + 1] = str(port)        # a restart comes back on the port actually taken
    srv.allow_remote = host not in ("127.0.0.1", "localhost", "::1")
    # A terminal runs commands on this computer. "Anyone who can reach the port" must never
    # also mean "anyone can run code here", so it exists only on a loopback-only server.
    global ALLOW_TERMINAL
    ALLOW_TERMINAL = not srv.allow_remote
    if TERM is not None:
        TERM.allow = ALLOW_TERMINAL
    url = f"http://{host}:{port}/?t={SESSION_TOKEN}"
    print(f"GenoSuv UI on {url}  (working folder: {WS.path}"
          + ("" if WS.available() else "  [NOT AVAILABLE]") + "); Ctrl+C to stop")
    print("The key in that link is this session's access key: it changes every time the server starts, "
          "and anyone who has it can read this computer's run data.")
    checks = startup_checks()
    for line in checks:
        print("  check:", line)
    if SLOG:
        SLOG.event("startup_checks", lines=checks, port=port)
    if not srv.allow_remote:                                     # the record lets a second start find this window; it holds the key, so it is private
        try:
            rec = _instance_file()
            rec.parent.mkdir(parents=True, exist_ok=True)
            rec.write_text(json.dumps({"url": url, "port": port, "pid": os.getpid(), "root": str(Path(root).resolve())}), encoding="utf-8")
            os.chmod(rec, 0o600)
        except OSError:
            pass
    if host not in ("127.0.0.1", "localhost", "::1"):
        print("WARNING: this server is listening on a non-loopback address. Access is limited to holders "
              "of the session key printed above, but the connection is unencrypted and the key travels in "
              "the URL. Prefer an SSH tunnel to 127.0.0.1 over exposing this port.", file=sys.stderr)
    if window and not srv.allow_remote:
        from . import appwindow
        threading.Timer(0.8, lambda: print("opened:", appwindow.open_app_window(
            f"http://127.0.0.1:{port}/?t={SESSION_TOKEN}", workspace.home_dir() / "app_profile"))).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        try:
            if json.loads(_instance_file().read_text(encoding="utf-8")).get("pid") == os.getpid():
                _instance_file().unlink()
        except (OSError, ValueError):
            pass
    if SLOG:
        SLOG.event("server_stop")
    return 0
