"""Illumina BaseSpace Sequence Hub workflow: upload the run, demultiplex with Illumina's BCL Convert app in the cloud, pull the
FASTQs back and convert them to GenoSuv's layout, as an alternative to the local demultiplexer (genosuv.demux).

Built on the BaseSpace CLI (`bs`). Stages (each idempotent; state persisted in <outdir>/basespace_state.json so a failed or
interrupted workflow resumes at the first unfinished stage):

    upload     bs upload run  (watchdog pauses the upload while the internet is down; keeps the PC awake). `bs` itself cannot
               resume a half-finished upload, so an existing run of the same name is ADOPTED (waited for / verified), never
               silently duplicated; a partial run is only trashed with replace_partial=True.
    sheet      upload the corrected SampleSheet as a small dataset (the sheet that travelled with the run may have wrong cycles)
    launch     bs launch application "BCL Convert"  (adopts an already-launched session of the same name)
    wait       poll the app session until Complete (tolerates network drops)
    download   bs download appsession (existing same-size files are skipped => resumable)
    normalise  <Sample_ID>_S#_L00#_R#_001.fastq.gz  ->  <Sample_ID>_R1/R2.fastq.gz (lanes concatenated; empty gz for no-read samples)

Safety: the run folder leaves this computer and may use Illumina iCredits/storage, so nothing runs unless confirm_cloud=True.
What is verified: command construction, state/resume logic and FASTQ normalisation against a simulated `bs` (tests/fake_bs.py), and
read-only listing against the real service. NOT verified live: the app-session status strings after completion, the exact layout
of downloaded files and the sample_sheet launch option, because no BCL Convert session has been run yet.
"""
from __future__ import annotations

import gzip
import json
import os
import re
import shutil
import signal
import socket
import subprocess
import sys
import threading
import time
from pathlib import Path

from . import bsdoctor, samplesheet

from .paths import repo_root  # noqa: E402

REPO = repo_root()
API_HOST = "api.basespace.illumina.com"
SKIP_DIRS = ("Images", "Thumbnail_Images")
SKIP_EXT = (".xlsx",)
OK = {"complete", "completed"}
FAIL = {"aborted", "failed", "needsattention", "timedout", "error", "cancelled", "canceled"}
# Statuses that genuinely mean "still working". Anything else is UNKNOWN: treating an
# unrecognised status as 'running' makes the workflow wait hours on a session that will
# never finish.
RUNNING = {"running", "pending", "queued", "new", "initializing", "starting", "submitted",
           "waiting", "uploading", "inprogress"}
# Transient = worth retrying. The status codes are anchored so they match an HTTP status,
# not any three digits that happen to appear in a file name, a sample id or a byte count:
# "502" inside "Sample_502" used to make a permanent error look retryable, and the workflow
# retried a request that could never succeed.
TRANSIENT = re.compile(
    r"\btimeout\b|\btimed out\b|\bconnection (refused|reset|closed|aborted)\b|\btemporar\w*\b"
    r"|\bunexpected EOF\b|\bdial tcp\b|\bno such host\b|\breset by peer\b|\bunreachable\b"
    r"|\b(too many requests|rate.?limit\w*)\b"
    r"|(?:\bstatus(?: code)?[: ]+|\bHTTP[ /]\d(?:\.\d)?[ ]+)(429|502|503|504)\b"
    r"|\b(429|502|503|504)\s+(Too Many Requests|Bad Gateway|Service Unavailable|Gateway Time-?out)\b",
    re.I)
FQ_RE = re.compile(r"^(?P<sid>.+)_S(?P<n>\d+)(?:_L(?P<lane>\d{3}))?_R(?P<mate>[12])_001\.fastq\.gz$")


class BSError(RuntimeError):
    """A BaseSpace problem in plain language. `findings` = bsdoctor.explain() results (what it means, what to do, one-click actions)."""

    def __init__(self, msg, findings=None):
        super().__init__(msg)
        self.findings = findings or []


def session_state(rec: dict) -> str:
    """'ok' | 'failed' | 'running' | 'unknown' for an app session.

    The real CLI reports the state in ExecutionStatus (Status is empty). An unrecognised
    status is reported as 'unknown' rather than silently assumed to be progress."""
    st = str(rec.get("ExecutionStatus") or rec.get("Status") or "").lower().replace(" ", "")
    if st in OK:
        return "ok"
    if st in FAIL:
        return "failed"
    if st in RUNNING:
        return "running"
    return "unknown"


def find_bs(configured: str = "") -> list[str] | None:
    """Locate the BaseSpace CLI: explicit path, the copy used for the first upload (lassa_upload/), then PATH."""
    override = os.environ.get("GENOSUV_BS_CLI")        # a path, or a JSON list (used by the tests so no real account is ever touched)
    if override:
        return json.loads(override) if override.lstrip().startswith("[") else [override]
    cands = [configured] if configured else []
    from . import workspace
    cands += [str(workspace.home_dir() / "bin" / "bs.exe"), str(workspace.home_dir() / "bin" / "bs"),      # downloaded by the installer
              str(REPO / "lassa_upload" / "bs.exe"), str(REPO / "lassa_upload" / "bs")]
    for c in cands:
        if c and Path(c).exists():
            return [str(Path(c))]
    for n in ("bs", "bs.exe"):
        p = shutil.which(n)
        if p:
            return [p]
    return None


def as_list(x) -> list:
    """The real CLI returns one JSON object for a single item and an array for several: always give back a list."""
    return x if isinstance(x, list) else ([] if x in (None, "") else [x])


def parse_json(text: str):
    text = text.strip()
    try:
        return json.loads(text)
    except ValueError:
        for i, ch in enumerate(text):
            if ch in "[{":
                try:
                    return json.loads(text[i:])
                except ValueError:
                    break
    raise BSError("could not read the BaseSpace CLI's JSON output: " + text[:200])


class BS:
    """Thin, retrying wrapper over the `bs` command line. `exe` is a list so tests can use [python, fake_bs.py]."""

    def __init__(self, exe: list[str], log=print, sleep=time.sleep):
        self.exe, self.log, self.sleep = list(exe), log, sleep

    def run(self, *args, timeout: int = 900, retries: int = 4, check: bool = True) -> subprocess.CompletedProcess:
        last = None
        for attempt in range(retries):
            try:
                p = subprocess.run([*self.exe, *map(str, args)], capture_output=True, text=True, errors="replace", timeout=timeout,
                                   creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            except subprocess.TimeoutExpired:
                p = subprocess.CompletedProcess(args, 124, "", "timed out")
            last = p
            if p.returncode == 0:
                return p
            if not TRANSIENT.search(p.stderr + p.stdout) or attempt == retries - 1:
                break
            wait = min(300, 5 * 2 ** attempt)
            self.log(f"bs {args[0]} failed ({(p.stderr or p.stdout).strip()[:120]}); network problem? retrying in {wait}s")
            self.sleep(wait)
        if check:
            text = re.sub(r"\x1b\[[0-9;]*m", "", (last.stderr or last.stdout)).strip()
            fnd = bsdoctor.explain(text)
            raise BSError(f"bs {' '.join(map(str, args[:3]))} failed (exit {last.returncode}): {text[:400]}"
                          + (f"\n-> {bsdoctor.headline(fnd)}" if fnd else ""), fnd)
        return last

    def json(self, *args, **kw):
        return parse_json(self.run(*args, "-f", "json", **kw).stdout)

    def logged_in(self) -> bool:
        try:
            return self.run("whoami", retries=1, check=False, timeout=60).returncode == 0
        except OSError:
            return False

    def find_run(self, experiment: str, run_id: str | None = None) -> dict | None:
        """The run already in BaseSpace: matched by experiment name OR by the instrument run id from RunInfo.xml (which is
        what BaseSpace stores as the run's Name), so a run uploaded earlier under a different label is adopted, not duplicated."""
        keys = {k for k in (experiment, run_id) if k}
        runs = [r for r in as_list(self.json("list", "runs")) if keys & {r.get("ExperimentName"), r.get("Name")}]
        return sorted(runs, key=lambda r: r.get("DateCreated") or "")[-1] if runs else None

    def get_run(self, rid) -> dict:
        return self.json("get", "run", "-i", rid)

    def app(self, name: str) -> dict:
        apps = [a for a in as_list(self.json("list", "applications", "--filter-term", name)) if a.get("Name") == name]
        if not apps:
            raise BSError(f"application '{name}' not found in your BaseSpace account")
        return sorted(apps, key=lambda a: [int(x) if x.isdigit() else 0 for x in re.split(r"\D+", str(a.get("VersionNumber", "0")))])[-1]


def _date_set(v) -> bool:
    """BaseSpace uses null or 0001-01-01 for 'not yet'."""
    return bool(v) and not str(v).startswith("0001")


def run_state(r: dict) -> str:
    """'ready' | 'uploading' | 'failed' for a BaseSpace run record.

    The upload-completed date decides, not the status text: BaseSpace can flag a fully uploaded run 'Needs Attention' (for example when
    it cannot read cycle counts or finds a sample-sheet problem). That is a warning about the run's metadata, not a failed upload, and
    must never lead to the upload being treated as partial or replaced."""
    st = str(r.get("Status", "")).lower().replace(" ", "")
    if _date_set(r.get("DateUploadCompleted")) or st in OK | {"ready", "new"}:
        return "ready"
    if st in FAIL:
        return "failed"
    return "uploading"


def local_files(run_dir: Path, skip_dirs=SKIP_DIRS, skip_ext=SKIP_EXT) -> list[Path]:
    out = []
    for dp, dn, fs in os.walk(run_dir):
        rel = Path(dp).relative_to(run_dir)
        if rel.parts and rel.parts[0] in skip_dirs:
            dn[:] = []
            continue
        out += [Path(dp) / f for f in fs if Path(f).suffix.lower() not in skip_ext]
    return out


# ---------------------------------------------------------------- upload with watchdog
def _online(timeout=4.0) -> bool:
    try:
        with socket.create_connection((API_HOST, 443), timeout=timeout):
            return True
    except OSError:
        return False


def _suspend(proc, on: bool):
    try:
        if os.name == "nt":
            import ctypes
            h = int(proc._handle)                                   # noqa: SLF001 (the Win32 process handle)
            (ctypes.windll.ntdll.NtSuspendProcess if on else ctypes.windll.ntdll.NtResumeProcess)(h)
        else:
            os.kill(proc.pid, signal.SIGSTOP if on else signal.SIGCONT)
    except Exception:  # noqa: BLE001
        pass


class KeepAwake:
    """Prevent system sleep while a long transfer runs (Windows); no-op elsewhere."""

    def __enter__(self):
        if os.name == "nt":
            import ctypes
            ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED
        return self

    def __exit__(self, *a):
        if os.name == "nt":
            import ctypes
            ctypes.windll.kernel32.SetThreadExecutionState(0x80000000)


PROG = re.compile(r"Uploaded (\d+) / (\d+) files")


def read_progress(path: Path):
    try:
        data = path.read_bytes().replace(b"\x00", b"")[-20000:].decode("ascii", "ignore")
    except OSError:
        return None
    m = PROG.findall(data)
    return (int(m[-1][0]), int(m[-1][1])) if m else None


def upload_args(cfg: dict, logfile: Path) -> list[str]:
    a = ["upload", "run", "-n", cfg["experiment_name"], "-t", cfg.get("instrument", "NextSeq"),
         "--concurrent-files", cfg.get("concurrent_files", 6), "--concurrent-parts", cfg.get("concurrent_parts", 8),
         "--part-size-mb", cfg.get("part_size_mb", 64), "--samplesheet", cfg["samplesheet_name"]]
    for d in SKIP_DIRS:
        a += ["--skip-dir", d]
    for e in SKIP_EXT:
        a += ["--skip-ext", e]
    return [str(x) for x in a] + ["--no-progress-bars", "--log", str(logfile), str(cfg["run_dir"])]


# ---------------------------------------------------------------- workflow
class Workflow:
    STAGES = ["upload", "sheet", "preflight", "launch", "wait", "download", "normalise"]

    def __init__(self, cfg: dict, bs: BS, log=print, sleep=time.sleep, watchdog=True):
        self.cfg, self.bs, self.log, self.sleep, self.watchdog = cfg, bs, log, sleep, watchdog
        self.out = Path(cfg["outdir"])
        self.out.mkdir(parents=True, exist_ok=True)
        self.sp = self.out / "basespace_state.json"
        self.state = self._load()

    # --- state
    def _load(self) -> dict:
        try:
            s = json.loads(self.sp.read_text(encoding="utf-8"))
            if s.get("experiment") == self.cfg["experiment_name"]:
                return s
        except (OSError, ValueError):
            pass
        return {"experiment": self.cfg["experiment_name"], "done": {}, "run_id": None, "appsession_id": None, "sheet_file": None}

    def _save(self):
        tmp = self.sp.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.state, indent=1), encoding="utf-8")
        os.replace(tmp, self.sp)

    def _progress(self, stage: str, done=None, total=None, note=""):
        pf = self.cfg.get("progress_file")
        if pf:
            Path(pf).write_text(json.dumps({"stage": stage, "done": done or 0, "total": total or 0, "note": note,
                                            "finished": False}), encoding="utf-8")

    # --- driver
    def run(self, stages=None):
        if not self.cfg.get("confirm_cloud"):
            raise BSError("refusing to start: this uploads the run folder to Illumina's cloud and may use iCredits. "
                          "Confirm explicitly (confirm_cloud / --confirm-cloud).")
        if not self.bs.logged_in():
            raise BSError("not signed in to BaseSpace. Sign in first (the setup window has a 'Sign in' button, or run: bs auth)")
        for st in (stages or self.STAGES):
            if self.state["done"].get(st):
                self.log(f"[{st}] already done: skipping")
                continue
            self.log(f"=== BaseSpace stage: {st} ===")
            try:
                getattr(self, "stage_" + st)()
            except BSError as e:
                self.state["last_error"] = {"stage": st, "message": str(e).splitlines()[0][:500], "when": time.strftime("%Y-%m-%d %H:%M:%S"),
                                            "findings": e.findings or bsdoctor.explain(str(e))}
                self._save()
                raise
            self.state["done"][st] = time.strftime("%Y-%m-%d %H:%M:%S")
            self.state.pop("last_error", None)
            self._save()
        self._progress("complete")
        return self.state

    # --- upload
    def stage_upload(self):
        c, bs = self.cfg, self.bs
        run = bs.find_run(c["experiment_name"], c.get("run_id"))
        if run:
            run = bs.get_run(run["Id"])        # `bs list runs` is a summary without DateUploadCompleted: judge the full record
        if run and run_state(run) == "failed":
            run = self._handle_partial(run, "has a failed status")
        # An "uploading" run is assumed to be a live upload (often the lab's own `bs upload`
        # in another window) and is waited for rather than duplicated. The protection against
        # adopting a HALF-FINISHED upload is downstream and unconditional: _wait_run_ready
        # waits for the uploading state to clear, and _verify_upload then requires BaseSpace
        # to list exactly as many files as the run folder has.
        if run and run_state(run) == "uploading" and not c.get("assume_upload_running", True):
            run = self._handle_partial(run, "is not finished and no upload from this session is running")
        if not run:
            self._do_upload()
            run = bs.find_run(c["experiment_name"], c.get("run_id"))
            if not run:
                raise BSError("upload finished but the run is not visible in BaseSpace yet; run the workflow again to continue")
        else:
            # Adoption by experiment NAME is a weak match: another run can share the name.
            self.log(f"adopting existing BaseSpace run {run.get('Id')} ('{c['experiment_name']}', status "
                     f"{run.get('Status')}): not uploading again. If this is not the run you meant, delete it "
                     "in BaseSpace or give the run a different experiment name.")
        self.state["run_id"] = run["Id"]
        self._save()
        self._wait_run_ready(run["Id"])
        self._verify_upload(run["Id"])

    def _handle_partial(self, run: dict, why: str):
        if not self.cfg.get("replace_partial"):
            raise BSError(f"BaseSpace already has a run '{self.cfg['experiment_name']}' (id {run.get('Id')}) that {why}. `bs` cannot resume "
                          "an upload. Delete it in BaseSpace (it goes to the trash) and run again, or choose 'delete the partial upload and retry'.")
        self.log(f"moving the partial run {run.get('Id')} to the BaseSpace trash (replace_partial)")
        self.bs.run("delete", "run", "-i", run["Id"])
        return None

    def _do_upload(self):
        c = self.cfg
        logfile, stdout = self.out / "bs_upload.log", self.out / "bs_upload_stdout.txt"
        for f in (logfile, stdout):
            if f.exists():
                f.unlink()
        n_local = len(local_files(Path(c["run_dir"])))
        self.log(f"uploading {n_local} files from {c['run_dir']}")
        cmd = [*self.bs.exe, *upload_args(c, logfile)]
        with KeepAwake(), open(stdout, "wb") as so:
            proc = subprocess.Popen(cmd, stdout=so, stderr=subprocess.STDOUT, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            paused, fails, t_last = False, 0, 0.0
            while proc.poll() is None:
                self.sleep(c.get("watch_seconds", 10))
                if self.watchdog:
                    if _online():
                        fails = 0
                        if paused:
                            _suspend(proc, False); paused = False; self.log("internet is back: upload resumed")
                    else:
                        fails += 1
                        if fails >= 3 and not paused:
                            _suspend(proc, True); paused = True; self.log("internet is down: upload paused (the CLI's retries are not used up)")
                        continue
                if time.time() - t_last > 15:
                    t_last = time.time()
                    pr = read_progress(stdout)
                    if pr:
                        self._progress("upload", *pr)
                        self.log(f"uploaded {pr[0]} / {pr[1]} files")
            rc = proc.returncode
        if rc != 0:
            raise BSError(f"bs upload failed (exit {rc}); see {logfile}. A partial run may exist in BaseSpace: delete it (or use "
                          "replace_partial) before retrying, because bs cannot resume.")

    def _wait_run_ready(self, rid):
        c, t0, last = self.cfg, time.time(), None
        while True:
            r = self.bs.get_run(rid)
            s = run_state(r)
            if s == "ready":
                self.log(f"run {rid} is fully uploaded (status {r.get('Status')})")
                if str(r.get("Status", "")).lower().replace(" ", "") == "needsattention":
                    self.log("BaseSpace flags this run 'Needs Attention' (it could not read some run metadata, e.g. cycle counts). The upload itself is "
                             "complete; BCL Convert will use the corrected sample sheet. Open the run in BaseSpace to read the message if the demultiplexing fails.")
                return
            if s == "failed":
                raise BSError(f"BaseSpace marked the run {r.get('Status')}: re-upload needed")
            if r.get("Status") != last:
                self.log(f"waiting for the upload to complete (status {r.get('Status')})"); last = r.get("Status")
            self._progress("upload", note=f"waiting: {r.get('Status')}")
            if time.time() - t0 > c.get("max_wait_hours", 48) * 3600:
                raise BSError("gave up waiting for the upload to complete; run the workflow again to keep waiting")
            self.sleep(c.get("poll_seconds", 60))

    def _verify_upload(self, rid):
        want = len(local_files(Path(self.cfg["run_dir"])))
        try:
            have = len(as_list(self.bs.json("content", "run", "-i", rid)))
        except BSError as e:
            self.log(f"could not list the uploaded files to verify them ({e}); continuing")
            return
        if want and have < want:
            # Every file matters: 2% of a NextSeq run is thousands of CBCL files, and a missing
            # tile is silently missing data, not a rounding error.
            raise BSError(f"upload is incomplete: BaseSpace lists {have} files, the run folder has {want} "
                          f"({want - have} missing). Re-upload before demultiplexing.")
        self.log(f"upload check: BaseSpace lists {have} files (run folder has {want})")

    # --- corrected sample sheet
    def stage_sheet(self):
        c = self.cfg
        fixed = c.get("corrected_sheet")
        if not fixed or not Path(fixed).exists() or c.get("use_run_sheet"):
            self.log("using the sample sheet that was uploaded with the run")
            return
        bs = self.bs
        name = f"GenoSuv_{c['experiment_name']}"[:60]
        proj = next((p for p in as_list(bs.json("list", "projects", "--filter-term", name)) if p.get("Name") == name), None)
        if not proj:
            proj = as_list(bs.json("create", "project", "-n", name))[0]
        want, size = Path(fixed).name.lower(), Path(fixed).stat().st_size

        def find_file():
            for ds in as_list(bs.json("list", "datasets", "--project-id", proj["Id"])):
                for f in as_list(bs.json("content", "dataset", "-i", ds["Id"])):
                    if str(f.get("Name") or f.get("Path") or "").lower() == want and int(f.get("Size", size)) == size:
                        return f["Id"]
            return None

        fid = find_file()                      # an identical sheet already uploaded (earlier attempt) is reused, not duplicated
        if not fid:
            bs.run("upload", "dataset", "-t", "common.files", "-p", proj["Id"], "-l", f"{name} sheet", str(fixed))
            fid = find_file()
        if not fid:
            raise BSError("uploaded the corrected sample sheet but could not find its file id")
        self.state["sheet_file"] = fid
        self.log(f"corrected sample sheet ready in BaseSpace (file {fid})")

    def fix_sheet(self, variant: str = "fixed"):
        """Write a corrected sheet from the run's real geometry (variant 'fixed'), or the same with index 2 reverse-complemented ('i5rc', for
        runs where most reads end up undetermined because the i5 orientation differs), upload it, and reset the stages that depend on it."""
        c = self.cfg
        if variant not in ("fixed", "i5rc"):
            raise BSError("unknown sheet variant")
        src = Path(c["run_dir"]) / c["samplesheet_name"]
        ri_path = Path(c["run_dir"]) / "RunInfo.xml"
        ri = samplesheet.read_run_info(ri_path) if ri_path.exists() else None
        dest = self.out / f"SampleSheet.{variant}.csv"
        make_sheet(src, dest, ri, variant)
        c["corrected_sheet"], c["use_run_sheet"] = str(dest), False
        self.state["launch_seq"] = int(self.state.get("launch_seq", 1)) + 1
        self.state["sheet_file"] = None
        self.state["appsession_id"] = None
        for k in ("sheet", "launch", "wait", "download", "normalise"):
            self.state["done"].pop(k, None)
        self._save()
        self.stage_sheet()
        self.state["done"]["sheet"] = time.strftime("%Y-%m-%d %H:%M:%S")
        self._save()
        self.log(f"sheet '{dest.name}' uploaded; the next Resume launches BCL Convert with it")

    def stage_preflight(self):
        """The health check, run automatically right before credits are spent. Any failed check stops the workflow here, with the fix."""
        if self.cfg.get("skip_preflight"):
            self.log("pre-launch checks skipped (skip_preflight)")
            return
        rep = bsdoctor.doctor(self.bs, dict(self.cfg, app_name=self.cfg.get("app_name", "BCL Convert")), log=self.log)
        for c in rep["checks"]:
            self.log(f"  [{c['status']}] {c['title']}" + (f": {c['detail']}" if c["detail"] else ""))
        ok_net = any(c["status"] == "pass" for c in rep["checks"] if c["id"] in ("login", "run"))   # later checks reached BaseSpace: a failed ping is moot
        fails = [c for c in rep["checks"] if c["status"] == "fail" and not (c["id"] == "network" and ok_net)]
        if fails:
            findings = [{"code": c["id"].upper(), "title": c["title"], "cause": c["detail"], "fix": c["fix"], "severity": "bad", "actions": c["actions"], "evidence": ""} for c in fails]
            raise BSError("Pre-launch check failed (no credits were spent):\n- " + "\n- ".join(
                f"{c['title']}: {c['detail']}" + (f" -> {c['fix']}" if c["fix"] else "") for c in fails), findings)
        self.check_i5_orientation()
        self.log("pre-launch checks passed")

    # --- i5 orientation
    def check_i5_orientation(self):
        """Verify the i5 orientation against the actual index reads before BCL Convert runs.

        The local demultiplexer detects this; the BaseSpace route used to launch with whatever
        the sheet said. When the sheet's i5 is written in the other orientation, essentially
        every read lands in Undetermined - after hours of upload and paid compute. The check
        reads a small slice of one lane from the local run folder, so it costs nothing."""
        c = self.cfg
        def not_checked(reason: str, fatal_if_required: bool = True):
            """The check did not happen. Say so loudly and keep the fact in the run state (so the
            report can show 'orientation NOT verified'): a silent pass here let a wrongly
            oriented sheet go to BCL Convert."""
            self.log(f"i5 orientation NOT VERIFIED: {reason}")
            self.state["i5_check"] = {"status": "not_verified", "reason": reason}
            self._save()
            if fatal_if_required and c.get("require_i5_check"):
                raise BSError(f"The i5 orientation could not be verified ({reason}) and require_i5_check is set.")
            return None

        if c.get("skip_i5_check"):
            return not_checked("skip_i5_check is set", fatal_if_required=False)
        run_dir = Path(c.get("run_dir", ""))
        if not (run_dir / "RunInfo.xml").exists():
            return not_checked("the local run folder is not available here, so the index reads cannot be read")
        sheet = Path(c["corrected_sheet"]) if c.get("corrected_sheet") and not c.get("use_run_sheet") \
            else run_dir / c.get("samplesheet_name", "SampleSheet.csv")
        if not sheet.exists():
            return not_checked(f"{sheet.name} was not found")
        try:
            from . import demux
            layout = demux.read_layout(run_dir)
            if not layout.get("i2"):
                self.state["i5_check"] = {"status": "not_applicable", "reason": "this run has no index 2"}
                self._save()
                self.log("i5 orientation check not applicable: this run has no index 2")
                return None
            samples = demux.samples_from_sheet(sheet, strict=False)
            # the same masks/trims the sheet's OverrideCycles will apply in BCL Convert: comparing
            # the full index read with a shorter sample index would make every read a mismatch
            layout = demux.apply_override(layout, demux.read_override(sheet), samples, self.log)
            if layout["i2"][1] - layout["i2"][0] + 1 <= 0:
                self.state["i5_check"] = {"status": "not_applicable", "reason": "index 2 is masked out by OverrideCycles"}
                self._save()
                return None
            lanes = demux.lanes_in_run(run_dir) if hasattr(demux, "lanes_in_run") else [1]
            flip = demux.detect_i2_flip(run_dir, lanes[0], layout, samples, self.log)
        except ValueError as e:
            if str(e).startswith("neither i5 orientation"):
                # Neither orientation explains the index reads: wrong sheet for this run, or wrong
                # run. Launching would send nearly everything to Undetermined, so stop BEFORE credits.
                raise BSError(
                    "Neither orientation of index 2 in the sample sheet matches this run's index reads. "
                    "BCL Convert would put almost every read in Undetermined.",
                    [{"code": "I5_NO_MATCH", "title": "Sample sheet indexes do not match the run",
                      "cause": str(e), "fix": "Check that this is the sample sheet for this run (index sequences, "
                                              "lane column), then launch again.",
                      "severity": "bad", "actions": [], "evidence": ""}])
            return not_checked(f"{type(e).__name__}: {e}")
        except Exception as e:                      # noqa: BLE001 - a probe failure is reported, not silent
            return not_checked(f"{type(e).__name__}: {e}")
        self.state["i5_reverse_complement_needed"] = bool(flip)
        self.state["i5_check"] = {"status": "verified", "reverse_complement_needed": bool(flip)}
        self._save()
        if not flip:
            self.log("i5 orientation check: the sheet matches the index reads as written")
            return False
        variant = "i5rc"
        if c.get("auto_fix_i5", True):
            self.log("i5 orientation check: the index reads match the REVERSE COMPLEMENT of index 2 in the "
                     "sample sheet. Writing and uploading a corrected sheet before launching.")
            self.fix_sheet(variant)
            return True
        raise BSError(
            "The i5 (index 2) orientation in the sample sheet does not match this run's index reads: "
            "launching BCL Convert with it would put almost every read in Undetermined. "
            "Use the corrected sheet ('i5rc') before launching.",
            [{"code": "I5_ORIENTATION", "title": "Index 2 is in the wrong orientation",
              "cause": "The index reads match index 2 reverse-complemented, not as written in the sheet.",
              "fix": "Write and upload the i5-reverse-complemented sheet, then launch again.",
              "severity": "bad", "actions": [{"id": "fix_sheet_i5rc", "label": "Use the i5-corrected sheet"}],
              "evidence": ""}])

    # --- launch / wait
    def stage_launch(self):
        c, bs = self.cfg, self.bs
        seq = int(self.state.get("launch_seq", 1))             # a new sheet means a NEW session: never adopt the one made with the old sheet
        label = f"GenoSuv demux {c['experiment_name']}" + (f" #{seq}" if seq > 1 else "")
        if self.state["appsession_id"]:
            return
        for s in as_list(bs.json("list", "appsessions", "--filter-term", label[:40])):                 # adopt a session launched earlier
            if s.get("Name") == label and session_state(s) != "failed":
                self.state["appsession_id"] = s["Id"]; self._save()
                self.log(f"adopting existing app session {s['Id']} ('{label}')")
                return
        app = bs.app(c.get("app_name", "BCL Convert"))
        opts = ["-o", f"app-session-name:{label}", "-o", f"run_folder:{self.state['run_id']}"]
        if self.state.get("sheet_file"):
            opts += ["-o", f"sample_sheet:{self.state['sheet_file']}"]
        if c.get("tiles"):
            opts += ["-o", f"ICAPipelineParameter__tiles:{c['tiles']}"]
        try:
            res = bs.json("launch", "application", "-i", app["Id"], *opts)
        except BSError as e:
            if "UNSIGNED_LICENSE" in str(e) or "license agreement" in str(e).lower():
                raise BSError(f"BaseSpace needs the license agreement for '{app.get('Name')}' accepted before it can be launched from here. "
                              "This is a legal agreement, so it has to be you. In your browser: sign in at https://basespace.illumina.com, open the Apps tab, "
                              f"choose '{app.get('Name')}' (version {app.get('VersionNumber')}), click Launch Application, read the agreement and click Accept "
                              "(you can close the launch window afterwards without launching). Then press Resume: everything before this step is saved and will not be repeated.",
                              [f for f in bsdoctor.explain(str(e)) if f["code"] == "LICENSE"]) from e
            raise
        sid = (res[0] if isinstance(res, list) else res).get("Id") or (res.get("AppSession", {}) if isinstance(res, dict) else {}).get("Id")
        if not sid:
            raise BSError("launched BCL Convert but could not read the app session id: " + json.dumps(res)[:200])
        self.state["appsession_id"] = sid
        self.state["app"] = {"id": app["Id"], "version": app.get("VersionNumber")}
        self._save()
        self.log(f"launched {app.get('Name')} {app.get('VersionNumber')} (app session {sid})")

    def stage_wait(self):
        sid, c, t0, last = self.state["appsession_id"], self.cfg, time.time(), None
        unknown_since = None
        while True:
            try:
                rec = self.bs.json("get", "appsession", "-i", sid)
                rec = rec[0] if isinstance(rec, list) and rec else rec
            except BSError as e:
                if time.time() - t0 > c.get("max_wait_hours", 48) * 3600:
                    raise BSError("gave up waiting for BCL Convert: the app session could not be read "
                                  f"within {c.get('max_wait_hours', 48)} h ({str(e).splitlines()[0]})")
                self.log(f"could not read the app session ({str(e).splitlines()[0]}); will retry")
                self.sleep(c.get("poll_seconds", 60))
                continue
            es = session_state(rec)
            label = rec.get("ExecutionStatus") or rec.get("Status") or "?"
            if es == "ok":
                self.log(f"BCL Convert finished ({label}, {rec.get('RunningDuration', '?')} s)")
                return
            if es == "failed":
                self.log(f"BCL Convert ended with status {label}: {rec.get('StatusSummary', '')}. Reading the app's own log to find out why ...")
                try:
                    diag = bsdoctor.diagnose_session(self.bs, sid, self.out)
                except BSError as e:
                    diag = {"findings": bsdoctor.explain(rec.get("StatusSummary", "")), "log_lines": [], "summary": rec.get("StatusSummary")}
                    self.log(f"could not read the logs ({str(e).splitlines()[0]})")
                self.state["diagnosis"] = {k: diag.get(k) for k in ("id", "state", "execution_status", "summary", "findings", "log_lines", "logs")}
                self.state["appsession_id"] = None            # a resume must launch a fresh session, not wait on a dead one
                self.state["done"].pop("launch", None)
                self._save()
                for l in diag.get("log_lines", [])[-6:]:
                    self.log("  log: " + l)
                raise BSError(f"BCL Convert ended with status {label}: {rec.get('StatusSummary', '')}."
                              + (("\n-> " + bsdoctor.headline(diag["findings"])) if diag.get("findings") else
                                 "\n-> No known cause matched: open the app session in BaseSpace and read its log."), diag.get("findings"))
            if es == "unknown":
                unknown_since = unknown_since or time.time()
                if time.time() - unknown_since > c.get("unknown_status_minutes", 30) * 60:
                    raise BSError(f"BaseSpace reports an unrecognised app-session status '{label}' and has done so "
                                  f"for over {c.get('unknown_status_minutes', 30)} minutes. GenoSuv will not keep "
                                  "waiting on a status it cannot interpret: open the app session in BaseSpace.")
                self.log(f"BaseSpace reports an unrecognised status '{label}'; watching it for a short while")
            else:
                unknown_since = None
            if (es, label, rec.get("StatusSummary")) != last:
                self.log(f"BCL Convert: {label} {rec.get('StatusSummary', '')}")
                last = (es, label, rec.get("StatusSummary"))
            self._progress("demultiplex", note=f"{label}")
            if time.time() - t0 > c.get("max_wait_hours", 48) * 3600:
                raise BSError("gave up waiting for BCL Convert; run the workflow again to keep waiting")
            self.sleep(c.get("poll_seconds", 60))

    # --- download / normalise
    def _download(self, raw: Path, *extra):
        for attempt in range(1, 6):
            try:
                self.bs.run("download", "appsession", "-i", self.state["appsession_id"], "-o", str(raw), "--no-progress-bars", "--no-metadata",
                            *extra, timeout=24 * 3600, retries=1)
                return
            except BSError as e:
                if attempt == 5:
                    raise
                self.log(f"download interrupted ({e}); retrying (finished files are skipped), attempt {attempt + 1}/5")
                self.sleep(min(300, 15 * attempt))

    def _verify_download(self, raw: Path, mode: str):
        """Compare what BaseSpace lists for the session with what is on disk (names and sizes). Missing or short files are fetched again
        (finished files are skipped by the CLI); if the layout cannot be matched the check is skipped with a note, never a false failure."""
        for attempt in range(3):
            try:
                listing = as_list(self.bs.json("content", "appsession", "-i", self.state["appsession_id"]))
            except BSError as e:
                self.log(f"could not list the session's files to verify the download ({str(e).splitlines()[0]})")
                return
            subset = self.cfg.get("subset_samples") or []
            want = []
            for f in listing:
                path = str(f.get("Path") or f.get("Name") or "")
                low = path.lower()
                if mode == "reports" and not low.endswith(".csv"):
                    continue
                if mode == "subset" and not (low.endswith(".csv") or any(f"{x}_S" in path for x in subset)):
                    continue
                if mode == "all" and not (low.endswith(".csv") or low.endswith(".fastq.gz")):
                    continue
                want.append((path, int(f.get("Size") or 0)))
            if not want:
                return
            bad, found_any = [], False
            for path, size in want:
                loc = raw / path
                if not loc.exists():
                    hits = list(raw.rglob(Path(path).name))
                    loc = hits[0] if hits else None
                if loc is None:
                    bad.append(path)
                    continue
                found_any = True
                if size and loc.stat().st_size != size:
                    bad.append(path)
            if not found_any:
                self.log("could not match the downloaded files with BaseSpace's listing (different folder layout): size check skipped")
                return
            if not bad:
                self.log(f"download verified: {len(want)} files match BaseSpace's listing")
                return
            self.log(f"{len(bad)} file(s) missing or incomplete (e.g. {Path(bad[0]).name}); downloading them again (attempt {attempt + 1}/3)")
            for path, _ in want:
                if path in bad:
                    for loc in raw.rglob(Path(path).name):
                        loc.unlink()
            self.stage_download_files(raw, mode)
        raise BSError(f"{len(bad)} downloaded file(s) are still missing or incomplete after three attempts (e.g. {Path(bad[0]).name}). Check the disk space and the connection, then Resume.")

    def stage_download_files(self, raw: Path, mode: str):
        if mode == "reports":
            self._download(raw, "--extension", "csv")
        elif mode == "subset":
            self._download(raw, "--extension", "csv")
            subset = [x for x in (self.cfg.get("subset_samples") or []) if re.fullmatch(r"[A-Za-z0-9_.-]+", x)]
            if subset:
                pats = []
                for sid in subset:
                    pats += ["--include", f"*{sid}_S*_R1_001.fastq.gz", "--include", f"*{sid}_S*_R2_001.fastq.gz"]
                self._download(raw, "--exclude", "*", *pats)
        else:
            self._download(raw, "--extension", "fastq.gz", "--extension", "csv")

    def stage_download(self):
        """download_mode: all = every FASTQ + reports; reports = report files only (a few MB); subset = reports + the reads of
        `subset_samples` only (enough for the read-by-read comparison without a 160 GB download)."""
        mode = self.cfg.get("download_mode", "all")
        raw = self.out / "illumina_raw"
        raw.mkdir(exist_ok=True)
        self.stage_download_files(raw, mode)
        if not any(raw.rglob("Demultiplex_Stats.csv")):
            raise BSError("download finished but Demultiplex_Stats.csv was not found; check the app session outputs in BaseSpace")
        self._verify_download(raw, mode)
        n = sum(1 for _ in raw.rglob("*.fastq.gz"))
        if mode == "all" and n == 0:
            raise BSError("download finished but no FASTQ files were found; check the app session outputs in BaseSpace")
        if mode == "subset" and n == 0:
            self.log("no FASTQ files matched the sample filter: the comparison will use the reports only")
        bad = [p for p in raw.rglob("*.fastq.gz") if not _gz_ok(p)]
        if bad:
            for p in bad:
                p.unlink()
            raise BSError(f"{len(bad)} downloaded FASTQ files were damaged and were removed; run again to re-download them")
        self.log(f"downloaded {n} FASTQ files and {sum(1 for _ in raw.rglob('*.csv'))} report files (mode: {mode})")

    def stage_normalise(self):
        mode = self.cfg.get("download_mode", "all")
        samples = (self.cfg.get("samples") or []) if mode == "all" else []       # empty placeholders only make sense for a full download
        raw = self.out / "illumina_raw"
        info = normalise_fastq(raw, self.out, samples)
        seen: set = set()
        for rep in sorted(raw.rglob("*.csv"), key=lambda p: ("Reports" not in p.parts, str(p))):   # Reports/ copies win on name clashes
            if rep.name not in seen:
                shutil.copy2(rep, self.out / rep.name)
                seen.add(rep.name)
        self.state["normalised"] = info
        self.log(f"{info['samples_with_reads']} samples with reads, {info['empty_samples']} without; {info['undetermined_files']} Undetermined files left aside; "
                 f"{len(seen)} report files copied")


def make_sheet(src: Path, dest: Path, run_info: dict | None, variant: str = "fixed") -> Path:
    """Corrected copy of a v2 sample sheet (cycles aligned to the real run); variant 'i5rc' also reverse-complements Index2."""
    ss = samplesheet.SampleSheet.read(src)
    if run_info:
        ss = samplesheet.repair(ss, run_info)        # also converts a v1 sheet to the v2 BCL Convert needs
    else:
        ss = samplesheet.upgrade_to_v2(ss)
    if variant == "i5rc":
        from .demux import revcomp
        rows = ss.sections.get("BCLConvert_Data") or []
        if rows and "Index2" in rows[0]:
            k = rows[0].index("Index2")
            for r in rows[1:]:
                if len(r) > k and r[k]:
                    r[k] = revcomp(r[k])
    Path(dest).write_text(ss.to_text(), encoding="utf-8")
    return Path(dest)


def _gz_ok(p: Path) -> bool:
    try:
        if p.stat().st_size < 20:
            return False
        with open(p, "rb") as f:
            head = f.read(2)
        if head != bytes([0x1F, 0x8B]):
            return False
        with gzip.open(p, "rb") as g:                 # reads the first block: catches truncated/garbled starts
            g.read(1024)
        return True
    except (OSError, EOFError, gzip.BadGzipFile):
        return False


def normalise_fastq(src: Path, dest: Path, samples: list[str]) -> dict:
    """Illumina names -> <Sample_ID>_R1/R2.fastq.gz, lanes concatenated in lane order (valid for gzip). Atomic and re-runnable."""
    groups: dict = {}
    und = 0
    for p in sorted(Path(src).rglob("*.fastq.gz")):
        m = FQ_RE.match(p.name)
        if not m:
            continue
        if m["sid"] == "Undetermined":
            und += 1
            continue
        groups.setdefault((m["sid"], int(m["mate"])), []).append((int(m["lane"] or 0), p))
    for (sid, mate), files in groups.items():
        out = Path(dest) / f"{sid}_R{mate}.fastq.gz"
        part = out.with_name(out.name + ".part")
        with open(part, "wb") as w:
            for _, p in sorted(files):
                with open(p, "rb") as r:
                    shutil.copyfileobj(r, w, 8 << 20)
        os.replace(part, out)
    have = {sid for sid, _ in groups}
    empty = 0
    for sid in samples:
        if sid not in have:
            for mate in (1, 2):
                (Path(dest) / f"{sid}_R{mate}.fastq.gz").write_bytes(gzip.compress(b""))
            empty += 1
    return {"samples_with_reads": len(have), "empty_samples": empty, "undetermined_files": und,
            "unexpected_samples": sorted(have - set(samples)) if samples else []}


def status(outdir: Path) -> dict:
    try:
        return json.loads((Path(outdir) / "basespace_state.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _pick_subset(stats_dir, n: int, samples: list) -> list:
    """The n samples with the most reads according to our own demux_stats.tsv (best for a read-identity check); else the first n."""
    import csv
    if stats_dir:
        p = Path(stats_dir) / "demux_stats.tsv"
        if p.exists():
            with open(p, encoding="utf-8") as f:
                rows = sorted(csv.DictReader(f, delimiter="\t"), key=lambda r: -int(r["reads"]))
            return [r["sample"] for r in rows if int(r["reads"]) > 0][:n]
    return list(samples)[:n]


def cmd_basespace(a) -> int:
    """`genosuv basespace`: run (or resume) the BaseSpace demultiplexing workflow."""
    exe = find_bs(a.bs or "")
    if not exe:
        print("BaseSpace CLI (bs) not found. Give its path with --bs, or put bs on PATH.", file=sys.stderr)
        return 2
    bs = BS(exe)
    if a.login:
        return subprocess.call([*exe, "auth"])
    outdir = Path(a.outdir)
    if a.status:
        print(json.dumps(status(outdir), indent=1))
        return 0
    from . import demux
    sheet = Path(a.corrected_sheet) if a.corrected_sheet and Path(a.corrected_sheet).exists() else Path(a.run_dir) / a.samplesheet_name
    samples = sorted({s["sample"] for s in demux.samples_from_sheet(sheet, strict=False)}) if sheet.exists() else []
    cfg = {"run_id": samplesheet.run_id_of(a.run_dir), "run_dir": a.run_dir, "samplesheet_name": a.samplesheet_name, "experiment_name": a.name, "outdir": a.outdir,
           "corrected_sheet": a.corrected_sheet, "use_run_sheet": a.use_run_sheet, "samples": samples,
           "confirm_cloud": a.confirm_cloud, "replace_partial": a.replace_partial, "poll_seconds": a.poll_seconds,
           "tiles": a.tiles, "progress_file": a.progress_file, "instrument": a.instrument, "skip_preflight": a.skip_preflight,
           "download_mode": a.download, "subset_samples": _pick_subset(a.subset_from, a.subset_n, samples) if a.download == "subset" else []}
    try:
        Workflow(cfg, bs).run(a.stages.split(",") if a.stages else None)
    except BSError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    print(f"wrote {a.outdir}/<Sample_ID>_R1/R2.fastq.gz (Illumina BCL Convert)")
    return 0
