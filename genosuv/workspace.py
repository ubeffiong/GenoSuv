"""The user's working folder: where run folders, FASTQs, results, logs and the folder tree live.

It can be any folder: this PC's disk, an external/USB drive, a mapped network drive or a share. Choosing it is a *decision about
patient-level data*, so everything here is defensive:

  * the path is normalised and validated (exists or can be created, really writable, enough free space, not a system folder);
  * drive type is detected (PC disk / external / network) and each type gets the right warnings (sync folders, hot-unplug, speed);
  * on Windows the Nextflow step runs through WSL, so a drive must also be visible there (UNC shares are not);
  * the choice is stored per user in ~/.genosuv/config.json (outside any working folder, so it survives a missing drive);
  * if the saved folder is missing at start-up (drive unplugged) nothing silently falls back to another folder: the UI is told
    the folder is unavailable and every data operation is refused until it is reconnected or another folder is chosen.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

IS_WIN = os.name == "nt"
LOW_SPACE = 50 * 2**30
SYNC_MARKERS = ("onedrive", "dropbox", "google drive", "googledrive", "icloud", "box sync", "sync.com")


# ---------------------------------------------------------------- per-user config (outside the working folder)
def home_dir() -> Path:
    p = Path(os.environ.get("GENOSUV_HOME") or (Path.home() / ".genosuv"))
    p.mkdir(parents=True, exist_ok=True)
    return p


def load_config() -> dict:
    try:
        return json.loads((home_dir() / "config.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def save_config(cfg: dict):
    p = home_dir() / "config.json"
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(cfg, indent=1), encoding="utf-8")
    os.replace(tmp, p)


def remember(path: Path):
    cfg = load_config()
    rec = [str(path)] + [r for r in cfg.get("recent", []) if _key(r) != _key(path)]
    cfg.update(workdir=str(path), recent=rec[:8])
    save_config(cfg)


# ---------------------------------------------------------------- path helpers
def _key(p) -> str:
    s = str(p).rstrip("\\/")
    return s.lower() if IS_WIN else s


def normalise(raw: str) -> Path:
    """User text -> absolute Path. Strips quotes/whitespace, expands ~ and %VARS%; refuses relative paths."""
    s = (raw or "").strip().strip('"').strip("'").strip()
    if not s:
        raise ValueError("enter a folder path")
    s = os.path.expandvars(os.path.expanduser(s))
    if "\x00" in s or any(c in s for c in "<>|*?\"") and not s.startswith("\\\\?\\"):
        raise ValueError("the path contains characters that are not allowed (< > | * ? \")")
    p = Path(s)
    if not p.is_absolute():
        raise ValueError("give the full path (for example D:\\GenoSuvData or /mnt/data/genosuv), not a relative one")
    return Path(os.path.normpath(str(p)))


def is_unc(p: Path) -> bool:
    return IS_WIN and str(p).startswith("\\\\") and not str(p).startswith("\\\\?\\")


def drive_kind(p: Path) -> tuple[str, str]:
    """(code, label): internal | external | network | optical | ram | unknown"""
    if is_unc(p):
        return "network", "network share"
    if IS_WIN:
        try:
            import ctypes
            t = ctypes.windll.kernel32.GetDriveTypeW(p.anchor or "C:\\")
            return {2: ("external", "external / removable drive"), 3: ("internal", "this PC's disk"),
                    4: ("network", "mapped network drive"), 5: ("optical", "optical drive"), 6: ("ram", "RAM disk")}.get(t, ("unknown", "unknown drive type"))
        except Exception:  # noqa: BLE001
            return "unknown", "unknown drive type"
    try:
        best = ("", "")
        for line in open("/proc/mounts", encoding="utf-8", errors="replace"):
            dev, mnt, fs = line.split()[:3]
            if str(p) == mnt or str(p).startswith(mnt.rstrip("/") + "/"):
                if len(mnt) >= len(best[0]):
                    best = (mnt, fs)
        fs = best[1]
        if fs in ("nfs", "nfs4", "cifs", "smb3", "smbfs", "fuse.sshfs"):
            return "network", "network share"
        if best[0].startswith(("/media", "/run/media", "/mnt/wsl")) or fs in ("vfat", "exfat", "ntfs", "ntfs3", "fuseblk"):
            return "external", "external / removable drive"
        return "internal", "this computer's disk"
    except OSError:
        pass
    if sys.platform == "darwin":
        return ("external", "external / removable drive") if str(p).startswith("/Volumes/") else ("internal", "this computer's disk")
    return "unknown", "unknown drive type"


def _existing_ancestor(p: Path) -> Path | None:
    q = p
    while True:
        if q.exists():
            return q
        if q.parent == q:
            return None
        q = q.parent


SYSTEM_DIRS = [r"C:\Windows", r"C:\Program Files", r"C:\Program Files (x86)", r"C:\ProgramData", "/bin", "/boot", "/dev", "/etc",
               "/lib", "/proc", "/sys", "/usr", "/sbin", "/System"]


def _is_system(p: Path) -> bool:
    k = _key(p)
    return any(k == _key(s) or k.startswith(_key(s) + os.sep) for s in SYSTEM_DIRS)


_wsl_cache: dict = {}


def wsl_path(p: Path) -> str | None:
    """Where WSL sees this Windows path (/mnt/<drive>/...), or None when it cannot (UNC share, unmounted drive)."""
    s = str(p)
    m = re.match(r"^([A-Za-z]):[\\/]?(.*)$", s)
    if not IS_WIN:
        return s
    if not m:
        return None
    return f"/mnt/{m.group(1).lower()}/" + m.group(2).replace("\\", "/")


def wsl_can_see(p: Path, max_age: float = 60.0) -> bool:
    """True if WSL can see the drive (a hot-plugged USB drive often is not mounted in a running WSL)."""
    if not IS_WIN:
        return True
    wp = wsl_path(p)
    if not wp:
        return False
    drive = wp.split("/")[2]
    hit = _wsl_cache.get(drive)
    if hit and time.time() - hit[0] < max_age:
        return hit[1]
    try:
        r = subprocess.run(["wsl", "-e", "test", "-d", f"/mnt/{drive}"], capture_output=True, timeout=20,
                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        ok = r.returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        ok = False
    _wsl_cache[drive] = (time.time(), ok)
    return ok


# ---------------------------------------------------------------- validation
def check(raw: str, probe_wsl: bool = True) -> dict:
    """Validate a candidate working folder WITHOUT creating anything permanent. Returns a report the UI can show:
    ok (usable), errors (blockers), warnings, will_create, kind, free/total bytes, resolved path."""
    out: dict = {"input": raw, "ok": False, "errors": [], "warnings": [], "will_create": False, "exists": False,
                 "kind": "unknown", "kind_label": "", "free": None, "total": None, "path": "", "wsl_ok": None}
    try:
        p = normalise(raw)
    except ValueError as e:
        out["errors"].append(str(e))
        return out
    out["path"] = str(p)
    kind, label = drive_kind(p)
    out.update(kind=kind, kind_label=label)
    if _is_system(p):
        out["errors"].append("that is an operating-system folder: choose a normal data folder")
        return out
    if p.exists() and not p.is_dir():
        out["errors"].append("that path is a file, not a folder")
        return out
    anc = _existing_ancestor(p)
    if anc is None or (IS_WIN and p.drive and not Path(p.drive + "\\").exists()):
        out["errors"].append(f"drive {p.drive or str(p)[:3]} is not connected or does not exist: plug it in / reconnect it, then check again")
        return out
    out["exists"] = p.is_dir()
    out["will_create"] = not p.exists()
    try:
        du = shutil.disk_usage(anc)
        out["free"], out["total"] = du.free, du.total
    except OSError:
        out["warnings"].append("could not read the free space of that location")
    # real write test: in the folder itself, or in the nearest existing parent when the folder will be created
    probe_dir = p if p.exists() else anc
    probe = probe_dir / f".genosuv_write_test_{os.getpid()}"
    try:
        probe.write_bytes(b"ok")
        probe.unlink()
    except OSError as e:
        out["errors"].append(f"cannot write to {probe_dir}: {e.strerror or e}. Choose a folder you have write permission for"
                             + (" (the drive may be read-only or full)" if kind in ("external", "network") else ""))
        return out
    if p.exists() and any(p.iterdir()):
        n = sum(1 for c in p.iterdir() if not c.name.startswith("."))
        if n:
            out["warnings"].append(f"the folder already has {n} item(s); existing GenoSuv run folders will appear in the list, other files are left alone")
    if out["free"] is not None and out["free"] < LOW_SPACE:
        out["warnings"].append(f"only {out['free'] / 2**30:.0f} GB free; a full run of this size writes about 160 GB of FASTQ plus results")
    low = str(p).lower()
    if any(m in low for m in SYNC_MARKERS):
        out["warnings"].append("this folder is inside a cloud-sync folder (OneDrive/Dropbox/...): syncing very large FASTQ files is slow and can lock files "
                               "mid-run. A plain folder outside the sync folder is safer.")
    if kind == "external":
        out["warnings"].append("external drive: keep it plugged in while runs are going. If it disconnects, runs stop, and Resume continues from the last checkpoint.")
    if kind == "network":
        out["warnings"].append("network location: slower, and a dropped connection stops the run (Resume continues). Large FASTQ files are better on a local or external disk.")
    if len(str(p)) > 180:
        out["warnings"].append("the path is very long; Windows tools can fail on paths over 260 characters once run names are added")
    if IS_WIN and probe_wsl:
        if is_unc(p):
            out["wsl_ok"] = False
            out["warnings"].append("the Nextflow pipeline runs through WSL, which cannot use a \\\\server\\share path. Map the share to a drive letter "
                                   "(File Explorer > Map network drive) to run the pipeline; checking files and splitting reads work as they are.")
        else:
            out["wsl_ok"] = wsl_can_see(p)
            if not out["wsl_ok"]:
                out["warnings"].append(f"WSL cannot see drive {p.drive} yet (a USB drive connected after WSL started is not mounted). "
                                       "Restart WSL (run `wsl --shutdown` in PowerShell) so it is mounted; needed for the pipeline step.")
    out["ok"] = True
    return out


def ensure_pipeline_ok(p: Path):
    """Raise a clear error if the Nextflow step cannot use this folder (Windows/WSL only)."""
    if not IS_WIN:
        return
    if is_unc(p):
        raise ValueError("the working folder is a network share (\\\\server\\...), which WSL cannot use. Map it to a drive letter or choose another folder.")
    if not wsl_can_see(p, max_age=5):
        raise ValueError(f"WSL cannot see drive {p.drive}. Restart WSL (wsl --shutdown) so the drive is mounted, then try again.")


# ---------------------------------------------------------------- the active workspace
class Workspace:
    """Holds the active working folder for the running server. `available()` is checked on every request, so a drive that is
    unplugged mid-session is noticed immediately."""

    def __init__(self, path: Path, source: str = "default"):
        self.path = Path(path)
        self.source = source            # default | saved | cli | env

    def available(self) -> bool:
        try:
            return self.path.is_dir()
        except OSError:
            return False

    def describe(self) -> dict:
        kind, label = drive_kind(self.path)
        free = None
        if self.available():
            try:
                free = shutil.disk_usage(self.path).free
            except OSError:
                pass
        cfg = load_config()
        return {"path": str(self.path), "available": self.available(), "kind": kind, "kind_label": label, "free": free,
                "source": self.source, "recent": [r for r in cfg.get("recent", [])][:8]}


def resolve_start(root: Path, workdir: str | None = None, use_config: bool = False) -> Workspace:
    """Start-up choice: --workdir > $GENOSUV_WORKDIR > saved config (when use_config) > <root>/runs. A bad explicit/saved folder is
    kept as the active (unavailable) workspace so the UI can say so; it never silently swaps to another folder."""
    if workdir:
        return Workspace(normalise(workdir), "cli")
    env = os.environ.get("GENOSUV_WORKDIR")
    if env:
        return Workspace(normalise(env), "env")
    if use_config:
        saved = load_config().get("workdir")
        if saved:
            return Workspace(Path(saved), "saved")
    return Workspace(Path(root).resolve() / "runs", "default")
