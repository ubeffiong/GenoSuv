"""Which folders and files the page may list or read.

The folder picker and the input-detection endpoints used to accept any path the page sent: list `C:\\Windows`, read `~/.ssh`, open any
file as "metadata". The page is local and token-protected, so this is defence in depth, but a stolen token or a cross-site trick should
not be able to walk the whole disk or read credential files.

A path is allowed when, after resolving links and `..`, it
  * is inside an allowed root: the user's home folder, the working folder (runs root), the folders the user added (config key
    `browse_roots`, or the GENOSUV_BROWSE_ROOTS environment variable, separated by the OS path separator), or
  * is on a data volume other than the system drive (Windows: any other lettered drive; POSIX: /mnt, /media, /Volumes, /srv, /data),
and it is NOT in a denied place (system folders, credential folders such as .ssh/.aws/.gnupg/.kube, GenoSuv's own config folder).
Denial wins over every allowance, except that the working folder is always allowed.
`metadata_ok` limits what the metadata preview may open: table/spreadsheet extensions, at most MAX_TABLE_BYTES.
"""
from __future__ import annotations

import os
import string
from pathlib import Path

IS_WIN = os.name == "nt"
MAX_TABLE_BYTES = 200 * 2**20
TABLE_EXT = (".csv", ".tsv", ".txt", ".xlsx", ".xls", ".tab")

# Folder or file NAMES that hold credentials or secrets wherever they sit.
SECRET_NAMES = {".ssh", ".aws", ".gnupg", ".kube", ".docker", ".azure", ".git-credentials", ".netrc", ".npmrc", ".pypirc", ".gcloud", "gcloud",
                ".password-store", "id_rsa", "id_ed25519", "credentials", "ncbi_key", "ncbi_key.json", "session_key"}
WIN_SYSTEM = ("windows", "program files", "program files (x86)", "programdata", "$recycle.bin", "system volume information", "recovery", "boot")
WIN_USER_SENSITIVE = ("appdata",)
POSIX_SYSTEM = ("/etc", "/proc", "/sys", "/dev", "/boot", "/root", "/var/lib", "/var/log", "/var/run", "/run", "/usr", "/bin", "/sbin", "/lib",
                "/lib64", "/opt", "/snap", "/private/etc", "/System", "/Library", "/Applications")
POSIX_DATA = ("/mnt", "/media", "/Volumes", "/srv", "/data")


class PathBlocked(ValueError):
    """A path the page may not open. The message says why and what to do; it is shown to the user."""


def _real(p) -> Path:
    return Path(os.path.realpath(os.path.expanduser(str(p))))


def _inside(child: Path, parent: Path) -> bool:
    c, p = os.path.normcase(str(child)), os.path.normcase(str(parent))
    return c == p or c.startswith(p.rstrip("\\/") + os.sep)


def _config_dir() -> Path | None:
    try:
        from . import workspace
        return _real(workspace.home_dir())
    except Exception:
        return None


def user_roots() -> list:
    out = []
    try:
        from . import workspace
        out += [str(x) for x in (workspace.load_config().get("browse_roots") or [])]
    except Exception:
        pass
    out += [x for x in (os.environ.get("GENOSUV_BROWSE_ROOTS") or "").split(os.pathsep) if x.strip()]
    return [_real(x) for x in out if x and Path(x).is_dir()]


def base_roots(runs=None) -> list:
    roots = [_real(Path.home())]
    if runs:
        roots.append(_real(runs))
    try:
        from . import workspace
        cfg = workspace.load_config()
        for k in ("workdir",):
            if cfg.get(k):
                roots.append(_real(cfg[k]))
    except Exception:
        pass
    return roots + user_roots()


def system_drive() -> str:
    return (os.environ.get("SystemDrive") or "C:").upper().rstrip("\\/")


def _on_data_volume(p: Path) -> bool:
    s = str(p)
    if IS_WIN:
        drv = os.path.splitdrive(s)[0].upper()
        return bool(drv) and drv != system_drive() and not drv.startswith("\\\\")
    return any(s == d or s.startswith(d + "/") for d in POSIX_DATA)


def denied(p: Path, runs=None) -> str:
    """Why this (resolved) path is off limits, or '' when it is not."""
    if runs and _inside(p, _real(runs)):
        return ""                                            # the working folder is always allowed
    cfg = _config_dir()
    if cfg and _inside(p, cfg):
        return "GenoSuv's own settings folder (it holds your session and NCBI keys)"
    parts = [x.lower() for x in p.parts]
    for x in parts:
        if x in SECRET_NAMES:
            return f"a folder or file that holds credentials ({x})"
    import tempfile
    if _inside(p, _real(tempfile.gettempdir())):
        return ""                                            # scratch space: nothing private lives there
    if IS_WIN:
        drv = os.path.splitdrive(str(p))[0].upper()
        rest = parts[1:] if drv else parts
        if drv == system_drive() and rest and rest[0] in WIN_SYSTEM:
            return "a Windows system folder"
        sysroot = os.environ.get("SystemRoot")
        if sysroot and _inside(p, _real(sysroot)):
            return "a Windows system folder"
        if any(x in WIN_USER_SENSITIVE for x in parts) and _inside(p, _real(Path.home())):
            return "your application-data folder (it holds saved logins)"
    else:
        for s in POSIX_SYSTEM:
            if str(p) == s or str(p).startswith(s + "/"):
                return "a system folder"
    return ""


def check(path, runs=None) -> Path:
    """The resolved path when the page may open it; PathBlocked with the reason otherwise."""
    if path is None or str(path).strip() == "" or "\x00" in str(path):
        raise PathBlocked("no path given")
    p = _real(path)
    why = denied(p, runs)
    if why:
        raise PathBlocked(f"GenoSuv will not open {why}. Choose a folder that holds your sequencing data.")
    if any(_inside(p, r) for r in base_roots(runs)) or _on_data_volume(p):
        return p
    raise PathBlocked("That folder is outside the places GenoSuv may open (your home folder, the working folder, other drives, and folders you add). "
                      "Add it with 'Allow this folder' in the folder picker, or set GENOSUV_BROWSE_ROOTS.")


def start_points(runs=None) -> list:
    """What the picker shows before a folder is chosen: [{'name','path','kind'}]."""
    out, seen = [], set()

    def add(name, p, kind):
        k = os.path.normcase(str(p))
        if k not in seen and Path(p).is_dir():
            seen.add(k)
            out.append({"name": name, "dir": True, "path": str(p), "kind": kind})
    add("Home folder", Path.home(), "home")
    if runs:
        add("Working folder", runs, "work")
    for r in user_roots():
        add(f"{r.name or r} (added)", r, "added")
    if IS_WIN:
        for d in string.ascii_uppercase:
            if f"{d}:" != system_drive() and Path(f"{d}:\\").exists():
                add(f"{d}:\\", f"{d}:\\", "drive")
    else:
        for d in POSIX_DATA:
            if Path(d).is_dir():
                for c in sorted(Path(d).iterdir()) if d in ("/mnt", "/media", "/Volumes") else [Path(d)]:
                    if c.is_dir():
                        add(str(c), c, "volume")
    return out


def add_root(path) -> Path:
    """Remember a folder the user chose to allow. Refused when it is a denied place."""
    from . import workspace
    p = _real(path)
    if not p.is_dir():
        raise PathBlocked("that is not a folder")
    why = denied(p)
    if why:
        raise PathBlocked(f"GenoSuv will not allow {why}.")
    if p == Path(p.anchor):
        raise PathBlocked("an entire drive cannot be allowed at once; choose the folder that holds your data")
    cfg = workspace.load_config()
    roots = [r for r in (cfg.get("browse_roots") or []) if _real(r) != p]
    cfg["browse_roots"] = roots + [str(p)]
    workspace.save_config(cfg)
    return p


def remove_root(path) -> None:
    from . import workspace
    p = _real(path)
    cfg = workspace.load_config()
    cfg["browse_roots"] = [r for r in (cfg.get("browse_roots") or []) if _real(r) != p]
    workspace.save_config(cfg)


def metadata_ok(path, runs=None) -> Path:
    """For the metadata preview: an allowed path that is a table or spreadsheet of sane size."""
    p = check(path, runs)
    if not p.is_file():
        raise PathBlocked("that is not a file")
    if p.suffix.lower() not in TABLE_EXT:
        raise PathBlocked(f"only table files ({', '.join(TABLE_EXT)}) can be previewed as metadata, not {p.suffix or 'a file with no extension'}")
    if p.stat().st_size > MAX_TABLE_BYTES:
        raise PathBlocked(f"that file is larger than {MAX_TABLE_BYTES // 2**20} MB, too big for a metadata table")
    return p
