"""Windows/WSL path translation, and where the workflow files live, in one place.

There were two implementations (`wizard.win_to_wsl` and `workspace.wsl_path`) that disagreed:
one returned a wrong path for a UNC share (\\\\server\\share became //server/share, which WSL
cannot open) and the other returned None. A wrong path here sends a pipeline's output to a
directory nobody is watching, so both now call this module.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

IS_WIN = os.name == "nt"
_DRIVE = re.compile(r"^([A-Za-z]):(?:[\\/](.*))?$")
_UNC = re.compile(r"^[\\/]{2}([^\\/]+)[\\/]+([^\\/]+)[\\/]?(.*)$")
_WSL_UNC = re.compile(r"^[\\/]{2}wsl(?:\$|\.localhost)[\\/]+[^\\/]+(?:[\\/]+(.*))?$", re.I)
_WSL_MNT = re.compile(r"^/mnt/([a-z])(/.*)?$", re.I)


def translate(p, strict: bool = False, allow_relative: bool = False) -> str | None:
    """Windows path -> the path WSL sees. Pure: it does not look at the operating system.

    * 'C:\\a b\\c' -> '/mnt/c/a b/c'
    * '\\\\?\\C:\\x' (extended-length prefix) -> '/mnt/c/x'
    * '\\\\wsl$\\Ubuntu\\home\\u' and '\\\\wsl.localhost\\Ubuntu\\home\\u' -> '/home/u'
    * a network share ('\\\\server\\share') is NOT reachable as /mnt/...: None, or ValueError when
      `strict` (for callers about to hand the path to a command, which must not guess)
    * a drive-relative path ('C:foo') depends on a per-drive working directory: refused
    * a POSIX path is returned unchanged; a relative path only with allow_relative."""
    s = str(p)
    if s.startswith("\\\\?\\") or s.startswith("//?/"):
        s = s[4:]
        if s.upper().startswith("UNC\\"):
            s = "\\\\" + s[4:]
    m = _WSL_UNC.match(s)
    if m:
        return "/" + (m.group(1) or "").replace("\\", "/")
    if re.match(r"^[A-Za-z]:[^\\/]", s):
        if strict:
            raise ValueError(f"{s} is relative to a drive's current directory; give the full path")
        return None
    m = _DRIVE.match(s)
    if m:
        tail = (m.group(2) or "").replace("\\", "/")
        return f"/mnt/{m.group(1).lower()}/" + tail if tail else f"/mnt/{m.group(1).lower()}"
    if _UNC.match(s):
        if strict:
            raise ValueError(
                f"{s} is a network share. WSL cannot reach it as a /mnt path: map it to a drive "
                "letter in Windows, or copy the data to a local disk, then try again.")
        return None
    if s.startswith("/"):                       # already a POSIX path
        return s.replace("\\", "/")
    if allow_relative:
        return s.replace("\\", "/")
    if strict:
        raise ValueError(f"cannot translate {s} to a WSL path")
    return None


def to_wsl(p, strict: bool = False) -> str | None:
    """The path WSL sees for `p`, or None when it cannot see it. Off Windows there is no WSL
    boundary to cross, so the path is returned unchanged."""
    if not IS_WIN:
        return str(p)
    return translate(p, strict=strict)


def wsl_mount_point(drive: str) -> str:
    """Where WSL mounts a Windows drive letter: '/mnt/c'."""
    return "/mnt/" + drive.lower().rstrip(":")


def wsl_drive_of(wsl_path_: str) -> str | None:
    """The Windows drive letter a /mnt/<x>/... path lives on, or None when the path is inside the
    distribution itself (for example one that came from a \\wsl$ share)."""
    m = _WSL_MNT.match(wsl_path_ or "")
    return m.group(1).lower() if m else None


def from_wsl(p) -> str:
    """/mnt/c/dir -> C:\\dir on Windows (unchanged elsewhere)."""
    s = str(p)
    m = _WSL_MNT.match(s)
    if not IS_WIN or not m:
        return s
    tail = (m.group(2) or "").lstrip("/").replace("/", "\\")
    return f"{m.group(1).upper()}:\\" + tail


def is_unc(p) -> bool:
    return bool(_UNC.match(str(p)))


def same_file(a, b) -> bool:
    """True when two paths point at the same file, resolving links and case."""
    try:
        return os.path.samefile(str(a), str(b))
    except OSError:
        return Path(os.path.realpath(str(a))) == Path(os.path.realpath(str(b)))


def inside(child, parent) -> bool:
    """True when `child` is `parent` itself or below it, after resolving links.

    Used by every path allow-list in the UI: string prefixes are not enough, because
    `C:\\runs-evil` starts with `C:\\runs`."""
    c = Path(os.path.realpath(str(child)))
    p = Path(os.path.realpath(str(parent)))
    return c == p or p in c.parents


# Windows file attributes that mean "the data is not on this disk": OFFLINE, RECALL_ON_OPEN and
# RECALL_ON_DATA_ACCESS. OneDrive "Files On-Demand" marks online-only files this way. Reading such a file
# downloads it on demand, which is slow and, on a long run touching thousands of files, fails intermittently
# with errors such as "[Errno 22] Invalid argument".
_RECALL_ATTRS = 0x1000 | 0x40000 | 0x400000


def is_online_only(path) -> bool:
    """True when a file's data lives in the cloud (a OneDrive placeholder) rather than on this disk."""
    if os.name != "nt":
        return False
    try:
        return bool(os.stat(str(path)).st_file_attributes & _RECALL_ATTRS)
    except (OSError, AttributeError):
        return False


def online_only(paths, examples: int = 4) -> dict:
    """{'total': n checked, 'count': n online-only, 'examples': [first few paths]} for an iterable of files."""
    total = count = 0
    ex: list = []
    for p in paths:
        total += 1
        if is_online_only(p):
            count += 1
            if len(ex) < examples:
                ex.append(str(p))
    return {"total": total, "count": count, "examples": ex}


def shorten(p, keep: int = 2) -> str:
    """A path with its leading directories dropped, for logs that must not leak locations."""
    parts = Path(str(p)).parts
    return str(Path(*parts[-keep:])) if len(parts) > keep else str(p)


# ---------------------------------------------------------------- where the workflow files live
# Where GenoSuv's non-Python files live: the Nextflow workflow, containers, tools and the profile data the workflow reads.
# 
# A source checkout has them beside the package (`<repo>/workflows`, `<repo>/containers`, `<repo>/tools`).  A wheel install puts the same
# tree under `<prefix>/share/genosuv/` (see `[tool.setuptools.data-files]` in pyproject.toml), laid out the same way, including
# `genosuv/data/pathogens` and `genosuv/data/studies.json`, because the workflow's Groovy libraries read `projectDir/../genosuv/data/...`.
# `repo_root()` returns whichever of those exists, so every caller can keep writing `root / "workflows" / "main.nf"`.
# 
# Order: the GENOSUV_ROOT environment variable, the source checkout, then the install locations.  If none has a workflow, the
# checkout path is returned, and `have_workflow()` says False so callers can refuse in plain words instead of failing inside Nextflow.

import site
import sys
import sysconfig
from functools import lru_cache

PACKAGE = Path(__file__).resolve().parent
MARKER = Path("workflows") / "main.nf"


def _has_workflow(root: Path) -> bool:
    return (root / MARKER).is_file()


def install_roots() -> list:
    """Candidate `share/genosuv` folders of an installed copy, most specific first."""
    bases = []
    for getter in (lambda: sysconfig.get_path("data"), lambda: sys.prefix, lambda: sys.base_prefix, lambda: site.getuserbase()):
        try:
            v = getter()
        except Exception:
            v = None
        if v and v not in bases:
            bases.append(v)
    return [Path(b) / "share" / "genosuv" for b in bases]


@lru_cache(maxsize=1)
def repo_root() -> Path:
    env = os.environ.get("GENOSUV_ROOT")
    if env and _has_workflow(Path(env)):
        return Path(env).resolve()
    checkout = PACKAGE.parent
    if _has_workflow(checkout):
        return checkout
    for r in install_roots():
        if _has_workflow(r):
            return r.resolve()
    return checkout


def have_workflow() -> bool:
    return _has_workflow(repo_root())


def is_checkout() -> bool:
    """True when running from a source tree (the only place a container image can be built from)."""
    return (repo_root() / "pyproject.toml").is_file()


def require_checkout(what: str) -> None:
    """Raise a plain-words error for something that needs the source tree (building the container image, editing the repo)."""
    if not is_checkout():
        raise RuntimeError(f"{what} needs a source checkout of GenoSuv; this is an installed copy (workflow files are under {repo_root()}). "
                           "Clone the repository, or use a prebuilt image.")
