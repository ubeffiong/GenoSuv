"""Windows/WSL path translation, in one place.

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
_DRIVE = re.compile(r"^([A-Za-z]):[\\/]?(.*)$")
_UNC = re.compile(r"^[\\/]{2}([^\\/]+)[\\/]+([^\\/]+)[\\/]?(.*)$")
_WSL_MNT = re.compile(r"^/mnt/([a-z])(/.*)?$", re.I)


def to_wsl(p, strict: bool = False) -> str | None:
    """Windows path -> the path WSL sees, or None when WSL cannot see it.

    A UNC share (\\\\server\\share\\dir) is NOT reachable as /mnt/... : WSL needs it mounted
    first. Returning None says so; `strict=True` raises instead, for callers that are about to
    hand the path to a command and must not guess."""
    s = str(p)
    if not IS_WIN:
        return s
    m = _DRIVE.match(s)
    if m:
        tail = m.group(2).replace("\\", "/")
        return f"/mnt/{m.group(1).lower()}/" + tail if tail else f"/mnt/{m.group(1).lower()}"
    if _UNC.match(s):
        if strict:
            raise ValueError(
                f"{s} is a network share. WSL cannot reach it as a /mnt path: map it to a drive "
                "letter in Windows, or copy the data to a local disk, then try again.")
        return None
    if s.startswith("/"):                       # already a POSIX path
        return s.replace("\\", "/")
    if strict:
        raise ValueError(f"cannot translate {s} to a WSL path")
    return None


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


def shorten(p, keep: int = 2) -> str:
    """A path with its leading directories dropped, for logs that must not leak locations."""
    parts = Path(str(p)).parts
    return str(Path(*parts[-keep:])) if len(parts) > keep else str(p)
