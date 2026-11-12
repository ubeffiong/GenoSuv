"""Small shared primitives: atomic writes and tolerant value parsing.

Four modules wrote JSON atomically with their own copy of the temp-file dance, and two wrote
it non-atomically (`bsapps`, `wslconfig`) - a crash or a power loss mid-write left a truncated
state file, which is how a resumable 20-hour upload loses its place. Six modules had their own
float parser (`assoc._f`, `audit._f`, `epi._f`, `cli._num`, `metadata.parse_num`, ...).
"""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path


def atomic_write(path, data, encoding: str = "utf-8", mode: str = "w") -> Path:
    """Write a file so readers never see a partial one.

    The temp file is created in the destination's own directory (os.replace is only atomic
    within a filesystem) and flushed to disk before the rename."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    binary = "b" in mode
    fd, tmp = tempfile.mkstemp(dir=str(path.parent), prefix="." + path.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "wb" if binary else "w", **({} if binary else {"encoding": encoding, "newline": ""})) as fh:
            fh.write(data)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp, path)
        return path
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise


def atomic_write_json(path, obj, indent: int = 1) -> Path:
    return atomic_write(path, json.dumps(obj, indent=indent, default=str), encoding="utf-8")


def read_json(path, default=None):
    """Parse a JSON file, returning `default` when it is missing or unreadable."""
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return default


def num(v, default=None):
    """Tolerant float parse: '', None, 'NA' and unparseable text give `default`."""
    if v is None:
        return default
    if isinstance(v, (int, float)) and not isinstance(v, bool):
        return float(v)
    s = str(v).replace("\xa0", "").replace(",", "").strip()
    if not s or s.upper() in ("NA", "N/A", "NAN", "NULL", "-", "."):
        return default
    try:
        return float(s)
    except ValueError:
        return default


def as_int(v, default=None):
    f = num(v, None)
    return default if f is None else int(f)


def truthy(v, default: bool = False) -> bool:
    """Parse a flag that may arrive as a string ('true', '1', 'yes', 'on')."""
    if v is None:
        return default
    if isinstance(v, bool):
        return v
    if isinstance(v, (int, float)):
        return v != 0
    s = str(v).strip().lower()
    if s in ("true", "t", "yes", "y", "on", "1"):
        return True
    if s in ("false", "f", "no", "n", "off", "0", "", "none", "null"):
        return False
    return default
