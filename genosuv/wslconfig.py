"""Read and change the Windows-side WSL2 limits (%USERPROFILE%\\.wslconfig) from GenoSuv's setup panel.

Why: WSL2 is a virtual machine. Without a cap it can take half of the computer's memory and, if it keeps what it touched, starve Windows programs
(the local demultiplexer ran out of memory because of this). The user decides the limits; GenoSuv only offers sensible ranges.

Safety: only the keys edited here are touched (other keys, sections and comments are kept as they are); the file is backed up before every change
(.wslconfig.bak-genosuv, first change only, plus a dated copy); values are validated against this computer; nothing restarts WSL here.
Limits take effect only after `wsl --shutdown`, which would stop a running analysis, so `shutdown` refuses while any job is running.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import time
from . import util
from pathlib import Path

IS_WIN = os.name == "nt"
RECLAIM = ["disabled", "gradual", "dropcache"]
# key -> (section, kind)
KEYS = {"memory": ("wsl2", "size"), "processors": ("wsl2", "int"), "swap": ("wsl2", "size"), "autoMemoryReclaim": ("experimental", "choice")}


def path() -> Path:
    return Path(os.environ.get("GENOSUV_WSLCONFIG") or (Path.home() / ".wslconfig"))


def _parse_size_gb(v: str) -> float | None:
    m = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*(GB|G|MB|M|TB|T)?\s*", v or "", re.I)
    if not m:
        return None
    n, u = float(m.group(1)), (m.group(2) or "G").upper()
    return {"TB": n * 1024, "T": n * 1024, "GB": n, "G": n, "MB": n / 1024, "M": n / 1024, "B": n / 2**30}[u]


def read(p: Path | None = None) -> dict:
    """{key: value-as-written} for the keys GenoSuv manages, plus the raw text."""
    p = p or path()
    text = p.read_text(encoding="utf-8", errors="replace") if p.exists() else ""
    sec, vals = "", {}
    for line in text.splitlines():
        t = line.strip()
        if t.startswith("[") and t.endswith("]"):
            sec = t[1:-1].strip().lower()
        elif "=" in t and not t.startswith(("#", ";")):
            k, v = (x.strip() for x in t.split("=", 1))
            for name, (s, _) in KEYS.items():
                if k.lower() == name.lower() and sec == s:
                    vals[name] = v
    return {"values": vals, "text": text, "exists": p.exists(), "path": str(p)}


def limits() -> dict:
    from . import envinfo
    r = envinfo.resources()
    ram = r.get("ram_gb") or 8
    return {"ram_gb": ram, "cpus": r["cpus"], "mem_min": 2, "mem_max": max(2, int(ram - 3)), "swap_max": 32}


def validate(new: dict, lim: dict | None = None) -> dict:
    """Return the cleaned values ({key: 'text'}), or raise ValueError in plain words."""
    lim = lim or limits()
    out = {}
    for k, v in (new or {}).items():
        if k not in KEYS:
            raise ValueError(f"unknown setting '{k}'")
        v = str(v).strip()
        if v == "":
            out[k] = None                      # blank = remove the line (WSL default)
            continue
        kind = KEYS[k][1]
        if kind == "size":
            gb = _parse_size_gb(v)
            if gb is None:
                raise ValueError(f"{k}: write a size such as 8GB")
            lo, hi = (lim["mem_min"], lim["mem_max"]) if k == "memory" else (0, lim["swap_max"])
            if not lo <= gb <= hi:
                raise ValueError(f"{k}: choose between {lo} GB and {hi} GB on this computer ({lim['ram_gb']} GB RAM, so Windows keeps at least 3 GB)"
                                 if k == "memory" else f"{k}: choose between 0 and {hi} GB")
            out[k] = f"{int(gb) if gb == int(gb) else gb}GB"
        elif kind == "int":
            if not v.isdigit() or not 1 <= int(v) <= lim["cpus"]:
                raise ValueError(f"{k}: a whole number from 1 to {lim['cpus']}")
            out[k] = str(int(v))
        else:
            if v.lower() not in RECLAIM:
                raise ValueError(f"{k}: one of {', '.join(RECLAIM)}")
            out[k] = v.lower()
    return out


def apply(text: str, changes: dict) -> str:
    """Set/remove only the given keys, keeping everything else (comments, other keys, order)."""
    lines = text.splitlines()
    for key, val in changes.items():
        sec = KEYS[key][0]
        cur, found, sec_start, sec_end = "", False, None, None
        for i, line in enumerate(lines):
            t = line.strip()
            if t.startswith("[") and t.endswith("]"):
                if cur == sec and sec_end is None:
                    sec_end = i
                cur = t[1:-1].strip().lower()
                if cur == sec:
                    sec_start = i
            elif cur == sec and "=" in t and not t.startswith(("#", ";")) and t.split("=", 1)[0].strip().lower() == key.lower():
                if val is None:
                    lines[i] = None
                else:
                    lines[i] = f"{key}={val}"
                found = True
        lines = [x for x in lines if x is not None]
        if found or val is None:
            continue
        # recompute the section end on the cleaned list
        cur, sec_start, sec_end = "", None, None
        for i, line in enumerate(lines):
            t = line.strip()
            if t.startswith("[") and t.endswith("]"):
                if cur == sec and sec_end is None:
                    sec_end = i
                cur = t[1:-1].strip().lower()
                if cur == sec and sec_start is None:
                    sec_start = i
        if sec_start is None:
            lines += ["", f"[{sec}]", f"{key}={val}"]
        else:
            at = sec_end if sec_end is not None else len(lines)
            while at > sec_start + 1 and not lines[at - 1].strip():
                at -= 1
            lines.insert(at, f"{key}={val}")
    return "\n".join(lines).rstrip("\n") + "\n"


def write(new: dict, p: Path | None = None) -> dict:
    p = p or path()
    changes = validate(new)
    old = p.read_text(encoding="utf-8", errors="replace") if p.exists() else ""
    text = apply(old, changes)
    if text == (old if old.endswith("\n") or not old else old + "\n"):
        return {"changed": False, **read(p)}
    if p.exists():
        first = p.with_name(p.name + ".bak-genosuv")
        if not first.exists():
            shutil.copy2(p, first)
        shutil.copy2(p, p.with_name(f"{p.name}.{time.strftime('%Y%m%d-%H%M%S')}.bak"))
    util.atomic_write(p, text)   # a truncated .wslconfig stops WSL from starting
    return {"changed": True, "needs_shutdown": True, **read(p)}


def busy_in_wsl() -> str:
    """What is running inside WSL right now (any GenoSuv server, any program): '' when it is idle. Unknown counts as busy."""
    if not IS_WIN:
        return ""
    try:
        r = subprocess.run(["wsl", "-e", "bash", "-c",
                            "n=$(pgrep -fc 'nextflow|java|bcl|fastp|minimap2|iqtree|spades|kraken|mafft' 2>/dev/null); "
                            "d=$(docker ps -q 2>/dev/null | wc -l); echo \"$n $d\""],
                           capture_output=True, text=True, timeout=30)
        n, d = (int(x) for x in r.stdout.split()[:2])
    except Exception:
        return "could not check what is running inside WSL"
    if n > 1 or d:                                    # pgrep counts its own bash once
        return f"{max(n - 1, 0)} analysis process(es) and {d} container(s) are running inside WSL"
    return ""


def shutdown(jobs_running: bool, busy=busy_in_wsl) -> dict:
    """`wsl --shutdown`: applies the limits, but stops everything running in WSL (including Docker's engine in it)."""
    if jobs_running:
        raise ValueError("a run is in progress: restarting WSL would stop it. Wait for it to finish (or cancel it), then try again.")
    if not IS_WIN:
        raise ValueError("this is only for Windows with WSL2")
    b = busy()
    if b:
        raise ValueError(f"not restarting WSL: {b}. Restarting would stop them. Wait until they finish, then try again.")
    r = subprocess.run(["wsl", "--shutdown"], capture_output=True, text=True, timeout=120)
    if r.returncode:
        raise ValueError("WSL did not shut down: " + (r.stdout + r.stderr).replace("\x00", "").strip()[:300])
    return {"ok": True}


def status() -> dict:
    s = read()
    lim = limits()
    return {"applicable": IS_WIN, "limits": lim, "reclaim_choices": RECLAIM, **s,
            "advice": f"Suggested: memory {max(lim['mem_min'], min(8, lim['mem_max']))}GB (assemblers slow down badly below that), swap 4GB, "
                      "autoMemoryReclaim=gradual (gives idle memory back to Windows)."}
