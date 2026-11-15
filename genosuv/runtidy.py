"""Finding runs that repeat an earlier run: the same settings started again (a double click, or a re-check of the same files).

Only suggestions are made here. Nothing is deleted: the page shows the list and the user decides, run by run. A run that is still running is never listed,
and the newest run of every group is always kept. Names, states and times only: no file is read.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from . import wizard

VOLATILE = {"run_name", "_P", "_user_defaults", "fresh", "resume"}      # parts of a saved setup that differ between two starts of the same thing


def setup_key(cfg: dict) -> str:
    keep = {k: v for k, v in (cfg or {}).items() if k not in VOLATILE}
    return hashlib.sha1(json.dumps(keep, sort_keys=True, default=str).encode("utf-8")).hexdigest()[:16]


def _nonempty(d: Path) -> bool:
    try:
        return d.is_dir() and any(True for _ in d.iterdir())
    except OSError:
        return False


def _when(d: Path) -> int:
    ts = []
    for p in (d / "run_state.json", d):
        try:
            ts.append(int(p.stat().st_mtime))
        except OSError:
            pass
    return max(ts, default=0)


def duplicates(runs_dir, running: set | None = None) -> dict:
    """{'groups': [{'keep': {...}, 'extras': [{name, when, state, kind, mode, has_results, has_reads}]}], 'extras': n}.
    Runs with no saved setup, or that are running, are left out. Within a group the newest run is kept and the older ones are the extras."""
    base = Path(runs_dir)
    running = running or set()
    groups: dict = {}
    for d in sorted(p for p in base.iterdir() if p.is_dir() and not p.name.startswith(".")):
        if d.name in running:
            continue
        st = wizard.read_state(d) or {}
        cfg = st.get("cfg")
        if not cfg or st.get("state") in ("running", "created"):          # a run that was only set up (never started) repeats nothing
            continue
        row = {"name": d.name, "when": _when(d), "state": st.get("state") or "-", "kind": cfg.get("kind") or "", "mode": cfg.get("mode") or "",
               "has_results": _nonempty(d / "results"), "has_reads": _nonempty(d / "fastq") or _nonempty(d / "reads")}
        groups.setdefault(setup_key(cfg), []).append(row)
    out = []
    for rows in groups.values():
        if len(rows) < 2:
            continue
        rows.sort(key=lambda r: (r["state"] == "done", r["when"], r["name"]), reverse=True)     # keep the newest FINISHED run; with none finished, the newest
        out.append({"keep": rows[0], "extras": rows[1:]})
    out.sort(key=lambda g: g["keep"]["when"], reverse=True)
    return {"groups": out, "extras": sum(len(g["extras"]) for g in out)}
