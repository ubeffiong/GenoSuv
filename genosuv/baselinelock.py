"""A frozen baseline: the substitutions known before a date, written down once so later samples cannot move it.

The 'new since the baseline' panel used to recompute its baseline from the settings on every build. A sample dated inside the
window and added later (a late upload, a corrected date) then changed the baseline without a trace, and a variant could stop being
"new" or become "new" because the comparison set moved. This keeps the locked set in `results/provenance/baseline.json`.

What the lock holds: the window, the set of substitution keys seen up to the end of the window, the number of genomes in the window,
a hash of the sample ids in the window (hashes only: no id is written), and a hash of the whole record. Nothing is stored that names a
person or a sample. `check()` says whether the file was altered; the panel says whether the data now would give a different baseline.

What it cannot do: it cannot tell that a substitution is new to the virus, only new to this data set after the lock.
"""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

SCHEMA = 1
REL = Path("provenance") / "baseline.json"


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def ids_hash(sample_ids) -> str:
    return _sha("\n".join(sorted(map(str, sample_ids))))


def _body_hash(rec: dict) -> str:
    return _sha(json.dumps({k: v for k, v in rec.items() if k != "sha256"}, sort_keys=True, separators=(",", ":")))


def make(start: str, end: str, known, n_baseline: int, sample_ids, replaces: str = "", now: datetime | None = None) -> dict:
    rec = {"schema": SCHEMA, "window": {"start": start, "end": end}, "known": sorted(set(known)), "n_baseline": int(n_baseline),
           "baseline_ids_sha256": ids_hash(sample_ids), "locked_at": (now or datetime.now(timezone.utc)).isoformat(timespec="seconds")}
    if replaces:
        rec["replaces_sha256"] = replaces
    rec["sha256"] = _body_hash(rec)
    return rec


def path_for(results_dir) -> Path:
    return Path(results_dir) / REL


def read(results_dir) -> dict | None:
    """The lock record, or None when there is none or it cannot be read (an unreadable lock is never silently used)."""
    p = path_for(results_dir)
    if not p.is_file():
        return None
    try:
        rec = json.loads(p.read_text(encoding="utf-8"))
    except ValueError:
        return None
    return rec if isinstance(rec, dict) and rec.get("schema") == SCHEMA else None


def check(rec: dict) -> bool:
    """True when the record's own hash matches its content (an edited lock fails)."""
    return bool(rec) and rec.get("sha256") == _body_hash(rec)


def write(results_dir, rec: dict, force: bool = False) -> Path:
    """Write the lock. An existing lock is never replaced without `force`, and the replaced hash is kept in the new record."""
    p = path_for(results_dir)
    if p.exists() and not force:
        raise FileExistsError(f"{p} already exists: a baseline lock is not replaced without --force (the new record keeps the old hash)")
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec, indent=1, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
    return p
