"""`genosuv repro`: record what a run was made with, check it has not drifted, write the Python lock file.

    genosuv repro record RUN [--versions] [--input role=path ...]   writes RUN/results/provenance/repro.json (and pipeline_info/VERSIONS.txt if absent)
    genosuv repro check  RUN                                        recompute and list what changed since it was recorded
    genosuv repro lock   [--out requirements.lock]                  exact Python versions of this install

Exit codes: 0 ok / no drift, 3 drift found or nothing recorded, 2 a wrong option. Output holds hashes and versions only.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

from . import repro


def _paths(run):
    run = Path(run)
    return run, (run / "results" if (run / "results").is_dir() else run)


def _inputs(pairs):
    out = {}
    for p in pairs or []:
        if "=" not in p:
            raise ValueError(f"--input wants role=path, not '{p}'")
        role, path = p.split("=", 1)
        out[role.strip()] = path.strip()
    return out


def cmd_repro(a):
    if a.sub == "lock":
        text = repro.lock_text()
        Path(a.out).write_text(text, encoding="utf-8", newline="\n")
        print(f"wrote {a.out} ({len(text.splitlines()) - 3} pinned packages)")
        return 0
    run, results = _paths(a.run)
    if not results.is_dir():
        print(f"no such run folder: {a.run}", file=sys.stderr)
        return 2
    try:
        ins = _inputs(getattr(a, "input", None))
    except ValueError as e:
        print(str(e), file=sys.stderr)
        return 2
    if a.sub == "record":
        tools = None
        if a.versions:
            from . import verify
            tools = repro.versions_from_probe(verify.probe())
            if repro.record_versions_file(results, tools):
                print("wrote pipeline_info/VERSIONS.txt (the dashboard methods footer shows it)")
        b = repro.collect(results, run, tools, ins)
        print("wrote", repro.write(results, b))
        for n in b["notes"]:
            print("  note:", n)
        return 0
    p = results / "provenance" / "repro.json"
    if not p.is_file():
        print("nothing recorded yet: genosuv repro record RUN", file=sys.stderr)
        return 3
    rec = json.loads(p.read_text(encoding="utf-8"))
    d = repro.drift(rec, repro.collect(results, run, None, ins))
    if not d:
        print("no drift: settings, tools, images, lock and given inputs match the record")
        return 0
    for x in d:
        print(f"  changed {x['component']}: recorded {x['recorded']!s:.16} now {x['current']!s:.16}")
    return 3


def register(sp):
    s = sp.add_parser("repro", help="record what a run was made with, check for drift, write the Python lock file")
    h = s.add_subparsers(dest="sub", required=True)
    for nm in ("record", "check"):
        x = h.add_parser(nm, help="write results/provenance/repro.json for a run" if nm == "record" else "recompute and list what changed since it was recorded")
        x.add_argument("run", help="the run folder (holds results/)")
        x.add_argument("--input", action="append", help="role=path of an input to hash (hash only; no name or value is recorded)")
        if nm == "record":
            x.add_argument("--versions", action="store_true", help="read each tool's version from the tools environment (starts the tools)")
    x = h.add_parser("lock", help="write the exact Python versions of this install to a lock file")
    x.add_argument("--out", default="requirements.lock", help="the lock file to write")
    s.set_defaults(f=cmd_repro)
