"""`genosuv baseline-lock RUN`: freeze the baseline for the 'new since the baseline' panel.

    genosuv baseline-lock RUN [--window 2021-01:2022-12] [--force]     write RUN/results/provenance/baseline.json
    genosuv baseline-lock RUN --check                                  say whether the lock is intact and whether the data still match it

The window comes from --window or the `baseline_window` setting. An existing lock is not replaced without --force.
Exit codes: 0 ok, 2 a wrong option or nothing to lock, 3 the lock is altered or the data no longer match it.
"""
from __future__ import annotations

import sys
from pathlib import Path

from . import baselinelock as BL


def _setup(run):
    from .dashboard import common as C
    from .dashboard import lineage as LIN
    run = Path(run)
    res = run / "results" if (run / "results").is_dir() else run
    R = C.Results(res, run if res != run else None)
    return res, R, LIN, LIN._S(R)


def cmd_baseline(a):
    res, R, LIN, S = _setup(a.run)
    if a.check:
        lock = BL.read(res)
        if lock is None:
            print("no baseline lock: run genosuv baseline-lock RUN", file=sys.stderr)
            return 2
        if not BL.check(lock):
            print("the lock file has been altered: its hash does not match its content")
            return 3
        cur = LIN.baseline_sets(S, lock["window"]["start"], lock["window"]["end"])
        same = BL.ids_hash(cur["in_ids"]) == lock["baseline_ids_sha256"]
        print(f"lock intact (window {lock['window']['start']} to {lock['window']['end']}, {lock['n_baseline']} genomes, record {lock['sha256'][:10]}); "
              + ("the genomes dated inside the window are the ones that were locked" if same
                 else f"the genomes dated inside the window have changed since the lock ({cur['n_in']} now): the locked set is still what the panel uses"))
        return 0 if same else 3
    parts = LIN._window_parts(a.window or str(R.params.get("baseline_window") or ""))
    if not parts:
        print("give the baseline as two months, e.g. --window 2021-01:2022-12 (or set baseline_window)", file=sys.stderr)
        return 2
    cur = LIN.baseline_sets(S, *parts)
    if not cur["muts"]:
        print("nothing to lock: the gene-of-interest step has not produced substitutions for this run", file=sys.stderr)
        return 2
    if cur["n_in"] < S.k:
        print(f"the window holds {cur['n_in']} genome(s), fewer than k={S.k}: not locked", file=sys.stderr)
        return 2
    old = BL.read(res)
    rec = BL.make(parts[0], parts[1], cur["inside"] | cur["before"], cur["n_in"], cur["in_ids"], replaces=(old or {}).get("sha256", ""))
    try:
        p = BL.write(res, rec, force=a.force)
    except FileExistsError as e:
        print(str(e), file=sys.stderr)
        return 2
    print(f"locked {rec['window']['start']} to {rec['window']['end']}: {rec['n_baseline']} genomes, {len(rec['known'])} substitutions, record {rec['sha256'][:10]} -> {p}")
    return 0


def register(sp):
    s = sp.add_parser("baseline-lock", help="freeze the baseline of the 'new since the baseline' panel so later samples cannot move it")
    s.add_argument("run", help="the run folder (holds results/)")
    s.add_argument("--window", help="two months, e.g. 2021-01:2022-12 (default: the baseline_window setting)")
    s.add_argument("--force", action="store_true", help="replace an existing lock (the new record keeps the old hash)")
    s.add_argument("--check", action="store_true", help="verify the lock and whether the data still match it")
    s.set_defaults(f=cmd_baseline)
