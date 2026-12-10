"""`genosuv model-check`: simulate-and-recover validation of the case-count Rt model (see genosuv/modelcheck.py).

Runs the harness on simulated epidemics with planted truth and prints bias and interval coverage for the baseline and for the
sensitivity scenarios (wrong generation time, few cases, under-ascertainment, reporting delay). With --write the result replaces the
rt_cori entry of genosuv/data/model_validation.json (status validated_on_simulation, or failed when the criteria are not met).
Exit status is 1 when the gated baseline fails. The R transmission-tree tools are not run by this command.
"""
from __future__ import annotations

import json

from . import modelcheck as M


def _fmt(v, nd=3):
    return "-" if v is None else (f"{v:.{nd}f}" if isinstance(v, float) else str(v))


def _run(a):
    if a.show:
        rec = M.load_record(a.record)
        for name, ent in rec["models"].items():
            print(f"{name}: {ent.get('status')} | {M.label(name, rec)}")
        return 0
    res = M.run_checks(a.reps, a.sens_reps, a.seed, a.draws)
    if a.json:
        print(json.dumps(res, indent=1))
    else:
        print(f"{'scenario':28s} {'reps':>5s} {'trials':>6s} {'coverage':>9s} {'bias':>7s} {'width':>7s}  note")
        for k, v in res.items():
            note = ("PASS" if v["passed"] else "FAIL: " + "; ".join(v["why_failed"])) if v["gated"] else "reported, not gated"
            print(f"{k:28s} {v['replicates']:5d} {v['trials']:6d} {_fmt(v['coverage']):>9s} {_fmt(v['mean_relative_bias']):>7s} "
                  f"{_fmt(v['mean_interval_width']):>7s}  {note}")
    base = res.get("baseline")
    if base is None:
        print("baseline not run: nothing to record")
        return 0
    if a.write:
        entry = M.build_rt_entry(res, a.reps, a.seed)
        M.write_record(entry, a.record)
        print(f"recorded rt_cori as {entry['status']} in {a.record or M.RECORD_PATH}")
    print("Validated on simulation is not validated on real data. The transmission-tree tools (outbreaker2, TransPhylo) were not run.")
    return 0 if base["passed"] else 1


def register(sp):
    s = sp.add_parser("model-check", help="simulate-and-recover check of the Rt model (planted truth); --write updates the validation record")
    s.set_defaults(f=_run)
    s.add_argument("--reps", type=int, default=300, help="replicates for the gated baseline (default 300)")
    s.add_argument("--sens-reps", dest="sens_reps", type=int, default=None, help="replicates per sensitivity scenario (default reps/3, at least 50)")
    s.add_argument("--seed", type=int, default=1000)
    s.add_argument("--draws", type=int, default=2000, help="posterior draws per window")
    s.add_argument("--write", action="store_true", help="rewrite the rt_cori entry of the validation record")
    s.add_argument("--record", default=None, help="record path (default genosuv/data/model_validation.json)")
    s.add_argument("--json", action="store_true")
    s.add_argument("--show", action="store_true", help="print the recorded status of each model and exit")
    return sp
