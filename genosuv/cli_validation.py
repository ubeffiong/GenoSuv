"""`genosuv validation`: how far each analysis, and each pathogen profile, has been checked.

    genosuv validation              the analysis ledger and the per-profile tiers, as text
    genosuv validation --json       the same as JSON
    genosuv validation --check      verify the ledger (statuses, evidence files, sources); exit 3 when it is inconsistent

Reads genosuv/data/validation_ledger.json and validation_records.json. Nothing here runs a pipeline or touches run data.
"""
from __future__ import annotations

import json

from . import pathogens, validation as V


def build() -> dict:
    prof = {t: [] for t in V.TIERS}
    for pid in pathogens.ids():
        prof[pathogens.load(pid).validation["tier"]].append(pid)
    return {"analyses": [dict(r) for r in V.ledger()], "profiles": prof, "problems": V.ledger_problems()}


def render(d: dict) -> str:
    lines = ["Analyses (how far each has been checked):"]
    for r in d["analyses"]:
        lines.append(f"  [{r['status']}] {r['title']}")
        lines.append(f"      evidence: {r['evidence']}  ({r['date']})" + (f"  {r['note']}" if r.get("note") else ""))
    lines.append("\nPathogen profiles on real reads (genosuv/data/validation_records.json):")
    for t in V.TIERS:
        if d["profiles"][t]:
            lines.append(f"  {V.LABELS[t]} ({len(d['profiles'][t])}): " + ", ".join(sorted(d["profiles"][t])))
    if d["problems"]:
        lines.append("\nProblems with the ledger:")
        lines += [f"  - {p}" for p in d["problems"]]
    return "\n".join(lines)


def cmd_validation(a):
    d = build()
    if a.check:
        for p in d["problems"]:
            print(p)
        print("the validation ledger is consistent" if not d["problems"] else f"{len(d['problems'])} problem(s)")
        return 3 if d["problems"] else 0
    print(json.dumps(d, indent=2) if a.json else render(d))
    return 3 if d["problems"] else 0


def register(sp):
    s = sp.add_parser("validation", help="how far each analysis and each pathogen profile has been checked (simulated only, real reads, not checked)")
    s.add_argument("--json", action="store_true", help="print the result as JSON")
    s.add_argument("--check", action="store_true", help="verify the ledger: statuses, evidence files, sources (exit 3 when inconsistent)")
    s.set_defaults(f=cmd_validation)
