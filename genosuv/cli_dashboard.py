"""`genosuv dashboard RESULTS --out FILE --kind lineage|assays|all`: the analytical dashboard as one self-contained HTML file."""
from __future__ import annotations

import json


def cmd_dashboard(a):
    from . import dashboard
    extra = {"runs_root": a.runs_root} if getattr(a, "runs_root", None) else {}
    s = dashboard.write(a.results, a.out, kind=a.kind, run_dir=a.run_dir, k=a.k, geo_level=a.geo_level, show_ids=True if a.show_ids else None, **extra)
    if a.show_ids and not a.json:
        # The page is public-safe by policy: it carries pooled, anonymous rows only, whatever this flag says.
        print("note: --show-ids is not applied. The dashboard always uses anonymous labels; the key is written beside it as dashboard_id_map.tsv.")
    if a.json:
        print(json.dumps(s, indent=1))
    else:
        done = ", ".join(f"{n} {k}" for k, n in sorted(s["panels"].items()))
        print(f"wrote {s['html']} ({s['bytes'] // 1024} KB; packs: {', '.join(s['packs'])}; panels: {done})")
        print(f"restricted key (keep it in the lab, do not share with the dashboard): {s['id_map']}")
    return 0


def register(sp):
    s = sp.add_parser("dashboard", help="analytical dashboard for a results folder: one self-contained HTML file (no network)")
    s.add_argument("results", help="the run's results folder")
    s.add_argument("--out", help="output HTML (default: <results>/dashboard.html)")
    s.add_argument("--kind", default="lineage", help="lineage | assays | all (comma list allowed); default lineage")
    s.add_argument("--run-dir", help="run folder holding params_used.json (default: the parent of the results folder)")
    s.add_argument("--k", type=int, help="smallest group shown (default: the run's k_anonymity, else 5)")
    s.add_argument("--geo-level", choices=["state", "lga"], help="place detail (default: the run's geo_level)")
    s.add_argument("--show-ids", action="store_true", help="label sample rows with sample IDs instead of S001, S002... (the file is then not safe to share)")
    s.add_argument("--runs-root", dest="runs_root", default=None, help="folder holding several run folders: the internal operations page then compares them (history, where runs stop, step time, settings drift). Reads other runs, so it is off unless given; runs are labelled by order, never by folder name.")
    s.add_argument("--json", action="store_true")
    s.set_defaults(f=cmd_dashboard)
