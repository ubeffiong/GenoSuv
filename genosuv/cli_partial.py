"""genosuv partial-genome: per-sample partial coverage and a low-depth sensitivity table (reads the mapping statistics)."""
from __future__ import annotations

import json


def cmd_partial_genome(a):
    from . import partial
    try:
        out = partial.run(a.results, write=not a.no_write)
    except partial.PartialError as e:
        print(f"partial-genome: {e}")
        return 1
    print(json.dumps(out, indent=1) if a.json else "\n".join(out["sentences"] + [f"Note: {x}" for x in out["notes"]]))
    return 0


def register(sp):
    s = sp.add_parser("partial-genome", help="report how much of each segment is covered per sample, and how many samples would reach a share at lower depth (reads, never changes, the QC gate)")
    s.add_argument("results", help="the run's results folder (it holds 11_summary/mapstats_all.tsv)")
    s.add_argument("--no-write", action="store_true", help="print only; do not write 11_summary/partial_genome.tsv and partial_genome_sensitivity.json")
    s.add_argument("--json", action="store_true", help="print the full result as JSON")
    s.set_defaults(f=cmd_partial_genome)
