"""genosuv run-yield: say whether a run gave enough reads, and enough virus, to expect whole genomes."""
from __future__ import annotations

import json


def cmd_run_yield(a):
    from . import runyield
    out = runyield.run(a.results, a.min_reads, a.min_mapped_fraction, write=not a.no_write)
    if a.json:
        print(json.dumps(out, indent=1))
    else:
        print(out.get("message") or "\n".join(out["sentences"]))
    return 0 if out.get("status") == "ok" and out.get("verdict") == "ok" else (2 if out.get("status") == "ok" else 1)


def register(sp):
    from . import runyield
    s = sp.add_parser("run-yield", help="say whether a finished run gave enough reads, and enough virus, to expect whole genomes (reads the mapping statistics)")
    s.add_argument("results", help="the run's results folder (it holds 11_summary/mapstats_all.tsv)")
    s.add_argument("--min-reads", type=int, default=runyield.MIN_READS, help="reads per sample below which a whole genome is unlikely (a default rule of thumb)")
    s.add_argument("--min-mapped-fraction", type=float, default=runyield.MIN_MAPPED_FRACTION,
                   help="share of reads mapping to the panel below which a sample is called little virus (a default rule of thumb)")
    s.add_argument("--no-write", action="store_true", help="print only; do not write 11_summary/run_yield.json")
    s.add_argument("--json", action="store_true", help="print the full result as JSON")
    s.set_defaults(f=cmd_run_yield)
