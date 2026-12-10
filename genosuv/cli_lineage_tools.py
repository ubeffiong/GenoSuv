"""`genosuv lineage-merge`: Pangolin (and, once documented, CLASV) output into the calls table the sample table reads."""
from __future__ import annotations

import sys
from pathlib import Path

_HEADER = "seqName\tclade\tqc.overallStatus\tsource\n"


def cmd_lineage_merge(a):
    from . import lineage_tools as L, metadata
    if getattr(a, "clasv", None):
        print("error: " + L.CLASV_DOCS, file=sys.stderr)
        return 2
    if not a.pangolin:
        print("error: give --pangolin lineage_report.csv", file=sys.stderr)
        return 2
    p = Path(a.pangolin)
    if not p.is_file() or p.stat().st_size == 0:
        Path(a.out).write_text("seqName\tclade\tqc.overallStatus\tsource\n", encoding="utf-8")
        print("no Pangolin report to merge; wrote a header-only table")
        return 0
    try:
        rows = L.pangolin_calls(L.read_pangolin(p))
    except ValueError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    base = metadata.read_rows(a.base) if a.base and Path(a.base).is_file() and Path(a.base).stat().st_size else []
    merged = L.merge_calls(rows, base)
    if merged:
        metadata.write_tsv(merged, a.out)
    else:
        Path(a.out).write_text(_HEADER, encoding="utf-8")
    print(f"{len(merged)} lineage calls ({len(rows)} from Pangolin, {len(base)} from the base table)")
    return 0


def register(sp):
    s = sp.add_parser("lineage-merge", help="Pangolin lineage report (optionally over a Nextclade calls table) into the calls table the sample table reads")
    s.add_argument("--pangolin", help="Pangolin lineage_report.csv")
    s.add_argument("--clasv", help="CLASV predictions (refused: its output format is not documented)")
    s.add_argument("--base", help="Nextclade calls table; its calls win, Pangolin fills the sequences it did not call")
    s.add_argument("--out", required=True)
    s.set_defaults(f=cmd_lineage_merge)
