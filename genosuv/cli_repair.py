"""genosuv repair: check input files and write corrected copies for the lossless problems; report the rest."""
from __future__ import annotations

import json


def cmd_repair(a):
    from . import repair
    worst = 0
    for f in a.files:
        r = repair.repair_file(f, outdir=a.out, kind=a.kind, required=tuple(a.require or ()), write=not a.check)
        if a.json:
            print(json.dumps(r.as_dict(), indent=1))
        else:
            state = "OK, nothing to fix" if not r.fixes and not r.problems else ("CAN NOT BE REPAIRED" if r.problems else "REPAIRED" if r.repaired else "NEEDS REPAIR (--check)")
            print(f"{r.path}: {state}")
            for x in r.fixes:
                print(f"  fixed: {x}")
            for x in r.problems:
                print(f"  problem: {x}")
            if r.repaired:
                print(f"  corrected copy: {r.repaired} (the original is unchanged)")
        worst = max(worst, 2 if r.problems else (1 if r.fixes and a.check else 0))
    return worst


def register(sp):
    s = sp.add_parser("repair", help="check input files (FASTA, JSON, CSV/TSV) and write a corrected copy for lossless problems such as line endings, a BOM, blank lines or an old encoding; ambiguous problems are reported, never guessed")
    s.add_argument("files", nargs="+", help="the files to check")
    s.add_argument("--out", help="folder for the corrected copies (default: a _repaired folder beside each file)")
    s.add_argument("--kind", choices=["fasta", "json", "table"], help="force the file type (default: from the extension)")
    s.add_argument("--require", action="append", help="a column name that a table must have (repeatable)")
    s.add_argument("--check", action="store_true", help="report only; write nothing (exit 1 if a repair is needed, 2 if a file can not be repaired)")
    s.add_argument("--json", action="store_true", help="print the result as JSON")
    s.set_defaults(f=cmd_repair)
