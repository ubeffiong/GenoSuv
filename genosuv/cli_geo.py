"""check-places: match the state, LGA and ward names of a sample sheet to the SORMAS lists (Nigerian rows only; other countries are ignored)."""
from __future__ import annotations

import csv
import sys


def cmd_check_places(a):
    from . import geoval, metadata
    try:
        recs, _w, _i = metadata.load_flexible(a.sheet, None)
    except (ValueError, OSError) as e:
        print(f"check-places: {e}", file=sys.stderr)
        return 2
    for r in recs:                                         # loading already normalised the names: put the sheet's own spelling back, then report
        for f in geoval.FIELDS:
            if f + "_given" in r:
                r[f] = r.pop(f + "_given")
        r.pop("geo_checked", None)
    recs, findings, notes = geoval.apply(recs)
    n = sum(1 for r in recs if r.get("geo_checked") == "yes")
    print(f"{n} of {len(recs)} rows are Nigerian and were checked (80 percent fuzzy match to the SORMAS state, LGA and ward names).")
    for t in notes:
        print(" -", t)
    if not notes:
        print("Every checked place name matches a SORMAS name.")
    if a.out:
        with open(a.out, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter=chr(9), lineterminator=chr(10))
            w.writerow(["field", "given", "status", "suggestion", "score_percent", "n_rows", "rows"])
            for g in findings:
                w.writerow([g["field"], g["given"], g["status"], g["suggestion"] or "", g["score"] if g["score"] is not None else "", g["n_rows"], ";".join(g["rows"][:50])])
        print(f"written {a.out}")
    return 0


def register(sp):
    s = sp.add_parser("check-places", help="check the state, LGA and ward names of a sample sheet against the SORMAS lists (Nigerian rows only; blank is allowed; never stops a run)")
    s.add_argument("sheet", help="the metadata or sample sheet (xlsx, csv or tsv)")
    s.add_argument("--out", help="write the findings as a TSV (field, given, status, suggestion, score)")
    s.set_defaults(f=cmd_check_places)
