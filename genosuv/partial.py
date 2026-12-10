"""Per-sample partial-genome report and a low-depth sensitivity table, built from the mapping statistics.

A genome-QC FAIL is one word for very different situations: a sample with 60% of the S segment covered and one with nothing. This reads
11_summary/mapstats_all.tsv (breadth_1X/10X/100X per reference) and, per sample and per segment, reports the share of the best reference
covered at each depth. The sensitivity table then counts how many samples would reach a given share at a given depth. It is a READING of
the data, not a change to any gate: the pipeline's own depth gate stays where it is, and nothing here makes a FAIL into a PASS.

Breadth is measured on the reference, so it is a coverage figure, not a consensus-completeness figure; the two usually agree but not always.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from .core.errors import UserError
from .core.tsv import read_rows

MAP = "11_summary/mapstats_all.tsv"
DEPTHS = (1, 10, 100)          # the depths the mapping step records
SHARES = (0.1, 0.5, 0.7, 0.9)  # shares of a segment covered that are counted (0.7 is the usual genome-QC completeness line)
_COL = re.compile(r"^breadth_(\d+)X_(.+)\|([A-Za-z0-9]+)$")


class PartialError(UserError):
    """Raised with a message that says what is wrong and what to do about it."""


def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if v == v else None   # NaN counts as missing


def _columns(header) -> dict:
    """{(segment, depth): [column names]} for every breadth column in the header."""
    out: dict = {}
    for k in header:
        m = _COL.match(k)
        if m:
            out.setdefault((m.group(3), int(m.group(1))), []).append(k)
    return out


def per_sample(rows: list) -> tuple:
    """(table rows, segments, notes). One row per sample: best breadth per segment and depth, as a fraction of the reference."""
    if not rows:
        raise PartialError("the mapping statistics are empty: run the mapping step first (it writes 11_summary/mapstats_all.tsv)")
    if "sample" not in rows[0]:
        raise PartialError("mapstats_all.tsv has no 'sample' column, so it is not the mapping step's table; re-run the mapping step")
    cols = _columns(rows[0])
    if not cols:
        raise PartialError("mapstats_all.tsv has no breadth_<depth>X_<reference>|<segment> columns; it was written by a version that did not "
                           "record breadth. Re-run the mapping step with the current version")
    segs = sorted({s for s, _ in cols})
    notes, out, bad = [], [], 0
    for r in rows:
        row = {"sample": r.get("sample", ""), "total_reads": _f(r.get("total_reads")), "mapped_reads": _f(r.get("mapped_reads"))}
        for s in segs:
            for d in DEPTHS:
                vals = [_f(r.get(c)) for c in cols.get((s, d), [])]
                vals = [v for v in vals if v is not None]
                if cols.get((s, d)) and not vals:
                    bad += 1
                row[f"{s}_breadth_{d}X"] = round(max(vals), 4) if vals else None
        out.append(row)
    if bad:
        notes.append(f"{bad} breadth value(s) were empty or not numbers and are left blank (not treated as zero)")
    missing = [f"{s} at {d}X" for s in segs for d in DEPTHS if (s, d) not in cols]
    if missing:
        notes.append("no breadth column for: " + ", ".join(missing))
    return out, segs, notes


def sensitivity(table: list, segs: list) -> dict:
    """Counts of samples whose best reference reaches each share of a segment at each depth. Counts only, no sample ids."""
    n = len(table)
    out = {}
    for s in segs:
        for d in DEPTHS:
            key = f"{s}_breadth_{d}X"
            vals = [r[key] for r in table if r.get(key) is not None]
            out[f"{s}_{d}X"] = {"measured": len(vals), "reach": {f"{int(sh * 100)}%": sum(v >= sh for v in vals) for sh in SHARES}}
    both = {}
    if "S" in segs and "L" in segs:
        for d in DEPTHS:
            both[f"{d}X"] = {f"{int(sh * 100)}%": sum((r.get(f"S_breadth_{d}X") or 0) >= sh and (r.get(f"L_breadth_{d}X") or 0) >= sh for r in table)
                             for sh in SHARES}
    return {"n_samples": n, "by_segment_and_depth": out, "both_segments": both}


def sentences(sens: dict, segs: list) -> list:
    n = sens["n_samples"]
    s = [f"{n} samples. Counts below are samples whose best reference has the stated share of a segment covered at the stated depth."]
    for seg in segs:
        for d in DEPTHS:
            blk = sens["by_segment_and_depth"][f"{seg}_{d}X"]
            r = blk["reach"]
            s.append(f"Segment {seg} at {d}x: {r['10%']} sample(s) reach 10%, {r['50%']} reach 50%, {r['70%']} reach 70%, {r['90%']} reach 90% "
                     f"({blk['measured']} measured).")
    s.append("Lowering the depth gate would count more samples as covered but each base would rest on fewer reads, so it raises the error rate of the "
             "consensus. Treat the lower-depth rows as what the data could support at most, not as a result.")
    return s


def run(results_dir, write: bool = True) -> dict:
    res = Path(results_dir)
    f = res / MAP
    if not res.is_dir():
        raise PartialError(f"results folder not found: {res}")
    if not f.is_file():
        raise PartialError(f"{MAP} not found in {res}: run the mapping step first, or point at the run's results folder")
    try:
        rows = read_rows(f)
    except (OSError, UnicodeDecodeError) as e:
        raise PartialError(f"could not read {f}: {e}") from e
    table, segs, notes = per_sample(rows)
    sens = sensitivity(table, segs)
    out = {"status": "ok", "segments": segs, "depths": list(DEPTHS), "sensitivity": sens, "sentences": sentences(sens, segs), "notes": notes,
           "note": "breadth is coverage of the reference, not consensus completeness; no gate was changed"}
    if write:
        d = res / "11_summary"
        d.mkdir(parents=True, exist_ok=True)
        (d / "partial_genome_sensitivity.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
        cols = list(table[0])
        lines = ["\t".join(cols)] + ["\t".join("" if r[c] is None else str(r[c]) for c in cols) for r in table]
        (d / "partial_genome.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out
