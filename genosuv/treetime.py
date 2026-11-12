"""Read TreeTime's output files into tables, and set them beside the in-house clock signal.

The pipeline could run TreeTime, but nothing read its results: the process wrote a directory
that no later stage opened, so a dated analysis either went unreported or was read by hand off
a PDF. This module turns the files TreeTime writes into flat tables and, when a
`clock-signal` result is available, states whether the two are consistent.

File formats (checked against the TreeTime source, treetime/CLI_io.py and treetime/utils.py):

* molecular_clock.txt:  "Root-Tip-Regression:\\n --rate:\\t<r>\\n --r^2:  \\t<r2>\\n"
  (plus "+/- <sd> (one std-dev)" and "--chi^2" when confidence is on). It holds NO root date.
* dates.tsv without --confidence:  "#node\\tdate\\tnumeric date"
  with --confidence:  a comment line ("#Lower and upper bound delineate the 90% max posterior
  region") THEN the header "#node\\tdate\\tnumeric date\\tlower bound\\tupper bound". Nodes whose
  branch was filtered as an outlier are written as "--".

The two methods are not independent (both regress divergence on date). They also do not estimate
the same thing: the in-house regression places the root where the correlation is best and uses
every dated tip, while TreeTime (run with --clock-filter) drops outlier tips and reports a
time-tree. Agreement is a consistency check, not corroboration; disagreement is not necessarily a
rooting problem and needs the tip sets compared before it is read as one.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

_RATE = re.compile(r"--rate\s*:\s*([-+0-9.eE]+)")
_R2 = re.compile(r"--r\^2\s*:\s*([-+0-9.eE]+)")
_RATE_SD = re.compile(r"\+/-\s*([-+0-9.eE]+)\s*\(one std-dev\)")

# internal node names: TreeTime's own ("NODE_0000001") or a support value IQ-TREE left as the
# label ("95.2/100", "100")
_INTERNAL = re.compile(r"^(node_?\d*|[0-9.eE+/-]+)$", re.I)


def _num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def parse_molecular_clock(path) -> dict:
    """Rate and R^2 from TreeTime's molecular_clock.txt. Missing fields stay missing."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    rate, r2, sd = _RATE.search(text), _R2.search(text), _RATE_SD.search(text)
    out = {"source": str(path),
           "rate_subs_per_site_per_year": _num(rate.group(1)) if rate else None,
           "rate_sd": _num(sd.group(1)) if sd else None,
           "r2": _num(r2.group(1)) if r2 else None}
    out["fields_found"] = sum(1 for k in ("rate_subs_per_site_per_year", "r2") if out[k] is not None)
    if not out["fields_found"]:
        out["note"] = ("no clock fields recognised in this file: TreeTime's output format differs "
                       "between versions; read it by hand rather than assuming there is no clock")
    return out


def parse_dates(path, tips: set | None = None) -> list:
    """TreeTime's dates.tsv -> rows {node, date, numeric_date, is_tip, ci_low, ci_high}.

    `tips`: the tip names (from the alignment) - the reliable way to tell a tip from an internal
    node. Without it a name that looks like a node label or a support value is treated as internal.
    ci_low/ci_high are TreeTime's 90% max-posterior region and exist only when TreeTime was run
    with --confidence; otherwise they are None and the caller must say that no interval exists."""
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        raw = fh.readlines()
    header_i = next((i for i, l in enumerate(raw)
                     if l.startswith("#") and "node" in l.lower() and "date" in l.lower()), None)
    if header_i is None:
        header_i = next((i for i, l in enumerate(raw) if l.strip() and not l.startswith("#")), None)
        if header_i is None:
            return []
        header, body = raw[header_i], raw[header_i + 1:]
    else:
        header, body = raw[header_i].lstrip("#"), raw[header_i + 1:]
    lines = [header] + [l for l in body if l.strip() and not l.startswith("#")]
    rows = []
    for r in csv.DictReader(lines, delimiter="\t"):
        r = {(k or "").strip().lower(): (v or "").strip() for k, v in r.items() if k}
        node = r.get("node") or r.get("name") or ""
        num = _num(r.get("numeric date") or r.get("numeric_date"))
        is_tip = (node in tips) if tips is not None else not _INTERNAL.match(node)
        rows.append({"node": node, "date": r.get("date", ""), "numeric_date": num, "is_tip": int(is_tip),
                     "ci_low": _num(r.get("lower bound")), "ci_high": _num(r.get("upper bound"))})
    return rows


def summarise(outdir, clock: dict | None = None, tips: set | None = None, segment: str = "") -> tuple:
    """(summary_rows, date_rows) from a TreeTime output directory.

    `clock`: the result of `genosuv clock-signal` on the same alignment, for the comparison.
    The reported 'time-tree root' is the earliest dated node, which is TreeTime's root of the
    dated tree; it is NOT the x-intercept the in-house regression reports."""
    outdir = Path(outdir)
    mc = next((p for p in (outdir / "molecular_clock.txt", outdir / "molecular_clock.txt.txt") if p.exists()), None)
    dt = next((p for p in (outdir / "dates.tsv", outdir / "dates.csv") if p.exists()), None)
    seg = {"segment": segment} if segment else {}
    if mc is None and dt is None:
        return ([{**seg, "analysis": "TreeTime", "status": "NO_OUTPUT",
                  "note": "no molecular_clock.txt or dates.tsv in " + str(outdir)
                          + ": TreeTime did not run, or it failed (check FAILED.log)"}], [])
    clk = parse_molecular_clock(mc) if mc else {}
    dates = parse_dates(dt, tips) if dt else []
    dated = [r for r in dates if r["numeric_date"] is not None]
    root = min(dated, key=lambda r: r["numeric_date"], default=None)
    has_ci = bool(root and root["ci_low"] is not None)
    row = {**seg, "analysis": "TreeTime", "status": "PARSED",
           "rate_subs_per_site_per_year": clk.get("rate_subs_per_site_per_year"),
           "rate_sd": clk.get("rate_sd"), "r2": clk.get("r2"),
           "time_tree_root_year": (root or {}).get("numeric_date"),
           "time_tree_root_ci_low": (root or {}).get("ci_low"),
           "time_tree_root_ci_high": (root or {}).get("ci_high"),
           "n_nodes_dated": len(dated), "n_tips_dated": sum(r["is_tip"] for r in dated),
           "n_nodes_filtered": len(dates) - len(dated),
           "ci_note": "" if has_ci else "no confidence interval: TreeTime was not run with --confidence, so "
                                       "the root date is a point estimate and must not be reported as one"}
    agree = _agreement(row, clock)
    for a in (agree,):
        a.update(seg)
    row["reportable"] = {"CHECKED": "yes"}.get(agree["status"], "unchecked" if agree["status"] == "UNCHECKED" else "no")
    return [row, agree], dates


# clock-signal verdicts that mean "this could not be tested", as opposed to "no signal found"
_NOT_TESTABLE = ("INSUFFICIENT_TIPS", "NO_DATE_VARIATION", "NO_VARIATION")


def _agreement(tt: dict, clock: dict | None) -> dict:
    """Set TreeTime beside the in-house root-to-tip regression."""
    if not clock:
        return {"analysis": "agreement", "status": "UNCHECKED",
                "note": "no clock-signal result supplied: the TreeTime estimate has not been "
                        "cross-checked (run `genosuv clock-signal` on the same alignment)"}
    v = clock.get("verdict")
    if v in _NOT_TESTABLE:
        return {"analysis": "agreement", "status": "CLOCK_SIGNAL_NOT_TESTABLE", "clock_signal_verdict": v,
                "note": f"the in-house test could not be run ({clock.get('note') or v}): that is a lack of power, "
                        "not evidence of no signal. TreeTime's estimates are unchecked; treat them as "
                        "exploratory until the dates support a test"}
    if v != "TEMPORAL_SIGNAL":
        return {"analysis": "agreement", "status": "NO_TEMPORAL_SIGNAL", "clock_signal_verdict": v,
                "note": "the root-to-tip regression finds no temporal signal, so TreeTime's rate and root date "
                        "are driven by its model and priors rather than by these sequences: do not report them"}
    own_rate, tt_rate = clock.get("rate_subs_per_site_per_year"), tt.get("rate_subs_per_site_per_year")
    out = {"analysis": "agreement", "clock_signal_verdict": v,
           "clock_signal_rate": own_rate, "treetime_rate": tt_rate,
           "clock_signal_r2": clock.get("r2"), "treetime_r2": tt.get("r2"),
           "clock_signal_tmrca": clock.get("tmrca_year"), "treetime_time_tree_root": tt.get("time_tree_root_year"),
           "clock_signal_n_tips": clock.get("n_tips"), "treetime_n_tips": tt.get("n_tips_dated")}
    notes = []
    if own_rate and tt_rate:
        ratio = tt_rate / own_rate
        out["rate_ratio_treetime_over_regression"] = round(ratio, 3)
        if not (0.5 <= ratio <= 2.0):
            notes.append(f"the two rate estimates differ by more than twofold (ratio {ratio:.2f})")
    own_t, tt_t = clock.get("tmrca_year"), tt.get("time_tree_root_year")
    if own_t and tt_t:
        diff = abs(tt_t - own_t)
        out["root_date_difference_years"] = round(diff, 3)
        if diff > 2.0:
            notes.append(f"the two root dates are {diff:.1f} years apart; they are different quantities (a "
                         "regression x-intercept at the best root over all dated tips, against the root of "
                         "TreeTime's time-tree after outlier tips were filtered), so compare the tip sets "
                         "before reading this as a rooting problem")
    out["status"] = "DISAGREE" if notes else "CHECKED"
    out["note"] = ("; ".join(notes) if notes else
                   "the two estimates are of the same order; they are not independent (both regress "
                   "divergence on sampling date), so this is a consistency check, not corroboration")
    return out
