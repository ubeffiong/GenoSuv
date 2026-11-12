"""Read TreeTime's output files into tables, and check them against the in-house clock signal.

The pipeline could run TreeTime, but nothing read its results: the process wrote a directory
that no later stage opened, so a dated analysis either went unreported or was read by hand off
a PDF. This module turns the files TreeTime writes into flat tables and, when a
`clock-signal` result is available, states whether the two agree.

The two methods are not independent (both regress divergence on date), so agreement is a
consistency check, not corroboration. Disagreement is the informative case: it usually means
the rooting differs, and a tMRCA that moves with the root is not a dated estimate to report.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

# "Root-to-Tip regression:" block of molecular_clock.txt
_RATE = re.compile(r"(?:rate|slope)\s*[:=]\s*([-+0-9.eE]+)", re.I)
_R2 = re.compile(r"\br\^?2\b\s*[:=]\s*([-+0-9.eE]+)", re.I)
_RVAL = re.compile(r"\broot-to-tip\s+r\b\s*[:=]\s*([-+0-9.eE]+)", re.I)
_TMRCA = re.compile(r"(?:--|)\s*(?:tMRCA|root date|intercept/-slope|x-intercept)\s*[:=]\s*([-+0-9.eE]+)", re.I)


def _num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def parse_molecular_clock(path) -> dict:
    """Rate, R^2 and root date from TreeTime's molecular_clock.txt.

    TreeTime's wording has changed between versions, so every field is optional and missing
    values stay missing rather than being guessed."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    rate = _RATE.search(text)
    r2 = _R2.search(text)
    rr = _RVAL.search(text)
    tm = _TMRCA.search(text)
    out = {"source": str(path),
           "rate_subs_per_site_per_year": _num(rate.group(1)) if rate else None,
           "r2": _num(r2.group(1)) if r2 else None,
           "root_to_tip_r": _num(rr.group(1)) if rr else None,
           "root_date": _num(tm.group(1)) if tm else None}
    if out["r2"] is None and out["root_to_tip_r"] is not None:
        out["r2"] = round(out["root_to_tip_r"] ** 2, 6)
    out["fields_found"] = sum(1 for k in ("rate_subs_per_site_per_year", "r2", "root_date") if out[k] is not None)
    if not out["fields_found"]:
        out["note"] = ("no clock fields recognised in this file: TreeTime's output format differs "
                       "between versions; read it by hand rather than assuming there is no clock")
    return out


def parse_dates(path) -> list:
    """TreeTime's dates.tsv -> rows {node, date, numeric_date, is_tip, lower, upper}.

    The confidence interval columns are kept when present: a tMRCA without its interval is a
    point estimate presented as a fact."""
    rows = []
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        raw = fh.readlines()
    # TreeTime's own header line starts with '#' ("#node	date	numeric date"), so comment
    # lines cannot simply be dropped: the first one IS the header.
    lines, header_taken = [], False
    for l in raw:
        if l.startswith("#"):
            if header_taken:
                continue
            l = l[1:]
            header_taken = True
        lines.append(l)
    for r in csv.DictReader(lines, delimiter="\t"):
        r = {(k or "").strip(): (v or "").strip() for k, v in r.items() if k}
        node = r.get("#node") or r.get("node") or r.get("name") or ""
        num = _num(r.get("numeric date") or r.get("numeric_date") or r.get("date"))
        lo = hi = None
        ci = r.get("numeric date confidence") or r.get("date_confidence") or ""
        m = re.findall(r"[-+0-9.eE]+", ci)
        if len(m) >= 2:
            lo, hi = _num(m[0]), _num(m[1])
        rows.append({"node": node, "date": r.get("date", ""), "numeric_date": num,
                     "is_tip": int(not node.lower().startswith("node")),
                     "ci_low": lo, "ci_high": hi})
    return rows


def summarise(outdir, clock: dict | None = None) -> tuple:
    """(summary_rows, date_rows) from a TreeTime output directory.

    `clock`: the result of `genosuv clock-signal` on the same alignment, for the agreement
    check. Without it the summary says the estimate is unchecked."""
    outdir = Path(outdir)
    mc = next((p for p in (outdir / "molecular_clock.txt", outdir / "molecular_clock.txt.txt") if p.exists()), None)
    dt = next((p for p in (outdir / "dates.tsv", outdir / "dates.csv") if p.exists()), None)
    summary: list = []
    dates: list = []
    if mc is None and dt is None:
        return ([{"analysis": "TreeTime", "status": "NO_OUTPUT",
                  "note": "no molecular_clock.txt or dates.tsv in " + str(outdir)
                          + ": TreeTime did not run, or it failed (check FAILED.log)"}], [])
    clk = parse_molecular_clock(mc) if mc else {}
    if dt:
        dates = parse_dates(dt)
    root = min((r for r in dates if r["numeric_date"] is not None), key=lambda r: r["numeric_date"], default=None)
    tmrca = clk.get("root_date")
    if tmrca is None and root is not None:
        tmrca = root["numeric_date"]
    row = {"analysis": "TreeTime", "status": "PARSED",
           "rate_subs_per_site_per_year": clk.get("rate_subs_per_site_per_year"),
           "r2": clk.get("r2"), "tmrca_year": tmrca,
           "tmrca_ci_low": (root or {}).get("ci_low"), "tmrca_ci_high": (root or {}).get("ci_high"),
           "n_nodes_dated": len(dates), "n_tips_dated": sum(r["is_tip"] for r in dates)}
    summary.append(row)
    summary.append(_agreement(row, clock))
    return summary, dates


def _agreement(tt: dict, clock: dict | None) -> dict:
    """Compare TreeTime with the in-house root-to-tip regression."""
    if not clock:
        return {"analysis": "agreement", "status": "UNCHECKED",
                "note": "no clock-signal result supplied: the TreeTime estimate has not been "
                        "cross-checked (run `genosuv clock-signal` on the same alignment)"}
    v = clock.get("verdict")
    own_rate, own_t = clock.get("rate_subs_per_site_per_year"), clock.get("tmrca_year")
    tt_rate, tt_t = tt.get("rate_subs_per_site_per_year"), tt.get("tmrca_year")
    if v != "TEMPORAL_SIGNAL":
        return {"analysis": "agreement", "status": "NO_TEMPORAL_SIGNAL",
                "clock_signal_verdict": v,
                "note": "the data show no temporal signal, so TreeTime's rate and tMRCA are driven by "
                        "its model and priors rather than by these sequences: do not report them"}
    out = {"analysis": "agreement", "status": "CHECKED", "clock_signal_verdict": v,
           "clock_signal_rate": own_rate, "treetime_rate": tt_rate,
           "clock_signal_tmrca": own_t, "treetime_tmrca": tt_t}
    notes = []
    if own_rate and tt_rate:
        ratio = tt_rate / own_rate if own_rate else float("nan")
        out["rate_ratio_treetime_over_regression"] = round(ratio, 3)
        if not (0.5 <= ratio <= 2.0):
            notes.append(f"the two rate estimates differ by more than twofold (ratio {ratio:.2f})")
    if own_t and tt_t:
        diff = abs(tt_t - own_t)
        out["tmrca_difference_years"] = round(diff, 3)
        if diff > 2.0:
            notes.append(f"the two tMRCA estimates are {diff:.1f} years apart, which usually means the "
                         "two analyses rooted the tree differently")
    out["status"] = "DISAGREE" if notes else "CHECKED"
    out["note"] = ("; ".join(notes) if notes else
                   "the two estimates are of the same order; they are not independent (both regress "
                   "divergence on sampling date), so this is a consistency check, not corroboration")
    return out
