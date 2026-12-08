"""Birth-death skyline (BEAST2 BDSKY) support, model D2: prepare dated tips, and summarise a BDSKY log.  Exploratory.

Question: what effective reproduction number (Re) and sampling proportion do the dated sequences alone support, to set beside the
case-based Rt?

Scope, stated plainly.  BEAST2 and its BDSKY package are an OPTIONAL tool that is not installed with GenoSuv, and this build has
not run them.  So GenoSuv does the two parts it can check itself and leaves the model specification to BEAUti:

  prepare()    chooses dated tips with the same rules as the skygrid step (REFUSES when too few tips are dated or the dates do not
               spread), and writes the tip dates in the form BEAUti's "date-forward" trait takes, plus a table of what was dropped.
  summarise()  reads a BDSKY log (Re, becoming-uninfectious rate, sampling proportion, origin, per interval), reports median and 95% HPD
               with the effective sample size, and says "not converged: do not interpret" when ESS < 200.

Re from sequences rests on the sampling model (how sampling relates to infection) and on the prior on the origin; neither can be checked
from the data, so a Re is only ever shown with those caveats, and never as a replacement for the case-based Rt.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from . import beast
from .beast import ESS_MIN, hpd, read_log
from .beast import ess as _ess

COLUMN_KINDS = (("re", re.compile(r"(reproductiveNumber|Re)(_|\.|$)", re.I)),
                ("sampling_proportion", re.compile(r"samplingProportion", re.I)),
                ("become_uninfectious", re.compile(r"becomeUninfectiousRate|becomingUninfectious", re.I)),
                ("origin", re.compile(r"^origin(_|\.|$)", re.I)))
CAVEATS = ("Re from sequences depends on the sampling model and on the prior on the origin; neither is checked by the data.",
           "A skyline with many intervals and few tips returns the prior: compare the posterior to the prior before reading it.",
           "Not a replacement for the case-based Rt: set the two side by side.",
           "BEAST2 / BDSKY are not run by GenoSuv; this summary reads the log you produced.")


def prepare(aln: dict, dates: dict, min_dated: int = 20, min_span_days: float = 60.0, partial: str = "drop", exclude=None) -> dict:
    """Dated tips for a BDSKY analysis (stricter defaults than the skygrid: whole dates only, 20 tips, 60 days)."""
    prep = beast.prepare(aln, dates, "", min_dated, min_span_days, partial, exclude)
    prep["trait"] = ",".join(f"{t['taxon']}={t['date']}" for t in prep["tips"]) if prep["ready"] else ""
    return prep


def write_prepared(prep: dict, outdir) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    if prep["dropped"]:
        (out / "bdsky_dropped.tsv").write_text("taxon\tsample_id\treason\n" + "\n".join(
            f"{d['taxon']}\t{d['sample_id']}\t{d['reason']}" for d in prep["dropped"]) + "\n", encoding="utf-8")
    if not prep["ready"]:
        return {"status": "refused", "reason": prep["reason"]}
    (out / "bdsky_tip_dates.tsv").write_text("taxon\tdate_decimal_year\n" + "\n".join(
        f"{t['taxon']}\t{t['date']}" for t in prep["tips"]) + "\n", encoding="utf-8")
    (out / "bdsky_date_trait.txt").write_text(prep["trait"] + "\n", encoding="utf-8")
    return {"status": "ready", "tips": len(prep["tips"]), "span_days": prep.get("span_days")}


def summarise(log_path, burnin: float = 0.1) -> dict:
    cols = read_log(log_path) if Path(log_path).is_file() else {}
    if not cols:
        return {"status": "not_assessed", "need": "a BDSKY log from BEAST2 (the .log file), which is empty or unreadable"}
    n = len(next(iter(cols.values())))
    cut = int(n * burnin)
    if n - cut < 100:
        return {"status": "insufficient", "n": n - cut, "need": f"{n - cut} posterior samples after burn-in; at least 100 are needed"}
    rows = []
    for name, x in cols.items():
        kind = next((k for k, rx in COLUMN_KINDS if rx.search(name)), None)
        if kind is None:
            continue
        x = np.asarray(x[cut:], dtype=float)
        if np.ptp(x) == 0:
            continue
        lo, hi = hpd(x)
        e = _ess(x)
        rows.append({"parameter": name, "kind": kind, "median": round(float(np.median(x)), 4), "hpd_lower": round(lo, 4),
                     "hpd_upper": round(hi, 4), "ess": round(e, 1), "converged": bool(e >= ESS_MIN)})
    if not rows:
        return {"status": "not_assessed", "need": "no BDSKY parameters (reproductiveNumber, samplingProportion, ...) were found in this log"}
    bad = [r["parameter"] for r in rows if not r["converged"]]
    return {"status": "ok", "samples": n - cut, "rows": rows, "converged": not bad,
            "reading": "not converged: do not interpret (ESS below 200 for " + ", ".join(bad[:5]) + ")" if bad else "ESS at least 200 for every parameter",
            "caveats": list(CAVEATS)}
