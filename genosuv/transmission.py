"""Transmission-tree inference (TransPhylo or outbreaker2) around the R scripts in genosuv/data/r/.

READ THIS BEFORE USING THE OUTPUT. Lassa virus infections are mostly rodent-to-human spillover; person-to-person chains are the exception
(health-care settings, households). Both methods assume the sampled cases form person-to-person chains, so on a sample that is mostly
independent spillover they will still draw a tree. The result is a hypothesis about WHO COULD HAVE infected whom, never a finding about
who did, and it is only as good as the generation-time and sampling-time distributions supplied. GenoSuv's defaults for those are
PLACEHOLDERS, not Lassa estimates: set them from local epidemiology (the settings are `transmission_gen_*` and `transmission_samp_*`).
A caveat file with this text is written next to every result, including refusals.

What this module does: choose and check inputs, call Rscript, read the R scripts' tables, write tidy output and the status row.
It never raises for a data reason (too few dated tips, no tree, R or a package missing): the reason goes to a status table.
"""
from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

from .phylo import decimal_year
from .seqio import read_fasta, write_fasta

METHODS = ("transphylo", "outbreaker2")
# PLACEHOLDERS (days). Lassa serial-interval / generation-time estimates are sparse and setting-specific; these only make the code run.
DEFAULTS = dict(method="transphylo", iterations=5000, burnin=0.5, seed=1, min_tips=5,
                gen_mean_days=10.0, gen_sd_days=5.0, samp_mean_days=12.0, samp_sd_days=6.0)
R_DIR = Path(__file__).resolve().parent / "data" / "r"

CAVEATS = """TRANSMISSION TREE: READ THIS FIRST

1. Lassa virus is mostly a rodent-to-human spillover infection. Person-to-person chains (health-care settings, households) are the
   exception. Both methods assume the sampled cases form person-to-person chains, so on a sample dominated by independent spillover they
   will still produce a tree. Treat every link as "could have", not "did".
2. The result depends on the generation-time distribution (time between an infector's infection and the infectee's infection) and the
   time from infection to sample collection. {placeholder_note}
3. Cases that were not sequenced are invisible. TransPhylo models unsampled hosts (the 'unsampled' rows and p_infector_unsampled show
   the probability that a case's infector was not in the data); outbreaker2's basic model does not, gives every case but the earliest a
   sampled infector, reports no reproduction number, and its support values were over-confident in a simulated outbreak (all >= 0.5 while
   about 70% of the top links were correct).
4. Genetically close genomes do not prove contact: cases can share a rodent source.
5. Not validated on real Lassa data. Use it to generate hypotheses to check against epidemiological (contact-tracing) data.

Method: {method}.   Iterations: {iterations}.   Burn-in: {burnin}.   Samples used: {n_tips}.
Generation time: mean {gen_mean} d, sd {gen_sd} d.   Sampling delay: mean {samp_mean} d, sd {samp_sd} d.
"""
PLACEHOLDER_NOTE = ("The generation-time and sampling-delay values in this run are GenoSuv's PLACEHOLDER defaults (they have not been set from "
                    "local epidemiology): do not interpret the links or the reproduction number.")
USER_NOTE = "The values used are listed below and came from the settings; they are only as good as their source."


# ---------------------------------------------------------------- helpers
def gamma_params(mean: float, sd: float) -> tuple:
    """(shape, scale) of a Gamma with this mean and standard deviation (same unit as the inputs)."""
    if mean <= 0 or sd <= 0:
        raise ValueError("mean and sd must be positive")
    return (mean / sd) ** 2, sd * sd / mean


def nexus_to_newick(text: str) -> str:
    """The Newick tree inside a Nexus file (TreeTime's timetree.nexus), without [&...] comments. A plain Newick string is returned as is."""
    t = text
    m = re.search(r"tree\s+[^=]*=\s*(?:\[[^\]]*\]\s*)?([^;]*;)", t, re.I | re.S)
    if m:
        t = m.group(1)
    t = re.sub(r"\[[^\]]*\]", "", t)
    # a Nexus translate table is not used by TreeTime's output; quotes around names are removed
    t = t.replace("'", "").strip()
    return t if t.endswith(";") else t + ";"


def find_rscript() -> str | None:
    env = os.environ.get("GENOSUV_R_BIN")
    cands = [Path(env) / "Rscript"] if env else []
    w = shutil.which("Rscript")
    if w:
        return w
    home = Path(os.environ.get("GENOSUV_HOME") or (Path.home() / ".genosuv"))
    cands += [home / "envs" / "genosuv-r" / "bin" / "Rscript", Path.home() / ".genosuv" / "envs" / "genosuv-r" / "bin" / "Rscript"]
    for c in cands:
        if c.exists():
            return str(c)
    return None


def _dates_from_table(rows: list, col: str = "collection_date") -> dict:
    return {r.get("sample_id"): (r.get(col) or "").strip() for r in rows if r.get("sample_id")}


def _days(dates: dict, ids) -> dict:
    """sample id -> days since the earliest usable date (full dates only)."""
    import datetime as dt
    out = {}
    for i in ids:
        s = (dates.get(i) or "").split("T")[0].split(" ")[0]
        try:
            out[i] = dt.date.fromisoformat(s)
        except ValueError:
            continue
    if not out:
        return {}
    d0 = min(out.values())
    return {i: (d - d0).days for i, d in out.items()}


def caveat_text(opt: dict, n_tips: int, placeholder: bool) -> str:
    return CAVEATS.format(placeholder_note=PLACEHOLDER_NOTE if placeholder else USER_NOTE, method=opt["method"], iterations=opt["iterations"],
                          burnin=opt["burnin"], n_tips=n_tips, gen_mean=opt["gen_mean_days"], gen_sd=opt["gen_sd_days"],
                          samp_mean=opt["samp_mean_days"], samp_sd=opt["samp_sd_days"])


def uses_placeholders(opt: dict) -> bool:
    return all(float(opt[k]) == DEFAULTS[k] for k in ("gen_mean_days", "gen_sd_days", "samp_mean_days", "samp_sd_days"))


# ---------------------------------------------------------------- prepare
def prepare(table_rows: list, outdir, method: str = "transphylo", tree: str | None = None, alignment: str | None = None, segment: str = "",
            exclude=None, **opt) -> dict:
    """Write the inputs the R script needs into `outdir`, or say why it cannot be done.

    Returns {ready, reason, method, n_tips, files:{...}, options}. Never raises for a data reason."""
    if method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}")
    o = dict(DEFAULTS, **{k: v for k, v in opt.items() if v is not None}, method=method)
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    res = {"ready": False, "reason": "", "method": method, "n_tips": 0, "files": {}, "options": o, "segment": segment}
    dates = _dates_from_table(table_rows)
    if method == "transphylo":
        if not tree or not Path(tree).exists():
            res["reason"] = "TransPhylo needs a dated tree (TreeTime's timetree.nexus): switch on the time-scaled tree (TreeTime) first, or use outbreaker2"
            return res
        nwk = nexus_to_newick(Path(tree).read_text(encoding="utf-8", errors="replace"))
        tips = re.findall(r"[(,]([^():,;\[\]]+):", nwk)
        keep = [t for t in tips if not (exclude and exclude(t))]
        ids = {t: t.split("|")[0] for t in keep}
        dated = {t: i for t, i in ids.items() if decimal_year((dates.get(i) or "").split("T")[0]) and not decimal_year((dates.get(i) or "").split("T")[0])[1]}
        res["n_tips"] = len(dated)
        if len(dated) < o["min_tips"]:
            res["reason"] = f"only {len(dated)} tips of the dated tree have a full collection date (at least {o['min_tips']} are needed)"
            return res
        for t in set(tips) - set(dated):                       # tips outside the usable set are removed from the tree text
            nwk = re.sub(r"(?<=[(,])" + re.escape(t) + r":[^,()]+", "", nwk)
        # rename tips to sample ids (drop '|SEG')
        for t, i in dated.items():
            if t != i:
                nwk = nwk.replace(t + ":", i + ":")
        nwk = re.sub(r",\s*,", ",", nwk)
        (out / "transphylo_tree.nwk").write_text(nwk, encoding="utf-8")
        last = max(decimal_year(dates[i])[0] for i in dated.values())
        res["files"] = {"tree": str(out / "transphylo_tree.nwk")}
        res["last_sample_year"] = round(last, 5)
    else:
        if not alignment or not Path(alignment).exists():
            res["reason"] = "outbreaker2 needs an alignment of the samples' genomes"
            return res
        aln = read_fasta(alignment)
        names = {k: k.split("|")[0] for k in aln if not (exclude and exclude(k))}
        days = _days(dates, names.values())
        usable = {k: i for k, i in names.items() if i in days}
        res["n_tips"] = len(usable)
        if len(usable) < o["min_tips"]:
            res["reason"] = f"only {len(usable)} sequences have a full collection date (at least {o['min_tips']} are needed)"
            return res
        if len({days[i] for i in usable.values()}) < 2:
            res["reason"] = "all samples have the same collection date: transmission order cannot be inferred"
            return res
        write_fasta({i: aln[k] for k, i in usable.items()}, out / "outbreaker2_aln.fasta")
        with open(out / "outbreaker2_dates.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["sample_id", "day"])
            for i in usable.values():
                w.writerow([i, days[i]])
        res["files"] = {"aln": str(out / "outbreaker2_aln.fasta"), "dates": str(out / "outbreaker2_dates.tsv")}
    res["ready"] = True
    return res


def r_command(rscript: str, prep: dict, prefix: str) -> list:
    o, f = prep["options"], prep["files"]
    if prep["method"] == "transphylo":
        gs, gsc = gamma_params(o["gen_mean_days"] / 365.25, o["gen_sd_days"] / 365.25)
        ss, ssc = gamma_params(o["samp_mean_days"] / 365.25, o["samp_sd_days"] / 365.25)
        return [rscript, str(R_DIR / "transphylo_run.R"), "--tree", f["tree"], "--last-sample", str(prep["last_sample_year"]), "--out", prefix,
                "--gen-shape", f"{gs:.6g}", "--gen-scale", f"{gsc:.6g}", "--samp-shape", f"{ss:.6g}", "--samp-scale", f"{ssc:.6g}",
                "--iter", str(int(o["iterations"])), "--burnin", str(o["burnin"]), "--seed", str(int(o["seed"]))]
    return [rscript, str(R_DIR / "outbreaker2_run.R"), "--aln", f["aln"], "--dates", f["dates"], "--out", prefix,
            "--gen-mean", str(o["gen_mean_days"]), "--gen-sd", str(o["gen_sd_days"]), "--inc-mean", str(o["samp_mean_days"]), "--inc-sd", str(o["samp_sd_days"]),
            "--iter", str(int(o["iterations"])), "--sample-every", str(max(1, int(o["iterations"]) // 1000)), "--burnin", str(o["burnin"]),
            "--seed", str(int(o["seed"]))]


STATUS_COLS = ["segment", "method", "status", "n_tips", "iterations", "placeholder_parameters", "reason"]


def append_status(path, **row):
    path = Path(path)
    new = not path.exists()
    with open(path, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=STATUS_COLS, delimiter="\t", extrasaction="ignore")
        if new:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in STATUS_COLS})


def _read_tsv(p):
    p = Path(p)
    if not p.exists():
        return []
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def summarise(prefix, outdir, method: str, prep: dict, segment: str = "") -> dict:
    """Read the R tables into transmission_links.tsv (appended across segments) and transmission_summary.tsv."""
    outdir = Path(outdir)
    links = _read_tsv(f"{prefix}_links.tsv")
    params = _read_tsv(f"{prefix}_params.tsv")
    if not links:
        return {"ok": False, "reason": "the R script wrote no links"}
    best = {}
    for r in links:
        r["method"], r["segment"] = method, segment
        r["probability"] = float(r["probability"])
        if r["infector"] != "unsampled" and (r["infectee"] not in best or r["probability"] > best[r["infectee"]]["probability"]):
            best[r["infectee"]] = r
    for r in links:
        r["best_for_infectee"] = "yes" if best.get(r["infectee"]) is r else ""
    cols = ["segment", "method", "infectee", "infector", "probability", "best_for_infectee"]
    lp = outdir / "transmission_links.tsv"
    new = not lp.exists()
    with open(lp, "a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        if new:
            w.writeheader()
        w.writerows([{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in links])
    sp = outdir / "transmission_summary.tsv"
    new = not sp.exists()
    with open(sp, "a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        if new:
            w.writerow(["segment", "method", "parameter", "mean", "lower95", "upper95", "note"])
        for p in params:
            w.writerow([segment, method, p["parameter"], p["mean"], p.get("lower95", ""), p.get("upper95", ""),
                        "placeholder generation/sampling parameters: do not interpret" if uses_placeholders(prep["options"]) else ""])
    strong = sum(1 for r in best.values() if r["probability"] >= 0.5)
    return {"ok": True, "n_links": len(links), "n_infectees": len(best), "n_best_links_ge_0_5": strong}


def run(table_rows: list, outdir, method: str = "transphylo", tree: str | None = None, alignment: str | None = None, segment: str = "",
        exclude=None, status_path=None, runner=subprocess.run, **opt) -> dict:
    """prepare -> Rscript -> tidy tables, for one segment. Always writes the caveat file; never raises for a data reason."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    status_path = Path(status_path or outdir / "transmission_status.tsv")
    prep = prepare(table_rows, outdir, method, tree, alignment, segment, exclude, **opt)
    o = prep["options"]
    ph = uses_placeholders(o)
    base = dict(segment=segment, method=method, n_tips=prep["n_tips"], iterations=o["iterations"], placeholder_parameters="yes" if ph else "no")
    (outdir / "TRANSMISSION_CAVEATS.txt").write_text(caveat_text(o, prep["n_tips"], ph), encoding="utf-8")
    if not prep["ready"]:
        append_status(status_path, status="refused", reason=prep["reason"], **base)
        return {"status": "refused", "reason": prep["reason"]}
    rscript = find_rscript()
    if not rscript:
        msg = "R (Rscript) is not installed: see containers/env/phylodyn.yml"
        append_status(status_path, status="failed", reason=msg, **base)
        return {"status": "failed", "reason": msg}
    prefix = str(outdir / (f"{method}_{segment}" if segment else method))
    p = runner(r_command(rscript, prep, prefix), capture_output=True, text=True)
    (outdir / f"{Path(prefix).name}.R.log").write_text((p.stdout or "") + (p.stderr or ""), encoding="utf-8")
    if p.returncode != 0:
        msg = f"R stopped: " + ((p.stderr or p.stdout or "").strip().splitlines() or ["no message"])[-1][:300]
        append_status(status_path, status="failed", reason=msg, **base)
        return {"status": "failed", "reason": msg}
    s = summarise(prefix, outdir, method, prep, segment)
    if not s["ok"]:
        append_status(status_path, status="failed", reason=s["reason"], **base)
        return {"status": "failed", "reason": s["reason"]}
    append_status(status_path, status="done", reason="hypothesis only: see TRANSMISSION_CAVEATS.txt", **base)
    return {"status": "done", **s}
