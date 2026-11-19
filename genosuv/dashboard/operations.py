"""Internal-only, run-level pipeline operations summaries from recorded workflow files."""
from __future__ import annotations

import csv
import re
from collections import Counter, defaultdict

import numpy as np

from . import common as C
from .common import not_assessed, ok, table_of

TITLE = "INTERNAL · Pipeline operations"


def _duration(value):
    s = str(value or "").strip()
    if not s:
        return None
    # Nextflow trace uses either HH:MM:SS[.fraction] or human strings such as "2m 4s".
    m = re.fullmatch(r"(?:(\d+):)?(\d{1,2}):(\d{1,2}(?:\.\d+)?)", s)
    if m:
        return (int(m.group(1) or 0) * 3600) + int(m.group(2)) * 60 + float(m.group(3))
    total = 0.0
    found = False
    for n, unit in re.findall(r"(\d+(?:\.\d+)?)\s*(d|h|m|s|ms)", s.lower()):
        total += float(n) * {"d": 86400, "h": 3600, "m": 60, "s": 1, "ms": .001}[unit]
        found = True
    return total if found else C.num(s)


def _memory(value):
    s = str(value or "").strip().replace(",", "")
    m = re.fullmatch(r"([\d.]+)\s*(B|KB|MB|GB|TB)?", s, re.I)
    if not m:
        return None
    return float(m.group(1)) * {"B": 1 / 1024**3, "KB": 1 / 1024**2, "MB": 1 / 1024, "GB": 1, "TB": 1024}.get((m.group(2) or "GB").upper(), 1)


def _process(name):
    # Remove common Nextflow task/sample suffixes and UUID-like work labels.
    name = re.sub(r"\s+\([^)]*\)$", "", str(name or "").strip())
    name = re.sub(r"\s+-\s+(?:S\d+|sample\s+\S+|task\s+\S+)$", "", name, flags=re.I)
    name = re.sub(r"\s+\[?[0-9a-f]{8,}\]?$", "", name, flags=re.I)
    return name or "Unknown process"


def _trace(R):
    p = R.run_path("pipeline_info/trace.txt")
    if not p.is_file():
        return []
    try:
        with p.open(encoding="utf-8-sig", errors="replace", newline="") as f:
            sample = f.read(4096)
            f.seek(0)
            delimiter = "\t" if "\t" in sample else ","
            rows = []
            for row in csv.DictReader(f, delimiter=delimiter):
                # A truncated line leaves required columns as None. Such a line is counted as unreadable, never as a task.
                if row.get("name") is None or row.get("status") is None:
                    continue
                row.pop(None, None)
                rows.append(row)
            return rows
    except OSError:
        return []


def _plan(R):
    for rel in ("stage_plan.tsv", "prepare/stage_plan.tsv", "pipeline_info/stage_plan.tsv"):
        p = R.run_path(rel)
        if p.is_file():
            try:
                with p.open(encoding="utf-8-sig", errors="replace", newline="") as f:
                    return list(csv.DictReader(f, delimiter="\t")), rel
            except OSError:
                pass
    return [], "stage_plan.tsv"


def _status(value):
    s = str(value or "unknown").strip().lower()
    if s in ("completed", "complete", "success", "ok", "true", "1", "yes", "on"):
        return "Selected / completed"
    if "auto" in s and ("add" in s or "select" in s):
        return "Auto-added"
    if "skip" in s:
        return "Skipped"
    if "unavail" in s or "missing" in s or "not applicable" in s:
        return "Unavailable"
    if s in ("false", "0", "no", "off", "disabled", "switched off"):
        return "Switched off"
    if "select" in s or "enabled" in s or "planned" in s:
        return "Selected"
    return s[:1].upper() + s[1:]




def _guard(fn, pid, title):
    def run(R):
        try:
            return fn(R)
        except Exception as e:                                     # noqa: BLE001 - a panel that cannot be computed says so, it never guesses
            return not_assessed(pid, title, f"the inputs could not be read ({type(e).__name__})", "workflow files")
    return run

def _wilson(pos, total):
    """A 95% interval for a share. One implementation, in common, so every pack agrees."""
    return C.wilson(pos, total)


def _demux(R):
    """Was library loading balanced, and how much of the run never matched an index?"""
    pid, title = "demux", "Demultiplexing balance"
    rows = []
    for rel in ("00_prepare/demux_stats.tsv", "01_demux/demux_stats.tsv", "demux_stats.tsv"):
        rows = R.tsv(rel) or (list(C.metadata.read_tsv(R.run_path(rel))) if R.run_path(rel).is_file() else [])
        if rows:
            break
    if not rows:
        return not_assessed(pid, title, "needs demux_stats.tsv from the demultiplexing step", "step: demultiplex")
    def _reads(r):
        for key in ("reads", "read_pairs", "pf_clusters", "count", "n_reads"):
            v = C.num(r.get(key))
            if v is not None:
                return float(v)
        return None
    named, undet = [], 0.0
    for r in rows:
        n = _reads(r)
        if n is None:
            continue
        sid = str(r.get("sample") or r.get("sample_id") or r.get("index") or "").strip()
        if sid.lower().startswith("undeterm") or sid.lower() in ("unknown", "unassigned"):
            undet += n
        else:
            named.append(n)
    if not named:
        return not_assessed(pid, title, "demux_stats.tsv holds no per-sample read counts", "step: demultiplex")
    arr = np.sort(np.asarray(named, float))[::-1]
    total = float(arr.sum() + undet)
    med = float(np.median(arr))
    low = int(sum(1 for v in arr if med and v < 0.25 * med))
    high = int(sum(1 for v in arr if med and v > 3 * med))
    cv = float(np.std(arr, ddof=1) / np.mean(arr)) if len(arr) > 1 and np.mean(arr) else None
    share = [{"label": f"Library {i + 1}", "value": 100 * v / total if total else 0.0, "n": int(v)} for i, v in enumerate(arr)]
    lo, hi = _wilson(undet, total) if total else (None, None)
    summary = {"libraries": len(arr), "median_reads": int(med), "cv": round(cv, 3) if cv is not None else None,
               "undetermined_pct": round(100 * undet / total, 2) if total else None,
               "undetermined_lo": round(100 * lo, 2) if lo is not None else None, "undetermined_hi": round(100 * hi, 2) if hi is not None else None,
               "under": low, "over": high, "expected_pct": round(100 / len(arr), 2) if len(arr) else None}
    tab = table_of(["Measure", "Value"], [["Libraries with reads", len(arr)], ["Median reads per library", int(med)],
                                          ["Coefficient of variation", summary["cv"]], ["Expected share if even (%)", summary["expected_pct"]],
                                          ["Undetermined reads (%)", summary["undetermined_pct"]],
                                          ["Undetermined 95% interval", f"{summary['undetermined_lo']} to {summary['undetermined_hi']}" if lo is not None else ""],
                                          ["Libraries below a quarter of the median", low], ["Libraries above three times the median", high]])
    return ok(pid, title, "Read counts per library, sorted, as a share of the run. Libraries are shown as anonymous positions, never by sample name.",
              type="demux", rows=share, summary=summary, table=tab,
              note="An even run puts every library near the expected share. A large undetermined share points at the sample sheet or index orientation; a very low library points at loading or extraction.")


def _fastp(R):
    """Sequencing quality and what the read filter removed, as distributions only."""
    pid, title = "readqc", "Read quality and filtering"
    files = R.glob("02_qc/fastp/*.json") or R.glob("02_qc/*.fastp.json") or R.glob("**/*.fastp.json")
    vals = {"q30": [], "q20": [], "gc": [], "dup": [], "insert": [], "reads": []}
    filt = Counter()
    for f in files[:2000]:
        d = R.read_json(f, abs_path=True)
        if not isinstance(d, dict):
            continue
        before = (d.get("summary") or {}).get("before_filtering") or {}
        after = (d.get("summary") or {}).get("after_filtering") or {}
        for key, src in (("q30", "q30_rate"), ("q20", "q20_rate"), ("gc", "gc_content")):
            v = C.num(after.get(src) if after.get(src) is not None else before.get(src))
            if v is not None:
                vals[key].append(100 * float(v) if float(v) <= 1 else float(v))
        v = C.num((d.get("duplication") or {}).get("rate"))
        if v is not None:
            vals["dup"].append(100 * float(v))
        v = C.num(d.get("insert_size", {}).get("peak") if isinstance(d.get("insert_size"), dict) else None)
        if v is not None:
            vals["insert"].append(float(v))
        v = C.num(after.get("total_reads"))
        if v is not None:
            vals["reads"].append(float(v))
        for key, n in (d.get("filtering_result") or {}).items():
            if C.num(n) is not None:
                filt[key.replace("_", " ")] += int(C.num(n))
    if not any(vals.values()):
        return not_assessed(pid, title, "needs the per-sample fastp JSON reports from the read QC step", "step: read QC (fastp)")
    def dist(name, label, unit):
        a = np.asarray(vals[name], float)
        if not len(a):
            return None
        q = np.percentile(a, [10, 25, 50, 75, 90])
        return {"label": label, "unit": unit, "n": int(len(a)), "p10": float(q[0]), "q1": float(q[1]), "median": float(q[2]), "q3": float(q[3]), "p90": float(q[4])}
    dists = [d for d in (dist("q30", "Q30 bases", "%"), dist("q20", "Q20 bases", "%"), dist("gc", "GC content", "%"),
                         dist("dup", "Duplication", "%"), dist("insert", "Insert size peak", "bp"), dist("reads", "Reads after filtering", "reads")) if d]
    total_filt = sum(filt.values())
    reasons = [[k, v, round(100 * v / total_filt, 2) if total_filt else None] for k, v in filt.most_common()]
    return ok(pid, title, f"Distributions across {len(files)} per-sample read-QC reports. No sample is named and no per-sample value is shown.",
              type="qcdist", dists=dists, reasons=reasons,
              table=table_of(["Measure", "Samples", "10th pct", "Lower quartile", "Median", "Upper quartile", "90th pct"],
                             [[d["label"] + (f" ({d['unit']})" if d["unit"] != "reads" else " (reads)"), d["n"], round(d["p10"], 2), round(d["q1"], 2), round(d["median"], 2), round(d["q3"], 2), round(d["p90"], 2)] for d in dists]),
              reasons_table=table_of(["Reads removed because", "Reads", "% of reads seen by the filter"], reasons),
              note="Quality values describe reads, not genomes: a run can pass every read filter and still produce no usable genome.")


def _outliers(R):
    """Genomes unlike the rest across their sequencing measures at once, and whether it is a batch."""
    from .. import qcanomaly as QA
    pid, title = "qc_outliers", "Which genomes are unlike the rest, across every measure at once?"
    rows = R.table
    if not rows:
        return not_assessed(pid, title, "needs the sample table from the summary step", "step: sample summary")
    wanted = []
    for seg in R.segments:
        wanted += [f"completeness_{seg}", f"mean_depth_{seg}"]
    for extra in ("reads_total", "reads", "mapped_reads", "duplication", "gc_percent", "mean_q"):
        if any(C.num(r.get(extra)) is not None for r in rows):
            wanted.append(extra)
    # Ct is deliberately not a feature. A genome that sequenced poorly because little was there is not
    # unusual, it is expected, and feeding Ct in would make the model rediscover the input concentration
    # instead of the sequencing. It stays the thing an operator checks once a genome is flagged.
    feed = []
    for r in rows:
        sid = str(r.get("sample") or r.get("sample_id") or "").strip()
        if not sid:
            continue
        row = {"id": sid, "batch": str(r.get("run") or r.get("batch") or r.get("plate") or "").strip()}
        for k in wanted:
            value = C.num(r.get(k))
            if value is not None:
                row[k] = value
        feed.append(row)
    got = QA.run({"rows": feed}, {"columns": wanted})
    if got["status"] != "ok":
        return not_assessed(pid, title, got.get("need", "the sequencing measures in this run cannot be "
                                                "compared across genomes"), "step: sample summary")
    shown = [r for r in got["rows"] if r["unusual"]] or got["rows"][:5]
    tab = [[r["id"], r["distance"], "yes" if r["unusual"] else "no",
            ", ".join(f"{c['name']} {c['direction']} ({c['z']:+})" for c in r["contributors"])]
           for r in shown]
    batch = got["batch"]
    note = (f"{got['reading']}. Measured over {got['genomes']} genome(s) on "
            f"{len(got['measures'])} measure(s): {', '.join(got['measures'])}. ")
    if got["incomplete"]:
        note += (f"{got['incomplete']} genome(s) are missing one of those measures and were left out rather "
                 "than filled in, since filling a gap with the middle would place that genome at the "
                 "middle by construction. ")
    if got["dropped"]:
        note += ("Left out as not comparable: "
                 + "; ".join(f"{d['name']} ({d['why']})" for d in got["dropped"][:4]) + ". ")
    if batch.get("status") == "ok":
        note += batch["reading"] + ". "
    note += ("Nothing here fails a genome: the pipeline's own thresholds decide that, and this looks at what "
             "passed them. A distance says a genome is unusual, never why, and the measures listed beside it "
             "are where to start looking rather than a diagnosis. Ct is not one of the measures, so a genome "
             "that sequenced poorly because little was there is not flagged for it - check Ct once a genome "
             "is flagged. The distance is measured against the other genomes in this run, so a group large "
             "enough to redefine the middle is not flagged at all. Exploratory.")
    return ok(pid, title,
              "Each genome's distance from the middle of this run, across its sequencing measures together, "
              "with the measures that put it there.",
              type="table", flagged=got["flagged"], cutoff=got["cutoff"],
              table=table_of(["Sample", "Distance", "Unusual", "Measures that put it there"], tab),
              note=note)


def _gates(R):
    """Where samples stop on the way to a usable genome, with the reason named."""
    pid, title = "gates", "Where samples stop"
    rows = R.table
    if not rows:
        return not_assessed(pid, title, "needs the sample table from the summary step", "step: sample summary")
    ready = R.genome_ready()
    seq = [r for r in rows if any(C.num(r.get(f"completeness_{s}")) is not None or C.num(r.get(f"mean_depth_{s}")) is not None for s in R.segments)]
    depth_ok, comp_ok = [], []
    reasons = Counter()
    for r in seq:
        best_depth = max([C.num(r.get(f"mean_depth_{s}")) or 0 for s in R.segments] or [0])
        best_comp = max([C.num(r.get(f"completeness_{s}")) or 0 for s in R.segments] or [0])
        if best_depth >= ready["min_depth"]:
            depth_ok.append(r)
            if best_comp >= ready["completeness"]:
                comp_ok.append(r)
            else:
                reasons["genome too incomplete"] += 1
        else:
            reasons["depth below the gate"] += 1
    for r in rows:
        if r not in seq:
            reasons["no QC measurement recorded"] += 1
    called = [r for r in comp_ok if not C.blank(r.get(R.lineage_field()[0]))]
    steps = [{"label": "Samples in the table", "n": len(rows)}, {"label": "Measured by QC", "n": len(seq)},
             {"label": f"Depth at or above {ready['min_depth']}x", "n": len(depth_ok)},
             {"label": f"Completeness at or above {ready['completeness']:.0%}", "n": len(comp_ok)},
             {"label": "Lineage or group called", "n": len(called)}]
    return ok(pid, title, "The same sample counted at each gate, in order, with the reason it stopped. Operational gates, not clinical cut-offs.",
              type="funnel", steps=steps, reasons=[{"label": k, "n": v} for k, v in reasons.most_common()],
              table=table_of(["Gate", "Samples", "Lost here"], [[st["label"], st["n"], "" if i == 0 else steps[i - 1]["n"] - st["n"]] for i, st in enumerate(steps)]),
              note="Each sample is counted once, at the first gate it fails. Counts are operational and are not pooled, because they describe laboratory work rather than people.")


def _ids(R):
    """Did the sample sheet and the metadata reconcile?"""
    pid, title = "idmatch", "Identifier reconciliation"
    rows = []
    for rel in ("00_prepare/crosswalk.tsv", "prepare/crosswalk.tsv", "crosswalk.tsv"):
        rows = R.tsv(rel)
        if not rows and R.run_path(rel).is_file():
            try:
                rows = C.metadata.read_tsv(R.run_path(rel))
            except Exception:                                      # noqa: BLE001 - an unreadable crosswalk is reported, never guessed at
                rows = []
        if rows:
            break
    if not rows:
        return not_assessed(pid, title, "needs crosswalk.tsv from the prepare step", "step: prepare")
    tally = Counter()
    for r in rows:
        state = ""
        for key in ("match", "status", "match_status", "result"):
            if not C.blank(r.get(key)):
                state = str(r.get(key)).strip().lower()
                break
        if not state:
            state = "matched" if not C.blank(r.get("sample_id")) and not C.blank(r.get("lab_id")) else "unmatched"
        if "repair" in state or "fixed" in state:
            tally["Repaired"] += 1
        elif "unmatch" in state or "missing" in state or state in ("no", "false", "0"):
            tally["Unmatched"] += 1
        elif "dup" in state:
            tally["Duplicate"] += 1
        else:
            tally["Matched"] += 1
    total = sum(tally.values())
    return ok(pid, title, "How the sequencing sample sheet and the metadata reconciled, counted over the crosswalk the prepare step wrote.",
              type="bars", rows=[{"label": k, "mean": v, "se": None, "n": total} for k, v in tally.most_common()], unit="records",
              table=table_of(["Reconciliation", "Records", "% of records"], [[k, v, round(100 * v / total, 1) if total else None] for k, v in tally.most_common()]),
              note="A repaired record was matched after a correction was applied; it is still in the analysis. An unmatched record carries no metadata and drops out of every cohort panel.")


def _versions(R):
    """Can this run be reproduced with the same software?"""
    pid, title = "versions", "Software versions recorded"
    vs = R.versions()
    if not vs:
        return not_assessed(pid, title, "needs the version record written by the workflow (pipeline_info/VERSIONS.txt); container images do not report their contents here",
                            "workflow version capture")
    rows = []
    for line in vs:
        parts = line.split()
        rows.append([parts[0], parts[1] if len(parts) > 1 else "", " ".join(parts[2:])[:60]])
    return ok(pid, title, "The tool versions the workflow recorded for this run.", type="table", table=table_of(["Tool", "Version", "Build / note"], rows),
              note="A tool missing from this list was not recorded, which is not the same as not used. Reproducing a run needs these versions and the same reference data.")


# ---------------------------------------------------------------- cross-run mode (opt-in: runs_root)
def _records(runs_root):
    from .. import runrecord
    return runrecord.collect(runs_root)


def _need_runs_root(pid, title, cap=""):
    return not_assessed(pid, title, "needs a folder holding several runs (pass runs_root to the dashboard, or --runs-root on the command line); "
                                    "comparing runs is off by default because it reads outside this run's folder",
                        "option: runs_root", cap)


def _history(recs):
    pid, title = "run_history", "Runs compared"
    cap = "Every run found under the folder, newest last, with how it ended and what it produced. Runs are labelled by order, never by folder name."
    if not recs:
        return _need_runs_root(pid, title, cap)
    rows = []
    for rec in recs:
        counts = rec.get("counts") or {}
        rows.append([rec["label"], rec.get("state") or "unknown", rec.get("mode") or "", rec.get("tasks") or 0,
                     rec.get("failed_tasks") or 0, rec.get("retries") or 0,
                     round((rec.get("wall_seconds") or 0) / 3600, 2) if rec.get("wall_seconds") else "",
                     counts.get("samples", ""), counts.get("usable_genomes", ""),
                     rec.get("params_hash", ""), "reconstructed" if rec.get("derived") else "recorded"])
    interrupted = sum(1 for r in recs if r.get("interrupted"))
    return ok(pid, title, cap, type="table", table=table_of(
        ["Run", "Ended as", "Mode", "Tasks", "Failed tasks", "Retries", "Wall clock (h)", "Samples", "Usable genomes", "Settings fingerprint", "Record"], rows),
        note=f"{len(recs)} run(s) compared; {interrupted} did not finish cleanly. A reconstructed record was read from the run folder rather than written at the end of the run, "
             "so its durations are lower bounds. Wall clock is the time the job was open, not compute time. Run folder names are withheld because they often name a site or a batch.")


def _latency(recs):
    pid, title = "run_latency", "How long each step takes, run by run"
    cap = "Summed task time per process in each run. Parallel tasks overlap, so this is work done, not wall clock."
    if not recs:
        return _need_runs_root(pid, title, cap)
    procs = sorted({p for rec in recs for p in (rec.get("processes") or {})})
    if not procs:
        return insufficient(pid, title, 0, 1, "no run in this folder has a readable task trace", cap)
    labels = [rec["label"] for rec in recs]
    cells, rows = [], []
    for proc in procs:
        line = []
        for rec in recs:
            p = (rec.get("processes") or {}).get(proc)
            line.append(round(p["seconds_total"] / 60, 1) if p and p.get("seconds_total") else None)
        cells.append(line)
        rows.append([proc] + [("" if v is None else v) for v in line])
    raw = len(recs) < 5
    return ok(pid, title, cap, type="heat", rows=[{"label": p, "vals": [v if v is not None else 0 for v in line]} for p, line in zip(procs, cells)],
              cols=labels, domain=[0, max((v for line in cells for v in line if v is not None), default=1)], unit="minutes of task time",
              table=table_of(["Process"] + labels, rows),
              note=("Fewer than five runs, so the values are shown as they are rather than summarised. " if raw else "")
                   + "Summed task time counts work done in parallel, so it is not wall clock and not sample turnaround. "
                     "A blank means the process did not run in that run, and durations from an interrupted run are lower bounds.")


def _drift(recs):
    pid, title = "run_drift", "What changed between the runs"
    cap = "Settings that change what a result means, compared across the runs. Only a fixed list is compared; paths and names are never copied into a record."
    if not recs:
        return _need_runs_root(pid, title, cap)
    from .. import runrecord
    rows_all = runrecord.drift(recs)
    if not rows_all:
        return insufficient(pid, title, 0, 1, "no run in this folder recorded any of the compared settings", cap)
    labels = [rec["label"] for rec in recs]
    changed = [r for r in rows_all if r["changed"]]
    rows = [[r["setting"]] + [("" if r["values"].get(l) is None else str(r["values"].get(l))) for l in labels] + ["changed" if r["changed"] else ""]
            for r in rows_all]
    hashes = {rec["label"]: rec.get("params_hash", "") for rec in recs}
    same = len(set(hashes.values())) == 1
    return ok(pid, title, cap, type="table", table=table_of(["Setting"] + labels + ["Across runs"], rows),
              changed=[r["setting"] for r in changed], hashes=hashes,
              note=(f"{len(changed)} of {len(rows_all)} compared setting(s) differ between runs: " + ", ".join(r["setting"] for r in changed[:8]) + ". "
                    if changed else "None of the compared settings differ between these runs. ")
                   + ("Every run shares the same settings fingerprint, so results are comparable on the settings this page can see. "
                      if same else "The runs do not share a settings fingerprint, so a difference between them can come from the settings as much as from the samples. ")
                   + "A setting outside the compared list can still differ; the fingerprint covers all of them.")


def _interruptions(recs):
    pid, title = "run_interruptions", "Where runs stop"
    cap = "For the runs that did not finish cleanly, the step they stopped at and how they ended."
    if not recs:
        return _need_runs_root(pid, title, cap)
    stops = Counter()
    states = Counter()
    for rec in recs:
        states[rec.get("state") or "unknown"] += 1
        if rec.get("interrupted"):
            stops[rec.get("stopped_at_step") or "not recorded"] += 1
    if not stops:
        return ok(pid, title, cap, type="table", table=table_of(["How the run ended", "Runs"], [[k, v] for k, v in states.most_common()]),
                  note="Every run in this folder finished cleanly.")
    return ok(pid, title, cap, type="bars",
              rows=[{"label": k, "mean": v, "se": None, "n": sum(stops.values())} for k, v in stops.most_common()], unit="runs",
              table=table_of(["Stopped at step", "Runs"], [[k, v] for k, v in stops.most_common()]),
              note="A step named here is where the last attempt stopped, not necessarily the step at fault. " +
                   "How the runs ended: " + ", ".join(f"{k} ({v})" for k, v in states.most_common()) + ".")


def build(R, **opts):
    trace = _trace(R)
    plan, plan_rel = _plan(R)
    panels = {}
    if trace:
        grouped = defaultdict(list)
        retry_recorded = any(str(r.get("attempt", "")).strip() for r in trace)
        for row in trace:
            name = _process(row.get("name") or row.get("process"))
            grouped[name].append(row)
        result = []
        for name, rows in sorted(grouped.items(), key=lambda x: -len(x[1])):
            statuses = Counter(str(r.get("status", "unknown")).strip().lower() for r in rows)
            durations = [v for r in rows if (v := _duration(r.get("duration") or r.get("realtime"))) is not None]
            cpu = [v for r in rows if (v := C.num(str(r.get("%cpu", "")).replace("%", ""))) is not None]
            rss = [v for r in rows if (v := _memory(r.get("peak_rss") or r.get("peak_vmem"))) is not None]
            retries = sum(max(0, int(C.num(r.get("attempt")) or 1) - 1) for r in rows) if retry_recorded else None
            result.append([name, len(rows), statuses.get("completed", 0), statuses.get("cached", 0), statuses.get("failed", 0),
                           sum(n for k, n in statuses.items() if k not in ("completed", "cached", "failed")),
                           round(float(np.percentile(durations, 90)), 1) if durations else None,
                           round(sum(durations) / 3600, 3) if durations else None,
                           round(float(np.median(cpu)), 1) if cpu else None,
                           round(max(rss), 3) if rss else None, retries])
        total_status = Counter(str(r.get("status", "unknown")).strip().lower() for r in trace)
        total_duration = [v for r in trace if (v := _duration(r.get("duration") or r.get("realtime"))) is not None]
        panels["trace"] = ok("trace", "Task status, latency and resource use", "Task-level workflow evidence aggregated by process. Sample/task identifiers and paths are omitted.",
            type="pipeperf", summary={"tasks": len(trace), "completed": total_status.get("completed", 0), "cached": total_status.get("cached", 0),
                "failed": total_status.get("failed", 0), "other": len(trace) - sum(total_status[k] for k in ("completed", "cached", "failed")),
                "retries": sum(max(0, int(C.num(r.get("attempt")) or 1) - 1) for r in trace) if retry_recorded else None,
                "retry_recorded": retry_recorded, "task_hours": round(sum(total_duration) / 3600, 2) if total_duration else None},
            table=table_of(["Process", "Tasks", "Completed", "Cached", "Failed", "Other statuses", "P90 duration (s)", "Summed task time (h)", "Median CPU %", "Peak RSS (GB)", "Retries"], result),
            note="Process labels omit sample/task suffixes. Summed task time counts parallel work and is not wall-clock runtime or sample turnaround. Durations from interrupted runs are lower bounds.")
    else:
        panels["trace"] = not_assessed("trace", "Task status, latency and resource use", "needs pipeline_info/trace.txt from a Nextflow run", "workflow trace")

    if plan:
        # Restrict exposed columns to stage/selection metadata; never copy arbitrary paths or free-text logs.
        keys = list(plan[0])
        def find(*terms):
            return next((k for k in keys if any(t in k.lower().replace("_", " ") for t in terms)), None)
        stage = find("stage", "step", "module", "name")
        status = find("status", "state", "decision", "action")
        setting = find("setting", "parameter", "switch", "enabled", "selected")
        why = find("reason", "note", "detail")
        rows, tally = [], Counter()
        for row in plan:
            label = str(row.get(stage, "") if stage else "").strip()
            if not label:
                continue
            raw = str(row.get(status, "") if status else "")
            if setting and not raw:
                raw = str(row.get(setting, ""))
            state = _status(raw)
            tally[state] += 1
            # Avoid paths and IDs in free-text fields; concise reason values are retained only if they are path-free.
            reason = str(row.get(why, "") if why else "").strip()
            if re.search(r"(?:[A-Za-z]:[\\/]|/home/|/Users/|\\\\|@[A-Za-z0-9.-]+)", reason):
                reason = "Details omitted (contains a path or identifier)."
            rows.append([label[:100], state, reason[:180]])
        panels["plan"] = ok("plan", "Selected and skipped analysis stages", f"Stage choices read from {plan_rel}; statuses are summarized without exposing file paths.",
            type="plan", table=table_of(["Stage", "Status", "Reason / note"], rows), summary=dict(tally), note="A stage can be selected, auto-added by dependency, switched off, skipped, or unavailable. Selection records intent; it does not prove a task completed.") if rows else not_assessed("plan", "Selected and skipped analysis stages", "stage_plan.tsv did not contain recognized stage rows", "workflow stage plan")
    else:
        panels["plan"] = not_assessed("plan", "Selected and skipped analysis stages", "needs stage_plan.tsv from the workflow run", "workflow stage plan")

    panels["demux"] = _guard(_demux, "demux", "Demultiplexing balance")(R)
    panels["readqc"] = _guard(_fastp, "readqc", "Read quality and filtering")(R)
    panels["gates"] = _guard(_gates, "gates", "Where samples stop")(R)
    panels["qc_outliers"] = _guard(_outliers, "qc_outliers", "Genomes unlike the rest")(R)
    panels["idmatch"] = _guard(_ids, "idmatch", "Identifier reconciliation")(R)
    panels["versions"] = _guard(_versions, "versions", "Software versions recorded")(R)
    recs = []
    runs_root = opts.get("runs_root") or ""
    if runs_root:
        try:
            recs = _records(runs_root)
        except Exception:                                          # noqa: BLE001 - a bad folder is reported, never fatal
            recs = []
    panels["run_history"] = _guard(lambda R_: _history(recs), "run_history", "Runs compared")(R)
    panels["run_latency"] = _guard(lambda R_: _latency(recs), "run_latency", "How long each step takes, run by run")(R)
    panels["run_drift"] = _guard(lambda R_: _drift(recs), "run_drift", "What changed between the runs")(R)
    panels["run_interruptions"] = _guard(lambda R_: _interruptions(recs), "run_interruptions", "Where runs stop")(R)
    tabs = [{"id": "workflow", "title": "1 \u00b7 Workflow", "question": "What ran, where did time and compute go, and which analysis stages were chosen?",
             "informs": "Supports run troubleshooting, resource planning and provenance review.",
             "limit": "Task metrics describe compute activity, not sample turnaround or biological quality.", "kpis": [], "panels": ["trace", "plan", "versions"]},
            {"id": "sequencing", "title": "2 \u00b7 Sequencing and QC", "question": "Was the sequencing run balanced and clean enough, and where do samples stop on the way to a genome?",
             "informs": "Supports wet-laboratory troubleshooting and a defensible account of which samples were excluded and why.",
             "limit": "These are laboratory and workflow counts. They describe the run, not the people the samples came from.",
             "kpis": [], "panels": ["demux", "readqc", "gates", "qc_outliers", "idmatch"]},
            {"id": "across", "title": "3 \u00b7 Across runs", "question": "Are these runs comparable, what changed between them, and where do they stop?",
             "informs": "Supports comparing results between runs and finding the step that keeps failing.",
             "limit": "Run folder names are withheld and durations from an interrupted run are lower bounds. Comparing runs reads other run folders, so it is off unless asked for.",
             "kpis": ([C.kpi("Runs compared", len(recs)), C.kpi("Did not finish", sum(1 for r in recs if r.get("interrupted")))] if recs else []),
             "panels": ["run_history", "run_interruptions", "run_latency", "run_drift"]}]
    pack = C.pack_payload("operations", TITLE, tabs, panels, [
        {"title": "Internal run details", "text": "This pack is intended for laboratory and pipeline operators. It is excluded from the default all-pages bundle and from public release exports."},
        {"title": "Task time", "text": "Summed task time adds durations across tasks. Parallel tasks overlap, so the sum is not wall-clock runtime or sample turnaround."},
    ])
    pack["tier"] = "internal"
    return pack


PACK = {"kind": "operations", "build": build, "js": "pack_operations.js"}
