"""One small, aggregate record per run, so runs can be compared without opening them.

    runrecord.write(run_dir)                 # pipeline_info/run_record.json, written when a job ends
    runs = runrecord.collect(runs_root)      # every run under a folder, newest first

A record holds counts and durations only: how long each process took, how many samples entered and how many
reached a usable genome, which steps ran, and the settings that change what a result means. It holds **no
sample identifiers, no laboratory identifiers, no file paths, no user or host names** — a run folder is full
of patient-level data and a comparison across runs is exactly the place where it would leak unnoticed. Every
string that reaches a record passes `scrub()`.

Where a record is missing (an older run, or one that never finished), `collect` reads what the run folder
already has (`run_state.json`, the Nextflow trace, the sample table) and marks the record `derived`, so a
page can say that the numbers were reconstructed rather than recorded.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path

RECORD = "pipeline_info/run_record.json"
VERSION = 1
# Settings worth comparing between runs: they change what a result means. Anything else (paths, names,
# credentials) is deliberately not copied into a record.
WATCHED = (
    "pathogen", "k_anonymity", "geo_level", "min_depth", "qc_pass_frac", "lineage_min_completeness", "lineage_k",
    "cluster_snps", "cluster_min_overlap", "min_mapq", "isnv_min_depth", "isnv_min_af", "dashboard_kinds",
    "amr_min_identity", "baseline_window", "run_treetime", "run_beast", "run_phylogeo", "host_removal",
)
_PATHISH = re.compile(r"([A-Za-z]:[\\/][^\s,;]*|/(?:home|Users|mnt|root|tmp)/[^\s,;]*|\\\\[^\s,;]+|[\w.-]+@[\w.-]+)")


def scrub(value, limit: int = 200):
    """A value safe to put in a record: paths, shares and addresses become a marker, long text is cut."""
    if isinstance(value, bool) or value is None or isinstance(value, (int, float)):
        return value
    s = str(value)
    if _PATHISH.search(s):
        return "(path withheld)"
    return s[:limit]


def _json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else None
    except (OSError, ValueError):
        return None


def _seconds(value):
    """Nextflow writes either HH:MM:SS(.frac) or '2m 4s'. Returns seconds, or None."""
    s = str(value or "").strip()
    if not s or s == "-":
        return None
    m = re.fullmatch(r"(?:(\d+):)?(\d{1,2}):(\d{1,2}(?:\.\d+)?)", s)
    if m:
        return int(m.group(1) or 0) * 3600 + int(m.group(2)) * 60 + float(m.group(3))
    total, found = 0.0, False
    for n, unit in re.findall(r"(\d+(?:\.\d+)?)\s*(d|h|m|s|ms)", s.lower()):
        total += float(n) * {"d": 86400, "h": 3600, "m": 60, "s": 1, "ms": .001}[unit]
        found = True
    if found:
        return total
    try:
        return float(s)
    except ValueError:
        return None


def _gib(value):
    s = str(value or "").strip().replace(",", "")
    m = re.fullmatch(r"([\d.]+)\s*(B|KB|MB|GB|TB)?", s, re.I)
    if not m:
        return None
    return float(m.group(1)) * {"B": 1 / 1024 ** 3, "KB": 1 / 1024 ** 2, "MB": 1 / 1024, "GB": 1, "TB": 1024}.get((m.group(2) or "GB").upper(), 1)


def _process(name):
    name = re.sub(r"\s+\([^)]*\)$", "", str(name or "").strip())
    name = re.sub(r"\s+\[?[0-9a-f]{8,}\]?$", "", name, flags=re.I)
    return name or "Unknown process"


def _trace(run: Path) -> list:
    for rel in ("pipeline_info/trace.txt", "results/pipeline_info/trace.txt"):
        p = run / rel
        if not p.is_file():
            continue
        try:
            with p.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
                head = fh.read(4096)
                fh.seek(0)
                rows = []
                for row in csv.DictReader(fh, delimiter="\t" if "\t" in head else ","):
                    if row.get("name") is None or row.get("status") is None:
                        continue                                   # a truncated line is unreadable, never a task
                    row.pop(None, None)
                    rows.append(row)
                return rows
        except OSError:
            return []
    return []


def _samples(run: Path) -> dict:
    """Counts only: how many rows, how many primary libraries, how many look usable."""
    p = run / "results" / "11_summary" / "sample_table.tsv"
    if not p.is_file():
        return {}
    try:
        with p.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
    except OSError:
        return {}
    primary = [r for r in rows if str(r.get("is_primary_library", "1")).strip().lower() in ("1", "true", "yes", "")]
    def num(v):
        try:
            return float(str(v).strip())
        except (TypeError, ValueError):
            return None
    comp_cols = [c for c in (rows[0] if rows else {}) if c.startswith("completeness_")]
    depth_cols = [c for c in (rows[0] if rows else {}) if c.startswith("mean_depth_")]
    # The same rule the dashboard uses (common.Results.genome_ready): the depth gate applies only where the
    # table records a depth, so a run whose table has no depth column is not reported as having no genomes.
    has_depth = any(num(r.get(c)) is not None for r in primary for c in depth_cols)
    usable = 0
    for r in primary:
        if str(r.get("genome_status", "")).strip().upper() == "FAIL":
            continue
        for c in comp_cols:
            comp = num(r.get(c))
            depth = num(r.get("mean_depth_" + c.split("completeness_", 1)[1])) if has_depth else None
            if comp is not None and comp >= 0.9 and (not has_depth or (depth is not None and depth >= 10)):
                usable += 1
                break
    return {"rows": len(rows), "samples": len(primary), "usable_genomes": usable, "depth_gate_applied": has_depth}


def build(run_dir) -> dict:
    """The aggregate record for one run. Reads the run folder; writes nothing."""
    run = Path(run_dir)
    state = _json(run / "run_state.json") or {}
    params = _json(run / "params_used.json") or {}
    trace = _trace(run)
    procs: dict = {}
    for row in trace:
        name = _process(row.get("name") or row.get("process"))
        p = procs.setdefault(name, {"tasks": 0, "completed": 0, "cached": 0, "failed": 0, "other": 0,
                                    "seconds_total": 0.0, "seconds_max": 0.0, "peak_rss_gib": 0.0, "retries": 0})
        p["tasks"] += 1
        status = str(row.get("status", "")).strip().lower()
        p["completed" if status == "completed" else "cached" if status == "cached" else "failed" if status == "failed" else "other"] += 1
        sec = _seconds(row.get("duration") or row.get("realtime"))
        if sec is not None:
            p["seconds_total"] += sec
            p["seconds_max"] = max(p["seconds_max"], sec)
        rss = _gib(row.get("peak_rss") or row.get("peak_vmem"))
        if rss is not None:
            p["peak_rss_gib"] = max(p["peak_rss_gib"], rss)
        try:
            p["retries"] += max(0, int(float(row.get("attempt") or 1)) - 1)
        except (TypeError, ValueError):
            pass
    for p in procs.values():
        p["seconds_total"] = round(p["seconds_total"], 1)
        p["seconds_max"] = round(p["seconds_max"], 1)
        p["peak_rss_gib"] = round(p["peak_rss_gib"], 3)
    history = state.get("history") or []
    last = history[-1] if history else {}
    started, finished = state.get("started") or last.get("started"), state.get("finished") or last.get("finished")
    settings = {k: scrub(params.get(k)) for k in WATCHED if k in params}
    safe_params = {k: v for k, v in sorted(params.items()) if "salt" not in k.lower() and "token" not in k.lower()}
    return {
        "version": VERSION,
        "state": scrub(state.get("state") or ("unknown" if not history else last.get("state"))),
        "kind": scrub(state.get("kind")),
        "mode": scrub((state.get("cfg") or {}).get("mode")),
        "started": started, "finished": finished,
        "wall_seconds": round(finished - started, 1) if (isinstance(started, (int, float)) and isinstance(finished, (int, float))) else None,
        "interrupted": bool(started and not finished) or str(state.get("state", "")).lower() in ("failed", "cancelled", "running"),
        "attempts": len(history),
        "steps_done": [scrub(s) for s in (last.get("steps") or [])][:60],
        "stopped_at_step": scrub(last.get("step") or state.get("step") or ""),
        "processes": procs,
        "tasks": len(trace),
        "task_hours": round(sum(p["seconds_total"] for p in procs.values()) / 3600, 3) if procs else None,
        "failed_tasks": sum(p["failed"] for p in procs.values()),
        "retries": sum(p["retries"] for p in procs.values()),
        "counts": _samples(run),
        "settings": settings,
        "params_hash": hashlib.sha256(json.dumps(safe_params, sort_keys=True, default=str).encode()).hexdigest()[:12],
        "versions": [scrub(l.strip()) for l in (run / "results" / "pipeline_info" / "VERSIONS.txt").read_text(encoding="utf-8", errors="replace").splitlines()[:40]
                     if l.strip() and not l.startswith("#")] if (run / "results" / "pipeline_info" / "VERSIONS.txt").is_file() else [],
    }


def write(run_dir) -> Path | None:
    """Write the record beside the run's other pipeline information. Never raises: it is bookkeeping."""
    try:
        run = Path(run_dir)
        rec = build(run)
        out = run / "results" / RECORD
        out.parent.mkdir(parents=True, exist_ok=True)
        tmp = out.with_suffix(".json.part")
        tmp.write_text(json.dumps(rec, indent=1, sort_keys=True, default=str), encoding="utf-8")
        tmp.replace(out)
        return out
    except Exception:                                              # noqa: BLE001 - a record is never worth failing a run for
        return None


def collect(runs_root, limit: int = 40) -> list:
    """Every run under a folder, newest first, as records with anonymous labels.

    A run that already has a record is read as it was written; one that has not is reconstructed from the run
    folder and marked `derived`. Run folder names are replaced with 'Run 1..n' in collection order, because a
    run is often named after a site, a date or a patient batch.
    """
    root = Path(runs_root)
    if not root.is_dir():
        return []
    runs = []
    for d in sorted((x for x in root.iterdir() if x.is_dir()), key=lambda x: x.stat().st_mtime, reverse=True):
        if not ((d / "run_state.json").is_file() or (d / "results").is_dir()):
            continue
        rec = _json(d / "results" / RECORD)
        derived = False
        if not isinstance(rec, dict) or rec.get("version") != VERSION:
            rec = build(d)
            derived = True
        rec = dict(rec)
        rec["derived"] = derived
        rec["mtime"] = d.stat().st_mtime
        runs.append(rec)
        if len(runs) >= limit:
            break
    runs.sort(key=lambda r: (r.get("started") or r.get("mtime") or 0))
    for i, rec in enumerate(runs, start=1):
        rec["label"] = f"Run {i}"                                  # never the folder name
    runs.reverse()
    return runs


def drift(records: list) -> list:
    """Settings whose value differs between runs: [{setting, values: {label: value}, changed: bool}]."""
    keys = sorted({k for r in records for k in (r.get("settings") or {})})
    out = []
    for key in keys:
        values = {r["label"]: (r.get("settings") or {}).get(key) for r in records}
        distinct = {json.dumps(v, sort_keys=True, default=str) for v in values.values()}
        out.append({"setting": key, "values": values, "changed": len(distinct) > 1})
    return out
