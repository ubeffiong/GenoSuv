"""One report per run (session): what was asked, what happened, what came out, and what needs attention.

`build(run_dir)` assembles a structured document from the files a run leaves behind (run_state.json, params_used.json, prepare/,
fastq/Reports, fastq_basespace/, compare/, results/, job logs). The same document is rendered in the web page (collapsible sections) and
as a standalone HTML file (`session_report.html`, plus `session_report.json`) written next to the run, so it can be archived or shared.

Section = {id, title, level (ok|warn|bad|info|skipped), summary, blocks[]}. Block types:
  metrics  [{label, value, hint?, level?}]     kv  [[key, value, level?]]     table {columns, rows, note?}     list [{level, text}]     text
Everything is read defensively: a missing file means "not run" for that section, never an error.
"""
from __future__ import annotations

import csv
import html
import json
import platform
import re
import sys
import time
from collections import Counter
from pathlib import Path

from . import __version__

LEVELS = ("bad", "warn", "info", "ok", "skipped")


# ---------------------------------------------------------------- small readers
def _read_tsv(p: Path, limit: int = 100000, delim: str = "\t") -> list[dict]:
    try:
        with open(p, encoding="utf-8-sig", newline="") as f:
            out = []
            for i, r in enumerate(csv.DictReader(f, delimiter=delim)):
                if i >= limit:
                    break
                out.append(r)
            return out
    except (OSError, csv.Error):
        return []


def _json(p: Path):
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _text(p: Path, n: int = 20000) -> str:
    try:
        return p.read_text(encoding="utf-8", errors="replace")[-n:]
    except OSError:
        return ""


def _comp(r: dict) -> float:
    """Best per-segment completeness of a sample row, for any pathogen's segments."""
    from . import genomes
    return genomes.row_completeness(r)


def _num(x, default=0.0) -> float:
    try:
        return float(str(x).replace(",", ""))
    except (TypeError, ValueError):
        return default


def human(n) -> str:
    n = float(n)
    for u in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or u == "TB":
            return f"{n:.0f} {u}" if u == "B" else f"{n:.1f} {u}"
        n /= 1024
    return str(n)


def dur(sec) -> str:
    if sec is None:
        return "-"
    sec = int(sec)
    h, r = divmod(sec, 3600)
    m, s = divmod(r, 60)
    return f"{h}h {m:02d}m {s:02d}s" if h else f"{m}m {s:02d}s" if m else f"{s}s"


def when(ts) -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(ts)) if ts else "-"



_RUN = Path(".")      # the run being reported on (set by build()), for helpers that are not passed it


def _is_pilot(run: Path) -> bool:
    return ((_json(run / "run_state.json") or {}).get("cfg") or {}).get("mode") == "pilot"


def _note_for_pilot(run: Path, level: str, text: str) -> tuple:
    """A quick test reads only the first tiles, so 'no reads for sample X' or 'no genome passed' is what it is expected to show."""
    if _is_pilot(run) and level in ("warn", "bad"):
        return "info", "Expected for a quick test (it reads only the first tiles of the run): " + text[0].lower() + text[1:]
    return level, text


_SHEET_CODE = re.compile(r"^\[(?:ERROR|WARN|INFO)\]\s*([A-Z_]+):")


def _repaired_sheet_codes(run: Path, codes: set) -> set:
    """Sheet problems the pipeline already fixed: the codes that no longer occur when the repaired sheet (the one that runs)
    is checked against the same RunInfo.xml."""
    fixed = run / "prepare" / "SampleSheet.fixed.csv"
    cfg = (_json(run / "run_state.json") or {}).get("cfg") or {}
    ri = Path(cfg.get("run_dir") or "") / "RunInfo.xml"
    if not (codes and fixed.exists() and ri.is_file()):
        return set()
    try:
        from . import samplesheet
        left = {i.code for i in samplesheet.validate(samplesheet.SampleSheet.read(fixed), samplesheet.read_run_info(ri))}
    except Exception:
        return set()
    return codes - left


def explain_failure(msg: str) -> str:
    """Plain-language cause and fix for the failures people actually hit, appended to the raw message."""
    rules = [
        (r"invalid choice: 'selftest'|invalid choice: '[a-z-]+' \(choose from",
         "The container image is older than this version of GenoSuv. Rebuild it (Set up this computer, then Build the GenoSuv container image) and run again."),
        (r"`q` is not defined|Script compilation failed",
         "The workflow code had a programming error (fixed in later versions). Update GenoSuv and run again; nothing from your data was affected."),
        (r"Transaction starting",
         "Building the container image stopped part-way, usually because the computer ran out of memory while unpacking. Close other programs, "
         "check the WSL memory limit in Set up this computer, and press Build again: it resumes from the cached steps."),
        (r"unable to allocate|MemoryError|Cannot allocate memory|Killed",
         "The computer ran out of memory. Lower the number of workers or CPUs in Settings, close other programs, and resume the run."),
    ]
    for rx, text in rules:
        if re.search(rx, msg or "", re.I):
            return text
    return ""


def _sec(id_, title, level, summary, blocks):
    return {"id": id_, "title": title, "level": level, "summary": summary, "blocks": blocks}


def _worst(levels) -> str:
    for l in LEVELS:
        if l in levels:
            return l
    return "info"


# ---------------------------------------------------------------- sections
def _overview(run: Path, st: dict, issues: list) -> dict:
    cfg = st.get("cfg") or {}
    hist = st.get("history") or []
    starts = [h["started"] for h in hist if h.get("started")] or ([st["started"]] if st.get("started") else [])
    started = min(starts) if starts else None
    fin = st.get("finished")
    state = st.get("state") or ("not started" if not st else "unknown")
    P = _json(run / "params_used.json") or {}
    method = P.get("demux_method", "local")
    level = {"done": "ok", "running": "info", "failed": "bad", "cancelled": "warn", "interrupted": "warn"}.get(state, "info")
    mode = {"check": "check files only", "pilot": "quick test (first tiles)", "full": "full run"}.get(cfg.get("mode"), cfg.get("mode") or cfg.get("kind") or "-")
    tiles = [
        {"label": "Status", "value": state, "level": level},
        {"label": "Run type", "value": mode},
        {"label": "Splitting", "value": {"local": "this computer", "basespace": "Illumina BaseSpace", "both": "both + comparison"}.get(method, method)},
        {"label": "Attempts", "value": len(hist) or (1 if st else 0)},
        {"label": "Wall time", "value": dur((fin or time.time()) - started) if started and (fin or state == "running") else "-"},
        {"label": "Attention items", "value": sum(1 for i in issues if i["level"] in ("bad", "warn")), "level": "warn" if any(i["level"] in ("bad", "warn") for i in issues) else "ok"},
    ]
    kv = [["Run folder", str(run)], ["Sequencing run folder", cfg.get("run_dir", "-")], ["Started", when(started)], ["Last finished", when(fin)],
          ["GenoSuv", __version__], ["Python", platform.python_version()], ["System", f"{platform.system()} {platform.release()}"]]
    try:
        import numpy
        kv.append(["numpy", numpy.__version__])
    except ImportError:
        pass
    return _sec("overview", "Overview", level, f"{state}: {mode}", [{"type": "metrics", "items": tiles}, {"type": "kv", "items": kv}])


def _attention(issues: list) -> dict:
    if not issues:
        return _sec("attention", "Needs attention", "ok", "nothing to flag", [{"type": "text", "text": "No problems or warnings were found in this run's outputs."}])
    order = {l: i for i, l in enumerate(LEVELS)}
    items = sorted(issues, key=lambda i: order[i["level"]])
    bad = sum(1 for i in items if i["level"] == "bad")
    warn = sum(1 for i in items if i["level"] == "warn")
    return _sec("attention", "Needs attention", "bad" if bad else "warn" if warn else "info", f"{bad} problem(s), {warn} warning(s), {len(items) - bad - warn} note(s)",
                [{"type": "list", "items": items}])


def _same(a, b) -> bool:
    """Equal as written, or equal as numbers (a default of 0 and a saved 0.0 are the same setting)."""
    if str(a) == str(b):
        return True
    try:
        return float(a) == float(b) and not isinstance(a, bool) and not isinstance(b, bool)
    except (TypeError, ValueError):
        return False


def _settings(run: Path, issues: list) -> dict:
    P = _json(run / "params_used.json")
    if not P:
        return _sec("settings", "Settings used", "skipped", "not recorded", [{"type": "text", "text": "No settings were recorded for this run."}])
    try:
        from .wizard import PARAM_BY_ID
        default = {k: v["default"] for k, v in PARAM_BY_ID.items()}
    except Exception:  # noqa: BLE001
        default = {}
    rows, changed = [], 0
    for k, v in P.items():
        d = default.get(k)
        ch = d is not None and not _same(v, d)
        changed += ch
        rows.append([k, v if v != "" else "(blank)", d if d != "" else "(blank)", "changed" if ch else ""])
    rows.sort(key=lambda r: (r[3] == "", r[0]))
    return _sec("settings", "Settings used", "info", f"{len(P)} settings, {changed} changed from the defaults",
                [{"type": "table", "columns": ["Setting", "Value used", "Default", ""], "rows": rows}])


def _timeline(run: Path, st: dict, slog_dir: Path | None, issues: list) -> dict:
    hist = st.get("history") or []
    if not hist:
        return _sec("timeline", "Timeline", "skipped", "no attempts recorded", [{"type": "text", "text": "This run has not been started from the setup window yet."}])
    blocks, lv = [], []
    for n, h in enumerate(hist, 1):
        state = h.get("state", "?")
        lv.append({"done": "ok", "running": "info", "failed": "bad", "cancelled": "warn", "interrupted": "warn"}.get(state, "info"))
        steps = h.get("steps") or []
        rows = [[s.get("title", ""), when(s.get("started")), dur((s.get("finished") or 0) - (s.get("started") or 0)) if s.get("finished") else "running",
                 "ok" if s.get("rc") == 0 else ("running" if s.get("rc") is None else f"exit {s['rc']}")] for s in steps]
        blocks.append({"type": "kv", "items": [[f"Attempt {n}", f"{state} · started {when(h.get('started'))} · {dur((h.get('finished') or time.time()) - h['started']) if h.get('started') else '-'}", lv[-1]]]})
        if rows:
            blocks.append({"type": "table", "columns": ["Step", "Started", "Duration", "Result"], "rows": rows})
        if state in ("failed", "interrupted", "cancelled"):
            msg = _failure_tail(slog_dir, h.get("job"))
            why = explain_failure(msg)
            later_ok = any(x.get("state") == "done" for x in hist[n:])
            level = "info" if later_ok else ("bad" if state == "failed" else "warn")
            issues.append({"level": level, "text": f"Attempt {n} {state}" + (f" during '{h.get('step')}'" if h.get("step") else "")
                           + (" (resolved: a later attempt completed)" if later_ok else "") + (": " + why if why else (": " + msg if msg else ""))})
            if later_ok:
                lv[-1] = "info"
            if msg:
                blocks.append({"type": "text", "text": msg, "mono": True})
            if why:
                blocks.append({"type": "text", "text": why})
    return _sec("timeline", "Timeline", _worst(lv), f"{len(hist)} attempt(s); last: {hist[-1].get('state')}", blocks)


def _failure_tail(slog_dir: Path | None, job: str | None) -> str:
    if not slog_dir or not job:
        return ""
    safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in job)
    t = _text(slog_dir / "job_logs" / f"{safe}.log", 6000)
    lines = [l for l in t.splitlines() if l.strip()]
    err = [l for l in lines if re.search(r"error|failed|refus|license|exception|not found|denied", l, re.I)]
    return " | ".join((err or lines)[-3:])[:600]


def _inputs(run: Path, issues: list) -> dict:
    prep = run / "prepare"
    if not prep.exists():
        return _sec("inputs", "Inputs: sample sheet and metadata", "skipped", "not run", [{"type": "text", "text": "The files check has not run for this folder."}])
    blocks, lv = [], []
    iss = [l.strip() for l in _text(prep / "samplesheet_issues.txt").splitlines() if l.strip()]
    if iss:
        items = []
        codes = {m.group(1) for m in (_SHEET_CODE.match(l) for l in iss) if m}
        fixed_codes = _repaired_sheet_codes(run, codes)
        for l in iss:
            level = "bad" if l.upper().startswith("ERROR") else "warn" if l.upper().startswith("WARN") else "info"
            m = _SHEET_CODE.match(l)
            if m and m.group(1) in fixed_codes:
                items.append({"level": "info", "text": "Repaired automatically (prepare/SampleSheet.fixed.csv is the sheet that runs): " + l})
                continue
            items.append({"level": level, "text": l})
            if level in ("bad", "warn"):
                issues.append({"level": "warn", "text": "Sample sheet: " + l[:200]})
        lv += [i["level"] for i in items]
        blocks.append({"type": "list", "items": items})
    elif (prep / "samplesheet_issues.txt").exists():
        blocks.append({"type": "text", "text": "The sample sheet passed every check."})
    else:
        # No issues file means the validator never wrote one, which is not the same as a clean sheet.
        lv.append("warn")
        blocks.append({"type": "text", "text": "No sample-sheet check results were found for this run "
                                               "(prepare/samplesheet_issues.txt is missing): the sheet has "
                                               "NOT been shown to be clean."})
        issues.append({"level": "warn", "text": "Sample-sheet validation results are missing: the sheet was "
                                                "not verified for this run."})
    cw = _read_tsv(prep / "crosswalk.tsv")
    if cw:
        c = Counter(r.get("match", "") for r in cw)
        unm = c.get("none", 0)
        meta_n = len(_read_tsv(prep / "metadata.clean.tsv"))
        blocks.append({"type": "metrics", "items": [
            {"label": "Sheet sample IDs", "value": len(cw)}, {"label": "Matched to metadata", "value": len(cw) - unm, "level": "ok"},
            {"label": "No metadata match", "value": unm, "level": "warn" if unm else "ok"}, {"label": "Metadata rows", "value": meta_n},
            {"label": "Fuzzy/canonical matches", "value": c.get("fuzzy", 0) + c.get("canonical", 0), "hint": "review manually"}]})
        if unm:
            lv.append("warn")
            issues.append({"level": "warn", "text": f"{unm} sample ID(s) in the sample sheet have no metadata row (see prepare/crosswalk.tsv)."})
    mq = _read_tsv(prep / "metadata_qc.tsv")
    if mq:
        blocks.append({"type": "table", "columns": list(mq[0].keys()), "rows": [list(r.values()) for r in mq[:30]], "note": f"{len(mq)} metadata consistency finding(s)"})
        lv.append("warn")
    return _sec("inputs", "Inputs: sample sheet and metadata", _worst(lv) if lv else "ok", f"{len(iss)} sample-sheet finding(s)", blocks)


def _side_metrics(side: dict, name: str, summ: dict | None, issues: list) -> list:
    """Blocks describing one demultiplexer's output (ours or Illumina's) from its report files."""
    blocks = []
    samples = side.get("samples", {})
    tot_assigned = sum(s["reads"] for s in samples.values())
    und = side.get("und")
    total = side.get("total") or (tot_assigned + (und or 0))
    zero = [k for k, v in samples.items() if v["reads"] == 0]
    low = [k for k, v in samples.items() if 0 < v["reads"] < 1000]
    pu = 100 * und / total if (und is not None and total) else None
    perf = sum(s["perfect"] for s in samples.values())
    one = sum(s["one"] for s in samples.values())
    tiles = [{"label": "Clusters passing filter", "value": f"{total:,}" if total else "-"}, {"label": "Assigned to samples", "value": f"{tot_assigned:,}"},
             {"label": "Undetermined", "value": "-" if pu is None else f"{pu:.2f}%", "level": "bad" if pu and pu > 25 else "warn" if pu and pu > 10 else "ok"},
             {"label": "Samples with reads", "value": f"{len(samples) - len(zero)} of {len(samples)}"},
             {"label": "Perfect index", "value": f"{100 * perf / tot_assigned:.2f}%" if tot_assigned and (perf + one) else "-"},
             {"label": "One mismatch", "value": f"{100 * one / tot_assigned:.2f}%" if tot_assigned and (perf + one) else "-"}]
    q = side.get("quality") or {}
    y = sum(v["yield"] for v in q.values())
    if y:
        q30 = 100 * sum(v["q30"] for v in q.values()) / y
        tiles += [{"label": "% bases >= Q30", "value": f"{q30:.2f}%", "level": "warn" if q30 < 80 else "ok"},
                  {"label": "Mean quality", "value": f"{sum(v['qsum'] for v in q.values()) / y:.2f}"}]
        if q30 < 80:
            issues.append({"level": "warn", "text": f"{name}: only {q30:.1f}% of bases are Q30 or better."})
    if side.get("hop") is not None and tot_assigned:
        hp = 100 * side["hop"] / (tot_assigned + side["hop"])
        tiles.append({"label": "Index hopping", "value": f"{hp:.3f}%", "hint": f"{side['hop']:,} reads", "level": "warn" if hp > 0.5 else "ok"})
        if hp > 0.5:
            issues.append({"level": "warn", "text": f"{name}: {hp:.2f}% of reads carry the i7 of one sample and the i5 of another (index hopping): treat rare pathogen calls in low-read samples with care."})
    blocks.append({"type": "metrics", "items": tiles})
    if pu is not None and pu > 10:
        issues.append({"level": "bad" if pu > 25 else "warn", "text": f"{name}: {pu:.1f}% of passing-filter reads could not be assigned to a sample (see unknown barcodes below)."})
    if zero:
        lvl, txt = _note_for_pilot(_RUN, "warn", f"{name}: {len(zero)} sample(s) received no reads" + (": " + ", ".join(zero[:8]) + ("…" if len(zero) > 8 else "") if len(zero) <= 40 else "") + ".")
        issues.append({"level": lvl, "text": txt})
    if low:
        issues.append({"level": "info", "text": f"{name}: {len(low)} sample(s) have fewer than 1,000 reads."})
    if side.get("unknown"):
        blocks.append({"type": "table", "columns": ["Index 1", "Index 2", "Reads", "% of unknown"],
                       "rows": [[a, b, f"{n:,}", f"{100 * n / und:.1f}%" if und else "-"] for n, a, b in side["unknown"][:10]], "note": "most frequent unassigned index pairs (poly-G = a dark index cycle, a typical cause)"})
    if samples:
        ranked = sorted(samples.items(), key=lambda kv: kv[1]["reads"])
        rows = [[k, f"{v['reads']:,}", f"{100 * v['perfect'] / v['reads']:.1f}%" if v["reads"] and (v["perfect"] + v["one"]) else "-"] for k, v in ranked[:8]]
        rows += [["…", "", ""]] + [[k, f"{v['reads']:,}", f"{100 * v['perfect'] / v['reads']:.1f}%" if v["reads"] and (v["perfect"] + v["one"]) else "-"] for k, v in ranked[-5:][::-1]]
        blocks.append({"type": "table", "columns": ["Sample", "Reads", "Perfect index"], "rows": rows, "note": f"lowest 8 and highest 5 of {len(samples)} samples"})
    if summ and summ.get("lanes"):
        blocks.append({"type": "table", "columns": ["Lane", "PF clusters", "Assigned", "Undetermined", "% Q30", "Hopped"],
                       "rows": [[ln, f"{v['pf_clusters']:,}", f"{v['assigned']:,}", f"{v['pct_undetermined']}%", f"{v['pct_q30']}%", f"{v['hopped_reads']:,}"] for ln, v in summ["lanes"].items()]})
    return blocks


def _demux_local(run: Path, issues: list) -> dict:
    from . import demuxcompare as C
    d = run / "fastq"
    if not (d / "demux_stats.tsv").exists() and not (d / "Reports").exists():
        return _sec("demux_local", "Splitting reads: this computer", "skipped", "not run", [{"type": "text", "text": "The local demultiplexer has not produced output for this run."}])
    side = C.load_side(d)
    summ = _json(d / "Reports" / "demux_run_summary.json")
    blocks = _side_metrics(side, "Local demultiplexer", summ, issues)
    kv = []
    for line in _text(d / "demux_summary.txt").splitlines()[:14]:
        if "\t" in line:
            k, v = line.split("\t", 1)
            kv.append([k.replace("_", " "), v])
    if kv:
        blocks.append({"type": "kv", "items": kv})
    files = sorted(p.name for p in (d / "Reports").glob("*") if p.is_file()) if (d / "Reports").exists() else []
    if files:
        blocks.append({"type": "text", "text": "Report files: " + ", ".join(files)})
    lv = "ok" if side["samples"] else "warn"
    return _sec("demux_local", "Splitting reads: this computer", lv, f"{len(side['samples'])} samples, {side.get('total') or 0:,} clusters", blocks)


def _demux_illumina(run: Path, issues: list) -> dict:
    from . import demuxcompare as C
    d = run / "fastq_basespace"
    stt = _json(d / "basespace_state.json") if d.exists() else None
    if not stt and not d.exists():
        return _sec("demux_illumina", "Splitting reads: Illumina BaseSpace", "skipped", "not used", [{"type": "text", "text": "BaseSpace demultiplexing was not requested for this run."}])
    blocks, lv = [], "info"
    if stt:
        stages = ["upload", "sheet", "launch", "wait", "download", "normalise"]
        done = stt.get("done", {})
        blocks.append({"type": "kv", "items": [[s, done.get(s, "pending"), "ok" if done.get(s) else "info"] for s in stages] +
                       [["BaseSpace run id", stt.get("run_id") or "-"], ["BCL Convert app session", stt.get("appsession_id") or "-"],
                        ["BCL Convert version", (stt.get("app") or {}).get("version", "-")]]})
        lv = "ok" if done.get("download") else "info"
        le = stt.get("last_error")
        if le and not done.get("normalise"):
            lv = "bad"
            fnd = le.get("findings") or []
            issues.append({"level": "bad", "text": f"BaseSpace stopped at '{le.get('stage')}': {le.get('message')}"
                           + (f" -> {fnd[0]['title']}. {fnd[0]['fix']}" if fnd else "")})
            blocks.append({"type": "list", "items": [{"level": "bad", "text": f"{f['title']}: {f['fix']}"} for f in fnd] or
                           [{"level": "bad", "text": str(le.get("message"))}]})
        dg = stt.get("diagnosis")
        if dg and (dg.get("log_lines") or dg.get("findings")):
            blocks.append({"type": "kv", "items": [["Failed session", f"{dg.get('id', '-')} ({dg.get('execution_status', '-')}: {dg.get('summary', '')})", "bad"]]})
            if dg.get("log_lines"):
                blocks.append({"type": "text", "text": "\n".join(dg["log_lines"][-8:]), "mono": True})
        if not done.get("launch") and done.get("sheet"):
            issues.append({"level": "warn", "text": "BaseSpace: BCL Convert has not been launched yet (if it asked for a license, accept it at the link in the run log, then Resume)."})
    side = C.load_side(d)
    if "Demultiplex_Stats.csv" in side["files"]:
        blocks += _side_metrics(side, "Illumina BCL Convert", None, issues)
        lv = "ok"
    return _sec("demux_illumina", "Splitting reads: Illumina BaseSpace", lv, "reports downloaded" if lv == "ok" else "in progress or not finished", blocks)


def _comparison(run: Path, issues: list) -> dict:
    c = _json(run / "compare" / "demux_comparison.json")
    if not c:
        return _sec("comparison", "Comparison: local vs Illumina", "skipped", "not run", [{"type": "text", "text": "Run 'both' to compare the two demultiplexers."}])
    lvmap = {"AGREE": "ok", "REVIEW": "warn", "INCOMPLETE": "warn", "DIFFERENT": "bad"}
    lv = lvmap.get(c.get("verdict"), "info")
    if lv != "ok":
        issues.append({"level": lv, "text": f"Demultiplexer comparison verdict: {c.get('verdict')}. {c.get('verdict_text', '')}"})
    sym = {"pass": "ok", "warn": "warn", "fail": "bad", "skipped": "skipped", "info": "info"}
    rows = [[x["name"], x["status"].upper(), x["value"], x["threshold"]] for x in c.get("checks", [])]
    blocks = [{"type": "metrics", "items": [{"label": "Verdict", "value": c.get("verdict"), "level": lv}, {"label": "Samples compared", "value": c.get("n_both")},
                                           {"label": "Assigned reads, local vs Illumina", "value": f"{c.get('total_local', 0):,} / {c.get('total_illumina', 0):,}"},
                                           {"label": "Difference", "value": f"{c.get('total_pct_diff')}%"}]},
              {"type": "table", "columns": ["Check", "Result", "Measured", "Threshold"], "rows": rows, "levels": [sym.get(x["status"], "info") for x in c.get("checks", [])]}]
    cmp_rows = _read_tsv(run / "compare" / "demux_comparison.tsv")
    cmp_rows = sorted([r for r in cmp_rows if r.get("pct_diff") not in ("", None)], key=lambda r: -abs(_num(r["pct_diff"])))[:10]
    if cmp_rows:
        blocks.append({"type": "table", "columns": ["Sample", "Local", "Illumina", "Diff", "% diff"], "rows": [[r["sample"], r["local"], r["illumina"], r["diff"], r["pct_diff"]] for r in cmp_rows], "note": "10 samples with the largest difference"})
    return _sec("comparison", "Comparison: local vs Illumina", lv, f"{c.get('verdict')}: {sum(1 for x in c.get('checks', []) if x['status'] == 'pass')} of {len(c.get('checks', []))} checks pass", blocks)


def _pipeline(run: Path, issues: list) -> dict:
    res = run / "results"
    tab = next((p for p in (res / "11_summary" / "sample_table.tsv", res / "sample_table.tsv") if p.exists()), None)
    if not res.exists() or not tab:
        return _sec("pipeline", "Pipeline results", "skipped", "not run", [{"type": "text", "text": "The analysis pipeline has not produced a sample table for this run."}])
    rows = _read_tsv(tab)
    c_res = Counter(r.get("result", "") or "unknown" for r in rows)
    c_gs = Counter(r.get("genome_status", "") or "-" for r in rows)
    c_lin = Counter(r.get("lineage", "") or "-" for r in rows if r.get("genome_status") in ("PASS", "PARTIAL"))
    comp = [_comp(r) for r in rows if r.get("result") == "POSITIVE"]
    comp.sort()
    med = comp[len(comp) // 2] if comp else None
    pos = [r for r in rows if r.get("result") == "POSITIVE"]
    ok90 = sum(1 for r in pos if _comp(r) >= 0.9)
    tiles = [{"label": "Samples in table", "value": len(rows)}, {"label": "PCR-positive", "value": c_res.get("POSITIVE", 0)},
             {"label": "PCR-negative", "value": c_res.get("NEGATIVE", 0)}, {"label": "Genomes passing QC", "value": c_gs.get("PASS", 0), "level": "ok" if c_gs.get("PASS") else "warn"},
             {"label": "Positives >= 90% complete", "value": f"{ok90} of {len(pos)}" if pos else "-"}, {"label": "Median completeness (positives)", "value": f"{100 * med:.1f}%" if med is not None else "-"}]
    blocks = [{"type": "metrics", "items": tiles},
              {"type": "table", "columns": ["PCR result", "Genome status", "Samples"], "rows": sorted([[r_, g_, n] for (r_, g_), n in Counter((r.get("result") or "unknown", r.get("genome_status") or "-") for r in rows).items()])}]
    if c_lin:
        blocks.append({"type": "table", "columns": ["Lineage", "Genomes"], "rows": [[k, v] for k, v in c_lin.most_common(12)],
                       "note": "curated lineage calls only (Nextclade/CLASV or a curated panel)"})
    c_grp = Counter(r.get("ref_group", "") or "-" for r in rows if r.get("genome_status") in ("PASS", "PARTIAL"))
    if c_grp and set(c_grp) != {"-"}:
        blocks.append({"type": "table", "columns": ["Nearest-reference group (NOT a lineage)", "Genomes"],
                       "rows": [[k, v] for k, v in c_grp.most_common(12)],
                       "note": "data-driven panel groups; do not report these as LASV lineages"})
    if pos and ok90 < 0.5 * len(pos):
        lvl, txt = _note_for_pilot(run, "warn", f"Only {ok90} of {len(pos)} PCR-positive samples reached 90% genome completeness: the run may be too shallow (a quick test uses a fraction of the reads).")
        issues.append({"level": lvl, "text": txt})
    links = [p.name for p in (res / "genosuv_report.html", res / "dashboard.html", res / "27_quarto" / "report.html", res / "multiqc_report.html", res / "02_qc" / "multiqc_report.html") if p.exists()]
    if links:
        blocks.append({"type": "text", "text": "Full pipeline report: " + ", ".join(links)})
    # The section level reflects the results, not the mere existence of a table.
    lv = "ok"
    if not c_gs.get("PASS"):
        lv = "info" if _is_pilot(run) else "warn"
        lvl, txt = _note_for_pilot(run, "warn", "No genome passed QC in this run: downstream phylogenetics, "
                                                "clusters and diversity have no sample data to work with.")
        issues.append({"level": lvl, "text": txt})
    elif pos and ok90 < 0.5 * len(pos):
        lv = "warn"
    status = next((p for p in (res / "07_phylo" / "tree_input_status.tsv",) if p.exists()), None)
    if status:
        st = _read_tsv(status)
        if st and not any(str(r.get("built")) == "1" for r in st):
            lv = "warn"
            blocks.append({"type": "text", "text": "No phylogenetic tree was built: "
                                                   + "; ".join(r.get("reason", "") for r in st)})
    return _sec("pipeline", "Pipeline results", lv, f"{len(rows)} samples; {c_gs.get('PASS', 0)} genomes pass QC", blocks)


def _files(run: Path) -> dict:
    rows = []
    try:
        for p in sorted(run.iterdir(), key=lambda p: (not p.is_dir(), p.name.lower())):
            if p.name.startswith(".") or p.name in ("session_report.html", "session_report.json"):
                continue
            if p.is_dir():
                n = sz = 0
                for q in p.rglob("*"):
                    if q.is_file():
                        n += 1
                        sz += q.stat().st_size
                        if n >= 20000:
                            break
                rows.append([p.name + "/", f"{n}{'+' if n >= 20000 else ''} files", human(sz)])
            else:
                rows.append([p.name, "file", human(p.stat().st_size)])
    except OSError:
        pass
    return _sec("files", "Files", "info", f"{len(rows)} items", [{"type": "table", "columns": ["Name", "Contents", "Size"], "rows": rows}])


# ---------------------------------------------------------------- assembly and output
def build(run_dir: str | Path, jobs_dir: Path | None = None) -> dict:
    global _RUN
    run = Path(run_dir)
    _RUN = run
    st = _json(run / "run_state.json") or {}
    issues: list = []
    sections = [_timeline(run, st, jobs_dir, issues), _inputs(run, issues), _demux_local(run, issues), _demux_illumina(run, issues),
                _comparison(run, issues), _pipeline(run, issues), _settings(run, issues), _files(run)]
    head = [_overview(run, st, issues), _attention(issues)]
    secs = head + sections
    rep = {"run": run.name, "generated": time.time(), "generated_text": when(time.time()), "state": st.get("state") or "not started",
           "version": __version__, "issues": issues, "sections": secs,
           "summary": {"state": st.get("state") or "not started", "problems": sum(1 for i in issues if i["level"] == "bad"),
                       "warnings": sum(1 for i in issues if i["level"] == "warn"), "verdict": (_json(run / "compare" / "demux_comparison.json") or {}).get("verdict")}}
    return rep


def summary_text(rep: dict) -> str:
    lines = [f"GenoSuv run report: {rep['run']}  ({rep['generated_text']})", f"Status: {rep['state']}"]
    for s in rep["sections"]:
        lines.append(f"- {s['title']}: [{s['level']}] {s['summary']}")
    iss = [i for i in rep["issues"] if i["level"] in ("bad", "warn")]
    if iss:
        lines.append("Needs attention:")
        lines += [f"  * ({i['level']}) {i['text']}" for i in iss[:20]]
    return "\n".join(lines)


CSS = """:root{--bg:#f6f7f9;--fg:#1c2330;--card:#fff;--line:#dde1e8;--mut:#5a6577;--ok:#1b7a3a;--warn:#9a6700;--bad:#b3261e;--info:#14529e}
@media (prefers-color-scheme:dark){:root{--bg:#10151c;--fg:#e4e8ee;--card:#18202b;--line:#2c3746;--mut:#9aa7b8;--ok:#58c27d;--warn:#e3b341;--bad:#ff8a80;--info:#8ab8e6}}
body{margin:0;background:var(--bg);color:var(--fg);font:15px system-ui,sans-serif}main{max-width:1000px;margin:0 auto;padding:18px 16px}
h1{font-size:20px;margin:0 0 4px}.mut{color:var(--mut);font-size:13px}details.sec{background:var(--card);border:1px solid var(--line);border-radius:10px;margin:10px 0}
details.sec>summary{cursor:pointer;padding:11px 16px;display:flex;gap:10px;align-items:center;list-style:none}details.sec>summary::-webkit-details-marker{display:none}
details.sec>summary:before{content:'\\25B8';color:var(--mut)}details.sec[open]>summary:before{content:'\\25BE'}.sb{padding:4px 16px 14px}
.dot{width:10px;height:10px;border-radius:50%;flex:none}.ok{background:var(--ok)}.warn{background:var(--warn)}.bad{background:var(--bad)}.info{background:var(--info)}.skipped{background:var(--mut)}
.tl{font-weight:600}.sm{color:var(--mut);font-size:13px;flex:1}table{width:100%;border-collapse:collapse;margin:6px 0}td,th{border-bottom:1px solid var(--line);padding:5px 8px;text-align:left;font-size:13px;vertical-align:top}th{color:var(--mut);font-weight:600}
.mt{display:grid;grid-template-columns:repeat(auto-fill,minmax(150px,1fr));gap:8px;margin:6px 0}.mt div{border:1px solid var(--line);border-radius:8px;padding:8px 10px}.mt b{display:block;font-size:17px}.mt span{color:var(--mut);font-size:12px}
.mt .l-ok b{color:var(--ok)}.mt .l-warn b{color:var(--warn)}.mt .l-bad b{color:var(--bad)}ul.is{list-style:none;padding:0;margin:6px 0}ul.is li{display:flex;gap:8px;padding:4px 0}pre{background:#0f1722;color:#d8e1ee;padding:8px;border-radius:6px;overflow:auto;font-size:12px;white-space:pre-wrap}
.lv-ok{color:var(--ok)}.lv-warn{color:var(--warn)}.lv-bad{color:var(--bad)}"""


def _esc(x) -> str:
    return html.escape(str(x))


def _block_html(b: dict) -> str:
    t = b["type"]
    if t == "metrics":
        return '<div class="mt">' + "".join(f'<div class="l-{_esc(i.get("level", ""))}"><b>{_esc(i["value"])}</b><span>{_esc(i["label"])}{" · " + _esc(i["hint"]) if i.get("hint") else ""}</span></div>' for i in b["items"]) + "</div>"
    if t == "kv":
        return "<table>" + "".join(f'<tr><th>{_esc(k[0])}</th><td class="lv-{_esc(k[2]) if len(k) > 2 else ""}">{_esc(k[1])}</td></tr>' for k in b["items"]) + "</table>"
    if t == "table":
        lv = b.get("levels") or []
        head = "<tr>" + "".join(f"<th>{_esc(c)}</th>" for c in b["columns"]) + "</tr>"
        body = "".join("<tr>" + "".join(f'<td class="{("lv-" + lv[i]) if lv and j == 1 else ""}">{_esc(c)}</td>' for j, c in enumerate(r)) + "</tr>" for i, r in enumerate(b["rows"]))
        return f"<table>{head}{body}</table>" + (f'<div class="mut">{_esc(b["note"])}</div>' if b.get("note") else "")
    if t == "list":
        return '<ul class="is">' + "".join(f'<li><span class="dot {_esc(i["level"])}" style="margin-top:6px"></span><span>{_esc(i["text"])}</span></li>' for i in b["items"]) + "</ul>"
    if t == "text":
        return f"<pre>{_esc(b['text'])}</pre>" if b.get("mono") else f"<p>{_esc(b['text'])}</p>"
    return ""


def render_html(rep: dict) -> str:
    out = [f"<!doctype html><html lang=en><head><meta charset=utf-8><meta name=viewport content='width=device-width,initial-scale=1'><title>GenoSuv run report: {_esc(rep['run'])}</title><style>{CSS}</style></head><body><main>",
           f"<h1>Run report: {_esc(rep['run'])}</h1><div class=mut>Generated {_esc(rep['generated_text'])} by GenoSuv {_esc(rep['version'])}. Contains patient-level information: share carefully.</div>",
           '<p><button onclick="document.querySelectorAll(\'details.sec\').forEach(d=>d.open=true)">Expand all</button> <button onclick="document.querySelectorAll(\'details.sec\').forEach(d=>d.open=false)">Collapse all</button></p>']
    for s in rep["sections"]:
        op = " open" if s["level"] in ("bad", "warn") or s["id"] in ("overview", "attention") else ""
        out.append(f'<details class="sec"{op}><summary><span class="dot {_esc(s["level"])}"></span><span class="tl">{_esc(s["title"])}</span><span class="sm">{_esc(s["summary"])}</span></summary><div class="sb">'
                   + "".join(_block_html(b) for b in s["blocks"]) + "</div></details>")
    out.append("</main></body></html>")
    return "".join(out)


def write(run_dir: str | Path, jobs_dir: Path | None = None) -> dict:
    """Build the report and save session_report.json / session_report.html in the run folder."""
    run = Path(run_dir)
    rep = build(run, jobs_dir)
    (run / "session_report.json").write_text(json.dumps(rep, indent=1, default=str), encoding="utf-8")
    (run / "session_report.html").write_text(render_html(rep), encoding="utf-8")
    return rep
