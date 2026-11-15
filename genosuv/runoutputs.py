"""A finished (or running) run's outputs, organised by the pipeline step that made them, for the Run tab.

Each step that left a folder is listed with the program that wrote it, its files, and a primary output (its report) that opens as a tab in the workspace.
Every file says what it is, whether it can open in a tab, and which outside viewers (AliView, FigTree, TreeViewer, IGV) can open it.
Only names, sizes and kinds are listed: no file is read here.
"""
from __future__ import annotations

import os
from pathlib import Path

from . import viewers
from .dashboard.interp.provenance import STEP_OF

TEXT = {".tsv", ".csv", ".txt", ".json", ".md", ".log", ".yml", ".yaml", ".xml", ".bed", ".gff", ".gtf"}
MAX_FILES_PER_STEP = 60
MAX_SCAN_PER_STEP = 3000
MAX_DEPTH = 3
SKIP_DIRS = {"work", "nfwork", ".nextflow", "reads", "fastq", "consensus"}      # heavy or private inputs: not listed as outputs
TAB_MAX_BYTES = 25_000_000                                                          # a file larger than this is not offered as a workspace tab

RUN_LEVEL = [("prepare", "Sample sheet and metadata check", "GenoSuv"), ("demux", "Split reads by sample", "GenoSuv demultiplexer or BCL Convert")]


def _kind(name: str) -> str:
    n = name.lower()
    ext = Path(n).suffix
    if ext in (".html", ".htm"):
        return "report"
    if ext in (".tsv", ".csv"):
        return "table"
    if ext in TEXT:
        return "text"
    return viewers.kind_of(n) or "file"


def _order(f: dict) -> tuple:
    return ({"report": 0, "table": 1, "text": 2, "sequence": 3, "tree": 3}.get(f["kind"], 4), f["path"])


def _scan(folder: Path, run: Path) -> tuple:
    files, total, scanned = [], 0, 0
    base_depth = len(folder.parts)
    for root, dirs, names in os.walk(folder):
        dirs[:] = sorted(d for d in dirs if not d.startswith(".") and d not in SKIP_DIRS)
        if len(Path(root).parts) - base_depth >= MAX_DEPTH:
            dirs[:] = []
        for n in sorted(names):
            if n.startswith("."):
                continue
            scanned += 1
            if scanned > MAX_SCAN_PER_STEP:
                break
            p = Path(root) / n
            try:
                size = p.stat().st_size
            except OSError:
                continue
            total += size
            kind = _kind(n)
            files.append({"path": p.relative_to(run).as_posix(), "name": n, "bytes": size, "kind": kind,
                          "tab": kind in ("report", "table", "text") and size <= TAB_MAX_BYTES,
                          "viewers": viewers.tools_for(n) if kind in ("sequence", "tree", "bam", "vcf") else []})
        if scanned > MAX_SCAN_PER_STEP:
            break
    return files, total


def _primary(files: list):
    """The step's report: an HTML page first, else a summary/status table, else the first table."""
    for pred in (lambda f: f["kind"] == "report", lambda f: f["tab"] and any(w in f["name"].lower() for w in ("summary", "status", "report")),
                 lambda f: f["tab"] and f["kind"] == "table"):
        for f in files:
            if pred(f):
                return {"path": f["path"], "name": f["name"], "kind": f["kind"]}
    return None


def _step(sid: str, title: str, program: str, folder: Path, run: Path, run_level: bool = False) -> dict | None:
    files, total = _scan(folder, run) if folder.is_dir() else ([], 0)
    if not files:
        return None
    files.sort(key=_order)
    prim = _primary(files)
    shown = files[:MAX_FILES_PER_STEP]
    return {"id": sid, "title": title, "program": program, "folder": folder.relative_to(run).as_posix(), "n_files": len(files), "bytes": total,
            "more": max(0, len(files) - len(shown)), "primary": prim, "files": shown}


def outputs(run: Path) -> dict:
    """{'steps': [...]} for one run folder, in pipeline order: prepare, demultiplex, then results/00_ .. 29_, then the run-level reports."""
    run = Path(run)
    steps = []
    for sid, title, prog in RUN_LEVEL:
        s = _step(sid, title, prog, run / sid, run)
        if s:
            steps.append(s)
    res = run / "results"
    if res.is_dir():
        for d in sorted(p for p in res.iterdir() if p.is_dir() and not p.name.startswith(".") and p.name not in SKIP_DIRS):
            title, prog = STEP_OF.get(d.name, (d.name, ""))
            s = _step(d.name, title or d.name, prog, d, run)
            if s:
                steps.append(s)
        top = [f for f in sorted(res.iterdir()) if f.is_file() and not f.name.startswith(".")]
    else:
        top = []
    top += [f for f in (run / "session_report.html", run / "genosuv_report.html") if f.is_file()]
    if top:
        files = []
        for p in top:
            kind = _kind(p.name)
            size = p.stat().st_size
            files.append({"path": p.relative_to(run).as_posix(), "name": p.name, "bytes": size, "kind": kind, "tab": kind in ("report", "table", "text") and size <= TAB_MAX_BYTES,
                          "viewers": viewers.tools_for(p.name) if kind in ("sequence", "tree", "bam", "vcf") else []})
        files.sort(key=_order)
        steps.append({"id": "_run", "title": "Run reports and tables", "program": "GenoSuv", "folder": "results", "n_files": len(files), "bytes": sum(f["bytes"] for f in files),
                      "more": 0, "primary": _primary(files), "files": files[:MAX_FILES_PER_STEP]})
    return {"run": run.name, "steps": steps}
