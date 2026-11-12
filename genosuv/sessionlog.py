"""Persistent session log + working-folder tree for the web UI.

Everything lives under <working folder>/.genosuv/ (git-ignored with runs/):
  session_log.jsonl   one JSON event per line (server start/stop, job start/end, cancel)
  session_log.txt     the same events, human-readable
  job_logs/<job>.log  full console output of every finished job
  folder_tree.txt     text snapshot of the working folder (refreshed on start and after each job)

Only operational facts are logged (what ran, when, how it ended, which folders). No sample identifiers or file contents.
"""
from __future__ import annotations

import json
import os
import threading
import time
from pathlib import Path

HIDDEN = (".",)


def _human(n: int) -> str:
    for u in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or u == "TB":
            return f"{n:.0f} {u}" if u == "B" else f"{n:.1f} {u}"
        n /= 1024
    return f"{n} B"


def dir_size(p: Path, limit: int = 20000) -> int:
    """Total bytes below p (stops after `limit` files to stay fast on huge folders)."""
    total = n = 0
    for dp, _, fs in os.walk(p):
        for f in fs:
            try:
                total += os.path.getsize(os.path.join(dp, f))
            except OSError:
                pass
            n += 1
            if n >= limit:
                return total
    return total


def children(path: Path, max_entries: int = 300) -> dict:
    """One level of a folder for lazy tree expansion."""
    ents = []
    try:
        items = sorted(path.iterdir(), key=lambda c: (not c.is_dir(), c.name.lower()))
    except (PermissionError, FileNotFoundError):
        return {"entries": [], "more": 0}
    items = [c for c in items if not c.name.startswith(HIDDEN)]
    for c in items[:max_entries]:
        try:
            st = c.stat()
            isdir = c.is_dir()
            ents.append({"name": c.name, "dir": isdir, "size": 0 if isdir else st.st_size, "mtime": int(st.st_mtime),
                         "n": (sum(1 for _ in c.iterdir()) if isdir else 0)})
        except OSError:
            continue
    return {"entries": ents, "more": max(0, len(items) - max_entries)}


def render_tree(path: Path, depth: int = 3, max_entries: int = 60, _prefix: str = "") -> list[str]:
    lines = []
    ch = children(path, max_entries)
    ents = ch["entries"]
    for i, e in enumerate(ents):
        last = i == len(ents) - 1 and not ch["more"]
        branch = "└── " if last else "├── "
        label = e["name"] + ("/" if e["dir"] else f"  ({_human(e['size'])})")
        if e["dir"]:
            label += f"  [{e['n']} items]"
        lines.append(_prefix + branch + label)
        if e["dir"] and depth > 1:
            lines += render_tree(path / e["name"], depth - 1, max_entries, _prefix + ("    " if last else "│   "))
    if ch["more"]:
        lines.append(_prefix + f"└── … {ch['more']} more")
    return lines


class SessionLog:
    def __init__(self, root: Path):
        self.runs = Path(root)
        self.dir = self.runs / ".genosuv"
        (self.dir / "job_logs").mkdir(parents=True, exist_ok=True)
        self.jsonl, self.txt = self.dir / "session_log.jsonl", self.dir / "session_log.txt"
        self.session = time.strftime("%Y%m%d-%H%M%S")
        self.lock = threading.Lock()

    def event(self, kind: str, **kw):
        rec = {"t": time.strftime("%Y-%m-%d %H:%M:%S"), "session": self.session, "kind": kind, **kw}
        with self.lock:
            with open(self.jsonl, "a", encoding="utf-8") as f:
                f.write(json.dumps(rec) + "\n")
            detail = " ".join(f"{k}={v}" for k, v in kw.items())
            with open(self.txt, "a", encoding="utf-8") as f:
                f.write(f"{rec['t']}  [{self.session}] {kind:<10} {detail}\n")

    def tail(self, limit: int = 300) -> list[dict]:
        if not self.jsonl.exists():
            return []
        out = []
        for line in self.jsonl.read_text(encoding="utf-8", errors="replace").splitlines()[-limit:]:
            try:
                out.append(json.loads(line))
            except ValueError:
                pass
        return out

    def save_job_log(self, job_id: str, text: str):
        safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in job_id)
        (self.dir / "job_logs" / f"{safe}.log").write_text(text, encoding="utf-8", errors="replace")

    def snapshot_tree(self, depth: int = 3):
        lines = [f"GenoSuv working folder  {self.runs}", f"snapshot {time.strftime('%Y-%m-%d %H:%M:%S')}", ""]
        lines += render_tree(self.runs, depth)
        (self.dir / "folder_tree.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
