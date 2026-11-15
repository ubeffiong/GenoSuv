"""What the pipeline is doing right now, per process, read from Nextflow's own log in the run folder (.nextflow.log).

Each task is followed by its own name: submitted, then finished or failed. A task that fails and is retried goes back to 'submitted' and ends as finished, so a
retry that worked leaves no failure behind. The file is read from where the last look stopped, so asking every second or two costs almost nothing, even for a
log of many megabytes. Only task names and outcomes are read: no sample data is involved.
"""
from __future__ import annotations

import re
import threading
from pathlib import Path

RX_SUBMIT = re.compile(r"Submitted process > (.+?)\s*$")
RX_CACHED = re.compile(r"Cached process > (.+?)\s*$")
RX_DONE = re.compile(r"Task completed > TaskHandler\[id: \d+; name: (.+?); status: (\w+); exit: (-?\d+)")

_LOCK = threading.Lock()
_CACHE: dict = {}                 # log path -> {"pos": int, "tail": str, "tasks": {task name: state}}


def process_name(task: str) -> str:
    """'WF:SUB:MAP_CONSENSUS (110)' -> 'MAP_CONSENSUS'."""
    return task.split(" (")[0].strip().rsplit(":", 1)[-1]


def parse_line(line: str, tasks: dict) -> None:
    m = RX_SUBMIT.search(line)
    if m:
        tasks[m.group(1).strip()] = "submitted"
        return
    m = RX_DONE.search(line)
    if m:
        tasks[m.group(1).strip()] = "done" if (m.group(2) == "COMPLETED" and m.group(3) == "0") else "failed"
        return
    m = RX_CACHED.search(line)
    if m:
        tasks[m.group(1).strip()] = "cached"


def counts(tasks: dict) -> dict:
    """{process: {submitted, pending, done, failed, cached}}. `submitted` counts tasks run in this attempt (not reused ones)."""
    out: dict = {}
    for name, state in tasks.items():
        p = out.setdefault(process_name(name), {"submitted": 0, "pending": 0, "done": 0, "failed": 0, "cached": 0})
        if state == "cached":
            p["cached"] += 1
            continue
        p["submitted"] += 1
        p["pending" if state == "submitted" else state] += 1
    return out


def progress(run_dir) -> dict:
    """The counts for the run's current or last attempt. {} when there is no log yet."""
    f = Path(run_dir) / ".nextflow.log"
    try:
        size = f.stat().st_size
    except OSError:
        return {}
    key = str(f)
    with _LOCK:
        c = _CACHE.get(key)
        if c is None or size < c["pos"]:                    # a new attempt starts a fresh log: begin again
            c = _CACHE[key] = {"pos": 0, "tail": "", "tasks": {}}
        if size > c["pos"]:
            with open(f, "rb") as fh:
                fh.seek(c["pos"])
                chunk = fh.read(size - c["pos"])
            c["pos"] = size
            lines = (c["tail"] + chunk.decode("utf-8", "replace")).split("\n")
            c["tail"] = lines.pop()                          # an unfinished last line waits for the next look
            for line in lines:
                parse_line(line, c["tasks"])
        return counts(c["tasks"])
