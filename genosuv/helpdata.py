"""The help registry: one source of truth for every help popup in the app.

`genosuv/data/help_src.json` holds the handwritten topics. `build()` merges them with one topic per pipeline step, derived from
`genosuv/pipeline_steps.py` (its short/does/needs/makes text), so a step's help cannot drift from the step itself. `tools/gen_help.py`
writes the result to `genosuv/data/help.json` (committed) and `--check` fails when that file is stale. The page inlines help.json at
serve time (see web._build_page), so it works offline.

Entry shape: id, group, title, summary, whatYouDo[], whatYouGet, needs[], watchOutFor[], relatedIds[], learnMore.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from . import pipeline_steps

DATA = Path(__file__).parent / "data"
from .paths import repo_root  # noqa: E402

REPO = repo_root()
SRC = DATA / "help_src.json"
OUT = DATA / "help.json"
KEYS = ("id", "group", "title", "summary", "whatYouDo", "whatYouGet", "needs", "watchOutFor", "relatedIds", "learnMore")
LISTS = ("whatYouDo", "needs", "watchOutFor", "relatedIds")


def _plain(text) -> str:
    """Step text may name placeholders such as <PayloadId>: help is plain text, so drop the angle brackets."""
    return re.sub(r"<([^<>]+)>", lambda m: m.group(1), str(text or ""))


def _sentences(text: str, n: int = 2) -> str:
    parts = re.split(r"(?<=[.!?])\s+", _plain(text).strip())
    return " ".join(parts[:n]).strip()


def _step_topic(st: dict, note: dict) -> dict:
    optional = bool(st.get("optional"))
    do = list(note.get("whatYouDo", []))
    if optional:
        do += ["Switch the step on or off with the switch beside its name in the left-hand list.", "Open the step to read its settings; each one is explained where you change it.", "Press Review & start when the steps above look right."]
    else:
        do += ["Open the step from the left-hand list.", "Check or change its settings.", "Press Review & start when the steps above look right."]
    watch = list(note.get("watchOutFor", []))
    if optional:
        watch.append("Off until you switch it on." if st.get("gate") else "Optional: you can leave it off.")
    applies = st.get("applies") or []
    if applies and "fasta" not in applies:
        watch.append("Not used when your input is FASTA genomes (it needs reads).")
    modes = st.get("modes") or []
    if modes and "check" not in modes:
        watch.append("Not part of 'Check files' mode, which only validates your inputs.")
    return {
        "id": "step." + st["id"], "group": "Pipeline steps", "title": _plain(st["title"]),
        "summary": _sentences(st.get("does") or st.get("short") or ""),
        "whatYouDo": do,
        "whatYouGet": _plain("; ".join(st.get("makes") or [])) or "Nothing is written: this step only looks.",
        "needs": [_plain(x) for x in (st.get("needs") or [])],
        "watchOutFor": watch,
        "relatedIds": ["app.modes"] + list(note.get("relatedIds", [])),
        "learnMore": note.get("learnMore", ""),
    }


def build() -> dict:
    src = json.loads(SRC.read_text(encoding="utf-8"))
    notes = src.get("step_notes", {})
    topics = [dict(t) for t in src["topics"]]
    for st in pipeline_steps.STEPS:
        topics.append(_step_topic(st, notes.get(st["id"], {})))
    for t in topics:
        for k in KEYS:
            t.setdefault(k, [] if k in LISTS else "")
    order = {g: i for i, g in enumerate(src["groups"])}
    topics.sort(key=lambda t: (order.get(t["group"], 99),))        # stable: keeps the written order inside a group
    return {"version": 1, "groups": src["groups"], "topics": topics}


def validate(reg: dict) -> list:
    """Problems as plain strings (empty list = fine)."""
    bad, ids = [], set()
    for t in reg["topics"]:
        i = t.get("id", "?")
        if i in ids:
            bad.append(f"duplicate id {i}")
        ids.add(i)
        for k in KEYS:
            if k not in t:
                bad.append(f"{i}: missing {k}")
        if not str(t.get("title", "")).strip():
            bad.append(f"{i}: empty title")
        if not str(t.get("summary", "")).strip():
            bad.append(f"{i}: empty summary")
        if t.get("group") not in reg["groups"]:
            bad.append(f"{i}: unknown group {t.get('group')}")
        blob = json.dumps(t, ensure_ascii=False)
        if re.search(r"<[A-Za-z/!][^>]*>", blob):
            bad.append(f"{i}: contains an HTML tag")
        if re.search(r"https?://", blob):
            bad.append(f"{i}: contains an external URL (help is offline text)")
        for k in LISTS:
            if not isinstance(t.get(k), list):
                bad.append(f"{i}: {k} must be a list")
        lm = str(t.get("learnMore", "")).split("#")[0]
        if lm and not (REPO / lm).exists():
            bad.append(f"{i}: learnMore points at a missing file: {lm}")
    for t in reg["topics"]:
        for r in t.get("relatedIds", []):
            if r not in ids:
                bad.append(f"{t['id']}: relatedId {r} does not exist")
    for st in pipeline_steps.STEPS:
        if "step." + st["id"] not in ids:
            bad.append(f"step {st['id']} has no help topic")
    return bad


def dumps(reg: dict) -> str:
    return json.dumps(reg, ensure_ascii=False, indent=1) + "\n"


def load() -> dict:
    return json.loads(OUT.read_text(encoding="utf-8"))
