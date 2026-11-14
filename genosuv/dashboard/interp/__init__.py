"""Interpretation cards for every dashboard panel.

    from genosuv.dashboard import interp
    interp.attach(page, R)        # adds panel["interp"] to every panel of every pack (called by dashboard.build)
    interp.markdown(page)         # every card as one markdown document

A card has eight sections: what it shows, why the analysis, how it is computed (with the settings actually used), where the data come from
(recorded while the panel was built: genosuv.dashboard.interp.provenance), what the values say now (sentences generated from the panel's own numbers),
how to read their size (significance), what it can inform, and the cautions.

Registry (one module per pack, `genosuv/dashboard/interp/<pack id>.py`, optional):

    PACK = {"why": "...", "informs": "...", "cautions": ["...", ...]}          # pack-level defaults for panels without their own entry
    ENTRIES = {
        "<panel id>": {
            "what": "one plain sentence",
            "why": "the question it answers",
            "how": "method in plain words" | ["...", "..."],                    # thresholds: name the setting in `settings`, not in the text
            "settings": ["min_depth", ...],                                      # extra settings to list (those the builder read are listed automatically)
            "significance": ["how to read the size of the values", ...],
            "informs": "the decision it can inform, and who usually acts",
            "cautions": ["...", ...],
            "reading": lambda panel, ctx: ["sentence generated from panel['table'] or other panel fields", ...],   # optional
        }
    }

A panel with no entry still gets a complete card from generic text keyed by its renderer type, and generic sentences from its table.
Every sentence is built from the panel's own numbers; nothing here estimates, and no sentence claims a cause.
"""
from __future__ import annotations

import importlib
import re

from . import generic, provenance

CARD_VERSION = "1.0"
REQUIRED = ("what", "why", "how", "reading", "significance", "informs", "cautions")
_SKIP_SETTINGS = {"run_id", "pathogen", "salt", "salt_file"}


# ---------------------------------------------------------------- registries
def _registry(pack_id: str):
    try:
        m = importlib.import_module(f"{__name__}.{pack_id}")
    except ModuleNotFoundError as e:
        if e.name == f"{__name__}.{pack_id}":
            return {}, {}
        raise
    return getattr(m, "ENTRIES", {}), getattr(m, "PACK", {})


def _first_sentence(t: str, n: int = 200) -> str:
    t = str(t or "").strip()
    m = re.match(r"^(.+?[.!?])(\s|$)", t)
    return (m.group(1) if m else t)[:n]


def _as_list(x) -> list:
    if x is None:
        return []
    return [str(i) for i in x] if isinstance(x, (list, tuple)) else [str(x)]


# ---------------------------------------------------------------- settings
def _settings(R, names) -> list:
    from ... import wizard
    out = []
    seen = set()
    for n in names:
        if n in seen or n in _SKIP_SETTINGS or "salt" in n.lower():
            continue
        spec = wizard.PARAM_BY_ID.get(n)
        if spec is None:
            continue
        seen.add(n)
        given = dict.get(R.params, n, None)
        default = spec.get("default")
        value = default if given is None else given
        help_text = str(spec.get("help") or "")
        out.append({"name": n, "label": spec.get("label") or n, "value": value if not isinstance(value, bool) else ("on" if value else "off"),
                    "is_default": given is None or str(given).lower() == str(default).lower(),
                    "note": "operational default, not validated" if re.search(r"operational|not validated", help_text, re.I) else ""})
    return out


def _sources(prov: dict) -> list:
    out = []
    for f in prov.get("files", []):
        step, prog = provenance.step_of(f["path"])
        out.append({"path": f["path"], "found": bool(f["found"]), "kind": f.get("kind", "file"), "step": step, "program": prog})
    # a panel built from rows the pack had already loaded still read the sample table: say so when it used its columns
    if prov.get("columns") and not any(o["path"] == "11_summary/sample_table.tsv" for o in out):
        step, prog = provenance.step_of("11_summary")
        out.insert(0, {"path": "11_summary/sample_table.tsv", "found": True, "kind": "file", "step": step, "program": prog})
    return out


# ---------------------------------------------------------------- one card
def _reading(panel: dict, ctx: dict, entry: dict) -> list:
    st = panel.get("status")
    if st == "not_assessed":
        need = panel.get("need") or "its inputs are not available in this run"
        out = [f"Not drawn in this run: {need}."]
        if panel.get("setting"):
            out.append(f"To get it: {panel['setting']}.")
        return out
    if st == "insufficient":
        return [f"Too few records to say anything: {panel.get('n')} available, at least {panel.get('minimum')} needed. "
                f"{panel.get('need') or ''}".strip()]
    fn = entry.get("reading")
    if callable(fn):
        try:
            got = [s for s in _as_list(fn(panel, ctx)) if s]
            if got:
                return got[:4]
        except Exception:
            pass                                     # a failing generator falls back to the generic sentences, never breaks the page
    a = generic.analyse(panel.get("table") or {})
    ctx["shape"] = a["shape"]
    ctx["analysis"] = a
    return a["sentences"][:4] or ["This panel has no table to summarise."]


def _card(pack: dict, tab: dict, panel: dict, R, entry: dict, pack_def: dict) -> dict:
    ctx = {"pack": pack, "tab": tab, "R": R}
    st = panel.get("status")
    typ = panel.get("type") or ""
    reading = _reading(panel, ctx, entry)
    shape = ctx.get("shape") or generic.analyse(panel.get("table") or {})["shape"] if st == "ok" else ""
    what = entry.get("what") or _first_sentence(panel.get("caption")) or str(panel.get("title") or panel.get("id"))
    why = entry.get("why") or pack_def.get("why") or f"It is part of the '{tab.get('title')}' page of the '{pack.get('title')}' dashboard."
    how = _as_list(entry.get("how"))
    if not how:
        how = [generic.TYPE_HOW.get(typ) or generic.TYPE_HOW.get(shape) or "Computed from the result files listed under 'Where the data come from'; the Table button shows the exact numbers drawn."]
    sig = _as_list(entry.get("significance")) + [s for s in generic.SIGNIFICANCE.get(shape, []) if s not in _as_list(entry.get("significance"))]
    if st == "insufficient":
        sig = [f"With {panel.get('n')} record(s) and a minimum of {panel.get('minimum')}, no value is shown: an estimate from so few would mostly reflect chance."] + sig
    if st == "not_assessed":
        sig = ["Nothing can be read from this panel until its inputs exist; the absence of a result is not a negative finding."]
    informs = entry.get("informs") or pack_def.get("informs") or "It can inform discussion of the pattern shown; one panel is not a basis for action by itself."
    cautions = _as_list(entry.get("cautions")) or list(pack_def.get("cautions") or generic.GENERIC_CAUTIONS)
    prov = panel.get("_prov") or {}
    names = list(prov.get("params", [])) + _as_list(entry.get("settings")) + ["k_anonymity"] * (st == "ok")
    card = {"what": what, "why": why, "how": how, "sources": _sources(prov), "columns": prov.get("columns", []),
            "settings": _settings(R, names), "reading": reading, "significance": sig, "informs": informs, "cautions": cautions}
    if st != "ok":
        card["state"] = st
        card["need"] = panel.get("need", "")
        card["setting"] = panel.get("setting", "")
    if shape:
        card["shape"] = shape
    return card


# ---------------------------------------------------------------- page level
def attach(page: dict, R) -> dict:
    """Add `interp` to every panel; remove the build-time `_prov` records; share long repeated strings through page['interp_strings']."""
    cards = []
    for pack in page.get("packs", []):
        entries, pack_def = _registry(pack["id"])
        tab_of = {pid: t for t in pack.get("tabs", []) for pid in t.get("panels", [])}
        for pid, panel in pack.get("panels", {}).items():
            tab = tab_of.get(pid, {"title": ""})
            panel["interp"] = _card(pack, tab, panel, R, entries.get(pid, {}), pack_def)
            panel.pop("_prov", None)
            cards.append(panel["interp"])
        for pid, panel in pack.get("panels", {}).items():          # `also_from`: built from the same data as another panel (e.g. a tanglegram from the trees)
            for other in _as_list(entries.get(pid, {}).get("also_from")):
                src = pack["panels"].get(other, {}).get("interp", {}).get("sources", [])
                have = {s["path"] for s in panel["interp"]["sources"]}
                panel["interp"]["sources"] += [dict(s) for s in src if s["path"] not in have]
    page["interp_strings"] = _intern(cards)
    page.setdefault("meta", {})["interp"] = {"version": CARD_VERSION, "cards": len(cards)}
    return page


def _intern(cards: list) -> list:
    """Replace long strings that occur in two or more cards by an integer index into a shared list (smaller page, same text)."""
    counts: dict = {}
    keys = ("what", "why", "informs")
    lists = ("how", "significance", "cautions")

    def each(c):
        for k in keys:
            yield c, k, None
        for k in lists:
            for i in range(len(c[k])):
                yield c, k, i

    for c in cards:
        for c_, k, i in each(c):
            s = c_[k] if i is None else c_[k][i]
            if isinstance(s, str) and len(s) >= 45:
                counts[s] = counts.get(s, 0) + 1
    shared = sorted(s for s, n in counts.items() if n >= 2)
    idx = {s: n for n, s in enumerate(shared)}
    for c in cards:
        for c_, k, i in each(c):
            s = c_[k] if i is None else c_[k][i]
            if isinstance(s, str) and s in idx:
                if i is None:
                    c_[k] = idx[s]
                else:
                    c_[k][i] = idx[s]
    return shared


def resolve(page: dict, v):
    return page["interp_strings"][v] if isinstance(v, int) and not isinstance(v, bool) else v


def markdown(page: dict) -> str:
    """All cards as one markdown document (for reports); same sections as the pop-up."""
    r = lambda v: resolve(page, v)
    M = page.get("meta", {})
    out = [f"# Interpretation of the dashboard: {M.get('run', '')}", "",
           f"Pathogen: {M.get('pathogen', {}).get('name', '')}. Generated {M.get('generated', '')} with GenoSuv {M.get('version', '')}; parameters hash {M.get('params_hash', '')}.", ""]
    for pack in page.get("packs", []):
        out += [f"## {pack['title']}", ""]
        for tab in pack.get("tabs", []):
            out += [f"### {tab['title']}", ""]
            for pid in tab["panels"]:
                p = pack["panels"].get(pid)
                if not p or "interp" not in p:
                    continue
                c = p["interp"]
                out += [f"#### {p.get('title') or pid}", "", f"**What it shows.** {r(c['what'])}", "", f"**Why this analysis.** {r(c['why'])}", "", "**How it is computed.**"]
                out += [f"- {r(x)}" for x in c["how"]]
                if c["settings"]:
                    out += ["", "Settings used:"] + [f"- {s['label']} ({s['name']}) = {s['value']} ({'default' if s['is_default'] else 'changed'}{'; ' + s['note'] if s['note'] else ''})" for s in c["settings"]]
                out += ["", "**Where the data come from.**"]
                out += [f"- {s['path']}" + (f": {s['step']} ({s['program']})" if s["step"] else "") + ("" if s["found"] else " (looked for, not found)") for s in c["sources"]] or ["- no result file was read"]
                if c["columns"]:
                    out += [f"- sample-table columns used: {', '.join(c['columns'])}"]
                out += ["", "**What the values say now.**"] + [f"- {x}" for x in c["reading"]]
                out += ["", "**Significance.**"] + [f"- {r(x)}" for x in c["significance"]]
                out += ["", f"**What it can inform.** {r(c['informs'])}", "", "**Cautions.**"] + [f"- {r(x)}" for x in c["cautions"]] + [""]
    return "\n".join(out)
