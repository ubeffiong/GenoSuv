"""Analytical dashboards: one self-contained HTML file built from a results folder.

    from genosuv import dashboard
    page = dashboard.build("run/results", kind="lineage")        # the JSON the page draws (dict)
    dashboard.write("run/results", "run/results/dashboard.html")   # HTML + the restricted id map beside it

A dashboard is made of *packs* (registered in PACKS): each pack is a set of tabs of panels computed from the results folder. See docs/dashboard_framework.md
for how to add a pack and a panel, the privacy rules and the JSON contract. The page needs no network and no external file.
"""
from __future__ import annotations

import json
from pathlib import Path

from .. import __version__
from . import common
from .common import Results

DATA = Path(__file__).resolve().parent.parent / "data" / "dashboard"
BANNER = "Exploratory: every panel is computed from this run's own files and is not validated on real data unless a validation record says so. A panel without its inputs says what it needs."


def _lineage(R, **o):
    from . import lineage
    return lineage.build(R, **o)


# kind -> builder. A second pack registers itself here: PACKS["assays"] = build_assays
PACKS = {"lineage": _lineage}
JS_FILES = {"lineage": "pack_lineage.js"}          # kind -> the pack's JS file in genosuv/data/dashboard/ (concatenated after core.js)


def register(kind: str, builder, js_file: str):
    PACKS[kind] = builder
    JS_FILES[kind] = js_file


# modules that may add a pack. Each either calls dashboard.register(kind, builder, js_file) when imported, or defines a module-level
#   PACK = {"kind": "assays", "build": build(R, **opts) -> pack dict, "js": "pack_assays.js"}
OPTIONAL_PACK_MODULES = ("genosuv.dashboard.coverage", "genosuv.dashboard.negatives", "genosuv.dashboard_assays", "genosuv.dashboard.assays", "genosuv.dashboard.evolution", "genosuv.dashboard.outcomes", "genosuv.dashboard.phylodynamics", "genosuv.dashboard.cohort", "genosuv.dashboard.operations", "genosuv.dashboard.amr", "genosuv.dashboard.alignment")


def _discover():
    import importlib
    for name in OPTIONAL_PACK_MODULES:
        try:
            m = importlib.import_module(name)
        except ModuleNotFoundError as e:
            if e.name and name.startswith(e.name) or e.name == name:
                continue
            raise
        pk = getattr(m, "PACK", None)
        if isinstance(pk, dict) and pk.get("kind") and pk["kind"] not in PACKS:
            register(pk["kind"], pk["build"], pk.get("js") or f"pack_{pk['kind']}.js")


def kinds() -> list:
    _discover()
    return list(PACKS)


def _selected(kind: str) -> list:
    ks = kinds()
    if kind == "all":
        # Operations contains run-level, internal-use diagnostics and is never part of a public bundle.
        return [k for k in ks if k != "operations"]
    want = [k.strip() for k in str(kind).split(",") if k.strip()]
    bad = [k for k in want if k not in PACKS]
    if bad:
        raise ValueError(f"unknown dashboard kind '{bad[0]}' (available: {', '.join(ks)}, all)")
    return want


def build(results_dir, kind: str = "lineage", run_dir=None, generated: str | None = None, **opts) -> dict:
    """The page payload: {schema, meta, packs: [pack...]}. `opts`: k, geo_level (override params_used.json).

    The page is public-safe by policy: sample rows always carry anonymous labels, so `show_ids` is accepted and ignored
    (meta["show_ids"] is always False). The key from label to sample and lab id is written beside the page as dashboard_id_map.tsv.
    """
    opts.pop("show_ids", None)                  # accepted for compatibility; the page never shows identifiers
    R = Results(results_dir, run_dir, show_ids=False, k=opts.pop("k", None), geo_level=opts.pop("geo_level", None))
    from . import interp
    from .interp import provenance
    provenance.start()                          # remember which files, columns and settings each panel used (for its interpretation card)
    try:
        selected = _selected(kind)
        packs = [PACKS[k](R, **opts) for k in selected]
        if kind == "all":
            from . import overview
            packs.insert(0, overview.build(R, packs=packs))
    finally:
        provenance.stop()
    prof = R.profile
    meta = {
        "run": str(R.params.get("run_id") or R.run.name),
        "pathogen": {"id": prof.id, "name": prof.name, "segments": [{"id": s["id"], "name": s["name"]} for s in prof.segments]},
        "generated": generated or common.now_text(), "version": __version__, "n_samples": len(R.table), "k": R.k, "geo_level": R.geo_level,
        "show_ids": False, "params_hash": R.params_hash(), "versions": R.versions(), "banner": BANNER,
        "min_depth": int(common.num(R.params.get("min_depth")) or 10),
    }
    page = {"schema": common.SCHEMA, "meta": meta, "packs": packs, "_labels": R.labels}
    return interp.attach(page, R)


def _finite(o):
    """The same structure with every NaN and infinity replaced by None. The page is written with allow_nan=False (NaN is not JSON), so one
    NaN in one panel (the Mantel r of a run with no usable dates was NaN in a real run) stopped the whole dashboard with a ValueError."""
    if isinstance(o, float):
        return o if o == o and o not in (float("inf"), float("-inf")) else None
    if isinstance(o, dict):
        return {k: _finite(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_finite(v) for v in o]
    return o


def _page(payload: dict, kinds_: list) -> str:
    tpl = (DATA / "template.html").read_text(encoding="utf-8")
    css = (DATA / "style.css").read_text(encoding="utf-8")
    js = (DATA / "core.js").read_text(encoding="utf-8")
    for k in kinds_:
        f = DATA / JS_FILES.get(k, f"pack_{k}.js")
        if f.is_file():
            js += "\n" + f.read_text(encoding="utf-8")
    from . import interp
    data = _finite({k: v for k, v in interp.compact(payload).items() if not k.startswith("_")})
    blob = json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False, default=str).replace("<", "\\u003c").replace("\u2028", "\\u2028").replace("\u2029", "\\u2029")
    return tpl.replace("/*__CSS__*/", css).replace("/*__JS__*/", js).replace("/*__DATA__*/", blob)


# One offline file has to open on a laptop in a clinic, so its size is a thing we measure rather than hope
# about. The budget is generous for a whole-run page and tight enough that a pack quietly carrying per-row
# data would show up here before anyone opened it.
BUDGET_BYTES = 12 * 1024 * 1024


def page_size(payload: dict, kinds_: list) -> dict:
    """Where the bytes of the written page go: the code that draws it, and the data each pack carries.

    Measured on the same JSON the page embeds, so the per-pack figures add up to the data block rather than to
    some other serialisation of it. Returns byte counts, never a verdict: the caller decides what is too big.
    """
    from . import interp
    compacted = interp.compact(payload)
    css = (DATA / "style.css").read_text(encoding="utf-8")
    js = (DATA / "core.js").read_text(encoding="utf-8")
    for k in kinds_:
        f = DATA / JS_FILES.get(k, f"pack_{k}.js")
        if f.is_file():
            js += f.read_text(encoding="utf-8")
    per_pack = {}
    for pack in compacted.get("packs", []):
        per_pack[pack["id"]] = len(json.dumps(pack, ensure_ascii=False, separators=(",", ":"), default=str).encode("utf-8"))
    data = {k: v for k, v in compacted.items() if not k.startswith("_")}
    data_bytes = len(json.dumps(data, ensure_ascii=False, separators=(",", ":"), default=str).encode("utf-8"))
    markup = len((DATA / "template.html").read_text(encoding="utf-8").encode("utf-8")) + len(css.encode("utf-8"))
    return {"markup": markup, "script": len(js.encode("utf-8")), "data": data_bytes,
            "per_pack": dict(sorted(per_pack.items(), key=lambda kv: -kv[1])), "budget": BUDGET_BYTES}


def write(results_dir, out=None, kind: str = "lineage", run_dir=None, generated: str | None = None, **opts) -> dict:
    """Write dashboard.html and (next to it) the RESTRICTED dashboard_id_map.tsv. Returns a small summary."""
    out = Path(out) if out else Path(results_dir) / "dashboard.html"
    out.parent.mkdir(parents=True, exist_ok=True)
    payload = build(results_dir, kind=kind, run_dir=run_dir, generated=generated, **opts)
    ks = [p["id"] for p in payload["packs"]]
    out.write_text(_page(payload, ks), encoding="utf-8")
    labels = payload["_labels"]
    idmap = out.with_name("dashboard_id_map.tsv")
    labels.write_id_map(idmap)
    status: dict = {}
    for p in payload["packs"]:
        for pn in p["panels"].values():
            status[pn["status"]] = status.get(pn["status"], 0) + 1
    size = page_size(payload, ks)
    total = out.stat().st_size
    size["total"] = total
    size["over_budget"] = total > BUDGET_BYTES
    if size["over_budget"]:
        heaviest = next(iter(size["per_pack"]), "?")
        print(f"WARNING: {out.name} is {total / 1e6:.1f} MB, over the {BUDGET_BYTES / 1e6:.0f} MB budget for an "
              f"offline page; the largest pack is {heaviest}")
    return {"html": str(out), "id_map": str(idmap), "packs": ks, "panels": status, "bytes": total, "size": size}
