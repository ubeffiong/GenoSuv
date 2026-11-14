"""Dashboard pack 'assays' (workstream B: in-silico assay evaluation) on the dashboard framework.

The numbers come from genosuv/dashboard_assays.py (pure functions; see its docstring for the statistics and the rules). This module only fits them to the framework's
contract: panels as {id, title, caption, status, type, ...data, table}, a header strip, per-tab KPIs and the reading rules. The page side is
genosuv/data/dashboard/pack_assays.js.

The module-level PACK is picked up by the framework's discovery, so `dashboard.build(results, kind="assays")` and `kind="all"` find it.
"""
from __future__ import annotations

from .. import dashboard_assays as DA
from . import common

# chart kind in dashboard_assays -> renderer type in pack_assays.js ('table' is the framework's own)
TYPES = {"oligo_map": "as_oligomap", "table": "table", "bars": "as_bars", "stacked": "as_stacked", "heatmap": "as_heat", "scatter": "as_scatter",
         "quantiles": "as_quant", "pairs": "as_pairs", "matrix": "as_matrix", "forest": "as_forest", "hist": "as_hist", "counts": "as_counts"}
SETTING = {"falseneg": "negatives audit (needs PCR-negatives with reads)", "ct": "sample table Ct columns", "discordance": "sample table Ct columns"}
TAB_KPIS = {}          # the header strip already carries every KPI; repeating them on the tabs only adds noise


def _panel(p: dict) -> dict:
    base = {"id": p["id"], "title": p["title"], "caption": p.get("caption", "")}
    if p["status"] == "not_assessed":
        return {**base, "status": common.NOT_ASSESSED, "need": p.get("needs", ""), "setting": "assays" if p["tab"] in ("assays", "burden", "asymmetry", "lineage") else SETTING.get(p["tab"], "assays")}
    if p["status"] == "insufficient":
        out = {**base, "status": common.INSUFFICIENT, "need": p.get("needs", "")}
        if p.get("n") is not None:
            out.update(n=p["n"], minimum=p.get("minimum"))
        return out
    out = {**base, "status": common.OK, "type": TYPES[p["chart"]]}
    out.update(p.get("data") or {})
    if p.get("table"):
        out["table"] = common.table_of(p["table"]["columns"], p["table"]["rows"])
    if p.get("notes") and p["chart"] not in ("table",):
        out["stats"] = p["notes"]
    ctl = (p.get("data") or {}).get("control") if p["id"] == "fn_table" else None
    if ctl == "no_ntc":
        out["note"] = "No negative-template control on this run: read evidence is not control-adjusted, so these are leads, not detections."
    return out


def _payload(pack: dict) -> dict:
    if pack["status"] != "ok":
        panels = {"na": common.not_assessed("na", pack["title"], pack["needs"], "assays", "GenoSuv ships no primer or probe sequences: this page uses only the assay table you supply."),
                  "howto": {"id": "howto", "title": "How to switch this on", "caption": "", "status": common.OK, "type": "as_howto", "steps": pack["how"]}}
        tabs = [{"id": "start", "title": "Assay evaluation", "kpis": [], "panels": ["na", "howto"]}]
        out = common.pack_payload("assays", "In-silico assay evaluation", tabs, panels, pack["reading_rules"])
        out["strip"] = []
        return out
    panels, tabs = {}, []
    for t in pack["tabs"]:
        ids = []
        for p in t["panels"]:
            panels[p["id"]] = _panel(p)
            ids.append(p["id"])
        k = [common.kpi(pack["kpis"][i]["label"], pack["kpis"][i]["value"], pack["kpis"][i].get("hint", "")) for i in TAB_KPIS.get(t["id"], ()) if i < len(pack["kpis"])]
        tabs.append({"id": t["id"], "title": t["title"], "kpis": k, "panels": ids})
    out = common.pack_payload("assays", pack["title"], tabs, panels, pack["reading_rules"])
    out["strip"] = [{"l": k["label"], "v": k["value"]} for k in pack["kpis"]]
    out["source"] = pack.get("source")
    out["settings"] = pack.get("settings")
    return out


def build(R: common.Results, **opts) -> dict:
    """The pack payload for one results folder. Privacy settings (k, anonymous labels or IDs) come from the framework's Results, so this pack and the lineage pack agree."""
    opts.setdefault("pathogen", R.params.get("pathogen"))
    pack, _restricted = DA.build(R.res, R.run, labels=R.labels, k_anonymity=R.k, dashboard_show_ids=R.show_ids, **opts)
    return _payload(pack)


# found by genosuv.dashboard._discover (OPTIONAL_PACK_MODULES): no import-time side effects
PACK = {"kind": "assays", "build": build, "js": "pack_assays.js"}
