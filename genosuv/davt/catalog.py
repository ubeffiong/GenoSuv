"""The analytics catalog: the honest map of what can be shown from GenoSuv output, with the DAVT tables that carry it.

Statuses
  available       computed from GenoSuv outputs today
  needs_sormas    needs SORMAS fields joined to the sequenced samples (the fields are listed)
  needs_input     needs a setting or file the user supplies (named)
  future_support  blocked only by data being added to SORMAS (contact tracing); `future_support_needs` lists the expected fields, whose names are
                  PLACEHOLDERS until DAVT confirms the real SORMAS contact schema
  not_possible    needs data nobody collects here, or is a judgement and not an output
Nothing is marked available unless a GenoSuv output supports it today (tests/test_davt.py checks the sources and tables named).
"""
from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

PATH = Path(__file__).resolve().parent.parent / "data" / "davt" / "catalog.json"
STATUSES = ("available", "needs_sormas", "needs_input", "future_support", "not_possible")
TIERS = ("public", "restricted", "internal")
DEPTH_TEXT = ("family", "question", "definition", "grain", "minimum_n", "statistical_method", "assumptions", "known_biases", "disclosure_rules", "recommended_visual", "owner_role")
DEPTH_LIST = ("required_tables", "required_columns", "qa_checks", "pitfalls")


def load(path=None) -> dict:
    return json.loads(Path(path or PATH).read_text(encoding="utf-8"))


def validate(cat: dict, tables: dict | None = None) -> list:
    """Problems with the catalog (empty = fine). `tables` is contract.TABLES, to check the table names."""
    from . import contract
    tables = tables if tables is not None else contract.TABLES
    out, seen = [], set()
    for r in cat["analytics"]:
        i = r.get("id", "?")
        if i in seen:
            out.append(f"{i}: duplicate id")
        seen.add(i)
        if r.get("status") not in STATUSES:
            out.append(f"{i}: unknown status {r.get('status')!r}")
        if r.get("tier") not in TIERS:
            out.append(f"{i}: unknown tier {r.get('tier')!r}")
        st = r.get("status")
        if st == "available" and not (r.get("since") and (r.get("davt_tables") or r.get("genosuv_sources"))):
            out.append(f"{i}: available needs a since version and a source or table")
        if st in ("needs_input", "not_possible", "future_support") and not r.get("needs"):
            out.append(f"{i}: {st} needs a plain reason")
        if st == "needs_sormas" and not (r.get("sormas_fields") or r.get("needs")):
            out.append(f"{i}: needs_sormas must name the SORMAS fields")
        if st == "future_support" and not r.get("future_support_needs"):
            out.append(f"{i}: future_support needs future_support_needs")
        if st != "future_support" and r.get("future_support_needs"):
            out.append(f"{i}: future_support_needs only belongs on future_support")
        for fld in DEPTH_TEXT:
            if not str(r.get(fld) or "").strip():
                out.append(f"{i}: missing {fld}")
        for fld in DEPTH_LIST:
            if not isinstance(r.get(fld), list):
                out.append(f"{i}: {fld} must be a list")
        if st == "available" and not r.get("required_tables") and not r.get("genosuv_sources"):
            out.append(f"{i}: available needs required_tables or genosuv_sources")
        for t in r.get("davt_tables") or []:
            if t not in tables:
                out.append(f"{i}: unknown DAVT table {t}")
            elif r.get("tier") == "public" and tables[t].tier != "public":
                out.append(f"{i}: a public analytic cannot use the restricted table {t}")
    if cat.get("cookbook_version"):
        for r in cat["analytics"]:
            if r["status"] in ("available", "needs_sormas") and not r.get("cookbook_ref"):
                out.append(f"{r['id']}: {r['status']} but no cookbook recipe")
            if not r.get("cookbook_doc"):
                out.append(f"{r['id']}: no cookbook_doc")
    return out


COOKBOOK_DOC = "docs/davt/03_analytics_cookbook.md"
APPENDIX_B = COOKBOOK_DOC + "#appendix-b-blocked-or-future-analytics"


def set_cookbook_refs(cat: dict, refs: dict, version: str = "1.0.0") -> dict:
    """Add `cookbook_ref` (recipe ids) and `cookbook_doc` (where to read) to every analytic, and bump the catalog's minor version.
    Analytics with no recipe because their data are not available (needs_input, future_support, not_possible) point at the blocked appendix."""
    for r in cat["analytics"]:
        ids = refs.get(r["id"]) or []
        r["cookbook_ref"] = ids
        if ids:
            r["cookbook_doc"] = f"{COOKBOOK_DOC}#{ids[0]}"
        else:
            r["cookbook_doc"] = APPENDIX_B
    cat["cookbook_version"] = version
    major, minor, patch = (int(x) for x in cat["catalog_version"].split("."))
    if minor < 2:
        cat["catalog_version"] = f"{major}.2.0"
    return cat


def save(cat: dict, path=None) -> None:
    Path(path or PATH).write_text(json.dumps(cat, indent=1, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")


def counts(cat: dict) -> dict:
    c = Counter(r["status"] for r in cat["analytics"])
    return {s: c.get(s, 0) for s in STATUSES} | {"total": len(cat["analytics"])}


def to_markdown(cat: dict) -> str:
    cnt = counts(cat)
    L = [f"# Analytics catalog (version {cat['catalog_version']}, schema {cat['schema_version']})", "",
         "Generated from `genosuv/data/davt/catalog.json` by `genosuv davt-catalog --markdown`. Do not edit by hand.", "",
         "The catalog is the honest map of what can be shown from GenoSuv output. Nothing is marked *available* unless a GenoSuv output supports it today.", "",
         "## Statuses", ""]
    for s in STATUSES:
        L.append(f"- **{s}** ({cnt[s]}): {cat['statuses'][s]}")
    L += ["", "Tiers: **public** = aggregates safe for a public visualisation; **restricted** = case level, DAVT's secure side only; **internal** = a GenoSuv page or file, not sent.", "",
          "**Contact tracing (future_support).** SORMAS is being extended with contact tracing. The contact field names listed under *Future support needs* are "
          "PLACEHOLDERS until DAVT confirms the real SORMAS contact schema. The reserved tables `GenomicClusterConcordanceSummary` (public) and "
          "`GenomicContactLinkConcordance` (restricted) exist in the contract from version 1.0.0 and carry no rows until a contact extract is supplied, so "
          "filling them later is an additive change.", ""]
    domains: dict = {}
    for r in cat["analytics"]:
        domains.setdefault(r["domain"], []).append(r)
    for d in sorted(domains):
        L += [f"## {d}", "", "| Id | Analytic | Tier | Status | Needs or caveat | SORMAS fields | DAVT tables | Refresh |", "|---|---|---|---|---|---|---|---|"]
        for r in domains[d]:
            need = (r.get("needs") or "") + ((" " if r.get("needs") and r.get("caveat") else "") + (r.get("caveat") or ""))
            if r["status"] == "future_support":
                need += " Future support needs: " + r["future_support_needs"]
            L.append("| {} | {} | {} | {} | {} | {} | {} | {} |".format(r["id"], r["title"], r["tier"], r["status"], need.replace("|", "/"), "; ".join(r.get("sormas_fields") or []),
                                                                       "; ".join(r.get("davt_tables") or []), r["refresh"]))
        L.append("")
    L += ["## Details", "", "One block per analytic: the question it answers, how it is defined and read, what it needs, and how it can mislead.", ""]
    for r in cat["analytics"]:
        L += [f"### {r['id']} - {r['title']}", "",
              f"- Status: **{r['status']}**; tier: {r['tier']}; family: {r['family']}; owner: {r['owner_role']}; refresh: {r['refresh']}" + (f"; since schema {r['since']}" if r.get("since") else ""),
              f"- Question: {r['question']}", f"- Definition: {r['definition']}", f"- Grain: {r['grain']}",
              f"- Required tables: {', '.join(r['required_tables']) or 'none (a GenoSuv page or file)'}", f"- Required columns: {', '.join(r['required_columns']) or 'none'}",
              f"- Required SORMAS fields: {', '.join(r.get('sormas_fields') or []) or 'none'}", f"- Minimum n: {r['minimum_n']}", f"- Method: {r['statistical_method']}",
              f"- Assumptions: {r['assumptions']}", f"- Known biases: {r['known_biases']}", f"- Disclosure rules: {r['disclosure_rules']}", f"- Recommended visual: {r['recommended_visual']}"]
        if r["qa_checks"]:
            L.append("- QA checks: " + " | ".join(r["qa_checks"]))
        if r["pitfalls"]:
            L.append("- Pitfalls: " + " | ".join(r["pitfalls"]))
        if r.get("cookbook_ref"):
            L.append("- Cookbook: " + ", ".join(f"`{x}` (sql/ansi/analytics/{x}.sql, sql/tsql/analytics/{x}.sql)" for x in r["cookbook_ref"]) + f" in {r['cookbook_doc']}")
        elif r.get("cookbook_doc"):
            L.append(f"- Cookbook: see {r['cookbook_doc']}")
        if r.get("needs"):
            L.append(f"- Needs: {r['needs']}")
        if r["status"] == "future_support":
            L.append(f"- Future support needs: {r['future_support_needs']}")
        L.append("")
    return "\n".join(L)
