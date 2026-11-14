"""The DAVT data dictionary, generated from the table specs (genosuv/davt/contract.py): the single source of truth. Nothing here is copied by hand.

`dictionary()` returns the machine-readable form (shipped as genosuv/data/davt/data_dictionary.json and inside every archived payload);
`to_markdown()` renders docs/davt_data_dictionary.md. Tests keep both files in step with the specs.
"""
from __future__ import annotations

from . import contract as C

NULL_NOT_NULLABLE = "Never NULL."
NULL_NULLABLE = "NULL = not applicable or not available."
NULL_WITH_SUPPRESSED = ("NULL = not applicable or not available. NULL together with Suppressed = true = withheld by disclosure control: the two cases are different "
                        "and must not be read as zero.")

# column -> (dimension table, dimension column): how fact tables relate to dimensions
LINKS = {"Place": ("GenomicDimPlace", "PlaceKey"), "IsoWeek": ("GenomicDimDate", "IsoWeek"), "Label": ("GenomicDimLineage", "Label"), "Segment": ("GenomicDimSegment", "Segment"),
         "RunId": ("GenomicRunSummary", "RunId")}
CONVENTIONS = [
    ("Keys and versions", "Every row carries PayloadId and RunId. A table's key is listed with it; the key is unique within a payload. SchemaVersion and TableVersion are in the envelope (semver)."),
    ("Suppressed", "True when one or more values in the row were withheld by disclosure control (small cell). The withheld values are NULL, never a small number. Rows with Suppressed = true must be kept and shown as 'withheld', not dropped or treated as zero."),
    ("Pooled", "True when the row stands for several small categories pooled together ('Other places', 'Other', 'Other age bands'). Pooled rows are not additive with the rows they absorbed."),
    ("NULL", "NULL = not applicable or not available. In a table with Suppressed, NULL together with Suppressed = true means withheld; they are distinct. In the CSV copies NULL is written as the token \\N and an empty cell is an empty string."),
    ("k-anonymity", "KAnonymity (envelope, at least 2, default 5) is the smallest group shown. Each table's MinimumN rule says exactly what is pooled or withheld."),
    ("Label and LabelIsLineage", "A label is a lineage only when LabelIsLineage = true. Otherwise it is a nearest-reference group, which is a clustering label and must not be shown as a lineage."),
    ("Dates", "Fact tables use calendar months (YYYY-MM), quarters (YYYY-Qn) or ISO weeks (YYYY-Www, Monday start). GenomicDimDate also gives the Sunday-start (MMWR / WHO style) week; no fact table uses it, so DAVT can regroup SORMAS dates to either definition through GenomicDimDate. No case's exact date appears in the public tier."),
    ("Places", "State level unless the run used LGA detail (envelope GeoLevel). PlaceKey is the exact string in the fact tables; GenomicDimPlace gives the matching rule to SORMAS ResponsibleRegion / ResponsibleDistrict and lists unmatched places. No coordinates are given."),
    ("Counts describe sequenced samples", "Unless a column says otherwise, counts are of samples that were sequenced, not of all cases. Incidence comes from SORMAS (joined by DAVT)."),
    ("Nothing is imputed", "A value that could not be computed is NULL; GenomicDataQualityChecks lists every reconciliation check run on the payload.")]


def _null_text(t: C.Table, col: C.Col) -> str:
    if not col.nullable:
        return NULL_NOT_NULLABLE
    return NULL_WITH_SUPPRESSED if "Suppressed" in t.colnames else NULL_NULLABLE


def relationships() -> list:
    out = []
    for name, t in C.TABLES.items():
        if t.kind == "dimension":
            continue
        for col in t.columns:
            tgt = None
            if col.name in LINKS and col.name != "RunId":
                tgt = LINKS[col.name]
            elif col.name in ("Period", "Month") and col.type == "month":
                tgt = ("GenomicDimDate", "Month")
            elif col.name == "Period" and name == "GenomicVariantFrequencyByPeriod":
                tgt = ("GenomicDimDate", "Quarter")
            elif col.name == "AssayName" and "OligoId" in t.colnames:
                tgt = ("GenomicDimAssay", "AssayName")
            if tgt and tgt[0] != name and tgt[0] in C.TABLES:
                out.append({"from_table": name, "from_column": col.name, "to_table": tgt[0], "to_column": tgt[1], "kind": "many-to-one",
                            "note": "match after the Pooled / 'Other' rows are set aside" if col.name in ("Place", "Label") else ""})
    out.append({"from_table": "(every table)", "from_column": "RunId", "to_table": "GenomicRunSummary", "to_column": "RunId", "kind": "many-to-one", "note": ""})
    return out


def dictionary() -> dict:
    tabs = []
    for name, t in C.TABLES.items():
        cols = [{"name": c.name, "type": c.type, "nullable": c.nullable, "description": c.desc, "unit": c.unit or None, "allowed_values": [v for v in c.enum if v is not None] or None,
                 "null_semantics": _null_text(t, c)} for c in t.columns]
        tabs.append({"name": name, "tier": t.tier, "kind": t.kind, "version": t.version, "grain": t.grain, "key": list(t.key), "description": t.desc, "caveat": t.caveat or None,
                     "minimum_n_rule": t.min_n, "sormas_join": t.join, "columns": cols})
    return {"schema_version": C.SCHEMA_VERSION, "null_token_in_csv": C.NULL_TOKEN, "conventions": [{"name": a, "text": b} for a, b in CONVENTIONS], "relationships": relationships(), "tables": tabs}


def mermaid() -> str:
    lines = ["erDiagram"]
    seen = set()
    for r in relationships():
        if r["from_table"].startswith("("):
            continue
        k = (r["from_table"], r["to_table"], r["from_column"])
        if k in seen:
            continue
        seen.add(k)
        lines.append(f"    {r['from_table']} }}o--|| {r['to_table']} : \"{r['from_column']} = {r['to_column']}\"")
    return "\n".join(lines)


def _esc(s) -> str:
    return str(s if s is not None else "").replace("|", "/").replace("\n", " ")


def to_markdown(d: dict | None = None) -> str:
    d = d or dictionary()
    L = [f"# DAVT data dictionary (schema {d['schema_version']})", "",
         "Generated from `genosuv/davt/contract.py` by `genosuv davt-dictionary`. Do not edit by hand; the machine-readable copy is `genosuv/data/davt/data_dictionary.json` "
         "(and `DATA_DICTIONARY.json` inside every archived payload).", "", "## Conventions", ""]
    for c in d["conventions"]:
        L.append(f"- **{c['name']}.** {c['text']}")
    L += ["", "## Relationships", "", "```mermaid", mermaid(), "```", "", "Fact tables relate to dimensions many-to-one. Join on the exact strings; rows with `Pooled = true` or `Suppressed = true` have no dimension row to match.", "",
          "## SORMAS join guide (joins are done on DAVT's side, in SQL)", "", "| Table | Column | Designed to join with SORMAS |", "|---|---|---|"]
    for t in d["tables"]:
        for col, s in t["sormas_join"].items():
            L.append(f"| {t['name']} | {col} | {_esc('; '.join(s))} |")
    L += ["", "Tables by tier: **public** tables are aggregates safe for a public visualisation; **restricted** tables are case level, for DAVT's secure side only; **dimension** tables carry no counts.", ""]
    for kind, title in (("dimension", "Dimension tables"), ("fact", "Fact tables"), ("report", "Report and provenance tables")):
        L += [f"## {title}", ""]
        for t in d["tables"]:
            if t["kind"] != kind:
                continue
            L += [f"### {t['name']}", "", f"{t['description']}", "",
                  f"- Tier: **{t['tier']}**; version {t['version']}; grain: {t['grain']}; key: `{', '.join(t['key'])}`",
                  f"- Minimum-n rule: {t['minimum_n_rule']}"]
            if t["caveat"]:
                L.append(f"- Reading note: {t['caveat']}")
            L += ["", "| Column | Type | Null? | Unit | Allowed values | Description |", "|---|---|---|---|---|---|"]
            for c in t["columns"]:
                L.append(f"| {c['name']} | {c['type']} | {'yes' if c['nullable'] else 'no'} | {_esc(c['unit'])} | {_esc(', '.join(c['allowed_values']) if c['allowed_values'] else '')} | {_esc(c['description'])} |")
            L.append("")
    return "\n".join(L)
