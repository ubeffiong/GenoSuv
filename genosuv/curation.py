"""Curation core for reference catalogues: compare releases, find conflicts, record provenance, check licences.

`amrcatalog.py` already fetches and validates antiviral-marker rows. This module is the general layer around
any row-based catalogue (markers, proteins, compounds, evidence): it never fetches and never edits a row. It
answers four questions a curator needs before approving a new release:

* What changed since the approved release (added, removed, changed, unchanged)?
* Where do two rows disagree about the same thing (conflicts, with both sources)?
* Does every row carry a source and a licence, and is the licence one we may redistribute?
* Can the release be reproduced (a provenance record with a content hash)?

A row is a dict. The key is the tuple of `key_fields`; a row missing a key field is reported, never dropped.
"""
from __future__ import annotations

import hashlib
import json
from datetime import date

REDISTRIBUTABLE = ("cc0", "cc-by", "cc by", "cc-by-4.0", "cc by 4.0", "public domain", "apache-2.0", "mit", "odbl")


def _key(row, key_fields):
    return tuple(str(row.get(k, "")).strip().lower() for k in key_fields)


def diff(old, new, key_fields, compare_fields=None):
    """Release comparison. `changed` lists the fields that differ per key."""
    o, n = {}, {}
    bad = []
    for label, rows, dst in (("old", old, o), ("new", new, n)):
        for i, r in enumerate(rows):
            k = _key(r, key_fields)
            if not all(k):
                bad.append({"release": label, "index": i, "reason": "missing key field"})
                continue
            dst.setdefault(k, r)
    fields = compare_fields or sorted({f for r in list(o.values()) + list(n.values()) for f in r} - set(key_fields))
    changed = []
    for k in sorted(o.keys() & n.keys()):
        delta = {f: [o[k].get(f, ""), n[k].get(f, "")] for f in fields if str(o[k].get(f, "")) != str(n[k].get(f, ""))}
        if delta:
            changed.append({"key": list(k), "fields": delta})
    return {"added": [list(k) for k in sorted(n.keys() - o.keys())], "removed": [list(k) for k in sorted(o.keys() - n.keys())],
            "changed": changed, "unchanged": len(o.keys() & n.keys()) - len(changed), "unkeyed": bad}


def conflicts(rows, key_fields, value_field):
    """Same key, different `value_field` (for example the same residue listed with opposite effects). Both sources are kept."""
    seen = {}
    for r in rows:
        k = _key(r, key_fields)
        if all(k):
            seen.setdefault(k, []).append(r)
    out = []
    for k, rs in seen.items():
        vals = {str(r.get(value_field, "")).strip().lower() for r in rs}
        if len(vals) > 1:
            out.append({"key": list(k), "values": sorted(vals), "sources": [r.get("source", "") for r in rs]})
    return sorted(out, key=lambda c: c["key"])


def licence_check(rows):
    """Rows without a source or a licence, and rows whose licence is not known to allow redistribution."""
    no_source = [i for i, r in enumerate(rows) if not str(r.get("source", "")).strip()]
    no_licence = [i for i, r in enumerate(rows) if not str(r.get("licence", "")).strip()]
    restricted = sorted({str(r.get("licence", "")).strip() for r in rows
                         if str(r.get("licence", "")).strip() and str(r.get("licence", "")).strip().lower() not in REDISTRIBUTABLE})
    return {"rows": len(rows), "no_source": no_source, "no_licence": no_licence, "licences_to_review": restricted,
            "ok": not no_source and not no_licence and not restricted}


def provenance(rows, source_id, release=None, fetched=None):
    """A reproducible record: what, where from, when, and a hash of the canonical content."""
    canon = json.dumps(sorted(rows, key=lambda r: json.dumps(r, sort_keys=True)), sort_keys=True, ensure_ascii=False)
    return {"source": source_id, "release": release or "", "fetched": fetched or date.today().isoformat(), "rows": len(rows),
            "sha256": hashlib.sha256(canon.encode("utf-8")).hexdigest()}


def review_gate(rows, old=None, key_fields=("marker_id",), value_field=None):
    """One call for the approval screen: blockers (must fix) and notes (look at). Approval itself stays with a person."""
    blockers, notes = [], []
    lic = licence_check(rows)
    if lic["no_source"]:
        blockers.append(f"{len(lic['no_source'])} rows have no source")
    if lic["no_licence"]:
        blockers.append(f"{len(lic['no_licence'])} rows have no licence")
    if lic["licences_to_review"]:
        notes.append("licences to review before redistribution: " + ", ".join(lic["licences_to_review"]))
    if value_field:
        cs = conflicts(rows, key_fields, value_field)
        if cs:
            blockers.append(f"{len(cs)} keys have conflicting {value_field}")
    d = diff(old, rows, key_fields) if old is not None else None
    if d:
        if d["removed"]:
            notes.append(f"{len(d['removed'])} rows removed since the approved release")
        if d["changed"]:
            notes.append(f"{len(d['changed'])} rows changed since the approved release")
        if d["unkeyed"]:
            blockers.append(f"{len(d['unkeyed'])} rows lack a key field")
    return {"blockers": blockers, "notes": notes, "approvable": not blockers, "diff": d}
