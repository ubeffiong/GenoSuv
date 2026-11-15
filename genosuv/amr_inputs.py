"""Antiviral drug-target inputs: the tables a user supplies, read and checked.

This module ships NO markers, NO residue numbers, NO regions and NO drugs. Those are specific, citable
facts about particular drugs and particular proteins; writing them from memory would put a wrong residue
number behind a clinical-sounding word. Every row comes from a user file and must state its source, as in
`vaccinematch.read_contacts`. A row without a source is rejected, and the rejection is reported with its
line number rather than silently dropped.

    targets, problems   = read_targets("resistance_targets.tsv")
    markers, problems   = read_markers("resistance_markers.tsv", targets)
    regions, problems   = read_regions("resistance_regions.tsv", targets)
    phenos,  problems   = read_phenotypes("resistance_phenotypes.tsv", markers)

Each reader returns (rows, problems); a problem is {"line", "code", "message"}. An empty file is valid and
means "no rows": that is a blocked state for the analysis, never an absence of resistance.

Nothing here interprets. Variation at a drug-target site is not resistance, and this module never says it is.
"""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path

AA = set("ACDEFGHIKLMNPQRSTVWY*")
EFFECTS = ("reduced_susceptibility", "increased_susceptibility", "compensatory", "no_effect_reported", "unknown")
EVIDENCE = ("clinical", "in_vitro_phenotype", "in_vitro_selection", "structural_inference", "predicted")
REGION_KINDS = ("domain", "active_site", "interface", "motif", "other")
ID_CHARS = set("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_.-")
MAX_ROWS = 5000


def _rows(path):
    """Yield (line_number, {lower-case column: value}) from a TSV, tolerating a BOM, CRLF and # comment lines."""
    text = Path(path).read_text(encoding="utf-8-sig", errors="replace")
    lines = [l for l in text.splitlines() if not l.lstrip().startswith("#")]
    if not lines:
        return
    reader = csv.DictReader(lines, delimiter="\t" if "\t" in lines[0] else ",")
    for n, raw in enumerate(reader, start=2):
        yield n, {(k or "").strip().lower(): ("" if v is None else str(v).strip()) for k, v in raw.items() if k}


def _problem(problems, line, code, message):
    problems.append({"line": line, "code": code, "message": message})


def _int(value):
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return None


def file_record(path) -> dict:
    """What file was read, how big it was and its checksum, so a page can say which table produced it."""
    p = Path(path)
    data = p.read_bytes() if p.is_file() else b""
    return {"file": p.name, "sha256": hashlib.sha256(data).hexdigest()[:16] if data else "", "bytes": len(data)}


def read_targets(path, segments=None) -> tuple:
    """TSV: target_id, gene, segment, drug_class, ref_accession, ref_protein_file, numbering, source.

    `numbering` is 'reference' (position = index in the stated protein) or 'mature:<offset>'. Nothing is renumbered
    here: a silent renumbering is how a correct table becomes a wrong screen."""
    out, problems, seen = [], [], set()
    if not Path(path).is_file():
        _problem(problems, 0, "file_missing", f"{path} was not found")
        return out, problems
    for line, r in _rows(path):
        tid = r.get("target_id", "")
        if not tid:
            _problem(problems, line, "target_id_missing", "every row needs a target_id")
            continue
        if set(tid) - ID_CHARS or len(tid) > 40:
            _problem(problems, line, "target_id_invalid", f"target_id '{tid[:40]}' may use only letters, digits, dot, dash and underscore (40 characters at most)")
            continue
        if tid in seen:
            _problem(problems, line, "target_id_duplicate", f"target_id '{tid}' is listed more than once")
            continue
        if not r.get("source"):
            _problem(problems, line, "source_missing", f"target '{tid}' has no source; a target without a stated source is not used")
            continue
        if not r.get("gene"):
            _problem(problems, line, "gene_missing", f"target '{tid}' needs a gene or product name to find the protein")
            continue
        seg = r.get("segment", "")
        if not seg:
            _problem(problems, line, "segment_missing", f"target '{tid}' needs a segment id")
            continue
        if segments and seg not in segments:
            _problem(problems, line, "segment_unknown", f"target '{tid}': segment '{seg}' is not a segment of this pathogen ({', '.join(segments)})")
            continue
        numbering = (r.get("numbering") or "reference").lower()
        offset = 0
        if numbering != "reference":
            if not numbering.startswith("mature:") or _int(numbering.split(":", 1)[1]) is None:
                _problem(problems, line, "numbering_invalid", f"target '{tid}': numbering must be 'reference' or 'mature:<offset>'")
                continue
            offset = _int(numbering.split(":", 1)[1])
        seen.add(tid)
        out.append({"target_id": tid, "gene": r.get("gene"), "segment": seg, "drug_class": r.get("drug_class", ""),
                    "ref_accession": r.get("ref_accession", ""), "ref_protein_file": r.get("ref_protein_file", ""),
                    "numbering": numbering, "offset": offset, "source": r.get("source"), "line": line})
    return out, problems


def read_markers(path, targets=None) -> tuple:
    """TSV: marker_id, target_id, position, wildtype, alt, drug, effect, evidence, source.

    `alt` may be blank (any change at the site counts), one residue, or several separated by '|'.
    Rows that agree on (target, position, alt) are merged and keep every source; rows that disagree on
    `effect` are both kept and flagged, because this module does not decide between two published claims."""
    out, problems = [], []
    known = {t["target_id"] for t in (targets or [])}
    by_key: dict = {}
    if not Path(path).is_file():
        _problem(problems, 0, "file_missing", f"{path} was not found")
        return out, problems
    count = 0
    for line, r in _rows(path):
        count += 1
        if count > MAX_ROWS:
            _problem(problems, line, "too_many_rows", f"more than {MAX_ROWS} marker rows; only the first {MAX_ROWS} are read")
            break
        mid = r.get("marker_id", "")
        tid = r.get("target_id", "")
        if not mid or not tid:
            _problem(problems, line, "id_missing", "every row needs a marker_id and a target_id")
            continue
        if not r.get("source"):
            _problem(problems, line, "source_missing", f"marker '{mid}' has no source; a marker without a stated source is not screened for")
            continue
        if known and tid not in known:
            _problem(problems, line, "target_unknown", f"marker '{mid}' names target '{tid}', which is not in the target table")
            continue
        pos = _int(r.get("position"))
        if pos is None or pos < 1:
            _problem(problems, line, "position_invalid", f"marker '{mid}': position must be a positive whole number, not '{r.get('position', '')}'")
            continue
        wt = (r.get("wildtype") or "").upper()
        if len(wt) != 1 or wt not in AA:
            _problem(problems, line, "wildtype_invalid", f"marker '{mid}': wildtype must be one amino-acid letter, not '{wt}'")
            continue
        alt = [a for a in (r.get("alt") or "").upper().replace(",", "|").split("|") if a]
        bad = [a for a in alt if len(a) != 1 or a not in AA]
        if bad:
            _problem(problems, line, "alt_invalid", f"marker '{mid}': alt must be amino-acid letters separated by '|', not '{r.get('alt')}'")
            continue
        effect = (r.get("effect") or "unknown").lower()
        if effect not in EFFECTS:
            _problem(problems, line, "effect_invalid", f"marker '{mid}': effect must be one of {', '.join(EFFECTS)}")
            continue
        evidence = (r.get("evidence") or "").lower()
        if evidence not in EVIDENCE:
            _problem(problems, line, "evidence_invalid", f"marker '{mid}': evidence must be one of {', '.join(EVIDENCE)}")
            continue
        row = {"marker_id": mid, "target_id": tid, "position": pos, "wildtype": wt, "alt": alt,
               "drug": r.get("drug", ""), "effect": effect, "evidence": evidence, "sources": [r["source"]],
               "conflicting_effect": False, "line": line}
        key = (tid, pos, "|".join(sorted(alt)))
        if key in by_key:
            first = by_key[key]
            first["sources"].extend(row["sources"])
            if first["effect"] != row["effect"]:
                first["conflicting_effect"] = True
                _problem(problems, line, "conflicting_effect", f"marker '{mid}' repeats {tid} position {pos} with a different effect; both claims are kept and the panel says so")
            continue
        by_key[key] = row
        out.append(row)
    return out, problems


def read_regions(path, targets=None, lengths=None) -> tuple:
    """TSV: target_id, region_name, start, end, kind, source. Annotation only: regions never change a call."""
    out, problems = [], []
    known = {t["target_id"] for t in (targets or [])}
    if not Path(path).is_file():
        _problem(problems, 0, "file_missing", f"{path} was not found")
        return out, problems
    for line, r in _rows(path):
        tid = r.get("target_id", "")
        name = r.get("region_name", "")
        if not tid or not name:
            _problem(problems, line, "id_missing", "every row needs a target_id and a region_name")
            continue
        if not r.get("source"):
            _problem(problems, line, "source_missing", f"region '{name}' has no source; it is not drawn")
            continue
        if known and tid not in known:
            _problem(problems, line, "target_unknown", f"region '{name}' names target '{tid}', which is not in the target table")
            continue
        start, end = _int(r.get("start")), _int(r.get("end"))
        if start is None or end is None or start < 1 or end < start:
            _problem(problems, line, "region_out_of_range", f"region '{name}': start and end must be whole numbers with start no greater than end")
            continue
        length = (lengths or {}).get(tid)
        if length and end > length:
            _problem(problems, line, "region_out_of_range", f"region '{name}' ends at {end}, past the end of the {tid} protein ({length} residues)")
            continue
        kind = (r.get("kind") or "other").lower()
        if kind not in REGION_KINDS:
            _problem(problems, line, "kind_invalid", f"region '{name}': kind must be one of {', '.join(REGION_KINDS)}")
            continue
        out.append({"target_id": tid, "region_name": name, "start": start, "end": end, "kind": kind, "source": r["source"], "line": line})
    return out, problems


def read_phenotypes(path, markers=None) -> tuple:
    """TSV: marker_id, assay, fold_change, direction, comparator, source. Shown beside a marker, never summed into a score."""
    out, problems = [], []
    known = {m["marker_id"] for m in (markers or [])}
    if not Path(path).is_file():
        _problem(problems, 0, "file_missing", f"{path} was not found")
        return out, problems
    for line, r in _rows(path):
        mid = r.get("marker_id", "")
        if not mid:
            _problem(problems, line, "id_missing", "every row needs a marker_id")
            continue
        if not r.get("source"):
            _problem(problems, line, "source_missing", f"phenotype for '{mid}' has no source; it is not shown")
            continue
        if known and mid not in known:
            _problem(problems, line, "marker_unknown", f"phenotype names marker '{mid}', which is not in the marker table")
            continue
        raw = (r.get("fold_change") or "").replace(",", ".")        # a locale decimal comma is accepted
        try:
            fold = float(raw) if raw else None
        except ValueError:
            _problem(problems, line, "fold_change_invalid", f"phenotype for '{mid}': fold_change '{r.get('fold_change')}' is not a number")
            continue
        out.append({"marker_id": mid, "assay": r.get("assay", ""), "fold_change": fold,
                    "direction": (r.get("direction") or "").lower(), "comparator": r.get("comparator", ""), "source": r["source"], "line": line})
    return out, problems


def check(targets_path=None, markers_path=None, regions_path=None, phenotypes_path=None, segments=None) -> dict:
    """Read whatever was supplied and report what is usable. Used by the setup check, the step and the dashboard."""
    out = {"targets": [], "markers": [], "regions": [], "phenotypes": [], "problems": [], "files": {}}
    if targets_path:
        out["targets"], p = read_targets(targets_path, segments)
        out["problems"] += [dict(x, table="targets") for x in p]
        out["files"]["targets"] = file_record(targets_path)
    if markers_path:
        out["markers"], p = read_markers(markers_path, out["targets"])
        out["problems"] += [dict(x, table="markers") for x in p]
        out["files"]["markers"] = file_record(markers_path)
    if regions_path:
        out["regions"], p = read_regions(regions_path, out["targets"])
        out["problems"] += [dict(x, table="regions") for x in p]
        out["files"]["regions"] = file_record(regions_path)
    if phenotypes_path:
        out["phenotypes"], p = read_phenotypes(phenotypes_path, out["markers"])
        out["problems"] += [dict(x, table="phenotypes") for x in p]
        out["files"]["phenotypes"] = file_record(phenotypes_path)
    return out
