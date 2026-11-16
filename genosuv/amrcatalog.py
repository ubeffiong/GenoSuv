"""Antiviral drug-target catalogues: where they come from, how they are checked, and what ships.

GenoSuv does **not** ship resistance markers written from memory. A marker is a citable claim about a
particular drug and a particular residue; a wrong residue number behind a clinical-sounding word is the
failure mode this whole workstream exists to avoid. So:

* `SOURCES` registers public databases with their URL, licence and what they cover. A source is registered
  only when someone has read the actual resource; the registry carries no marker rows itself.
* `fetch(source_id, ...)` downloads and parses one source into catalogue rows, every row carrying its
  citation, evidence tier and licence, and every row marked `draft` until a person reviews it.
* `validate(...)` is the gate: a row without a citation, with a position outside the protein, with an
  unknown tier, or duplicating another row is rejected with its line number.
* `load(pathogen)` reads what ships under `genosuv/data/amr/<pathogen>/`. Most pathogens ship an empty
  catalogue with a note saying no sourced markers exist for them, which is an honest nothing and not a
  statement that the virus has no resistance.

    genosuv fetch-catalogue --list                      # what can be fetched, with licences
    genosuv fetch-catalogue --source hivdb --dest DIR   # writes draft rows for review
"""
from __future__ import annotations

import csv
import json
from datetime import date
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data" / "amr"
TIERS = ("clinical", "in_vitro_phenotype", "in_vitro_selection", "structural_inference", "predicted")
STATUS = ("draft", "reviewed")
COLUMNS = ("marker_id", "target_id", "position", "wildtype", "alt", "drug", "effect", "evidence", "source", "licence", "status", "fetched")

# Public resources, each read before being registered here. `rows` is deliberately absent: this registry
# records where a catalogue can come from, never what is in it.
SOURCES = {
    "hivdb": {
        "pathogen": "hiv-1",
        "name": "Stanford HIV Drug Resistance Database",
        "url": "https://hivdb.stanford.edu/pages/download/",
        "landing": "https://hivdb.stanford.edu/",
        "licence": "see the database's own terms; cite the HIVDB publications",
        "covers": "protease, reverse transcriptase and integrase mutations scored against licensed antiretrovirals",
        "format": "tab-delimited downloads from the site; no documented public API",
        "note": "GenoSuv's HIV-1 profile states that genotypic resistance interpretation is not done here. A fetched "
                "catalogue is for describing variation at those positions, never for interpreting a patient's result: "
                "use a validated interpretation tool for that.",
    },
    "cov-rdb": {
        "pathogen": "sars-cov-2",
        "name": "Stanford Coronavirus Antiviral Resistance Database (CoV-RDB)",
        "url": "https://covdb.stanford.edu/",
        "landing": "https://covdb.stanford.edu/",
        "licence": "CC BY-SA 4.0 (database release)",
        "covers": "spike substitutions against monoclonal antibodies, convalescent and vaccinee plasma; antiviral-target "
                  "coverage must be checked in the release before it is relied on",
        "format": "a SQLite database published as a release",
        "note": "Check in the release which genes are covered before mapping rows onto nsp5 or nsp12 targets.",
    },
}


def _read_tsv(path: Path) -> list:
    if not path.is_file():
        return []
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    lines = [l for l in text.splitlines() if not l.lstrip().startswith("#")]
    if not lines:
        return []
    return [{(k or "").strip().lower(): ("" if v is None else str(v).strip()) for k, v in r.items() if k}
            for r in csv.DictReader(lines, delimiter="\t")]


def validate(rows: list, protein_lengths: dict | None = None) -> tuple:
    """(usable rows, problems). A problem is {'line', 'code', 'message'} as elsewhere in GenoSuv."""
    out, problems, seen = [], [], set()
    for i, r in enumerate(rows, start=2):
        line = int(r.get("_line") or i)
        mid = r.get("marker_id", "")
        if not mid or not r.get("target_id"):
            problems.append({"line": line, "code": "id_missing", "message": "every row needs a marker_id and a target_id"})
            continue
        if mid in seen:
            problems.append({"line": line, "code": "duplicate", "message": f"marker_id '{mid}' appears more than once"})
            continue
        if not r.get("source"):
            problems.append({"line": line, "code": "source_missing", "message": f"{mid}: a catalogue row without a citation is not shipped"})
            continue
        if (r.get("evidence") or "") not in TIERS:
            problems.append({"line": line, "code": "evidence_invalid", "message": f"{mid}: evidence must be one of {', '.join(TIERS)}"})
            continue
        if (r.get("status") or "draft") not in STATUS:
            problems.append({"line": line, "code": "status_invalid", "message": f"{mid}: status must be draft or reviewed"})
            continue
        try:
            pos = int(r.get("position", ""))
        except (TypeError, ValueError):
            problems.append({"line": line, "code": "position_invalid", "message": f"{mid}: position must be a whole number"})
            continue
        if pos < 1:
            problems.append({"line": line, "code": "position_invalid", "message": f"{mid}: position must be positive"})
            continue
        length = (protein_lengths or {}).get(r.get("target_id"))
        if length and pos > length:
            problems.append({"line": line, "code": "position_out_of_range",
                             "message": f"{mid}: position {pos} is past the end of {r['target_id']} ({length} residues)"})
            continue
        seen.add(mid)
        out.append(dict(r, position=pos, status=r.get("status") or "draft"))
    return out, problems


def load(pathogen: str) -> dict:
    """What ships for a pathogen: {'markers', 'targets', 'regions', 'sources_note', 'reviewed', 'draft', 'empty_reason'}."""
    d = DATA / str(pathogen or "").lower()
    markers = _read_tsv(d / "markers.tsv")
    targets = _read_tsv(d / "targets.tsv")
    regions = _read_tsv(d / "regions.tsv")
    note = (d / "SOURCES.md").read_text(encoding="utf-8", errors="replace") if (d / "SOURCES.md").is_file() else ""
    usable, _ = validate(markers)
    reviewed = [r for r in usable if r.get("status") == "reviewed"]
    reason = ""
    if not markers:
        reason = (f"No sourced antiviral marker catalogue ships for '{pathogen}'. That is not a statement that this virus has no "
                  "resistance: it means nobody has supplied a sourced table for it here. Supply one with the resistance_markers "
                  "setting, or fetch a draft with `genosuv fetch-catalogue`.")
    return {"markers": usable, "targets": targets, "regions": regions, "sources_note": note,
            "reviewed": reviewed, "draft": [r for r in usable if r.get("status") != "reviewed"],
            "empty_reason": reason, "dir": str(d) if d.is_dir() else ""}


def status() -> list:
    """One row per pathogen profile: does a catalogue ship, how many rows, how many reviewed, which source."""
    from . import pathogens
    out = []
    for pid in sorted(pathogens.ids()):
        got = load(pid)
        src = next((s for s in SOURCES.values() if s["pathogen"] == pid), None)
        out.append({"pathogen": pid, "markers": len(got["markers"]), "reviewed": len(got["reviewed"]),
                    "source": (src or {}).get("name", ""), "source_url": (src or {}).get("url", ""),
                    "shipped": bool(got["markers"]), "reason": got["empty_reason"]})
    return out


def write_catalogue(pathogen: str, rows: list, source_id: str, dest=None) -> dict:
    """Write draft catalogue rows for review. Never marks anything reviewed; that is a person's decision."""
    src = SOURCES.get(source_id, {})
    d = Path(dest) if dest else (DATA / str(pathogen).lower())
    d.mkdir(parents=True, exist_ok=True)
    usable, problems = validate(rows)
    today = date.today().isoformat()
    lines = ["\t".join(COLUMNS)]
    for r in usable:
        lines.append("\t".join(str(r.get(c, "") if c not in ("licence", "fetched", "status") else
                                   (src.get("licence", "") if c == "licence" else today if c == "fetched" else r.get("status", "draft"))) for c in COLUMNS))
    (d / "markers.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (d / "SOURCES.md").write_text(
        f"# Antiviral drug-target catalogue for {pathogen}\n\n"
        f"- Source: {src.get('name', source_id)} ({src.get('url', '')})\n"
        f"- Licence: {src.get('licence', 'see the source')}\n"
        f"- Covers: {src.get('covers', '')}\n"
        f"- Fetched: {today}\n"
        f"- Rows: {len(usable)} (all written as `draft`)\n\n"
        f"{src.get('note', '')}\n\n"
        "Every row carries its citation. Rows stay `draft` until a person checks them against the source and sets `reviewed`;\n"
        "the dashboard shows draft rows with a badge and keeps them out of any headline.\n\n"
        "Variation at a drug-target site is not resistance. This catalogue says where to look, not what a drug will do.\n",
        encoding="utf-8")
    return {"dir": str(d), "written": len(usable), "problems": problems}


def fetch(source_id: str, get=None, dest=None) -> dict:
    """Fetch and parse one registered source into draft catalogue rows.

    Parsing is per source and deliberately explicit: a format that changes must break loudly rather than
    produce rows nobody checked. Sources whose parser is not written yet report that, with the URL to use by
    hand, instead of returning something invented.
    """
    src = SOURCES.get(source_id)
    if not src:
        raise ValueError(f"unknown source '{source_id}'; known: {', '.join(sorted(SOURCES))}")
    parser = _PARSERS.get(source_id)
    if parser is None:
        return {"rows": [], "problems": [{"line": 0, "code": "no_parser",
                                          "message": f"{src['name']} has no parser in this build. Download it from {src['url']} and supply it with the "
                                                     "resistance_markers setting; every row still needs a citation."}],
                "source": src}
    from . import fetchacc
    rows = parser(get or fetchacc._get, src)
    usable, problems = validate(rows)
    if dest:
        write_catalogue(src["pathogen"], usable, source_id, dest)
    return {"rows": usable, "problems": problems, "source": src}


_PARSERS: dict = {}          # source id -> callable(get, source) -> rows. Written per source, never generic.
