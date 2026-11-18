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
# Evidence tiers, strongest first. `catalogue_listed` is for a source that names a mutation as
# drug-associated without stating per-row evidence: HIVDB's mutation lists are like this. Writing such a
# row as "clinical" would be inventing a claim the source did not make, and leaving it out would throw
# away a real catalogue, so it gets a tier that says exactly what is known.
TIERS = ("clinical", "in_vitro_phenotype", "in_vitro_selection", "catalogue_listed", "structural_inference", "predicted")
STATUS = ("draft", "reviewed")
COLUMNS = ("marker_id", "target_id", "position", "wildtype", "alt", "drug", "effect", "evidence", "source", "licence", "status", "fetched")

# Public resources, each read before being registered here. `rows` is deliberately absent: this registry
# records where a catalogue can come from, never what is in it.
SOURCES = {
    "hivdb": {
        "pathogen": "hiv-1",
        "name": "Stanford HIV Drug Resistance Database",
        "url": "https://github.com/hivdb/hivfacts",
        "landing": "https://hivdb.stanford.edu/",
        "licence": "The Unlicense (hivdb/hivfacts, public domain); cite the HIVDB publications",
        "redistributable": True,
        "covers": "capsid, protease, reverse transcriptase and integrase mutations HIVDB lists as drug-resistance mutations, by drug class",
        "format": "data/drms_hiv1.csv (drug_class, gene, position, aa), data/genes_hiv1.json (reference residue per "
                  "position) and data/drug-classes_hiv1.json (class full names), from the repository's main branch",
        "note": "GenoSuv's HIV-1 profile states that genotypic resistance interpretation is not done here. A fetched "
                "catalogue is for describing variation at those positions, never for interpreting a patient's result: "
                "use a validated interpretation tool for that.",
    },
    "cov-rdb": {
        "pathogen": "sars-cov-2",
        "name": "Stanford Coronavirus Antiviral Resistance Database (CoV-RDB)",
        "url": "https://github.com/hivdb/covid-drdb-payload",
        "landing": "https://covdb.stanford.edu/",
        "licence": "CC BY-SA 4.0 (hivdb/covid-drdb-payload); attribution and share-alike required",
        "redistributable": True,
        "covers": "substitutions selected in vitro under a named antiviral compound, in the gene the study reported them in",
        "format": "tables/invitro_selection_results/*.csv (ref_name, rx_name, gene, position, amino_acid), "
                  "tables/compounds.csv (which rx_name values are antiviral compounds) and tables/ref_amino_acid.csv "
                  "(the reference residue at each position), from the repository's master branch",
        "note": "Only the in-vitro selection tables are read. The database also records fold changes for whole isolates, "
                "which carry many substitutions at once: attributing an isolate's fold change to one of them would be "
                "inventing a claim the source does not make. Antibody data are left alone, since this screen is for "
                "antiviral target sites.",
    },
    "flu-resistance": {
        "pathogen": "influenza-a",
        "name": "BU-ISCIII influenza antiviral resistance tables",
        "url": "https://github.com/BU-ISCIII/flu_resistance",
        "landing": "https://github.com/BU-ISCIII/flu_resistance",
        "licence": "GPL-3.0. Redistribution is permitted under that licence's terms, which this project has not "
                   "adopted, so GenoSuv fetches it for you rather than shipping it",
        "redistributable": False,
        "covers": "substitutions in PB2, PB1, PA, HA, NP, NA and M2 that the compiled tables associate with a named "
                  "influenza antiviral, with the strain, the inhibition level and how the substitution was observed",
        "format": "data/mutations_data.json (one record per observation: a mutation column per gene, strain, "
                  "antiviral_resistance, resistance_level, mutation_origin, references)",
        "note": "A record naming substitutions in two genes, or two substitutions together, is not a set of independent "
                "markers and is reported as a problem. The evidence tier is read from the record's own mutation_origin "
                "(clinical samples, serial passaging, reverse genetics), never assumed. The inhibition level is the "
                "source's own code and is passed through unexpanded.",
    },
    "hcv-glue": {
        "pathogen": "hcv",
        "name": "HCV-GLUE geno2pheno resistance rules",
        "url": "https://github.com/giffordlabcvr/HCV-GLUE",
        "landing": "http://hcv-glue.cvr.gla.ac.uk/",
        "licence": "not stated in the repository; fetch it yourself and check with the authors before redistributing",
        "redistributable": False,
        "covers": "NS3, NS5A and NS5B substitutions the geno2pheno rule set associates with direct-acting antivirals, "
                  "with the subtype each rule applies to and the study behind it",
        "format": "tabular/geno2Pheno/geno2PhenoDrugResistance.txt (Drugs, Region, Rule Definitions, Rule for Subtype, "
                  "Predictions, Reference), tab-separated",
        "note": "Rules naming more than one substitution, a deletion, or any residue at a position are reported as "
                "problems rather than split into single markers, because a combination rule is not a set of independent "
                "markers. The licence is unstated, so GenoSuv will fetch this for you but will not ship it.",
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


TIER_MEANING = {
    "A": "a reviewed, sourced catalogue ships: markers can be screened and named",
    "B": "sourced markers exist but nobody has reviewed them here, or a registered source can be fetched as draft rows",
    "C": "no sourced catalogue and no registered source: the screen has nothing to look at for this pathogen",
}


def tier_of(pathogen: str, shipped: dict | None = None) -> tuple:
    """(tier, why). Derived from what this build actually holds, never from what anyone remembers.

    A pathogen is tier A only when a reviewed row ships for it. Draft rows, or a registered source with a
    parser that could produce them, are tier B: real provenance, not yet checked by a person. Everything else
    is tier C, which is a statement about this build and not about the virus.
    """
    got = shipped if shipped is not None else load(pathogen)
    src_id = next((sid for sid, s in SOURCES.items() if s["pathogen"] == pathogen), "")
    if got["reviewed"]:
        return "A", f"{len(got['reviewed'])} reviewed row(s) ship for {pathogen}"
    if got["draft"]:
        return "B", f"{len(got['draft'])} sourced row(s) ship for {pathogen}, none reviewed yet"
    if src_id and _PARSERS.get(src_id):
        return "B", f"no catalogue ships, but `genosuv fetch-catalogue --source {src_id}` can fetch draft rows"
    if src_id:
        return "B", f"a source is registered ({SOURCES[src_id]['name']}) but has no parser in this build; download it by hand"
    return "C", f"no sourced catalogue ships for {pathogen} and no public source is registered here"


def status() -> list:
    """One row per pathogen profile: does a catalogue ship, how many rows, how many reviewed, which source, which tier."""
    from . import pathogens
    out = []
    for pid in sorted(pathogens.ids()):
        got = load(pid)
        src = next((s for s in SOURCES.values() if s["pathogen"] == pid), None)
        tier, why = tier_of(pid, got)
        out.append({"pathogen": pid, "markers": len(got["markers"]), "reviewed": len(got["reviewed"]),
                    "source": (src or {}).get("name", ""), "source_url": (src or {}).get("url", ""),
                    "shipped": bool(got["markers"]), "reason": got["empty_reason"],
                    "tier": tier, "tier_reason": why, "fetchable": bool(src and _PARSERS.get(
                        next((sid for sid, x in SOURCES.items() if x is src), "")))})
    return out


def write_catalogue(pathogen: str, rows: list, source_id: str, dest=None) -> dict:
    """Write draft catalogue rows for review. Never marks anything reviewed; that is a person's decision."""
    src = SOURCES.get(source_id, {})
    d = Path(dest) if dest else (DATA / str(pathogen).lower())
    # Shipping is a different act from fetching. A source whose licence does not clearly permit redistribution
    # may be fetched into a folder of the user's choosing, but never written into the data GenoSuv ships.
    if src and not src.get("redistributable", False):
        try:
            inside = d.resolve().is_relative_to(DATA.resolve())
        except AttributeError:                                     # Python without is_relative_to
            inside = str(d.resolve()).startswith(str(DATA.resolve()))
        if inside:
            return {"dir": str(d), "written": 0, "problems": [{
                "line": 0, "code": "not_redistributable",
                "message": (f"{src.get('name', source_id)}: {src.get('licence', 'the licence is unstated')}. "
                            "It can be fetched to a folder you choose with --dest, but it is not written into the "
                            "catalogue GenoSuv ships.")}]}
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
        f"- Rows: {len(usable)} (all written as `draft`)\n"
        f"- Redistribution: {'permitted by the licence above, with its attribution terms' if src.get('redistributable') else 'NOT established - this copy is for your own use; check with the source before passing it on'}\n\n"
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
    got = parser(get or fetchacc._get, src)
    # A parser may hand back problems of its own: rows of the source it could read but not turn into a marker.
    rows, parser_problems = got if isinstance(got, tuple) else (got, [])
    usable, problems = validate(rows)
    problems = list(parser_problems) + problems
    if dest:
        written = write_catalogue(src["pathogen"], usable, source_id, dest)
        problems += written.get("problems", [])
    return {"rows": usable, "problems": problems, "source": src}


HIVFACTS = "https://raw.githubusercontent.com/hivdb/hivfacts/main/data/"


def _parse_hivdb(get, src) -> list:
    """HIVDB's own mutation lists, from hivdb/hivfacts, into catalogue rows.

    Three files, each read for one thing: `drms_hiv1.csv` says which gene, position and amino acid HIVDB
    treats as drug-associated and for which drug class; `genes_hiv1.json` gives the reference residue at that
    position (so a row carries the wildtype it is a change from, and a position past the end of the protein is
    caught); `drug-classes_hiv1.json` turns a class code into its full name.

    The list states no per-row evidence, so every row is written `catalogue_listed`, never `clinical`. An
    insertion or deletion ('_' and '-' in the source) is kept, because a deletion at a target site is exactly
    the kind of thing the screen should look for, but it carries no residue letter.
    """
    import csv
    import io
    import json as _json

    genes = _json.loads(get(HIVFACTS + "genes_hiv1.json"))
    ref = {}
    for g in genes:
        name = g.get("abstractGene") or g.get("name")
        if name and g.get("refSequence"):
            ref[str(name)] = str(g["refSequence"])
    classes = {}
    for c in _json.loads(get(HIVFACTS + "drug-classes_hiv1.json")):
        if c.get("name"):
            classes[str(c["name"])] = str(c.get("fullName") or c["name"])
    if not ref or not classes:
        raise ValueError("hivfacts returned no gene reference sequences or no drug classes; the layout has changed")

    text = get(HIVFACTS + "drms_hiv1.csv")
    if isinstance(text, bytes):
        text = text.decode("utf-8", "replace")
    # One mutation can be listed for more than one drug class (RT M184I is listed twice). That is one marker
    # with two classes behind it, not two markers, so the classes are collected onto a single row.
    seen: dict = {}
    order: list = []
    for i, r in enumerate(csv.DictReader(io.StringIO(text)), start=2):
        gene = str(r.get("gene") or "").strip()
        klass = str(r.get("drug_class") or "").strip()
        aa = str(r.get("aa") or "").strip()
        try:
            pos = int(str(r.get("position") or "").strip())
        except ValueError:
            continue
        if not gene or not aa:
            continue
        seq = ref.get(gene, "")
        wild = seq[pos - 1] if 0 < pos <= len(seq) else ""
        key = (gene, pos, aa)
        if key not in seen:
            seen[key] = {"_line": i, "gene": gene, "pos": pos, "aa": aa, "wild": wild, "classes": []}
            order.append(key)
        if klass and klass not in seen[key]["classes"]:
            seen[key]["classes"].append(klass)

    rows = []
    for key in order:
        e = seen[key]
        kind = {"_": "insertion", "-": "deletion"}.get(e["aa"], "")
        names = [classes.get(c, c) for c in e["classes"]]
        drugs = ", ".join(names)
        what = f"a {kind} at a drug-resistance position" if kind else "a drug-resistance mutation"
        rows.append({
            "_line": e["_line"],
            "marker_id": f"{e['gene']}:{e['wild'] or 'X'}{e['pos']}{e['aa']}",
            "target_id": e["gene"],
            "position": e["pos"],
            "wildtype": e["wild"],
            "alt": e["aa"],
            "drug": drugs,
            "effect": f"listed by HIVDB as {what} for {drugs or 'an unnamed drug class'}",
            "evidence": "catalogue_listed",
            "source": "HIVDB mutation list (hivdb/hivfacts, data/drms_hiv1.csv), drug class(es) " + ("/".join(e["classes"]) or "unstated"),
            "status": "draft",
        })
    if not rows:
        raise ValueError("hivfacts drms_hiv1.csv parsed to no rows; the layout has changed")
    return rows


def protein_lengths(get=None) -> dict:
    """Residue counts per HIV-1 gene, from the same source the parser anchors positions to."""
    import json as _json
    if get is None:
        from . import fetchacc
        get = fetchacc._get
    out = {}
    for g in _json.loads(get(HIVFACTS + "genes_hiv1.json")):
        name = g.get("abstractGene") or g.get("name")
        if name and g.get("refSequence"):
            out[str(name)] = len(str(g["refSequence"]))
    return out


COVDB_RAW = "https://raw.githubusercontent.com/hivdb/covid-drdb-payload/master/"
COVDB_TREE = "https://api.github.com/repos/hivdb/covid-drdb-payload/git/trees/master?recursive=1"
HCVGLUE_RULES = ("https://raw.githubusercontent.com/giffordlabcvr/HCV-GLUE/master/"
                 "tabular/geno2Pheno/geno2PhenoDrugResistance.txt")


def _csv_rows(text) -> list:
    """Rows of a CSV, tolerating a byte-order mark and blank trailing lines."""
    import csv
    import io
    if isinstance(text, bytes):
        text = text.decode("utf-8", "replace")
    return [r for r in csv.DictReader(io.StringIO(text.lstrip("\ufeff"))) if any((v or "").strip() for v in r.values())]


def _parse_covdb(get, src) -> list:
    """CoV-RDB's in-vitro selection tables: substitutions that arose under a named antiviral in culture.

    This reads the one part of the database that speaks about a single substitution. The fold-change tables
    describe whole isolates, which carry many substitutions at once, so attributing an isolate's fold change
    to one of them would be inventing a claim the source does not make; those tables are left alone, as are
    the antibody tables, since this screen is for antiviral target sites.

    Three files do the work: the selection tables say which substitution arose under which treatment, the
    compound table says which of those treatments are antiviral compounds rather than antibodies or plasma,
    and the reference-residue table gives the wildtype residue and the length of each gene.
    """
    import json as _json

    compounds, by_abbrev = {}, {}
    for row in _csv_rows(get(COVDB_RAW + "tables/compounds.csv")):
        name = (row.get("drug_name") or "").strip()
        if not name:
            continue
        compounds[name.lower()] = name
        abbrev = (row.get("abbreviation_name") or "").strip()
        if abbrev:
            by_abbrev[abbrev.lower()] = name
    if not compounds:
        raise ValueError("CoV-RDB compounds.csv listed no antiviral compound; the layout has changed")

    # The database names some genes more than once (nsp5, 3CL and 3CLpro are one gene). Without resolving the
    # synonyms the same residue arrives twice under two names, and the wildtype lookup misses for one of them.
    canonical = {}
    for row in _csv_rows(get(COVDB_RAW + "tables/gene_synonyms.csv")):
        gene = (row.get("gene") or "").strip()
        syn = (row.get("synonym") or "").strip()
        if gene and syn:
            canonical[syn.lower()] = gene

    ref_aa, lengths = {}, {}
    for row in _csv_rows(get(COVDB_RAW + "tables/ref_amino_acid.csv")):
        gene = (row.get("gene") or "").strip()
        aa = (row.get("amino_acid") or "").strip()
        try:
            pos = int((row.get("position") or "").strip())
        except ValueError:
            continue
        if gene and aa:
            ref_aa[(gene, pos)] = aa
            lengths[gene] = max(lengths.get(gene, 0), pos)
    if not ref_aa:
        raise ValueError("CoV-RDB ref_amino_acid.csv gave no reference residue; the layout has changed")

    tree = _json.loads(get(COVDB_TREE))
    files = sorted(t["path"] for t in tree.get("tree", [])
                   if str(t.get("path", "")).startswith("tables/invitro_selection_results/")
                   and str(t.get("path", "")).endswith(".csv"))
    if not files:
        raise ValueError("CoV-RDB holds no tables/invitro_selection_results/*.csv; the layout has changed")

    seen, order = {}, []
    for path in files:
        for row in _csv_rows(get(COVDB_RAW + path)):
            gene = (row.get("gene") or "").strip()
            gene = canonical.get(gene.lower(), gene)
            aa = (row.get("amino_acid") or "").strip()
            rx = (row.get("rx_name") or "").strip()
            ref = (row.get("ref_name") or "").strip()
            try:
                pos = int((row.get("position") or "").strip())
            except ValueError:
                continue
            drug = compounds.get(rx.lower()) or by_abbrev.get(rx.lower())
            if not gene or not aa or not drug:
                continue                                           # an antibody or plasma arm: not a target-site drug
            key = (gene, pos, aa)
            if key not in seen:
                seen[key] = {"drugs": [], "refs": [], "files": []}
                order.append(key)
            got = seen[key]
            if drug not in got["drugs"]:
                got["drugs"].append(drug)
            if ref and ref not in got["refs"]:
                got["refs"].append(ref)
            name = path.rsplit("/", 1)[-1]
            if name not in got["files"]:
                got["files"].append(name)

    rows = []
    for i, (gene, pos, aa) in enumerate(order, start=2):
        got = seen[(gene, pos, aa)]
        wild = ref_aa.get((gene, pos), "")
        drugs = ", ".join(sorted(got["drugs"]))
        rows.append({
            "_line": i,
            "marker_id": f"{gene}:{wild or 'X'}{pos}{aa}",
            "target_id": gene,
            "position": pos,
            "wildtype": wild,
            "alt": aa,
            "drug": drugs,
            "effect": f"selected in culture under {drugs}",
            "evidence": "in_vitro_selection",
            "source": ("CoV-RDB in-vitro selection (hivdb/covid-drdb-payload, "
                       + ", ".join(f"tables/invitro_selection_results/{f}" for f in sorted(got["files"])[:3])
                       + "), " + ("; ".join(sorted(got["refs"])) or "reference not named")),
            "status": "draft",
        })
    if not rows:
        raise ValueError("CoV-RDB in-vitro selection tables parsed to no antiviral row; the layout has changed")
    return rows


def covdb_protein_lengths(get=None) -> dict:
    """Residue counts per SARS-CoV-2 gene, from the same table the parser takes wildtype residues from."""
    if get is None:
        from . import fetchacc
        get = fetchacc._get
    lengths = {}
    for row in _csv_rows(get(COVDB_RAW + "tables/ref_amino_acid.csv")):
        gene = (row.get("gene") or "").strip()
        try:
            pos = int((row.get("position") or "").strip())
        except ValueError:
            continue
        if gene:
            lengths[gene] = max(lengths.get(gene, 0), pos)
    return lengths


def _parse_hcvglue(get, src) -> list:
    """HCV-GLUE's geno2pheno rule table: one row per rule, most of them a single substitution.

    A rule naming two substitutions together, a deletion, or any residue at a position is not a set of
    independent markers, and splitting it into one would change what the source says. Those rules come back as
    problems, with their line number, so they appear in the report instead of disappearing.

    Returns (rows, problems): a parser may report problems of its own beside the rows it could read.
    """
    import csv
    import io
    import re

    text = get(HCVGLUE_RULES)
    if isinstance(text, bytes):
        text = text.decode("utf-8", "replace")
    reader = csv.DictReader(io.StringIO(text.lstrip("\ufeff")), delimiter="\t")
    simple = re.compile(r"^(\d+)([A-Z])$")
    seen, order, problems = {}, [], []
    for i, row in enumerate(reader, start=2):
        rule = (row.get("Rule Definitions") or "").strip()
        region = (row.get("Region") or "").strip()
        drug = (row.get("Drugs") or "").strip()
        subtype = (row.get("Rule for Subtype") or "").strip()
        prediction = (row.get("Predictions") or "").strip()
        reference = (row.get("Reference") or "").strip()
        if not rule and not region:
            continue                                               # a blank spacer row
        m = simple.match(rule)
        if not region or not m:
            problems.append({"line": i, "code": "rule_not_a_single_substitution",
                             "message": f"'{rule or 'blank'}' ({region or 'no region'}, {drug or 'no drug'}) names more than "
                                        "one substitution, a deletion or any residue, so it is not a marker on its own"})
            continue
        pos, aa = int(m.group(1)), m.group(2)
        key = (region, pos, aa)
        if key not in seen:
            seen[key] = {"drugs": [], "subtypes": [], "refs": [], "predictions": []}
            order.append((key, i))
        got = seen[key]
        for field, value in (("drugs", drug), ("subtypes", subtype), ("refs", reference), ("predictions", prediction)):
            if value and value not in got[field]:
                got[field].append(value)

    rows = []
    for (region, pos, aa), line in order:
        got = seen[(region, pos, aa)]
        drugs = ", ".join(sorted(got["drugs"])) or "an unnamed direct-acting antiviral"
        subtypes = ", ".join(sorted(got["subtypes"]))
        worst = "resistant" if any(p.lower() == "resistant" for p in got["predictions"]) else \
                ("possibly resistant" if got["predictions"] else "association stated without a level")
        rows.append({
            "_line": line,
            "marker_id": f"{region}:X{pos}{aa}",
            "target_id": region,
            "position": pos,
            "wildtype": "",                                        # the rule table states the change, not the residue it replaces
            "alt": aa,
            "drug": drugs,
            "effect": f"geno2pheno rule: {worst} to {drugs}" + (f" in subtype {subtypes}" if subtypes else ""),
            "evidence": "catalogue_listed",
            "source": ("HCV-GLUE geno2pheno rules (giffordlabcvr/HCV-GLUE, tabular/geno2Pheno/"
                       "geno2PhenoDrugResistance.txt), " + ("; ".join(sorted(got["refs"])) or "reference not named")),
            "status": "draft",
        })
    if not rows:
        raise ValueError("the HCV-GLUE rule table parsed to no single-substitution rule; the layout has changed")
    return rows, problems                                          # a parser may return its own problems beside the rows


FLU_MUTATIONS = "https://raw.githubusercontent.com/BU-ISCIII/flu_resistance/main/data/mutations_data.json"
FLU_GENES = ("PB2", "PB1", "PA", "HA", "NP", "NA", "M2")
# How the record says the substitution was observed, mapped to the tiers this schema already has. The strongest
# wins when a record names several, and anything unrecognised falls to the weakest rather than being guessed up.
FLU_ORIGIN_TIERS = (("clinical", "clinical"), ("serial passaging", "in_vitro_selection"),
                    ("reverse genetics", "in_vitro_phenotype"))


def _parse_flu(get, src) -> list:
    """The BU-ISCIII influenza tables: one record per observed substitution under a named antiviral.

    Each record names the gene by which mutation column it fills, so a record filling two columns describes two
    substitutions seen together, not two markers; the same is true of a cell reading "E119D + H275Y". Those
    come back as problems with the record number, because splitting them would say something the source does
    not. The evidence tier is read from the record's own account of how the substitution was observed.

    Returns (rows, problems).
    """
    import json as _json
    import re

    text = get(FLU_MUTATIONS)
    if isinstance(text, bytes):
        text = text.decode("utf-8", "replace")
    try:
        records = _json.loads(text)
    except ValueError as e:
        raise ValueError(f"the influenza mutation table is not readable JSON: {e}")
    if not isinstance(records, list) or not records:
        raise ValueError("the influenza mutation table holds no records; the layout has changed")
    if not any(f"mutation_{g}" in (records[0] or {}) for g in FLU_GENES):
        raise ValueError("the influenza mutation table has no per-gene mutation column; the layout has changed")

    simple = re.compile(r"^([A-Z])(\d+)([A-Z])$")
    seen, order, problems = {}, [], []
    for i, rec in enumerate(records, start=1):
        filled = [(g, (rec.get(f"mutation_{g}") or "").strip()) for g in FLU_GENES]
        filled = [(g, v) for g, v in filled if v]
        drug = (rec.get("antiviral_resistance") or "").strip()
        strain = (rec.get("strain") or "").strip()
        if not filled:
            continue                                               # a spacer or header artefact: nothing named
        if len(filled) > 1:
            problems.append({"line": i, "code": "substitutions_in_two_genes",
                             "message": f"record {i} ({drug or 'no drug'}, {strain or 'no strain'}) names substitutions in "
                                        + " and ".join(g for g, _ in filled)
                                        + ", which were seen together and are not independent markers"})
            continue
        gene, value = filled[0]
        m = simple.match(" ".join(value.split()))
        if not m:
            problems.append({"line": i, "code": "not_a_single_substitution",
                             "message": f"record {i} ({gene}, {drug or 'no drug'}) reads '{' '.join(value.split())}', which names "
                                        "more than one substitution or is not a plain residue change"})
            continue
        wild, pos, alt = m.group(1), int(m.group(2)), m.group(3)
        origin = " ".join((rec.get("mutation_origin") or "").split()).lower()
        tier = "catalogue_listed"
        for word, mapped in FLU_ORIGIN_TIERS:
            if word in origin:
                tier = mapped
                break                                              # the tuple is ordered strongest first
        key = (gene, pos, alt)
        if key not in seen:
            seen[key] = {"_line": i, "wild": wild, "drugs": [], "strains": [], "levels": [], "refs": [], "tier": tier}
            order.append(key)
        got = seen[key]
        if TIERS.index(tier) < TIERS.index(got["tier"]):
            got["tier"] = tier                                     # the strongest evidence across records wins
        for field, value_ in (("drugs", drug), ("strains", strain),
                              ("levels", (rec.get("resistance_level") or "").strip())):
            if value_ and value_ not in got[field]:
                got[field].append(value_)
        for ref in re.findall(r"\d+", str(rec.get("references") or "")):
            if ref not in got["refs"]:
                got["refs"].append(ref)

    rows = []
    for gene, pos, alt in order:
        got = seen[(gene, pos, alt)]
        drugs = ", ".join(sorted(got["drugs"])) or "an unnamed influenza antiviral"
        levels = "/".join(sorted(got["levels"]))
        strains = ", ".join(sorted(got["strains"]))
        rows.append({
            "_line": got["_line"],
            "marker_id": f"{gene}:{got['wild']}{pos}{alt}",
            "target_id": gene,
            "position": pos,
            "wildtype": got["wild"],
            "alt": alt,
            "drug": drugs,
            "effect": (f"reported against {drugs}"
                       + (f" at the source's inhibition level {levels}" if levels else "")
                       + (f", in {strains}" if strains else "")),
            "evidence": got["tier"],
            "source": ("BU-ISCIII influenza resistance tables (BU-ISCIII/flu_resistance, data/mutations_data.json)"
                       + (", references " + ", ".join(sorted(got["refs"], key=int)[:8]) if got["refs"] else "")),
            "status": "draft",
        })
    if not rows:
        raise ValueError("the influenza mutation table parsed to no single-substitution record; the layout has changed")
    return rows, problems


_PARSERS: dict = {"hivdb": _parse_hivdb, "cov-rdb": _parse_covdb, "hcv-glue": _parse_hcvglue, "flu-resistance": _parse_flu}     # source id -> callable(get, source) -> rows. Per source, never generic.
