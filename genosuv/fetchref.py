"""Reference files that NCBI can supply, fetched on request (the user can always supply their own file instead).

* `reference_protein`: the protein of the pathogen's gene of interest (the `ref_protein` setting). Without an accession it reads the protein products of
  the pathogen profile's own RefSeq genome record from NCBI and picks the one that matches the profile's gene (by name and length); with an
  accession it fetches that protein (NP_/YP_/WP_/AAA00000) or picks from that nucleotide record. The result says whether it is identical to the protein
  the profile already carries, so a changed reference is never silent.
* `related_genomes`: RefSeq genomes of other organisms, for the `offtarget` setting (assay specificity: do the primers and probes also match
  organisms that are not the target?). The organism list is the user's to edit; the suggestions are common differentials, not a validated panel.

Only public records are fetched; no sample data is read or sent. Failures are plain-language FetchError messages.
"""
from __future__ import annotations

import json
import re
import urllib.parse
from pathlib import Path

from . import fetchacc

EUTILS = fetchacc.EUTILS
RX_PROTEIN = re.compile(r"^(?:[NYWXA]P_\d{6,9}|[A-Z]{3}\d{5,7})(?:\.\d+)?$", re.I)
MAX_GENOME_BP = 250_000

# Common differentials for a haemorrhagic-fever / febrile-illness assay panel. Suggestions only: the page lets the user edit them.
SUGGESTED_OFFTARGETS = [
    "Lymphocytic choriomeningitis mammarenavirus", "Lujo mammarenavirus", "Junin mammarenavirus", "Zaire ebolavirus",
    "Orthonairovirus haemorrhagiae", "Dengue virus 2", "Yellow fever virus", "Rift Valley fever virus", "Chikungunya virus",
]


def _fasta_records(text: str) -> list:
    """[(header, sequence)] from FASTA text."""
    out, head, seq = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if head is not None:
                out.append((head, "".join(seq)))
            head, seq = line[1:].strip(), []
        elif line.strip() and head is not None:
            seq.append(line.strip())
    if head is not None:
        out.append((head, "".join(seq)))
    return out


def _tag(header: str, key: str) -> str:
    m = re.search(r"\[" + key + r"=([^\]]*)\]", header)
    return m.group(1).strip() if m else ""


def _wrap(seq: str, n: int = 70) -> str:
    return "\n".join(seq[i:i + n] for i in range(0, len(seq), n))


def _pick(records: list, antigen: dict | None) -> tuple:
    """The CDS record matching the profile's gene of interest: the product name shares a word with it and the length is the closest to the profile's."""
    if not records:
        raise fetchacc.FetchError("NCBI returned no protein products for that record")
    if not antigen:
        raise fetchacc.FetchError("this pathogen profile names no gene of interest to choose among the record's proteins: give a protein accession (NP_..., YP_...)")
    words = {w for w in re.split(r"\W+", f"{antigen.get('product', '')} {antigen.get('gene', '')}".lower()) if len(w) > 3}
    want = int(antigen.get("protein_length") or 0)
    cands = []
    for h, s in records:
        name = f"{_tag(h, 'protein')} {_tag(h, 'gene')}".lower()
        if words and any(w in name for w in words):
            cands.append((abs(len(s) - want) if want else 0, h, s))
    if not cands:
        names = ", ".join(sorted({_tag(h, "protein") or "(unnamed)" for h, _ in records}))
        raise fetchacc.FetchError(f"none of the record's proteins ({names}) matches the gene of interest '{antigen.get('product')}': give a protein accession instead")
    cands.sort(key=lambda c: c[0])
    return cands[0][1], cands[0][2]


def reference_protein(prof, dest_dir, accession: str = "", get=fetchacc._get) -> dict:
    """Write the reference protein FASTA into dest_dir. Returns {path, protein_id, length, source, matches_profile, note}."""
    acc = (accession or "").strip()
    antigen = prof.antigen
    if acc and RX_PROTEIN.match(acc):
        txt = get(EUTILS + "efetch.fcgi?db=protein&rettype=fasta&retmode=text&id=" + urllib.parse.quote(acc))
        recs = _fasta_records(txt)
        if not recs or not recs[0][1]:
            raise fetchacc.FetchError(f"{acc}: NCBI returned no protein sequence")
        head, seq = recs[0]
        pid, source = acc, f"NCBI Protein {acc}"
    else:
        rec_acc = acc or (antigen or {}).get("derived_from") or ""
        if not rec_acc:
            raise fetchacc.FetchError("this pathogen profile has no genome record to read the protein from: give a protein accession (NP_..., YP_...)")
        txt = get(EUTILS + "efetch.fcgi?db=nuccore&rettype=fasta_cds_aa&retmode=text&id=" + urllib.parse.quote(rec_acc))
        head, seq = _pick(_fasta_records(txt), antigen)
        pid = _tag(head, "protein_id") or rec_acc
        source = f"NCBI Nucleotide {rec_acc}, protein {pid}"
    seq = seq.upper().rstrip("*")
    if len(seq) < 30 or not re.fullmatch(r"[A-Z]+", seq):
        raise fetchacc.FetchError(f"{pid}: that is not a usable protein sequence")
    mine = (antigen or {}).get("protein", "")
    same = bool(mine) and mine.upper().rstrip("*") == seq
    note = ("identical to the protein the pathogen profile already carries" if same else
            "DIFFERENT from the protein the pathogen profile carries (" + (f"{len(mine)} vs {len(seq)} amino acids" if mine else "the profile has none") +
            "): positions in the results will follow this file, not the profile")
    d = Path(dest_dir)
    d.mkdir(parents=True, exist_ok=True)
    name = _tag(head, "protein") or (antigen or {}).get("product", "protein")
    path = d / f"{prof.id}_{re.sub(r'[^A-Za-z0-9_.-]', '_', pid)}.faa"
    path.write_text(f">{pid} {name} [{prof.name}] ({source})\n{_wrap(seq)}\n", encoding="utf-8")
    return {"path": str(path), "protein_id": pid, "length": len(seq), "source": source, "matches_profile": same, "note": note}


def related_genomes(organisms, dest_dir, per_organism: int = 4, get=fetchacc._get, name: str = "offtarget_genomes.fasta") -> dict:
    """RefSeq genomes (all segments, up to `per_organism` records) of each named organism, in one FASTA. Returns {path, records: [...], missing: [...]}."""
    names = [o.strip() for o in organisms if o and o.strip()]
    if not names:
        raise fetchacc.FetchError("name at least one organism")
    if len(names) > 30:
        raise fetchacc.FetchError("at most 30 organisms at a time")
    out, records, missing = [], [], []
    for org in names:
        if not re.fullmatch(r"[A-Za-z0-9 ._()/:'-]{3,120}", org):
            raise fetchacc.FetchError(f"'{org}' is not a plain organism name")
        term = f'"{org}"[Organism] AND srcdb_refseq[PROP]'
        j = json.loads(get(EUTILS + "esearch.fcgi?db=nuccore&retmode=json&retmax=" + str(per_organism * 3) + "&term=" + urllib.parse.quote(term)))
        ids = (j.get("esearchresult") or {}).get("idlist") or []
        if not ids:
            missing.append(org)
            continue
        summ = json.loads(get(EUTILS + "esummary.fcgi?db=nuccore&retmode=json&id=" + ",".join(ids)))
        got = 0
        for uid in (summ.get("result") or {}).get("uids", []):
            r = summ["result"][uid]
            acc, ln = r.get("accessionversion") or "", int(r.get("slen") or 0)
            if not acc or ln <= 0 or ln > MAX_GENOME_BP or got >= per_organism:
                continue
            fa = get(EUTILS + "efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id=" + urllib.parse.quote(acc))
            seq = "".join(s for _, s in _fasta_records(fa)).upper()
            if not seq:
                continue
            out.append(f">{acc} {r.get('title', org)}\n{_wrap(seq)}\n")
            records.append({"organism": org, "accession": acc, "length": len(seq), "title": r.get("title", "")})
            got += 1
        if not got:
            missing.append(org)
    if not out:
        raise fetchacc.FetchError("NCBI had no RefSeq genome for any of those names (" + ", ".join(missing) + "): check the spelling against NCBI Taxonomy")
    d = Path(dest_dir)
    d.mkdir(parents=True, exist_ok=True)
    path = d / name
    path.write_text("".join(out), encoding="utf-8")
    return {"path": str(path), "records": records, "missing": missing}


def target_proteins(prof, targets: list, dest_dir, get=fetchacc._get) -> dict:
    """Reference proteins for the antiviral drug targets a user listed, one FASTA, with the accession recorded per target.

    `targets` are rows from `amr_inputs.read_targets`. For each one, in order:
      * `ref_protein_file`, when it names a readable FASTA, is used as it is;
      * `ref_accession`, when it is a protein accession, is fetched;
      * otherwise the segment's RefSeq record is read and the protein whose product name matches the target's
        `gene` is taken.

    When several proteins of a record match the gene equally well, none is chosen: the candidates are reported
    so a person can pick. Guessing here would put a result under the wrong protein, and every position in the
    screen would then be wrong without looking wrong.

    Returns {path, proteins: {target_id: {sequence, accession, length, source, how}}, problems: [...]}.
    """
    accs = ((prof.data.get("reference") or {}).get("accessions") or {}) if hasattr(prof, "data") else {}
    out, problems = {}, []
    for t in targets:
        tid, gene, seg = t.get("target_id", ""), str(t.get("gene", "")), str(t.get("segment", ""))
        local = str(t.get("ref_protein_file", "") or "").strip()
        if local:
            p = Path(local)
            if not p.is_file():
                problems.append({"target_id": tid, "code": "file_missing", "message": f"{tid}: the protein file was not found: {local}"})
                continue
            recs = _fasta_records(p.read_text(encoding="utf-8", errors="replace"))
            if not recs or not recs[0][1]:
                problems.append({"target_id": tid, "code": "file_empty", "message": f"{tid}: the protein file holds no sequence"})
                continue
            head, seq = recs[0]
            out[tid] = {"sequence": seq.upper().rstrip("*"), "accession": _tag(head, "protein_id") or "", "source": f"local file {p.name}", "how": "file"}
            continue
        acc = str(t.get("ref_accession", "") or "").strip()
        if acc and RX_PROTEIN.match(acc):
            txt = get(EUTILS + "efetch.fcgi?db=protein&rettype=fasta&retmode=text&id=" + urllib.parse.quote(acc))
            recs = _fasta_records(txt)
            if not recs or not recs[0][1]:
                problems.append({"target_id": tid, "code": "not_found", "message": f"{tid}: NCBI returned no protein sequence for {acc}"})
                continue
            out[tid] = {"sequence": recs[0][1].upper().rstrip("*"), "accession": acc, "source": f"NCBI Protein {acc}", "how": "accession"}
            continue
        record = acc or accs.get(seg) or ""
        if not record:
            problems.append({"target_id": tid, "code": "no_record",
                             "message": f"{tid}: no protein accession, no local file, and the pathogen profile has no reference record for segment '{seg}'"})
            continue
        txt = get(EUTILS + "efetch.fcgi?db=nuccore&rettype=fasta_cds_aa&retmode=text&id=" + urllib.parse.quote(record))
        recs = _fasta_records(txt)
        words = {w for w in re.split(r"\W+", gene.lower()) if len(w) > 2}
        hits = []
        for h, s in recs:
            name = f"{_tag(h, 'protein')} {_tag(h, 'gene')}".lower()
            if words and any(w in name for w in words):
                hits.append((h, s))
        if not hits:
            names = ", ".join(sorted({_tag(h, "protein") or "(unnamed)" for h, _ in recs})) or "none"
            problems.append({"target_id": tid, "code": "no_match",
                             "message": f"{tid}: no protein of {record} matches the gene '{gene}' (the record holds: {names}). Give a protein accession or a file."})
            continue
        if len(hits) > 1:
            names = ", ".join(sorted({(_tag(h, "protein_id") or "?") + " (" + (_tag(h, "protein") or "unnamed") + ")" for h, _ in hits}))
            problems.append({"target_id": tid, "code": "ambiguous_product",
                             "message": f"{tid}: '{gene}' matches more than one protein of {record}: {names}. Put one of those accessions in ref_accession; nothing was chosen for you."})
            continue
        head, seq = hits[0]
        out[tid] = {"sequence": seq.upper().rstrip("*"), "accession": _tag(head, "protein_id") or record,
                    "source": f"NCBI Nucleotide {record}, protein {_tag(head, 'protein_id') or '?'}", "how": "record"}
    for tid, rec in out.items():
        rec["length"] = len(rec["sequence"])
        if rec["length"] < 30 or not re.fullmatch(r"[A-Z*]+", rec["sequence"]):
            problems.append({"target_id": tid, "code": "not_a_protein", "message": f"{tid}: that is not a usable protein sequence"})
    out = {k: v for k, v in out.items() if v.get("length", 0) >= 30}
    d = Path(dest_dir)
    d.mkdir(parents=True, exist_ok=True)
    path = d / "amr_target_proteins.faa"
    if out:
        path.write_text("".join(f">{tid} {rec['accession']} ({rec['source']})\n{_wrap(rec['sequence'])}\n" for tid, rec in sorted(out.items())), encoding="utf-8")
    return {"path": str(path) if out else "", "proteins": out, "problems": problems}
