"""Starting a study from something other than reads: finished genomes, a ready alignment, or a ready tree.

`import_study` checks what the user supplied, renames sequences to the pipeline's `sample|SEGMENT` form, and writes what the
workflow's later stages read:

    consensus/<id>.consensus.fasta   one file per sample (alignments are un-gapped), the same files the genome stages read
    alignments/<SEG>.aln.fasta       alignments with ids `sample|SEG` (only when an alignment was given)
    trees/<SEG>.treefile             trees with tips renamed the same way (only when a tree was given)
    prepare/                         metadata.clean.tsv + crosswalk.tsv (a minimal row per sample when there is no metadata)
    study_input.tsv                  what was found and what was changed, per segment

A bad input is refused with the reason (unequal alignment lengths, a tree with a tip that has no sequence, a name used twice) instead of
giving a tree that quietly means something else.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

from . import inputs, pathogens

IUPAC = set("ACGTURYKMSWBDHVN-?.*")
ALN_EXT = (".aln.fasta", ".aln.fa", ".aln.fna", ".aln", ".fasta", ".fa", ".fna", ".fas")
TREE_EXT = (".treefile", ".nwk", ".newick", ".tree", ".tre", ".nex")


class StudyInputError(ValueError):
    pass


# ---------------------------------------------------------------- names
def _stem(name: str, exts) -> str:
    low = name.lower()
    for e in sorted(exts, key=len, reverse=True):
        if low.endswith(e):
            return name[: -len(e)]
    return name


def segment_of(path: Path, exts, prof=None) -> str:
    """The segment a file holds, from its name (S.aln.fasta, Lassa_L.treefile ...); a single-segment pathogen needs no label."""
    prof = prof or pathogens.active()
    ids = {i.upper(): i for i in prof.segment_ids}
    stem = _stem(path.name, exts)
    for part in reversed(re.split(r"[._\-\s]+", stem)):
        if part.upper() in ids:
            return ids[part.upper()]
    if len(ids) == 1:
        return next(iter(ids.values()))
    raise StudyInputError(f"{path.name}: cannot tell which segment this is ({', '.join(prof.segment_ids)}): name it <segment>.aln.fasta, e.g. {prof.segment_ids[0]}.aln.fasta")


def tip_id(raw: str, seg: str) -> str:
    """The sample part of a sequence name: first word, minus a trailing |SEG; other '|' become '_' (3-field ids mean 'reference')."""
    h = (raw.split() or [raw])[0]
    parts = h.split("|")
    if len(parts) > 1 and parts[-1].upper() == seg.upper():
        parts = parts[:-1]
    return inputs.sanitise_id("_".join(parts))


def _files(path: str | Path, exts) -> list[Path]:
    p = Path(str(path).strip().strip('"'))
    if not p.exists():
        raise StudyInputError(f"{p}: not found")
    fs = [p] if p.is_file() else sorted(f for f in p.iterdir() if f.is_file() and f.name.lower().endswith(exts))
    if not fs:
        raise StudyInputError(f"{p}: no files with these extensions: {', '.join(exts)}")
    return fs


# ---------------------------------------------------------------- alignments
def read_alignment(path: Path, seg: str) -> tuple[dict, list[str]]:
    """{sample_id: aligned sequence} for one segment; raises StudyInputError for a file that is not an alignment."""
    recs = inputs._read_fasta(path)
    if len(recs) < 2:
        raise StudyInputError(f"{path.name}: an alignment needs at least 2 sequences (found {len(recs)})")
    out, notes, seen = {}, [], {}
    for h, s in recs:
        sid = tip_id(h, seg)
        if sid in out:
            raise StudyInputError(f"{path.name}: the name '{sid}' is used by two sequences ('{seen[sid][:40]}' and '{h[:40]}')")
        seq = s.upper().replace(".", "-").replace("U", "T")
        bad = sorted(set(seq) - IUPAC)
        if bad:
            raise StudyInputError(f"{path.name}: '{h[:40]}' has characters that are not nucleotides or gaps: {''.join(bad)[:10]}")
        out[sid], seen[sid] = seq, h
    lens = {len(s) for s in out.values()}
    if len(lens) > 1:
        by = {}
        for k, s in out.items():
            by.setdefault(len(s), []).append(k)
        raise StudyInputError(f"{path.name}: the sequences have different lengths ({', '.join(f'{n}: {len(v)} sequences' for n, v in sorted(by.items()))}); "
                              "this is not an alignment. Align it first (for example with MAFFT) or give the genomes (--fasta_dir) and let the pipeline align them")
    n = lens.pop()
    allgap = [k for k, s in out.items() if set(s) <= set("-N?")]
    if allgap:
        notes.append(f"{len(allgap)} sequence(s) are all gaps or N and carry no information: {', '.join(allgap[:5])}")
    return out, notes


def write_aln(aln: dict, seg: str, path: Path):
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for k, s in aln.items():
            f.write(f">{k}|{seg}\n")
            for i in range(0, len(s), 80):
                f.write(s[i:i + 80] + "\n")


# ---------------------------------------------------------------- trees (Newick)
def _tokens(text: str):
    for m in re.finditer(r"\s*(\[[^\]]*\]|'(?:[^']|'')*'|[(),;:]|[^\s(),;:\[\]']+)", text):
        yield m.group(1)


def parse_newick(text: str):
    """(nodes, root) where a node is {'label', 'length', 'kids'}; raises StudyInputError for something that is not a Newick tree."""
    toks = [t for t in _tokens(text) if not t.startswith("[")]
    if not toks or ";" not in toks:
        raise StudyInputError("not a Newick tree (it must end with ';')")
    pos = [0]

    def peek():
        return toks[pos[0]] if pos[0] < len(toks) else None

    def take():
        t = peek()
        pos[0] += 1
        return t

    def node():
        n = {"label": "", "length": None, "kids": []}
        if peek() == "(":
            take()
            while True:
                n["kids"].append(node())
                t = take()
                if t == ",":
                    continue
                if t == ")":
                    break
                raise StudyInputError("the tree is not well formed (unbalanced brackets)")
        t = peek()
        if t is not None and t not in ",():;":
            n["label"] = take()
        if peek() == ":":
            take()
            n["length"] = take()
        return n

    root = node()
    if peek() != ";":
        raise StudyInputError("the tree is not well formed (text after the root)")
    return root


def tips(node) -> list:
    return [node] if not node["kids"] else [t for k in node["kids"] for t in tips(k)]


def _unquote(s: str) -> str:
    return s[1:-1].replace("''", "'") if len(s) > 1 and s[0] == s[-1] == "'" else s


def to_newick(node) -> str:
    inner = "(" + ",".join(to_newick(k) for k in node["kids"]) + ")" if node["kids"] else ""
    return inner + node["label"] + (f":{node['length']}" if node["length"] is not None else "")


def read_tree(path: Path, seg: str) -> tuple[dict, list[str]]:
    text = path.read_text(encoding="utf-8", errors="replace")
    if "#NEXUS" in text.upper()[:20]:
        m = re.search(r"tree\s+\S+\s*=\s*(?:\[&[UR]\]\s*)?([^;]*;)", text, re.IGNORECASE)
        if not m:
            raise StudyInputError(f"{path.name}: no tree found in the NEXUS file")
        text = m.group(1)
    root = parse_newick(text)
    ts = tips(root)
    if len(ts) < 3:
        raise StudyInputError(f"{path.name}: a tree needs at least 3 tips (found {len(ts)})")
    seen, notes = {}, []
    for t in ts:
        raw = _unquote(t["label"])
        if not raw:
            raise StudyInputError(f"{path.name}: a tip has no name")
        sid = tip_id(raw, seg)
        if sid in seen:
            raise StudyInputError(f"{path.name}: the tip name '{sid}' appears twice")
        seen[sid] = raw
        t["label"] = f"{sid}|{seg}"
    if all(t["length"] is None for t in tips(root)):
        notes.append("the tree has no branch lengths: tools that need them (TreeTime, root-to-tip) will refuse")
    return root, notes


# ---------------------------------------------------------------- the whole import
def _write_consensus(by_sample: dict, outdir: Path):
    d = Path(outdir) / "consensus"
    d.mkdir(parents=True, exist_ok=True)
    for sid, segs in by_sample.items():
        with open(d / f"{sid}.consensus.fasta", "w", encoding="utf-8", newline="\n") as f:
            for seg in sorted(segs, key=lambda s: pathogens.active().segment_ids.index(s)):
                f.write(f">{sid}|{seg}\n")
                seq = segs[seg]
                for i in range(0, len(seq), 70):
                    f.write(seq[i:i + 70] + "\n")


def import_study(outdir: str | Path, genomes_dir=None, alignment_dir=None, tree_dir=None, metadata=None, mapping=None) -> dict:
    """Check and convert the inputs; returns a summary dict (also written to study_input.tsv). Raises StudyInputError."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    prof = pathogens.active()
    rows, warnings, by_sample, ids = [], [], {}, {}

    if genomes_dir:
        man = inputs.detect_input(genomes_dir, kind="fasta")
        if man["kind"] != "fasta" or not man["samples"]:
            raise StudyInputError("; ".join(man.get("warnings") or ["no genomes were found"]))
        warnings += man["warnings"]
        inputs.stage_genomes(man, out)
        for s in man["samples"]:
            ids.setdefault(s["id"], s["orig"])
        for s in man["samples"]:
            for r in s["records"]:
                rows.append({"kind": "genomes", "segment": r["segment"], "sample": s["id"], "length": r["length"], "note": ""})

    if alignment_dir:
        (out / "alignments").mkdir(exist_ok=True)
        seen_seg = set()
        for f in _files(alignment_dir, ALN_EXT):
            seg = segment_of(f, ALN_EXT, prof)
            if seg in seen_seg:
                raise StudyInputError(f"{f.name}: a second alignment for segment {seg}")
            seen_seg.add(seg)
            aln, notes = read_alignment(f, seg)
            write_aln(aln, seg, out / "alignments" / f"{seg}.aln.fasta")
            for sid, s in aln.items():
                ids.setdefault(sid, sid)
                by_sample.setdefault(sid, {})[seg] = s.replace("-", "")
            width = len(next(iter(aln.values())))
            gaps = sum(s.count("-") for s in aln.values()) / (width * len(aln))
            rows.append({"kind": "alignment", "segment": seg, "sample": f"{len(aln)} sequences", "length": width, "note": f"{100 * gaps:.1f}% gaps"})
            warnings += [f"{seg}: {n}" for n in notes]
        if not genomes_dir:
            _write_consensus(by_sample, out)

    if tree_dir:
        (out / "trees").mkdir(exist_ok=True)
        seen_seg = set()
        for f in _files(tree_dir, TREE_EXT):
            seg = segment_of(f, TREE_EXT, prof)
            if seg in seen_seg:
                raise StudyInputError(f"{f.name}: a second tree for segment {seg}")
            seen_seg.add(seg)
            root, notes = read_tree(f, seg)
            tipnames = [t["label"].split("|")[0] for t in tips(root)]
            if alignment_dir and (out / "alignments" / f"{seg}.aln.fasta").exists():
                have = {h.split("|")[0] for h, _ in inputs._read_fasta(out / "alignments" / f"{seg}.aln.fasta")}
                miss = sorted(set(tipnames) - have)
                if miss:
                    raise StudyInputError(f"{f.name}: {len(miss)} tip(s) have no sequence in the {seg} alignment, for example {', '.join(miss[:4])}: "
                                          "the tree and the alignment are not from the same sequences")
            (out / "trees" / f"{seg}.treefile").write_text(to_newick(root) + ";\n", encoding="utf-8")
            for n in tipnames:
                ids.setdefault(n, n)
            rows.append({"kind": "tree", "segment": seg, "sample": f"{len(tipnames)} tips", "length": "", "note": "; ".join(notes)})
            warnings += [f"{seg}: {n}" for n in notes]

    if not ids:
        raise StudyInputError("nothing to import: give genomes, an alignment or a tree")

    # the sample table's stand-ins when there is no quality gate (a tree or alignment was given, not reads): header-only files
    for name, hdr in (("consensus_qc.placeholder.tsv", "genome\tsegment\tlength\tcalled_bases\tn_bases\tambiguous_bases\tcompleteness\texpected_length\tstatus\tregion_completeness\ttarget_region\tregion_span\tregion_start\tregion_end\tnote"),
                      ("lineage_screen.placeholder.tsv", "genome\tsegment\tbest_reference\tlineage\tidentity\tnote")):
        (out / name).write_text(hdr + "\n", encoding="utf-8")

    man = {"kind": "fasta", "layout": "study input", "samples": [{"id": k, "orig": v, "records": []} for k, v in ids.items()],
           "warnings": warnings, "id_changes": [(v, k) for k, v in ids.items() if k != v], "n_files": len(rows)}
    res = inputs.prepare(man, out, metadata, mapping)
    with open(out / "study_input.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["kind", "segment", "sample", "length", "note"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return {"samples": len(ids), "warnings": warnings + res.get("warnings", []), "unmatched_metadata": res.get("unmatched_metadata", []),
            "unmatched_sequenced": res.get("unmatched_sequenced", []), "rows": rows}
