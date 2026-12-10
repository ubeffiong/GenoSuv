#!/usr/bin/env python3
"""Gather the files of one GenoSuv run and one comparison run into the layout `genosuv benchmark-plan --collect` reads.

Used for the first real comparison (docs/BENCHMARKING.md). It assumes nothing about the comparison tool beyond the paths you give.
`refcompare` pools every VCF record by (contig, position, ref, alt) with no sample column, so each record's contig is rewritten to
"SAMPLE|SEGMENT" here: a variant is then only shared when the same sample and segment carry it.

  benchmark_prepare_manifest.py OUTDIR --dataset ID --ours-consensus-dir DIR --ours-workdir NFWORK
        --theirs-name NAME --theirs-consensus FILE [FILE ...] --theirs-vcf SAMPLE:SEGMENT:FILE [...]
        [--ours-seconds N] [--theirs-seconds N] [--lineage-ours FILE --lineage-theirs FILE]

GenoSuv's filtered VCFs (<SEG>.flt.vcf.gz) are not published by the workflow; they are read from the Nextflow work directory of the
MAP_CONSENSUS task (the folder that also holds <sample>.consensus.fasta). That is a plain file read, nothing is re-run.
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import subprocess
import sys
from pathlib import Path


def _open(p):
    p = str(p)
    return gzip.open(p, "rt", encoding="utf-8") if p.endswith(".gz") else open(p, "rt", encoding="utf-8")


def fasta_records(path):
    name, buf = None, []
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0] if line[1:].split() else "", []
            elif name is not None:
                buf.append(line)
    if name is not None:
        yield name, "".join(buf)


def write_fasta(dest, records):
    with open(dest, "w", encoding="utf-8", newline="\n") as fh:
        for n, s in records:
            fh.write(f">{n}\n{s}\n")


def pooled_vcf(dest, items):
    """items: (sample, segment, path). Writes one VCF whose contig is SAMPLE|SEGMENT."""
    n = 0
    with open(dest, "w", encoding="utf-8", newline="\n") as out:
        out.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for sample, seg, p in items:
            with _open(p) as fh:
                for line in fh:
                    if line.startswith("#") or not line.strip():
                        continue
                    f = line.rstrip("\r\n").split("\t")
                    if len(f) < 8:
                        continue
                    f[0] = f"{sample}|{seg}"
                    out.write("\t".join(f[:8]) + "\n")
                    n += 1
    return n


def ours_vcf_items(workdir):
    """(sample, segment, flt.vcf.gz) from every MAP_CONSENSUS task folder under the Nextflow work directory.

    A folder counts only if it holds a <SEG>.flt.vcf.gz itself (later tasks hold symlinks to the consensus FASTA, not to the VCFs)."""
    items, seen = [], set()
    for vcf0 in sorted(Path(workdir).glob("*/*/*.flt.vcf.gz")):
        d = vcf0.parent
        if vcf0.is_symlink() or d in seen:
            continue
        seen.add(d)
        fas = [f for f in d.glob("*.consensus.fasta") if not f.is_symlink()]
        if len(fas) != 1:
            continue
        sid = fas[0].name[: -len(".consensus.fasta")]
        for v in sorted(d.glob("*.flt.vcf.gz")):
            items.append((sid, v.name.split(".")[0], v))
    return items


def project_to_reference(ref_fasta, records, threads=2):
    """Each (name, seq) -> (name, string of the reference's length): the base the sequence has at every reference position.

    minimap2 -ax asm5 maps the sequence to the reference; matches and mismatches give the sequence's base, a deletion gives '-', and a
    position the alignment does not cover gives 'N'. Insertions relative to the reference are dropped. This lets two consensus
    sequences whose lengths differ (each applied its own indels) be compared position by position in the reference's coordinates;
    it is a projection for comparison, not either pipeline's output."""
    ref = next(iter(fasta_records(ref_fasta)))[1]
    L = len(ref)
    out = []
    import tempfile
    for name, seq in records:
        grid = ["N"] * L
        with tempfile.TemporaryDirectory() as td:
            q = Path(td) / "q.fa"
            write_fasta(q, [(name, seq)])
            sam = subprocess.run(["minimap2", "-ax", "asm5", "-t", str(threads), "--secondary=no", str(ref_fasta), str(q)],
                                 capture_output=True, text=True, check=True).stdout
        for line in sam.splitlines():
            if line.startswith("@"):
                continue
            f = line.split("	")
            flag, pos, cigar, sq = int(f[1]), int(f[3]), f[5], f[9]
            if flag & 4 or cigar == "*":
                continue
            r, i = pos - 1, 0
            for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
                n = int(n)
                if op in "M=X":
                    grid[r:r + n] = list(sq[i:i + n].upper())
                    r += n
                    i += n
                elif op == "D":
                    grid[r:r + n] = ["-"] * n
                    r += n
                elif op in "IS":
                    i += n
        out.append((name, "".join(grid)))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir")
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--ours-consensus-dir", required=True, help="folder with <sample>.consensus.fasta from GenoSuv (>sample|SEG headers)")
    ap.add_argument("--ours-workdir", required=True)
    ap.add_argument("--theirs-name", required=True)
    ap.add_argument("--theirs-consensus", nargs="+", required=True, help="FASTA files; each record must be named SAMPLE|SEG, or give --theirs-segment for single-record files named SAMPLE.*")
    ap.add_argument("--theirs-segment", default=None, help="rename every record of a single-record file to <file stem sample>|<this segment>")
    ap.add_argument("--theirs-vcf", nargs="+", required=True, help="SAMPLE:SEGMENT:FILE")
    ap.add_argument("--project-reference", help="reference FASTA: project both sides' consensus sequences onto its coordinates first (for sequences whose lengths differ)")
    ap.add_argument("--ours-seconds", type=float)
    ap.add_argument("--theirs-seconds", type=float)
    ap.add_argument("--lineage-ours")
    ap.add_argument("--lineage-theirs")
    a = ap.parse_args(argv)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    recs = []
    for f in sorted(Path(a.ours_consensus_dir).glob("*.consensus.fasta")):
        recs += list(fasta_records(f))
    if a.project_reference:
        raw_ours = list(recs)
        write_fasta(out / "ours.raw.consensus.fasta", raw_ours)
        recs = project_to_reference(a.project_reference, recs)
    write_fasta(out / "ours.consensus.fasta", recs)
    n_ours = pooled_vcf(out / "ours.vcf", ours_vcf_items(a.ours_workdir))

    trecs = []
    for f in a.theirs_consensus:
        for name, seq in fasta_records(f):
            if a.theirs_segment:
                sid = re.sub(r"\.(consensus|fa|fasta).*$", "", Path(f).name)
                name = f"{sid}|{a.theirs_segment}"
            trecs.append((name, seq))
    if a.project_reference:
        write_fasta(out / "theirs.raw.consensus.fasta", trecs)
        trecs = project_to_reference(a.project_reference, trecs)
    write_fasta(out / "theirs.consensus.fasta", trecs)
    items = []
    for spec in a.theirs_vcf:
        sample, seg, path = spec.split(":", 2)
        items.append((sample, seg, path))
    n_theirs = pooled_vcf(out / "theirs.vcf", items)

    man = {"_dataset": a.dataset,  # not "dataset": a named dataset would restrict the reference names to the shipped list
           
           "ours": {"consensus": "ours.consensus.fasta", "vcf": "ours.vcf"},
           "references": {a.theirs_name: {"consensus": "theirs.consensus.fasta", "vcf": "theirs.vcf"}}}
    if a.ours_seconds:
        man["ours"]["seconds"] = a.ours_seconds
    if a.theirs_seconds:
        man["references"][a.theirs_name]["seconds"] = a.theirs_seconds
    if a.lineage_ours and a.lineage_theirs:
        man["ours"]["lineage"], man["references"][a.theirs_name]["lineage"] = a.lineage_ours, a.lineage_theirs
    (out / "manifest.json").write_text(json.dumps(man, indent=1) + "\n", encoding="utf-8")
    print(f"ours: {len(recs)} consensus records, {n_ours} VCF records; {a.theirs_name}: {len(trecs)} consensus records, {n_theirs} VCF records")
    return 0


if __name__ == "__main__":
    sys.exit(main())
