"""`genosuv posmap`: which positions of the reference each genome can actually speak to.

Turns an alignment into a per-position evidence track per genome (called, masked, ambiguous, a called
deletion, or absent), and writes the aggregates every later analysis should take its denominators from.
Nothing here is per-patient beyond the per-sample summary, which stays in the run folder: the site matrix the
dashboard reads carries no sample identifier at all.

    genosuv posmap 07_phylo/S.aln.fasta --segment S --outdir 31_posmap
"""
from __future__ import annotations

import json
from pathlib import Path

OUTDIR = "31_posmap"


def _write_tsv(path: Path, columns: list, rows: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")                  # write then rename: an interrupted run leaves no half file
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c, "")) for c in columns) + "\n")
    tmp.replace(path)


def cmd_posmap(a):
    from . import genomes, posmap
    from .seqio import read_fasta

    outdir = Path(a.outdir or OUTDIR)
    runs, summaries, matrices, status = [], [], [], {"version": 1, "segments": [], "bin_size": int(a.bin_size)}
    for path in a.alignments:
        p = Path(path)
        if not p.is_file():
            print(f"WARNING: {p} was not found")
            continue
        seqs = read_fasta(str(p))
        if len(seqs) < 2:
            print(f"WARNING: {p.name} holds fewer than two sequences; nothing to compare")
            continue
        seg = a.segment or p.name.split(".")[0]
        names = list(seqs)
        # The reference is the record named on the command line, else the first: an alignment from the tree
        # step starts with the reference it was built against.
        ref_name = a.reference if a.reference in seqs else next((n for n in names if genomes.is_reference_id(n)), names[0])
        if not genomes.is_reference_id(ref_name) and ref_name != a.reference:
            print(f"NOTE: {p.name} holds no reference record, so positions are anchored to {ref_name}; "
                  "name one with --reference if that is not what you want")
        reference = seqs[ref_name]
        per_sample = {}
        for name, seq in seqs.items():
            if name == ref_name or genomes.is_reference_id(name):
                continue
            per_sample[str(name).split("|")[0]] = seq
        if not per_sample:
            print(f"WARNING: {p.name} holds no sample sequence beside the reference")
            continue
        tracks = posmap.classify(reference, per_sample)
        for sample, track in sorted(tracks.items()):
            for start, end, cls in track["runs"]:
                runs.append({"sample": sample, "segment": seg, "start": start, "end": end, "class": cls})
        for row in posmap.summarise(tracks):
            summaries.append(dict(row, segment=seg))
        for row in posmap.site_matrix(tracks, bin_size=int(a.bin_size)):
            matrices.append(dict(row, segment=seg))
        status["segments"].append({"segment": seg, "reference": ref_name, "length": len(reference),
                                   "genomes": len(per_sample), "source": p.name})
        print(f"{seg}: {len(per_sample)} genome(s) against {ref_name} ({len(reference)} positions)")
    if not status["segments"]:
        print("ERROR: no alignment could be read; nothing was written")
        return 1
    _write_tsv(outdir / "posmap_runs.tsv", ["sample", "segment", "start", "end", "class"], runs)
    _write_tsv(outdir / "posmap_summary.tsv",
               ["sample", "segment", "length", "called", "called_share", "called_alt", "ambiguous", "masked", "absent",
                "deletions", "identity_to_reference", "longest_unread_run", "start", "end", "truncated_5prime", "truncated_3prime"],
               summaries)
    _write_tsv(outdir / "posmap_site_matrix.tsv",
               ["segment", "start", "end", "positions", "called", "called_alt", "ambiguous", "masked", "absent",
                "deletions", "genomes", "called_share"], matrices)
    (outdir / "posmap_status.json").write_text(json.dumps(status, indent=1, sort_keys=True, default=str), encoding="utf-8")
    print(f"wrote {outdir}: per-sample tracks and summaries, and a site matrix with no sample identifier")
    return 0


def register(sp):
    s = sp.add_parser("posmap", help="per-position evidence per genome against the reference: what each genome can actually speak to")
    s.add_argument("alignments", nargs="+", help="one or more reference-anchored alignments (07_phylo/<SEG>.aln.fasta)")
    s.add_argument("--segment", default=None, help="segment id (default: taken from the file name)")
    s.add_argument("--reference", default=None, help="the record to treat as the reference (default: the first in the file)")
    s.add_argument("--bin-size", dest="bin_size", default=50, help="positions per bin in the site matrix")
    s.add_argument("--outdir", default=OUTDIR)
    s.set_defaults(f=cmd_posmap)
