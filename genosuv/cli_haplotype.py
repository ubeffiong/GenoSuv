"""`genosuv haplotype-link` and `genosuv haplotype-check`: read-backed linkage of minority variants (see genosuv/haplotype.py).

haplotype-link reads one sample's alignments (SAM text, a file or '-' for `samtools view -h` piped in), the reference FASTA and that
sample's iSNV table, and writes haplotype_links.tsv (one row per pair of sites) and haplotype_status.json. It is not a haplotype
assembler: it says which minority alleles share reads, which never do, and which pairs no read spans.
haplotype-check runs the simulate-and-recover validation; --write records the result in genosuv/data/model_validation.json.
"""
from __future__ import annotations

import json
import sys

from . import haplotype as H


def _link(a):
    try:
        res, st, paths = H.run_files(a.sam, a.ref, a.isnv, a.outdir, sample=a.sample, min_mapq=a.min_mapq, min_baseq=a.min_baseq,
                                     min_span=a.min_span, min_minor=a.min_minor, alpha=a.alpha)
    except (ValueError, OSError) as e:
        print(f"haplotype-link: {e}", file=sys.stderr)
        return 2
    c = st["pairs"]
    print(f"{st['sites_used']} minority sites, {sum(c.values())} pairs: {c['linked']} linked, {c['exclusive']} exclusive, "
          f"{c['unresolved']} unresolved, {c['untestable']} untestable")
    if st["sites_dropped"]:
        print(f"  {len(st['sites_dropped'])} site(s) dropped (see haplotype_status.json)")
    print(st["mixed_infection_hint"]["text"])
    print(st["validation"])
    for k, v in paths.items():
        print(f"  {k}: {v}")
    return 0


def _merge(a):
    try:
        rec = H.merge_outputs(a.links, a.status, a.outdir)
    except (ValueError, OSError) as e:
        print(f"haplotype-merge: {e}", file=sys.stderr)
        return 2
    print(f"merged {rec['samples']} samples, {rec['pair_rows']} pairs into {a.outdir}")
    return 0


def _check(a):
    depths = tuple(int(x) for x in a.depths.split(",")) if a.depths else H.DEPTHS
    lens = tuple(int(x) for x in a.read_lengths.split(",")) if a.read_lengths else H.READ_LENS
    res = H.run_validation(a.reps, a.seed, depths, lens)
    if a.json:
        print(json.dumps(res, indent=1, default=str))
    else:
        f = lambda v: "-" if v is None else f"{v:.2f}"
        print(f"{'depth':>6s} {'len':>4s} {'linked':>7s} {'excl':>6s} {'false':>6s} {'untestable(linked)':>19s}")
        for c in res["cells"]:
            print(f"{c['depth']:6d} {c['read_len']:4d} {f(c['linked_recall']):>7s} {f(c['exclusive_recall']):>6s} "
                  f"{f(c['false_call_rate']):>6s} {f(c['linked_untestable']):>19s}")
        print("baseline " + ("PASS" if res["passed"] else "FAIL: " + "; ".join(res["why_failed"])))
    if a.write:
        ent = H.build_entry(res)
        H.write_record(ent, a.record)
        print(f"recorded {H.VALIDATION_KEY} as {ent['status']}")
    print("Validated on simulation is not validated on real reads.")
    return 0 if res["passed"] else 1


def register(sp):
    s = sp.add_parser("haplotype-link", help="which minority alleles share reads (linked), never do (exclusive) or are untestable; not haplotype assembly")
    s.set_defaults(f=_link)
    s.add_argument("--sam", required=True, help="alignments as SAM text (a file, .gz, or - for stdin, e.g. samtools view -h sample.bam)")
    s.add_argument("--ref", required=True, help="reference FASTA the reads were mapped to (contig names must match the SAM and the iSNV table)")
    s.add_argument("--isnv", required=True, help="isnv_calls.tsv from `genosuv isnv`")
    s.add_argument("--sample", default=None, help="sample name in the iSNV table (needed when it holds more than one)")
    s.add_argument("--outdir", default="haplotype", help="output folder (default haplotype)")
    s.add_argument("--min-mapq", dest="min_mapq", type=int, default=H.MIN_MAPQ, help="skip alignments below this mapping quality (default %(default)s)")
    s.add_argument("--min-baseq", dest="min_baseq", type=int, default=H.MIN_BASEQ, help="ignore bases below this quality (default %(default)s)")
    s.add_argument("--min-span", dest="min_span", type=int, default=H.MIN_SPAN, help="fragments spanning both sites needed to test a pair (default %(default)s, a default not a validated cutoff)")
    s.add_argument("--min-minor", dest="min_minor", type=int, default=H.MIN_MINOR, help="fragments carrying each minority allele in that span (default %(default)s)")
    s.add_argument("--alpha", type=float, default=H.ALPHA, help="Fisher exact threshold for linked or exclusive, uncorrected (default %(default)s)")

    m = sp.add_parser("haplotype-merge", help="combine per-sample haplotype-link outputs into one table and one counts-only status file")
    m.set_defaults(f=_merge)
    m.add_argument("--links", nargs="+", required=True, help="haplotype_links tables, one per sample")
    m.add_argument("--status", nargs="*", default=[], help="haplotype_status.json files, one per sample")
    m.add_argument("--outdir", default=".", help="output folder (default .)")

    c = sp.add_parser("haplotype-check", help="simulate-and-recover check of read-backed linkage (planted truth); --write updates the validation record")
    c.set_defaults(f=_check)
    c.add_argument("--reps", type=int, default=20, help="simulated samples per scenario and cell (default 20)")
    c.add_argument("--seed", type=int, default=5000)
    c.add_argument("--depths", default="", help="comma list (default 100,300,1000,3000)")
    c.add_argument("--read-lengths", dest="read_lengths", default="", help="comma list (default 75,150,250)")
    c.add_argument("--write", action="store_true", help="rewrite the haplotype_linkage entry of the validation record")
    c.add_argument("--record", default=None, help="record path (default genosuv/data/model_validation.json)")
    c.add_argument("--json", action="store_true")
    return sp
