"""`genosuv consensus-iupac`: opt-in IUPAC consensus from a VCF (with FORMAT/AD) or a samtools mpileup. See genosuv/consensus_iupac.py.

Default thresholds are defaults, not validated cutoffs; the caller is validated on simulated reads only.
"""
from __future__ import annotations

import json
import sys

from . import consensus_iupac as C


def _run(a):
    try:
        if a.validate:
            rec = C.validate_on_simulation(min_depth=a.min_depth, min_maf=a.min_maf, min_minor_depth=a.min_minor_depth)
            print(json.dumps(rec, indent=2) if a.json else C.validation_markdown(rec))
            return 0
        if not a.input:
            print("consensus-iupac: give an input file (VCF with AD, or samtools mpileup text), or --validate", file=sys.stderr)
            return 2
        res = C.run(a.input, a.format, a.min_depth, a.min_maf, a.min_minor_depth, a.outdir, a.prefix)
    except (ValueError, OSError) as e:
        print(f"consensus-iupac: {e}", file=sys.stderr)
        return 2
    s = res["summary"]
    print(f"{s['positions']} positions read: {s['iupac']} IUPAC calls, {s['ambiguous_N']} ambiguous N, {s['low_depth_N']} low-depth N, "
          f"{s['no_data_N']} N for positions with no data, {s['deletions']} deletions.")
    print(f"Status: {C.STATUS}. Thresholds (maf {s['min_maf']}, minor depth {s['min_minor_depth']}, depth {s['min_depth']}) are defaults.")
    print(f"Written to {a.outdir}/{a.prefix}.fasta, .sites.tsv, .summary.json")
    return 0


def register(sp):
    s = sp.add_parser("consensus-iupac", help="IUPAC consensus from allele counts (VCF with AD or mpileup); opt-in, validated on simulation only")
    s.set_defaults(f=_run)
    s.add_argument("input", nargs="?", help="VCF (.vcf/.vcf.gz, needs FORMAT/AD) or samtools mpileup text")
    s.add_argument("--format", choices=["auto", "vcf", "mpileup"], default="auto")
    s.add_argument("--min-maf", dest="min_maf", type=float, default=C.DEFAULT_MIN_MAF,
                   help="minor allele frequency needed for an IUPAC code (default %(default)s, a default not a validated cutoff)")
    s.add_argument("--min-minor-depth", dest="min_minor_depth", type=int, default=C.DEFAULT_MIN_MINOR_DEPTH,
                   help="reads the minor allele needs (default %(default)s)")
    s.add_argument("--min-depth", dest="min_depth", type=int, default=C.DEFAULT_MIN_DEPTH, help="below this total depth the site is N (default %(default)s)")
    s.add_argument("--outdir", default="consensus_iupac")
    s.add_argument("--prefix", default="consensus_iupac")
    s.add_argument("--validate", action="store_true", help="run the simulated-read validation and print sensitivity / false positives")
    s.add_argument("--json", action="store_true", help="with --validate, print JSON")
