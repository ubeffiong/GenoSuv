"""`genosuv primer-scheme`: validate an ARTIC-style primer scheme folder (or fetch one) and list its amplicons.

The primer BED it checks is the file you pass to --primer-bed (primer clipping and the iSNV primer filter). Nothing here runs a basecaller or
a nanopore consensus tool; see docs/NANOPORE.md.
"""
from __future__ import annotations

import csv
import sys


def cmd_primer_scheme(a):
    from . import primer_scheme as ps
    try:
        folder = a.folder
        if a.fetch:
            folder = ps.fetch_scheme(a.fetch, a.version, a.cache, source=a.source, length=a.length)
            print(f"fetched into {folder} (SHA-256 of every file in scheme_provenance.json)")
        if not folder:
            print("REFUSED: give a scheme folder, or --fetch NAME --version V --cache DIR")
            return 1
        sc = ps.load_scheme(folder)
    except (ps.SchemeError, OSError, ValueError) as e:
        print("REFUSED:", e)
        return 1
    amps = ps.amplicons(sc)
    print(f"{sc.bed} : {len(sc.primers)} primers, {len(amps)} amplicons, pools {sc.pools()}, contigs {', '.join(sc.contigs())}"
          + (f", bed version {sc.bed_version}" if sc.bed_version else ""))
    print("use it with:  --primer-bed", sc.bed)
    for p in sc.problems:
        print("note:", p)
    if a.amplicons:
        with open(a.amplicons, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["chrom", "amplicon", "pool", "start", "end", "insert_start", "insert_end"], delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(amps)
        print("amplicon table:", a.amplicons)
    return 0


def register(sp):
    s = sp.add_parser("primer-scheme", help="validate an ARTIC-style primer scheme folder (or fetch a named version) and list its amplicons")
    s.add_argument("folder", nargs="?", help="folder holding primer.bed (or <name>.primer.bed) and reference.fasta")
    s.add_argument("--fetch", metavar="NAME", help="download this scheme (legacy manifest key such as sars-cov-2 / ebola, or a quick-lab scheme name) instead of reading a folder")
    s.add_argument("--version", help="scheme version for --fetch (legacy: 3; quick-lab: v1.0.0)")
    s.add_argument("--length", help="amplicon size for a quick-lab scheme (e.g. 400)")
    s.add_argument("--source", choices=["legacy", "quick-lab"], default="legacy")
    s.add_argument("--cache", default="primer-schemes", help="cache folder for --fetch (default ./primer-schemes)")
    s.add_argument("--amplicons", help="write the amplicon coordinates to this TSV")
    s.set_defaults(f=cmd_primer_scheme)
