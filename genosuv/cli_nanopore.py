"""`genosuv nanopore-filter`: keep nanopore reads inside a length window and above a mean quality (the workflow's long-read QC step).

    genosuv nanopore-filter --sample S1 --in reads.fastq.gz --out S1.clean_R1.fastq.gz --stats S1.nanopore_filter.tsv [--min-len 200] [--max-len 0] [--min-q 10]

Exit codes: 0 done (even if no read passed: that is a result, recorded in the stats), 2 a wrong option or unreadable/damaged FASTQ.
"""
from __future__ import annotations

import sys

from . import nanopore


def cmd_filter(a):
    try:
        c = nanopore.filter_fastq(a.src, a.dst, a.min_len, a.max_len, a.min_q)
    except (ValueError, OSError, EOFError) as e:
        print(f"nanopore-filter: {e}", file=sys.stderr)
        return 2
    nanopore.write_stats(a.stats, a.sample, c, a.min_len, a.max_len, a.min_q)
    print(f"{a.sample}: kept {c['kept']} of {c['reads_in']} reads ({c['too_short']} short, {c['too_long']} long, {c['low_quality']} low quality)")
    return 0


def register(sp):
    s = sp.add_parser("nanopore-filter", help="keep nanopore reads inside a length window and above a mean quality (the long-read QC step)")
    s.add_argument("--sample", required=True, help="the sample id, written into the stats file")
    s.add_argument("--in", dest="src", required=True, help="the reads: FASTQ, plain or .gz")
    s.add_argument("--out", dest="dst", required=True, help="where to write the kept reads (gzip when the name ends in .gz)")
    s.add_argument("--stats", required=True, help="where to write the counts (reads in, kept, too short, too long, low quality)")
    s.add_argument("--min-len", type=int, default=nanopore.DEFAULT_MIN_LEN, help="shortest read kept, in bases")
    s.add_argument("--max-len", type=int, default=nanopore.DEFAULT_MAX_LEN, help="longest read kept, in bases; 0 = no upper limit")
    s.add_argument("--min-q", type=float, default=nanopore.DEFAULT_MIN_Q, help="lowest MEAN quality (Phred) of a read; taken over error probabilities")
    s.set_defaults(f=cmd_filter)
