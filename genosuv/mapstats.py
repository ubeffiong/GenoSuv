"""Parsers for samtools flagstat / mosdepth summary used to build per-sample sequencing QC."""
from __future__ import annotations

import re


def parse_flagstat(path) -> dict:
    total = mapped = 0
    with open(path) as fh:
        for line in fh:
            m = re.match(r"(\d+) \+ \d+ in total", line)
            if m:
                total = int(m.group(1))
            m = re.match(r"(\d+) \+ \d+ mapped \(", line)
            if m:
                mapped = int(m.group(1))
    return {"total_reads": total, "mapped_reads": mapped}


def parse_mosdepth_summary(path) -> dict:
    """mosdepth *.mosdepth.summary.txt: chrom length bases mean min max."""
    out = {}
    with open(path) as fh:
        next(fh, None)
        for line in fh:
            p = line.split()
            if len(p) >= 4 and p[0] != "total":
                out[p[0]] = {"length": int(p[1]), "mean_depth": float(p[3])}
    return out


def parse_thresholds(path) -> dict:
    """mosdepth --thresholds output (bed.gz decompressed or plain): chrom start end region 1X 10X 100X."""
    import gzip
    op = gzip.open if str(path).endswith(".gz") else open
    cov: dict = {}
    hdr = None
    with op(path, "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                hdr = p
                continue
            seg = p[0]
            length = int(p[2]) - int(p[1])
            d = cov.setdefault(seg, {"length": 0})
            d["length"] += length
            for name, val in zip(hdr[4:], p[4:]):
                d[name] = d.get(name, 0) + int(val)
    out = {}
    for seg, d in cov.items():
        out[seg] = {k: (v / d["length"] if k != "length" else v) for k, v in d.items()}
    return out
