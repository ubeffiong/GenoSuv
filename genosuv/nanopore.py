"""Read filtering for nanopore (long-read) data: the step that takes the place of fastp in the workflow.

Long reads are not short reads. fastp's adapter and paired-end logic does not apply, and read length matters more than a fixed minimum.
This keeps reads whose length is inside a window and whose MEAN quality is high enough, and says how many it dropped and why.

Mean quality is computed the standard way, from the average error probability (not the average of the Phred numbers), so one very bad
stretch is not hidden by many good bases.

STATUS: written and tested on synthetic reads only. Not validated on real nanopore data. Consensus from nanopore reads in this
workflow uses the same caller as the Illumina path (bcftools), which is weak at indels in homopolymers: a dedicated long-read
variant caller is the usual choice and is not part of this toolkit yet. Minority-variant calling is not meaningful on this error profile
and is switched off for this platform.
"""
from __future__ import annotations

import gzip
import io
import math
from pathlib import Path

DEFAULT_MIN_LEN = 200
DEFAULT_MAX_LEN = 0          # 0 = no upper limit
DEFAULT_MIN_Q = 10.0


def mean_quality(qual: str) -> float:
    """Mean Phred quality from the mean error probability. Empty quality = 0."""
    if not qual:
        return 0.0
    err = sum(10 ** (-(ord(c) - 33) / 10) for c in qual) / len(qual)
    return -10 * math.log10(err) if err > 0 else 93.0


def _open(path, mode="rt"):
    p = str(path)
    return gzip.open(p, mode, encoding="utf-8") if p.endswith(".gz") else open(p, mode, encoding="utf-8", newline="")


def records(fh):
    """(header, sequence, quality) from a FASTQ stream. A truncated last record is reported by raising ValueError, never silently kept."""
    while True:
        h = fh.readline()
        if not h:
            return
        if not h.strip():
            continue
        s, plus, q = fh.readline(), fh.readline(), fh.readline()
        if not h.startswith("@") or not plus.startswith("+") or not q:
            raise ValueError("the FASTQ ends in the middle of a record or is not FASTQ")
        s, q = s.strip(), q.strip()
        if len(s) != len(q):
            raise ValueError(f"sequence and quality lengths differ in read {h.strip()[:40]}")
        yield h.strip(), s, q


def validate_window(min_len: int, max_len: int, min_q: float):
    if min_len < 1 or max_len < 0 or (max_len and max_len < min_len) or not 0 <= min_q <= 60:
        raise ValueError("need min_len >= 1, max_len 0 (no limit) or >= min_len, and 0 <= min_q <= 60")


def filter_fastq(src, dst, min_len=DEFAULT_MIN_LEN, max_len=DEFAULT_MAX_LEN, min_q=DEFAULT_MIN_Q) -> dict:
    """Write the reads inside the window to `dst`; return counts by outcome. Output is gzip when `dst` ends in .gz."""
    validate_window(min_len, max_len, min_q)
    c = {"reads_in": 0, "kept": 0, "too_short": 0, "too_long": 0, "low_quality": 0, "bases_in": 0, "bases_kept": 0}
    Path(dst).parent.mkdir(parents=True, exist_ok=True)
    with _open(src) as fin, _open(dst, "wt") as out:
        for h, s, q in records(fin):
            n = len(s)
            c["reads_in"] += 1
            c["bases_in"] += n
            if n < min_len:
                c["too_short"] += 1
            elif max_len and n > max_len:
                c["too_long"] += 1
            elif mean_quality(q) < min_q:
                c["low_quality"] += 1
            else:
                out.write(f"{h}\n{s}\n+\n{q}\n")
                c["kept"] += 1
                c["bases_kept"] += n
    return c


def write_stats(path, sample: str, counts: dict, min_len, max_len, min_q):
    cols = ["sample", "reads_in", "kept", "too_short", "too_long", "low_quality", "bases_in", "bases_kept", "min_len", "max_len", "min_q"]
    vals = [sample] + [counts[k] for k in cols[1:8]] + [min_len, max_len, min_q]
    Path(path).write_text("\t".join(cols) + "\n" + "\t".join(str(v) for v in vals) + "\n", encoding="utf-8", newline="\n")


def n50(lengths) -> int:
    ls = sorted(lengths, reverse=True)
    half, run = sum(ls) / 2, 0
    for n in ls:
        run += n
        if run >= half:
            return n
    return 0
