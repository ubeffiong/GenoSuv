"""Open-source demultiplexer for Illumina NextSeq BCL (bgzf) runs: a stand-in when BCL Convert is not available.

Reads Data/Intensities/BaseCalls/L00N/<cycle>.bcl.bgzf (+ s_N.bci tile index, s_N.filter PF flags), splits clusters by
dual index (<= `mismatches` per index read, ties -> undetermined) and writes <Sample_ID>_R1/R2.fastq.gz.

Speed design
  * every BCL file gets a lazy bgzf block index, so any cluster range is read and decompressed on its own;
  * all (lane, tile) work is split into equal-sized contiguous groups, one per worker process (all CPUs, not one per lane);
  * index assignment is ONE vectorised lookup: every <=1-mismatch variant of every sample's index pair is precomputed into
    a sorted table of 3-bit-packed keys (no per-read or per-unique-key Python loop);
  * clusters are processed in bounded chunks, grouped per sample with a single stable argsort + one gather,
    and FASTQ text is assembled as fixed-width records with numpy.

Honest scope: validated against a simulated BCL run (tests), against the previous implementation's output on the real run
(identical reads), and NOT against BCL Convert. Quality values pass through as stored (NextSeq binned Q scores); no-calls are
N with Q2. Headers carry the in-tile cluster ordinal instead of x:y. mismatches must be 0 or 1 (BCL Convert default is 1).

Sample sheets: v2 ([BCLConvert_Data]) and v1 ([Data]). OverrideCycles is honoured for N-masking and N-trimming
(I8N2, N5Y140); UMI cycles (U) are refused rather than silently kept as sequence. An index shorter than its index read is
masked automatically (with a warning); one longer than its read is an error. Undetermined reads are written to
Undetermined_R1/R2.fastq.gz with the observed index in the header (disable with write_undetermined=False).
"""
from __future__ import annotations

import bisect
import gzip
import json
import os
import re
import struct
import time
import zlib
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np

from . import samplesheet
from . import util

LUT_BASE = np.frombuffer(b"ACGT", np.uint8)
CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
_b = np.arange(256)
LUT_SEQ = np.where(_b == 0, ord("N"), LUT_BASE[_b & 3]).astype(np.uint8)   # BCL byte -> base (0 = no-call -> N)
LUT_QUAL = (np.where(_b == 0, 2, _b >> 2) + 33).astype(np.uint8)            # BCL byte -> Phred+33 (no-call -> Q2)
GZIP_MAGIC = bytes([0x1F, 0x8B])
CHUNK = 65536   # clusters per processing chunk: bounds memory (~cycles x CHUNK bytes per array). 4x smaller than before: ten workers fit a 15 GB PC that is also running a browser and an editor.


from .seqio import revcomp  # noqa: E402,F401  (one implementation for the toolkit; re-exported for callers)


# ---------------------------------------------------------------- run metadata
def read_layout(run_dir: Path) -> dict:
    """Cycle ranges per read from RunInfo.xml -> {'r1':(a,b),'i1':..,'i2':..,'r2':..} (1-based inclusive)."""
    ri = samplesheet.read_run_info(run_dir / "RunInfo.xml")      # the one RunInfo parser
    reads = sorted((r["number"], r["cycles"], r["indexed"]) for r in ri["reads"])
    out, start, idx, seq = {}, 1, 0, 0
    for _, n, is_idx in reads:
        if is_idx:
            idx += 1; out[f"i{idx}"] = (start, start + n - 1)
        else:
            seq += 1; out[f"r{seq}"] = (start, start + n - 1)
        start += n
    if not {"r1", "r2", "i1", "i2"} <= set(out):
        raise ValueError(f"expected 2 sequencing + 2 index reads, got {reads}")
    out["_names"] = {"run": ri["run_id"] or "NA", "fc": ri["flowcell"] or "NA",
                     "inst": ri["instrument"] or "NA", "number": ri["run_number"] or "NA"}
    return out


def read_bci(path: Path):
    u = np.frombuffer(path.read_bytes(), "<u4")
    return [(int(u[i]), int(u[i + 1])) for i in range(0, len(u) - 1, 2)]


class PassFilter:
    """The per-cluster pass-filter flags of one lane, read from disk on demand.

    A NextSeq lane has about 200 million clusters, so the .filter file is ~200 MB. It used to be read
    whole and then copied again by `& 1`: ~400 MB of PRIVATE memory per lane per worker, and every worker
    opens every lane it has tiles in. With ten workers that exhausted a 15 GB machine before a single
    read was processed (numpy ArrayMemoryError in Lane.__init__). Here the file is memory-mapped
    read-only, so the operating system shares its pages between all workers and only the slices that are
    asked for are ever copied (and masked with & 1, as before)."""

    def __init__(self, path: Path):
        path = Path(path)
        with open(path, "rb") as fh:
            head = fh.read(12)
        if len(head) < 12:
            raise ValueError(f"unexpected filter file {path}: shorter than its 12-byte header")
        _, ver, n = struct.unpack("<3I", head)
        size = path.stat().st_size
        if ver != 3 or size - 12 != n:
            raise ValueError(f"unexpected filter file {path} (version {ver}, {size - 12} flags for {n} clusters)")
        self.n = n
        self.path = path
        self._m = np.memmap(path, dtype=np.uint8, mode="r", offset=12, shape=(n,)) if n else np.zeros(0, np.uint8)

    def _remap(self):
        mm = getattr(self._m, "_mmap", None)
        if mm is not None:
            try:
                mm.close()
            except (BufferError, ValueError):
                pass
        self._m = np.memmap(self.path, dtype=np.uint8, mode="r", offset=12, shape=(self.n,)) if self.n else np.zeros(0, np.uint8)

    def __len__(self) -> int:
        return self.n

    def __getitem__(self, key):
        for attempt in range(IO_RETRIES + 1):
            try:
                return np.asarray(self._m[key]) & 1    # a copy of just this slice
            except OSError:
                if attempt == IO_RETRIES:
                    raise
                time.sleep(min(IO_MAX_WAIT, 1.5 * (attempt + 1)))
                self._remap()                          # a page of the map could not be read: map the file again

    def close(self):
        m, self._m = self._m, np.zeros(0, np.uint8)
        mm = getattr(m, "_mmap", None)
        del m
        if mm is not None:
            try:
                mm.close()                             # release the file handle (matters on Windows)
            except (BufferError, ValueError):
                pass


def read_filter(path: Path) -> PassFilter:
    return PassFilter(path)


SAFE_ID = re.compile(r"[^A-Za-z0-9._-]")


def safe_sample_id(sid: str) -> str:
    """A Sample_ID that is safe as a file name.

    A sheet value such as 'LF/24/866' would otherwise become a path: the FASTQ would be
    written into a directory nobody expects, or the write would fail halfway through a run."""
    cleaned = SAFE_ID.sub("_", (sid or "").strip())
    return cleaned.strip("._") or "sample"


def samples_from_sheet(path: Path, lanes: list | None = None, strict: bool = True):
    """Samples from the sheet, honouring the optional Lane column.

    * Lane: a sheet may assign a sample (or an index pair) to specific lanes. Ignoring it
      means indexes from other lanes are matched against the wrong samples.
    * Duplicate Sample_IDs are an error: the second one used to overwrite the first one's
      FASTQ, silently discarding a library.
    * Index lengths are checked against each other, not assumed equal.
    """
    rows = samplesheet.SampleSheet.read(path).data_rows()      # v2 [BCLConvert_Data] or v1 [Data]
    out, seen, problems = [], {}, []
    for n, r in enumerate(rows, 1):
        i1 = (r.get("Index") or r.get("index") or "").strip().upper()
        i2 = (r.get("Index2") or r.get("index2") or "").strip().upper()
        sid = (r.get("Sample_ID") or "").strip()
        lane_raw = (r.get("Lane") or r.get("lane") or "").strip()
        try:
            lane = int(lane_raw) if lane_raw else None
        except ValueError:
            problems.append(f"row {n} ({sid}): Lane '{lane_raw}' is not a number")
            continue
        if not sid or not i1:
            continue
        if lanes and lane is not None and lane not in lanes:
            continue                                   # this row belongs to a lane we are not demultiplexing
        safe = safe_sample_id(sid)
        if safe != sid:
            problems.append(f"row {n}: Sample_ID '{sid}' is not safe as a file name; using '{safe}'")
        key = (safe, lane)
        if key in seen:
            problems.append(f"row {n}: duplicate Sample_ID '{sid}'"
                            + (f" in lane {lane}" if lane else "")
                            + f" (first seen in row {seen[key]}): the second library would overwrite the first")
            continue
        seen[key] = n
        out.append({"sample": safe, "sample_id_original": sid, "i1": i1, "i2": i2, "lane": lane})
    lens1 = {len(s["i1"]) for s in out}
    lens2 = {len(s["i2"]) for s in out if s["i2"]}
    if len(lens1) > 1:
        problems.append(f"index 1 lengths differ between samples ({sorted(lens1)}): "
                        "BCL Convert needs one length per run (use OverrideCycles / N-masking)")
    if len(lens2) > 1:
        problems.append(f"index 2 lengths differ between samples ({sorted(lens2)})")
    if problems and strict:
        raise ValueError("sample sheet problems:\n  - " + "\n  - ".join(problems))
    if problems:
        for pr in problems:
            print("WARNING:", pr)
    return out


def read_override(path) -> str:
    """OverrideCycles from the sheet's settings ('' when the sheet has none, e.g. a v1 sheet)."""
    ss = samplesheet.SampleSheet.read(path)
    for section in ("BCLConvert_Settings", "Settings"):
        v = ss.settings(section).get("OverrideCycles", "")
        if v:
            return v
    return ""


def apply_override(layout: dict, oc: str, samples: list, log=print) -> dict:
    """Narrow the layout's cycle ranges to what is actually used, so the rest of the demultiplexer
    keeps working on plain (start, end) ranges.

    * Index reads: only the I segment is compared with the sample indexes; N cycles are masked.
    * Sequencing reads: only the Y segment is written; N cycles are trimmed.
    * U (UMI) segments are refused: treating them as sequence would put the UMI in the reads, and
      dropping them would lose it, so neither is done silently.
    * Without OverrideCycles, an index shorter than its read is masked as I<n>N<rest> (logged);
      one longer than its read is an error. The old code raised an IndexError or silently truncated.
    The result also carries '_override' (the layout actually used) and '_full' (the run's cycles)."""
    order = sorted(("r1", "i1", "i2", "r2"), key=lambda k: layout[k][0])
    out = dict(layout)
    out["_full"] = {k: layout[k] for k in order}
    max_idx = {"i1": max((len(x["i1"]) for x in samples), default=0),
               "i2": max((len(x["i2"]) for x in samples), default=0)}
    segs = samplesheet.parse_override_cycles(oc) if oc else None
    if segs is not None and len(segs) != 4:
        raise ValueError(f"OverrideCycles {oc!r} describes {len(segs)} reads; this run has 4")
    canon = []
    for pos, k in enumerate(order):
        a, b = layout[k]
        cycles = b - a + 1
        is_idx = k.startswith("i")
        if segs is not None:
            toks = segs[pos]
            if sum(n for _, n in toks) != cycles:
                raise ValueError(f"OverrideCycles read {pos + 1} adds up to {sum(n for _, n in toks)} cycles "
                                 f"but RunInfo.xml has {cycles}")
        elif is_idx:
            n = max_idx[k]
            if n == 0:
                toks = [("N", cycles)]
            elif n < cycles:
                toks = [("I", n), ("N", cycles - n)]
                log(f"demux: {k} in the sheet has {n} bases but the index read has {cycles} cycles: masking the "
                    f"last {cycles - n} (I{n}N{cycles - n})")
            elif n > cycles:
                raise ValueError(f"index {k[1]} in the sheet has {n} bases but the index read has only {cycles} cycles")
            else:
                toks = [("I", cycles)]
        else:
            toks = [("Y", cycles)]
        used, cur = None, a
        for kind, n in toks:
            if kind == "U":
                raise ValueError("OverrideCycles contains UMI cycles (U): the open-source demultiplexer cannot "
                                 "split them off the read. Use BCL Convert (BaseSpace) for UMI runs, or mask them "
                                 "as N if the UMI is not needed.")
            if kind == ("I" if is_idx else "Y"):
                if used is not None:
                    raise ValueError(f"OverrideCycles read {pos + 1} has more than one {kind} segment")
                used = (cur, cur + n - 1)
            elif kind in ("I", "Y"):
                raise ValueError(f"OverrideCycles read {pos + 1} uses {kind} where a "
                                 f"{'index' if is_idx else 'sequencing'} read needs {'I' if is_idx else 'Y'}")
            cur += n
        if used is None:
            if not is_idx:
                raise ValueError(f"OverrideCycles read {pos + 1} has no Y segment, so there would be no reads")
            used = (a, a - 1)                      # index read masked out entirely: zero width
        out[k] = used
        canon.append("".join(f"{kk}{nn}" for kk, nn in toks))
    out["_override"] = ";".join(canon)
    for k in ("i1", "i2"):
        width = out[k][1] - out[k][0] + 1
        bad = sorted({len(x[k]) for x in samples if len(x[k]) != width})
        if bad:
            raise ValueError(f"index {k[1]}: the sheet has {bad} bases but OverrideCycles {out['_override']!r} "
                             f"uses {width}; set OverrideCycles to match (for example I{bad[0]}N{width - bad[0]}) "
                             "or correct the index")
    return out


# ---------------------------------------------------------------- bgzf random access
IO_RETRIES = 8          # read attempts after the first, each after reopening the file
IO_MAX_WAIT = 30.0      # longest pause between attempts, seconds


def _open_retry(path):
    """open() with the same patience as reads: a placeholder being downloaded can refuse the first attempt."""
    last = None
    for attempt in range(IO_RETRIES + 1):
        try:
            return open(path, "rb", buffering=0)
        except OSError as e:
            last = e
            if attempt < IO_RETRIES:
                time.sleep(min(IO_MAX_WAIT, 1.5 * (attempt + 1)))
    raise last


class BgzfCycle:
    """One .bcl.bgzf file with a LAZY block index: the block chain is walked only as far as a requested range needs
    (a worker reads its tiles in increasing order, so each file is touched once, forward), and a range is read with a
    single contiguous read and decompressed block by block."""

    def __init__(self, path: Path):
        self.path = path
        self.f = _open_retry(path)
        self.size = os.fstat(self.f.fileno()).st_size
        self.comp, self.unc = [0], [0]          # block start offsets (compressed / uncompressed); last = next unseen block
        self.count = struct.unpack("<I", self._range(0, 4))[0]

    def _pread(self, off: int, n: int) -> bytes:
        """Read n bytes at `off`. A failed read is retried after reopening the file, with a growing pause.

        On a run folder that is cloud-synced (OneDrive), on a USB or network drive, or on a disk that is
        busy, a read that fails now often works a moment later; one failure used to kill a worker and,
        with it, hours of a run (OSError: [Errno 22] Invalid argument in a prefetch thread)."""
        last = None
        for attempt in range(IO_RETRIES + 1):
            try:
                self.f.seek(off)
                return self.f.read(n)
            except (OSError, ValueError) as e:             # ValueError: I/O on a handle a failed reopen closed
                last = e
                if attempt == IO_RETRIES:
                    break
                time.sleep(min(IO_MAX_WAIT, 1.5 * (attempt + 1)))
                try:
                    self.f.close()
                except Exception:  # noqa: BLE001
                    pass
                try:
                    self.f = open(self.path, "rb", buffering=0)
                except OSError as e2:
                    last = e2
        raise OSError(getattr(last, "errno", None) or 5,
                      f"cannot read {self.path} at byte {off} after {IO_RETRIES + 1} attempts ({last}). "
                      "If the run folder is in OneDrive, the file may be 'online-only': right-click the folder, choose "
                      "'Always keep on this device', let it finish syncing, then resume (progress is saved). "
                      "On a USB or network drive, check the connection.")

    def _extend(self, until_u: int):
        comp, unc = self.comp, self.unc
        while unc[-1] < until_u and comp[-1] < self.size:
            off = comp[-1]
            h = self._pread(off, 18)
            if h[:2] != GZIP_MAGIC or len(h) < 18:
                raise ValueError(f"{self.path}: not a bgzf block at {off}")
            bsize = struct.unpack_from("<H", h, 16)[0] + 1
            isize = struct.unpack("<I", self._pread(off + bsize - 4, 4))[0]
            comp.append(off + bsize); unc.append(unc[-1] + isize)

    def _range(self, a: int, b: int) -> bytes:
        """Uncompressed bytes [a, b)."""
        self._extend(b)
        unc = self.unc
        i0 = bisect.bisect_right(unc, a) - 1
        i1 = min(bisect.bisect_left(unc, b), len(unc) - 1)
        if i1 <= i0:
            raise ValueError(f"{self.path}: range {a}-{b} beyond end of file")
        c0 = self.comp[i0]
        buf = self._pread(c0, self.comp[i1] - c0)
        parts = [zlib.decompress(buf[self.comp[i] - c0:self.comp[i + 1] - c0], 31) for i in range(i0, i1)]
        blob = parts[0] if len(parts) == 1 else b"".join(parts)
        s0 = a - unc[i0]
        out = blob[s0:s0 + (b - a)]
        if len(out) != b - a:
            raise ValueError(f"{self.path}: truncated read {a}-{b}")
        return out

    def read(self, start: int, n: int) -> np.ndarray:
        """Cluster calls [start, start+n) (after the 4-byte count header)."""
        return np.frombuffer(self._range(4 + start, 4 + start + n), np.uint8)

    def close(self):
        self.f.close()


class Lane:
    def __init__(self, run_dir: Path, lane: int, layout: dict):
        self.dir = run_dir / "Data" / "Intensities" / "BaseCalls" / f"L{lane:03d}"
        self.lane = lane
        self.ncyc = max(v[1] for k, v in layout.items() if not k.startswith("_"))
        self.tiles = read_bci(self.dir / f"s_{lane}.bci")
        self.pf = read_filter(self.dir / f"s_{lane}.filter")
        self.cyc = []
        try:
            for c in range(1, self.ncyc + 1):
                self.cyc.append(BgzfCycle(self.dir / f"{c:04d}.bcl.bgzf"))
            for c, h in enumerate(self.cyc, 1):
                if h.count != len(self.pf):
                    raise ValueError(f"cycle {c}: {h.count} clusters, filter has {len(self.pf)}")
        except BaseException:
            self.close()                               # do not leak ~150 open handles when setup fails
            raise

    def matrix(self, start: int, n: int, keep: np.ndarray | None = None) -> np.ndarray:
        """(cycles, kept clusters) uint8 for clusters [start, start+n); `keep` = boolean mask over those clusters."""
        k = n if keep is None else int(keep.sum())
        m = np.empty((self.ncyc, k), np.uint8)
        for i, h in enumerate(self.cyc):
            r = h.read(start, n)
            m[i] = r if keep is None else r[keep]
        return m

    def close(self):
        for h in self.cyc:
            h.close()
        self.cyc = []
        pf = getattr(self, "pf", None)
        if pf is not None and hasattr(pf, "close"):
            pf.close()


# ---------------------------------------------------------------- index assignment (vectorised table lookup)
def _codes(s: str) -> np.ndarray:
    return np.array([CODE.get(c, 4) for c in s], np.int64)


def _pack_rows(rows: np.ndarray) -> np.ndarray:
    """(L, n) BCL bytes -> int64 keys, 3 bits/base (A,C,G,T=0..3, N=4); L <= 21."""
    key = np.zeros(rows.shape[1], np.int64)
    for j in range(rows.shape[0]):
        key = (key << 3) | np.where(rows[j] == 0, 4, rows[j] & 3)
    return key


def build_table(targets: list, l1: int, l2: int, mismatches: int):
    """Sorted (keys, owner) of every pair within `mismatches` per index read. owner -1 = ambiguous (equal best distance)."""
    if mismatches not in (0, 1):
        raise ValueError("mismatches must be 0 or 1")
    L = l1 + l2
    shifts = [3 * (L - 1 - j) for j in range(L)]
    keys, owners, dists = [], [], []
    for si, t in enumerate(targets):
        base = int(sum(int(c) << sh for c, sh in zip(t, shifts)))
        d1 = [(0, 0)]
        d2 = [(0, 0)]
        if mismatches:
            for j in range(L):
                for v in range(5):
                    if v != t[j]:
                        (d1 if j < l1 else d2).append(((v - int(t[j])) << shifts[j], 1))
        keys.append(np.array([base + a + b for a, _ in d1 for b, _ in d2], np.int64))
        dists.append(np.array([x + y for _, x in d1 for _, y in d2], np.int8))
        owners.append(np.full(len(keys[-1]), si, np.int32))
    k, o, d = np.concatenate(keys), np.concatenate(owners), np.concatenate(dists)
    order = np.lexsort((d, k))              # by key, then distance
    k, o, d = k[order], o[order], d[order]
    idx = np.flatnonzero(np.r_[True, k[1:] != k[:-1]])
    ends = np.r_[idx[1:], len(k)]
    uk, uo = k[idx], o[idx].copy()
    for n in np.flatnonzero(ends - idx > 1):  # only keys that occur more than once
        a, b = idx[n], ends[n]
        if ((d[a:b] == d[a]) & (o[a:b] != o[a])).any():
            uo[n] = -1                       # best distance shared by two samples -> ambiguous
    return uk, uo, d[idx]                    # keys, owner (-1 ambiguous), mismatch count of the best match


def lookup(table, keys: np.ndarray) -> np.ndarray:
    uk, uo = table[0], table[1]
    pos = np.minimum(np.searchsorted(uk, keys), len(uk) - 1)
    return np.where(uk[pos] == keys, uo[pos], -1).astype(np.int32)


def lookup_dist(table, keys: np.ndarray):
    """(owner, mismatches) per key; owner -1 = unassigned."""
    uk, uo, ud = table
    pos = np.minimum(np.searchsorted(uk, keys), len(uk) - 1)
    hit = uk[pos] == keys
    return np.where(hit, uo[pos], -1).astype(np.int32), np.where(hit, ud[pos], 0).astype(np.int64)


# ---------------------------------------------------------------- FASTQ text
def _fastq_block(mat: np.ndarray, prefix: bytes, ordinals: np.ndarray, mate: int, idx_str: bytes) -> bytes:
    """Fixed-width FASTQ text for (m, L) BCL bytes."""
    m, L = mat.shape
    seq, qual = LUT_SEQ[mat], LUT_QUAL[mat]
    digits = np.empty((m, 9), np.uint8)
    o = ordinals.astype(np.int64).copy()
    for j in range(8, -1, -1):
        digits[:, j] = o % 10 + 48
        o //= 10
    head = np.frombuffer(prefix, np.uint8)
    tail = np.frombuffer(b" %d:N:0:" % mate + idx_str + b"\n", np.uint8)
    rec = np.empty((m, len(head) + 9 + len(tail) + L + 3 + L + 1), np.uint8)
    p = 0
    rec[:, p:p + len(head)] = head; p += len(head)
    rec[:, p:p + 9] = digits; p += 9
    rec[:, p:p + len(tail)] = tail; p += len(tail)
    rec[:, p:p + L] = seq; p += L
    rec[:, p:p + 3] = np.frombuffer(b"\n+\n", np.uint8); p += 3
    rec[:, p:p + L] = qual; p += L
    rec[:, p] = 10
    return rec.tobytes()



class Stats:
    """Per-lane statistics gathered while demultiplexing (they feed the Illumina-style report files).

    reads[(lane, sample, mismatches)]  assigned reads split by number of index mismatches (0, 1, 2)
    q[(lane, sample, mate)]            [yield bases, bases >= Q30, sum of quality scores]
    unk[(lane, packed key)]            unassigned index pairs (kept as the most frequent ones)
    hop[(lane, sample_i7, sample_i5)]  unassigned reads whose i7 belongs to one sample and i5 to ANOTHER (index hopping)
    """

    def __init__(self):
        self.lane_pf, self.reads, self.unk, self.hop = Counter(), Counter(), Counter(), Counter()
        self.q: dict = {}

    def add_q(self, lane, si, mate, blk):
        qv = np.where(blk == 0, 2, blk >> 2)      # a no-call is written as N with Q2: count it as Q2, not Q0
        e = self.q.setdefault((lane, si, mate), [0, 0, 0])
        e[0] += int(qv.size)
        e[1] += int(np.count_nonzero(qv >= 30))
        e[2] += int(qv.sum(dtype=np.int64))

    def add_hops(self, lane, ukeys, ucounts, hm):
        u1, s1, u2, s2, l2 = hm
        if not len(u1) or not len(u2):
            return
        i1p, i2p = ukeys >> (3 * l2), ukeys & ((1 << (3 * l2)) - 1)
        p1, p2 = np.minimum(np.searchsorted(u1, i1p), len(u1) - 1), np.minimum(np.searchsorted(u2, i2p), len(u2) - 1)
        f = (u1[p1] == i1p) & (u2[p2] == i2p) & (s1[p1] != s2[p2])
        for j in np.flatnonzero(f):
            self.hop[(lane, int(s1[p1[j]]), int(s2[p2[j]]))] += int(ucounts[j])

    def prune(self, keep=2000, limit=5000):
        per: dict = {}
        for (lane, k), n in self.unk.items():
            per.setdefault(lane, []).append((n, k))
        for lane, rows in per.items():
            if len(rows) > limit:
                for n, k in sorted(rows, reverse=True)[keep:]:
                    del self.unk[(lane, k)]

    def to_json(self) -> dict:
        j = lambda c: {"|".join(map(str, k)): v for k, v in c.items()}
        return {"lane_pf": {str(k): v for k, v in self.lane_pf.items()}, "reads": j(self.reads), "unk": j(self.unk), "hop": j(self.hop),
                "q": {"|".join(map(str, k)): v for k, v in self.q.items()}}

    @classmethod
    def from_json(cls, d):
        st = cls()
        if not d:
            return st
        sp = lambda k: tuple(int(x) for x in k.split("|"))
        st.lane_pf.update({int(k): v for k, v in d["lane_pf"].items()})
        st.reads.update({sp(k): v for k, v in d["reads"].items()})
        st.unk.update({sp(k): v for k, v in d["unk"].items()})
        st.hop.update({sp(k): v for k, v in d["hop"].items()})
        st.q = {sp(k): list(v) for k, v in d["q"].items()}
        return st

    def merge(self, other: "Stats"):
        self.lane_pf.update(other.lane_pf); self.reads.update(other.reads); self.unk.update(other.unk); self.hop.update(other.hop)
        for k, v in other.q.items():
            e = self.q.setdefault(k, [0, 0, 0])
            for i in range(3):
                e[i] += v[i]


def _hop_maps(targets, l1, l2):
    """Sorted exact-index lookups (i7 code -> sample, i5 code -> sample) for codes owned by exactly one sample."""
    c1 = np.array([sum(int(c) << (3 * (l1 - 1 - j)) for j, c in enumerate(t[:l1])) for t in targets], np.int64)
    c2 = np.array([sum(int(c) << (3 * (l2 - 1 - j)) for j, c in enumerate(t[l1:])) for t in targets], np.int64)

    def uniq(c):
        u, inv, cnt = np.unique(c, return_inverse=True, return_counts=True)
        owner = np.full(len(u), -1, np.int64)
        owner[inv] = np.arange(len(c))
        return u[cnt == 1], owner[cnt == 1]
    u1, s1 = uniq(c1)
    u2, s2 = uniq(c2)
    return u1, s1, u2, s2, l2


def write_reports(outdir: Path, samples: list, results: list, layout: dict, flip: bool, lanes: list) -> dict:
    """Illumina BCL Convert-style reports: Demultiplex_Stats.csv, Quality_Metrics.csv, Top_Unknown_Barcodes.csv,
    Index_Hopping_Counts.csv and a JSON summary, all in <outdir>/Reports. Same column names as Illumina's files so one reader
    handles both (see demuxcompare). Index 2 is written in sample-sheet orientation."""
    import csv
    st = Stats()
    for r in results:
        st.merge(Stats.from_json(r.get("stats")))
    rep = Path(outdir) / "Reports"
    rep.mkdir(exist_ok=True)
    l1 = layout["i1"][1] - layout["i1"][0] + 1
    l2 = layout["i2"][1] - layout["i2"][0] + 1
    L = l1 + l2
    idx = lambda s: s["i1"] + "+" + s["i2"]
    summary: dict = {"lanes": {}, "i2_revcomp": flip, "samples": len(samples)}

    def sheet_i2(read_i2: str) -> str:
        return revcomp(read_i2) if flip else read_i2

    with open(rep / "Demultiplex_Stats.csv", "w", newline="", encoding="utf-8") as f1, \
            open(rep / "Quality_Metrics.csv", "w", newline="", encoding="utf-8") as f2, \
            open(rep / "Top_Unknown_Barcodes.csv", "w", newline="", encoding="utf-8") as f3, \
            open(rep / "Index_Hopping_Counts.csv", "w", newline="", encoding="utf-8") as f4:
        w1, w2, w3, w4 = csv.writer(f1), csv.writer(f2), csv.writer(f3), csv.writer(f4)
        w1.writerow(["Lane", "SampleID", "Index", "# Reads", "# Perfect Index Reads", "# One Mismatch Index Reads", "# Two Mismatch Index Reads",
                     "% Reads", "% Perfect Index Reads", "% One Mismatch Index Reads", "% Two Mismatch Index Reads"])
        w2.writerow(["Lane", "SampleID", "index", "index2", "ReadNumber", "Yield", "YieldQ30", "QualityScoreSum", "Mean Quality Score (PF)", "% Q30"])
        w3.writerow(["Lane", "index", "index2", "# Reads", "% of Unknown Barcodes", "% of All Reads"])
        w4.writerow(["Lane", "SampleID", "index", "index2", "# Reads", "% of Reads"])
        pct = lambda a, b: round(100.0 * a / b, 6) if b else 0.0
        for lane in lanes:
            pf = st.lane_pf.get(lane, 0)
            per = {si: [st.reads.get((lane, si, d), 0) for d in range(3)] for si in range(len(samples))}
            assigned = sum(sum(v) for v in per.values())
            und = pf - assigned
            for si, smp in enumerate(samples):
                d0, d1, d2 = per[si]
                n = d0 + d1 + d2
                w1.writerow([lane, smp["sample"], idx(smp), n, d0, d1, d2, pct(n, pf), pct(d0, n), pct(d1, n), pct(d2, n)])
                for mate in (1, 2):
                    y, q30, qs = st.q.get((lane, si, mate), [0, 0, 0])
                    w2.writerow([lane, smp["sample"], smp["i1"], smp["i2"], mate, y, q30, qs, round(qs / y, 4) if y else 0.0, pct(q30, y)])
                w4.writerow([lane, smp["sample"], smp["i1"], smp["i2"], n, pct(n, pf)])
            w1.writerow([lane, "Undetermined", "", und, "", "", "", pct(und, pf), "", "", ""])
            unk = sorted(((n, k) for (ln, k), n in st.unk.items() if ln == lane), reverse=True)[:1000]
            for n, k in unk:
                s_ = _key_str(k, L)
                w3.writerow([lane, s_[:l1], sheet_i2(s_[l1:]), n, pct(n, und), pct(n, pf)])
            hops = sorted(((n, a, b) for (ln, a, b), n in st.hop.items() if ln == lane), reverse=True)[:1000]
            for n, a, b in hops:
                w4.writerow([lane, "", samples[a]["i1"], samples[b]["i2"], n, pct(n, pf)])
            hopped = sum(n for n, _, _ in hops)
            tq = [sum(st.q.get((lane, si, m), [0, 0, 0])[i] for si in range(len(samples)) for m in (1, 2)) for i in range(3)]
            tot = [sum(v[d] for v in per.values()) for d in range(3)]
            summary["lanes"][str(lane)] = {
                "pf_clusters": pf, "assigned": assigned, "undetermined": und, "pct_undetermined": pct(und, pf),
                "pct_perfect_index": pct(tot[0], assigned), "pct_one_mismatch": pct(tot[1], assigned), "pct_two_mismatch": pct(tot[2], assigned),
                "yield_bases": tq[0], "pct_q30": pct(tq[1], tq[0]), "mean_quality": round(tq[2] / tq[0], 3) if tq[0] else 0.0,
                "hopped_reads": hopped, "pct_hopped_of_assigned_plus_hopped": pct(hopped, assigned + hopped),
                "top_unknown": [{"index": _key_str(k, L)[:l1], "index2": sheet_i2(_key_str(k, L)[l1:]), "reads": n} for n, k in unk[:10]]}
    tot_pf = sum(v["pf_clusters"] for v in summary["lanes"].values())
    tot_as = sum(v["assigned"] for v in summary["lanes"].values())
    summary["total"] = {"pf_clusters": tot_pf, "assigned": tot_as, "undetermined": tot_pf - tot_as,
                        "pct_undetermined": round(100.0 * (tot_pf - tot_as) / tot_pf, 4) if tot_pf else 0.0}
    (rep / "demux_run_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    return summary


# ---------------------------------------------------------------- worker
def _atomic_json(path: Path, obj):
    util.atomic_write_json(path, obj, indent=None)


def _wipe(tmp: Path):
    for f in list(tmp.glob("*.fastq.gz")) + [tmp / "checkpoint.json", tmp / "result.json"]:
        if f.exists():
            f.unlink()


def _worker(args):
    """Process one contiguous group of tiles, checkpointing after every tile so an interrupted run can resume.

    Checkpoint (tmp/checkpoint.json, written atomically after every tile with all gzip members closed) holds the number of
    finished tiles, the counters, and each output file's byte size at that moment. On resume, files are truncated back to
    those sizes (discarding any half-written tile) and processing continues from the next tile.
    """
    (run_dir, wid, tasks, sheet_samples, outdir, mismatches, flip_i2, layout, progress_dir, fp, crash, write_und) = args
    run_dir, outdir = Path(run_dir), Path(outdir)
    r1, r2, i1, i2 = layout["r1"], layout["r2"], layout["i1"], layout["i2"]
    l1, l2 = i1[1] - i1[0] + 1, i2[1] - i2[0] + 1
    tmp = outdir / f"_w{wid:03d}"
    tmp.mkdir(parents=True, exist_ok=True)
    ck_p, res_p = tmp / "checkpoint.json", tmp / "result.json"

    state = None
    if ck_p.exists():
        try:
            state = json.loads(ck_p.read_text(encoding="utf-8"))
        except ValueError:
            state = None
        if state and state.get("fp") != fp:
            state = None
    if state is None:
        _wipe(tmp)
        state = {"fp": fp, "done_tasks": 0, "counts": {}, "und": {}, "pf": 0, "sizes": {}}
    else:                                          # resume: roll every file back to its checkpointed size
        for f in tmp.glob("*.fastq.gz"):
            if f.name not in state["sizes"]:
                f.unlink()
            elif f.stat().st_size != state["sizes"][f.name]:
                with open(f, "r+b") as fh:
                    fh.truncate(state["sizes"][f.name])
    resumed = state["done_tasks"]
    if resumed == len(tasks) and res_p.exists():
        r = json.loads(res_p.read_text(encoding="utf-8"))
        r["und_keys"] = [(int(k), c) for k, c in r["und_keys"]]
        r["resumed_tasks"] = resumed
        return r

    targets = [np.concatenate([_codes(s["i1"][:l1]), _codes((revcomp(s["i2"]) if flip_i2 else s["i2"])[:l2])])
               for s in sheet_samples]
    table = build_table(targets, l1, l2, mismatches)
    names = layout["_names"]
    writers: dict = {}
    counts = Counter({int(k): v for k, v in state["counts"].items()})
    und_keys = Counter({int(k): v for k, v in state["und"].items()})
    pf_total = state["pf"]
    st = Stats.from_json(state.get("stats"))
    S = len(sheet_samples)
    hop_maps = _hop_maps(targets, l1, l2)
    L_idx = l1 + l2
    und_idx_cache: dict = {}

    def und_index(k: int) -> bytes:
        """Observed index of an undetermined cluster, in sample-sheet orientation (header field)."""
        v = und_idx_cache.get(k)
        if v is None:
            t = _key_str(k, L_idx)
            i2s = t[l1:]
            v = (t[:l1] + ("+" + (revcomp(i2s) if flip_i2 else i2s) if l2 else "")).encode()
            if len(und_idx_cache) < 200000:
                und_idx_cache[k] = v
        return v
    idx_strs = [(s["i1"] + "+" + s["i2"]).encode() for s in sheet_samples]
    lanes: dict = {}

    def w(si, mate):
        k = (si, mate)
        if k not in writers:
            writers[k] = gzip.open(tmp / f"{si:04d}_R{mate}.fastq.gz", "ab", compresslevel=1)
        return writers[k]

    def checkpoint(done_tasks: int):
        for f in writers.values():
            f.close()
        writers.clear()
        if len(und_keys) > 5000:                   # keep heavy hitters only: bounded memory on full runs
            keep = und_keys.most_common(2000)
            und_keys.clear(); und_keys.update(dict(keep))
        st.prune()
        _atomic_json(ck_p, {"fp": fp, "done_tasks": done_tasks, "counts": {str(k): v for k, v in counts.items()},
                            "und": {str(k): v for k, v in und_keys.items()}, "pf": pf_total, "stats": st.to_json(),
                            "sizes": {f.name: f.stat().st_size for f in tmp.glob("*.fastq.gz")}})

    total = sum(t[3] for t in tasks)
    chunks = []                                    # (lane, tile, start, c0, cn, task_index, last_chunk_of_task)
    for ti, (lane, tile, start, n, _) in enumerate(tasks):
        if ti < resumed:
            continue
        cs = list(range(0, n, CHUNK))
        for j, c0 in enumerate(cs):
            chunks.append((lane, tile, start, c0, min(CHUNK, n - c0), ti, j == len(cs) - 1))
    def open_lane(lane):
        """Opening a lane allocates (index tables, handles). Under memory pressure from other workers or
        programs, wait and retry instead of killing this worker: the checkpoints make a retry safe."""
        import gc
        for attempt in range(12):
            try:
                return Lane(run_dir, lane, layout)
            except MemoryError:
                gc.collect()
                time.sleep(min(60, 5 * (attempt + 1)))
        return Lane(run_dir, lane, layout)

    for lane in sorted({c[0] for c in chunks}):
        lanes[lane] = open_lane(lane)

    def load(ch):                                  # runs in the prefetch thread: file reads + zlib release the GIL
        lane, tile, start, c0, cn = ch[:5]
        ln = lanes[lane]
        pf = ln.pf[start + c0:start + c0 + cn].astype(bool)
        return (ch, pf, ln.matrix(start + c0, cn, pf) if pf.any() else None)

    def load_safe(ch):
        """Reading a chunk allocates ~80 MB per cycle batch; when the machine is short of memory (other programs, other workers) wait and
        try again instead of killing this worker. Nothing has been written for the chunk yet, so a retry is always safe."""
        import gc
        for attempt in range(12):
            try:
                return load(ch)
            except MemoryError:
                gc.collect()
                time.sleep(min(60, 5 * (attempt + 1)))
        return load(ch)

    done = sum(t[3] for t in tasks[:resumed])
    with ThreadPoolExecutor(1) as pre:
        fut = pre.submit(load_safe, chunks[0]) if chunks else None
        for i in range(len(chunks)):
            (lane, tile, start, c0, cn, ti, last), pf, mat = fut.result()
            fut = pre.submit(load_safe, chunks[i + 1]) if i + 1 < len(chunks) else None
            if mat is not None:
                prefix = f"@{names['inst']}:{names.get('number', 'NA')}:{names['fc']}:{lane}:{tile}:".encode()
                ords = np.flatnonzero(pf).astype(np.int64) + c0
                pf_total += mat.shape[1]
                keys = _pack_rows(np.concatenate([mat[i1[0] - 1:i1[1]], mat[i2[0] - 1:i2[1]]]))
                own, dist = lookup_dist(table, keys)
                st.lane_pf[lane] += int(mat.shape[1])
                okm = own >= 0
                if okm.any():
                    bc = np.bincount(own[okm].astype(np.int64) * 3 + dist[okm], minlength=S * 3)
                    for z in np.flatnonzero(bc):
                        st.reads[(lane, int(z) // 3, int(z) % 3)] += int(bc[z])
                order = np.argsort(own, kind="stable")
                own_s = own[order]
                rows = np.ascontiguousarray(mat[:, order].T)             # grouped by sample, contiguous rows
                ords = ords[order]
                bounds = np.flatnonzero(np.r_[True, own_s[1:] != own_s[:-1], True])
                for a, b in zip(bounds[:-1], bounds[1:]):
                    si = int(own_s[a])
                    if si < 0:
                        uk_, uc_ = np.unique(keys[order[a:b]], return_counts=True)
                        for kk, cc in zip(uk_.tolist(), uc_.tolist()):
                            und_keys[kk] += cc
                            st.unk[(lane, kk)] += cc
                        st.add_hops(lane, uk_, uc_, hop_maps)
                        if write_und:
                            # one block per distinct observed index so the header carries it; the
                            # reads of one index are contiguous after the sort
                            gk = keys[order[a:b]]
                            so = np.argsort(gk, kind="stable")
                            gks = gk[so]
                            gb = np.flatnonzero(np.r_[True, gks[1:] != gks[:-1], True])
                            for x, y in zip(gb[:-1], gb[1:]):
                                sel = a + so[x:y]
                                istr = und_index(int(gks[x]))
                                w(S, 1).write(_fastq_block(rows[sel, r1[0] - 1:r1[1]], prefix, ords[sel], 1, istr))
                                w(S, 2).write(_fastq_block(rows[sel, r2[0] - 1:r2[1]], prefix, ords[sel], 2, istr))
                        continue
                    counts[si] += int(b - a)
                    w(si, 1).write(_fastq_block(rows[a:b, r1[0] - 1:r1[1]], prefix, ords[a:b], 1, idx_strs[si]))
                    w(si, 2).write(_fastq_block(rows[a:b, r2[0] - 1:r2[1]], prefix, ords[a:b], 2, idx_strs[si]))
                    st.add_q(lane, si, 1, rows[a:b, r1[0] - 1:r1[1]])
                    st.add_q(lane, si, 2, rows[a:b, r2[0] - 1:r2[1]])
            done += cn
            if last:
                if crash and crash[0] == ti:       # test hook: die after writing the tile but BEFORE its checkpoint
                    for f in writers.values():
                        f.close()
                    raise RuntimeError("simulated crash")
                checkpoint(ti + 1)
            if progress_dir:
                Path(progress_dir, f"w{wid}.json").write_text(json.dumps({"done": done, "total": total}), encoding="utf-8")
    checkpoint(len(tasks))
    for ln in lanes.values():
        ln.close()
    res = {"wid": wid, "pf": pf_total, "counts": dict(counts), "undetermined": pf_total - sum(counts.values()),
           "und_keys": und_keys.most_common(30), "resumed_tasks": resumed, "stats": st.to_json()}
    _atomic_json(res_p, res)
    return res


def _key_str(k: int, L: int) -> str:
    return "".join("ACGTN"[(k >> 3 * (L - 1 - j)) & 7] for j in range(L))


def plan_tasks(run_dir: Path, lanes, max_tiles: int, workers: int):
    """Split all (lane, tile) work into `workers` contiguous groups with near-equal cluster counts."""
    items = []
    for lane in lanes:
        d = run_dir / "Data" / "Intensities" / "BaseCalls" / f"L{lane:03d}"
        off = 0
        for ti, (tile, n) in enumerate(read_bci(d / f"s_{lane}.bci")):
            if not max_tiles or ti < max_tiles:
                items.append((lane, tile, off, n, ti))
            off += n
    total = sum(i[3] for i in items)
    groups, cur, acc, goal = [], [], 0, total / max(1, workers)
    for it in items:
        cur.append(it); acc += it[3]
        if acc >= goal * (len(groups) + 1) and len(groups) < workers - 1:
            groups.append(cur); cur = []
    groups.append(cur)
    return [g for g in groups if g]


WORKER_RAM = 450 * 2**20   # per worker with CHUNK=65536 (a few 20 MB cycle-matrices + FASTQ buffers + interpreter)


def total_ram() -> int:
    """Physical RAM in bytes (0 if unknown)."""
    try:
        if os.name == "nt":
            import ctypes

            class MS(ctypes.Structure):
                _fields_ = [("l", ctypes.c_ulong), ("load", ctypes.c_ulong), ("tp", ctypes.c_ulonglong),
                            ("ap", ctypes.c_ulonglong), ("tpf", ctypes.c_ulonglong), ("apf", ctypes.c_ulonglong),
                            ("tv", ctypes.c_ulonglong), ("av", ctypes.c_ulonglong), ("ae", ctypes.c_ulonglong)]
            ms = MS(); ms.l = ctypes.sizeof(MS)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(ms))
            return int(ms.tp)
        for line in open("/proc/meminfo"):
            if line.startswith("MemTotal"):
                return int(line.split()[1]) * 1024
    except Exception:  # noqa: BLE001
        pass
    return 0


def avail_ram() -> int:
    """Memory that is free right now, in bytes (0 if unknown)."""
    try:
        if os.name == "nt":
            import ctypes

            class MS(ctypes.Structure):
                _fields_ = [("l", ctypes.c_ulong), ("load", ctypes.c_ulong), ("tp", ctypes.c_ulonglong),
                            ("ap", ctypes.c_ulonglong), ("tpf", ctypes.c_ulonglong), ("apf", ctypes.c_ulonglong),
                            ("tv", ctypes.c_ulonglong), ("av", ctypes.c_ulonglong), ("ae", ctypes.c_ulonglong)]
            ms = MS(); ms.l = ctypes.sizeof(MS)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(ms))
            return int(ms.ap)
        for line in open("/proc/meminfo"):
            if line.startswith("MemAvailable"):
                return int(line.split()[1]) * 1024
    except Exception:  # noqa: BLE001
        pass
    return 0


def default_workers() -> int:
    """CPUs - 1, but never more workers than fit in 60% of the machine's memory AND 75% of what is free right now."""
    cpu = max(1, (os.cpu_count() or 2) - 1)
    ram, free = total_ram(), avail_ram()
    if not ram:
        return cpu
    budget = min(0.6 * ram, 0.75 * free) if free else 0.6 * ram
    return max(1, min(cpu, int(budget // WORKER_RAM)))


def _fingerprint(run_dir, sheet, mismatches, max_tiles, flip, groups, extra=None) -> str:
    import hashlib
    h = hashlib.sha1()
    h.update(json.dumps({"run": str(run_dir), "mm": mismatches, "max_tiles": max_tiles, "flip": flip,
                         "groups": [[t[:4] for t in g] for g in groups], "extra": extra or {}, "v": 4}).encode())
    h.update(Path(sheet).read_bytes())
    return h.hexdigest()


def lanes_in_run(run_dir) -> list:
    """Lane numbers present in the run folder, in order."""
    return [int(p.name[1:]) for p in sorted((Path(run_dir) / "Data/Intensities/BaseCalls").glob("L00*"))]


def run_files(run_dir, lanes=None):
    """Every file the splitter reads: per-cycle BCLs, tile index and filter for the lanes in use."""
    bc = Path(run_dir) / "Data" / "Intensities" / "BaseCalls"
    for ln in (lanes or lanes_in_run(run_dir)):
        d = bc / f"L{ln:03d}"
        yield from sorted(d.glob("*.bcl.bgzf"))
        yield d / f"s_{ln}.bci"
        yield d / f"s_{ln}.filter"


def online_only_report(run_dir, lanes=None) -> dict:
    """OneDrive 'online-only' placeholders among the run's files (Windows only): see paths.online_only."""
    from . import paths
    return paths.online_only(run_files(run_dir, lanes))


def demux(run_dir, sheet, outdir, lanes=None, mismatches=1, max_tiles=0, i2_orientation="auto", workers=None,
          log=print, progress_file=None, fresh=False, strict_sheet=True, write_undetermined=True,
          allow_online_only=False, _crash=None):
    t0 = time.time()
    run_dir, outdir = Path(run_dir), Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    layout = read_layout(run_dir)
    lanes = lanes or lanes_in_run(run_dir)
    if not allow_online_only:
        rep = online_only_report(run_dir, lanes)
        if rep["count"]:
            raise RuntimeError(
                f"{rep['count']} of {rep['total']} run files are OneDrive 'online-only' placeholders: their data is not on this "
                f"disk (for example {rep['examples'][0]}). Reading them downloads them one at a time and fails intermittently "
                "over a run this size. In File Explorer, right-click the run folder, choose 'Always keep on this device', and wait "
                "until the sync finishes (the cloud icons become green ticks). Then start again: the progress already saved "
                "is kept. (To try anyway: --allow-online-only.)")
    # Sheet rows restricted to the lanes being demultiplexed, with duplicate/unsafe IDs refused.
    samples = samples_from_sheet(Path(sheet), lanes=lanes, strict=strict_sheet)
    oc = read_override(sheet)
    layout = apply_override(layout, oc, samples, log)      # index masks / read trims; clear errors for UMI and bad lengths
    if layout["_override"] != samplesheet.expected_override_cycles({"reads": [
            {"indexed": k.startswith("i"), "cycles": layout["_full"][k][1] - layout["_full"][k][0] + 1}
            for k in sorted(layout["_full"], key=lambda k: layout["_full"][k][0])]}):
        log(f"demux: using OverrideCycles {layout['_override']}")
    plan_p = outdir / "demux_plan.json"
    saved = None
    if not workers and not fresh and plan_p.exists():
        try:
            saved = json.loads(plan_p.read_text(encoding="utf-8"))
            if saved.get("run") != str(run_dir) or saved.get("max_tiles") != max_tiles or saved.get("mismatches") != mismatches or saved.get("lanes") != lanes:
                saved = None
        except ValueError:
            saved = None
    if saved:
        workers = int(saved["workers"])
        log(f"demux: continuing with the original plan of {workers} workers so the saved progress stays valid")
    workers = workers or default_workers()
    flip = i2_orientation == "revcomp"
    if i2_orientation == "auto":
        flip = detect_i2_flip(run_dir, lanes[0], layout, samples, log)
    groups = plan_tasks(run_dir, lanes, max_tiles, workers)
    fp = _fingerprint(run_dir, sheet, mismatches, max_tiles, flip, groups,
                      {"und": bool(write_undetermined), "oc": layout["_override"]})
    plan_p.write_text(json.dumps({"run": str(run_dir), "max_tiles": max_tiles, "mismatches": mismatches, "lanes": lanes, "workers": workers}), encoding="utf-8")
    done_p = outdir / "demux.complete.json"
    if fresh:
        import shutil
        for d in outdir.glob("_w*"):
            shutil.rmtree(d, ignore_errors=True)
        if done_p.exists():
            done_p.unlink()
    elif done_p.exists():
        try:
            prev = json.loads(done_p.read_text(encoding="utf-8"))
            if prev.get("fp") == fp and all((outdir / f"{s['sample']}_R1.fastq.gz").exists() for s in samples) \
                    and (not write_undetermined or (outdir / "Undetermined_R1.fastq.gz").exists()):
                log("demux: already complete for these inputs and settings: skipping (use --fresh to redo)")
                return prev["result"]
        except ValueError:
            pass
        done_p.unlink()
    pdir = outdir / "_progress"
    pdir.mkdir(exist_ok=True)
    jobs = [(str(run_dir), k, g, samples, str(outdir), mismatches, flip, layout, str(pdir), fp,
             _crash if (_crash and _crash[1] == k) else None, bool(write_undetermined)) for k, g in enumerate(groups)]
    log(f"demux: {len(jobs)} workers, {sum(len(g) for g in groups)} lane-tiles")
    with ProcessPoolExecutor(max_workers=len(jobs)) as ex:
        futs = [ex.submit(_worker, j) for j in jobs]
        while not all(f.done() for f in futs):
            time.sleep(2)
            if progress_file:
                _write_progress(pdir, progress_file, t0)
        results = [f.result() for f in futs]
    if progress_file:
        _write_progress(pdir, progress_file, t0, finished=True)
    # merge worker files per sample, in worker (= lane/tile) order; gzip members concatenate
    def merge(si, base):
        for mate in (1, 2):
            dest = outdir / f"{base}_R{mate}.fastq.gz"
            part = dest.with_name(dest.name + ".part")
            with open(part, "wb") as out:
                for r in sorted(results, key=lambda r: r["wid"]):
                    p = outdir / f"_w{r['wid']:03d}" / f"{si:04d}_R{mate}.fastq.gz"
                    if p.exists():
                        with open(p, "rb") as src:
                            while blk := src.read(8 << 20):
                                out.write(blk)
                if out.tell() == 0:
                    out.write(gzip.compress(b""))  # valid empty gzip so downstream tools do not choke
            os.replace(part, dest)                 # worker files are kept until every sample is merged (merge is re-runnable)

    stats = []
    for si, s in enumerate(samples):
        n = sum(r["counts"].get(si, 0) for r in results)
        merge(si, s["sample"])
        stats.append({"sample": s["sample"], "index": s["i1"] + "+" + s["i2"], "reads": n})
    if write_undetermined:
        merge(len(samples), "Undetermined")
    import shutil
    for r in results:
        shutil.rmtree(outdir / f"_w{r['wid']:03d}", ignore_errors=True)
    shutil.rmtree(pdir, ignore_errors=True)
    l1 = layout["i1"][1] - layout["i1"][0] + 1
    L = l1 + layout["i2"][1] - layout["i2"][0] + 1
    report = write_reports(outdir, samples, results, layout, flip, lanes)
    tot_pf = sum(r["pf"] for r in results)
    und = sum(r["undetermined"] for r in results)
    for s in stats:
        s["pct_of_pf"] = round(100 * s["reads"] / tot_pf, 4) if tot_pf else 0
    with open(outdir / "demux_stats.tsv", "w", encoding="utf-8", newline="") as f:
        f.write("sample\tindex\treads\tpct_of_pf\n")
        for s in stats:
            f.write(f"{s['sample']}\t{s['index']}\t{s['reads']}\t{s['pct_of_pf']}\n")
    agg = Counter()
    for r in results:
        for k, c in r["und_keys"]:
            agg[_key_str(k, L)] += c
    secs = round(time.time() - t0, 1)
    with open(outdir / "demux_summary.txt", "w", encoding="utf-8") as f:
        f.write(f"lanes\t{lanes}\npf_clusters\t{tot_pf}\nassigned\t{tot_pf - und}\nundetermined\t{und}\n"
                f"pct_undetermined\t{round(100 * und / tot_pf, 3) if tot_pf else 0}\ni2_revcomp\t{flip}\nmismatches\t{mismatches}\n"
                f"max_tiles_per_lane\t{max_tiles or 'all'}\nworkers\t{len(jobs)}\nseconds\t{secs}\n"
                "top_undetermined_index_pairs (i1+i2 as read; i2 not reverse-complemented)\n")
        for k, c in agg.most_common(20):
            f.write(f"{k[:l1]}+{k[l1:]}\t{c}\n")
    resumed = sum(r.get("resumed_tasks", 0) for r in results)
    out = {"pf": tot_pf, "undetermined": und, "i2_revcomp": flip, "samples": stats, "seconds": secs, "resumed_tiles": resumed, "report": report["total"]}
    done_p.write_text(json.dumps({"fp": fp, "result": out}), encoding="utf-8")
    return out


def _write_progress(pdir: Path, dest, t0, finished=False):
    done = total = 0
    for p in pdir.glob("w*.json"):
        try:
            j = json.loads(p.read_text(encoding="utf-8", errors="replace")); done += j["done"]; total += j["total"]
        except Exception:  # noqa: BLE001  (file mid-write)
            pass
    Path(dest).write_text(json.dumps({"done": done, "total": total, "elapsed": round(time.time() - t0),
                                      "finished": finished}), encoding="utf-8")


def detect_i2_flip(run_dir, lane, layout, samples, log=print, ntile_clusters=200000):
    """Compare exact-match rate of i5 as written vs reverse-complemented on the first clusters of one lane."""
    ln = Lane(run_dir, lane, layout)
    try:
        n = min(ntile_clusters, ln.tiles[0][1])
        mat = ln.matrix(0, n, ln.pf[:n].astype(bool))
    finally:
        ln.close()
    i1, i2 = layout["i1"], layout["i2"]
    l1, l2 = i1[1] - i1[0] + 1, i2[1] - i2[0] + 1
    if l2 <= 0:
        return False                                   # no index 2 in use: nothing to orient
    keys = _pack_rows(np.concatenate([mat[i1[0] - 1:i1[1]], mat[i2[0] - 1:i2[1]]]))
    sc = {}
    for flip in (False, True):
        tg = [np.concatenate([_codes(s["i1"][:l1]), _codes((revcomp(s["i2"]) if flip else s["i2"])[:l2])]) for s in samples]
        sc[flip] = int((lookup(build_table(tg, l1, l2, 0), keys) >= 0).sum())
    log(f"i5 orientation test on {len(keys)} clusters: as-written {sc[False]}, reverse-complement {sc[True]}")
    if max(sc.values()) < 0.05 * len(keys):
        raise ValueError("neither i5 orientation matches the index reads; check the SampleSheet / run")
    return sc[True] > sc[False]
