"""Read-level sequencing simulator: FASTQ from genomes, with the artefacts that break pipelines.

Why this exists. The existing benchmark (`simulate.py` + `benchmark.py`) hands the analyses
hand-written evidence files - consensus genomes, mapping statistics, VCFs - so it scores the
Python on inputs that were written in the shape the Python expects. It cannot catch a wrong
reference choice, a lost lane, a mate-pairing bug, a mask that disagrees with the caller, or a
consensus that fills unresolved sites with the reference base, because none of those stages
ever run. Those are exactly the places where the real bugs were found.

This module starts one step earlier: it writes **reads**, which the real pipeline must
demultiplex, trim, map, pile up and call. Its model is deliberately independent of the
analysis code - it shares no thresholds, no caller, no distance function - so agreement
between truth and output is evidence rather than an echo.

What it models, and why each one matters
  * per-cycle quality decay, with errors actually drawn at the reported probability, so a
    quality-aware caller is tested rather than flattered;
  * indels in reads (homopolymer-biased), which break naive alignment and consensus;
  * host (human-like) background and an off-target organism, so host depletion, on-target
    percentage and taxonomic screening have something to find;
  * capture/amplicon coverage bias with dropout regions, so "mean depth" hides low-depth
    regions exactly as it does in real capture data;
  * PCR duplicates, so duplicate marking (and its absence) is visible;
  * adapter read-through on short fragments, so trimming is exercised;
  * index hopping between samples, so a negative control can be contaminated the way a real
    patterned flow cell contaminates it;
  * per-sample library depth driven by Ct, so sequencing success is confounded with viral load
    exactly as it is in the field.

Everything is written alongside a truth table. Nothing here reads the analysis modules.
"""
from __future__ import annotations

import gzip
import json
import math
import random
from pathlib import Path

BASES = "ACGT"
ADAPTER_R1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
ADAPTER_R2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"


def _rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def _phred(q: int) -> str:
    return chr(33 + max(2, min(41, int(q))))


class ErrorModel:
    """Per-cycle quality decay plus a substitution/indel model.

    The reported quality is the one used to draw the error, so a base called Q30 really is
    wrong about one time in a thousand. Pipelines that trust quality are then tested honestly;
    a simulator that writes high qualities and no errors tests nothing."""

    def __init__(self, q_start: float = 38.0, q_end: float = 27.0, read_len: int = 150,
                 indel_rate: float = 2e-4, homopolymer_factor: float = 6.0):
        self.q_start, self.q_end, self.read_len = q_start, q_end, read_len
        self.indel_rate, self.homopolymer_factor = indel_rate, homopolymer_factor

    def quality_at(self, cycle: int) -> float:
        f = cycle / max(1, self.read_len - 1)
        return self.q_start + (self.q_end - self.q_start) * (f ** 1.5)

    def apply(self, seq: str, rnd: random.Random) -> tuple:
        """(observed_sequence, quality_string, n_substitutions, n_indels)."""
        out, quals = [], []
        subs = indels = 0
        i = 0
        cycle = 0
        run_base, run_len = "", 0
        while cycle < self.read_len and i < len(seq):
            b = seq[i]
            q = self.quality_at(cycle)
            p = 10 ** (-q / 10)
            run_len = run_len + 1 if b == run_base else 1
            run_base = b
            p_indel = self.indel_rate * (self.homopolymer_factor if run_len >= 4 else 1.0)
            r = rnd.random()
            if r < p_indel / 2 and b != "N":                      # deletion: skip this base
                indels += 1
                i += 1
                continue
            if r < p_indel:                                       # insertion: duplicate it
                indels += 1
                out.append(b)
                quals.append(_phred(q - 4))
                cycle += 1
                continue
            if b != "N" and rnd.random() < p:
                out.append(rnd.choice([x for x in BASES if x != b]))
                subs += 1
            else:
                out.append(b)
            quals.append(_phred(q))
            cycle += 1
            i += 1
        while cycle < self.read_len:                              # ran off the end of the fragment
            out.append("N")
            quals.append(_phred(2))
            cycle += 1
        return "".join(out), "".join(quals), subs, indels


class CaptureBias:
    """Smooth multiplicative coverage bias plus hard dropout windows.

    Real capture and amplicon data are not uniformly covered: GC-extreme and probe-poor
    regions drop out. A simulator with uniform depth makes every completeness and iSNV
    threshold look better than it is."""

    def __init__(self, length: int, rnd: random.Random, amplitude: float = 0.55,
                 n_waves: int = 5, dropouts: int = 2, dropout_len: int = 260,
                 dropout_depth: float = 0.04):
        self.length = length
        self.waves = [(rnd.uniform(0.5, 3.0), rnd.uniform(0, 2 * math.pi)) for _ in range(n_waves)]
        self.amplitude = amplitude
        self.dropouts = []
        for _ in range(dropouts):
            start = rnd.randrange(0, max(1, length - dropout_len))
            self.dropouts.append((start, start + dropout_len))
        self.dropout_depth = dropout_depth

    def weight(self, pos: int) -> float:
        f = pos / max(1, self.length)
        w = 1.0
        for period, phase in self.waves:
            w *= 1.0 + self.amplitude / len(self.waves) * math.sin(2 * math.pi * period * f + phase)
        for a, b in self.dropouts:
            if a <= pos < b:
                w *= self.dropout_depth
        return max(0.001, w)


def _weighted_start(bias: CaptureBias, span: int, rnd: random.Random, tries: int = 12) -> int:
    """Rejection-sample a fragment start under the coverage bias."""
    for _ in range(tries):
        p = rnd.randrange(0, max(1, span))
        if rnd.random() < bias.weight(p):
            return p
    return rnd.randrange(0, max(1, span))


def _host_genome(rnd: random.Random, length: int = 60000) -> str:
    """A host-like background: GC-varying, repetitive in places. Not a real human sequence."""
    out = []
    while len(out) < length:
        if rnd.random() < 0.08:                                   # a repeat block
            unit = "".join(rnd.choice(BASES) for _ in range(rnd.randrange(6, 40)))
            out.extend(list(unit * rnd.randrange(3, 12)))
        else:
            gc = rnd.uniform(0.3, 0.6)
            out.extend(rnd.choices("GC" if rnd.random() < gc else "AT", k=rnd.randrange(200, 2000)))
    return "".join(out[:length])


def _fastq_record(fh, name: str, seq: str, qual: str, comment: str = ""):
    fh.write(f"@{name}{(' ' + comment) if comment else ''}\n{seq}\n+\n{qual}\n")


def simulate_sample(genomes: dict, depth: float, out_r1, out_r2, rnd: random.Random,
                    read_len: int = 150, frag_mean: int = 320, frag_sd: int = 90,
                    host_fraction: float = 0.0, host_seq: str = "", offtarget: dict | None = None,
                    offtarget_fraction: float = 0.0, duplicate_rate: float = 0.08,
                    model: ErrorModel | None = None, instrument: str = "NS500300",
                    run_number: int = 8, flowcell: str = "SIMFLOWCELL", lane: int = 1,
                    sample_index: str = "AAAACCCC+GGGGTTTT", foreign: list | None = None) -> dict:
    """Write paired FASTQ for one library. Returns per-sample truth counts.

    `foreign`: reads hopped in from other samples, as (name, r1, q1, r2, q2) tuples - they are
    written into THIS sample's files, which is what index hopping does."""
    model = model or ErrorModel(read_len=read_len)
    stats = {"target_pairs": 0, "host_pairs": 0, "offtarget_pairs": 0, "duplicate_pairs": 0,
             "hopped_in_pairs": 0, "substitutions": 0, "indels": 0, "adapter_pairs": 0,
             "per_segment": {}}
    bias = {sid: CaptureBias(len(s), rnd) for sid, s in genomes.items()}
    total_len = sum(len(s) for s in genomes.values()) or 1
    n_target = int(depth * total_len / (2 * read_len))
    n_host = int(n_target * host_fraction / max(1e-9, 1 - host_fraction)) if host_fraction else 0
    n_off = int(n_target * offtarget_fraction / max(1e-9, 1 - offtarget_fraction)) if offtarget_fraction else 0

    def emit(fh1, fh2, src_name: str, template: str, b: CaptureBias | None, kind: str, idx: int):
        frag = max(read_len + 10, int(rnd.gauss(frag_mean, frag_sd)))
        span = max(1, len(template) - frag)
        start = _weighted_start(b, span, rnd) if b else rnd.randrange(0, max(1, span))
        frag_seq = template[start:start + frag]
        if len(frag_seq) < read_len:                              # short fragment: adapter read-through
            stats["adapter_pairs"] += 1
            frag_seq = frag_seq + ADAPTER_R1
        r1_t = frag_seq[:read_len]
        r2_t = _rc(frag_seq)[:read_len]
        r1, q1, s1, i1 = model.apply(r1_t, rnd)
        r2, q2, s2, i2 = model.apply(r2_t, rnd)
        stats["substitutions"] += s1 + s2
        stats["indels"] += i1 + i2
        name = f"{instrument}:{run_number}:{flowcell}:{lane}:1101:{1000 + idx}:{2000 + idx}"
        comment = f"1:N:0:{sample_index}"
        _fastq_record(fh1, name, r1, q1, "1:N:0:" + sample_index)
        _fastq_record(fh2, name, r2, q2, "2:N:0:" + sample_index)
        stats[kind] += 1
        if kind == "target_pairs":
            stats["per_segment"][src_name] = stats["per_segment"].get(src_name, 0) + 1
        return (name, r1, q1, r2, q2), comment

    idx = 0
    with gzip.open(out_r1, "wt") as fh1, gzip.open(out_r2, "wt") as fh2:
        order = list(genomes.items())
        for k in range(n_target):
            sid, seq = order[k % len(order)]
            rec, _ = emit(fh1, fh2, sid, seq, bias[sid], "target_pairs", idx)
            idx += 1
            # PCR duplicate: the identical fragment sequenced again (same sequence, new name)
            if rnd.random() < duplicate_rate:
                name = f"{instrument}:{run_number}:{flowcell}:{lane}:1101:{1000 + idx}:{2000 + idx}"
                _fastq_record(fh1, name, rec[1], rec[2], "1:N:0:" + sample_index)
                _fastq_record(fh2, name, rec[3], rec[4], "2:N:0:" + sample_index)
                stats["duplicate_pairs"] += 1
                idx += 1
        for _ in range(n_host):
            emit(fh1, fh2, "host", host_seq, None, "host_pairs", idx)
            idx += 1
        if offtarget and n_off:
            names = list(offtarget)
            for k in range(n_off):
                nm = names[k % len(names)]
                emit(fh1, fh2, nm, offtarget[nm], None, "offtarget_pairs", idx)
                idx += 1
        for rec in (foreign or []):
            _fastq_record(fh1, rec[0], rec[1], rec[2], "1:N:0:" + sample_index)
            _fastq_record(fh2, rec[0], rec[3], rec[4], "2:N:0:" + sample_index)
            stats["hopped_in_pairs"] += 1
    stats["total_pairs"] = (stats["target_pairs"] + stats["host_pairs"] + stats["offtarget_pairs"]
                            + stats["duplicate_pairs"] + stats["hopped_in_pairs"])
    stats["on_target_fraction"] = round(
        (stats["target_pairs"] + stats["duplicate_pairs"]) / stats["total_pairs"], 4) if stats["total_pairs"] else 0.0
    return stats


def depth_for_ct(ct: float, max_depth: float = 900.0, ct_at_half: float = 28.0, steepness: float = 0.55) -> float:
    """Library depth as a falling function of Ct.

    This is the confounder that matters most in practice: viral load drives how much genome is
    recovered, and it is also associated with severity. An analysis of outcome against any
    sequencing-derived quantity that ignores Ct is measuring this curve."""
    return max_depth / (1 + math.exp(steepness * (ct - ct_at_half)))
