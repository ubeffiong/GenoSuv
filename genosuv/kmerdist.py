"""Reference-free pairwise distance from split k-mers: no reference, no alignment, no mapping.

A split k-mer is two flanks of length `(k-1)/2` around one middle base. If two genomes share a pair of flanks but differ in the middle base, that
is a SNP, found without aligning anything. This is the idea of SKA (Harris 2018), re-implemented here from the description; the code is not SKA's
and gives its own numbers. It is quick, and useful when no good reference exists, when the reference is distant, or for a first look at isolates
before an alignment is built.

Flank pairs seen with more than one middle base inside one genome (repeats, or a genome that carries a mixed base) are dropped from that genome.
Only A/C/G/T are used. The strand is assumed the same for every genome; reverse-complement the input first when it is not.

What this does not do. It UNDERCOUNTS differences: two SNPs closer than about k/2 destroy the flank of both, so dense variation (and any indel) vanishes
from the comparison. `shared_fraction` says how much of the genome the comparison covered; read a small one as a warning that `snps` is a lower bound.
It is not a replacement for an alignment when genomes are distant. Checked against alignment SNP counts on simulated genomes in the tests; not
validated on real data.
"""
from __future__ import annotations

import numpy as np

DEFAULT_K = 15
CAVEATS = ["SNP counts are lower bounds: variants closer than about k/2, and indels, remove the k-mers they touch.",
           "Strand is assumed identical across genomes.",
           "A small shared_fraction means the genomes share little and the count is not comparable with an alignment count."]


def split_kmers(seq: str, k: int = DEFAULT_K) -> dict:
    """{(left flank, right flank): middle base} for one genome; flanks seen with two middle bases are removed."""
    if k < 5 or k % 2 == 0:
        raise ValueError("k must be odd and at least 5")
    s = seq.upper().replace("U", "T")
    h = (k - 1) // 2
    out, bad = {}, set()
    for i in range(len(s) - k + 1):
        w = s[i:i + k]
        if set(w) - set("ACGT"):
            continue
        key = (w[:h], w[h + 1:])
        m = w[h]
        if key in out and out[key] != m:
            bad.add(key)
        out[key] = m
    for key in bad:
        out.pop(key, None)
    return out


def pairwise(genomes: dict, k: int = DEFAULT_K, min_shared_fraction: float = 0.0) -> dict:
    """{'status','pairs','caveats'}. Row: a, b, snps, shared_kmers, shared_fraction (of the smaller genome's k-mers), snps_per_kb."""
    if len(genomes) < 2:
        return {"status": "at least 2 genomes are needed"}
    try:
        km = {n: split_kmers(s, k) for n, s in genomes.items()}
    except ValueError as e:
        return {"status": str(e)}
    names = list(km)
    rows = []
    for i in range(len(names)):
        A = km[names[i]]
        for j in range(i + 1, len(names)):
            B = km[names[j]]
            small, big = (A, B) if len(A) <= len(B) else (B, A)
            shared = snps = 0
            for key, m in small.items():
                o = big.get(key)
                if o is not None:
                    shared += 1
                    snps += (o != m)
            frac = shared / max(min(len(A), len(B)), 1)
            if frac < min_shared_fraction:
                continue
            rows.append({"a": names[i], "b": names[j], "snps": int(snps), "shared_kmers": shared, "shared_fraction": round(frac, 4),
                         "snps_per_kb": round(1000 * snps / shared, 4) if shared else ""})
    return {"status": "ok", "pairs": rows, "k": k, "caveats": CAVEATS}
