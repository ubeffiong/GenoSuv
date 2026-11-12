"""Counting-based dN/dS (Nei-Gojobori 1986, with the Jukes-Cantor correction).

Why this exists alongside the HyPhy parsers in `selection.py`: HyPhy gives site-level tests
but needs the container, a codon alignment and a tree, so nothing in the toolkit could report
a gene-wide dN/dS on its own. This module computes it directly from a codon alignment, is
fast, and - being a counting method - can be checked against worked examples, which is how
the tests pin it.

What it is NOT: a model-based test of selection. dN/dS over a whole gene averages over sites
and lineages, so purifying selection at most sites hides positive selection at a few; a value
below 1 is not evidence that no site is under positive selection. For that, use FEL/MEME
(`selection.py`) and report both.
"""
from __future__ import annotations

import math
from itertools import combinations

from .seqio import CODON

STOPS = {c for c, aa in CODON.items() if aa == "*"}
BASES = "ACGT"


def _sites(codon: str) -> tuple:
    """(synonymous sites, nonsynonymous sites) of one codon, by the Nei-Gojobori counting."""
    aa = CODON.get(codon)
    if aa is None or aa == "*" or any(b not in BASES for b in codon):
        return 0.0, 0.0
    syn = 0.0
    for i in range(3):
        for b in BASES:
            if b == codon[i]:
                continue
            alt = codon[:i] + b + codon[i + 1:]
            alt_aa = CODON.get(alt)
            if alt_aa is None or alt_aa == "*":      # changes to a stop are not counted
                continue
            syn += (alt_aa == aa) / 3.0
    return syn, 3.0 - syn


def _pathway_diffs(c1: str, c2: str) -> tuple:
    """(synonymous, nonsynonymous) differences between two codons, averaged over all
    mutational pathways (the standard treatment of multiple differences)."""
    pos = [i for i in range(3) if c1[i] != c2[i]]
    if not pos:
        return 0.0, 0.0
    aa1, aa2 = CODON.get(c1), CODON.get(c2)
    if aa1 in (None, "*") or aa2 in (None, "*"):
        return 0.0, 0.0
    if len(pos) == 1:
        return (1.0, 0.0) if aa1 == aa2 else (0.0, 1.0)
    import itertools
    syn = non = 0.0
    paths = 0
    for order in itertools.permutations(pos):
        cur = c1
        s = n = 0
        dead = False
        for i in order:
            nxt = cur[:i] + c2[i] + cur[i + 1:]
            a, b = CODON.get(cur), CODON.get(nxt)
            if b in (None, "*"):                     # a pathway through a stop codon is impossible
                dead = True
                break
            s += a == b
            n += a != b
            cur = nxt
        if dead:
            continue
        syn += s
        non += n
        paths += 1
    if not paths:
        return 0.0, 0.0
    return syn / paths, non / paths


def pair_dnds(seq1: str, seq2: str, jc_correction: bool = True) -> dict:
    """dN/dS between two in-frame, aligned coding sequences."""
    n = min(len(seq1), len(seq2)) // 3
    S = N = Sd = Nd = 0.0
    compared = 0
    for k in range(n):
        c1, c2 = seq1[3 * k:3 * k + 3].upper(), seq2[3 * k:3 * k + 3].upper()
        if any(b not in BASES for b in c1 + c2):
            continue                                  # gap or ambiguity: the codon is skipped
        if c1 in STOPS or c2 in STOPS:
            continue
        s1, n1 = _sites(c1)
        s2, n2 = _sites(c2)
        S += (s1 + s2) / 2
        N += (n1 + n2) / 2
        sd, nd = _pathway_diffs(c1, c2)
        Sd += sd
        Nd += nd
        compared += 1
    pS = Sd / S if S else float("nan")
    pN = Nd / N if N else float("nan")

    def jc(p):
        if p != p:
            return p
        if p >= 0.75:
            return float("nan")                      # saturated: the correction is undefined
        return -0.75 * math.log(1 - 4 * p / 3)

    dS, dN = (jc(pS), jc(pN)) if jc_correction else (pS, pN)
    ratio = (dN / dS) if (dS and dS == dS and dS > 0) else float("nan")
    return {"codons_compared": compared, "syn_sites": round(S, 3), "nonsyn_sites": round(N, 3),
            "syn_diffs": round(Sd, 3), "nonsyn_diffs": round(Nd, 3),
            "pS": round(pS, 6) if pS == pS else "", "pN": round(pN, 6) if pN == pN else "",
            "dS": (round(dS, 6) + 0.0) if dS == dS else "", "dN": (round(dN, 6) + 0.0) if dN == dN else "",
            "dn_ds": round(ratio, 4) if ratio == ratio else ""}


def gene_dnds(aln: dict, ids: list | None = None, jc_correction: bool = True,
              max_pairs: int = 5000) -> dict:
    """Mean pairwise dN/dS over a codon alignment, with the pair count reported.

    Pairwise averaging (rather than one fit) keeps the method transparent, but the pairs are
    not independent - they share ancestry - so the spread between pairs is NOT a confidence
    interval and is reported as a range only."""
    ids = list(ids if ids is not None else aln)
    lengths = {len(aln[i]) for i in ids}
    if len(lengths) != 1:
        raise ValueError("sequences are not aligned (unequal lengths)")
    if lengths.pop() % 3:
        raise ValueError("alignment length is not a multiple of 3: this is not a codon alignment")
    n = len(ids)
    total = n * (n - 1) // 2
    if total <= max_pairs:
        pair_list = list(combinations(ids, 2))
        sampled = False
    else:
        # Take a random, seeded sample of pairs. The first max_pairs of combinations() are all the
        # pairs of the first ~100 sequences, which made the estimate depend on file order.
        import random
        rng = random.Random(1)
        chosen: set = set()
        while len(chosen) < max_pairs:
            i, j = rng.randrange(n), rng.randrange(n)
            if i != j:
                chosen.add((min(i, j), max(i, j)))
        pair_list = [(ids[i], ids[j]) for i, j in sorted(chosen)]
        sampled = True
    vals, dn, ds = [], [], []
    pairs = 0
    for a, b in pair_list:
        r = pair_dnds(aln[a], aln[b], jc_correction)
        pairs += 1
        if r["dN"] != "" and r["dS"] != "":
            dn.append(r["dN"])
            ds.append(r["dS"])
            if r["dn_ds"] != "":
                vals.append(r["dn_ds"])
    if not dn or sum(ds) <= 0:
        return {"n_sequences": n, "pairs_compared": pairs, "pairs_sampled": sampled,
                "dn_ds": "", "mean_dn_ds": "",
                "note": "no pair had a usable dS (identical sequences, or saturation)"}
    # Ratio of means (sum dN / sum dS) over every pair with a defined dN and dS. The mean of the
    # per-pair ratios drops each pair with dS = 0, which removes exactly the closely related pairs
    # whose differences are all nonsynonymous, and is dominated by pairs with dS near 0.
    ratio = sum(dn) / sum(ds)
    mean = sum(vals) / len(vals) if vals else ""
    return {"n_sequences": n, "pairs_compared": pairs, "pairs_sampled": sampled,
            "pairs_used": len(dn),
            "mean_dN": round(sum(dn) / len(dn), 6), "mean_dS": round(sum(ds) / len(ds), 6),
            "dn_ds": round(ratio, 4),
            "mean_dn_ds": round(mean, 4) if mean != "" else "",
            "min_dn_ds": round(min(vals), 4) if vals else "", "max_dn_ds": round(max(vals), 4) if vals else "",
            "interpretation": ("dN/dS < 1: purifying selection dominates the gene as a whole"
                               if ratio < 1 else
                               "dN/dS > 1: unusual for a whole gene - check alignment frame, "
                               "recombination and sequencing errors before interpreting it"),
            "caveat": "gene-wide ratio of mean dN to mean dS over sequence pairs; it cannot detect "
                      "selection at a few sites. Pairs share ancestry, so min/max is a range, not a CI. "
                      "mean_dn_ds (mean of per-pair ratios) is kept for comparison only: it omits "
                      "every pair with dS = 0 and is dominated by pairs with small dS, so it can "
                      "be biased in either direction."}


def by_region(aln: dict, regions: list, ids: list | None = None) -> list:
    """Per-region (per-gene or per-domain) dN/dS. regions: [(name, start1, end1)] 1-based,
    inclusive, in codon-alignment coordinates."""
    out = []
    length = len(next(iter(aln.values()))) if aln else 0
    for name, a, b in regions:
        if a < 1 or b > length or b < a:
            out.append({"region": name, "start": a, "end": b, "dn_ds": "", "mean_dn_ds": "",
                        "note": f"region {a}-{b} is outside the alignment (1-{length}): not analysed"})
            continue
        if (a - 1) % 3:
            out.append({"region": name, "start": a, "end": b, "dn_ds": "", "mean_dn_ds": "",
                        "note": f"region starts at {a}, which is not the first base of a codon in this "
                                "alignment (1, 4, 7, ...): a shifted frame measures nonsense, so it is not analysed"})
            continue
        if (b - a + 1) % 3:
            out.append({"region": name, "start": a, "end": b, "mean_dn_ds": "",
                        "note": "region length is not a multiple of 3: not an in-frame region"})
            continue
        sub = {i: s[a - 1:b] for i, s in aln.items()}
        try:
            r = gene_dnds(sub, ids)
        except ValueError as e:
            r = {"mean_dn_ds": "", "note": str(e)}
        out.append({"region": name, "start": a, "end": b, **r})
    return out
