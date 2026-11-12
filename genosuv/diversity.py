"""Nucleotide diversity statistics over an alignment (column-wise, O(sites x n))."""
from __future__ import annotations

import math
from collections import Counter

BASES = "ACGT"


def check_aligned(aln: dict) -> int:
    """Length of the alignment, or an error.

    Every statistic here assumes homologous columns. Python's zip() silently truncates to the
    shortest sequence, so an unaligned input used to produce confident-looking numbers from
    partly non-homologous positions."""
    lengths = {len(s) for s in aln.values()}
    if not lengths:
        raise ValueError("empty alignment")
    if len(lengths) != 1:
        raise ValueError(f"sequences are not aligned: {len(lengths)} different lengths "
                         f"({min(lengths)}-{max(lengths)} nt)")
    return lengths.pop()


def _columns(aln: dict, ids: list):
    L = check_aligned(aln)
    for j in range(L):
        yield j, [aln[i][j] for i in ids]


def site_pi(col: list):
    """Mean pairwise difference probability at one column (pairwise deletion of non-ACGT)."""
    c = Counter(b for b in col if b in BASES)
    n = sum(c.values())
    if n < 2:
        return None
    return 1 - sum(v * (v - 1) for v in c.values()) / (n * (n - 1))


def pi_per_site(aln: dict, ids: list | None = None, start: int = 0, end: int | None = None,
                sites: list | None = None):
    """Mean per-site nucleotide diversity.

    `sites`: restrict to these column indices. Pass the complete-site set when pi is to be
    compared with Tajima's D, which is computed on complete sites only - otherwise the two
    statistics describe different parts of the alignment and cannot be read together."""
    ids = ids or list(aln)
    L = check_aligned(aln)
    end = L if end is None else min(end, L)
    cols = range(start, end) if sites is None else [j for j in sites if start <= j < end]
    vals = []
    for j in cols:
        p = site_pi([aln[i][j] for i in ids])
        if p is not None:
            vals.append(p)
    return (sum(vals) / len(vals) if vals else float("nan")), len(vals)


def complete_sites(aln: dict, ids: list):
    """Columns where all sequences are unambiguous ACGT."""
    out = []
    for j, col in _columns(aln, ids):
        if all(b in BASES for b in col):
            out.append((j, col))
    return out


def tajima_d(aln: dict, ids: list | None = None):
    """Tajima's D on complete sites. Returns (D, S, sites_used) or (nan, S, used)."""
    ids = ids or list(aln)
    n = len(ids)
    sites = complete_sites(aln, ids)
    S = sum(1 for _, col in sites if len(set(col)) > 1)
    if n < 4 or S == 0:
        return float("nan"), S, len(sites)
    pi_sum = 0.0
    for _, col in sites:
        c = Counter(col)
        pi_sum += 1 - sum(v * (v - 1) for v in c.values()) / (n * (n - 1))
    a1 = sum(1 / i for i in range(1, n))
    a2 = sum(1 / i ** 2 for i in range(1, n))
    b1 = (n + 1) / (3 * (n - 1))
    b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)
    var = e1 * S + e2 * S * (S - 1)
    return ((pi_sum - S / a1) / math.sqrt(var) if var > 0 else float("nan")), S, len(sites)


def summarize_group(aln: dict, ids: list, label: str) -> dict:
    """pi and Tajima's D for one group, reported on BOTH site sets.

    pi uses pairwise deletion (every site with >= 2 called bases) while Tajima's D needs
    complete sites. Reporting only one pi next to D invited the two to be compared although
    they came from different parts of the alignment, so both are given explicitly."""
    check_aligned(aln)
    pi, used = pi_per_site(aln, ids)
    complete = [j for j, _ in complete_sites(aln, ids)]
    pi_c, used_c = pi_per_site(aln, ids, sites=complete)
    D, S, cs = tajima_d(aln, ids)
    return {"group": label, "n": len(ids),
            "pi_per_site": round(pi, 6) if pi == pi else "", "sites_compared": used,
            "pi_per_site_complete_sites": round(pi_c, 6) if pi_c == pi_c else "",
            "sites_compared_complete": used_c,
            "segregating_sites_complete": S, "complete_sites": cs,
            "tajima_d": round(D, 3) if D == D else "",
            "note": "tajima_d and pi_per_site_complete_sites share the complete-site set; "
                    "pi_per_site uses pairwise deletion over more sites"}


def windowed(aln: dict, ids: list | None, window: int = 300, step: int = 150) -> list:
    ids = ids or list(aln)
    L = check_aligned(aln)
    rows = []
    for s in range(0, max(1, L - window + 1), step):
        pi, used = pi_per_site(aln, ids, s, s + window)
        rows.append({"start": s + 1, "end": min(s + window, L), "pi_per_site": round(pi, 6) if pi == pi else "",
                     "sites_compared": used})
    return rows


def regions(aln: dict, ids: list | None, regs: list) -> list:
    """regs: [(name, start1, end1)] 1-based inclusive (e.g. GPC, NP coordinates)."""
    ids = ids or list(aln)
    out = []
    for name, a, b in regs:
        pi, used = pi_per_site(aln, ids, a - 1, b)
        out.append({"region": name, "start": a, "end": b, "pi_per_site": round(pi, 6) if pi == pi else "",
                    "sites_compared": used})
    return out


def between_within(aln: dict, groups: dict, max_per_group: int = 0, seed: int = 1) -> list:
    """Mean pairwise distance within vs between groups (id -> label).

    All members are used by default. When `max_per_group` caps the work, members are sampled
    at random with a fixed seed and the row says so - taking "the first 40 in file order"
    made the result depend on how the FASTA happened to be written."""
    import random
    check_aligned(aln)
    if not max_per_group:
        try:
            from .distances import group_means     # vectorised: every pair, no subsampling
            return group_means(aln, groups)
        except ImportError:
            pass
    labs = sorted(set(groups.values()))
    ids_by = {}
    sampled = False
    for l in labs:
        members = [i for i in aln if groups.get(i) == l]
        if max_per_group and len(members) > max_per_group:
            members = random.Random(seed).sample(sorted(members), max_per_group)
            sampled = True
        ids_by[l] = members
    rows = []
    for a in labs:
        for b in labs:
            if b < a:
                continue
            tot = cnt = 0
            for x in ids_by[a]:
                for y in ids_by[b]:
                    if x >= y and a == b:
                        continue
                    d = c = 0
                    for p, q in zip(aln[x], aln[y]):
                        if p in BASES and q in BASES:
                            c += 1
                            d += p != q
                    if c:
                        tot += d / c
                        cnt += 1
            rows.append({"group_a": a, "group_b": b, "mean_pdist": round(tot / cnt, 5) if cnt else "",
                         "pairs": cnt, "n_a": len(ids_by[a]), "n_b": len(ids_by[b]),
                         "subsampled": int(sampled),
                         "type": "within" if a == b else "between"})
    return rows
