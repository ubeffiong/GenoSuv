"""One NumPy-backed pairwise-distance implementation for the whole toolkit.

Before this module, four places computed the same matrices in pure Python (`genomes.snp_distance`,
`evolution.jc_matrix`/`_pdist`, `diversity.between_within`, `auspice`), each O(n^2 L) in
interpreted loops: about 35 s per matrix at 190 sequences and minutes at panel scale, recomputed
several times per run. NumPy is already a hard dependency (the demultiplexer needs it), so the
same work is done once, vectorised, with identical semantics:

  * only unambiguous A/C/G/T positions where BOTH sequences are called are compared
    (pairwise deletion), and the number of compared sites is returned alongside;
  * pairs with too little overlap are reported, never silently treated as identical.
"""
from __future__ import annotations

import numpy as np

BASES = "ACGT"
_CODE = np.zeros(256, dtype=np.int8)
for _i, _b in enumerate(BASES):
    _CODE[ord(_b)] = _i + 1
    _CODE[ord(_b.lower())] = _i + 1


def encode(seqs) -> np.ndarray:
    """Sequences -> int8 matrix (0 = not callable, 1-4 = A/C/G/T). Requires equal lengths."""
    seqs = list(seqs)
    if not seqs:
        return np.zeros((0, 0), dtype=np.int8)
    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise ValueError(f"sequences are not aligned: {len(lengths)} different lengths "
                         f"({min(lengths)}-{max(lengths)} nt)")
    raw = np.frombuffer("".join(seqs).encode("ascii", "replace"), dtype=np.uint8)
    return _CODE[raw].reshape(len(seqs), lengths.pop())


def matrices(aln: dict, ids: list | None = None):
    """(ids, differences, compared) as integer matrices.

    differences[i, j] = mismatching positions where both sequences are called
    compared[i, j]    = positions where both are called
    """
    ids = list(ids if ids is not None else aln)
    M = encode(aln[i] for i in ids)
    called = M > 0
    compared = called.astype(np.int32) @ called.astype(np.int32).T
    n = len(ids)
    diff = np.zeros((n, n), dtype=np.int32)
    for b in range(1, 5):                      # same base on both sides, counted per base
        eq = (M == b).astype(np.int32)
        diff += eq @ eq.T
    same = diff
    diff = compared - same                     # compared minus matches = mismatches
    return ids, diff, compared


def pdist(aln: dict, ids: list | None = None, min_compared: int = 1):
    """(ids, p-distance matrix, compared matrix). Pairs below min_compared are NaN."""
    ids, diff, compared = matrices(aln, ids)
    with np.errstate(invalid="ignore", divide="ignore"):
        D = np.where(compared >= max(1, min_compared), diff / np.maximum(compared, 1), np.nan)
    np.fill_diagonal(D, 0.0)
    return ids, D, compared


def jc69(aln: dict, ids: list | None = None, min_compared: int = 1):
    """(ids, Jukes-Cantor corrected distance matrix). Saturated pairs become NaN."""
    ids, D, compared = pdist(aln, ids, min_compared)
    with np.errstate(invalid="ignore", divide="ignore"):
        J = -0.75 * np.log(np.maximum(1 - (4.0 / 3.0) * D, 1e-12))
    J = np.where(D >= 0.75, np.nan, J)
    np.fill_diagonal(J, 0.0)
    return ids, J


def snp_pairs(aln: dict, ids: list | None = None, min_overlap_fraction: float = 0.0) -> list:
    """Long-form pairwise SNP distances, as `genomes.distance_matrix` returns them."""
    ids, diff, compared = matrices(aln, ids)
    aln_len = len(next(iter(aln.values()))) if aln else 0
    need = int(min_overlap_fraction * aln_len)
    rows = []
    for a in range(len(ids)):
        for b in range(a + 1, len(ids)):
            c = int(compared[a, b])
            d = int(diff[a, b])
            rows.append({"a": ids[a], "b": ids[b], "snps": d, "compared": c,
                         "alignment_length": aln_len,
                         "overlap_fraction": round(c / aln_len, 4) if aln_len else "",
                         "usable": int(c >= need and c > 0),
                         "pdist": round(d / c, 6) if c else ""})
    return rows


def group_means(aln: dict, groups: dict, ids: list | None = None) -> list:
    """Mean within- and between-group p-distance over every pair (no subsampling)."""
    ids = [i for i in (ids if ids is not None else aln) if i in groups]
    ids, D, compared = pdist(aln, ids)
    labels = [groups[i] for i in ids]
    uniq = sorted(set(labels))
    idx = {l: np.array([k for k, x in enumerate(labels) if x == l], dtype=int) for l in uniq}
    rows = []
    for a in uniq:
        for b in uniq:
            if b < a:
                continue
            sub = D[np.ix_(idx[a], idx[b])]
            if a == b:
                iu = np.triu_indices(len(idx[a]), k=1)
                vals = sub[iu]
            else:
                vals = sub.ravel()
            vals = vals[~np.isnan(vals)]
            rows.append({"group_a": a, "group_b": b,
                         "mean_pdist": round(float(vals.mean()), 5) if vals.size else "",
                         "pairs": int(vals.size), "n_a": int(len(idx[a])), "n_b": int(len(idx[b])),
                         "subsampled": 0, "type": "within" if a == b else "between"})
    return rows
