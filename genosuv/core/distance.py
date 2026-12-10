"""Pairwise differences between two aligned sequences, over positions where both are unambiguous A, C, G or T."""


def snp_distance(a: str, b: str) -> tuple:
    """Pairwise differences over positions where both are unambiguous ACGT. Returns (snps, compared)."""
    d = c = 0
    for x, y in zip(a, b):
        if x in "ACGT" and y in "ACGT":
            c += 1
            if x != y:
                d += 1
    return d, c


def pdist_pair(a: str, b: str, empty: float = 1.0) -> float:
    """snps / compared, or `empty` when no position could be compared."""
    d, c = snp_distance(a, b)
    return d / c if c else empty
