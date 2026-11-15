"""Which positions of the reference each genome can actually speak to, and how closely genomes are related.

"A sample has a consensus" is not a fact about a position. This module turns each genome into a per-position
evidence track against the reference, so every later claim ("x% of genomes carry this", "these two differ by
3 SNPs") rests on positions both genomes really covered.

Evidence classes, one per reference position:

    called_ref     the genome calls a base and it matches the reference
    called_alt     the genome calls a base and it differs
    ambiguous      an IUPAC code that is not a single base (two alleles, or a soft call)
    masked         N: covered by the assembly but not called (usually too little depth)
    gap_deletion   an alignment gap inside the part of the genome that aligned: a called deletion
    absent         outside the span that aligned at all: the genome stops here, it does not disagree

`absent` and `masked` are kept apart on purpose: a truncated end is a different problem from an internal
dropout, and treating either as agreement with the reference is how missing data becomes a false result.

    tracks  = classify(reference, {sample: sequence})     # per sample: run-length encoded evidence
    matrix  = site_matrix(tracks, bin_size=50)            # aggregate per bin: no sample identifiers
    summary = summarise(tracks)                           # per sample: span, called, masked, identity
    d       = distance(a, b, min_overlap=1000)            # SNPs over mutually called positions only
"""
from __future__ import annotations

from collections import Counter

CLASSES = ("called_ref", "called_alt", "ambiguous", "masked", "gap_deletion", "absent")
BASES = set("ACGT")
AMBIG = set("RYSWKMBDHVN")
MIN_OVERLAP = 1000
MIN_OVERLAP_SHARE = 0.7


def classify_site(ref_base: str, base: str) -> str:
    """The evidence class for one position. `base` is '' or '-' where the genome has nothing there."""
    b = (base or "").upper()
    r = (ref_base or "").upper()
    if b == "" or b == ".":
        return "absent"
    if b == "-":
        return "gap_deletion"
    if b == "N":
        return "masked"
    if b in AMBIG:
        return "ambiguous"
    if b not in BASES:
        return "masked"
    return "called_ref" if b == r else "called_alt"


def _trim_span(seq: str) -> tuple:
    """First and last position (0-based, inclusive) that the genome actually covers: anything outside is absent."""
    first, last = None, None
    for i, b in enumerate(seq):
        if b and b.upper() not in ("-", ".", ""):
            first = i if first is None else first
            last = i
    return first, last


def runs(classes: list) -> list:
    """Run-length encode a per-position class list: [(start, end, class)] with 1-based inclusive positions."""
    out = []
    if not classes:
        return out
    start, current = 0, classes[0]
    for i, c in enumerate(classes[1:], start=1):
        if c != current:
            out.append((start + 1, i, current))
            start, current = i, c
    out.append((start + 1, len(classes), current))
    return out


def classify(reference: str, sequences: dict) -> dict:
    """{sample: {'runs': [(start, end, class)], 'length': n}} against one reference.

    Sequences must already be on the reference's coordinates (same length, aligned or mapped). A sequence of a
    different length is compared as far as it goes and the remainder is `absent`, never assumed to agree.
    """
    ref = (reference or "").upper()
    out = {}
    for sample, seq in sequences.items():
        s = (seq or "").upper()
        first, last = _trim_span(s)
        classes = []
        for i, r in enumerate(ref):
            b = s[i] if i < len(s) else ""
            if first is None or i < first or i > last:
                classes.append("absent")
                continue
            classes.append(classify_site(r, b))
        out[sample] = {"runs": runs(classes), "length": len(ref)}
    return out


def expand(track: dict) -> list:
    """The per-position class list again, from its run-length encoding."""
    out = []
    for start, end, cls in track.get("runs", []):
        out.extend([cls] * (end - start + 1))
    return out


def summarise(tracks: dict) -> list:
    """Per sample: how much was called, masked, absent, and the identity over the positions it called."""
    rows = []
    for sample, track in sorted(tracks.items()):
        counts = Counter()
        longest_masked = run_len = 0
        for start, end, cls in track["runs"]:
            counts[cls] += end - start + 1
            if cls in ("masked", "absent"):
                run_len += end - start + 1
                longest_masked = max(longest_masked, run_len)
            else:
                run_len = 0
        called = counts["called_ref"] + counts["called_alt"]
        length = track["length"] or 1
        positions = [p for p in (track["runs"][0][0] if track["runs"] else 1,)]
        covered = [(s, e) for s, e, c in track["runs"] if c != "absent"]
        rows.append({"sample": sample, "length": length, "called": called,
                     "called_share": round(called / length, 4),
                     "called_alt": counts["called_alt"], "ambiguous": counts["ambiguous"],
                     "masked": counts["masked"], "absent": counts["absent"], "deletions": counts["gap_deletion"],
                     "identity_to_reference": round(counts["called_ref"] / called, 4) if called else None,
                     "longest_unread_run": longest_masked,
                     "start": covered[0][0] if covered else None, "end": covered[-1][1] if covered else None,
                     "truncated_5prime": (covered[0][0] - 1) if covered else length,
                     "truncated_3prime": (length - covered[-1][1]) if covered else length})
        del positions
    return rows


def site_matrix(tracks: dict, bin_size: int = 50) -> list:
    """Aggregate per bin of reference positions: how many genomes called it, masked it, or were absent.

    No sample identifier appears in the result: this is what the dashboard reads.
    """
    if not tracks:
        return []
    length = max(t["length"] for t in tracks.values())
    bins = []
    per_bin = [Counter() for _ in range((length + bin_size - 1) // bin_size)]
    for track in tracks.values():
        for start, end, cls in track["runs"]:
            for pos in range(start, end + 1):
                per_bin[(pos - 1) // bin_size][cls] += 1
    for i, counts in enumerate(per_bin):
        start = i * bin_size + 1
        end = min(length, (i + 1) * bin_size)
        total = sum(counts.values()) or 1
        called = counts["called_ref"] + counts["called_alt"]
        bins.append({"start": start, "end": end, "positions": end - start + 1,
                     "called": called, "called_alt": counts["called_alt"], "ambiguous": counts["ambiguous"],
                     "masked": counts["masked"], "absent": counts["absent"], "deletions": counts["gap_deletion"],
                     "genomes": round(total / (end - start + 1), 2),
                     "called_share": round(called / total, 4)})
    return bins


def distance(track_a, track_b, seq_a: str, seq_b: str, min_overlap: int = MIN_OVERLAP, min_share: float = MIN_OVERLAP_SHARE) -> dict:
    """Differences between two genomes over the positions BOTH of them called.

    A masked, ambiguous or absent position in either genome is skipped: it is neither a match nor a difference.
    Without enough shared callable positions the pair is reported as insufficient overlap rather than as
    'closely related', which is the mistake this function exists to prevent.
    """
    a, b = expand(track_a), expand(track_b)
    sa, sb = (seq_a or "").upper(), (seq_b or "").upper()
    shared = diffs = 0
    for i, (ca, cb) in enumerate(zip(a, b)):
        if ca not in ("called_ref", "called_alt") or cb not in ("called_ref", "called_alt"):
            continue
        shared += 1
        if i < len(sa) and i < len(sb) and sa[i] != sb[i]:
            diffs += 1
    own_a = sum(1 for c in a if c in ("called_ref", "called_alt"))
    own_b = sum(1 for c in b if c in ("called_ref", "called_alt"))
    smaller = min(own_a, own_b) or 1
    enough = shared >= min_overlap and shared / smaller >= min_share
    return {"shared": shared, "differences": diffs if enough else None,
            "p_distance": round(diffs / shared, 6) if enough and shared else None,
            "enough_overlap": enough,
            "reason": "" if enough else f"only {shared} positions are called in both genomes ({shared / smaller:.0%} of the smaller genome)"}


def pair_matrix(tracks: dict, sequences: dict, min_overlap: int = MIN_OVERLAP, min_share: float = MIN_OVERLAP_SHARE) -> dict:
    """Every pairwise comparison at once: {'names', 'diffs', 'shared', 'ok'} as numpy arrays.

    The panels all need the same comparisons, so they are computed once here rather than once per panel. The
    rule is unchanged: only positions both genomes called are compared, and a pair without enough shared
    callable sequence is marked not comparable instead of being given a distance.
    """
    import numpy as np

    names = sorted(tracks)
    n = len(names)
    length = max((t["length"] for t in tracks.values()), default=0)
    called = np.zeros((n, length), dtype=bool)
    codes = np.zeros((n, length), dtype=np.uint8)
    for i, name in enumerate(names):
        classes = expand(tracks[name])
        seq = (sequences.get(name, "") or "").upper()
        row = np.frombuffer(seq.encode("ascii", "replace")[:length].ljust(length, b"?"), dtype=np.uint8).copy()
        codes[i, :len(row)] = row
        mask = np.array([c in ("called_ref", "called_alt") for c in classes[:length]], dtype=bool)
        called[i, :len(mask)] = mask
    shared = called.astype(np.int32) @ called.astype(np.int32).T
    diffs = np.zeros((n, n), dtype=np.int32)
    for i in range(n):
        both = called[i] & called
        differ = (codes[i] != codes) & both
        diffs[i] = differ.sum(axis=1)
    own = called.sum(axis=1)
    smaller = np.minimum(own[:, None], own[None, :])
    smaller[smaller == 0] = 1
    ok = (shared >= min_overlap) & (shared / smaller >= min_share)
    np.fill_diagonal(ok, False)
    return {"names": names, "diffs": diffs, "shared": shared, "ok": ok}


def neighbours(tracks: dict, sequences: dict, min_overlap: int = MIN_OVERLAP, matrix=None) -> list:
    """Each genome's nearest comparable neighbour. Pairs without enough shared callable positions are reported, not guessed."""
    m = matrix or pair_matrix(tracks, sequences, min_overlap)
    out = []
    for i, name in enumerate(m["names"]):
        ok = m["ok"][i]
        if not ok.any():
            out.append({"sample": name, "nearest_differences": None, "shared_positions": 0, "comparable_genomes": 0})
            continue
        d = m["diffs"][i].copy()
        best = int(d[ok].min())
        j = int(next(idx for idx in range(len(ok)) if ok[idx] and d[idx] == best))
        out.append({"sample": name, "nearest_differences": best, "shared_positions": int(m["shared"][i][j]),
                    "comparable_genomes": int(ok.sum())})
    return out


def clusters(tracks: dict, sequences: dict, threshold: int, linkage: str = "single", min_overlap: int = MIN_OVERLAP, matrix=None) -> list:
    """Group genomes within `threshold` differences. Returns a list of sets.

    Single linkage chains through intermediates; complete linkage needs every pair inside the group to be
    within the threshold. Both are offered because the difference between them is the difference between
    'these could be connected' and 'these are all alike'.
    """
    m = matrix or pair_matrix(tracks, sequences, min_overlap)
    names = m["names"]
    close = {}
    for i, a in enumerate(names):
        for j in range(i + 1, len(names)):
            if m["ok"][i][j]:
                close[(a, names[j])] = int(m["diffs"][i][j])
    groups = [{n} for n in names]
    changed = True
    while changed:
        changed = False
        for i in range(len(groups)):
            for j in range(i + 1, len(groups)):
                ga, gb = groups[i], groups[j]
                links = [close.get((min(x, y), max(x, y))) for x in ga for y in gb]
                links = [v for v in links if v is not None]
                if not links:
                    continue
                ok = (min(links) <= threshold) if linkage == "single" else (len(links) == len(ga) * len(gb) and max(links) <= threshold)
                if ok:
                    groups[i] = ga | gb
                    groups.pop(j)
                    changed = True
                    break
            if changed:
                break
    return groups
