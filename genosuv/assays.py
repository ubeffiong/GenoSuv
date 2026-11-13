"""In-silico primer/probe evaluation against consensus genomes.

The assay table is user-supplied (see data/assays_template.tsv). GenoSuv does NOT ship
published primer sequences from memory: add and verify them against the source papers /
kit inserts before drawing conclusions.
"""
from __future__ import annotations

import csv

from .seqio import IUPAC, base_match, revcomp

# --- Scoring constants -------------------------------------------------------------------
# These are operational defaults, NOT validated thresholds. They are hypothesis-generating
# screens; no wet-lab calibration for this panel exists in this repository. Override them per
# analysis and state the value used in any report. (The previously cited "Liberia study"
# attribution was unsourced and has been removed rather than left as a false citation.)
THREE_PRIME_WINDOW = 5       # last N nt of a primer treated as "3' critical"
THREE_PRIME_WEIGHT = 3.0     # weight of a 3' mismatch relative to an internal one
FAIL_MISMATCH_THRESHOLD = 4  # unvalidated default: >= this many mismatches in one oligo -> HIGH risk
MAX_N_FRACTION = 0.2         # more N than this in the best window -> the site is not callable
ANY_N_IS_UNCERTAIN = True    # any N under the oligo makes the call UNCERTAIN, never "clean"
SITE_NOT_LOCATED_MM_FRACTION = 0.35  # best placement worse than this -> binding site absent/unalignable


def load_assays(path) -> list:
    rows = []
    with open(path, newline="") as fh:
        lines = [l for l in fh if l.strip() and not l.lstrip().startswith("#")]
    for r in csv.DictReader(lines, delimiter="\t"):
        r = {k.strip(): (v or "").strip() for k, v in r.items()}
        r["sequence"] = r["sequence"].upper().replace("U", "T").replace(" ", "")
        r["role"] = r["role"].upper()
        rows.append(r)
    return rows


def _scan(oligo: str, target: str, three_prime_end_is_right: bool):
    """Best ungapped placement of oligo on target.

    Returns dict(mismatches, weighted, positions, start, n_unknown) or None.
    'three_prime_end_is_right': True when oligo 3' end is at the right of the target window."""
    L = len(oligo)
    best = None
    allowed = [IUPAC.get(o, "") for o in oligo]
    cost = [THREE_PRIME_WEIGHT if ((L - 1 - i) if three_prime_end_is_right else i) < THREE_PRIME_WINDOW else 1.0
            for i in range(L)]
    for s in range(0, len(target) - L + 1):
        win = target[s:s + L]
        n_unk = sum(1 for c in win if c not in "ACGTRYSWKMBDHV")   # N, '-', anything uncallable
        if n_unk / L > MAX_N_FRACTION:
            continue
        mm, w, pos, n3 = 0, 0.0, [], 0
        cutoff = best["weighted"] if best else float("inf")
        for i in range(L):
            t = win[i]
            if t in allowed[i]:                    # fast path: unambiguous base inside the oligo's set
                continue
            if t not in "ACGTRYSWKMBDHV":          # N / gap: unknown, never scored as a match
                if cost[i] > 1:
                    n3 += 1
                continue
            if not base_match(oligo[i], t):
                mm += 1
                w += cost[i]
                pos.append(f"{i + 1}{'*' if cost[i] > 1 else ''}")
                if w > cutoff:
                    break
        if w > cutoff:
            continue
        cand = {"mismatches": mm, "weighted": w, "positions": ",".join(pos), "start": s + 1,
                "n_unknown": n_unk, "n_unknown_3prime": n3}
        # prefer fewer unknowns when the mismatch score ties, so a called window wins over an N-rich one
        key = (cand["weighted"], cand["mismatches"], cand["n_unknown"])
        if best is None or key < (best["weighted"], best["mismatches"], best["n_unknown"]):
            best = cand
    return best


VALID_ROLES = ("F", "R", "P")


def score_oligo(role: str, seq: str, genome: str) -> dict:
    """Score one oligo on the genome. F: sense primer. R: antisense primer (5'->3' as ordered).
    P: probe; both strands tried, best kept.

    status is one of:
      ok           - placed, fully called, mismatches are real
      uncertain    - placed but N/uncallable bases lie under the oligo: the mismatch count is a
                     lower bound and must not be reported as 'clean'
      site_not_located - the best placement is worse than SITE_NOT_LOCATED_MM_FRACTION, so the binding
                     site is absent, truncated, or too divergent to locate with confidence. This is
                     NOT evidence that the assay matches, and NOT proof that the site is gone.
      uncallable   - no window with enough called bases (genome too N-rich or too short)
      bad_role     - the assay table gave a role other than F/R/P; nothing is scored
    """
    role = (role or "").strip().upper()
    if role not in VALID_ROLES:
        return {"mismatches": "", "weighted": "", "positions": "", "start": "", "strand": "",
                "n_unknown": "", "status": "bad_role"}
    if not seq or any(c not in IUPAC for c in seq):
        return {"mismatches": "", "weighted": "", "positions": "", "start": "", "strand": "",
                "n_unknown": "", "status": "bad_oligo"}
    if role == "F":
        best = _scan(seq, genome, True)
        strand = "+"
    elif role == "R":
        best = _scan(revcomp(seq), genome, False)
        strand = "-"
    else:
        a, b = _scan(seq, genome, True), _scan(revcomp(seq), genome, False)
        cands = [(x, s) for x, s in ((a, "+"), (b, "-")) if x]
        best, strand = min(cands, key=lambda t: (t[0]["weighted"], t[0]["mismatches"])) if cands else (None, "")
    if best is None:
        return {"mismatches": "", "weighted": "", "positions": "", "start": "", "strand": strand,
                "n_unknown": "", "status": "uncallable"}
    best = dict(best)
    best["strand"] = strand
    if best["mismatches"] > max(1, int(round(SITE_NOT_LOCATED_MM_FRACTION * len(seq)))):
        best["status"] = "site_not_located"
    elif ANY_N_IS_UNCERTAIN and best.get("n_unknown"):
        best["status"] = "uncertain"
    else:
        best["status"] = "ok"
    return best


def evaluate(genomes: dict, assays: list) -> list:
    """Per genome x oligo rows. The assay table's 'segment' column names the target segment of the active pathogen
    (S or L for Lassa virus, G for a single-segment virus, HA for influenza) or '*' for any; it is matched against the
    segment of the genome, taken from the id suffix (`|S`) or, failing that, from the length (genomes.detect_segment)."""
    from . import genomes as _g
    out = []
    for gid, seq in genomes.items():
        seg = _g.detect_segment(gid, seq)
        for a in assays:
            if a.get("segment", "*") not in ("*", "", seg):
                continue
            r = score_oligo(a["role"], a["sequence"], seq)
            out.append({"genome": gid, "segment": seg, "assay": a["assay"], "oligo": a["oligo"], "role": a["role"],
                        **r})
    return out


def assay_summary(rows: list) -> list:
    """Per genome x assay: total/weighted mismatches and a risk call.

    Risk levels:
      UNCALLABLE  - no oligo in the assay could be placed
      SITE_NOT_LOCATED - at least one oligo could not be placed on this genome at all
      HIGH        - a 3' mismatch, or an oligo at/over FAIL_MISMATCH_THRESHOLD mismatches
      UNCERTAIN   - some oligo could not be fully called (N under the oligo, or not placed):
                    the assay may be fine or may fail; the data cannot say
      LOW-MODERATE- all oligos called, some mismatches
      NONE        - all oligos called with zero mismatches
    'NONE' is only ever reported when every oligo of the assay was fully called."""
    agg: dict = {}
    for r in rows:
        key = (r["genome"], r["assay"])
        a = agg.setdefault(key, {"genome": r["genome"], "assay": r["assay"],
                                 "segment": r.get("segment", ""), "mismatches": 0, "weighted": 0.0,
                                 "three_prime_mm": 0, "max_oligo_mm": 0, "uncallable": 0,
                                 "uncertain": 0, "site_not_located": 0, "bad_rows": 0,
                                 "n_unknown_total": 0, "oligos": 0})
        a["oligos"] += 1
        st = r.get("status")
        if st == "site_not_located":
            a["site_not_located"] += 1
            continue
        if st in ("uncallable", "bad_role", "bad_oligo"):
            a["uncallable" if st == "uncallable" else "bad_rows"] += 1
            continue
        if st == "uncertain":
            a["uncertain"] += 1
        a["n_unknown_total"] += int(r.get("n_unknown") or 0)
        a["mismatches"] += r["mismatches"]
        a["weighted"] += r["weighted"]
        a["max_oligo_mm"] = max(a["max_oligo_mm"], r["mismatches"])
        a["three_prime_mm"] += r["positions"].count("*")
    for a in agg.values():
        not_called = a["uncallable"] + a["bad_rows"]
        if not_called == a["oligos"]:
            a["risk"] = "UNCALLABLE"
        elif a["site_not_located"]:
            a["risk"] = "SITE_NOT_LOCATED"
        elif a["three_prime_mm"] > 0 or a["max_oligo_mm"] >= FAIL_MISMATCH_THRESHOLD:
            a["risk"] = "HIGH"
        elif a["uncertain"] or not_called:
            a["risk"] = "UNCERTAIN"
        elif a["mismatches"] > 0:
            a["risk"] = "LOW-MODERATE"
        else:
            a["risk"] = "NONE"
        a["evidence"] = (f"{a['oligos'] - not_called - a['site_not_located']}/{a['oligos']} oligos called"
                         + (f"; {a['uncertain']} with N under the oligo" if a["uncertain"] else "")
                         + (f"; {a['site_not_located']} site not located" if a["site_not_located"] else ""))
    return list(agg.values())
