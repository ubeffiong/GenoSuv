"""Conservation scan and candidate assay-target windows (RT-qPCR / RT-LAMP design support).

Output is a ranked list of CANDIDATE regions for wet-lab design and validation. Nothing here
replaces primer design software (Primer3, PrimerExplorer) or experimental validation."""
from __future__ import annotations

import math
from collections import Counter

from . import assays as _assays


def column_stats(aln: dict) -> list:
    ids = list(aln)
    L = len(aln[ids[0]])
    out = []
    for j in range(L):
        c = Counter(aln[i][j] for i in ids if aln[i][j] in "ACGT")
        n = sum(c.values())
        if n == 0:
            out.append({"pos": j + 1, "n": 0, "major": "N", "major_freq": 0.0, "entropy": 0.0})
            continue
        base, cnt = c.most_common(1)[0]
        ent = -sum((v / n) * math.log2(v / n) for v in c.values())
        out.append({"pos": j + 1, "n": n, "major": base, "major_freq": cnt / n, "entropy": ent})
    return out


def _homopolymer(s: str) -> int:
    best = run = 1
    for a, b in zip(s, s[1:]):
        run = run + 1 if a == b else 1
        best = max(best, run)
    return best


def tm_basic(s: str) -> float:
    gc = sum(c in "GC" for c in s)
    return 64.9 + 41 * (gc - 16.4) / len(s)


def candidates(aln: dict, cols: list | None = None, lengths=(20, 22, 25), min_col_cons=0.98, gc=(0.40, 0.60),
               tm=(54.0, 68.0), max_homopolymer=4, top=20, min_depth_frac=0.8) -> list:
    cols = cols or column_stats(aln)
    n_ids = len(aln)
    L = len(cols)
    rows = []
    for ln in lengths:
        for s in range(0, L - ln + 1):
            win = cols[s:s + ln]
            if any(c["n"] < min_depth_frac * n_ids or c["major_freq"] < min_col_cons for c in win):
                continue
            seq = "".join(c["major"] for c in win)
            g = sum(b in "GC" for b in seq) / ln
            t = tm_basic(seq)
            if not (gc[0] <= g <= gc[1]) or not (tm[0] <= t <= tm[1]) or _homopolymer(seq) > max_homopolymer:
                continue
            if any(c["major_freq"] < 1.0 for c in win[-5:]):         # 3' end must be invariant
                continue
            mean_c = sum(c["major_freq"] for c in win) / ln
            rows.append({"start": s + 1, "end": s + ln, "length": ln, "sequence": seq, "gc": round(g, 3),
                         "tm_basic": round(t, 1), "mean_conservation": round(mean_c, 4),
                         "min_conservation": round(min(c["major_freq"] for c in win), 4)})
    rows.sort(key=lambda r: (-r["min_conservation"], -r["mean_conservation"], r["start"]))
    picked = []
    for r in rows:
        if all(r["end"] < p["start"] - 5 or r["start"] > p["end"] + 5 for p in picked):
            picked.append(r)
        if len(picked) >= top:
            break
    return picked


def annotate_coverage(rows: list, aln: dict) -> list:
    """Fraction of genomes matching each candidate exactly / with <=1 mismatch (N counted as unknown)."""
    for r in rows:
        ex = one = used = 0
        for s in aln.values():
            w = s[r["start"] - 1:r["end"]]
            if "N" in w:
                continue
            used += 1
            mm = sum(1 for a, b in zip(w, r["sequence"]) if a != b)
            ex += mm == 0
            one += mm <= 1
        r["genomes_scored"] = used
        r["frac_exact"] = round(ex / used, 4) if used else ""
        r["frac_le1_mismatch"] = round(one / used, 4) if used else ""
    return rows


def specificity(rows: list, offtargets: dict, min_safe_mismatches=4) -> list:
    """Closest off-target hit (any strand) in the supplied non-target genomes (e.g. YFV, DENV, malaria)."""
    for r in rows:
        best = None
        for name, seq in offtargets.items():
            res = _assays.score_oligo("P", r["sequence"], seq)
            if res["status"] == "ok" and (best is None or res["mismatches"] < best[0]):
                best = (res["mismatches"], name)
        r["closest_offtarget"] = best[1] if best else ""
        r["offtarget_min_mismatches"] = best[0] if best else ""
        r["specificity_flag"] = "OK" if (best is None or best[0] >= min_safe_mismatches) else "CROSS_REACTIVITY_RISK"
    return rows
