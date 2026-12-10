"""Where should the next sequencing capacity go, and how complete is what has been sequenced?

Two questions, kept separate because they use different data.

**plan(): adaptive allocation.** Given reported cases and sequenced counts per place (or any stratum), spread a fixed number of genomes so that
(a) a representative baseline share follows reported cases, and (b) the rest chases three signals: places that are under-covered, places whose
cases are growing, and places where genomes recently looked unlike the rest. Capacity goes to the highest need first by water-filling, never above
the cases that exist and not below `min_blind` for a place with cases and no genomes (a blind spot is the cheapest thing to fix).
The baseline share is deliberate: sequencing only where things look unusual makes everything look unusual, so prevalence and growth estimated from
the targeted share are biased; the representative share keeps an unbiased core.

**completeness(): how much of the circulating diversity has been seen.** Chao1 (bias-corrected) estimates how many lineages or clusters exist
including the unseen ones, and Good-Turing coverage estimates what share of cases belongs to a lineage already seen. Singletons drive both: many
lineages seen once means many more are unseen.

What this does not do. The weights (`growth_power`, `novel_weight`) are settings, not fitted; there is no evidence yet that any setting finds new
variants sooner than proportional sampling. The plan is a recommendation for a person to read, not a schedule. Chao1 is a lower bound on richness and
assumes lineages are sampled independently, which a cluster-driven outbreak violates. Not validated on real surveillance data.
"""
from __future__ import annotations

import math
from collections import Counter

import numpy as np

from .stats import wilson

CAVEATS = [
    "Weights are settings, not fitted; nothing here shows the plan finds variants sooner than proportional sampling.",
    "Targeted samples are not representative: estimate prevalence and growth from the baseline share only.",
    "Cases and sequenced counts must cover the same period and the same strata.",
]


def _num(v, default=0.0):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return default


def plan(rows: list, capacity: int, random_share: float = 0.5, growth_power: float = 1.0, novel_weight: float = 1.0,
         min_blind: int = 1) -> dict:
    """`rows`: dicts with stratum, cases, sequenced; optional cases_prior (the period before) and novel_share (0-1, share of its recent genomes
    that were new or divergent). Returns {'status', 'rows', 'summary', 'caveats'}; each row carries `allocate` and the reason."""
    if capacity <= 0 or not 0 <= random_share <= 1 or growth_power < 0 or novel_weight < 0 or min_blind < 0:
        return {"status": "capacity must be positive; random_share in [0, 1]; the other settings >= 0"}
    S = []
    for r in rows:
        name = str(r.get("stratum", "")).strip()
        if not name:
            continue
        cases, seq = max(_num(r.get("cases")), 0.0), max(_num(r.get("sequenced")), 0.0)
        prior = r.get("cases_prior")
        growth = 1.0 if prior in (None, "") else min(max((cases + 0.5) / (_num(prior) + 0.5), 0.5), 4.0)
        novel = min(max(_num(r.get("novel_share")), 0.0), 1.0)
        S.append({"stratum": name, "cases": cases, "sequenced": seq, "growth": growth, "novel": novel})
    if len(S) < 2:
        return {"status": "at least 2 strata are needed to allocate between"}
    room = np.array([max(s["cases"] - s["sequenced"], 0.0) for s in S])
    total_room = float(room.sum())
    if total_room <= 0:
        return {"status": "every case in every stratum is already sequenced: there is nothing to allocate"}
    capacity = int(min(capacity, math.floor(total_room)))
    alloc = np.zeros(len(S))
    cases = np.array([s["cases"] for s in S])
    seq = np.array([s["sequenced"] for s in S])
    base_n = capacity * random_share
    adapt_n = capacity - base_n

    def fill(weights, n, taken):
        """Raise every stratum toward (level * weight) total genomes, but never above its room, until n genomes are placed."""
        cap = np.maximum(room - taken, 0.0)
        w = np.asarray(weights, float)
        if n <= 0 or w.sum() <= 0 or cap.sum() <= 0:
            return np.zeros(len(S))
        lo, hi = 0.0, float((seq + cap).max() / max(w[w > 0].min(), 1e-9)) + 1.0
        for _ in range(80):
            mid = (lo + hi) / 2
            got = np.clip(mid * w - seq - taken, 0.0, cap).sum()
            lo, hi = (mid, hi) if got < n else (lo, mid)
        return np.clip(hi * w - seq - taken, 0.0, cap)

    blind = [i for i, s in enumerate(S) if s["cases"] > 0 and s["sequenced"] == 0]
    for i in blind:
        alloc[i] = min(min_blind, room[i])
    take = alloc.copy()
    base = fill(cases, max(base_n - alloc.sum(), 0.0), alloc)
    alloc += base
    adapt_w = np.array([s["cases"] * (s["growth"] ** growth_power) * (1.0 + novel_weight * s["novel"]) for s in S])
    alloc += fill(adapt_w, adapt_n, alloc)
    whole = np.floor(alloc).astype(int)
    left = int(round(alloc.sum())) - int(whole.sum())
    order = np.argsort(-(alloc - whole))
    for i in order:
        if left <= 0:
            break
        if whole[i] < room[i]:
            whole[i] += 1
            left -= 1
    out = []
    for i, s in enumerate(S):
        reasons = []
        if i in blind:
            reasons.append("blind spot: cases and no genomes")
        elif s["cases"] and s["sequenced"] / s["cases"] < 0.5 * (seq.sum() / max(cases.sum(), 1)):
            reasons.append("under-covered")
        if s["growth"] >= 1.5:
            reasons.append("growing")
        if s["novel"] >= 0.2:
            reasons.append("recent genomes diverged")
        cov0 = s["sequenced"] / s["cases"] if s["cases"] else ""
        cov1 = (s["sequenced"] + whole[i]) / s["cases"] if s["cases"] else ""
        out.append({"stratum": s["stratum"], "cases": s["cases"], "sequenced": s["sequenced"],
                    "coverage_now": round(cov0, 4) if cov0 != "" else "", "growth_ratio": round(s["growth"], 3),
                    "novel_share": round(s["novel"], 3), "allocate": int(whole[i]),
                    "coverage_after": round(cov1, 4) if cov1 != "" else "", "reason": "; ".join(reasons) or "proportional share"})
    out.sort(key=lambda r: -r["allocate"])
    return {"status": "ok", "rows": out,
            "summary": {"capacity": int(whole.sum()), "strata": len(S), "blind_spots": len(blind),
                        "random_share": random_share, "growth_power": growth_power, "novel_weight": novel_weight},
            "caveats": CAVEATS}


def completeness(labels: list, reported_cases: int | None = None, z: float = 1.96) -> dict:
    """Chao1 richness and Good-Turing coverage of a list of lineage or cluster labels; with `reported_cases`, the sequenced share and its Wilson
    interval. Empty labels are dropped."""
    labels = [str(x).strip() for x in labels if str(x).strip() and str(x).strip().lower() not in ("na", "unknown", "none")]
    n = len(labels)
    if n < 5:
        return {"status": f"{n} labelled sample(s): at least 5 are needed"}
    c = Counter(labels)
    s_obs, f1, f2 = len(c), sum(1 for v in c.values() if v == 1), sum(1 for v in c.values() if v == 2)
    chao = s_obs + (n - 1) / n * (f1 * (f1 - 1) / (2 * (f2 + 1)))                         # bias-corrected form, defined when f2 = 0
    unseen = max(chao - s_obs, 0.0)
    var = (f1 * (f1 - 1)) / (2 * (f2 + 1)) + (f1 * (2 * f1 - 1) ** 2) / (4 * (f2 + 1) ** 2) + (f1 ** 2 * f2 * (f1 - 1) ** 2) / (4 * (f2 + 1) ** 4)
    if unseen > 0 and var > 0:
        t = math.exp(z * math.sqrt(math.log(1 + var / unseen ** 2)))
        lo, hi = s_obs + unseen / t, s_obs + unseen * t
    else:
        lo = hi = float(s_obs)
    coverage = 1.0 - (f1 / n) * ((n - 1) * f1 / ((n - 1) * f1 + 2 * f2) if (n - 1) * f1 + 2 * f2 > 0 else 1.0)
    res = {"status": "ok", "samples": n, "observed": s_obs, "singletons": f1, "doubletons": f2, "chao1": round(chao, 2),
           "chao1_lo": round(lo, 2), "chao1_hi": round(hi, 2), "unseen_estimate": round(unseen, 2), "coverage": round(coverage, 4),
           "reading": (f"{s_obs} labels seen; about {unseen:.1f} more (at least) are expected unseen; an estimated {coverage * 100:.0f}% of cases "
                       f"belong to a label already seen" + ("; many labels were seen once, so sampling is far from saturated" if f1 > 0.5 * s_obs else ""))}
    if reported_cases:
        lo_w, hi_w = wilson(min(n, reported_cases), reported_cases, z)
        res.update({"reported_cases": int(reported_cases), "sequenced_share": round(min(n, reported_cases) / reported_cases, 4),
                    "sequenced_share_lo": round(lo_w, 4), "sequenced_share_hi": round(hi_w, 4)})
    res["caveats"] = ["Chao1 is a lower bound and assumes labels are sampled independently; outbreak clusters break that.",
                      "Coverage here is about labels, not about how many infections went unreported."]
    return res
