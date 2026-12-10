"""Cluster rule-in and rule-out: are two cases close enough, for the time between them, to be one chain, and is "close" even informative here?

A fixed SNP threshold answers neither half. Two samples taken a year apart that differ by 6 changes may be a perfect chain; two taken a day
apart that differ by 6 are not. And in a low-diversity outbreak, or for a slow-evolving agent, "differs by 2" is true of most pairs, so closeness
proves nothing. This module tests each pair against the clock it was told, and reports how common that closeness is among all pairs.

For a pair with `L` compared sites and `dt` days between samples, the changes along the path joining them are modelled as Poisson with mean
`rate * L * (dt + slack) / 365.25`. `slack` is the extra path length from the common ancestor sitting before the earlier sample (within-host
time, transmission bottleneck); it is the USER'S setting and is not known here.

  ruled_out                 more differences than the linked model makes plausible (upper Poisson tail < alpha)
  supported                 compatible with one chain AND this close is rare among all pairs (at most `informative` of pairs are as close)
  compatible_uninformative  compatible, but so many pairs are this close that closeness cannot tell a chain from the background
  closer_than_clock         fewer differences than the clock predicts (lower tail < alpha): a shared long-lived source, a rate set too high,
                            a duplicate or a contamination; it is NOT ruled out, it is flagged

What this does not do. It does not know the rate: with `rate` wrong every verdict moves. "supported" is not "proven": it means the genomes do
not exclude a chain and are unusually close; only contact data prove a link. Pairs are tested one by one and not corrected for how many are
tested, so a handful of `supported` pairs in a large set will include chance matches. Not validated on real outbreaks.
"""
from __future__ import annotations

import math

import numpy as np

from . import distances
from .core.dates import iso_date

CAVEATS = [
    "The substitution rate and the slack are settings, not findings: change them and the verdicts change.",
    "'supported' means not excluded and unusually close among the pairs given; it is not proof of a direct link.",
    "Pairs are not corrected for multiple testing; with many pairs a few 'supported' ones will be chance.",
    "Only A/C/G/T sites called in both genomes are compared; a poor genome shortens `compared` and lowers its expected count.",
]


def _pmf_cdf(k: int, lam: float) -> float:
    """P(X <= k) for X ~ Poisson(lam), by stable log-space summation."""
    if k < 0:
        return 0.0
    if lam <= 0:
        return 1.0
    logs = [-lam + i * math.log(lam) - math.lgamma(i + 1) for i in range(k + 1)]
    m = max(logs)
    return min(1.0, math.exp(m) * sum(math.exp(x - m) for x in logs))


def poisson_lower(d: int, lam: float) -> float:
    return _pmf_cdf(d, lam)


def poisson_upper(d: int, lam: float) -> float:
    """P(X >= d)."""
    return 1.0 if d <= 0 else max(0.0, 1.0 - _pmf_cdf(d - 1, lam))


def assess(aln: dict, dates: dict, rate: float, slack_days: float = 30.0, alpha: float = 0.01, informative: float = 0.05,
           min_compared: int = 1) -> dict:
    """{'status','pairs','summary','caveats'}. `dates` maps sample id -> ISO date text; samples without a readable date are listed and skipped.
    `rate` is substitutions per site per year."""
    if rate <= 0:
        return {"status": "the substitution rate must be positive (substitutions per site per year)"}
    if slack_days < 0 or not 0 < alpha < 1 or not 0 < informative < 1:
        return {"status": "slack must be >= 0 and alpha, informative must be in (0, 1)"}
    when = {i: iso_date(dates.get(i)) for i in aln}
    ids = [i for i in aln if when[i] is not None]
    skipped = sorted(i for i in aln if when[i] is None)
    if len(ids) < 3:
        return {"status": f"{len(ids)} sample(s) have a collection date: at least 3 are needed", "skipped_no_date": skipped}
    ids, diff, compared = distances.matrices(aln, ids)
    n = len(ids)
    iu = np.triu_indices(n, 1)
    ok = compared[iu] >= min_compared
    all_d = np.sort(diff[iu][ok])
    if all_d.size == 0:
        return {"status": "no pair has enough comparable sites", "skipped_no_date": skipped}
    rows, counts = [], {"ruled_out": 0, "supported": 0, "compatible_uninformative": 0, "closer_than_clock": 0}
    for a, b in zip(*iu):
        L = int(compared[a, b])
        if L < min_compared:
            continue
        d = int(diff[a, b])
        dt_days = abs((when[ids[a]] - when[ids[b]]).days)
        lam = rate * L * (dt_days + slack_days) / 365.25
        p_far, p_near = poisson_upper(d, lam), poisson_lower(d, lam)
        as_close = float(np.searchsorted(all_d, d, side="right")) / all_d.size
        if p_far < alpha:
            v = "ruled_out"
        elif p_near < alpha:
            v = "closer_than_clock"
        elif as_close <= informative:
            v = "supported"
        else:
            v = "compatible_uninformative"
        counts[v] += 1
        if v != "ruled_out":
            rows.append({"a": ids[a], "b": ids[b], "snps": d, "compared": L, "days_apart": dt_days, "expected_snps": round(lam, 3),
                         "p_more_different": round(p_far, 5), "p_more_similar": round(p_near, 5),
                         "share_of_pairs_this_close": round(as_close, 4), "verdict": v})
    rows.sort(key=lambda r: (r["verdict"] != "supported", r["p_more_different"] * -1, r["snps"]))
    tot = sum(counts.values())
    return {"status": "ok", "pairs": rows,
            "summary": {"samples": n, "pairs_tested": tot, **counts, "rate_per_site_per_year": rate, "slack_days": slack_days,
                        "alpha": alpha, "informative_share": informative,
                        "median_pair_snps": float(np.median(all_d)), "skipped_no_date": len(skipped)},
            "skipped_no_date": skipped, "caveats": CAVEATS}


def sentences(res: dict) -> list:
    if res.get("status") != "ok":
        return [res.get("status", "no result")]
    s = res["summary"]
    out = [f"{s['pairs_tested']} pairs from {s['samples']} samples were tested against a clock of {s['rate_per_site_per_year']:g} per site per year "
           f"with {s['slack_days']:g} days of slack."]
    out.append(f"{s['ruled_out']} pairs are ruled out as one chain; {s['supported']} are supported (compatible and unusually close); "
               f"{s['compatible_uninformative']} are compatible but too common a closeness to inform.")
    if s["closer_than_clock"]:
        out.append(f"{s['closer_than_clock']} pairs are closer than the clock predicts: check for duplicates, contamination or a shared long-lived source.")
    if s["supported"] == 0 and s["compatible_uninformative"]:
        out.append("No pair stands out: this set has little diversity, so genetic closeness alone cannot tell chains from background here.")
    return out
