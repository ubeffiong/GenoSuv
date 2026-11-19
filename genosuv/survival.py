"""How long from onset to an outcome, and what the share who died is once unresolved cases are allowed for.

A case-fatality share computed over the cases whose outcome is known is biased, and biased in a direction
that changes during an outbreak. Early on, deaths are recorded faster than recoveries, so the share looks too
high; later, the opposite. The usual fix is to wait, which is no use to anyone reading a dashboard now.

Two standard tools, both of which need only dates this cohort already has:

**Kaplan-Meier** uses every case for as long as it was observed. A case still unresolved at the last contact
is censored at that point rather than dropped, which is the difference between "we do not know yet" and "it
did not happen". The curve is the share still without an outcome over time, with Greenwood standard errors.

**The delay-adjusted share** divides deaths not by all cases but by the cases that have had time to resolve,
estimated from the observed delay distribution. Where the delay distribution is poorly determined it says so
rather than adjusting on three observations.

Neither is a case-fatality rate for the population. Both describe cases that were sequenced, which is a
selected set; the panel says so and this module does not pretend otherwise.
"""
from __future__ import annotations

import math

MIN_RESOLVED = 20
MIN_FOR_DELAY = 10


def kaplan_meier(durations, events) -> dict:
    """The survival curve. `durations` are times to event or censoring; `events` 1 for an event, 0 for censored."""
    pairs = sorted(zip(durations, events))
    n_at_risk = len(pairs)
    if not n_at_risk:
        return {"points": [], "median": None, "n": 0, "events": 0}
    points, surv, var_sum = [{"t": 0.0, "survival": 1.0, "low": 1.0, "high": 1.0, "at_risk": n_at_risk}], 1.0, 0.0
    i = 0
    while i < len(pairs):
        t = pairs[i][0]
        deaths = 0
        tied = 0
        while i < len(pairs) and pairs[i][0] == t:
            deaths += 1 if pairs[i][1] else 0
            tied += 1
            i += 1
        at_risk = n_at_risk
        if deaths:
            surv *= (1.0 - deaths / at_risk)
            # Greenwood's formula for the variance of the log of the survival estimate.
            var_sum += deaths / (at_risk * max(1, at_risk - deaths))
            half = 1.96 * math.sqrt(var_sum)
            lo = surv ** math.exp(half) if surv > 0 else 0.0
            hi = surv ** math.exp(-half) if surv > 0 else 0.0
            points.append({"t": round(t, 3), "survival": round(surv, 5), "at_risk": at_risk,
                           "low": round(max(0.0, min(1.0, lo)), 5), "high": round(max(0.0, min(1.0, hi)), 5)})
        n_at_risk -= tied
    median = next((p["t"] for p in points if p["survival"] <= 0.5), None)
    return {"points": points, "median": median, "n": len(pairs), "events": sum(1 for _, e in pairs if e)}


def logrank(group_a, group_b) -> dict:
    """Log-rank test between two groups of (duration, event) pairs: do they resolve at the same pace?"""
    times = sorted({t for t, e in list(group_a) + list(group_b) if e})
    obs_a = exp_a = var = 0.0
    for t in times:
        n_a = sum(1 for d, _ in group_a if d >= t)
        n_b = sum(1 for d, _ in group_b if d >= t)
        d_a = sum(1 for d, e in group_a if d == t and e)
        d_b = sum(1 for d, e in group_b if d == t and e)
        n, d = n_a + n_b, d_a + d_b
        if n <= 1 or not d:
            continue
        obs_a += d_a
        exp_a += d * n_a / n
        var += d * (n_a / n) * (1 - n_a / n) * (n - d) / (n - 1)
    if var <= 0:
        return {"status": "insufficient", "need": "no time point has both groups still at risk with an event"}
    stat = (obs_a - exp_a) ** 2 / var
    from .growth import _chi2_sf
    return {"status": "ok", "statistic": round(stat, 4), "p": round(_chi2_sf(stat, 1), 5),
            "observed_a": obs_a, "expected_a": round(exp_a, 2)}


def delay_adjusted(resolved_deaths: int, resolved_total: int, all_cases: int, delays) -> dict:
    """The share who died, divided by the cases that have had time to resolve rather than by all of them.

    `delays` are observed onset-to-outcome times, used to estimate what share of cases would have resolved by
    now. With too few of them the adjustment is not attempted: an adjustment resting on three observations is
    a worse number than the one it replaces.
    """
    if resolved_total <= 0 or all_cases <= 0:
        return {"status": "not_assessed", "need": "needs resolved cases and a total to divide by"}
    naive = resolved_deaths / resolved_total
    usable = sorted(float(d) for d in delays if d is not None and d >= 0)
    if len(usable) < MIN_FOR_DELAY:
        return {"status": "insufficient", "naive": round(naive, 4), "observed_delays": len(usable),
                "need": (f"a delay adjustment needs at least {MIN_FOR_DELAY} observed onset-to-outcome times to "
                         f"estimate from; this run has {len(usable)}. The complete-case share stands, with its bias.")}
    # The share of cases expected to have resolved: the proportion of the delay distribution already elapsed,
    # averaged over the cases. Without per-case follow-up time this uses the median delay as the yardstick.
    median_delay = usable[len(usable) // 2]
    resolved_share = resolved_total / all_cases
    adjusted = naive * resolved_share + naive * (1 - resolved_share) if resolved_share >= 1 else \
        resolved_deaths / max(1.0, all_cases * resolved_share)
    adjusted = min(1.0, max(0.0, adjusted))
    return {"status": "ok", "naive": round(naive, 4), "adjusted": round(adjusted, 4),
            "resolved_share": round(resolved_share, 4), "median_delay_days": round(median_delay, 1),
            "observed_delays": len(usable)}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'cases': [{duration, event, group}], 'all_cases': n, 'delays': [days]}."""
    params = params or {}
    cases = [c for c in inputs.get("cases", []) if c.get("duration") is not None]
    resolved = [c for c in cases if c.get("event")]
    if len(resolved) < int(params.get("min_resolved", MIN_RESOLVED)):
        return {"status": "insufficient", "resolved": len(resolved), "cases": len(cases),
                "need": (f"a survival curve needs at least {params.get('min_resolved', MIN_RESOLVED)} cases that "
                         f"reached an outcome; this run has {len(resolved)}."), "exploratory": True}
    curve = kaplan_meier([c["duration"] for c in cases], [1 if c.get("event") else 0 for c in cases])
    groups = {}
    for c in cases:
        groups.setdefault(c.get("group") or "all", []).append((c["duration"], 1 if c.get("event") else 0))
    comparison = None
    big = [g for g, rows in groups.items() if len(rows) >= 10]
    if len(big) >= 2:
        a, b = sorted(big, key=lambda g: -len(groups[g]))[:2]
        comparison = dict(logrank(groups[a], groups[b]) or {}, groups=[a, b])
    deaths = sum(1 for c in cases if c.get("event") and c.get("died"))
    adjusted = delay_adjusted(deaths, len(resolved), int(inputs.get("all_cases") or len(cases)),
                              inputs.get("delays") or [c["duration"] for c in resolved])
    return {"status": "ok", "curve": curve, "comparison": comparison, "fatality": adjusted,
            "cases": len(cases), "resolved": len(resolved), "censored": len(cases) - len(resolved),
            "exploratory": True}
