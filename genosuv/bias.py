"""How strong an unmeasured difference would have to be to explain away an association.

Every odds ratio on the outcomes page is computed over the patients who were sequenced, which is not the
patients who were infected. The usual response is a caveat, and a caveat is unfalsifiable: it says the number
could be wrong without saying how wrong. The E-value answers the same worry with a number — the minimum
association an unmeasured confounder would need to have, with both the exposure and the outcome, to account
for the whole observed effect.

Two things make it worth having. It is computed from the estimate itself, so it needs nothing the page does
not already hold. And it is interpretable against things that are measured: if the E-value is 1.4 and age is
already known to carry more association than that, the finding is fragile; if it is 6, the confounder would
have to be stronger than anything measured here.

The bound for the confidence limit matters more than the one for the point estimate, because an estimate
whose interval already includes no effect does not need explaining away at all. Both are reported, and the
limit is the one the wording leans on.
"""
from __future__ import annotations

import math

RARE_OUTCOME = 0.15


def _risk_ratio_from_odds(odds_ratio: float, baseline: float | None) -> dict:
    """Approximate a risk ratio from an odds ratio, saying which approximation was used.

    An odds ratio approximates a risk ratio only when the outcome is rare. Death among sequenced Lassa cases
    is not rare, so the square-root approximation is used and the fact is reported: pretending OR and RR are
    the same here would make every E-value look larger than it is.
    """
    if odds_ratio is None or odds_ratio <= 0:
        return {"rr": None, "how": "no estimate"}
    if baseline is not None and baseline > RARE_OUTCOME:
        return {"rr": math.sqrt(odds_ratio), "how": f"square-root approximation (the outcome occurs in {baseline:.0%} "
                                                    "of the comparison group, so an odds ratio overstates the risk ratio)"}
    return {"rr": odds_ratio, "how": "odds ratio read as a risk ratio (the outcome is rare enough for that to hold)"}


def e_value(risk_ratio: float) -> float:
    """The E-value for a risk ratio: RR + sqrt(RR * (RR - 1)), with ratios below one inverted first."""
    if risk_ratio is None or risk_ratio <= 0:
        return float("nan")
    rr = risk_ratio if risk_ratio >= 1 else 1.0 / risk_ratio
    return rr + math.sqrt(rr * (rr - 1.0))


def bound(odds_ratio: float, low: float | None = None, high: float | None = None,
          baseline: float | None = None) -> dict:
    """E-values for an estimate and for the confidence limit nearer no effect.

    The limit's E-value is 1 when the interval already includes no effect: nothing needs explaining away, and
    reporting a number there would invite reading it as evidence.
    """
    converted = _risk_ratio_from_odds(odds_ratio, baseline)
    rr = converted["rr"]
    if rr is None:
        return {"status": "not_assessed", "need": "needs an odds ratio to work from", "exploratory": True}
    point = e_value(rr)
    limit_e, limit_used = 1.0, None
    if low is not None and high is not None and low > 0 and high > 0:
        if low > 1.0:
            limit_used = _risk_ratio_from_odds(low, baseline)["rr"]
        elif high < 1.0:
            limit_used = _risk_ratio_from_odds(high, baseline)["rr"]
        limit_e = e_value(limit_used) if limit_used else 1.0
    crosses = limit_used is None
    return {"status": "ok", "odds_ratio": odds_ratio, "risk_ratio": round(rr, 4),
            "approximation": converted["how"], "e_value": round(point, 3),
            "e_value_limit": round(limit_e, 3), "interval_includes_no_effect": bool(crosses),
            "sentence": _sentence(point, limit_e, crosses), "exploratory": True}


def _sentence(point: float, limit: float, crosses: bool) -> str:
    if crosses:
        return ("The interval already includes no effect, so nothing has to be explained away: an unmeasured "
                "difference of any size is consistent with these numbers.")
    return (f"To explain this away, an unmeasured difference would have to be associated with both the group and the "
            f"outcome by a risk ratio of about {point:.1f} - and {limit:.1f} to push the interval past no effect. "
            "Compare that with the associations that were measured: a confounder weaker than those cannot account "
            "for this on its own.")


def unknown_outcome_bounds(dead: int, alive: int, unknown: int) -> dict:
    """The widest the share who died could be, once every unrecorded outcome is sent each way in turn.

    This is the companion to the tipping point: the tipping point asks how far the missing cases would have to
    differ, this asks how far they could possibly move the number if they all went one way.
    """
    resolved = dead + alive
    total = resolved + unknown
    if total <= 0:
        return {"status": "not_assessed", "need": "needs at least one case", "exploratory": True}
    complete = (dead / resolved) if resolved else None
    return {"status": "ok", "resolved": resolved, "unknown": unknown,
            "complete_case": (round(complete, 4) if complete is not None else None),
            "lowest": round(dead / total, 4), "highest": round((dead + unknown) / total, 4),
            "width": round(((dead + unknown) / total) - (dead / total), 4),
            "exploratory": True}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'estimates': [{label, odds_ratio, low, high, baseline}], 'outcomes': {dead, alive, unknown}}."""
    params = params or {}
    rows = []
    for est in inputs.get("estimates") or []:
        got = bound(est.get("odds_ratio"), est.get("low"), est.get("high"), est.get("baseline"))
        if got["status"] == "ok":
            rows.append(dict(got, label=est.get("label", "")))
    outcomes = inputs.get("outcomes") or {}
    bounds = unknown_outcome_bounds(int(outcomes.get("dead", 0)), int(outcomes.get("alive", 0)),
                                    int(outcomes.get("unknown", 0))) if outcomes else None
    if not rows and not bounds:
        return {"status": "insufficient", "need": "no estimate and no outcome counts to work from",
                "rows": [], "exploratory": True}
    weakest = min(rows, key=lambda r: r["e_value_limit"]) if rows else None
    return {"status": "ok", "rows": rows, "outcome_bounds": bounds,
            "weakest": (weakest["label"] if weakest else None), "exploratory": True}
