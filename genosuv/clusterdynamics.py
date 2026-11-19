"""B8 - is this cluster still growing, or did the sequencing just stop?

A cluster of close genomes that gained five members last quarter and none this one looks like it ended. It
looks exactly the same when the laboratory fell behind, when the samples are still in the freezer, or when
the places that fed it stopped sending. The counts cannot tell those apart, and a dashboard that draws the
counts invites the reader to.

Two things fix most of it, and both are here.

**Share, not count.** A cluster's size per period is confounded with how much was sequenced in that period.
Its *share* of what was sequenced is not, so the trend is fitted on share: a logistic regression of
in-this-cluster against period, which gives a change in log-odds per period with an interval. A cluster can
then be seen to be taking a larger share while its raw count falls, which is the case the count alone gets
exactly backwards.

**The trailing period is not data yet.** The most recent period is always incomplete, because sequencing
lags collection, so a cluster ends in a decline that is an artefact of the calendar. The fit excludes the
periods that fall inside the run's own collection-to-sequencing delay, and says how many it dropped. Where
that delay is not known the last period is dropped and the model says it assumed it.

What this is not. A cluster here is a set of genomes within a SNP distance of one another; it is not a
transmission chain, and a growing share is not a reproduction number. Nothing in a share of sequenced
genomes estimates incidence: if the cluster's places began sequencing more, its share rises without a single
extra infection. The activity reading is about the genomes, not about the people.
"""
from __future__ import annotations

import math

MIN_PERIODS = 3
MIN_MEMBERS = 5
MIN_PER_PERIOD = 5                   # a period with fewer genomes than this says nothing about any share
DEFAULT_DELAY_PERIODS = 1


def periods_of(dates, granularity: str = "quarter") -> list:
    """Sorted period labels covering the dates given, so an empty period is still a period."""
    got = sorted({_period(d, granularity) for d in dates if d})
    return [p for p in got if p]


def _period(value, granularity: str) -> str:
    text = str(value or "").strip()
    if len(text) < 7:
        return ""
    year, month = text[:4], text[5:7]
    if not (year.isdigit() and month.isdigit()):
        return ""
    if granularity == "month":
        return f"{year}-{month}"
    if granularity == "year":
        return year
    return f"{year}-Q{(int(month) - 1) // 3 + 1}"


def counts(members, dates: dict, granularity: str = "quarter") -> dict:
    """{period: (in the cluster, sequenced in all)} over every genome with a date."""
    inside = set(members)
    out: dict = {}
    for genome, date in dates.items():
        period = _period(date, granularity)
        if not period:
            continue
        a, b = out.get(period, (0, 0))
        out[period] = (a + (1 if genome in inside else 0), b + 1)
    return dict(sorted(out.items()))


def usable_periods(table: dict, drop_last: int, min_per_period: int = MIN_PER_PERIOD) -> tuple:
    """The periods a share can be read from: enough sequenced, and far enough from the incomplete edge."""
    ordered = sorted(table)
    kept = ordered[:len(ordered) - drop_last] if drop_last else list(ordered)
    thin = [p for p in kept if table[p][1] < min_per_period]
    return [p for p in kept if table[p][1] >= min_per_period], ordered[len(ordered) - drop_last:] if drop_last else [], thin


def trend(table: dict, periods) -> dict:
    """Logistic regression of in-this-cluster on period index: the change in share, with an interval."""
    from .modeling import logistic

    X, y = [], []
    for i, period in enumerate(periods):
        a, b = table[period]
        X += [[float(i)]] * b
        y += [1.0] * a + [0.0] * (b - a)
    if not X or len(set(y)) < 2:
        return {"status": "insufficient",
                "need": "the cluster is either every sequenced genome or none of them in these periods"}
    got = logistic(X, y, names=["period"])
    row = got.get("period") or {}
    coef, se = float(row.get("coef", 0.0)), float(row.get("se", 0.0))
    low, high = coef - 1.96 * se, coef + 1.96 * se
    return {"status": "ok", "slope": round(coef, 4), "se": round(se, 4),
            "low": round(low, 4), "high": round(high, 4),
            "odds_per_period": round(math.exp(coef), 3),
            "crosses_zero": low <= 0 <= high, "periods_fitted": len(periods), "genomes": len(y)}


def activity(table: dict, periods, dropped) -> dict:
    """When this cluster was last seen, and what the dropped periods do to that reading."""
    seen = [p for p in sorted(table) if table[p][0] > 0]
    last = seen[-1] if seen else None
    readable = [p for p in periods if table[p][0] > 0]
    quiet_since = None
    if readable and periods:
        quiet_since = sorted(periods).index(readable[-1])
        quiet_since = len(periods) - 1 - quiet_since
    return {"last_seen": last, "quiet_periods": quiet_since,
            "seen_in_dropped": [p for p in dropped if table.get(p, (0, 0))[0] > 0],
            "reading": ("still appearing in the most recent period a share can be read from"
                        if quiet_since == 0 else
                        f"last seen {quiet_since} period(s) before the most recent readable one"
                        if quiet_since is not None else
                        "not seen in any period a share can be read from")}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'clusters': {id: [genome]}, 'dates': {genome: YYYY-MM-DD}}; params {'granularity', 'drop_last'}.

    `drop_last` is how many trailing periods fall inside the run's collection-to-sequencing delay. Pass it
    from the delay the run measured; the default of one is an assumption, and the result says so.
    """
    params = params or {}
    clusters = {str(k): list(v or ()) for k, v in (inputs.get("clusters") or {}).items()}
    dates = {g: d for g, d in (inputs.get("dates") or {}).items() if d}
    granularity = str(params.get("granularity", "quarter"))
    min_members = int(params.get("min_members", MIN_MEMBERS))
    drop_last = params.get("drop_last")
    assumed = drop_last is None
    drop_last = DEFAULT_DELAY_PERIODS if assumed else int(drop_last)
    if not clusters:
        return {"status": "insufficient", "need": "needs at least one cluster of genomes", "rows": [],
                "exploratory": True}
    if not dates:
        return {"status": "insufficient", "need": "needs a collection date for the genomes in the clusters",
                "rows": [], "exploratory": True}
    rows, refused = [], []
    for cid, members in sorted(clusters.items()):
        dated = [m for m in members if m in dates]
        if len(dated) < min_members:
            refused.append({"cluster": cid, "members": len(members), "dated": len(dated),
                            "need": f"fewer than {min_members} of its genomes carry a collection date"})
            continue
        table = counts(dated, dates, granularity)
        kept, dropped, thin = usable_periods(table, drop_last,
                                             int(params.get("min_per_period", MIN_PER_PERIOD)))
        if len(kept) < int(params.get("min_periods", MIN_PERIODS)):
            refused.append({"cluster": cid, "members": len(dated), "periods": len(kept),
                            "need": (f"a share can be read from {len(kept)} period(s), and a trend needs "
                                     f"{int(params.get('min_periods', MIN_PERIODS))}")})
            continue
        fit = trend(table, kept)
        row = {"cluster": cid, "members": len(dated), "periods": kept, "dropped": dropped, "thin": thin,
               "series": [{"period": p, "cluster": table[p][0], "sequenced": table[p][1],
                           "share": round(table[p][0] / table[p][1], 4) if table[p][1] else None}
                          for p in kept],
               "activity": activity(table, kept, dropped)}
        row.update({k: v for k, v in fit.items() if k != "status"})
        row["fitted"] = fit["status"] == "ok"
        if fit["status"] != "ok":
            row["need"] = fit["need"]
        rows.append(row)
    if not rows:
        return {"status": "insufficient", "need": ("no cluster has enough dated genomes across enough periods "
                                                   "for a share to be read"),
                "rows": [], "refused": refused, "granularity": granularity,
                "dropped_periods": drop_last, "delay_assumed": assumed, "exploratory": True}
    growing = [r for r in rows if r.get("fitted") and not r.get("crosses_zero") and r.get("slope", 0) > 0]
    return {"status": "ok", "rows": rows, "refused": refused, "granularity": granularity,
            "dropped_periods": drop_last, "delay_assumed": assumed, "growing": len(growing),
            "reading": (f"{len(growing)} of {len(rows)} cluster(s) are taking a larger share of what is "
                        "sequenced at a rate whose interval clears zero" if growing else
                        "no cluster is taking a larger share at a rate whose interval clears zero"),
            "exploratory": True}
