"""Is a cluster on the map more than the map being uneven, and do neighbouring places behave alike?

A choropleth always has a darkest area. Whether that area means anything is a different question, and the two
models here answer two halves of it.

**C1, the space-time scan.** Kulldorff's space-time permutation scan asks, for every circle of places and
every window of time, whether more cases fall inside than the margins alone would put there. It needs no
population denominator, which matters because this project has none: it compares the joint distribution of
place and time against the product of their margins. Significance comes from Monte Carlo, because the maximum
over thousands of overlapping windows has no closed form, and calling that maximum significant by a plain
p-value is the classic way to find a cluster in noise.

**C2, spatial autocorrelation.** Moran's I asks whether neighbouring places hold similar values. With a
permutation null it says whether the map has structure at all; without that it is a number people quote.
Empirical-Bayes smoothing then pulls each small area toward its neighbours by how little its own count says,
so a map of sparse areas can be read without the brightest cell being whichever place had three cases.

Both are reported as signals, never as outbreaks: a scan finds where to look, and looking is what settles it.
"""
from __future__ import annotations

import math
import random

MIN_CASES = 30
MIN_AREAS = 5
MIN_AREAS_FOR_MORAN = 20
DEFAULT_REPLICATES = 999
MAX_WINDOW_SHARE = 0.5


# ---------------------------------------------------------------- geometry, shared by both models
def centroid(polygon) -> tuple:
    """The centroid of a polygon or multipolygon, by vertex average over its outer rings.

    A vertex average, not an area centroid: for the purpose here - ordering places by how near they are to one
    another - the difference is far smaller than the difference between a state's centroid and where anyone
    actually lives, which no method fixes.
    """
    rings = []
    kind = (polygon or {}).get("type")
    coords = (polygon or {}).get("coordinates") or []
    if kind == "Polygon":
        rings = coords[:1]
    elif kind == "MultiPolygon":
        rings = [part[0] for part in coords if part]
    points = [pt for ring in rings for pt in ring if isinstance(pt, (list, tuple)) and len(pt) >= 2]
    if not points:
        return None
    return (sum(p[0] for p in points) / len(points), sum(p[1] for p in points) / len(points))


def _km(a, b) -> float:
    from .phylo import haversine_km
    return haversine_km(a[1], a[0], b[1], b[0])


def adjacency(polygons: dict, tolerance: float = 1e-6) -> dict:
    """Which areas share a boundary, by shared vertices (queen contiguity).

    Shared vertices rather than true polygon intersection: the bundled boundaries come from one source, so
    neighbouring areas share their vertices exactly, and a full intersection test would be a great deal of
    code for the same answer.
    """
    rounded = {}
    for name, geom in polygons.items():
        kind = (geom or {}).get("type")
        coords = (geom or {}).get("coordinates") or []
        rings = coords if kind == "Polygon" else [r for part in coords for r in part]
        points = set()
        for ring in rings:
            for pt in ring:
                if isinstance(pt, (list, tuple)) and len(pt) >= 2:
                    points.add((round(pt[0] / tolerance), round(pt[1] / tolerance)))
        rounded[name] = points
    out = {}
    names = sorted(rounded)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if rounded[a] & rounded[b]:
                out.setdefault(a, set()).add(b)
                out.setdefault(b, set()).add(a)
    return {n: sorted(out.get(n, ())) for n in names}


# ---------------------------------------------------------------- C1, the space-time scan
def scan(cases, centroids: dict, replicates: int = DEFAULT_REPLICATES, seed: int = 5,
         min_cases: int = MIN_CASES, min_areas: int = MIN_AREAS, max_window: float = MAX_WINDOW_SHARE) -> dict:
    """Kulldorff's space-time permutation scan.

    `cases` are (area, period) pairs; `centroids` maps area to (lon, lat). Returns the most unusual window and
    any secondary windows that do not overlap it, each with a Monte Carlo p-value.
    """
    usable = [(a, p) for a, p in cases if a in centroids and p is not None]
    areas = sorted({a for a, _ in usable})
    periods = sorted({p for _, p in usable})
    if len(usable) < min_cases or len(areas) < min_areas or len(periods) < 2:
        return {"status": "insufficient", "cases": len(usable), "areas": len(areas), "periods": len(periods),
                "need": (f"a scan needs at least {min_cases} cases across {min_areas} areas and two periods; this run "
                         f"has {len(usable)} case(s), {len(areas)} area(s) and {len(periods)} period(s)."),
                "clusters": [], "exploratory": True}

    windows = _windows(areas, periods, centroids, max_window)
    observed = _best(usable, windows, areas, periods)
    if observed is None:
        return {"status": "insufficient", "cases": len(usable), "areas": len(areas), "periods": len(periods),
                "need": "no window held more cases than its margins imply", "clusters": [], "exploratory": True}

    rng = random.Random(seed)
    area_list = [a for a, _ in usable]
    period_list = [p for _, p in usable]
    beaten = 0
    for _ in range(replicates):
        shuffled = list(period_list)
        rng.shuffle(shuffled)
        got = _best(list(zip(area_list, shuffled)), windows, areas, periods)
        if got and got["statistic"] >= observed["statistic"]:
            beaten += 1
    p = (1 + beaten) / (replicates + 1)

    clusters = [dict(observed, p=round(p, 5), rank=1)]
    taken = set(observed["areas"])
    for window in sorted(_all_windows(usable, windows, areas, periods), key=lambda w: -w["statistic"]):
        if len(clusters) >= 5:
            break
        if set(window["areas"]) & taken:
            continue                                               # secondary clusters must not overlap the first
        clusters.append(dict(window, p=None, rank=len(clusters) + 1))
        taken |= set(window["areas"])
    return {"status": "ok", "cases": len(usable), "areas": len(areas), "periods": len(periods),
            "replicates": replicates, "clusters": clusters, "exploratory": True}


def _windows(areas, periods, centroids, max_window: float) -> list:
    """Every circle of places by every run of consecutive periods, capped at half the study period."""
    out = []
    max_len = max(1, int(len(periods) * max_window))
    for centre in areas:
        ordered = sorted(areas, key=lambda a: _km(centroids[centre], centroids[a]))
        for size in range(1, len(ordered) + 1):
            if size > max(1, len(areas) // 2):
                break                                              # a circle holding most of the map is not a cluster
            circle = tuple(sorted(ordered[:size]))
            for start in range(len(periods)):
                for length in range(1, max_len + 1):
                    if start + length > len(periods):
                        break
                    out.append((circle, tuple(periods[start:start + length])))
    return sorted(set(out))


def _all_windows(cases, windows, areas, periods) -> list:
    totals_area, totals_period, total = {}, {}, 0
    for a, p in cases:
        totals_area[a] = totals_area.get(a, 0) + 1
        totals_period[p] = totals_period.get(p, 0) + 1
        total += 1
    inside = {}
    for a, p in cases:
        inside[(a, p)] = inside.get((a, p), 0) + 1
    out = []
    for circle, window in windows:
        observed = sum(inside.get((a, p), 0) for a in circle for p in window)
        if observed < 2:
            continue
        expected = (sum(totals_area.get(a, 0) for a in circle)
                    * sum(totals_period.get(p, 0) for p in window)) / total if total else 0.0
        if expected <= 0 or observed <= expected:
            continue
        # The Poisson generalised likelihood ratio, which is what the scan maximises over windows.
        stat = observed * math.log(observed / expected) + (total - observed) * math.log(
            (total - observed) / max(1e-9, total - expected)) if total > observed else observed * math.log(observed / expected)
        out.append({"areas": list(circle), "periods": list(window), "observed": observed,
                    "expected": round(expected, 2), "ratio": round(observed / expected, 2),
                    "statistic": round(stat, 4)})
    return out


def _best(cases, windows, areas, periods):
    got = _all_windows(cases, windows, areas, periods)
    return max(got, key=lambda w: w["statistic"]) if got else None


# ---------------------------------------------------------------- C2, autocorrelation and smoothing
def morans_i(values: dict, neighbours: dict, replicates: int = DEFAULT_REPLICATES, seed: int = 7) -> dict:
    """Moran's I with a permutation null: do neighbouring areas hold similar values?"""
    names = [n for n in sorted(values) if values[n] is not None and neighbours.get(n)]
    if len(names) < MIN_AREAS_FOR_MORAN:
        return {"status": "insufficient", "areas": len(names), "needed": MIN_AREAS_FOR_MORAN,
                "need": (f"an autocorrelation test needs at least {MIN_AREAS_FOR_MORAN} areas with a value and a "
                         f"neighbour; this run has {len(names)}."), "exploratory": True}

    def statistic(mapping):
        mean = sum(mapping[n] for n in names) / len(names)
        num = den = weight = 0.0
        for a in names:
            da = mapping[a] - mean
            den += da * da
            for b in neighbours.get(a, ()):
                if b in mapping and b in set(names):
                    num += da * (mapping[b] - mean)
                    weight += 1.0
        if den <= 0 or weight <= 0:
            return None
        return (len(names) / weight) * (num / den)

    observed = statistic({n: values[n] for n in names})
    if observed is None:
        return {"status": "insufficient", "areas": len(names),
                "need": "every area holds the same value, so there is no variation to be structured",
                "exploratory": True}
    rng = random.Random(seed)
    pool = [values[n] for n in names]
    at_least = 0
    for _ in range(replicates):
        rng.shuffle(pool)
        got = statistic(dict(zip(names, pool)))
        if got is not None and abs(got) >= abs(observed):
            at_least += 1
    expected = -1.0 / (len(names) - 1)
    return {"status": "ok", "areas": len(names), "i": round(observed, 4), "expected": round(expected, 4),
            "p": round((1 + at_least) / (replicates + 1), 5), "replicates": replicates,
            "reading": ("neighbouring areas hold similar values more than chance would produce"
                        if observed > expected else
                        "neighbouring areas hold more different values than chance would produce"),
            "exploratory": True}


def smooth(counts: dict, populations: dict | None, neighbours: dict) -> dict:
    """Empirical-Bayes smoothing of a rate toward the neighbourhood mean.

    An area with three cases says little about its own rate, and on a map it shouts. This pulls each area
    toward its neighbours in proportion to how little its own count carries, which is the standard remedy for
    a map of small numbers.
    """
    names = sorted(counts)
    if not names:
        return {"status": "insufficient", "need": "no area to smooth", "rows": [], "exploratory": True}
    pops = populations or {n: 1.0 for n in names}
    rows = []
    for name in names:
        local = [name] + list(neighbours.get(name, ()))
        local = [n for n in local if n in counts]
        total_cases = sum(counts[n] for n in local)
        total_pop = sum(pops.get(n, 1.0) for n in local) or 1.0
        prior = total_cases / total_pop
        variance = (sum((counts[n] / max(pops.get(n, 1.0), 1e-9) - prior) ** 2 for n in local) / max(1, len(local) - 1)
                    - prior / (total_pop / max(1, len(local))))
        variance = max(variance, 0.0)
        own_pop = max(pops.get(name, 1.0), 1e-9)
        shrink = variance / (variance + prior / own_pop) if (variance + prior / own_pop) > 0 else 0.0
        raw = counts[name] / own_pop
        rows.append({"area": name, "cases": counts[name], "raw": round(raw, 6),
                     "smoothed": round(shrink * raw + (1 - shrink) * prior, 6),
                     "weight_on_own": round(shrink, 4), "neighbours": len(local) - 1})
    return {"status": "ok", "rows": rows, "exploratory": True}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'cases': [(area, period)], 'polygons': {area: geometry}, 'values': {area: v}}."""
    params = params or {}
    polygons = inputs.get("polygons") or {}
    centroids = {n: c for n, c in ((n, centroid(g)) for n, g in polygons.items()) if c}
    out = {"exploratory": True}
    if inputs.get("cases") is not None:
        out["scan"] = scan(inputs["cases"], centroids,
                           replicates=int(params.get("replicates", DEFAULT_REPLICATES)),
                           seed=int(params.get("seed", 5)),
                           min_cases=int(params.get("min_cases", MIN_CASES)),
                           min_areas=int(params.get("min_areas", MIN_AREAS)))
    if inputs.get("values") is not None:
        neighbours = inputs.get("neighbours") or adjacency(polygons)
        out["moran"] = morans_i(inputs["values"], neighbours,
                                replicates=int(params.get("replicates", DEFAULT_REPLICATES)),
                                seed=int(params.get("seed", 7)))
        out["smoothed"] = smooth(inputs.get("counts") or {}, inputs.get("populations"), neighbours)
    out["status"] = "ok" if any(v.get("status") == "ok" for k, v in out.items() if isinstance(v, dict)) else "insufficient"
    return out
