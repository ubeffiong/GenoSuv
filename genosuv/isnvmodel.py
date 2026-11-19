"""How low a minority variant can be before it is indistinguishable from this laboratory's own noise.

The within-host caller uses a fixed 3% floor. That number is a convention, and conventions are either too
strict — throwing away real low-frequency variants in a deeply sequenced run — or too loose, letting an
amplification artefact through as a finding. Both matter here, because minority variants at drug-target sites
are the earliest thing a surveillance system could notice.

**A3, the error model.** Control libraries — the PCR negatives — contain whatever the protocol produces from
nothing. Non-reference reads there are the laboratory's own background: polymerase error, index hopping,
barcode bleed, alignment noise. Estimating that rate per substitution class gives a floor with a reason
behind it, and the floor falls out as a one-sided binomial test per site rather than a line drawn on a chart.
Where there are too few controls, the module says so and the fixed floor stands.

**A4, the mixed-infection detector.** One infection produces allele frequencies near 0 and near 1 with noise
around them. Two produce a band in between, at the mixing fraction and its complement. Fitting one component
against two and choosing by BIC says which shape the data have, and the estimated fraction says how much of
the minor strain there is. A sample that shares its minority alleles with its plate neighbours is flagged as
possible contamination instead, because that is the more likely story and the cheaper one to check.

Neither model excludes anything. Both flag, and say what to look at.
"""
from __future__ import annotations

import math

MIN_CONTROLS = 3
MIN_CONTROL_BASES = 10_000
DEFAULT_FLOOR = 0.03
MIN_SITES_FOR_MIXTURE = 20
CLASSES = ("A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "G>A", "G>C", "G>T", "T>A", "T>C", "T>G")


def _num(v):
    """A float, or None. Rows read from a TSV arrive as strings, and a string sorts against a float badly."""
    try:
        return float(str(v).strip())
    except (TypeError, ValueError, AttributeError):
        return None


def substitution_class(ref: str, alt: str) -> str:
    ref, alt = (ref or "").upper()[:1], (alt or "").upper()[:1]
    if ref in "ACGT" and alt in "ACGT" and ref != alt:
        return f"{ref}>{alt}"
    return ""


# ---------------------------------------------------------------- A3: what the controls say the floor is
def error_rates(control_rows, min_controls: int = MIN_CONTROLS, min_bases: int = MIN_CONTROL_BASES,
                floor: float = DEFAULT_FLOOR) -> dict:
    """Background non-reference rate per substitution class, from control libraries.

    `control_rows` are per-site observations from samples that should contain no virus: each needs `sample`,
    `ref`, `alt`, `depth` and `alt_reads`. The estimate is a Beta posterior per class with a Jeffreys prior,
    so a class with no observed errors still gets a non-zero upper bound rather than a false certainty.

    The gate is deliberately strict. Two controls, or a handful of bases, produce a number; what they cannot
    produce is a number worth replacing the convention with.
    """
    by_class, controls, total_bases = {}, set(), 0
    for row in control_rows:
        cls = substitution_class(row.get("ref"), row.get("alt"))
        try:
            depth = int(row.get("depth") or 0)
            alt = int(row.get("alt_reads") or 0)
        except (TypeError, ValueError):
            continue
        if not cls or depth <= 0:
            continue
        controls.add(str(row.get("sample", "")))
        total_bases += depth
        got = by_class.setdefault(cls, {"alt": 0, "depth": 0})
        got["alt"] += alt
        got["depth"] += depth
    if len(controls) < min_controls or total_bases < min_bases:
        return {"status": "insufficient", "controls": len(controls), "bases": total_bases,
                "floor": floor, "source": "convention",
                "need": (f"a data-driven floor needs at least {min_controls} control libraries carrying at least "
                         f"{min_bases:,} informative bases between them; this run has {len(controls)} control(s) and "
                         f"{total_bases:,} base(s), so the fixed {floor:.0%} floor stands."),
                "classes": {}, "exploratory": True}

    classes = {}
    for cls in CLASSES:
        got = by_class.get(cls)
        if not got or got["depth"] <= 0:
            continue
        a, b = got["alt"] + 0.5, got["depth"] - got["alt"] + 0.5     # Jeffreys prior
        mean = a / (a + b)
        classes[cls] = {"alt_reads": got["alt"], "bases": got["depth"], "rate": mean,
                        "upper99": _beta_quantile(a, b, 0.99)}
    if not classes:
        return {"status": "insufficient", "controls": len(controls), "bases": total_bases, "floor": floor,
                "source": "convention", "need": "no control observation carried a readable substitution class",
                "classes": {}, "exploratory": True}
    worst = max(classes.values(), key=lambda c: c["upper99"])
    data_floor = max(floor, worst["upper99"])
    return {"status": "ok", "controls": len(controls), "bases": total_bases,
            "classes": classes, "worst_class": max(classes, key=lambda c: classes[c]["upper99"]),
            "floor": data_floor, "source": ("controls" if data_floor > floor else "convention"),
            "convention": floor, "exploratory": True}


def site_pvalue(alt_reads: int, depth: int, rate: float) -> float:
    """One-sided binomial P(X >= alt_reads) under the background rate: is this more than noise?"""
    if depth <= 0 or alt_reads <= 0:
        return 1.0
    rate = min(max(rate, 1e-9), 1 - 1e-9)
    total = 0.0
    log_p, log_q = math.log(rate), math.log1p(-rate)
    for i in range(0, alt_reads):
        total += math.exp(math.lgamma(depth + 1) - math.lgamma(i + 1) - math.lgamma(depth - i + 1)
                          + i * log_p + (depth - i) * log_q)
    return max(0.0, min(1.0, 1.0 - total))


def score_sites(rows, model: dict, fdr: float = 0.05) -> dict:
    """Test each site against the background rate for its own substitution class, then adjust across sites."""
    from .modeling import bh

    classes = model.get("classes") or {}
    default = model.get("floor", DEFAULT_FLOOR)
    scored = []
    for row in rows:
        try:
            depth = int(row.get("depth") or 0)
            alt = int(row.get("alt_reads") or 0)
        except (TypeError, ValueError):
            continue
        cls = substitution_class(row.get("ref"), row.get("alt"))
        rate = classes.get(cls, {}).get("rate", default)
        scored.append(dict(row, substitution=cls, background=round(rate, 6),
                           p=site_pvalue(alt, depth, rate)))
    qs = bh([r["p"] for r in scored]) if scored else []
    for row, q in zip(scored, qs):
        row["q"] = q
        row["above_background"] = bool(q is not None and q <= fdr)
    return {"rows": scored, "kept": sum(1 for r in scored if r.get("above_background")), "fdr": fdr}


# ---------------------------------------------------------------- A4: one infection, or two
def _mixture_bic(freqs, components: int, iters: int = 200) -> dict:
    """Fit a one- or two-component beta mixture to minority frequencies by EM, and score it by BIC.

    The beta parameters are fitted by moment matching inside each step, which is enough for choosing between
    one shape and two and avoids a second optimiser inside the loop.
    """
    n = len(freqs)
    if n < 2:
        return {"bic": math.inf, "fraction": None}
    if components == 1:
        a, b = _moments(freqs)
        ll = sum(_beta_logpdf(f, a, b) for f in freqs)
        return {"bic": -2 * ll + 2 * math.log(n), "fraction": None, "loglik": ll}
    # Start the two components apart: low frequencies (noise) and a band around the middle (a second strain).
    lo = [f for f in freqs if f < 0.2] or freqs[:1]
    hi = [f for f in freqs if f >= 0.2] or freqs[-1:]
    a1, b1 = _moments(lo)
    a2, b2 = _moments(hi)
    w = max(0.05, min(0.95, len(hi) / n))
    ll = -math.inf
    for _ in range(iters):
        r = []
        for f in freqs:
            # In log space: a tight component's density runs past the range of a float, and exponentiating it
            # to take a ratio overflows long before the ratio itself is interesting.
            l1 = math.log(max(1e-300, 1 - w)) + _beta_logpdf(f, a1, b1)
            l2 = math.log(max(1e-300, w)) + _beta_logpdf(f, a2, b2)
            r.append(1.0 / (1.0 + math.exp(min(500.0, max(-500.0, l1 - l2)))))
        w = max(1e-6, min(1 - 1e-6, sum(r) / n))
        lo_w = [(f, 1 - ri) for f, ri in zip(freqs, r)]
        hi_w = [(f, ri) for f, ri in zip(freqs, r)]
        a1, b1 = _moments_weighted(lo_w)
        a2, b2 = _moments_weighted(hi_w)
        new_ll = sum(_log_add(math.log(max(1e-300, 1 - w)) + _beta_logpdf(f, a1, b1),
                              math.log(max(1e-300, w)) + _beta_logpdf(f, a2, b2)) for f in freqs)
        if abs(new_ll - ll) < 1e-8:
            ll = new_ll
            break
        ll = new_ll
    return {"bic": -2 * ll + 5 * math.log(n), "fraction": a2 / (a2 + b2), "noise": a1 / (a1 + b1),
            "weight": w, "loglik": ll}


def _log_add(x: float, y: float) -> float:
    """log(exp(x) + exp(y)), computed without leaving the range of a float."""
    hi, lo = (x, y) if x >= y else (y, x)
    return hi + math.log1p(math.exp(max(-700.0, lo - hi)))


def _moments(values):
    vals = [min(max(v, 1e-6), 1 - 1e-6) for v in values] or [0.5]
    m = sum(vals) / len(vals)
    var = sum((v - m) ** 2 for v in vals) / max(1, len(vals) - 1) or 1e-6
    k = max(1e-3, m * (1 - m) / var - 1)
    return max(1e-3, m * k), max(1e-3, (1 - m) * k)


def _moments_weighted(pairs):
    tw = sum(w for _, w in pairs) or 1e-9
    m = sum(v * w for v, w in pairs) / tw
    m = min(max(m, 1e-6), 1 - 1e-6)
    var = sum(w * (v - m) ** 2 for v, w in pairs) / tw or 1e-6
    k = max(1e-3, m * (1 - m) / var - 1)
    return max(1e-3, m * k), max(1e-3, (1 - m) * k)


def _beta_logpdf(x, a, b):
    x = min(max(x, 1e-9), 1 - 1e-9)
    return ((a - 1) * math.log(x) + (b - 1) * math.log1p(-x)
            + math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b))


def _beta_quantile(a: float, b: float, q: float) -> float:
    from .sparse import _beta_cdf
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if _beta_cdf(mid, a, b) < q:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


MIN_MINOR_FRACTION = 0.10
MIN_SEPARATION = 3.0


def mixture(freqs, min_sites: int = MIN_SITES_FOR_MIXTURE, min_fraction: float = MIN_MINOR_FRACTION,
            separation: float = MIN_SEPARATION) -> dict:
    """Does this sample's minority spectrum look like one population or two?

    A better fit is not enough. Two components will always fit a noise band slightly better than one, by
    splitting it in half, and that improvement passes BIC often enough to matter. A second infection is
    claimed only when the second component also sits materially above the first and above the frequency at
    which a strain and ordinary within-host diversity become indistinguishable.
    """
    numeric = [_num(f) for f in freqs]
    usable = sorted(f for f in numeric if f is not None and 0.0 < f < 1.0)
    if len(usable) < min_sites:
        return {"status": "insufficient", "sites": len(usable), "needed": min_sites,
                "need": (f"a mixture needs at least {min_sites} minority sites to tell one shape from two; "
                         f"this sample has {len(usable)}."), "exploratory": True}
    one = _mixture_bic(usable, 1)
    two = _mixture_bic(usable, 2)
    better = two["bic"] < one["bic"] - 2.0                          # a real improvement, not a rounding one
    fraction = two.get("fraction") or 0.0
    noise = two.get("noise") or 0.0
    far_enough = fraction >= min_fraction and (noise <= 0 or fraction >= noise * separation)
    mixed = bool(better and far_enough)
    why = ""
    if better and not far_enough:
        why = (f"a second component fits slightly better, but it sits at {fraction:.1%}, which is not far enough "
               f"above the noise band at {noise:.1%} to tell a second strain from ordinary within-host diversity")
    elif not better:
        why = "one population fits as well as two"
    return {"status": "ok", "sites": len(usable), "bic_one": round(one["bic"], 2), "bic_two": round(two["bic"], 2),
            "mixed": mixed, "minor_fraction": (round(fraction, 4) if mixed else None),
            "candidate_fraction": round(fraction, 4), "noise_centre": round(noise, 4),
            "evidence": round(one["bic"] - two["bic"], 2), "why": why, "exploratory": True}


def shared_with_neighbours(sample: str, sites_by_sample: dict, neighbours, min_shared: int = 5,
                           min_share: float = 0.5) -> dict:
    """Does this sample's minority set look like its plate neighbours' consensus, rather than its own mixture?

    Contamination and a genuine second strain produce the same spectrum. What separates them is where the
    minority alleles came from: if most of them match something sitting next to it on the plate, the cheaper
    explanation is the right one to check first.
    """
    mine = set(sites_by_sample.get(sample) or ())
    if not mine:
        return {"shared": 0, "share": 0.0, "flag": False, "with": None}
    best, best_n = None, 0
    for other in neighbours:
        if other == sample:
            continue
        overlap = len(mine & set(sites_by_sample.get(other) or ()))
        if overlap > best_n:
            best, best_n = other, overlap
    share = best_n / len(mine) if mine else 0.0
    return {"shared": best_n, "share": round(share, 3), "with": best,
            "flag": bool(best_n >= min_shared and share >= min_share)}


def run(inputs: dict, params: dict | None = None) -> dict:
    """inputs {'controls': rows, 'samples': {sample: rows}, 'neighbours': {sample: [sample]}}."""
    params = params or {}
    model = error_rates(inputs.get("controls") or [],
                        min_controls=int(params.get("min_controls", MIN_CONTROLS)),
                        min_bases=int(params.get("min_bases", MIN_CONTROL_BASES)),
                        floor=float(params.get("floor", DEFAULT_FLOOR)))
    samples = inputs.get("samples") or {}
    sites_by_sample = {s: {(r.get("chrom"), r.get("pos"), r.get("alt")) for r in rows} for s, rows in samples.items()}
    out = []
    for sample, rows in sorted(samples.items()):
        scored = score_sites(rows, model)
        kept = [r for r in scored["rows"] if r.get("above_background")] if model["status"] == "ok" else \
               [r for r in scored["rows"] if (_num(r.get("alt_freq")) or 0) >= model["floor"]]
        mix = mixture([_num(r.get("alt_freq")) for r in kept],
                      min_sites=int(params.get("min_sites", MIN_SITES_FOR_MIXTURE)))
        contamination = shared_with_neighbours(sample, sites_by_sample, (inputs.get("neighbours") or {}).get(sample, []))
        out.append({"sample": sample, "sites": len(rows), "above_background": len(kept),
                    "mixture": mix, "contamination": contamination,
                    "flag": ("possible contamination" if contamination["flag"]
                             else "possible mixture" if mix.get("mixed") else "")})
    return {"status": "ok", "error_model": model, "samples": out, "exploratory": True}
