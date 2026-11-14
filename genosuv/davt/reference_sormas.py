"""Pure-Python reference for the recipes that join the payload with SORMAS (see reference.py for the rules and rounding).

Also holds the methods that belong outside SQL and are NOT compared with SQL: Cori-type Rt (rt_cori), a delay-based nowcast (nowcast_counts) and an exact Poisson
upper limit (poisson_upper). They are unit-tested against planted truth in tests/test_davt_reference.py, and DAVT may call them as the reference implementation.
"""
from __future__ import annotations

import datetime as dt
import math

from . import reference as R, selfcheck as SC
from .reference import Ctx, r6, wilson

K = SC.K


def D(s):
    return dt.date.fromisoformat(s)


def days(a, b):
    return (D(b) - D(a)).days


def _reported(c):
    return [x for x in c.lassa_cases() if x["CaseClassification"] != "NOT_A_CASE"]


def _links(c):
    """The restricted join: [(result row, matched case or None)] for the current restricted payloads."""
    by_epid = {x["EpidNumber"]: x for x in c.lassa_cases()}
    by_id = {x["CaseId"]: x for x in c.lassa_cases()}
    out = []
    for r in c.r("GenomicCaseResults"):
        case = by_epid.get(r["CaseKey"]) if r["CaseKeyKind"] == "EpidNumber" else by_id.get(r["CaseKey"]) if r["CaseKeyKind"] == "CaseId" else None
        out.append((r, case))
    return out


def _seq_ids(c):
    return {case["CaseId"] for _, case in _links(c) if case}


def _pctl(values, k=K):
    v = sorted(x for x in values if x is not None and x >= 0)
    if len(v) < k:
        return None
    return len(v), R.nr(v, 50), R.nr(v, 90)


# ---------------------------------------------------------------- coverage
def coverage_share_of_cases(c):
    cols = ["Period", "Place", "NSequenced", "NCases", "Coverage", "CoverageLo", "CoverageHi"]
    pm = c.place_map()
    seq = {}
    for r in c.t("GenomicSequencingByPeriodPlace", True):
        key = (pm.get(r["Place"]) or {}).get("SormasKey")
        if r["Pooled"] or not key:
            continue
        a = seq.setdefault((r["Period"], key), [r["Place"], 0])
        a[0] = max(a[0], r["Place"])
        a[1] += r["NSequenced"]
    cs = {}
    for x in _reported(c):
        k = (x["EpiDate"][:7], x["ResponsibleRegion"].lower())
        cs[k] = cs.get(k, 0) + 1
    rows = []
    for (per, key), (place, n) in seq.items():
        nc = cs.get((per, key))
        if nc is not None and nc >= K:
            lo, hi = wilson(n, nc)
            rows.append((per, place, n, nc, r6(n / nc), r6(lo), r6(hi)))
    return cols, sorted(rows, key=lambda x: (x[0], x[1]))


def equity_sequencing_place(c):
    cols = ["Place", "NCases", "NSequencedVisible", "CoverageLowerBound", "Status"]
    pm = c.place_map()
    seq = {}
    for r in c.t("GenomicSequencingByPeriodPlace", True):
        key = (pm.get(r["Place"]) or {}).get("SormasKey")
        if r["Pooled"] or not key:
            continue
        seq[key] = seq.get(key, 0) + r["NSequenced"]
    cs = {}
    for x in _reported(c):
        k = x["ResponsibleRegion"].lower()
        a = cs.setdefault(k, [x["ResponsibleRegion"], 0])
        a[0] = max(a[0], x["ResponsibleRegion"])
        a[1] += 1
    mapped = {v["SormasKey"] for v in pm.values() if v["SormasKey"]}
    rows = [(place, n, seq.get(k, 0), r6(seq.get(k, 0) / n), "lower bound" if k in mapped else "no genomes sequenced") for k, (place, n) in cs.items()]
    return cols, sorted(rows, key=lambda x: x[0])


def cov_representativeness(c):
    cols = ["AgeBand", "Sex", "NSequenced", "ShareSequenced", "NCases", "ShareCases", "DiffPoints"]
    g = {}
    for r in c.t("GenomicSequencedDemographics", True):
        k = (r["AgeBand"], r["Sex"][:1].lower())
        g[k] = g.get(k, 0) + r["NSequenced"]
    cs = {}
    for x in _reported(c):
        k = (x["AgeGroup"], x["Sex"][:1].lower())
        cs[k] = cs.get(k, 0) + 1
    joined = [(k, g[k], cs[k]) for k in g if k in cs and cs[k] >= K]
    sg, sc = sum(j[1] for j in joined), sum(j[2] for j in joined)
    rows = [(k[0], k[1], n, r6(n / sg), nc, r6(nc / sc), r6(100.0 * (n / sg - nc / sc))) for k, n, nc in joined]
    return cols, sorted(rows, key=lambda x: (x[0], x[1]))


def cov_by_outcome_class(c):
    cols = ["CaseClassification", "CaseOutcome", "NCases", "NSequenced", "Coverage"]
    seq = _seq_ids(c)
    g = {}
    for x in _reported(c):
        a = g.setdefault((x["CaseClassification"], x["CaseOutcome"]), [0, 0])
        a[0] += 1
        a[1] += 1 if x["CaseId"] in seq else 0
    return cols, [(a, b, n, s, r6(s / n)) for (a, b), (n, s) in sorted(g.items()) if n >= K]


def cov_by_onset_delay(c):
    cols = ["DelayBand", "NCases", "NSequenced", "Coverage"]
    seq = _seq_ids(c)
    g = {}
    for x in _reported(c):
        if x["DateOfOnset"] and x["DateSampleCollected"]:
            dl = days(x["DateOfOnset"], x["DateSampleCollected"])
            if dl < 0:
                continue
            band = "0-3" if dl <= 3 else "4-6" if dl <= 6 else "7+"
            a = g.setdefault(band, [0, 0])
            a[0] += 1
            a[1] += 1 if x["CaseId"] in seq else 0
    return cols, [(b, n, s, r6(s / n)) for b, (n, s) in sorted(g.items()) if n >= K]


def cov_by_lab(c):
    cols = ["LabFacility", "NPositiveCases", "NSequenced", "Coverage", "CoverageLo", "CoverageHi"]
    seq = _seq_ids(c)
    lab = c.lab_results()
    g = {}
    for x in c.lassa_cases():
        if x["PathogenTestResult"] == "POSITIVE" and x["CaseId"] in lab:
            a = g.setdefault(lab[x["CaseId"]]["LabFacility"], [0, 0])
            a[0] += 1
            a[1] += 1 if x["CaseId"] in seq else 0
    rows = []
    for L, (n, s) in sorted(g.items()):
        if n >= K:
            lo, hi = wilson(s, n)
            rows.append((L, n, s, r6(s / n), r6(lo), r6(hi)))
    return cols, rows


def desc_sequenced_vs_unsequenced(c):
    cols = ["Dimension", "Level", "NSequenced", "NNotSequenced", "ShareSequenced", "ShareNotSequenced"]
    seq = _seq_ids(c)
    g = {}
    for x in _reported(c):
        s = 1 if x["CaseId"] in seq else 0
        for dim, lvl in (("AgeGroup", x["AgeGroup"]), ("Sex", x["Sex"]), ("CaseOutcome", x["CaseOutcome"])):
            a = g.setdefault((dim, lvl), [0, 0])
            a[0] += s
            a[1] += 1 - s
    kept = {k: v for k, v in g.items() if v[0] >= K and v[1] >= K}
    tot = {}
    for (dim, _), (a, b) in kept.items():
        t = tot.setdefault(dim, [0, 0])
        t[0] += a
        t[1] += b
    return cols, [(dim, lvl, a, b, r6(a / tot[dim][0]), r6(b / tot[dim][1])) for (dim, lvl), (a, b) in sorted(kept.items())]


def own_rodent_exposure(c):
    cols = ["Group", "RodentsAroundHouse", "NCases", "Share"]
    seq = _seq_ids(c)
    g = {}
    for x in _reported(c):
        if x["RodentsAroundHouse"] is None:
            continue
        grp = "sequenced" if x["CaseId"] in seq else "not sequenced"
        g[(grp, x["RodentsAroundHouse"])] = g.get((grp, x["RodentsAroundHouse"]), 0) + 1
    kept = {k: v for k, v in g.items() if v >= K}
    tot = {}
    for (grp, _), n in kept.items():
        tot[grp] = tot.get(grp, 0) + n
    return cols, [(grp, e, n, r6(n / tot[grp])) for (grp, e), n in sorted(kept.items())]


def own_sormas_outcome(c):
    cols = ["Lineage", "CaseOutcome", "NCases"]
    g = {}
    for r, case in _links(c):
        if case:
            k = (r["Lineage"] or r["RefGroup"] or "none", case["CaseOutcome"])
            g[k] = g.get(k, 0) + 1
    return cols, [(a, b, n) for (a, b), n in sorted(g.items()) if n >= K]


def clin_symptoms_by_label(c):
    cols = ["Symptom", "Lineage", "NCases", "NYes", "ShareYes"]
    g = {}
    for r, case in _links(c):
        if case:
            lin = r["Lineage"] or r["RefGroup"] or "none"
            for s in ("Fever", "Headache", "Bleeding", "Vomiting", "SoreThroat"):
                a = g.setdefault((s, lin), [0, 0])
                a[0] += 1
                a[1] += 1 if case[s] == "YES" else 0
    return cols, [(s, lin, n, y, r6(y / n)) for (s, lin), (n, y) in sorted(g.items()) if n >= K]


def own_case_results(c):
    cols = ["RunId", "CaseKey", "MatchedCaseId", "GenomeStatus", "Lineage"]
    rows = [(r["RunId"], r["CaseKey"], case["CaseId"] if case else None, r["GenomeStatus"], r["Lineage"]) for r, case in _links(c)]
    return cols, sorted(rows, key=lambda x: (x[0], x[1]))


def dq_sormas_id_match(c):
    cols = ["RunId", "CaseKeyKind", "NResults", "NMatched", "ShareMatched", "MatchLo", "MatchHi"]
    g = {}
    for r, case in _links(c):
        a = g.setdefault((r["RunId"], r["CaseKeyKind"]), [0, 0])
        a[0] += 1
        a[1] += 1 if case else 0
    rows = []
    for (run, kind), (n, m) in sorted(g.items()):
        lo, hi = wilson(m, n)
        rows.append((run, kind, n, m, r6(m / n), r6(lo), r6(hi)))
    return cols, rows


# ---------------------------------------------------------------- timeliness
def _pct_rows(items, grp_name):
    """items: [(group, metric, value)] -> rows (group, metric, N, median, p90) for groups with at least k values."""
    g = {}
    for grp, met, val in items:
        g.setdefault((grp, met), []).append(val)
    rows = []
    for (grp, met), v in sorted(g.items()):
        p = _pctl(v)
        if p:
            rows.append((grp, met, p[0], p[1], p[2]))
    return rows


def time_onset_to_sample(c):
    cols = ["Period", "Metric", "N", "MedianDays", "P90Days"]
    items = [(x["DateOfOnset"][:7], "onset_to_sample", days(x["DateOfOnset"], x["DateSampleCollected"])) for x in _reported(c) if x["DateOfOnset"] and x["DateSampleCollected"]]
    return cols, _pct_rows(items, "Period")


def time_notification_delay(c):
    cols = ["Period", "Metric", "N", "MedianDays", "P90Days"]
    items = [(x["DateOfOnset"][:7], "onset_to_report", days(x["DateOfOnset"], x["DateOfReport"])) for x in _reported(c) if x["DateOfOnset"]]
    return cols, _pct_rows(items, "Period")


def lab_turnaround(c):
    cols = ["LabFacility", "Metric", "N", "MedianDays", "P90Days"]
    lab = c.lab_results()
    items = []
    for x in c.lassa_cases():
        if x["CaseId"] not in lab:
            continue
        L = lab[x["CaseId"]]["LabFacility"]
        if x["DateSampleCollected"] and x["DateReceivedInTheLaboratory"]:
            items.append((L, "collection_to_receipt", days(x["DateSampleCollected"], x["DateReceivedInTheLaboratory"])))
        if x["DateReceivedInTheLaboratory"] and x["PathogenTestDateResultReleased"]:
            items.append((L, "receipt_to_result", days(x["DateReceivedInTheLaboratory"], x["PathogenTestDateResultReleased"])))
        if x["DateSampleCollected"] and x["PathogenTestDateResultReleased"]:
            items.append((L, "collection_to_result", days(x["DateSampleCollected"], x["PathogenTestDateResultReleased"])))
    return cols, _pct_rows(items, "LabFacility")


def time_end_to_end_side_by_side(c):
    cols = ["Period", "Source", "Metric", "N", "MedianDays"]
    items = []
    for x in _reported(c):
        if x["DateSampleCollected"]:
            m = x["DateSampleCollected"][:7]
            if x["DateOfOnset"]:
                items.append((m, "onset_to_collection", days(x["DateOfOnset"], x["DateSampleCollected"])))
            if x["PathogenTestDateResultReleased"]:
                items.append((m, "collection_to_result", days(x["DateSampleCollected"], x["PathogenTestDateResultReleased"])))
    rows = [(per, "sormas", met, n, med) for per, met, n, med, _ in _pct_rows(items, "Period")]
    rows += [(r["Period"], "genosuv", r["Stage"], r["NSamples"], r["MedianDays"]) for r in c.t("GenomicTurnaroundStages", True) if r["Stage"] == "collection_to_sequencing"]
    return cols, sorted(rows, key=lambda x: (x[0], x[1], x[2]))


def reporting_delay_cdf(c):
    cols = ["WithinDays", "NReportedWithin", "NAll", "Share"]
    d = [days(x["DateOfOnset"], x["DateOfReport"]) for x in _reported(c) if x["DateOfOnset"]]
    d = [v for v in d if v >= 0]
    return cols, [(k, sum(1 for v in d if v <= k), len(d), r6(sum(1 for v in d if v <= k) / len(d))) for k in range(15)]


def lab_performance(c):
    cols = ["LabFacility", "NTests", "NPositive", "PositiveShare", "PositiveLo", "PositiveHi", "NIndeterminate"]
    current = {x["CaseId"] for x in c.lassa_cases()}
    g = {}
    for t in c.tests:
        if t["CaseId"] in current:
            a = g.setdefault(t["LabFacility"], [0, 0, 0])
            a[0] += 1
            a[1] += 1 if t["Result"] == "POSITIVE" else 0
            a[2] += 1 if t["Result"] == "INDETERMINATE" else 0
    rows = []
    for L, (n, p, i) in sorted(g.items()):
        if n >= K:
            lo, hi = wilson(p, n)
            rows.append((L, n, p, r6(p / n), r6(lo), r6(hi), i))
    return cols, rows


def lab_concordance_pcr_seq(c):
    cols = ["PathogenTestResult", "SequencingStatus", "NCases"]
    status = {case["CaseId"]: r["GenomeStatus"] for r, case in _links(c) if case}
    g = {}
    for x in _reported(c):
        if x["PathogenTestResult"] is not None:
            k = (x["PathogenTestResult"], status.get(x["CaseId"], "NOT_SEQUENCED"))
            g[k] = g.get(k, 0) + 1
    return cols, [(a, b, n) for (a, b), n in sorted(g.items()) if n >= K]


# ---------------------------------------------------------------- incidence based
def _weeks(c):
    """[(IsoWeek, IsoWeekStart)] in date order from the date map, and the weekly counts of reported cases (view logic)."""
    dm = c.date_map()
    wk = {}
    for r in dm.values():
        wk[r["IsoWeek"]] = min(wk.get(r["IsoWeek"], r["IsoWeekStart"]), r["IsoWeekStart"])
    inc, byplace = {}, {}
    for x in _reported(c):
        d_ = dm.get(x["EpiDate"])
        if d_:
            inc[d_["IsoWeek"]] = inc.get(d_["IsoWeek"], 0) + 1
            k = (d_["IsoWeek"], x["ResponsibleRegion"].lower())
            a = byplace.setdefault(k, [x["ResponsibleRegion"], 0])
            a[0] = max(a[0], x["ResponsibleRegion"])
            a[1] += 1
    return sorted(wk.items(), key=lambda kv: kv[1]), inc, byplace


def incidence_series(c):
    cols = ["IsoWeek", "IsoWeekStart", "NCases"]
    weeks, inc, _ = _weeks(c)
    return cols, [(w, s, inc.get(w, 0)) for w, s in weeks]


def phase_by_place(c):
    cols = ["Place", "NRecent", "NPrior", "Ratio", "Phase"]
    weeks, _, byplace = _weeks(c)
    rank = {w: i + 1 for i, (w, _) in enumerate(weeks)}
    last = len(weeks)
    g = {}
    for (w, key), (name, n) in byplace.items():
        a = g.setdefault(name, [0, 0])
        if last - 5 <= rank[w] <= last - 2:
            a[0] += n
        if last - 9 <= rank[w] <= last - 6:
            a[1] += n
    rows = []
    for name, (rec, pri) in sorted(g.items()):
        ratio = r6(rec / pri) if pri else None
        phase = "too few" if rec + pri < 10 else "growing" if pri == 0 else "growing" if rec / pri >= 1.25 else "declining" if rec / pri <= 0.8 else "plateau"
        rows.append((name, rec, pri, ratio, phase))
    return cols, rows


def _ears(c):
    weeks, inc, _ = _weeks(c)
    series = [(w, s, inc.get(w, 0)) for w, s in weeks]
    out = []
    for i, (w, s, n) in enumerate(series):
        if i < 9:
            continue
        base = [series[j][2] for j in range(i - 9, i - 2)]
        m = sum(base) / 7
        m2 = sum(v * v for v in base) / 7
        sd = math.sqrt(m2 - m * m) if m2 - m * m > 0 else 0.0
        pois = math.sqrt(m if m > 1 else 1.0)
        thr = m + 3.0 * (sd if sd > pois else pois)
        out.append((w, s, n, m, thr, 1 if n >= 5 and n > thr else 0))
    return out


def ews_sormas_rules(c):
    cols = ["IsoWeek", "NCases", "BaselineMean", "Threshold", "Signal"]
    return cols, [(w, n, r6(m), r6(thr), sig) for w, s, n, m, thr, sig in _ears(c)]


def ews_lead_time(c):
    cols = ["FirstGenomicSignalWeek", "FirstReportedSignalWeek", "LeadDays"]
    sig = [s for w, s, n, m, thr, sg in _ears(c) if sg]
    gen = [r["WeekStart"] for r in c.t("GenomicEarlyWarningSignals", True) if r["Signal"]]
    if not sig or not gen:
        return cols, []
    return cols, [(min(gen), min(sig), days(min(gen), min(sig)))]


def season_incidence_overlay(c):
    cols = ["MonthOfYear", "SeasonFlag", "NCases", "NSequenced"]
    cs = {}
    for x in _reported(c):
        m = int(x["EpiDate"][5:7])
        cs[m] = cs.get(m, 0) + 1
    sq = {}
    for r in c.t("GenomicSequencingByPeriodPlace", True):
        m = int(r["Period"][5:7])
        sq[m] = sq.get(m, 0) + r["NSequenced"]
    sf = {}
    for r in c.date_map().values():
        m = int(r["DateKey"][5:7])
        sf[m] = max(sf.get(m, 0), int(r["SeasonFlag"]))
    return cols, [(m, sf.get(m), cs[m], sq.get(m, 0)) for m in sorted(cs)]


def dq_date_consistency(c):
    cols = ["RuleName", "NViolations", "NChecked"]
    cases = c.lassa_cases()
    rules = [("onset_after_report", "DateOfOnset", "DateOfReport", lambda a, b: a > b), ("sample_before_onset", "DateOfOnset", "DateSampleCollected", lambda a, b: b < a),
             ("sent_before_collected", "DateSampleCollected", "DateSentToLaboratory", lambda a, b: b < a),
             ("received_before_sent", "DateSentToLaboratory", "DateReceivedInTheLaboratory", lambda a, b: b < a),
             ("result_before_received", "DateReceivedInTheLaboratory", "PathogenTestDateResultReleased", lambda a, b: b < a)]
    rows = []
    for name, f1, f2, bad in rules:
        pairs = [(x[f1], x[f2]) for x in cases if x[f1] and x[f2]]
        rows.append((name, sum(1 for a, b in pairs if bad(a, b)), len(pairs)))
    return cols, rows


def dq_incidence_date_coverage(c):
    cols = ["NCases", "NInRange", "NOutOfRange"]
    dm = c.date_map()
    rep = _reported(c)
    inr = sum(1 for x in rep if x["EpiDate"] in dm)
    return cols, [(len(rep), inr, len(rep) - inr)]


# ---------------------------------------------------------------- methods that live outside SQL
def rt_cori(counts, si_mean=8.0, si_sd=4.0, window=4, prior_shape=1.0, prior_scale=5.0, step_days=7):
    """Cori-type sliding-window reproduction number from a regular incidence series (counts per `step_days`).

    Serial interval: discretised gamma with the given mean and sd (in days), integrated over each step. Posterior for R over the last `window` steps is gamma with
    shape = prior_shape + sum of cases, rate = 1/prior_scale + sum of the infectiousness. Returns [(index, median, lo95, hi95)] from the first step with a full window.
    This is a reference method, not a validated production estimator: use it to check another tool, and say which serial interval you used.
    """
    shape = (si_mean / si_sd) ** 2
    scale = si_sd ** 2 / si_mean

    def gcdf(x):
        return _gamma_cdf(x, shape, scale)
    n_lag = len(counts)
    w = []
    for s in range(1, n_lag + 1):
        a, b = (s - 1) * step_days, s * step_days
        w.append(max(gcdf(b) - gcdf(a), 0.0))
    tot = sum(w) or 1.0
    w = [x / tot for x in w]
    out = []
    for t in range(window, n_lag):
        lam = [sum(w[s - 1] * counts[u - s] for s in range(1, u + 1)) for u in range(n_lag)]
        num = sum(counts[u] for u in range(t - window + 1, t + 1))
        den = sum(lam[u] for u in range(t - window + 1, t + 1))
        if den <= 0:
            continue
        a_post, rate = prior_shape + num, 1.0 / prior_scale + den
        out.append((t, _gamma_ppf(0.5, a_post, 1.0 / rate), _gamma_ppf(0.025, a_post, 1.0 / rate), _gamma_ppf(0.975, a_post, 1.0 / rate)))
    return out


def _gamma_cdf(x, k, theta):
    return _reg_gamma_p(k, x / theta) if x > 0 else 0.0


def _reg_gamma_p(a, x):
    """Regularised lower incomplete gamma P(a, x) by series / continued fraction (Numerical Recipes style)."""
    if x <= 0:
        return 0.0
    gln = math.lgamma(a)
    if x < a + 1:
        ap, s, term = a, 1.0 / a, 1.0 / a
        for _ in range(500):
            ap += 1
            term *= x / ap
            s += term
            if abs(term) < abs(s) * 1e-14:
                break
        return s * math.exp(-x + a * math.log(x) - gln)
    b = x + 1 - a
    cc, dd = 1e300, 1 / b
    h = dd
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2
        dd = an * dd + b
        dd = 1e-300 if abs(dd) < 1e-300 else dd
        cc = b + an / cc
        cc = 1e-300 if abs(cc) < 1e-300 else cc
        dd = 1 / dd
        de = dd * cc
        h *= de
        if abs(de - 1) < 1e-14:
            break
    return 1 - math.exp(-x + a * math.log(x) - gln) * h


def _gamma_ppf(p, k, theta):
    lo, hi = 0.0, max(1.0, k * theta * 10)
    while _gamma_cdf(hi, k, theta) < p:
        hi *= 2
    for _ in range(200):
        mid = (lo + hi) / 2
        if _gamma_cdf(mid, k, theta) < p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def nowcast_counts(recent_counts, report_cdf):
    """Divide recent counts by the share already reported. recent_counts[i] is the count for the week i weeks before the latest (i = 0 is the latest);
    report_cdf[i] is the share of cases reported within i weeks of onset. Returns [(observed, nowcast)] (a point estimate; the interval needs a count model)."""
    return [(n, n / report_cdf[i] if report_cdf[i] > 0 else None) for i, n in enumerate(recent_counts)]


def poisson_upper(mean, alpha=0.05):
    """Smallest integer u with P(X > u) <= alpha for X ~ Poisson(mean): the exact upper limit of the expected range."""
    if mean <= 0:
        return 0
    term = math.exp(-mean)
    cum = term
    k = 0
    while 1 - cum > alpha and k < 100000:
        k += 1
        term *= mean / k
        cum += term
    return k


R.register({name: fn for name, fn in globals().items() if name in (
    "coverage_share_of_cases", "equity_sequencing_place", "cov_representativeness", "cov_by_outcome_class", "cov_by_onset_delay", "cov_by_lab", "desc_sequenced_vs_unsequenced",
    "own_rodent_exposure", "own_sormas_outcome", "clin_symptoms_by_label", "own_case_results", "dq_sormas_id_match", "time_onset_to_sample", "time_notification_delay",
    "lab_turnaround", "time_end_to_end_side_by_side", "reporting_delay_cdf", "lab_performance", "lab_concordance_pcr_seq", "incidence_series", "phase_by_place",
    "ews_sormas_rules", "ews_lead_time", "season_incidence_overlay", "dq_date_consistency", "dq_incidence_date_coverage")})
