"""Pure-Python reference implementation of every DAVT cookbook analytic (no pandas, no SQL).

For each executable recipe, `REFERENCE[recipe_id](ctx)` returns `(columns, rows)`: what the recipe's SQL must return on the self-check bundle.
Two independent implementations (this file and the SQL) that agree on a bundle with planted facts is the evidence that the SQL is right:
tests/test_davt_reference.py runs the ANSI SQL in SQLite and compares, and compares this reference with the planted truth.

The reference reads the in-memory bundle (genosuv/davt/selfcheck.py), not the SQLite database, and it re-implements the rules separately:
  * current rows = the newest public payload of each run (by GeneratedAt); older payloads are ignored
  * Suppressed rows are withheld (never zero); a Pooled row is not additive with the rows it absorbed
  * SORMAS: the current case = the latest ingested row of a CaseId, kept only if that row is not deleted and the disease is Lassa
  * percentiles use the nearest-rank rule, Wilson intervals use z = 1.96 (z squared 3.8416)
Floats are rounded to 6 decimals, like the SQL.
"""
from __future__ import annotations

import math

from . import selfcheck as SC

Z2 = 3.8416
Z = 1.96


def r6(x):
    return None if x is None else round(float(x), 6)


def wilson(x, n):
    """(lo, hi) Wilson 95 % interval for x of n, or (None, None) when n is 0."""
    if not n:
        return None, None
    p = x / n
    core = p * (1 - p) / n + Z2 / (4 * n * n)
    centre = p + Z2 / (2 * n)
    den = 1 + Z2 / n
    return (centre - Z * math.sqrt(core)) / den, (centre + Z * math.sqrt(core)) / den


def nr(vals, p):
    """Nearest-rank percentile, p in 1..100."""
    v = sorted(vals)
    return v[(p * len(v) + 99) // 100 - 1] if v else None


def ssum(vals):
    """SQL SUM: ignores NULLs, NULL when nothing is left."""
    v = [x for x in vals if x is not None]
    return sum(v) if v else None


class Ctx:
    """The bundle seen the way the SQL sees it."""

    def __init__(self, bundle):
        self.b = bundle
        self.envs = bundle["envelopes"]
        self.k = bundle["k"]
        pub = [e for e in self.envs.values() if e["PayloadKind"] == "PublicAggregate"]
        res = [e for e in self.envs.values() if e["PayloadKind"] == "RestrictedCaseLevel"]
        self.pub_all, self.res_all = pub, res
        self.pub_current = [self._newest(pub, run) for run in sorted({e["RunId"] for e in pub})]
        self.res_current = [self._newest(res, run) for run in sorted({e["RunId"] for e in res})]
        self.cases = bundle["sormas_cases"]
        self.tests = bundle["sormas_tests"]

    @staticmethod
    def _newest(envs, run):
        return max((e for e in envs if e["RunId"] == run), key=lambda e: e["GeneratedAt"])

    # payload tables (current rows only), optionally without withheld rows
    def t(self, name, visible=False):
        rows = []
        for e in self.pub_current:
            rows += [r for r in SC.rows_of(e, name) if SC._bad_row(name, r, e["KAnonymity"]) is None]
        return [r for r in rows if not r.get("Suppressed")] if visible else rows

    def r(self, name):
        rows = []
        for e in self.res_current:
            rows += SC.rows_of(e, name)
        return rows

    # SORMAS views
    def lassa_cases(self):
        latest = {}
        for c in self.cases:
            if c["Disease"] != "Lassa":
                continue
            if c["CaseId"] not in latest or c["IngestedAt"] > latest[c["CaseId"]]["IngestedAt"]:
                latest[c["CaseId"]] = c
        out = []
        for c in latest.values():
            if c["IsDeleted"]:
                continue
            c = dict(c)
            c["EpiDate"] = c["DateOfOnset"] or c["DateOfReport"]
            out.append(c)
        return sorted(out, key=lambda c: c["CaseId"])

    def lab_results(self):
        by = {}
        for i, t in enumerate(self.tests, 1):
            by.setdefault(t["CaseId"], []).append((i, t))
        out = {}
        for cid, lst in by.items():
            last = max(lst, key=lambda it: (it[1]["SampleDate"], it[0]))[1]
            pos = [t["SampleDate"] for _, t in lst if t["Result"] == "POSITIVE"]
            out[cid] = {"CaseId": cid, "LatestSampleDate": last["SampleDate"], "LabFacility": last["LabFacility"], "LatestResult": last["Result"], "ReceivedDate": last["ReceivedDate"],
                        "FirstPositiveSampleDate": min(pos) if pos else None}
        return out

    def date_map(self):
        m = {}
        for e in self.pub_current:
            for r in SC.rows_of(e, "GenomicDimDate"):
                m[r["DateKey"]] = r
        return m

    def place_map(self):
        m = {}
        for e in self.pub_current:
            for r in SC.rows_of(e, "GenomicDimPlace"):
                m[r["PlaceKey"]] = {"SormasKey": r["SormasName"].lower() if r["SormasName"] else None, "Zone": r["GeopoliticalZone"], "MatchStatus": r["MatchStatus"]}
        return m


def _grp(rows, *keys):
    g = {}
    for r in rows:
        g.setdefault(tuple(r[k] for k in keys), []).append(r)
    return g


# ================================================================= payload-only recipes
def run_summary(c):
    cols = ["RunId", "NSamples", "NSequenced", "NPass", "PassShare", "PassLo", "PassHi"]
    rows = []
    for r in sorted(c.t("GenomicRunSummary", True), key=lambda r: r["RunId"]):
        if r["NSequenced"] and r["NSequenced"] > 0:
            lo, hi = wilson(r["NPass"], r["NSequenced"])
            rows.append((r["RunId"], r["NSamples"], r["NSequenced"], r["NPass"], r6(r["NPass"] / r["NSequenced"]), r6(lo), r6(hi)))
    return cols, rows


def funnel_by_month(c):
    cols = ["Period", "NReceived", "NSequenced", "NGenomePass", "NLineage", "SequencedShare", "PassShare"]
    rows = []
    for (per,), rs in sorted(_grp(c.t("GenomicSampleFunnel"), "Period").items()):
        s = {st: ssum([r["NSamples"] for r in rs if r["Stage"] == st]) for st in ("received", "sequenced", "genome_pass", "lineage_assigned")}
        rows.append((per, s["received"], s["sequenced"], s["genome_pass"], s["lineage_assigned"],
                     r6(s["sequenced"] / s["received"]) if s["received"] else None, r6(s["genome_pass"] / s["sequenced"]) if s["sequenced"] else None))
    return cols, rows


def segment_quality(c):
    cols = ["Segment", "NGenomes", "NPass", "NPartial", "NFail", "PassShare", "PassLo", "PassHi"]
    rows = []
    for (seg,), rs in sorted(_grp(c.t("GenomicSegmentSummary", True), "Segment").items()):
        n, p = ssum([r["NGenomes"] for r in rs]), ssum([r["NPass"] for r in rs])
        lo, hi = wilson(p, n)
        rows.append((seg, n, p, ssum([r["NPartial"] for r in rs]), ssum([r["NFail"] for r in rs]), r6(p / n), r6(lo), r6(hi)))
    return cols, rows


def depth_bands(c):
    cols = ["Segment", "Breadth10xBand", "NGenomes", "ShareOfSegment"]
    g = _grp(c.t("GenomicDepthBands", True), "Segment", "Breadth10xBand")
    tot = {}
    for (seg, band), rs in g.items():
        tot[seg] = tot.get(seg, 0) + ssum([r["NGenomes"] for r in rs])
    rows = [(seg, band, ssum([r["NGenomes"] for r in rs]), r6(ssum([r["NGenomes"] for r in rs]) / tot[seg])) for (seg, band), rs in sorted(g.items())]
    return cols, rows


def qc_failure_reasons(c):
    cols = ["Reason", "NSamples", "Share"]
    g = _grp(c.t("GenomicQcFailureReasons", True), "Reason")
    tot = sum(ssum([r["NSamples"] for r in rs]) for rs in g.values())
    items = [(reason, ssum([r["NSamples"] for r in rs])) for (reason,), rs in g.items()]
    items.sort(key=lambda x: (-x[1], x[0]))
    return cols, [(a, b, r6(b / tot)) for a, b in items]


def pipeline_versions(c):
    cols = ["RunId", "Kind", "Component", "Version"]
    rows = [(r["RunId"], r["Kind"], r["Component"], r["Version"]) for r in c.t("GenomicPipelineVersions")]
    return cols, sorted(rows)


def provenance_footer(c):
    cols = ["RunId", "FooterText"]
    rows = []
    for run in sorted({e["RunId"] for e in c.pub_all}):
        e = c._newest(c.pub_all, run)
        rows.append((run, f"GenoSuv payload {e['PayloadId']} (schema {e['SchemaVersion']}; settings {e['ParamsHash'][:12]})"))
    return cols, rows


def payload_freshness(c):
    cols = ["RunId", "LastGeneratedAt", "DaysSince", "Late"]
    import datetime as dt
    rows = []
    for run in sorted({e["RunId"] for e in c.pub_all}):
        e = c._newest(c.pub_all, run)
        gen = dt.datetime.strptime(e["GeneratedAt"], "%Y-%m-%dT%H:%M:%SZ")
        days = int(round((dt.datetime(2026, 5, 15) - gen).total_seconds() / 86400))   # julianday difference rounded, like the SQL
        rows.append((run, e["GeneratedAt"], days, 1 if days > 35 else 0))
    return cols, rows


def payload_changes(c):
    cols = ["RunId", "TableName", "PrevRows", "NRows", "Delta"]
    rows = []
    for run in sorted({e["RunId"] for e in c.pub_all}):
        envs = sorted((e for e in c.pub_all if e["RunId"] == run), key=lambda e: e["GeneratedAt"])
        if len(envs) < 2:
            continue
        new, prev = envs[-1], envs[-2]
        for t in sorted(new["Tables"]):
            if t in prev["Tables"]:
                a, b = len(prev["Tables"][t]["Rows"]), len(new["Tables"][t]["Rows"])
                rows.append((run, t, a, b, b - a))
    return cols, rows


def catalog_status(c):
    cols = ["CatalogVersion", "Status", "NAnalytics"]
    g = _grp(c.t("GenomicCatalog"), "CatalogVersion", "Status")
    return cols, [(v, s, len(rs)) for (v, s), rs in sorted(g.items())]


def sormas_field_map(c):
    cols = ["AnalyticId", "Status", "SormasFields"]
    cat = c.t("GenomicCatalog")
    top = max(r["CatalogVersion"] for r in cat)
    rows = [(r["AnalyticId"], r["Status"], r["SormasFields"]) for r in cat if r["SormasFields"] is not None and r["CatalogVersion"] == top]
    return cols, sorted(rows)


def metadata_completeness(c):
    cols = ["Field", "NRecords", "ShareFilled", "BelowTarget"]
    rows = []
    for (f,), rs in sorted(_grp(c.t("GenomicMetadataCompleteness", True), "Field").items()):
        n = ssum([r["NRecords"] for r in rs])
        share = sum(r["NRecords"] * r["ShareFilled"] for r in rs) / n
        rows.append((f, n, r6(share), 1 if share < 0.8 else 0))
    return cols, rows


def snp_distance_distribution(c):
    cols = ["Segment", "Scope", "BinLabel", "NPairs", "ShareOfScope"]
    g = _grp(c.t("GenomicSnpDistanceDistribution", True), "Segment", "Scope", "BinLabel")
    tot, low = {}, {}
    for (seg, sc, b), rs in g.items():
        tot[(seg, sc)] = tot.get((seg, sc), 0) + ssum([r["NPairs"] for r in rs])
        low[(seg, sc, b)] = min(r["BinLow"] for r in rs)
    rows = []
    for (seg, sc, b), rs in sorted(g.items(), key=lambda kv: (kv[0][0], kv[0][1], low[kv[0]])):
        n = ssum([r["NPairs"] for r in rs])
        rows.append((seg, sc, b, n, r6(n / tot[(seg, sc)])))
    return cols, rows


def cluster_sizes(c):
    cols = ["Segment", "SizeBand", "NGenomes", "NClusters", "ShareOfGenomes"]
    g = _grp(c.t("GenomicClusterSummary", True), "Segment", "SizeBand")
    tot = {}
    for (seg, band), rs in g.items():
        tot[seg] = tot.get(seg, 0) + ssum([r["NGenomes"] for r in rs])
    return cols, [(seg, band, ssum([r["NGenomes"] for r in rs]), ssum([r["NClusters"] for r in rs]), r6(ssum([r["NGenomes"] for r in rs]) / tot[seg]))
                  for (seg, band), rs in sorted(g.items())]


def migration_top_routes(c):
    cols = ["RunId", "Segment", "RankNo", "FromPlace", "ToPlace", "ExpectedChanges"]
    rows = []
    for e in c.pub_current:
        rs = [r for r in SC.rows_of(e, "GenomicPhylogeographyTransitions") if not r["Suppressed"]]
        for (seg,), g in sorted(_grp(rs, "Segment").items()):
            g.sort(key=lambda r: (-r["ExpectedChanges"], r["FromPlace"], r["ToPlace"]))
            for i, r in enumerate(g[:3], 1):
                rows.append((e["RunId"], seg, i, r["FromPlace"], r["ToPlace"], r["ExpectedChanges"]))
    return cols, sorted(rows, key=lambda x: (x[0], x[1], x[2]))


def lineage_by_month(c):
    cols = ["Period", "Label", "NGenomes", "PeriodTotal", "Share"]
    g = _grp(c.t("GenomicLineageByPeriod", True), "Period", "Label")
    tot = {}
    for (per, lab), rs in g.items():
        tot[per] = tot.get(per, 0) + ssum([r["NGenomes"] for r in rs])
    return cols, [(per, lab, ssum([r["NGenomes"] for r in rs]), tot[per], r6(ssum([r["NGenomes"] for r in rs]) / tot[per])) for (per, lab), rs in sorted(g.items())]


def lineage_by_zone(c):
    cols = ["Zone", "Label", "NGenomes"]
    pm = c.place_map()
    g = {}
    for r in c.t("GenomicLineageByPeriod", True):
        zone = (pm.get(r["Place"]) or {}).get("Zone") or "Pooled or unmatched"
        g[(zone, r["Label"])] = g.get((zone, r["Label"]), 0) + r["NGenomes"]
    return cols, [(z, lab, n) for (z, lab), n in sorted(g.items())]


def lineage_growth(c):
    cols = ["Label", "GrowthRatePerYear", "Lo95", "Hi95", "NGenomes", "Reading"]
    rows = []
    for r in sorted(c.t("GenomicGrowthRates", True), key=lambda r: r["Label"]):
        if r["NGenomes"] >= r["MinN"]:
            rd = "interval above zero" if r["Lo95"] > 0 else "interval below zero" if r["Hi95"] < 0 else "interval includes zero"
            rows.append((r["Label"], r["GrowthRatePerYear"], r["Lo95"], r["Hi95"], r["NGenomes"], rd))
    return cols, rows


def first_detection(c):
    cols = ["Place", "Label", "FirstPeriod"]
    rs = [r for r in c.t("GenomicLineageByPeriod", True) if not r["Pooled"] and r["NGenomes"] > 0]
    return cols, [(pl, lab, min(r["Period"] for r in g)) for (pl, lab), g in sorted(_grp(rs, "Place", "Label").items())]


def rt_latest(c):
    cols = ["Place", "Basis", "WindowEnd", "Rt", "RtLo95", "RtHi95", "Provisional", "Reading"]
    rows = []
    for e in c.pub_current:
        rs = [r for r in SC.rows_of(e, "GenomicRtEstimates") if not r["Suppressed"]]
        for (pl, basis), g in _grp(rs, "Place", "Basis").items():
            r = max(g, key=lambda r: r["WindowEnd"])
            rd = "interval above 1" if r["RtLo95"] > 1 else "interval below 1" if r["RtHi95"] < 1 else "interval includes 1"
            rows.append((pl, basis, r["WindowEnd"], r["Rt"], r["RtLo95"], r["RtHi95"], int(r["Provisional"]) if r["Provisional"] is not None else None, rd))
    return cols, sorted(rows, key=lambda x: (x[0], x[1]))


def ews_signals(c):
    cols = ["Place", "WeekStart", "Method", "Observed", "UpperLimit", "Signal"]
    rs = c.t("GenomicEarlyWarningSignals", True)
    rs.sort(key=lambda r: (r["Place"], r["Method"]))
    rs.sort(key=lambda r: r["WeekStart"], reverse=True)
    return cols, [(r["Place"], r["WeekStart"], r["Method"], r["Observed"], r["UpperLimit"], int(r["Signal"])) for r in rs]


def demographics_age_sex(c):
    cols = ["AgeBand", "Sex", "NSequenced", "Share"]
    g = _grp(c.t("GenomicSequencedDemographics", True), "AgeBand", "Sex")
    tot = sum(ssum([r["NSequenced"] for r in rs]) for rs in g.values())
    return cols, [(a, s, ssum([r["NSequenced"] for r in rs]), r6(ssum([r["NSequenced"] for r in rs]) / tot)) for (a, s), rs in sorted(g.items())]


def variant_frequency(c):
    cols = ["Period", "Variant", "NGenomes", "NCarriers", "Frequency", "Lo95", "Hi95"]
    rows = []
    for (per, var), rs in _grp([r for r in c.t("GenomicVariantFrequencyByPeriod", True) if r["NGenomes"] and r["NGenomes"] > 0], "Period", "Variant").items():
        n, k = ssum([r["NGenomes"] for r in rs]), ssum([r["NCarriers"] for r in rs])
        lo, hi = wilson(k, n)
        rows.append((per, var, n, k, r6(k / n), r6(lo), r6(hi)))
    return cols, sorted(rows, key=lambda x: (x[1], x[0]))


def diversity_divergence(c):
    cols = ["Segment", "GroupLabel", "NGenomes", "PiPerSite", "TajimasD", "MedianContainment"]
    div = {}
    for e in c.pub_current:
        for r in SC.rows_of(e, "GenomicDivergenceFromReference"):
            div[(e["RunId"], r["Segment"], r["Label"])] = r["MedianContainment"]
    rows = []
    for e in c.pub_current:
        for r in SC.rows_of(e, "GenomicDiversityByGroup"):
            if not r["Suppressed"]:
                rows.append((r["Segment"], r["GroupLabel"], r["NGenomes"], r["PiPerSite"], r["TajimasD"], div.get((e["RunId"], r["Segment"], r["GroupLabel"]))))
    return cols, sorted(rows, key=lambda x: (x[0], x[1]))


def outcomes_by_lineage(c):
    cols = ["Label", "NKnown", "NDied", "DiedShare", "DiedLo", "DiedHi", "UnknownShare"]
    rows = []
    for (lab,), rs in sorted(_grp(c.t("GenomicOutcomeByLineage", True), "Label").items()):
        known = ssum([r["NGenomes"] for r in rs if r["Outcome"] != "Unknown"])
        died = ssum([r["NGenomes"] for r in rs if r["Outcome"] == "Died"])
        unk = ssum([r["NGenomes"] for r in rs if r["Outcome"] == "Unknown"])
        allv = ssum([r["NGenomes"] for r in rs])
        if known:
            lo, hi = wilson(died or 0, known)
            rows.append((lab, known, died, r6((died or 0) / known), r6(lo), r6(hi), r6((unk or 0) / allv)))
    return cols, rows


def negatives_summary(c):
    cols = ["Call", "NSamples", "ControlPresent"]
    return cols, [(call, ssum([r["NSamples"] for r in rs]), max(int(r["ControlPresent"]) for r in rs)) for (call,), rs in sorted(_grp(c.t("GenomicNegativesAuditSummary", True), "Call").items())]


def evolution_screens(c):
    cols = ["Screen", "Result", "NTested", "NResult", "Share"]
    rows = []
    for (s, res), rs in sorted(_grp([r for r in c.t("GenomicEvolutionScreenSummary", True) if r["NTested"] and r["NTested"] > 0], "Screen", "Result").items()):
        n, k = ssum([r["NTested"] for r in rs]), ssum([r["NResult"] for r in rs])
        rows.append((s, res, n, k, r6(k / n)))
    return cols, rows


def ct_by_lineage(c):
    cols = ["Target", "Label", "CtBand", "NGenomes", "ShareOfLabel"]
    g = _grp(c.t("GenomicCtBandByLineage", True), "Target", "Label", "CtBand")
    tot = {}
    for (t, lab, b), rs in g.items():
        tot[(t, lab)] = tot.get((t, lab), 0) + ssum([r["NGenomes"] for r in rs])
    return cols, [(t, lab, b, ssum([r["NGenomes"] for r in rs]), r6(ssum([r["NGenomes"] for r in rs]) / tot[(t, lab)])) for (t, lab, b), rs in sorted(g.items())]


def turnaround_end_to_end(c):
    cols = ["Stage", "NMonths", "TotalSamples", "ApproxMedianDays", "MaxP90Days"]
    rows = []
    for (st,), rs in sorted(_grp([r for r in c.t("GenomicTurnaroundStages", True) if r["NSamples"] and r["NSamples"] > 0], "Stage").items()):
        n = sum(r["NSamples"] for r in rs)
        rows.append((st, len(rs), n, r6(sum(r["NSamples"] * r["MedianDays"] for r in rs) / n), max(r["P90Days"] for r in rs)))
    return cols, rows


def _season_by_month(c):
    s = {}
    for r in c.t("GenomicDimDate"):
        s[r["Month"]] = max(s.get(r["Month"], 0), int(r["SeasonFlag"]))
    return s


def seasonality_sequenced(c):
    cols = ["SeasonFlag", "NMonths", "NSequenced", "MeanPerMonth"]
    s = _season_by_month(c)
    m = {}
    for r in c.t("GenomicSequencingByPeriodPlace", True):
        m[r["Period"]] = m.get(r["Period"], 0) + r["NSequenced"]
    g = {}
    for per, n in m.items():
        if per in s:
            a = g.setdefault(s[per], [0, 0])
            a[0] += 1
            a[1] += n
    return cols, [(f, a[0], a[1], r6(a[1] / a[0])) for f, a in sorted(g.items())]


def seasonality_lineage(c):
    cols = ["SeasonFlag", "Label", "NGenomes", "ShareInSeason"]
    s = _season_by_month(c)
    g = {}
    for r in c.t("GenomicLineageByPeriod", True):
        if r["Period"] in s:
            g[(s[r["Period"]], r["Label"])] = g.get((s[r["Period"]], r["Label"]), 0) + r["NGenomes"]
    tot = {}
    for (f, lab), n in g.items():
        tot[f] = tot.get(f, 0) + n
    return cols, [(f, lab, n, r6(n / tot[f])) for (f, lab), n in sorted(g.items())]


def dq_reconciliation(c):
    cols = ["CheckKind", "Detail", "Value"]
    rows = [("failed_check", r["CheckId"], 1) for r in c.t("GenomicDataQualityChecks") if r["Result"] == "fail"]
    lin, seq = {}, {}
    for r in c.t("GenomicLineageByPeriod", True):
        lin[r["Period"]] = lin.get(r["Period"], 0) + r["NGenomes"]
    for r in c.t("GenomicSequencingByPeriodPlace", True):
        seq[r["Period"]] = seq.get(r["Period"], 0) + r["NSequenced"]
    rows += [("month_difference", p, lin[p] - seq[p]) for p in sorted(lin) if p in seq and lin[p] != seq[p]]
    return cols, sorted(rows, key=lambda x: (x[0], x[1]))


def suppression_transparency(c):
    cols = ["TableName", "Rule", "NCellsPooled", "NCellsSuppressed", "KAnonymity"]
    return cols, [(t, ru, ssum([r["NCellsPooled"] for r in rs]), ssum([r["NCellsSuppressed"] for r in rs]), max(r["KAnonymity"] for r in rs))
                  for (t, ru), rs in sorted(_grp(c.t("GenomicSuppressionReport"), "TableName", "Rule").items())]


def unmatched_places(c):
    cols = ["Issue", "Place", "NCases"]
    pm = c.place_map()
    rows = [("genomic_unmatched", k, None) for k, v in pm.items() if v["MatchStatus"] == "unmatched"]
    keys = {v["SormasKey"] for v in pm.values() if v["SormasKey"]}
    g = {}
    for case in c.lassa_cases():
        low = case["ResponsibleRegion"].lower()
        if low not in keys and case["CaseClassification"] != "NOT_A_CASE":
            g.setdefault(low, [case["ResponsibleRegion"], 0])
            g[low][1] += 1
    rows += [("sormas_without_genomic", v[0], v[1]) for v in g.values()]
    return cols, sorted(rows, key=lambda x: (x[0], x[1]))


def qc_failed_log(c):
    cols = ["CollectionMonth", "Lineage", "NFailed"]
    g = {}
    for r in c.r("GenomicCaseResults"):
        if r["GenomeStatus"] == "FAIL":
            k = (r["CollectionMonth"], r["Lineage"] or "none")
            g[k] = g.get(k, 0) + 1
    return cols, sorted((a, b, n) for (a, b), n in g.items())


REFERENCE = {name: fn for name, fn in list(globals().items()) if callable(fn) and not name.startswith("_") and name in (
    "run_summary", "funnel_by_month", "segment_quality", "depth_bands", "qc_failure_reasons", "pipeline_versions", "provenance_footer", "payload_freshness", "payload_changes",
    "catalog_status", "sormas_field_map", "metadata_completeness", "snp_distance_distribution", "cluster_sizes", "migration_top_routes", "lineage_by_month", "lineage_by_zone",
    "lineage_growth", "first_detection", "rt_latest", "ews_signals", "demographics_age_sex", "variant_frequency", "diversity_divergence", "outcomes_by_lineage",
    "negatives_summary", "evolution_screens", "ct_by_lineage", "turnaround_end_to_end", "seasonality_sequenced", "seasonality_lineage", "dq_reconciliation",
    "suppression_transparency", "unmatched_places", "qc_failed_log")}


def register(fns: dict):
    REFERENCE.update(fns)


def run_all(bundle) -> dict:
    """{recipe_id: (columns, rows)} for every reference function (loads the SORMAS-side references when present)."""
    try:
        from . import reference_sormas  # noqa: F401  (registers its functions)
    except ImportError:
        pass
    ctx = Ctx(bundle)
    return {rid: fn(ctx) for rid, fn in REFERENCE.items()}
