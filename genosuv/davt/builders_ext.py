"""More DAVT tables: dimensions, week/funnel/turnaround/Ct/age-sex/outcome/variant/distance/growth/divergence/depth/assay/negatives/evolution/dated-tree facts,
and the reconciliation checks. Same rules as builders.py: build only when the inputs exist, small cells pooled or withheld, nothing identifying."""
from __future__ import annotations

import datetime as dt
import re
import statistics
from collections import Counter, defaultdict

import numpy as np

from ..core.dates import iso_date
from ..dashboard import common as D
from .. import distances, genomes, seqio
from . import builders as B, contract as C

AGE = B.AGE_BANDS
CT_BANDS = [(0, 20, "<20"), (20, 25, "20-24"), (25, 30, "25-29"), (30, 1000, "30+")]
SNP_BINS = [(0, 0, "0"), (1, 1, "1"), (2, 3, "2-3"), (4, 7, "4-7"), (8, 15, "8-15"), (16, 31, "16-31"), (32, None, "32+")]
GROWTH_MIN_N, GROWTH_MIN_PERIODS = 30, 4
MAX_DIST_GENOMES = 1500
DIED = re.compile(r"dead|died|death|fatal|deceased|\bdie", re.I)
LIVED = re.compile(r"alive|surviv|recover|discharg|cured", re.I)


def _date(s):
    return iso_date(s)


def _row(**kw):
    return B._row(**kw)


# ---------------------------------------------------------------- calendar helpers
def iso_week(d: dt.date) -> tuple:
    y, w, _ = d.isocalendar()
    return f"{y}-W{w:02d}", d - dt.timedelta(days=d.weekday())


def _mmwr_start(year: int) -> dt.date:
    j = dt.date(year, 1, 1)
    dow = (j.weekday() + 1) % 7                # Sunday = 0
    return j - dt.timedelta(days=dow) if dow <= 3 else j + dt.timedelta(days=7 - dow)


def sunday_week(d: dt.date) -> tuple:
    """Sunday-start (MMWR / WHO style) epidemiological week: week 1 is the first week with at least four days in the year."""
    for y in (d.year + 1, d.year, d.year - 1):
        s = _mmwr_start(y)
        if d >= s:
            return f"{y}-SW{(d - s).days // 7 + 1:02d}", s + dt.timedelta(days=7 * ((d - s).days // 7))
    raise ValueError(d)


# ---------------------------------------------------------------- dimensions
def dim_place(c: B.Ctx):
    seq = c.sequenced()
    cnt = Counter(c.place(r) for r in seq if c.month(r))
    if not cnt:
        return c.skip("GenomicDimPlace", "no places with a collection month")
    kept, pooled, _ = D.pool_small(dict(cnt), c.k)
    state_of = {}
    for r in seq:
        state_of.setdefault(c.place(r), str(r.get("state", "")).strip())
    rows = []
    for p in sorted(kept):
        if c.geo == "lga":
            parent = D.canon_state(state_of.get(p, ""))
            from .. import geoval
            ref = geoval.reference()
            sormas_state = next((s for s in ref if geoval.norm(s) == geoval.norm(parent)), None) if parent else None
            hit = next((l for l in ref.get(sormas_state, {}) if geoval.norm(l) == geoval.norm(p)), None) if sormas_state else None
            if ref:
                rows.append({"PlaceKey": p, "PlaceLevel": "lga", "ParentState": parent, "GeopoliticalZone": D.zone_of(parent) if parent else None,
                             "SormasName": hit, "MatchStatus": "matched" if hit else "unmatched",
                             "MatchRule": "LGA name equals a SORMAS district of its state (list read from DAVT's SecureNigeria)." if hit
                             else "Not a SORMAS district of this state: correct it in the sample sheet, or map it by hand."})
                continue
            rows.append({"PlaceKey": p, "PlaceLevel": "lga", "ParentState": parent, "GeopoliticalZone": D.zone_of(parent) if parent else None,
                         "SormasName": p if p != "Unknown" else None, "MatchStatus": "matched" if parent and p != "Unknown" else "unmatched",
                         "MatchRule": "District name compared case-insensitively with SORMAS ResponsibleDistrict after trimming; GenoSuv holds no SORMAS district list, so DAVT must confirm the match."})
        else:
            st = D.canon_state(p)
            rows.append({"PlaceKey": p, "PlaceLevel": "state", "ParentState": None, "GeopoliticalZone": D.zone_of(st) if st else None, "SormasName": st,
                         "MatchStatus": "matched" if st else "unmatched",
                         "MatchRule": "Recognised Nigerian state name (without the word State; Abuja variants become FCT) compared case-insensitively with SORMAS ResponsibleRegion." if st
                         else "Not a recognised state name: map it by hand to a SORMAS ResponsibleRegion value."})
    if pooled >= c.k:
        rows.append({"PlaceKey": "Other places", "PlaceLevel": "lga" if c.geo == "lga" else "state", "ParentState": None, "GeopoliticalZone": None, "SormasName": None,
                     "MatchStatus": "pooled", "MatchRule": "Several small places pooled for disclosure control; cannot be matched to SORMAS."})
    return rows


def dim_date(c: B.Ctx):
    months = sorted(m for m in (c.month(r) for r in c.all_rows) if m)
    if not months:
        return c.skip("GenomicDimDate", "no collection months")
    lo = dt.date(int(months[0][:4]), int(months[0][5:7]), 1)
    ly, lm = int(months[-1][:4]), int(months[-1][5:7])
    hi = (dt.date(ly + (lm == 12), lm % 12 + 1, 1)) - dt.timedelta(days=1)
    season = {int(x) for x in re.findall(r"\d+", str(c.R.params.get("dashboard_season_months") or "12,1,2,3")) if 1 <= int(x) <= 12}
    rows, d = [], lo - dt.timedelta(days=7)
    while d <= hi + dt.timedelta(days=7):
        iw, iws = iso_week(d)
        sw, sws = sunday_week(d)
        rows.append({"DateKey": d.isoformat(), "Year": d.year, "Quarter": f"{d.year}-Q{(d.month - 1) // 3 + 1}", "Month": f"{d.year}-{d.month:02d}", "IsoWeek": iw,
                     "IsoWeekStart": iws.isoformat(), "EpiWeekSun": sw, "EpiWeekSunStart": sws.isoformat(), "DayOfWeekIso": d.isoweekday(), "SeasonFlag": d.month in season,
                     "InDataRange": lo <= d <= hi})
        d += dt.timedelta(days=1)
    return rows


def dim_lineage(c: B.Ctx):
    f = c.label_field
    cnt = Counter(str(r.get(f)).strip() for r in c.sequenced() if not D.blank(r.get(f)))
    if not cnt:
        return c.skip("GenomicDimLineage", "no lineage or reference-group labels")
    kept, pooled, _ = D.pool_small(dict(cnt), c.k)
    src = Counter(str(r.get("lineage_source") or r.get("lineage_label_source") or "") for r in c.sequenced() if not D.blank(r.get(f)))
    source = (src.most_common(1)[0][0] or None) if src else None
    rows = [{"Label": lab, "LabelKind": "lineage" if c.curated else "reference_group", "IsCuratedLineage": c.curated,
             "Definition": ("Curated lineage designation (curated panel or Nextclade)." if c.curated else "Nearest-reference group from the k-mer screen: a clustering label, NOT a lineage."),
             "Source": source, "ParentGroup": None} for lab in sorted(kept)]
    rows.append({"Label": "Other", "LabelKind": "pooled", "IsCuratedLineage": False, "Definition": "Small labels pooled for disclosure control (within a month and place or a Ct or age band).", "Source": None, "ParentGroup": None})
    return rows


def dim_segment(c: B.Ctx):
    return [{"Segment": s["id"], "SegmentName": s.get("name") or s["id"], "ExpectedLength": int(s.get("expected_length") or 0),
             "MinLength": s.get("min_length"), "MaxLength": s.get("max_length"), "Genes": ";".join(s.get("genes") or []) or None} for s in c.R.profile.segments]


def dim_lab(c: B.Ctx):
    name = str(c.R.params.get("lab_name") or "").strip()
    return [{"LabKey": "LAB01", "LabName": name or None, "Role": "sequencing", "Anonymised": not name}]


def dim_assay(c: B.Ctx):
    rs = c.R.tsv("09_assays/assay_oligo_mismatches.tsv")
    if not rs:
        return c.skip("GenomicDimAssay", "no assay results (09_assays; supply an assay table)")
    seen = {}
    for r in rs:
        key = (r.get("assay", ""), r.get("oligo", ""))
        if key[0] and key[1]:
            seen.setdefault(key, {"AssayName": key[0], "OligoId": key[1], "OligoRole": r.get("role") or None, "TargetSegment": r.get("segment") or None})
    return list(seen.values()) or c.skip("GenomicDimAssay", "no oligos found")


# ---------------------------------------------------------------- facts
def lineage_by_week_place(c: B.Ctx):
    f = c.label_field
    data: dict = defaultdict(lambda: defaultdict(Counter))
    wk_start = {}
    for r in c.sequenced():
        d, lab = _date(r.get("collection_date")), r.get(f)
        if d is None or D.blank(lab) or not re.match(r"^\d{4}-\d{2}-\d{2}", str(r.get("collection_date"))):
            continue
        iw, ws = iso_week(d)
        wk_start[iw] = ws
        data[iw][c.place(r)][str(lab).strip()] += 1
    if not data:
        return c.skip("GenomicLineageByWeekPlace", "no full collection dates or no lineage labels")
    rows = []
    for wk in sorted(data):
        comp, _ = D.compose({p: dict(v) for p, v in data[wk].items()}, c.k)
        total = sum(sum(v.values()) for v in data[wk].values())
        shown = 0
        for g in comp:
            shown += g["total"]
            for lab, n in sorted(g["parts"].items(), key=lambda t: (-t[1], t[0])):
                pooled = bool(g["pooled"]) or lab == "Other"
                rows.append(_row(IsoWeek=wk, WeekStart=wk_start[wk].isoformat(), Place=g["group"], Label=lab, LabelIsLineage=c.curated, NGenomes=n, Pooled=pooled,
                                 Caveat="Weekly counts are small and mostly pooled; use the monthly table for trends."))
                if pooled:
                    c.pooled("GenomicLineageByWeekPlace")
        if total - shown > 0:
            rows.append(B._withheld_row(IsoWeek=wk, WeekStart=wk_start[wk].isoformat(), Place="Withheld", Label=None, LabelIsLineage=c.curated, NGenomes=None, Pooled=False,
                                        Caveat="A small remainder for this week was withheld."))
            c.withheld("GenomicLineageByWeekPlace")
    return B._dedupe(rows, ("IsoWeek", "Place", "Label"))


def sample_funnel(c: B.Ctx):
    allr = c.all_rows
    f = c.label_field
    if not allr:
        return c.skip("GenomicSampleFunnel", "no sample table")
    stages = ("received", "sequenced", "genome_pass", "lineage_assigned")
    cnt: dict = defaultdict(Counter)
    for r in allr:
        m = c.month(r)
        if not m:
            continue
        seq = str(r.get("genome_status", "")).upper() not in ("NOT_SEQUENCED", "") and bool(r.get("sample_id"))
        cnt[m]["received"] += 1
        if seq:
            cnt[m]["sequenced"] += 1
            if str(r.get("genome_status", "")).upper() in B.STATUS_PASS:
                cnt[m]["genome_pass"] += 1
            if not D.blank(r.get(f)):
                cnt[m]["lineage_assigned"] += 1
    rows = []
    for m in sorted(cnt):
        prev, ok_chain = None, True
        for s in stages:
            n = cnt[m][s]
            show = ok_chain and n >= c.k and (prev is None or prev - n == 0 or prev - n >= c.k)
            if not show:
                ok_chain = False
                if n or prev:
                    rows.append(B._withheld_row(Period=m, Stage=s, NSamples=None, Caveat="Withheld: this stage or the step before it holds fewer than k samples."))
                    c.withheld("GenomicSampleFunnel")
                continue
            rows.append(_row(Period=m, Stage=s, NSamples=n, Caveat="A stage is listed only when GenoSuv has the information; 'deposited' needs a submission package."))
            prev = n
    return rows or c.skip("GenomicSampleFunnel", "no collection months")


def turnaround_stages(c: B.Ctx):
    pairs = (("onset_to_collection", "onset_date", "collection_date"), ("collection_to_sequencing", "collection_date", "sequencing_date"), ("onset_to_sequencing", "onset_date", "sequencing_date"))
    data: dict = defaultdict(list)
    for r in c.sequenced():
        m = c.month(r)
        if not m:
            continue
        for st, a, b in pairs:
            da, db = _date(r.get(a)), _date(r.get(b))
            if da and db and 0 <= (db - da).days <= 365:
                data[(m, st)].append((db - da).days)
    if not data:
        return c.skip("GenomicTurnaroundStages", "no pairs of recorded dates (onset, collection, sequencing)")
    rows = []
    for (m, st), v in sorted(data.items()):
        if len(v) < c.k:
            rows.append(B._withheld_row(Period=m, Stage=st, NSamples=None, MedianDays=None, P90Days=None, Caveat="Fewer than k samples with both dates."))
            c.withheld("GenomicTurnaroundStages")
        else:
            rows.append(_row(Period=m, Stage=st, NSamples=len(v), MedianDays=float(np.median(v)), P90Days=float(np.percentile(v, 90)),
                             Caveat="Between recorded dates; missing or impossible dates are dropped, not guessed."))
    return rows


def _compose_rows(c, table, by_group, make, other_group, total_true):
    comp, _ = D.compose(by_group, c.k, other_group=other_group, other_cat="Other")
    rows, shown = [], 0
    for g in comp:
        shown += g["total"]
        for cat, n in sorted(g["parts"].items(), key=lambda t: (-t[1], t[0])):
            pooled = bool(g["pooled"]) or cat == "Other"
            rows.append(make(g["group"], cat, n, pooled))
            if pooled:
                c.pooled(table)
    return rows, total_true - shown


def ct_band_by_lineage(c: B.Ctx):
    f = c.label_field
    rows = []
    for tgt, col in (("GPC", "ct_gpc"), ("L", "ct_l")):
        by_group: dict = defaultdict(Counter)
        true = 0
        for r in c.sequenced():
            v, lab = D.num(r.get(col)), r.get(f)
            if v is None or D.blank(lab) or v <= 0:
                continue
            band = next(n for lo, hi, n in CT_BANDS if lo <= v < hi)
            by_group[band][str(lab).strip()] += 1
            true += 1
        if not true:
            continue
        got, rest = _compose_rows(c, "GenomicCtBandByLineage", {b: dict(v) for b, v in by_group.items()}, lambda g, cat, n, pooled: _row(
            Target=tgt, CtBand=g, Label=cat, LabelIsLineage=c.curated, NGenomes=n, Pooled=pooled, Caveat="Ct is not comparable across assays and laboratories."), "Other Ct bands", true)
        rows += got
        if rest > 0:
            rows.append(B._withheld_row(Target=tgt, CtBand="Withheld", Label=None, LabelIsLineage=c.curated, NGenomes=None, Pooled=False, Caveat="A small remainder was withheld."))
            c.withheld("GenomicCtBandByLineage")
    return B._dedupe(rows, ("Target", "CtBand", "Label")) or c.skip("GenomicCtBandByLineage", "no Ct values with a lineage label")


def age_sex_band_by_lineage(c: B.Ctx):
    f = c.label_field
    by_group: dict = defaultdict(Counter)
    true = 0
    for r in c.sequenced():
        lab = r.get(f)
        if D.blank(lab) or (D.blank(r.get("age")) and D.blank(r.get("sex"))):
            continue
        sx = str(r.get("sex", "")).strip().capitalize()
        sx = sx if sx in ("Male", "Female") else "Unknown"
        by_group[f"{B._age_band(r.get('age'))}|{sx}"][str(lab).strip()] += 1
        true += 1
    if not true:
        return c.skip("GenomicAgeSexBandByLineage", "no age or sex with a lineage label")

    def make(g, cat, n, pooled):
        a, _, s = g.partition("|")
        return _row(AgeBand=a, Sex=s or "All", Label=cat, LabelIsLineage=c.curated, NGenomes=n, Pooled=pooled, Caveat="Sequenced samples only.")

    rows, rest = _compose_rows(c, "GenomicAgeSexBandByLineage", {g: dict(v) for g, v in by_group.items()}, make, "Other age bands", true)
    if rest > 0:
        rows.append(B._withheld_row(AgeBand="Withheld", Sex="All", Label=None, LabelIsLineage=c.curated, NGenomes=None, Pooled=False, Caveat="A small remainder was withheld."))
        c.withheld("GenomicAgeSexBandByLineage")
    return B._dedupe(rows, ("AgeBand", "Sex", "Label"))


def _outcome(v) -> str:
    s = str(v or "")
    return "Died" if DIED.search(s) else "Survived" if LIVED.search(s) else "Unknown"


def outcome_by_lineage(c: B.Ctx):
    f = c.label_field
    if not any(not D.blank(r.get("outcome")) for r in c.sequenced()):
        return c.skip("GenomicOutcomeByLineage", "no outcome in the sample table")
    by_group: dict = defaultdict(Counter)
    true = 0
    for r in c.sequenced():
        lab = r.get(f)
        if D.blank(lab):
            continue
        by_group[str(lab).strip()][_outcome(r.get("outcome"))] += 1
        true += 1
    comp, _ = D.compose({g: dict(v) for g, v in by_group.items()}, c.k, other_group="Other", other_cat="Other")
    rows, shown = [], 0
    for g in comp:
        tot = g["total"]
        shown += tot
        members = [m for m in by_group if m not in {x["group"] for x in comp if not x["pooled"]}] if g["pooled"] else [g["group"]]
        unk = sum(by_group[m].get("Unknown", 0) for m in members)
        hide = (0 < unk < c.k) or (0 < tot - unk < c.k)
        for cat, n in sorted(g["parts"].items(), key=lambda t: (-t[1], t[0])):
            pooled = bool(g["pooled"]) or cat == "Other"
            rows.append(_row(Label=g["group"], LabelIsLineage=c.curated, Outcome=cat, NGenomes=n, OutcomeUnknownShare=None if hide else round(unk / tot, 4), Pooled=pooled, Suppressed=hide,
                             Caveat="Outcome among sequenced samples is not a case fatality rate."))
            if pooled:
                c.pooled("GenomicOutcomeByLineage")
    if true - shown > 0:
        rows.append(B._withheld_row(Label="Withheld", LabelIsLineage=c.curated, Outcome="Unknown", NGenomes=None, OutcomeUnknownShare=None, Pooled=False, Caveat="A small remainder was withheld."))
        c.withheld("GenomicOutcomeByLineage")
    return B._dedupe(rows, ("Label", "Outcome")) or c.skip("GenomicOutcomeByLineage", "no labelled samples")


def variant_frequency(c: B.Ctx):
    mut = c.R.tsv("10_gpc/gpc_mutations.tsv")
    if not mut:
        return c.skip("GenomicVariantFrequencyByPeriod", "no gpc_mutations.tsv (10_gpc)")
    summ = c.R.tsv("10_gpc/gpc_summary.tsv")
    seq_ids = {r["sample_id"]: c.month(r) for r in c.sequenced() if c.month(r)}
    assessed = {r["sample"] for r in summ if r.get("sample") in seq_ids} if summ else {s for s in (m.get("sample") for m in mut) if s in seq_ids}
    denom = Counter(D.period_of(seq_ids[s], "quarter") for s in assessed)
    carriers: dict = defaultdict(set)
    for m in mut:
        s = m.get("sample", "")
        if s in assessed and m.get("type", "sub") == "sub" and m.get("ref") and m.get("alt") and str(m.get("pos", "")).isdigit():
            carriers[(int(m["pos"]), m["ref"], m["alt"])].add(s)
    prof = c.R.profile
    gene = "GPC" if getattr(prof, "id", "") == "lassa" else str((prof.antigen or {}).get("gene") or "gene of interest")
    numbering = "1-based position in the reference protein of the pathogen profile (or the user's reference protein), counted from the first methionine of the precursor"
    rows, dropped = [], 0
    for (pos, ref, alt), ss in sorted(carriers.items()):
        if len(ss) < c.k:
            dropped += 1
            continue
        per_q = Counter(D.period_of(seq_ids[s], "quarter") for s in ss)
        for q in sorted(denom):
            n, nc = denom[q], per_q.get(q, 0)
            base = {"Period": q, "Gene": gene, "Position": pos, "RefAa": ref, "AltAa": alt, "Variant": f"{ref}{pos}{alt}", "ProteinNumbering": numbering,
                    "Caveat": "Frequency among sequenced samples; not a measure of immune escape."}
            if n < c.k or (0 < nc < c.k) or (0 < n - nc < c.k):
                rows.append(B._withheld_row(**base, NGenomes=None, NCarriers=None))
                c.withheld("GenomicVariantFrequencyByPeriod")
            else:
                rows.append(_row(**base, NGenomes=n, NCarriers=nc))
    if dropped:
        c.pooled("GenomicVariantFrequencyByPeriod", dropped)
    return rows or c.skip("GenomicVariantFrequencyByPeriod", "no variant carried by at least k genomes")


def variant_by_lineage(c: B.Ctx):
    """Schema 1.1.0. The same amino-acid changes as variant_frequency, split by lineage over the whole run.
    Cell rule per lineage: n >= k and carriers and non-carriers each 0 or >= k; a variant carried by fewer than k genomes of a lineage is not listed."""
    mut = c.R.tsv("10_gpc/gpc_mutations.tsv")
    if not mut:
        return c.skip("GenomicVariantByLineage", "no gpc_mutations.tsv (10_gpc)")
    field = c.label_field
    label_of = {r["sample_id"]: str(r.get(field) or "").strip() for r in c.sequenced() if str(r.get(field) or "").strip()}
    summ = c.R.tsv("10_gpc/gpc_summary.tsv")
    assessed = {r["sample"] for r in summ if r.get("sample") in label_of} if summ else {s for s in (m.get("sample") for m in mut) if s in label_of}
    denom = Counter(label_of[s] for s in assessed)
    carriers: dict = defaultdict(set)
    for m in mut:
        s = m.get("sample", "")
        if s in assessed and m.get("type", "sub") == "sub" and m.get("ref") and m.get("alt") and str(m.get("pos", "")).isdigit():
            carriers[(int(m["pos"]), m["ref"], m["alt"])].add(s)
    prof = c.R.profile
    gene = "GPC" if getattr(prof, "id", "") == "lassa" else str((prof.antigen or {}).get("gene") or "gene of interest")
    numbering = "1-based position in the reference protein, counted from the first methionine of the precursor"
    rows, dropped = [], 0
    for (pos, ref, alt), ss in sorted(carriers.items()):
        per = Counter(label_of[s] for s in ss)
        for lab, nc in sorted(per.items()):
            n = denom[lab]
            if n < c.k:
                continue
            if nc < c.k:
                dropped += 1
                continue
            base = {"Label": lab, "LabelIsLineage": c.curated, "Gene": gene, "Position": pos, "RefAa": ref, "AltAa": alt, "Variant": f"{ref}{pos}{alt}",
                    "ProteinNumbering": numbering,
                    "Caveat": "Frequency among sequenced samples of one lineage." + ("" if c.curated else " Labels are nearest-reference groups, NOT lineages.")}
            if 0 < n - nc < c.k:
                rows.append(B._withheld_row(**base, NGenomes=None, NCarriers=None))
                c.withheld("GenomicVariantByLineage")
            else:
                rows.append(_row(**base, NGenomes=n, NCarriers=nc))
    if dropped:
        c.pooled("GenomicVariantByLineage", dropped)
    return rows or c.skip("GenomicVariantByLineage", "no variant carried by at least k genomes of one lineage")


def resistance_marker_summary(c: B.Ctx):
    """Schema 1.1.0. Drug-target markers over readable genomes. Unreadable is not reference; variation is not resistance.
    Same rule as the dashboard panel: under 10 readable genomes there is no estimate; a carrier or non-carrier count of 1..k-1 is withheld."""
    from .. import sparse
    status = c.R.read_json("30_amr/amr_status.json") or {}
    markers = status.get("markers") or []
    sites = c.R.tsv("30_amr/amr_sites.tsv")
    if not markers or not sites:
        return c.skip("GenomicResistanceMarkerSummary", "no drug-target screen (30_amr: amr_status.json and amr_sites.tsv)")
    by_marker = defaultdict(list)
    for r in sites:
        if r.get("state") in ("reference", "variant", "marker_alt", "other_variant", "deletion"):
            by_marker[r.get("marker_id")].append(r)
    rows = []
    for m in sorted(markers, key=lambda x: (str(x.get("target_id", "")), int(x.get("position") or 0), str(x.get("id", "")))):
        mid = m.get("id")
        sub = by_marker.get(mid, [])
        n = len(sub)
        nc = sum(1 for r in sub if r.get("state") in ("marker_alt", "variant"))
        pos = m.get("position")
        base = {"TargetId": str(m.get("target_id", "")), "MarkerId": str(mid), "Position": int(pos) if str(pos).isdigit() else None,
                "Drug": m.get("drug") or None, "ReportedEffect": m.get("effect") or None, "Evidence": m.get("evidence") or None,
                "Source": ("; ".join(m.get("sources") or [])[:120] or None),
                "Caveat": "A marker present says nothing about whether a drug would work; that needs a laboratory measurement."}
        est = dict(ShareLo95=None, ShareHi95=None, UpperBoundIfNone=None)
        if n < 10:
            rows.append(_row(**{**base, "Caveat": base["Caveat"] + " Too few readable genomes for an estimate."}, NReadable=n, NCarriers=None, **est))
            continue
        if nc and (nc < c.k or n - nc < c.k):
            rows.append(B._withheld_row(**base, NReadable=None, NCarriers=None, **est))
            c.withheld("GenomicResistanceMarkerSummary")
            continue
        lo, hi = D.wilson(nc, n)
        bound = sparse.zero_carrier_bound(nc, n)["high"] if nc == 0 else None
        rows.append(_row(**base, NReadable=n, NCarriers=nc, ShareLo95=round(lo, 4), ShareHi95=round(hi, 4),
                         UpperBoundIfNone=round(bound, 4) if bound is not None else None))
    return B._dedupe(rows, ("TargetId", "MarkerId")) or c.skip("GenomicResistanceMarkerSummary", "no marker could be screened")


def lineage_national(c: B.Ctx):
    """Schema 1.2.0. Country-wide month x label counts. Labels below k are pooled and topped up (disclosure.pool_small); a month under k is one withheld row."""
    f = c.label_field
    data = defaultdict(Counter)
    for r in c.sequenced():
        m, lab = c.month(r), str(r.get(f) or "").strip()
        if m and lab:
            data[m][lab] += 1
    if not data:
        return c.skip("GenomicLineageNational", "no collection months or no lineage / reference-group column in the sample table")
    rows = []
    cav = "Sequenced samples only, not all cases." + ("" if c.curated else " Labels are nearest-reference groups, NOT lineages.")
    for m in sorted(data):
        counts = dict(data[m])
        if sum(counts.values()) < c.k:
            rows.append(B._withheld_row(Period=m, Label="Withheld", LabelIsLineage=c.curated, NGenomes=None, Caveat="Fewer than k genomes in the month."))
            c.withheld("GenomicLineageNational")
            continue
        kept, pooled, hidden = D.pool_small(counts, c.k)
        for lab, n in sorted(kept.items(), key=lambda t: (-t[1], t[0])):
            rows.append(_row(Period=m, Label=lab, LabelIsLineage=c.curated, NGenomes=n, Caveat=cav))
        if pooled:
            rows.append(_row(Period=m, Label="Other", LabelIsLineage=c.curated, NGenomes=pooled, Pooled=True, Caveat=cav))
            c.pooled("GenomicLineageNational")
    return B._dedupe(rows, ("Period", "Label"))


def _lineage_variant_inputs(c: B.Ctx):
    mut = c.R.tsv("10_gpc/gpc_mutations.tsv")
    if not mut:
        return None
    field = c.label_field
    info = {r["sample_id"]: (str(r.get(field) or "").strip(), c.month(r)) for r in c.sequenced()}
    info = {s: (lab, D.period_of(m, "quarter")) for s, (lab, m) in info.items() if lab and m}
    summ = c.R.tsv("10_gpc/gpc_summary.tsv")
    assessed = {r["sample"] for r in summ if r.get("sample") in info} if summ else {s for s in (m.get("sample") for m in mut) if s in info}
    carriers: dict = defaultdict(set)
    for m in mut:
        s = m.get("sample", "")
        if s in assessed and m.get("type", "sub") == "sub" and m.get("ref") and m.get("alt") and str(m.get("pos", "")).isdigit():
            carriers[(int(m["pos"]), m["ref"], m["alt"])].add(s)
    return info, assessed, carriers


def variant_by_lineage_period(c: B.Ctx):
    """Schema 1.2.0. Quarter x lineage x variant. Complementary suppression: the withheld quarters of one lineage-variant pair must together hold
    0 or at least k genomes, carriers and non-carriers, so subtracting the shown quarters from the run total (GenomicVariantByLineage) recovers nothing."""
    got = _lineage_variant_inputs(c)
    if got is None:
        return c.skip("GenomicVariantByLineagePeriod", "no gpc_mutations.tsv (10_gpc)")
    info, assessed, carriers = got
    denom = defaultdict(Counter)
    for s in assessed:
        lab, q = info[s]
        denom[lab][q] += 1
    prof = c.R.profile
    gene = "GPC" if getattr(prof, "id", "") == "lassa" else str((prof.antigen or {}).get("gene") or "gene of interest")
    rows, k = [], c.k
    for (pos, ref, alt), ss in sorted(carriers.items()):
        per = defaultdict(Counter)
        for s in ss:
            lab, q = info[s]
            per[lab][q] += 1
        for lab, pq in sorted(per.items()):
            if sum(pq.values()) < k:
                continue
            quarters = sorted(denom[lab])
            n_of = {q: denom[lab][q] for q in quarters}
            nc_of = {q: pq.get(q, 0) for q in quarters}
            hide = {q for q in quarters if n_of[q] < k or (0 < nc_of[q] < k) or (0 < n_of[q] - nc_of[q] < k)}

            def bad():
                h = [q for q in hide]
                return [x for x in (sum(n_of[q] for q in h), sum(nc_of[q] for q in h), sum(n_of[q] - nc_of[q] for q in h)) if 0 < x < k]
            while bad():
                rest = [q for q in quarters if q not in hide]
                if not rest:
                    break
                hide.add(min(rest, key=lambda q: (n_of[q], q)))
            base = {"Label": lab, "LabelIsLineage": c.curated, "Gene": gene, "Position": pos, "RefAa": ref, "AltAa": alt, "Variant": f"{ref}{pos}{alt}",
                    "Caveat": "Frequency among sequenced samples of one lineage in one quarter."}
            for q in quarters:
                if q in hide:
                    rows.append(B._withheld_row(Period=q, **base, NGenomes=None, NCarriers=None))
                    c.withheld("GenomicVariantByLineagePeriod")
                else:
                    rows.append(_row(Period=q, **base, NGenomes=n_of[q], NCarriers=nc_of[q]))
    return rows or c.skip("GenomicVariantByLineagePeriod", "no variant carried by at least k genomes of one lineage")


def lineage_distance(c: B.Ctx):
    """Schema 1.2.0. Aggregated pairwise SNP distances between lineages: enough for DAVT to draw a collapsed lineage tree, nothing about two named genomes."""
    field = c.label_field
    lab_of = {r["sample_id"]: str(r.get(field) or "").strip() for r in c.sequenced()}
    rows = []
    for seg in c.R.segments:
        p = c.R.path(f"07_phylo/{seg}.aln.fasta")
        if not p.is_file():
            continue
        aln = {k_: v for k_, v in seqio.read_fasta(str(p)).items() if not genomes.is_reference_id(k_) and lab_of.get(k_.split("|")[0])}
        if len(aln) < 3:
            continue
        keys = sorted(aln)
        stride = max(1, -(-len(keys) // MAX_DIST_GENOMES))
        sub = keys[::stride]
        _, diff, compared = distances.matrices(aln, sub)
        labs = np.array([lab_of[k_.split("|")[0]] for k_ in sub])
        names = sorted(l for l in set(labs) if (labs == l).sum() >= c.k)
        for i, a in enumerate(names):
            for b in names[i:]:
                ia, ib = np.where(labs == a)[0], np.where(labs == b)[0]
                block = diff[np.ix_(ia, ib)]
                ok = compared[np.ix_(ia, ib)] > 0
                if a == b:
                    keep = np.triu(np.ones_like(ok, dtype=bool), 1) & ok
                else:
                    keep = ok
                vals = block[keep]
                if vals.size < c.k:
                    continue
                q25, med, q75 = np.percentile(vals, [25, 50, 75])
                rows.append(_row(Segment=seg, LabelA=a, LabelB=b, LabelIsLineage=c.curated, NGenomesA=int(len(ia)), NGenomesB=int(len(ib)), NPairs=int(vals.size),
                                 MedianSnp=float(med), Q25Snp=float(q25), Q75Snp=float(q75),
                                 Caveat="Needs overlapping called bases." + (f" Counted on every {stride}th genome." if stride > 1 else "")))
    if rows:
        listed = {r["LabelA"] for r in rows}
        small = len({l for l in lab_of.values() if l} - listed)
        if small:
            c.pooled("GenomicLineageDistance", small)
    return rows or c.skip("GenomicLineageDistance", "no alignment (07_phylo) with at least two lineages of k genomes")


def snp_distance_distribution(c: B.Ctx):
    rows = []
    ids_all = {r["sample_id"]: c.place(r) for r in c.sequenced()}
    for seg in c.R.segments:
        p = c.R.path(f"07_phylo/{seg}.aln.fasta")
        if not p.is_file():
            continue
        aln = {k: v for k, v in seqio.read_fasta(str(p)).items() if not genomes.is_reference_id(k) and k.split("|")[0] in ids_all}
        if len(aln) < 3:
            continue
        keys = sorted(aln)
        stride = max(1, -(-len(keys) // MAX_DIST_GENOMES))
        sub = keys[::stride]
        _, diff, compared = distances.matrices(aln, sub)
        iu = np.triu_indices(len(sub), 1)
        d = diff[iu]
        ok = compared[iu] > 0
        place = [ids_all[k.split("|")[0]] for k in sub]
        pa = np.array(place)
        same = (pa[iu[0]] == pa[iu[1]]) & (pa[iu[0]] != "Unknown")
        known = (pa[iu[0]] != "Unknown") & (pa[iu[1]] != "Unknown")
        scopes = {"all": ok}
        if known.any():
            scopes = {"within_place": ok & same & known, "between_place": ok & ~same & known}
        for scope, mask in scopes.items():
            counts = {}
            for lo, hi, lab in SNP_BINS:
                counts[lab] = int((mask & (d >= lo) & ((d <= hi) if hi is not None else True)).sum())
            hidden = B._hide(counts, c.k)
            for lo, hi, lab in SNP_BINS:
                n = counts[lab]
                if not n and lab not in hidden:
                    continue
                base = dict(Segment=seg, Scope=scope, BinLabel=lab, BinLow=lo, BinHigh=hi,
                            Caveat="Needs overlapping called bases; low-quality genomes inflate distances." + (f" Counted on every {stride}th genome." if stride > 1 else ""))
                if lab in hidden:
                    rows.append(B._withheld_row(**base, NPairs=None))
                    c.withheld("GenomicSnpDistanceDistribution")
                else:
                    rows.append(_row(**base, NPairs=n))
    return rows or c.skip("GenomicSnpDistanceDistribution", "no alignments (07_phylo) with at least 3 sample genomes")


def growth_rates(c: B.Ctx):
    f = c.label_field
    by_m: dict = defaultdict(Counter)
    for r in c.sequenced():
        m, lab = c.month(r), r.get(f)
        if m and not D.blank(lab):
            by_m[m][str(lab).strip()] += 1
    months = sorted(by_m)
    if len(months) < GROWTH_MIN_PERIODS:
        return c.skip("GenomicGrowthRates", f"fewer than {GROWTH_MIN_PERIODS} months with data")
    tot_label = Counter()
    for m in months:
        tot_label.update(by_m[m])
    rows = []
    for lab, n in sorted(tot_label.items()):
        if n < GROWTH_MIN_N or sum(1 for m in months if by_m[m][lab]) < GROWTH_MIN_PERIODS:
            continue
        x = [D.decimal_year(m) for m in months]
        k_ = [by_m[m][lab] for m in months]
        n_ = [sum(by_m[m].values()) for m in months]
        fit = D.logistic(x, k_, n_)
        if not fit:
            continue
        rows.append(_row(Label=lab, LabelIsLineage=c.curated, Method="logistic_vs_rest", GrowthRatePerYear=round(fit["slope"], 4), Lo95=round(fit["lo"], 4), Hi95=round(fit["hi"], 4),
                         NGenomes=n, NPeriods=sum(1 for m in months if by_m[m][lab]), MinN=GROWTH_MIN_N,
                         Caveat="Exploratory; a share among sequenced samples, affected by who is sequenced."))
    return rows or c.skip("GenomicGrowthRates", f"no label has at least {GROWTH_MIN_N} genomes over {GROWTH_MIN_PERIODS} months")


def divergence_from_reference(c: B.Ctx):
    ls = c.R.tsv("05_genome_qc/lineage_screen.tsv")
    if not ls:
        return c.skip("GenomicDivergenceFromReference", "no lineage_screen.tsv (05_genome_qc)")
    ids = {r["sample_id"]: r.get(c.label_field) for r in c.sequenced()}
    data: dict = defaultdict(list)
    for r in ls:
        g = r.get("genome", "")
        s = g.split("|")[0]
        v = D.num(r.get("containment"))
        if genomes.is_reference_id(g) or s not in ids or v is None:
            continue
        lab = ids[s] if not D.blank(ids[s]) else r.get("lineage") or r.get("ref_group")
        if not D.blank(lab):
            data[(r.get("segment") or g.split("|")[-1], str(lab).strip())].append(v)
    rows = []
    for (seg, lab), vs in sorted(data.items()):
        if len(vs) < c.k:
            c.pooled("GenomicDivergenceFromReference")
            continue
        rows.append(_row(Segment=seg, Label=lab, LabelIsLineage=c.curated, NGenomes=len(vs), MedianContainment=round(float(np.median(vs)), 4), Q10Containment=round(float(np.percentile(vs, 10)), 4),
                         Caveat="A k-mer screen, not a phylogenetic distance."))
    return rows or c.skip("GenomicDivergenceFromReference", "no label with at least k genomes")


def depth_bands(c: B.Ctx):
    ms = c.R.tsv("11_summary/mapstats_all.tsv")
    if not ms:
        return c.skip("GenomicDepthBands", "no mapstats_all.tsv (11_summary)")
    ids = {r["sample_id"] for r in c.sequenced()}
    best: dict = defaultdict(dict)
    for r in ms:
        if r.get("sample") not in ids:
            continue
        for col, v in r.items():
            m = re.match(r"^breadth_10X_(.+)\|([^|]+)$", col)
            val = D.num(v)
            if m and val is not None:
                seg = m.group(2)
                best[r["sample"]][seg] = max(best[r["sample"]].get(seg, 0.0), val)
    cnt: dict = defaultdict(Counter)
    for s, d in best.items():
        for seg, v in d.items():
            cnt[seg]["<50%" if v < 0.5 else "50-89%" if v < 0.9 else "90-99%" if v < 1.0 else "100%"] += 1
    rows = []
    for seg in sorted(cnt):
        hidden = B._hide(dict(cnt[seg]), c.k)
        for band in ("<50%", "50-89%", "90-99%", "100%"):
            n = cnt[seg].get(band, 0)
            if not n and band not in hidden:
                continue
            base = dict(Segment=seg, Breadth10xBand=band, Caveat="Best reference per segment; 10x is an operational gate, not a validated cut-off.")
            if band in hidden:
                rows.append(B._withheld_row(**base, NGenomes=None))
                c.withheld("GenomicDepthBands")
            else:
                rows.append(_row(**base, NGenomes=n))
    return rows or c.skip("GenomicDepthBands", "no breadth_10X columns in mapstats")


def assay_mismatch_summary(c: B.Ctx):
    rs = c.R.tsv("09_assays/assay_oligo_mismatches.tsv")
    if not rs:
        return c.skip("GenomicAssayMismatchSummary", "no assay results (09_assays; supply an assay table)")
    ids = {r["sample_id"] for r in c.sequenced()}
    agg: dict = defaultdict(lambda: {"n": 0, "mm": 0, "p3": 0, "role": None, "seg": None})
    for r in rs:
        g = r.get("genome", "")
        if genomes.is_reference_id(g) or g.split("|")[0] not in ids or r.get("status") not in ("ok", "", None):
            continue
        a = agg[(r.get("assay", ""), r.get("oligo", ""))]
        a["n"] += 1
        a["role"], a["seg"] = r.get("role") or a["role"], r.get("segment") or a["seg"]
        mm = D.num(r.get("mismatches"))
        a["mm"] += bool(mm and mm > 0)
        a["p3"] += "*" in str(r.get("positions", ""))
    rows = []
    for (assay, oligo), a in sorted(agg.items()):
        base = dict(AssayName=assay, OligoId=oligo, OligoRole=a["role"], Segment=a["seg"], Caveat="A mismatch is a hypothesis about assay performance, not proof of a false negative.")
        hide = a["n"] < c.k or (0 < a["mm"] < c.k) or (0 < a["n"] - a["mm"] < c.k) or (0 < a["p3"] < c.k) or (0 < a["n"] - a["p3"] < c.k)
        if hide:
            rows.append(B._withheld_row(**base, NGenomes=None if a["n"] < c.k else a["n"], NWithMismatch=None, NWith3PrimeMismatch=None))
            c.withheld("GenomicAssayMismatchSummary")
        else:
            rows.append(_row(**base, NGenomes=a["n"], NWithMismatch=a["mm"], NWith3PrimeMismatch=a["p3"]))
    return rows or c.skip("GenomicAssayMismatchSummary", "no usable oligo rows")


def negatives_audit_summary(c: B.Ctx):
    rs = c.R.tsv("14_negatives_audit/negatives_audit.tsv")
    if not rs:
        return c.skip("GenomicNegativesAuditSummary", "no negatives_audit.tsv (14_negatives_audit)")
    cnt = Counter(r.get("call") or "UNKNOWN" for r in rs)
    ntc = bool(c.R.params.get("ntc_ids"))
    kept, pooled, hidden = D.pool_small(dict(cnt), c.k)
    rows = [_row(Call=k, NSamples=n, ControlPresent=ntc, Caveat="A candidate is not a diagnosis." + ("" if ntc else " No negative-template control was listed: no call is a detection.")) for k, n in sorted(kept.items())]
    if pooled >= c.k:
        rows.append(_row(Call="Other calls", NSamples=pooled, ControlPresent=ntc, Pooled=True, Caveat="Small categories pooled."))
        c.pooled("GenomicNegativesAuditSummary", len(hidden))
    elif pooled:
        rows.append(B._withheld_row(Call="Withheld", NSamples=None, ControlPresent=ntc))
        c.withheld("GenomicNegativesAuditSummary")
    return rows


def evolution_screen_summary(c: B.Ctx):
    rows = []
    ra = c.R.tsv("15_evolution/reassortment/reassortment_screen.tsv")
    if ra:
        rows += _screen_rows(c, "reassortment_screen", Counter(r.get("flag") or "unknown" for r in ra))
    cnt, tot = Counter(), 0
    for seg in c.R.segments:
        for r in c.R.tsv(f"15_evolution/recomb_{seg}.tsv"):
            cnt[r.get("flag") or "unknown"] += 1
    if cnt:
        rows += _screen_rows(c, "recombination_screen", cnt)
    return rows or c.skip("GenomicEvolutionScreenSummary", "no reassortment or recombination screen output (15_evolution)")


def _screen_rows(c, screen, cnt):
    tested = sum(cnt.values())
    hidden = B._hide(dict(cnt), c.k)
    out = []
    for res, n in sorted(cnt.items()):
        base = dict(Screen=screen, Result=res, Caveat="Screen hits are not confirmed reassortants or recombinants.")
        if tested < c.k or res in hidden:
            out.append(B._withheld_row(**base, NTested=None if tested < c.k else tested, NResult=None))
            c.withheld("GenomicEvolutionScreenSummary")
        else:
            out.append(_row(**base, NTested=tested, NResult=n))
    return out


def tmrca_skygrid(c: B.Ctx):
    rows = []
    for seg in c.R.segments:
        sm = c.R.tsv(f"23_beast/{seg}_summary.tsv")
        for r in sm:
            p = r.get("parameter", "")
            ess = D.num(r.get("ess"))
            kind = "tmrca_year" if p == "tmrca_calendar_year" else "clock_rate" if ("clock.rate" in p or "ucld.mean" in p) else None
            if not kind:
                continue
            rows.append(_row(Segment=seg, Kind=kind, TimePoint="ALL", Estimate=D.num(r.get("median")), Lo95=D.num(r.get("hpd95_lower")), Hi95=D.num(r.get("hpd95_upper")), Ess=ess,
                             Converged=bool(ess is not None and ess >= 200), Caveat="Dating is unreliable without temporal signal; ESS below 200 means do not interpret."))
        for r in c.R.tsv(f"23_beast/{seg}_skygrid.tsv"):
            est = D.num(r.get("popsize_median"))
            if est is None:
                continue
            ess = D.num(r.get("ess"))
            rows.append(_row(Segment=seg, Kind="skygrid_popsize", TimePoint=str(r.get("calendar_from") or r.get("epoch")), Estimate=est, Lo95=D.num(r.get("popsize_hpd_lower")),
                             Hi95=D.num(r.get("popsize_hpd_upper")), Ess=ess, Converged=bool(ess is not None and ess >= 200),
                             Caveat="Ne x generation time is not the number of cases."))
    for r in rows:
        r.pop("Suppressed"), r.pop("Pooled")
    return rows or c.skip("GenomicTmrcaSkygrid", "no BEAST output (23_beast; switch on --run_beast)")


# ---------------------------------------------------------------- reconciliation checks
def quality_checks(c: B.Ctx, tables: dict) -> list:
    """Every check run on the finished tables. A failing check never stops the export."""
    out = []

    def chk(cid, desc, table, ok, observed="", expected=""):
        out.append({"CheckId": cid, "Description": desc, "TableName": table, "Result": "skipped" if ok is None else ("pass" if ok else "fail"),
                    "Observed": str(observed) if observed != "" else None, "Expected": str(expected) if expected != "" else None, "Suppressed": False, "Pooled": False, "Caveat": None})

    k = c.k
    seq_by_month = Counter(c.month(r) for r in c.sequenced() if c.month(r))
    for tname, field in (("GenomicLineageByPeriod", "NGenomes"), ("GenomicSequencingByPeriodPlace", "NSequenced")):
        if tname not in tables:
            chk(f"sum-{tname}", f"For every month with rows shown, {tname} counts add up to the sequenced samples (remainder 0 or at least k)", tname, None)
            continue
        shown = Counter()
        for r in tables[tname]:
            if r.get(field) is not None:
                shown[r["Period"]] += r[field]
        if tname == "GenomicLineageByPeriod":          # rows without a label are not in that table: compare with the labelled samples
            truth = Counter(c.month(r) for r in c.sequenced() if c.month(r) and not D.blank(r.get(c.label_field)))
        else:
            truth = seq_by_month
        bad = {m: truth[m] - shown.get(m, 0) for m in truth if shown.get(m, 0) > 0 and truth[m] - shown.get(m, 0) != 0 and truth[m] - shown.get(m, 0) < k}
        chk(f"sum-{tname}", f"For every month with rows shown, {tname} counts add up to the sequenced samples (remainder 0 or at least k)", tname, not bad, "ok" if not bad else f"{len(bad)} months differ", "remainder 0 or >= k")
    neg = [(t, col) for t, rows in tables.items() for r in rows for col, v in r.items() if isinstance(v, (int, float)) and not isinstance(v, bool) and col.startswith("N") and v < 0]
    chk("no-negative-counts", "No count is negative", None, not neg, len(neg), 0)
    small = [(t, col, r[col]) for t, rows in tables.items() if t not in ("GenomicSuppressionReport", "GenomicDataQualityChecks", "GenomicCatalog", "GenomicDimDate")
             for r in rows for col in r if col.startswith("N") and col not in ("NSamples", "NTested", "NPeriods") and isinstance(r[col], int) and not isinstance(r[col], bool) and 0 < r[col] < k
             and not (t == "GenomicRunSummary")]
    chk("no-small-cells", f"No count between 1 and k-1 (k = {k}) is shown", None, not small, len(small), 0)
    lo, hi = "2000-01", (dt.date.today().replace(day=1) + dt.timedelta(days=45)).strftime("%Y-%m")
    bad_p = [(t, r["Period"]) for t in ("GenomicLineageByPeriod", "GenomicSequencingByPeriodPlace", "GenomicCompletenessByPeriod", "GenomicSampleFunnel") for r in tables.get(t, [])
             if re.match(r"^\d{4}-\d{2}$", str(r.get("Period"))) and not lo <= r["Period"] <= hi]
    chk("dates-plausible", f"Collection months lie between {lo} and next month", None, not bad_p, len(bad_p), 0)
    rs = tables.get("GenomicRunSummary", [])
    if rs and rs[0].get("NSequenced") is not None:
        r = rs[0]
        parts = [r[f] for f in ("NPass", "NPartial", "NFail") if r[f] is not None]
        chk("run-parts-le-total", "Pass + partial + fail do not exceed the sequenced samples", "GenomicRunSummary", sum(parts) <= r["NSequenced"], sum(parts), f"<= {r['NSequenced']}")
        chk("sequenced-le-samples", "Sequenced samples do not exceed all samples", "GenomicRunSummary", r["NNotSequenced"] is None or r["NSamples"] is None or r["NSequenced"] <= r["NSamples"], r["NSequenced"], r["NSamples"] or "")
    else:
        chk("run-parts-le-total", "Pass + partial + fail do not exceed the sequenced samples", "GenomicRunSummary", None)
    lab_rows = tables.get("GenomicLineageByPeriod", [])
    chk("label-flag-consistent", "LabelIsLineage is the same on every row and false for reference groups", "GenomicLineageByPeriod", len({r["LabelIsLineage"] for r in lab_rows}) <= 1 and (c.curated or not any(r["LabelIsLineage"] for r in lab_rows)),
        c.curated, "one value per payload")
    chk("restricted-absent", "No restricted table is in a public payload", None, not (set(tables) & set(C.RESTRICTED_TABLES)), ",".join(sorted(set(tables) & set(C.RESTRICTED_TABLES))), "none")
    dp = {r["PlaceKey"] for r in tables.get("GenomicDimPlace", [])}
    used = {r["Place"] for t in ("GenomicLineageByPeriod", "GenomicSequencingByPeriodPlace", "GenomicLineageByWeekPlace") for r in tables.get(t, []) if r.get("Place") not in (None, "Withheld")}
    chk("places-in-dimension", "Every place in a fact table is in GenomicDimPlace", "GenomicDimPlace", None if not dp else used <= dp, len(used - dp), 0)
    dl = {r["Label"] for r in tables.get("GenomicDimLineage", [])}
    usedl = {r["Label"] for r in tables.get("GenomicLineageByPeriod", []) if r.get("Label") is not None}
    chk("labels-in-dimension", "Every label in GenomicLineageByPeriod is in GenomicDimLineage", "GenomicDimLineage", None if not dl else usedl <= dl, len(usedl - dl), 0)
    return out
