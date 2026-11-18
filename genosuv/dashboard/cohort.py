"""Public-safe cohort and diagnostic metadata summaries (one primary library per sample)."""
from __future__ import annotations

from collections import Counter
from datetime import date

import numpy as np

from . import common as C
from .common import insufficient, not_assessed, ok, pool_small, table_of

TITLE = "Cohort and diagnostics"


def _date(v):
    try:
        return date.fromisoformat(str(v)[:10])
    except (TypeError, ValueError):
        return None


def _wilson(pos, total):
    """A 95% interval for a share. One implementation, in common, so every pack agrees."""
    return C.wilson(pos, total)


def _delay(R, start, end, title):
    vals, neg = [], 0
    for r in R.table:
        a, b = _date(r.get(start)), _date(r.get(end))
        if not a or not b:
            continue
        delta = (b-a).days
        if delta < 0:
            neg += 1
        else:
            vals.append(float(delta))
    if not vals:
        return not_assessed(title.lower().replace(" ", "_"), title, f"needs valid {start} and {end} dates in the primary sample table", "sample metadata")
    if len(vals) < R.k:
        return insufficient(title.lower().replace(" ", "_"), title, len(vals), R.k, "too few complete date pairs to report under the privacy threshold")
    q1, med, q3 = np.percentile(vals, [25, 50, 75])
    ci = None
    if len(vals) >= 30:
        rng = np.random.default_rng(418)
        boots = np.median(rng.choice(vals, size=(400, len(vals)), replace=True), axis=1)
        ci = np.percentile(boots, [2.5, 97.5]).tolist()
    edges = [0, 3, 7, 14, 30, 60, 90, 180, 365, float("inf")]
    labels = ["0–2", "3–6", "7–13", "14–29", "30–59", "60–89", "90–179", "180–364", "365+"]
    cnt = Counter(labels[min(len(labels)-1, next((i for i in range(len(edges)-1) if edges[i] <= x < edges[i+1]), len(labels)-1))] for x in vals)
    kept, pooled, hidden = pool_small(dict(cnt), R.k)
    rows = [[name, kept[name]] for name in labels if name in kept]
    if pooled >= R.k:
        rows.append(["Other (pooled)", pooled])
    return ok(title.lower().replace(" ", "_"), title, f"Complete-case {start} to {end} intervals; negative intervals are counted as date-entry issues and excluded.",
        type="delaydist", rows=[{"label": x[0], "value": x[1]} for x in rows], table=table_of(["Delay (days)", "Samples"], rows),
        stats={"n": len(vals), "median": round(float(med), 1), "q1": round(float(q1), 1), "q3": round(float(q3), 1), "ci": [round(float(x),1) for x in ci] if ci else None, "negative": C.mask(neg, R.k) if neg else 0},
        note=f"Median {med:.1f} days (IQR {q1:.1f}–{q3:.1f}); n={len(vals)} complete pairs. Bootstrap 95% CI for median: {ci[0]:.1f}–{ci[1]:.1f} days." if ci else f"Median {med:.1f} days (IQR {q1:.1f}–{q3:.1f}); n={len(vals)} complete pairs. A bootstrap interval is shown only when n ≥ 30.")


def _rank(v):
    a = np.asarray(v, float)
    order = np.argsort(a, kind="mergesort")
    out = np.empty(len(a), float)
    i = 0
    while i < len(a):
        j = i + 1
        while j < len(a) and a[order[j]] == a[order[i]]: j += 1
        out[order[i:j]] = (i + j - 1) / 2 + 1
        i = j
    return out


def _correlation(R):
    paired = [(C.num(r.get("ct_gpc")), C.num(r.get("ct_l"))) for r in R.table]
    paired = [(a,b) for a,b in paired if a is not None and b is not None]
    pid, title = "ct_agreement", "Agreement between GPC and L Ct values"
    if len(paired) < max(R.k, 5):
        return not_assessed(pid, title, "needs paired ct_gpc and ct_l values", "sample metadata")
    x, y = (np.asarray(v) for v in zip(*paired))
    diff = y-x
    rho = float(np.corrcoef(_rank(x), _rank(y))[0,1]) if np.std(x) and np.std(y) else None
    fisher = None
    if rho is not None and len(x) > 3:
        z = np.arctanh(np.clip(rho, -.999999, .999999)); se = 1/np.sqrt(len(x)-3)
        fisher = [float(np.tanh(z-1.96*se)), float(np.tanh(z+1.96*se))]
    # Method-of-moments Deming regression with equal error variances.
    vx, vy = float(np.var(x, ddof=1)), float(np.var(y, ddof=1))
    cov = float(np.cov(x,y,ddof=1)[0,1])
    slope = (vy-vx + np.sqrt((vy-vx)**2 + 4*cov**2))/(2*cov) if cov else None
    intercept = float(y.mean()-slope*x.mean()) if slope is not None else None
    sd = float(np.std(diff, ddof=1))
    stats = {"n": len(x), "mean_diff": float(np.mean(diff)), "loa_low": float(np.mean(diff)-1.96*sd), "loa_high": float(np.mean(diff)+1.96*sd), "rho": rho, "rho_ci": fisher, "slope": slope, "intercept": intercept}
    rows = [["Paired samples", len(x)], ["Mean L − GPC difference", round(stats["mean_diff"],2)], ["95% limits of agreement", f"{stats['loa_low']:.2f} to {stats['loa_high']:.2f}"],
            ["Spearman rho", round(rho,3) if rho is not None else "Not estimable"], ["Spearman 95% Fisher-z interval", f"{fisher[0]:.3f} to {fisher[1]:.3f}" if fisher else "Not estimable"],
            ["Deming slope (equal error variance)", round(slope,3) if slope is not None else "Not estimable"], ["Deming intercept", round(intercept,3) if intercept is not None else "Not estimable"]]
    return ok(pid,title,"Pooled agreement statistics for the paired diagnostic Ct targets. No sample rows or point-level labels are shown.",type="ctsummary",stats=stats,table=table_of(["Measure","Estimate"],rows),
        note="Correlation measures ranking, not agreement. Read the mean difference and limits of agreement for scale and direction; Deming regression assumes equal measurement-error variance and is exploratory.")


def _positivity(R):
    pid,title="positivity_time","PCR positivity by collection period"
    monthly=Counter(); total=Counter(); pos=Counter()
    for r in R.table:
        month=C.month_of(r.get("collection_date"))
        if not month: continue
        result=str(r.get("result","")).upper()
        if result not in ("POSITIVE","NEGATIVE"): continue
        total[month]+=1
        if result=="POSITIVE": pos[month]+=1
    if not total: return not_assessed(pid,title,"needs collection dates and a recognized POSITIVE/NEGATIVE result", "sample metadata")
    gran="month" if all(n>=R.k for n in total.values()) else "quarter"
    if gran=="quarter":
        t=Counter();p=Counter()
        for m,n in total.items(): t[C.period_of(m,"quarter")]+=n; p[C.period_of(m,"quarter")]+=pos[m]
        total,pos=t,p
    kept, pooled, hidden=pool_small(dict(total),R.k)
    rows=[]
    for period,n in sorted(kept.items()):
        lo,hi=_wilson(pos[period],n)
        rows.append({"label":period,"value":100*pos[period]/n,"lo":100*lo,"hi":100*hi,"n":n})
    tab=table_of(["Period","Positive","Tested","Positivity %","Wilson 95% low","Wilson 95% high"],[[r["label"],pos[r["label"]],r["n"],round(r["value"],1),round(r["lo"],1),round(r["hi"],1)] for r in rows])
    if pooled>=R.k: rows.append({"label":"Pooled periods","value":None,"lo":None,"hi":None,"n":pooled})
    return ok(pid,title,"Among sequenced samples with a recorded positive or negative PCR result; Wilson 95% intervals.",type="dotwhisker",rows=[r for r in rows if r["value"] is not None],unit="% positive of those tested",table=tab,note=f"Showing {gran} periods; each displayed denominator meets k={R.k}. This describes the sequenced subset and is not population positivity or incidence.")


def _missing(R):
    pid,title="metadata_missingness","Cohort metadata completeness"
    fields=[("age","Age"),("sex","Sex"),("state","State"),("lga","LGA"),("onset_date","Onset date"),("hosp_date","Admission date"),("collection_date","Collection date"),("ct_gpc","Ct GPC"),("ct_l","Ct L"),("conc","Concentration"),("outcome","Outcome"),("result","PCR result")]
    if not R.table:return not_assessed(pid,title,"needs the primary sample table", "step: sample summary")
    n=len(R.table); rows=[]; fully=[]
    for col,label in fields:
        have=sum(not C.blank(r.get(col)) for r in R.table)
        if have==0: fully.append(label)
        miss=n-have
        if miss>=R.k or miss==0: rows.append([label,have,miss,round(100*have/n,1) if n else None])
        elif 0<miss<R.k: rows.append([label,max(0,have),f"<{R.k}",round(100*have/n,1) if n else None])
    # Pattern groups suppress small patterns and do not expose their combination labels.
    pats=Counter()
    for r in R.table:
        missing=tuple(label for col,label in fields if C.blank(r.get(col)))
        pats[" / ".join(missing) if missing else "Complete for listed fields"]+=1
    kept,pool,hidden=pool_small(dict(pats),R.k)
    patterns=[[name,n_] for name,n_ in sorted(kept.items(),key=lambda x:-x[1])]
    if pool>=R.k: patterns.append(["Other missingness patterns (pooled)",pool])
    note=("Fully empty fields: "+", ".join(fully)+". " if fully else "No listed field is completely empty. ")+f"Patterns below k={R.k} are pooled. Completeness is among records in this sample table, not all eligible patients."
    return ok(pid,title,"How much cohort context is present for describing the sequenced set and interpreting diagnostic results.",type="metadata_table",table=table_of(["Field","Recorded","Missing","Completeness %"],rows),patterns=table_of(["Missing fields pattern","Records"],patterns),note=note,fully_empty=fully)



def _age_band(v):
    a = C.num(v)
    if a is None:
        return None
    for lo, hi, label in ((0, 5, "0-4"), (5, 15, "5-14"), (15, 30, "15-29"), (30, 45, "30-44"), (45, 60, "45-59"), (60, 200, "60+")):
        if lo <= a < hi:
            return label
    return None


def _share_rows(groups: dict, k: int):
    """groups {label: (hits, total)} -> dot-and-whisker rows, pooling any group whose total or complement is below k."""
    rows, pooled_hit, pooled_n = [], 0, 0
    for label, (hits, total) in groups.items():
        if total >= k and hits >= k and total - hits >= k:
            lo, hi = _wilson(hits, total)
            rows.append({"label": label, "value": 100 * hits / total, "lo": 100 * lo, "hi": 100 * hi, "n": total, "hits": hits})
        else:
            pooled_hit += hits
            pooled_n += total
    if pooled_n >= k and pooled_hit >= k and pooled_n - pooled_hit >= k:
        lo, hi = _wilson(pooled_hit, pooled_n)
        rows.append({"label": "Other (pooled)", "value": 100 * pooled_hit / pooled_n, "lo": 100 * lo, "hi": 100 * hi, "n": pooled_n, "hits": pooled_hit, "pooled": True})
    return rows


def _ct_time(R):
    """Median Ct per collection period: is viral load or specimen quality drifting?"""
    pid, title = "ct_time", "Ct by collection period"
    by: dict = {}
    for r in R.table:
        month = C.month_of(r.get("collection_date"))
        ct = C.num(r.get("ct_l")) if C.num(r.get("ct_l")) is not None else C.num(r.get("ct_gpc"))
        if month and ct is not None and ct < 40:
            by.setdefault(month, []).append(float(ct))
    if not by:
        return not_assessed(pid, title, "needs collection dates and at least one Ct value per sample", "sample metadata")
    gran = "month" if all(len(v) >= R.k for v in by.values()) else "quarter"
    per: dict = {}
    for month, vals in by.items():
        per.setdefault(C.period_of(month, gran), []).extend(vals)
    rng = np.random.default_rng(907)
    rows = []
    for period in sorted(per):
        vals = np.asarray(per[period], float)
        if len(vals) < R.k:
            continue
        boots = np.median(rng.choice(vals, size=(400, len(vals)), replace=True), axis=1)
        lo, hi = np.percentile(boots, [2.5, 97.5])
        rows.append({"label": period, "value": float(np.median(vals)), "lo": float(lo), "hi": float(hi), "n": int(len(vals))})
    if len(rows) < 3:
        return insufficient(pid, title, len(rows), 3, f"fewer than 3 periods hold at least k={R.k} samples with a Ct value")
    return ok(pid, title, "Median Ct per period with a bootstrap 95% interval for the median. A lower Ct means more target detected.",
              type="dotwhisker", rows=rows, unit="Ct (cycles)", invert=True,
              table=table_of(["Period", "Samples", "Median Ct", "Low", "High"], [[r["label"], r["n"], round(r["value"], 2), round(r["lo"], 2), round(r["hi"], 2)] for r in rows]),
              note="Ct values of 40 or above, and blanks, are treated as not detected and left out. This describes the samples that were tested and sequenced, not all infections.")


def _selection(R):
    """Are the cases with a decided outcome different from those without?"""
    pid, title = "outcome_selection", "Who has a decided outcome"
    pos = [r for r in R.table if str(r.get("result", "")).upper() == "POSITIVE"]
    decided = [r for r in pos if str(r.get("outcome", "")).strip().lower() in ("dead", "alive")]
    if not pos or not decided:
        return not_assessed(pid, title, "needs a PCR result and an outcome (Dead or Alive) in the sample table", "sample metadata")
    if len(decided) < R.k:
        return insufficient(pid, title, len(decided), R.k, "too few cases with a decided outcome to describe without showing a small cell")
    dec = {r["sample_id"] for r in decided}
    groups: dict = {}
    for label, getter in (("State", lambda r: str(r.get("state", "") or "").strip() or None), ("Age band", lambda r: _age_band(r.get("age"))), ("Sex", lambda r: str(r.get("sex", "") or "").strip().upper() or None)):
        counts: dict = {}
        for r in pos:
            v = getter(r)
            if v:
                hits, total = counts.get(v, (0, 0))
                counts[v] = (hits + int(r["sample_id"] in dec), total + 1)
        for row in _share_rows(counts, R.k):
            row["label"] = f"{label}: {row['label']}"
            groups[row["label"]] = row
    rows = list(groups.values())
    if len(rows) < 2:
        return insufficient(pid, title, len(rows), 2, f"fewer than two groups have at least k={R.k} cases on each side of the comparison")
    overall = 100 * len(decided) / len(pos)
    return ok(pid, title, "Share of PCR-positive cases whose outcome was recorded as died or survived, by group, with Wilson 95% intervals.",
              type="dotwhisker", rows=rows, unit="% with a decided outcome", ref=round(overall, 1),
              table=table_of(["Group", "Cases", "Decided", "% decided", "Low", "High"], [[r["label"], r["n"], r["hits"], round(r["value"], 1), round(r["lo"], 1), round(r["hi"], 1)] for r in rows]),
              note=f"Overall {len(decided)} of {len(pos)} positive cases ({overall:.1f}%) have a decided outcome. If this share differs between groups, any outcome analysis is drawn from a selected subset: read it as description, not as a population estimate.")


def _sequenced(R):
    """Is the sequenced subset representative of the positives it was drawn from?"""
    pid, title = "sequencing_selection", "Who got sequenced"
    cap = "Share of PCR-positive cases that produced a usable genome, by group, with Wilson 95% intervals."
    pos = [r for r in R.table if str(r.get("result", "")).upper() == "POSITIVE"]
    if not pos:
        return not_assessed(pid, title, "needs a recorded PCR result in the sample table", "sample metadata", cap)
    ready = R.genome_ready()                                       # one gate, shared with every other panel that counts usable genomes
    hits = [r for r in pos if R.genome_ok(r)]
    if not hits:
        return insufficient(pid, title, 0, R.k, f"no PCR-positive case reached a usable genome in this run (gate: {ready['rule']})", cap)
    ids = {r["sample_id"] for r in hits}
    groups: dict = {}
    skipped: list = []
    for label, getter in (("State", lambda r: str(r.get("state", "") or "").strip() or None),
                          ("Age band", lambda r: _age_band(r.get("age"))),
                          ("Sex", lambda r: str(r.get("sex", "") or "").strip().upper() or None),
                          ("Ct band", lambda r: _ct_band_label(r))):
        counts: dict = {}
        for r in pos:
            v = getter(r)
            if v:
                h, t = counts.get(v, (0, 0))
                counts[v] = (h + int(r["sample_id"] in ids), t + 1)
        shown = [row for row in _share_rows(counts, R.k) if not row.get("pooled")]
        if not shown:
            # Every group here would need a cell below k. Drop the whole grouping rather than show one
            # pooled row that repeats the overall share and says nothing.
            skipped.append(label.lower())
            continue
        for row in shown:
            row["label"] = f"{label}: {row['label']}"
            groups[row["label"]] = row
    rows = list(groups.values())
    if len(rows) < 2:
        return insufficient(pid, title, len(rows), 2,
                            f"no grouping has two groups with at least k={R.k} cases on each side; with {100 * len(hits) / len(pos):.0f}% of positive cases sequenced, "
                            "the unsequenced side of most groups is too small to show", cap)
    overall = 100 * len(hits) / len(pos)
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="% with a usable genome", ref=round(overall, 1),
              table=table_of(["Group", "Positive cases", "With a usable genome", "% sequenced", "Low", "High"],
                             [[r["label"], r["n"], r["hits"], round(r["value"], 1), round(r["lo"], 1), round(r["hi"], 1)] for r in rows]),
              note=f"Overall {len(hits)} of {len(pos)} positive cases ({overall:.1f}%) reached a usable genome. Groups whose interval sits away from that line are "
                   f"over- or under-represented among the genomes, so any genomic result describes them unevenly. The gate applied here is: {ready['rule']}, "
                   "which is this run's operational setting and not a validated cut-off."
                   + (f" No grouping by {', '.join(skipped)} could be shown without a cell below k={R.k}, so those groupings are left out." if skipped else ""))


def _ct_band_label(row):
    v = C.num(row.get("ct_l"))
    if v is None:
        v = C.num(row.get("ct_gpc"))
    if v is None or v >= 40:
        return None
    for lo, hi, label in ((0, 25, "under 25"), (25, 30, "25 to 29"), (30, 35, "30 to 34"), (35, 100, "35 and above")):
        if lo <= v < hi:
            return label
    return None


def _cannot(R):
    """A plain statement of what this cohort cannot support."""
    pid, title = "cohort_limits", "What this data cannot say"
    pos = [r for r in R.table if str(r.get("result", "")).upper() == "POSITIVE"]
    decided = [r for r in pos if str(r.get("outcome", "")).strip().lower() in ("dead", "alive")]
    events = min(sum(1 for r in decided if str(r.get("outcome", "")).strip().lower() == "dead"), len(decided) - sum(1 for r in decided if str(r.get("outcome", "")).strip().lower() == "dead"))
    max_terms = max(0, events // 10)
    items = [
        ["Outcome modelling", f"{len(decided)} cases have a decided outcome and the smaller outcome group holds {events}. At 10 events per variable that supports about {max_terms} predictor(s); more than that is overfitted.",
         "Report unadjusted or minimally adjusted estimates and state that they are under-powered."],
        ["Subgroup comparisons", f"Groups below k={R.k} are pooled, so differences between small places, age bands or periods cannot be read from this run.",
         "Pool periods or places, or collect more samples before comparing."],
        ["Population rates", "Sequenced and tested cases are a selected set with no sampling frame, so shares here are not incidence, prevalence or case fatality.",
         "Pair with a case register before quoting any rate."],
        ["Causes", "Every comparison here is descriptive. Timing, severity and sampling all move together in surveillance data.",
         "Treat associations as questions for a designed study."],
        ["Time trends", "Collection dates follow sampling effort, so a rise or fall can be a change in testing rather than in infection.",
         "Compare against reported case counts before reading a trend."],
    ]
    return ok(pid, title, "The limits that follow from the size and shape of this cohort, computed from the counts in this run.",
              type="table", table=table_of(["What", "Why in this run", "What to do instead"], items),
              note="These limits are generated from this run's own counts; they change when more cases, more decided outcomes or a sampling frame are added.")


def _recovery(R):
    """C3: the Ct at which sequencing stops being worth the reagents, fitted rather than asserted."""
    from .. import recovery as M
    pid, title = "recovery_curve", "What Ct is needed for a usable genome?"
    cap = ("The chance of reaching a usable genome against the Ct the laboratory measured, fitted with the "
           "sequencing run held as a separate effect so one bad run is not read as a Ct effect.")
    ready = R.genome_ready()
    completeness = ready.get("completeness", 0.9)

    def success(row):
        best = None
        for seg in R.segments:
            v = C.num(row.get(f"completeness_{seg}"))
            if v is not None:
                best = v if best is None else max(best, v)
        return None if best is None else best >= completeness

    got = M.run({"rows": R.primary(), "success": success}, {})
    if got["status"] == "insufficient":
        return C.insufficient(pid, title, got.get("n", 0), M.MIN_SAMPLES, got["need"], cap)
    cut50, cut80 = got["cut50"], got["cut80"]
    rows = [["Samples with a Ct and a genome measurement", got["n"]],
            [f"Reached {completeness:.0%} of a segment", got["successes"]],
            ["Did not", got["failures"]],
            ["Odds of success per extra cycle", got["odds_ratio_per_cycle"]],
            ["Ct observed", f"{got['observed_ct'][0]} to {got['observed_ct'][1]}"]]
    for label, cut in (("Ct for an even chance", cut50), ("Ct for four chances in five", cut80)):
        if cut["ct"] is None:
            rows.append([label, "not identifiable: " + cut["why"]])
        else:
            rows.append([label, f"{cut['ct']} ({cut['low']} to {cut['high']})"
                                + ("" if cut["inside_observed"] else " — outside the observed range")])
    dropped = got.get("dropped", {})
    note = (f"Fitted on {got['n']} sample(s) with both a Ct and a genome measurement"
            + (f"; {dropped.get('no Ct', 0)} had no Ct and {dropped.get('no genome measurement', 0)} no genome measurement"
               if any(dropped.values()) else "") + ". ")
    if got.get("batch_spread"):
        note += (f"The {got['batch_spread']['batches']} sequencing run(s) span {got['batch_spread']['log_odds_range']} in log-odds, "
                 "which is held separately so a bad run is not read as a Ct effect. ")
    if got.get("pooled_batches"):
        note += f"{len(got['pooled_batches'])} run(s) were too small to carry their own effect and were pooled. "
    note += ("Ct is assay-specific: this curve belongs to this assay, this protocol and this laboratory, and moves when any of them "
             "does. A cut-off outside the Ct range the run actually holds is an extrapolation and is labelled as one. Exploratory: "
             "it describes what happened here, and is not a validated threshold.")
    return C.ok(pid, title, cap, type="recovery", curve=got["curve"], cut50=cut50, cut80=cut80,
                observed=got["observed_ct"], table=C.table_of(["What", "Value"], rows), note=note)


def build(R, **opts):
    panels={"delay_collection":_delay(R,"onset_date","collection_date","Onset to collection delay"),
            "delay_admission":_delay(R,"onset_date","hosp_date","Onset to admission delay"),
            "ct_agreement":_correlation(R),"ct_time":_ct_time(R),"positivity_time":_positivity(R),
            "outcome_selection":_selection(R),"sequencing_selection":_sequenced(R),"recovery_curve":_recovery(R),"metadata_missingness":_missing(R),"cohort_limits":_cannot(R)}
    n = len(R.table)
    pos = [r for r in R.table if str(r.get("result", "")).upper() == "POSITIVE"]
    decided = [r for r in pos if str(r.get("outcome", "")).strip().lower() in ("dead", "alive")]
    dated = sum(1 for r in R.table if C.month_of(r.get("collection_date")))
    tabs=[{"id":"timeliness","title":"1 · Timeliness & diagnostics",
           "question":"How quickly are cases sampled after onset, and do the diagnostic measurements agree with each other over time?",
           "informs":"Surveillance timeliness, which PCR target to trust, and whether sample quality is drifting.",
           "limit":"Complete cases only: every panel shows the number of records it could use. Delays describe reported dates, not care.",
           "kpis":[],
           "panels":["delay_collection","delay_admission","ct_agreement","ct_time","positivity_time"]},
          {"id":"completeness","title":"2 · Completeness & limits",
           "question":"What is missing from the cohort record, is the missingness systematic, and what can this data not support?",
           "informs":"Which fields to collect next, and which analyses are valid at this sample size.",
           "limit":"Completeness is measured among the records in this sample table, which are not all eligible patients.",
           "kpis":[],
           "panels":["outcome_selection","sequencing_selection","recovery_curve","metadata_missingness","cohort_limits"]}]
    pack=C.pack_payload("cohort",TITLE,tabs,panels,[{"title":"Association, not cause","text":"Metadata comparisons describe association in the observed sequenced cohort. They do not show that a field caused a sequencing or diagnostic result."},{"title":"Cohort limits","text":"Sequencing is selective. This dashboard cannot generalize these percentages to all infections without a sampling frame and denominator."}])
    pack["tier"]="public"
    pack["strip"]=[C.kpi("Cases",n),C.kpi("PCR positive",len(pos)),C.kpi("Decided outcomes",len(decided)),C.kpi("With a collection date",dated)]
    return pack


PACK={"kind":"cohort","build":build,"js":"pack_cohort.js"}
