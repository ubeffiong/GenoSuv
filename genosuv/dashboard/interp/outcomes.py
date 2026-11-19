"""Interpretation entries for the outcomes pack (workstream G: associations of viral load, lineage and gene-of-interest variants with a fatal outcome among sequenced PCR-positive cases).

Format: see genosuv/dashboard/interp/__init__.py. The 'how' texts follow genosuv/dashboard/outcomes.py; setting values are shown live by the card.
Everything here is an ASSOCIATION in a non-random subset: no sentence claims a cause, and the share who died is never called a case fatality rate.
"""
from __future__ import annotations

import re

from . import generic as G

MIN_EPV = 5            # the builder's constant (outcomes.MIN_EPV): an operational default, not validated


# ---------------------------------------------------------------- helpers
def _rows(p):
    t = p.get("table") or {}
    cols = t.get("columns") or []
    return [dict(zip(cols, r)) for r in t.get("rows") or []]


def _cols(p):
    return (p.get("table") or {}).get("columns") or []


def _n(x):
    if isinstance(x, str) and x.strip() == "<0.001":
        return 0.0005
    return G.num(x)


def _k(ctx):
    try:
        return int(ctx["R"].k)
    except Exception:
        return 5


def _cnt(v, k):
    x = G.num(v)
    if x is None:
        return f"fewer than {k}" if (G.is_suppressed(v) or str(v).startswith("<")) else "?"
    return G.n_fmt(x)


def _p(v):
    return "below 0.001" if str(v).strip() == "<0.001" else str(v)


def _iv(lo, hi):
    return f"95% interval {G.v_fmt(_n(lo), 2)} to {G.v_fmt(_n(hi), 2)}"


def _vs1(lo, hi):
    lo, hi = _n(lo), _n(hi)
    if lo is None or hi is None:
        return ""
    return "the interval excludes 1" if (lo > 1 or hi < 1) else "the interval includes 1 (the data cannot tell an association from none)"


def _ci(d, n):
    if not n or n < 10:
        return ""
    ci = G.wilson(d, n)
    return f", 95% CI {G.pct(ci[0])} to {G.pct(ci[1])}" if ci else ""


def _note_stats(p, limit=1):
    sents = re.split(r"(?<=[.!?])\s+", str(p.get("note") or ""))
    return [s.strip() for s in sents if re.search(r"\d", s)][:limit]


def _flag(r):
    s = str(r.get("Status") or "").strip()
    return "" if s in ("", "ok") else f" [{s}]"


# ---------------------------------------------------------------- readings
def r_flow(p, ctx):
    rows = (p.get("table") or {}).get("rows") or []
    v = {str(r[0]): _n(r[1]) for r in rows}
    allr, pos, known = (list(v.values()) + [None, None, None])[:3]
    out = []
    if allr and pos is not None:
        out.append(f"{G.n_fmt(pos)} of {G.n_fmt(allr)} records are PCR-positive; {G.n_fmt(known)} of those ({G.pct(known / pos) if pos else '0%'}{_ci(known, pos)}) have a known outcome and enter the comparisons.")
    seq = [x for x in v.items() if "sequenced" in x[0].lower()]
    if seq and known:
        out.append(f"{G.n_fmt(seq[0][1])} of the {G.n_fmt(known)} outcome-known cases are sequenced.")
    out += _note_stats(p)
    return out[:3]


def r_stack(what):
    def f(p, ctx):
        k = _k(ctx)
        rows = _rows(p)
        cols = _cols(p)
        tot = sum(_n(r.get("Cases")) or 0 for r in rows)
        out = [f"{G.n_fmt(tot)} outcome-known cases in {len(rows)} {what} group{'s' if len(rows) != 1 else ''}."]
        shares = []
        for r in rows:
            d, a, o = _n(r.get("Dead")), _n(r.get("Alive")), _n(r.get("Other")) if "Other" in cols else 0
            n = _n(r.get("Cases"))
            if d is None or a is None or o or not n or n < 10:
                continue
            shares.append((r.get(cols[0]), d, n))
        if len(shares) >= 2:
            hi = max(shares, key=lambda t: t[1] / t[2])
            lo = min(shares, key=lambda t: t[1] / t[2])
            out.append(f"Among groups shown, the share who died runs from {G.pct(lo[1] / lo[2])} in '{lo[0]}' (n = {G.n_fmt(lo[2])}{_ci(lo[1], lo[2])}) to {G.pct(hi[1] / hi[2])} in '{hi[0]}' (n = {G.n_fmt(hi[2])}{_ci(hi[1], hi[2])}); this describes who was in the data, not a rate for the population.")
        if any(_n(r.get("Other")) for r in rows) if "Other" in cols else False:
            out.append(f"Groups or cells with fewer than {k} cases are pooled and have no share.")
        return out
    return f


def r_chars(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    k = _k(ctx)
    out = []
    if rows:
        r = rows[0]
        n, d, a = _n(r.get(cols[1])), _n(r.get(cols[2])), _n(r.get(cols[3]))
        if n and d is not None:
            out.append(f"{G.n_fmt(n)} outcome-known cases: {G.n_fmt(d)} died and {G.n_fmt(a)} survived ({G.pct(d / n)} died{_ci(d, n)}).")
        else:
            out.append(f"{_cnt(r.get(cols[1]), k)} outcome-known cases; counts below {k} are withheld.")
    for r in rows[1:]:
        if "median" in str(r.get(cols[0])).lower():
            out.append(f"{r.get(cols[0])}: died {r.get(cols[2])}, survived {r.get(cols[3])} (n = {_cnt(r.get(cols[1]), k)}).")
    return out[:4]


def r_ct_dist(p, ctx):
    rows = _rows(p)
    k = _k(ctx)
    out = []
    for t in sorted({r.get("Target") for r in rows}):
        d = next((r for r in rows if r.get("Target") == t and r.get("Outcome") == "Dead"), None)
        a = next((r for r in rows if r.get("Target") == t and r.get("Outcome") == "Alive"), None)
        if not d or not a:
            continue
        if _n(d.get("Median")) is None or _n(a.get("Median")) is None:
            out.append(f"{t}: a group has fewer than {k} cases, so no quartiles are shown.")
            continue
        dd = _n(d["Median"]) - _n(a["Median"])
        ov = "the two interquartile ranges overlap" if max(_n(d["25th"]), _n(a["25th"])) <= min(_n(d["75th"]), _n(a["75th"])) else "the interquartile ranges do not overlap"
        out.append(f"{t}: median Ct {G.v_fmt(_n(d['Median']), 1)} among {_cnt(d.get('n'), k)} who died and {G.v_fmt(_n(a['Median']), 1)} among {_cnt(a.get('n'), k)} who survived (difference {G.v_fmt(dd, 1)} cycles; {ov}).")
    return out[:3]


def r_ct_share(p, ctx):
    rows = _rows(p)
    k = _k(ctx)
    out = []
    for t in sorted({r.get("Target") for r in rows}):
        bs = [r for r in rows if r.get("Target") == t and _n(r.get("Died (%)")) is not None]
        if len(bs) < 2:
            out.append(f"{t}: too few cases for bands of at least {k}.")
            continue
        a, b = bs[0], bs[-1]
        out.append(f"{t}: {G.v_fmt(_n(a['Died (%)']), 1)}% died in the lowest-Ct band (n = {_cnt(a.get('Cases'), k)}, 95% interval {a.get('95% interval')}) against {G.v_fmt(_n(b['Died (%)']), 1)}% in the highest-Ct band (n = {_cnt(b.get('Cases'), k)}, 95% interval {b.get('95% interval')}).")
    return out[:3]


def r_or_rows(per):
    def f(p, ctx):
        k = _k(ctx)
        out = []
        for r in _rows(p)[:4]:
            cols = _cols(p)
            lab = r.get(cols[0])
            n, d = _cnt(r.get("Cases"), k), _cnt(r.get("Deaths"), k)
            out.append(f"{lab}: odds ratio {G.v_fmt(_n(r.get('OR')), 2)}{per} ({_iv(r.get('Low'), r.get('High'))}; n = {n}, {d} deaths, events per variable {G.v_fmt(_n(r.get('Events/variable')), 1)}); {_vs1(r.get('Low'), r.get('High'))}{_flag(r)}.")
        return out
    return f


def r_lin_share(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    out = [f"{len(rows)} group{'s' if len(rows) != 1 else ''} with at least {k} outcome-known cases shown."]
    for r in rows[:3]:
        out.append(f"'{r.get('Group')}': {G.v_fmt(_n(r.get('Died (%)')), 1)}% died among {_cnt(r.get('Cases'), k)} cases (95% interval {r.get('95% interval')}).")
    return out[:4]


def r_var_tab(p, ctx):
    rows = _rows(p)
    if not rows:
        return []
    k = _k(ctx)
    holm = [(r, _n(r.get("Holm p"))) for r in rows if _n(r.get("Holm p")) is not None]
    out = [f"{len(rows)} variants tested, so {len(rows)} comparisons were made; the raw p-values over-call and the Holm and Benjamini-Hochberg columns correct for that."]
    if holm:
        top, ph = min(holm, key=lambda t: t[1])
        below = sum(1 for _, v in holm if v < 0.05)
        out.append(f"{below} of {len(holm)} variant{'s' if len(holm) != 1 else ''} {'has' if below == 1 else 'have'} a Holm-adjusted p below 0.05; the smallest is {_p(top.get('Holm p'))} for {top.get('Variant')} ({_cnt(top.get('Carriers'), k)} carriers against {_cnt(top.get('Non-carriers'), k)} non-carriers).")
        if str(top.get("Adjusted OR")).strip() not in ("", "None"):
            out.append(f"For {top.get('Variant')}, the Firth odds ratio is {G.v_fmt(_n(top.get('OR (Firth)')), 2)} (95% interval {top.get('95% interval')}) unadjusted and {G.v_fmt(_n(top.get('Adjusted OR')), 2)} (95% interval {top.get('95% interval ')}) adjusted for age and sex.")
    return out[:4]


def r_var_forest(p, ctx):
    rows = _rows(p)
    if not rows:
        return []
    excl = [r for r in rows if (_n(r.get("Low")) or 0) > 1 or (_n(r.get("High")) or 9) < 1]
    wid = max(rows, key=lambda r: (_n(r.get("High")) or 0) / max(_n(r.get("Low")) or 1e-9, 1e-9))
    out = [f"{len(rows)} models for the tested variants; {len(excl)} {'has' if len(excl) == 1 else 'have'} a 95% interval that excludes 1."]
    out.append(f"The widest interval is for {wid.get('Model')}: odds ratio {G.v_fmt(_n(wid.get('OR')), 2)} ({_iv(wid.get('Low'), wid.get('High'))}), which shows how little the data can say for that variant.")
    return out


def r_var_focus(p, ctx):
    rows = _rows(p)
    d = {str(r.get("Item")): r.get("Value") for r in rows}
    if not d:
        return []
    return [f"Pre-specified variant {d.get('Variant')}: {d.get('Carriers / non-carriers')} carriers / non-carriers; unadjusted odds ratio {d.get('Unadjusted OR (Firth)')} and adjusted {d.get('Adjusted OR (age, sex)')} (95% intervals in brackets); raw Fisher p {d.get('Fisher p (raw)')}."]


def r_models(p, ctx):
    rows = _rows(p)
    if not rows:
        return []
    ok = [r for r in rows if str(r.get("Status")) == "ok"]
    epvs = [(_n(r.get("Events per variable")), r.get("Model")) for r in rows if _n(r.get("Events per variable")) is not None]
    out = [f"{len(rows)} models listed; {len(ok)} fitted with events per variable of {MIN_EPV} or more, {len(rows) - len(ok)} overfitted, not converged or not fitted."]
    if epvs:
        lo = min(epvs, key=lambda t: t[0])
        out.append(f"The lowest events per variable is {G.v_fmt(lo[0], 1)} ({lo[1]}).")
    return out


def r_adj(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    out = []
    for r in rows[:4]:
        out.append(f"{r.get(cols[0])}: odds ratio {G.v_fmt(_n(r.get('OR')), 2)} ({_iv(r.get('Low'), r.get('High'))}; LR p {_p(r.get('LR p'))}); {_vs1(r.get('Low'), r.get('High'))}{_flag(r)}.")
    epv = _n(rows[0].get("Events/variable")) if rows else None
    if epv is not None:
        out.append(f"Events per variable for this model: {G.v_fmt(epv, 1)}.")
    return out[:4]


def r_vif(p, ctx):
    rows = _rows(p)
    vals = [(r.get("Predictor"), _n(r.get("VIF"))) for r in rows if _n(r.get("VIF")) is not None]
    if not vals:
        return []
    hi = max(vals, key=lambda t: t[1])
    return [f"VIF {G.v_fmt(hi[1], 2)} for {hi[0]} among {len(vals)} numeric predictors; " + ("above 5, so their separate effects cannot be told apart." if hi[1] > 5 else "not above 5, so the two do not move together enough to blur their effects.")]


def r_coef(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    if not rows:
        return []
    ex = [r for r in rows if (_n(r.get("Low")) or 0) > 1 or (_n(r.get("High")) or 9) < 1]
    out = [f"{len(rows)} term{'s' if len(rows) != 1 else ''}; {len(ex)} {'has' if len(ex) == 1 else 'have'} a 95% interval that excludes 1" + (": " + ", ".join(f"{r.get(cols[0])} (OR {G.v_fmt(_n(r.get('OR')), 2)}, LR p {_p(r.get('LR p'))})" for r in ex[:3]) if ex else "") + "."]
    return out


def r_bias(p, ctx):
    d = {str(r.get("Item")): r.get("Value") for r in _rows(p)}
    out = []
    if d.get("PCR-positive cases") is not None:
        out.append(f"Of {d.get('PCR-positive cases')} PCR-positive cases, {d.get('Outcome known')} have a known outcome and {d.get('Outcome unknown')} do not ({d.get('Share with unknown outcome')}); the unknown group is not assumed to resemble the rest.")
    a, b = d.get("Onset to sample, median days (outcome known)"), d.get("Onset to sample, median days (outcome unknown)")
    if a is not None and b is not None:
        out.append(f"Median days from onset to sample: {a} for outcome-known cases and {b} for outcome-unknown cases.")
    return out


def r_sens(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    by = {str(r.get(cols[0])): r for r in rows}
    lo = next((r for k, r in by.items() if "lower bound" in k), None)
    hi = next((r for k, r in by.items() if "upper bound" in k), None)
    cc = next((r for k, r in by.items() if k.startswith("Complete")), None)
    out = []
    if cc:
        out.append(f"Complete cases: {G.v_fmt(_n(cc.get('Died (%)')), 1)}% died among {_cnt(cc.get('Cases'), 5)} (95% interval {cc.get('95% interval')}).")
    if lo and hi:
        out.append(f"Treating unknown outcomes as survived gives {G.v_fmt(_n(lo.get('Died (%)')), 1)}% and as died gives {G.v_fmt(_n(hi.get('Died (%)')), 1)}% among {_cnt(hi.get('Cases'), 5)} PCR-positive cases; the true share lies somewhere in that range only if the known outcomes are right.")
    return out


def r_power(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    cap = str(p.get("caption") or "")
    m = re.search(r"(\d[\d,]*) outcome-known cases and (\d[\d,]*) deaths", cap)
    out = []
    if m:
        out.append(f"With {m.group(1)} outcome-known cases and {m.group(2)} deaths, the data could detect only odds ratios at or above the values below (80% power, two-sided 5%).")
    for r in rows:
        v = r.get(cols[1])
        if str(r.get(cols[0])).startswith(("Binary exposure carried by 25", "Continuous")):
            out.append(f"{r.get(cols[0])}: minimum detectable odds ratio {v}.")
    return out[:3]


def r_limits(p, ctx):
    rows = (p.get("table") or {}).get("rows") or []
    cnt = {}
    for r in rows:
        cnt[r[0]] = cnt.get(r[0], 0) + 1
    out = [f"{cnt.get('can', 0)} things this run can say, {cnt.get('cannot', 0)} it cannot and {cnt.get('follow-up', 0)} suggested follow-ups, written with this run's numbers."]
    ev = next((r[1] for r in rows if len(r) > 1 and "events per variable" in str(r[1])), None)
    if ev:
        out.append(ev)
    return out


# ---------------------------------------------------------------- entries
PACK = {
    "why": "Surveillance teams ask whether a viral feature goes with a worse outcome; this page lays out what the sequenced test-positive cases can and cannot say about that.",
    "informs": "It can inform hypotheses and the design of a better study (more cases, recorded outcomes, pre-named variants); it cannot inform treatment or a statement of risk.",
    "cautions": ["These are associations in a non-random subset, not causes.", "The share who died among cases with a known outcome is not a case fatality rate.",
                 "Selection and referral decide who is tested, sequenced and followed up.", "Small numbers: intervals are wide and small cells are pooled."],
}

CAV_ASSOC = "An association among sequenced test-positive cases is not a cause; age, delay to care, place and treatment can drive both the feature and the outcome."
CAV_CFR = "The share who died among cases with a known outcome is not a case fatality rate: unknown-outcome and untested cases are missing, not at random."
CAV_SELECT = "Who is referred, tested, sequenced and followed up shapes this subset (selection, referral and survivorship bias)."
CAV_SMALL = "With few events the intervals are wide; cells below k are pooled or hidden, which is correct, not a fault."
CAV_CT = "Ct is not comparable across assays or laboratories and depends on the day of illness at sampling."
CAV_MULTI = "Many variants are tested one by one: read the list as leads, using the adjusted p-values."
SET_MODEL = ["outcome_min_events", "k_anonymity"]
SIG_OR = ["An odds ratio of 1 means no association; if the 95% interval includes 1 the data cannot tell the direction, and a narrow interval far from 1 means a clearer association, not a larger effect on any person.",
          f"Events per variable below {MIN_EPV} is flagged 'overfitted, do not interpret' (operational default, not validated)."]
HOW_FIRTH = "Firth penalised logistic regression (reduces small-sample bias and copes with sparse cells) with profile-likelihood 95% intervals and a likelihood-ratio p."

# The research question each panel answers; the panel shows it under its title and the card opens with it.
QUESTIONS = {
    "o_lin_tab": "How many cases and deaths sit in each genomic group?",
    "o_flow": "Who ends up in the outcome analysis, and who is lost on the way?",
    "o_age": "Does age differ between the cases who died and those who survived?",
    "o_sex": "Does the outcome differ between the sexes in this cohort?",
    "o_state": "Does the recorded outcome differ between states?",
    "o_chars": "What do the cases with a decided outcome look like?",
    "o_ct_dist": "Does the amount of target detected differ between the outcome groups?",
    "o_ct_share": "Does the share who died differ across Ct bands?",
    "o_ct_or": "Is a higher Ct associated with the odds of dying, in this cohort?",
    "o_lin_share": "Does the share who died differ between the genomic groups?",
    "o_lin_or": "Are the odds of dying different in one group than in the largest one?",
    "o_var_tab": "Is any substitution of the gene of interest associated with the outcome?",
    "o_var_forest": "Which variants show an association with the outcome, and how wide is each interval?",
    "o_var_focus": "What does the variant named in advance show?",
    "o_models": "Which models could be fitted at all, and how much data does each rest on?",
    "o_adj_forest": "What do the adjusted odds ratios look like once age, sex and viral load are in the model?",
    "o_vif": "Are the predictors in the model too closely related to be read apart?",
    "o_coef": "What are the model's coefficients, with their intervals?",
    "o_bias": "Who is missing from this analysis, and which way would that push the result?",
    "o_sens": "How much would the result change if the undecided outcomes all went one way?",
    "o_tipping": "How many of the unknown outcomes would have to be deaths before a group difference disappears?",
    "o_evalue": "How strong would an unmeasured difference have to be to explain away each association on this page?",
    "o_survival": "How long do cases take to reach an outcome, and what does the share who died become once unresolved cases are allowed for?",
    "o_power": "What size of association could a cohort this small have detected at all?",
    "o_limits": "What can this outcome analysis not say, at this number of events?",
}


def r_tipping(p, ctx):
    """The weakest comparison first: that is the number that decides how much the page can claim."""
    rows = (p.get("table") or {}).get("rows", [])
    if not rows:
        return ["Every positive case has a recorded outcome, so no comparison here rests on missing data."]
    numeric = [r for r in rows if isinstance(r[2], int)]
    out = [f"{len(rows)} group comparison(s) were checked against the cases whose outcome was never recorded."]
    if numeric:
        weakest = min(numeric, key=lambda r: r[2])
        out.append(f"The one that turns on fewest missing cases is {weakest[1]} ({weakest[0]}): {weakest[2]} of its "
                   f"{weakest[3]} unrecorded case(s) would have to have died for the difference to disappear.")
    unreachable = [r for r in rows if not isinstance(r[2], int)]
    if unreachable:
        out.append(f"{len(unreachable)} comparison(s) could not be overturned even if every unrecorded case in the lower group had died.")
    return out


def r_evalue(p, ctx):
    """The weakest bound first: that is the estimate a hidden difference would overturn most easily."""
    rows = (p.get("table") or {}).get("rows", [])
    bounds = p.get("bounds") or {}
    out = []
    if bounds.get("status") == "ok":
        out.append(f"{bounds['unknown']} of {bounds['resolved'] + bounds['unknown']} case(s) have no recorded outcome, "
                   f"so the share who died lies somewhere between {G.pct(bounds['lowest'])} and {G.pct(bounds['highest'])}.")
    numeric = [r for r in rows if isinstance(r[4], (int, float))]
    if numeric:
        weakest = min(numeric, key=lambda r: r[4])
        out.append(f"{len(numeric)} estimate(s) have an interval clear of no effect. The least robust is {weakest[0]}: "
                   f"an unmeasured difference associated with both by about {weakest[4]} would be enough to push its "
                   "interval back past no effect.")
    elif rows:
        out.append("Every interval here already includes no effect, so there is nothing for a hidden difference to "
                   "explain away.")
    return out


def r_survival(p, ctx):
    """The gap between the two shares is the finding; the median is the operational number."""
    fatality = p.get("fatality") or {}
    curve = p.get("curve") or []
    out = []
    median = next((pt["t"] for pt in curve if pt.get("survival", 1.0) <= 0.5), None)
    if median is not None:
        out.append(f"Half the cases had reached a recorded outcome by day {median:.0f}.")
    if fatality.get("status") == "ok":
        gap = abs(fatality["adjusted"] - fatality["naive"])
        out.append(f"The share who died is {G.pct(fatality['naive'])} over resolved cases and "
                   f"{G.pct(fatality['adjusted'])} once the {G.pct(1 - fatality['resolved_share'])} not yet resolved "
                   "are allowed for"
                   + (", which is close enough that the complete-case figure is not being driven by who has resolved so far."
                      if gap < 0.03 else ", a gap wide enough that the complete-case figure should not be quoted alone."))
    elif fatality.get("naive") is not None:
        out.append(f"The share who died over resolved cases is {G.pct(fatality['naive'])}; too few onset-to-outcome "
                   "times were observed to adjust it.")
    return out


ENTRIES = {
    "o_flow": {
        "what": "How many records are PCR-positive, have a known outcome, a Ct, a lineage or group, and a genome.",
        "why": "Every comparison below uses only cases that got through these steps, so the flow shows who is in and who is not.",
        "how": ["Counts the sample table's records, then the PCR-positive ones, then those with outcome Dead or Alive, and subsets of those with a Ct value, a lineage or nearest-reference group, and a sequenced genome."],
        "settings": [],
        "significance": ["Counts only; no test applies. A large loss at one step shows where selection could enter."],
        "informs": "It can inform where recording or sequencing would add most cases, by programme managers and laboratories.",
        "cautions": [CAV_SELECT, "Unknown outcomes are not survivors: they are outside every comparison.", "Counts are totals of the run, not person-level cells."],
        "reading": r_flow,
    },
    "o_age": {
        "what": "The outcome-known cases by age band, split into died and survived.",
        "why": "Age is a main driver of outcome and is used as an adjuster, so its pattern needs to be seen first.",
        "how": ["Outcome-known cases are placed in age bands from the age column (ages outside 0 to 120 are ignored); groups and outcome counts below k are pooled so no cell can be recovered by subtraction."],
        "settings": ["k_anonymity"],
        "significance": ["Descriptive; any share quoted by the card has a 95% Wilson interval where n is 10 or more."],
        "informs": "It can inform which age groups are covered by the data, by epidemiologists.",
        "cautions": [CAV_SELECT, CAV_CFR, CAV_SMALL],
        "reading": r_stack("age band"),
    },
    "o_sex": {
        "what": "The outcome-known cases by sex, split into died and survived.",
        "why": "Sex is an adjuster in the models, so its balance among deaths and survivors matters.",
        "how": ["Counts outcome-known cases recorded as male or female (other entries are left out), pooling cells below k."],
        "settings": ["k_anonymity"],
        "significance": ["Descriptive; a difference in shares is read with its interval, not by eye."],
        "informs": "It can inform whether sex needs adjustment, by analysts.",
        "cautions": [CAV_SELECT, CAV_CFR, "Cases with unrecorded sex are not shown."],
        "reading": r_stack("sex"),
    },
    "o_state": {
        "what": "The outcome-known cases by state (or place), split into died and survived.",
        "why": "Places differ in access to care and testing, which can change who is recorded as dying.",
        "how": ["Counts outcome-known cases by the state of residence or collection; places with fewer than k cases are pooled."],
        "settings": ["geo_level", "k_anonymity"],
        "significance": ["Descriptive; place differences can reflect care and reporting, not the virus."],
        "informs": "It can inform where recording of outcomes is thin, by programme managers.",
        "cautions": [CAV_SELECT, CAV_CFR, "Place confounds almost every other comparison on this page."],
        "reading": r_stack("place"),
    },
    "o_chars": {
        "what": "Characteristics of the outcome-known cases: counts and medians for those who died and those who survived.",
        "why": "A first look at how the two groups differ before any model.",
        "how": ["Counts of died and survived overall and by sex, and the median with quartiles of age and of each Ct target by outcome; cells below k are shown as '<k'."],
        "settings": ["k_anonymity"],
        "significance": ["Descriptive: no test is run; differences are read with the models on later tabs."],
        "informs": "It can inform whether the two groups are comparable, by analysts.",
        "cautions": [CAV_SELECT, CAV_CFR, CAV_CT],
        "reading": r_chars,
    },
    "o_ct_dist": {
        "what": "The median and interquartile range of Ct among those who died and those who survived, for each target.",
        "why": "Ct is a proxy for viral load, so it asks whether higher load at sampling goes with a different outcome.",
        "how": ["For each Ct target and outcome, the 25th, 50th and 75th percentiles of Ct among outcome-known cases; no individual values are drawn and a group below k is hidden."],
        "settings": ["k_anonymity"],
        "significance": ["Lower Ct means more virus. Overlapping interquartile ranges mean the groups are not clearly separated; no test is applied here."],
        "informs": "It can inform whether viral load is worth modelling, by clinicians and epidemiologists.",
        "cautions": [CAV_CT, "Sampling day differs between cases, and sicker patients may be sampled later.", CAV_SELECT, CAV_ASSOC],
        "reading": r_ct_dist,
    },
    "o_ct_share": {
        "what": "The share who died within bands of Ct, from most to least virus.",
        "why": "It shows the shape of the Ct pattern without assuming a straight line.",
        "how": ["Cases with a Ct are sorted and split into equal-count bands (three, or two when too few), only when every band holds at least k cases; each bar is the share who died in the band with a 95% Wilson interval."],
        "settings": ["k_anonymity"],
        "significance": ["Overlapping intervals between bands mean the data cannot separate them; the cut points come from the data and are not validated."],
        "informs": "It can inform whether a trend with Ct looks monotone, before the model on the next panel.",
        "cautions": [CAV_CT, CAV_CFR, CAV_SELECT, "Band edges depend on this data set and are not comparable across runs."],
        "reading": r_ct_share,
    },
    "o_ct_or": {
        "what": "The odds of dying for each one-cycle rise in Ct, unadjusted and adjusted for age and sex.",
        "why": "It puts one number, with its uncertainty, on the Ct association.",
        "how": [HOW_FIRTH + " The predictor is Ct, centred, per cycle; the adjusted model adds age per 10 years and male sex on complete cases only (nothing is imputed). A model is not fitted below the minimum events."],
        "settings": SET_MODEL,
        "significance": SIG_OR + ["Odds ratios above 1 mean higher odds of dying with a higher Ct (less virus)."],
        "informs": "It can inform whether viral load deserves a prospective study, by researchers.",
        "cautions": [CAV_ASSOC, CAV_CT, CAV_SELECT, "Events per variable is the smaller outcome group divided by the number of predictors; low values make the estimate unstable."],
        "reading": r_or_rows(" per Ct cycle"),
    },
    "o_lin_tab": {
        "what": "The outcome-known cases by lineage (or nearest-reference group), split into died and survived.",
        "why": "Before comparing groups, their sizes show whether any comparison is possible.",
        "how": ["Counts outcome-known cases by the lineage column when labels are curated, otherwise by nearest-reference group; groups below k are pooled."],
        "settings": ["k_anonymity"],
        "significance": ["Descriptive; small groups give wide intervals."],
        "informs": "It can inform which groups have enough cases to compare, by analysts.",
        "cautions": ["Nearest-reference groups are clustering labels, not lineages.", CAV_SELECT, CAV_SMALL],
        "reading": r_stack("lineage or reference-group"),
    },
    "o_lin_share": {
        "what": "The share who died in each lineage or group with at least k outcome-known cases, with a 95% interval.",
        "why": "It puts the group differences on one scale, with their uncertainty.",
        "how": ["For each group with at least k outcome-known cases, deaths divided by cases with a 95% Wilson interval; one more group is withheld when the hidden total could otherwise be recovered by subtraction."],
        "settings": ["k_anonymity"],
        "significance": ["Overlapping intervals mean the data cannot separate the groups; no test is applied here."],
        "informs": "It can inform whether a group warrants a closer look, by epidemiologists.",
        "cautions": [CAV_CFR, CAV_SELECT, "Groups differ in place and time of sampling, which affects outcome.", CAV_SMALL],
        "reading": r_lin_share,
    },
    "o_lin_or": {
        "what": "The odds of dying in each group against the largest group.",
        "why": "It turns the group shares into a comparison with an interval.",
        "how": [HOW_FIRTH + " Predictors are indicators of each group with at least k cases; the largest group is the reference; no adjustment is made."],
        "settings": SET_MODEL,
        "significance": SIG_OR,
        "informs": "It can inform whether a group difference is worth following up with more cases, by researchers.",
        "cautions": [CAV_ASSOC, "Unadjusted: age, place and delay differ between groups.", CAV_SELECT, CAV_SMALL],
        "reading": r_or_rows(""),
    },
    "o_var_tab": {
        "what": "For each gene-of-interest amino-acid substitution: carriers, deaths, Fisher and adjusted p-values, and Firth odds ratios.",
        "why": "It lists which variants go with the outcome in this data set, with the number of comparisons made.",
        "how": ["Only sequenced outcome-known cases are used (a case never sequenced is not a non-carrier). A variant is tested when at least the minimum number of cases carry it and lack it. Each gets a Fisher exact test, an unadjusted Firth model and a Firth model adjusted for age per 10 years and sex (complete cases).",
                "Raw p-values are shown with Holm and Benjamini-Hochberg adjustment over all variants tested."],
        "settings": ["outcome_min_carriers", "outcome_min_events", "k_anonymity"],
        "significance": SIG_OR + ["Adjusted p-values account for the number of variants tested; the raw p over-calls.", "The minimum carriers and events are operational defaults, not validated."],
        "informs": "It can inform which variants to name in advance and test in a larger set, by researchers.",
        "cautions": [CAV_MULTI, CAV_ASSOC, "Variants are correlated through lineage, so carriers of one are often carriers of others.", CAV_SELECT, CAV_SMALL],
        "reading": r_var_tab,
    },
    "o_var_forest": {
        "what": "The odds ratios of dying for each variant, unadjusted and adjusted, with their 95% intervals.",
        "why": "The picture shows at a glance which variant intervals clear 1 and how wide the others are.",
        "how": [HOW_FIRTH + " The same models as the variant table; at most 40 are drawn."],
        "settings": SET_MODEL,
        "significance": SIG_OR,
        "informs": "It can inform which variants merit a pre-specified test, by researchers.",
        "cautions": [CAV_MULTI, CAV_ASSOC, "Wide intervals mean the data cannot tell, not that there is no association.", CAV_SELECT],
        "also_from": ["o_var_tab"],
        "reading": r_var_forest,
    },
    "o_var_focus": {
        "what": "The result for one variant named in advance.",
        "why": "A variant fixed before looking at the results is a hypothesis test; every other variant is exploration.",
        "how": ["Looks up the variant named in the setting dashboard_focus_variant in the variant table and shows its carriers, unadjusted and adjusted Firth odds ratios and raw Fisher p."],
        "settings": ["dashboard_focus_variant", "outcome_min_carriers"],
        "significance": SIG_OR + ["It is the only variant read without a multiple-comparison correction, so state when it was chosen."],
        "informs": "It can inform a pre-registered question about one variant, by researchers.",
        "cautions": [CAV_ASSOC, "Naming it after seeing the results turns it into one more comparison.", CAV_SELECT],
        "also_from": ["o_var_tab"],
        "reading": r_var_focus,
    },
    "o_models": {
        "what": "Every model fitted, with cases, events and events per variable.",
        "why": "A model with too few events per predictor gives unstable numbers; this table shows which models can be read.",
        "how": ["Lists the Ct models and the full model with the number of cases, events (the smaller of deaths and survivors) and events divided by the number of predictors; the full model adds terms only while that ratio stays at or above the limit."],
        "settings": SET_MODEL,
        "significance": [f"Events per variable below {MIN_EPV} is flagged 'overfitted, do not interpret' (operational default, not validated)."],
        "informs": "It can inform whether more cases are needed before modelling, by analysts.",
        "cautions": ["Complete cases only: cases missing age, sex or Ct drop out.", "Dropped terms are listed in the note column.", CAV_SMALL],
        "also_from": ["o_ct_or"],
        "reading": r_models,
    },
    "o_adj_forest": {
        "what": "Adjusted odds ratios from one model with age, sex and Ct together.",
        "why": "Each odds ratio is adjusted for the others, so it separates the Ct association from age and sex.",
        "how": [HOW_FIRTH + " Terms: age per 10 years, male sex and Ct of the target with most cases, added while events per variable stays at the limit; complete cases only."],
        "settings": SET_MODEL,
        "significance": SIG_OR,
        "informs": "It can inform which predictors to carry into a larger study, by researchers.",
        "cautions": [CAV_ASSOC, "Adjustment cannot remove confounding from variables that were not measured (care access, treatment, delay).", CAV_CT, CAV_SELECT],
        "also_from": ["o_models"],
        "reading": r_adj,
    },
    "o_vif": {
        "what": "The variance inflation factor between age and Ct.",
        "why": "When predictors move together, their separate effects cannot be told apart in one model.",
        "how": ["Each numeric predictor is regressed on the others; VIF is 1 divided by 1 minus R squared. With two predictors the two values are equal."],
        "settings": [],
        "significance": ["1 means no overlap; above 5 (a common rule of thumb, not validated here) means the two move together."],
        "informs": "It can inform whether the full model's terms can be read separately, by analysts.",
        "cautions": ["Only numeric predictors are checked; sex and variant indicators are not.", "Needs at least six complete cases.", "Low collinearity does not make the model adjusted for unmeasured confounders."],
        "also_from": ["o_models"],
        "reading": r_vif,
    },
    "o_coef": {
        "what": "The full model's odds ratios with profile-likelihood intervals, likelihood-ratio p and Wald p.",
        "why": "The table gives the exact numbers behind the forest plot.",
        "how": [HOW_FIRTH + " The Wald p uses the coefficient and its standard error; with few events the two p-values can differ and the likelihood-ratio one is preferred."],
        "settings": SET_MODEL,
        "significance": SIG_OR + ["A p-value says how surprising the data are if there were no association; it is not the chance the association is real."],
        "informs": "It can inform reporting of the full model, by analysts.",
        "cautions": [CAV_ASSOC, CAV_SELECT, CAV_SMALL],
        "also_from": ["o_models"],
        "reading": r_coef,
    },
    "o_bias": {
        "what": "A schematic of who is missing at each step from illness to sequencing, with this run's own counts.",
        "why": "It shows where selection could bend the comparisons.",
        "how": ["Shows five steps (illness, testing, sampling, outcome recording, sequencing) with explanatory text; the live numbers are counts of PCR-positive, known and unknown outcomes, and median days from onset to sample for known and unknown outcomes."],
        "settings": ["k_anonymity"],
        "significance": ["The boxes are an explanation, not data. A large share with unknown outcome, or a different delay in the unknown group, means the complete-case figures are less safe."],
        "informs": "It can inform which data to collect to reduce selection, by programme managers.",
        "cautions": ["Deaths among test-negative and never-tested patients are outside this analysis.", "'Unknown' is not 'survived'.", CAV_SELECT],
        "reading": r_bias,
    },
    "o_survival": {
        "what": "Time from onset to a recorded outcome, using every case for as long as it was observed, with the share who died recomputed against the cases that have had time to resolve.",
        "why": "A share computed over resolved cases is biased while cases are still unresolved, and biased in a direction that changes during an outbreak: early on deaths are recorded faster than recoveries, later the reverse. Waiting fixes it and is no use to someone reading the page now.",
        "how": ["Kaplan-Meier counts a case still unresolved at its last recorded date as censored there, rather than dropping it, which is the difference between 'not yet' and 'did not happen'.",
                "The interval is Greenwood's, so it widens as fewer cases remain at risk.",
                "The adjustment needs an observed distribution of onset-to-outcome times; with too few it declines and says the complete-case share stands.",
                "An interval below zero or beyond a year is treated as a data error rather than a duration."],
        "significance": ["Compare the two shares. A wide gap means the complete-case figure is being driven by who has resolved so far rather than by the disease."],
        "informs": "It can inform how long to expect a case to take to resolve, and how much to trust a fatality share quoted today.",
        "cautions": ["This is not a case-fatality rate for the population: these cases were tested, sequenced and recorded, which is a selected set.",
                     "The interval measured is between recorded dates, not clinical events, and a recorded date can be the day someone entered it.",
                     "The log-rank comparison describes the pace of resolution between two groups, not a treatment effect."],
        "reading": r_survival,
    },
    "o_evalue": {
        "what": "For each association on this page, the smallest association an unmeasured difference would need with both the group and the outcome to account for the whole effect; and how far the share who died could move once the unrecorded outcomes are sent each way.",
        "why": "Every estimate here is computed over the patients who were sequenced, which is not the patients who were infected. Saying so is a caveat, and a caveat cannot be checked. This says how much unmeasured difference it would take, in a number that can be compared with the differences that were measured.",
        "how": ["The E-value is the published formula applied to the estimate itself, so it needs nothing the page does not already hold.",
                "The outcome is common among these cases, so an odds ratio overstates a risk ratio; it is converted before the bound is computed, which lowers the bound honestly rather than inflating it.",
                "The bound for the interval limit is reported beside the one for the estimate; where the interval already includes no effect, there is nothing to explain away and the panel says that instead of a number."],
        "significance": ["Compare the bound with the associations that were measured here. A confounder weaker than those cannot account for the finding on its own; a bound near one means almost anything could."],
        "informs": "It can inform how much weight to put on an association, and which of them is least robust.",
        "cautions": ["These are bounds, not corrections: nothing here says a confounder exists, or names one.",
                     "A large E-value does not make an association causal; it only says a hidden difference would have to be strong.",
                     "The bound addresses unmeasured confounding, not selection into being sequenced, which the other panels on this tab cover."],
        "reading": r_evalue,
    },
    "o_tipping": {
        "what": "For each group comparison, the smallest number of cases with an unknown outcome that, if they had all died, would level the groups.",
        "why": "Saying the unknown outcomes could change everything is true and useless. This turns it into a number: a comparison that survives only until three missing cases go the other way is not a finding, and one that would need forty is worth reporting.",
        "how": ["The groups are taken from the cases whose outcome is known, keeping only groups that reach the small-cell limit.",
                "Unknown cases are added to the lower group as deaths one at a time until it reaches the higher group's share; the count is the answer, and where the unknown cases run out first the panel says so.",
                "Only unknown cases belonging to that group are available to add, since a case cannot be moved between states."],
        "significance": ["Compare the number needed with the number of unknown cases available in that group: a small number out of many is fragile, a large number out of few is as firm as this data gets."],
        "informs": "It can inform how much weight to put on a group difference, and how much chasing the missing outcomes would be worth.",
        "cautions": ["This is a what-if over the cases that exist, not an imputation; it says nothing about whether the missing outcomes do differ.",
                     "Levelling the shares is not a formal test: the intervals on both groups usually overlap long before that point.",
                     "Groups below the small-cell limit are left out, so a grouping can be missing here while appearing elsewhere."],
        "reading": r_tipping,
    },
    "o_sens": {
        "what": "The share who died if the unknown outcomes were all survivors, all deaths, or left out.",
        "why": "It brackets how far the missing outcomes could move the complete-case figure.",
        "how": ["Four shares with 95% Wilson intervals: outcome-known cases; unknown treated as survived (lower bound); unknown treated as died (upper bound); and sequenced cases only."],
        "settings": ["k_anonymity"],
        "significance": ["The wider the range between the bounds, the less the complete-case figure can be trusted; the bounds are extremes, not estimates."],
        "informs": "It can inform how much weight to give any figure on this page, by analysts.",
        "cautions": [CAV_CFR, "Real unknown outcomes are neither all survivors nor all deaths.", CAV_SELECT],
        "reading": r_sens,
    },
    "o_power": {
        "what": "The smallest odds ratio this data could detect with 80% power.",
        "why": "A null result from a small data set mostly says the data was too small; this gives the size of association below which it cannot see.",
        "how": ["Normal approximation for a binary exposure carried by 10, 25 and 50% of cases, and for a continuous predictor per standard deviation, at two-sided 5% and 80% power, given the number of outcome-known cases and the share who died."],
        "settings": [],
        "significance": ["An association smaller than the value shown cannot be told from none; the approximation is rough for small numbers."],
        "informs": "It can inform how many cases a follow-up study would need, by researchers.",
        "cautions": ["This is a normal approximation, not an exact power calculation.", "Unmeasured confounders can still produce an association larger than the value shown.", CAV_SELECT],
        "reading": r_power,
    },
    "o_limits": {
        "what": "What this analysis can and cannot say, with this run's numbers, and suggested follow-up.",
        "why": "To state the boundary before anyone quotes a figure from this page.",
        "how": ["Text assembled from this run's counts (outcome-known cases, deaths, survivors, unknown outcomes) and settings; no analysis is computed."],
        "settings": ["outcome_min_events", "dashboard_focus_variant"],
        "significance": ["Not applicable: this panel states scope."],
        "informs": "It can inform how results from the page are described and what to collect next.",
        "cautions": [CAV_ASSOC, CAV_CFR, "The suggested follow-up is general; it does not replace a study protocol."],
        "reading": r_limits,
    },
}
