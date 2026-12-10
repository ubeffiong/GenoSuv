"""Dashboard pack 'outcomes' (workstream G): associations of viral load (Ct), lineage and gene-of-interest variants with a fatal outcome among sequenced PCR-positive cases.

Everything is computed here from the results folder; the page only draws it (genosuv/data/dashboard/pack_outcomes.js).

What this pack is and is not
* ASSOCIATION in a non-random subset (PCR-positive, outcome known, usually sequenced). It never says "causes" and never calls the share of deaths a case fatality rate.
* Statistics reuse the toolkit's own code: Firth penalised logistic regression with profile-likelihood intervals (genosuv.modeling.firth), Fisher's exact test and Wilson
  intervals (genosuv.stats), Benjamini-Hochberg (genosuv.modeling.bh) plus a Holm step-down computed here, and the risk-set rule of genosuv.assoc (a sample that was never
  sequenced is not a non-carrier of a variant).
* A model is refused ('insufficient') below `outcome_min_events` deaths-or-survivors (the smaller group), and every model shows its events per variable (EPV). EPV below 5
  is flagged "overfitted, do not interpret". Adjusted models use complete cases only (nothing is imputed); a covariate that the data cannot support is dropped and the reason is shown.
* Privacy: every count of people below k is masked or pooled (core `compose`/`pool_small`); no row-level outcome next to a demographic; Ct is shown as interquartile summaries by group,
  never as individual points; dates are not used beyond the interval onset-to-collection in days (a median, not a date).
Operational defaults (minimum events, minimum carriers, EPV 5) are not validated cut-offs.
"""
from __future__ import annotations

import math
from collections import Counter

import numpy as np

from .. import assoc, firthfast, modeling, stats
from . import common as C
from .common import ok, not_assessed, insufficient, table_of, kpi

TITLE = "Outcome associations"
DEAD, ALIVE = "Dead", "Alive"
DEFAULTS = {"outcome_min_events": 10, "outcome_min_carriers": 3, "dashboard_focus_variant": ""}
MIN_EPV = 5
EXPLORATORY = "Exploratory association analysis in a non-random subset. Not validated on real data. Never read as cause, risk or case fatality rate."
AGE_BANDS = [(0, 5, "under 5"), (5, 15, "5-14"), (15, 30, "15-29"), (30, 45, "30-44"), (45, 60, "45-59"), (60, 200, "60 and over")]
RULES = [
    ("Association only", "The page compares people who died with people who survived among sequenced test-positive cases whose outcome is known. Differences can come from who is referred, tested, sequenced and followed up, not only from the virus."),
    ("'Share of deaths', not case fatality", "The share that died among cases with a known outcome is not a case fatality rate: cases with an unknown outcome and cases never tested are missing, and they are not missing at random."),
    ("Small numbers", "With a few dozen cases, intervals are wide and most cells fall below k and are pooled or hidden. That is correct, not a fault. A model with fewer than the minimum number of events is not fitted."),
    ("Events per variable", "Each model shows its events per variable (the smaller outcome group divided by the number of predictors). Below 5 the estimates are unstable and marked 'do not interpret'."),
    ("Many comparisons", "Variants are tested one by one. Raw p-values are shown with Holm and Benjamini-Hochberg adjusted values; the number of comparisons is stated. Treat the list as leads."),
    ("Viral load (Ct)", "Ct is not comparable across assays or laboratories and depends on the day of illness at sampling. Lower Ct means more virus. The odds ratio is per one-cycle increase."),
    ("Lineage", "Lineage is only shown when the table carries curated designations; otherwise the nearest-reference group is shown and it is not a lineage."),
    ("Operational thresholds", "Minimum events, minimum carriers and the EPV limit are operational defaults, not validated cut-offs."),
]


# ---------------------------------------------------------------- numbers
def _f(v, nd=3):
    """A JSON-safe rounded number (None for nan/inf)."""
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return round(v, nd) if math.isfinite(v) else None


def holm(ps: list) -> list:
    """Holm step-down adjusted p-values (None stays None)."""
    idx = [i for i, p in enumerate(ps) if p is not None and p == p]
    order = sorted(idx, key=lambda i: ps[i])
    m = len(order)
    out = [None] * len(ps)
    run = 0.0
    for r, i in enumerate(order):
        run = max(run, min(1.0, (m - r) * ps[i]))
        out[i] = run
    return out


def firth_fit(X: list, y: list, names: list, profile=None) -> dict:
    """Firth fit with profile intervals. Returns {term: {or, lo, hi, p, lr_p}}, plus 'n', 'events', 'epv', 'converged', 'status'.
    `profile` = the terms that get profile intervals and LR p (default: every named term; the intercept is never shown, so never profiled). Other terms carry OR and Wald p only."""
    n, k = len(y), len(names)
    dead = int(sum(y))
    events = min(dead, n - dead)
    base = {"n": n, "deaths": dead, "events": events, "epv": _f(events / k, 1) if k else None, "terms": names, "converged": False, "coef": {}}
    if events == 0 or k == 0:
        return {**base, "status": "no_variation"}
    try:
        f = firthfast.firth(X, y, names, profile_ci=True, profile_terms=set(names if profile is None else profile))
    except Exception:                                       # noqa: BLE001 - reported as a failed fit, never as OR = 1
        return {**base, "status": "failed"}
    if not f.get("_converged", False):
        return {**base, "status": "not_converged"}
    coef = {}
    for nm in names:
        r = f[nm]
        coef[nm] = {"or": _f(r["odds_ratio"]), "lo": _f(r.get("ci_low_or")), "hi": _f(r.get("ci_high_or")), "p": _f(r.get("p"), 4), "lr_p": _f(r.get("lr_p"), 4)}
    return {**base, "converged": True, "status": "ok" if events / k >= MIN_EPV else "overfitted", "coef": coef}


def power_or_binary(n: int, p0: float, prev: float, alpha_z=1.96, power_z=0.8416) -> float | None:
    """Smallest odds ratio detectable with 80% power (two-sided 5%) for a binary exposure of prevalence `prev` and a baseline death share `p0` (normal approximation)."""
    if n < 4 or not 0 < p0 < 1 or not 0 < prev < 1:
        return None
    n1, n0 = n * prev, n * (1 - prev)
    if n1 < 1 or n0 < 1:
        return None
    for step in range(1, 4000):
        orr = 1 + step * 0.01
        odds1 = p0 / (1 - p0) * orr
        p1 = odds1 / (1 + odds1)
        pbar = (n1 * p1 + n0 * p0) / n
        se0 = math.sqrt(pbar * (1 - pbar) * (1 / n1 + 1 / n0))
        se1 = math.sqrt(p1 * (1 - p1) / n1 + p0 * (1 - p0) / n0)
        if (abs(p1 - p0) - alpha_z * se0) / se1 >= power_z:
            return round(orr, 2)
    return None


def power_or_per_sd(n: int, p: float, alpha_z=1.96, power_z=0.8416) -> float | None:
    """Smallest odds ratio per standard deviation of a continuous predictor at 80% power (approximation for logistic regression with one standardised predictor)."""
    if n < 4 or not 0 < p < 1:
        return None
    return round(math.exp((alpha_z + power_z) / math.sqrt(n * p * (1 - p))), 2)


def vif(cols: list, names: list) -> list:
    """Variance inflation factors for numeric columns (rows = observations)."""
    A = np.asarray(cols, float)
    out = []
    if A.ndim != 2 or A.shape[0] < A.shape[1] + 2:
        return [(nm, None) for nm in names]
    for j, nm in enumerate(names):
        y = A[:, j]
        X = np.column_stack([np.ones(len(y)), np.delete(A, j, axis=1)])
        try:
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        except np.linalg.LinAlgError:
            out.append((nm, None))
            continue
        ss_res = float(((y - X @ beta) ** 2).sum())
        ss_tot = float(((y - y.mean()) ** 2).sum())
        r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 0.0
        out.append((nm, _f(1 / (1 - r2), 2) if r2 < 0.999999 else None))
    return out


# ---------------------------------------------------------------- shared state
class _S:
    def __init__(self, R, **opts):
        self.R = R
        self.k = R.k
        P = {**DEFAULTS}
        for key in DEFAULTS:
            v = opts.get(key, R.params.get(key))
            if v not in (None, ""):
                P[key] = v
        self.min_events = max(2, int(C.num(P["outcome_min_events"]) or 10))
        self.min_carriers = max(2, int(C.num(P["outcome_min_carriers"]) or 3))
        self.focus = str(P["dashboard_focus_variant"] or "").strip()
        t = R.table
        self.all = t
        self.pos = [r for r in t if str(r.get("result", "")).upper() == "POSITIVE"]
        self.known = [r for r in self.pos if r.get("outcome") in (DEAD, ALIVE)]
        self.unknown = [r for r in self.pos if r.get("outcome") not in (DEAD, ALIVE)]
        self.dead = sum(1 for r in self.known if r["outcome"] == DEAD)
        self.alive = len(self.known) - self.dead
        self.lin_field, self.lin_curated = R.lineage_field()
        self.muts = [m for m in R.tsv("10_gpc/gpc_mutations.tsv") if m.get("sample")]
        self.seq = assoc.sequenced_samples(self.muts, None, 0.0, segment=getattr(R.profile, "primary", "S"), table=t) if (self.muts or t) else set()
        self.state = {r["sample_id"]: C.canon_state(r.get("state")) or (str(r.get("state") or "").strip() or None) for r in t}
        self._cache: dict = {}
        self.ct_targets = [c for c in ("ct_gpc", "ct_l") if sum(1 for r in self.known if C.num(r.get(c)) is not None) > 0]

    def y(self, rows):
        return [1.0 if r["outcome"] == DEAD else 0.0 for r in rows]

    def label_group(self, r):
        v = str(r.get(self.lin_field, "") or "").strip()
        return None if C.blank(v) else v

    def age(self, r):
        a = C.num(r.get("age"))
        return a if a is not None and 0 <= a <= 120 else None

    def sex(self, r):
        s = str(r.get("sex", "") or "").strip().upper()[:1]
        return s if s in ("M", "F") else None


def _ps(v):
    """A p-value for display: very small values as <0.001."""
    return "<0.001" if isinstance(v, (int, float)) and v < 0.001 else v


def _band(a):
    for lo, hi, lab in AGE_BANDS:
        if lo <= a < hi:
            return lab
    return None


def _share_row(label, deaths, n, k):
    """Death share with a Wilson interval for a group; the group is pooled/masked by the caller when n < k."""
    lo, hi = stats.wilson(deaths, n)
    return {"label": label, "n": n, "deaths": deaths, "share": _f(100 * deaths / n, 1), "lo": _f(100 * lo, 1), "hi": _f(100 * hi, 1)}


def _stack(S, pid, title, cap, groups: dict, order=None, other="Other groups"):
    """groups {group: {Dead: n, Alive: n}} -> a stacked bar panel with small cells pooled."""
    if not groups:
        return not_assessed(pid, title, "needs cases with this field and a known outcome")
    rows, hid = C.compose(groups, S.k, other_group=other, other_cat="Other")
    if order:
        rows.sort(key=lambda r: (order.index(r["group"]) if r["group"] in order else 99))
    cats = [c for c in (DEAD, ALIVE, "Other") if any(c in r["parts"] for r in rows)]
    tab = table_of(["Group", "Cases"] + cats, [[r["group"], r["total"]] + [r["parts"].get(c, 0) for c in cats] for r in rows])
    return ok(pid, title, cap, type="stackpct", rows=rows, cats=cats, hidden=hid, table=tab,
              note=f"Groups and outcome counts below {S.k} are pooled so that no small cell can be recovered by subtraction." if hid or any("Other" in r["parts"] for r in rows) else "")


def _guard(fn, pid, title):
    def run(S):
        try:
            return fn(S)
        except Exception as e:                              # noqa: BLE001 - a broken panel must not take the page down
            return not_assessed(pid, title, f"could not be computed ({type(e).__name__})", "")
    return run


# ---------------------------------------------------------------- tab 1: cohort
def p_flow(S):
    pid, title = "o_flow", "Selection flow: who is in the analysis"
    n_all = len(S.all)
    if not n_all:
        return not_assessed(pid, title, "needs the sample table (11_summary/sample_table.tsv)", "run the summary step")
    withct = [r for r in S.known if any(C.num(r.get(c)) is not None for c in ("ct_gpc", "ct_l"))]
    withlin = [r for r in S.known if S.label_group(r)]
    seq = [r for r in S.known if r["sample_id"] in S.seq]
    steps = [("Records in the sample table", n_all), ("PCR-positive", len(S.pos)), ("Outcome known (died or survived)", len(S.known)),
             ("...with a Ct value", len(withct)), (f"...with a {'lineage' if S.lin_curated else 'nearest-reference group'}", len(withlin)), ("...sequenced (genome QC pass or partial)", len(seq))]
    rows = [{"label": a, "value": b, "n": b} for a, b in steps]
    return ok(pid, title, "Each row is a subset of the one above (the last three are subsets of the outcome-known cases). These are totals of the whole run, not of a person-level cell.",
              type="barsn", rows=rows, table=table_of(["Step", "Cases"], steps),
              note=f"{len(S.unknown)} PCR-positive case(s) have no recorded outcome and are not in any comparison below.")


def p_age(S):
    pid, title = "o_age", "Age by outcome"
    g: dict = {}
    for r in S.known:
        a = S.age(r)
        if a is not None:
            g.setdefault(_band(a), Counter())[r["outcome"]] += 1
    return _stack(S, pid, title, "Age in bands, split by outcome. Descriptive only.", {k: dict(v) for k, v in g.items()}, [b[2] for b in AGE_BANDS], "Other age bands")


def p_sex(S):
    pid, title = "o_sex", "Sex by outcome"
    g: dict = {}
    for r in S.known:
        s = S.sex(r)
        if s:
            g.setdefault({"M": "Male", "F": "Female"}[s], Counter())[r["outcome"]] += 1
    return _stack(S, pid, title, "Descriptive only.", {k: dict(v) for k, v in g.items()}, ["Male", "Female"])


def p_state(S):
    pid, title = "o_state", "State by outcome"
    if S.R.geo_level == "lga":
        pass
    g: dict = {}
    for r in S.known:
        st = S.state.get(r["sample_id"])
        if st:
            g.setdefault(st, Counter())[r["outcome"]] += 1
    return _stack(S, pid, title, "State of residence or collection, split by outcome. Places with fewer than k cases are pooled.", {k: dict(v) for k, v in g.items()}, None, "Other places")


def p_chars(S):
    pid, title = "o_chars", "Characteristics of the outcome-known cases"
    if not S.known:
        return not_assessed(pid, title, "needs PCR-positive cases with a recorded outcome", "outcome column in the metadata")
    k = S.k

    def m(n):
        return C.mask(n, k)

    def cell(rows, pred):
        d = sum(1 for r in rows if pred(r) and r["outcome"] == DEAD)
        a = sum(1 for r in rows if pred(r) and r["outcome"] == ALIVE)
        return d, a

    out = []
    N = len(S.known)
    out.append(["All outcome-known cases", N, S.dead if S.dead >= k or S.dead == 0 else f"<{k}", S.alive if S.alive >= k or S.alive == 0 else f"<{k}"])
    def med_row(lab, getter):
        vals = [(getter(r), r["outcome"]) for r in S.known if getter(r) is not None]
        if len(vals) < k:
            return None

        def md(o):
            v = [x for x, oo in vals if oo == o]
            return f"{stats.median(v):.1f} ({stats.quantile(v, .25):.1f}-{stats.quantile(v, .75):.1f})" if len(v) >= k else f"<{k} cases"
        return [f"{lab}, median (quartiles)", len(vals), md(DEAD), md(ALIVE)]

    r_ = med_row("Age, years", S.age)
    if r_:
        out.append(r_)
    for sx, lab in (("M", "Male"), ("F", "Female")):
        d, a = cell(S.known, lambda r, sx=sx: S.sex(r) == sx)
        if d + a:
            out.append([lab, m(d + a), m(d), m(a)])
    for c, lab in (("ct_gpc", "Ct, GPC target"), ("ct_l", "Ct, L target")):
        r_ = med_row(lab, lambda r, c=c: C.num(r.get(c)))
        if r_:
            out.append(r_)
    return ok(pid, title, "Counts below k are shown as '<k'. The columns are died and survived.", type="table", table=table_of(["Characteristic", "Cases", "Died", "Survived"], out))


# ---------------------------------------------------------------- tab 2: viral load
def _ct_rows(S, c):
    return [r for r in S.known if C.num(r.get(c)) is not None]


def p_ct_dist(S):
    pid, title = "o_ct_dist", "Ct by outcome"
    if not S.ct_targets:
        return not_assessed(pid, title, "needs Ct values for outcome-known cases", "ct_gpc / ct_l columns in the metadata")
    blocks, tab = [], []
    for c in S.ct_targets:
        rows = _ct_rows(S, c)
        for lab in (DEAD, ALIVE):
            v = [C.num(r[c]) for r in rows if r["outcome"] == lab]
            if len(v) < S.k:
                blocks.append({"target": c, "group": lab, "n": f"<{S.k}", "hidden": True})
                tab.append([c, lab, f"<{S.k}", "", "", ""])
                continue
            q1, med, q3 = (stats.quantile(v, q) for q in (.25, .5, .75))
            blocks.append({"target": c, "group": lab, "n": len(v), "q1": _f(q1, 1), "med": _f(med, 1), "q3": _f(q3, 1)})
            tab.append([c, lab, len(v), _f(q1, 1), _f(med, 1), _f(q3, 1)])
    return ok(pid, title, "Median and interquartile range (the box) of Ct in each outcome group. No individual values are shown. Lower Ct = more virus; Ct is not comparable across assays or laboratories.",
              type="oquant", blocks=blocks, table=table_of(["Target", "Outcome", "n", "25th", "Median", "75th"], tab))


def _band_rows(S, c):
    """Death share by Ct band (two or three equal-count bands, only if each band holds at least k cases)."""
    rows = sorted(_ct_rows(S, c), key=lambda r: C.num(r[c]))
    n = len(rows)
    for nb in (3, 2):
        if n >= nb * S.k * 2:
            cuts = [rows[round(i * n / nb)] for i in range(1, nb)]
            edges = [C.num(r[c]) for r in cuts]
            bands, lo = [], None
            for i in range(nb):
                sel = [r for r in rows if (i == 0 or C.num(r[c]) >= edges[i - 1]) and (i == nb - 1 or C.num(r[c]) < edges[i])]
                a, b = (C.num(sel[0][c]), C.num(sel[-1][c])) if sel else (None, None)
                bands.append(_share_row(f"Ct {a:.1f}-{b:.1f}" + (" (most virus)" if i == 0 else " (least virus)" if i == nb - 1 else ""), sum(1 for r in sel if r["outcome"] == DEAD), len(sel), S.k))
            if all(b["n"] >= S.k for b in bands):
                return bands
    return None


def p_ct_share(S):
    pid, title = "o_ct_share", "Share who died by Ct band"
    if not S.ct_targets:
        return not_assessed(pid, title, "needs Ct values for outcome-known cases", "ct_gpc / ct_l columns in the metadata")
    groups, tab = [], []
    for c in S.ct_targets:
        bands = _band_rows(S, c)
        if bands is None:
            groups.append({"title": c, "hidden": True})
            tab.append([c, "not enough cases for bands of at least k", "", "", ""])
            continue
        groups.append({"title": c, "rows": bands})
        tab += [[c, b["label"], b["n"], b["share"], f"{b['lo']}-{b['hi']}"] for b in bands]
    if all(g.get("hidden") for g in groups):
        return insufficient(pid, title, len(S.known), S.k * 4, f"needs at least {S.k * 4} outcome-known cases with a Ct to form bands of {S.k} or more")
    return ok(pid, title, "Equal-count bands of Ct (the cut points come from the data). Share who died among cases in the band, with a 95% Wilson interval. Not a case fatality rate.",
              type="sharebars", groups=groups, table=table_of(["Target", "Band", "Cases", "Died (%)", "95% interval"], tab))


def _design(S, rows, base_cols):
    """Rows with every needed covariate -> (X, y, names, rows_used). Adjusters: age per 10 years, male sex. Complete cases only."""
    use = [r for r in rows if S.age(r) is not None and S.sex(r)]
    X, names = [], ["age_per_10y", "male"]
    for r in use:
        X.append([S.age(r) / 10.0 - 4.0, 1.0 if S.sex(r) == "M" else 0.0])
    return X, S.y(use), names, use


def ct_models(S, c):
    if ("ct", c) not in S._cache:
        S._cache[("ct", c)] = _ct_models(S, c)
    return S._cache[("ct", c)]


def _ct_models(S, c):
    """Unadjusted and adjusted Firth OR per one-cycle Ct increase for target `c`."""
    rows = _ct_rows(S, c)
    res = {"target": c, "n": len(rows)}
    if len(rows) < 4 or min(sum(1 for r in rows if r["outcome"] == DEAD), sum(1 for r in rows if r["outcome"] == ALIVE)) < S.min_events:
        res["status"] = "insufficient"
        return res
    ct = [C.num(r[c]) for r in rows]
    mean = float(np.mean(ct))
    un = firth_fit([[v - mean] for v in ct], S.y(rows), ["ct_per_cycle"])
    res["un"] = un
    X, y, names, used = _design(S, rows, [])
    if len(used) >= 4 and min(sum(y), len(y) - sum(y)) >= S.min_events:
        ct2 = [C.num(r[c]) for r in used]
        m2 = float(np.mean(ct2))
        X2 = [[v - m2] + x for v, x in zip(ct2, X)]
        res["adj"] = firth_fit(X2, y, ["ct_per_cycle"] + names)
    else:
        res["adj_reason"] = "too few complete cases (age and sex) with enough events"
    res["status"] = "ok"
    return res


def _or_row(label, fit, term, note=""):
    c = (fit or {}).get("coef", {}).get(term)
    if not c:
        return None
    return {"label": label, "or": c["or"], "lo": c["lo"], "hi": c["hi"], "p": c["lr_p"] if c.get("lr_p") is not None else c["p"], "n": fit["n"], "deaths": fit["deaths"], "epv": fit["epv"],
            "flag": fit["status"] if fit["status"] != "ok" else "", "note": note}


def p_ct_or(S):
    pid, title = "o_ct_or", "Odds of dying per one-cycle higher Ct"
    if not S.ct_targets:
        return not_assessed(pid, title, "needs Ct values for outcome-known cases", "ct_gpc / ct_l columns in the metadata")
    rows, tab, refused = [], [], []
    for c in S.ct_targets:
        m = ct_models(S, c)
        if m["status"] == "insufficient":
            refused.append(c)
            continue
        for key, lab in (("un", "unadjusted"), ("adj", "adjusted for age and sex")):
            r = _or_row(f"{c}: {lab}", m.get(key), "ct_per_cycle")
            if r:
                rows.append(r)
                tab.append([r["label"], r["n"], r["deaths"], r["epv"], r["or"], r["lo"], r["hi"], _ps(r["p"]), r["flag"] or "ok"])
    if not rows:
        return insufficient(pid, title, len(S.known), S.min_events * 2, f"needs at least {S.min_events} deaths and {S.min_events} survivors with a Ct (setting outcome_min_events)")
    return ok(pid, title, "Firth penalised logistic regression, profile-likelihood 95% interval. OR above 1 means higher odds of dying with a higher Ct (less virus). Adjusted = age per 10 years and sex, complete cases only.",
              type="orforest", rows=rows, xlabel="odds ratio per Ct cycle (log scale)", table=table_of(["Model", "Cases", "Deaths", "Events/variable", "OR", "Low", "High", "LR p", "Status"], tab),
              note=("Not fitted (too few events): " + ", ".join(refused) + ". ") if refused else "")


# ---------------------------------------------------------------- tab 3: lineage
def _lin_groups(S):
    rows = [r for r in S.known if S.label_group(r)]
    cnt = Counter(S.label_group(r) for r in rows)
    return rows, cnt


def p_lin_tab(S):
    pid, title = "o_lin_tab", ("Lineage" if S.lin_curated else "Nearest-reference group (NOT a lineage)") + " by outcome"
    rows, cnt = _lin_groups(S)
    if not rows:
        return not_assessed(pid, title, "needs a lineage or nearest-reference group for outcome-known cases", "genome QC / Nextclade steps")
    g: dict = {}
    for r in rows:
        g.setdefault(S.label_group(r), Counter())[r["outcome"]] += 1
    out = _stack(S, pid, title, "Counts of outcome-known cases in each group. Groups below k are pooled." + ("" if S.lin_curated else " These are data-driven groups of the reference panel: do not report them as lineages."),
                 {k: dict(v) for k, v in g.items()}, None, "Other groups")
    return out


def p_lin_share(S):
    pid, title = "o_lin_share", "Share who died by " + ("lineage" if S.lin_curated else "reference group")
    rows, cnt = _lin_groups(S)
    big = [g for g, n in cnt.most_common() if n >= S.k]
    if len(big) < 1:
        return insufficient(pid, title, len(rows), S.k, "needs a group with at least k outcome-known cases")
    shown = [_share_row(g, sum(1 for r in rows if S.label_group(r) == g and r["outcome"] == DEAD), cnt[g], S.k) for g in big]
    pooled = sum(n for g, n in cnt.items() if n < S.k)
    note = ""
    if pooled:
        note = f"{len(cnt) - len(big)} smaller group(s) with fewer than {S.k} cases each are not shown."
        if pooled < S.k and len(shown) > 1:
            note += " (One more group is withheld so the hidden count cannot be recovered by subtraction.)"
            shown = shown[:-1] if len(shown) > 1 else shown
    return ok(pid, title, "Share of outcome-known cases that died, with a 95% Wilson interval. A comparison of groups, not a rate for the population.", type="sharebars", groups=[{"title": "", "rows": shown}],
              table=table_of(["Group", "Cases", "Died (%)", "95% interval"], [[s["label"], s["n"], s["share"], f"{s['lo']}-{s['hi']}"] for s in shown]), note=note)


def p_lin_or(S):
    pid, title = "o_lin_or", "Odds of dying: each group against the largest group"
    rows, cnt = _lin_groups(S)
    big = [g for g, n in cnt.most_common() if n >= S.k]
    if len(big) < 2:
        return insufficient(pid, title, len(big), 2, f"needs at least two groups with {S.k} or more outcome-known cases")
    keep = [r for r in rows if S.label_group(r) in big]
    if min(sum(1 for r in keep if r["outcome"] == DEAD), sum(1 for r in keep if r["outcome"] == ALIVE)) < S.min_events:
        return insufficient(pid, title, len(keep), S.min_events, f"needs at least {S.min_events} deaths and {S.min_events} survivors in the compared groups (setting outcome_min_events)")
    ref, others = big[0], big[1:]
    names = [f"group_{i}" for i in range(len(others))]
    X = [[1.0 if S.label_group(r) == g else 0.0 for g in others] for r in keep]
    un = firth_fit(X, S.y(keep), names)
    out, tab = [], []
    for g, nm in zip(others, names):
        r = _or_row(f"{g} vs {ref}", un, nm)
        if r:
            out.append(r)
            tab.append([r["label"], r["n"], r["deaths"], r["epv"], r["or"], r["lo"], r["hi"], _ps(r["p"]), r["flag"] or "ok"])
    if not out:
        return not_assessed(pid, title, f"the model could not be fitted ({un['status']})", "")
    return ok(pid, title, f"Unadjusted Firth odds ratios against the largest group ({ref}). Groups with fewer than {S.k} cases are left out. Compare with the confounding caution in the reading rules.",
              type="orforest", rows=out, xlabel="odds ratio (log scale)", table=table_of(["Comparison", "Cases", "Deaths", "Events/variable", "OR", "Low", "High", "LR p", "Status"], tab))


# ---------------------------------------------------------------- tab 4: variants
def variant_table(S):
    if "var" not in S._cache:
        S._cache["var"] = _variant_table(S)
    return S._cache["var"]


def _variant_table(S):
    """Per amino-acid substitution of the gene of interest: counts, Fisher, Firth unadjusted and adjusted (age per 10 y, male), raw/Holm/BH p. Only cases in the sequenced risk set."""
    cases = {r["sample_id"]: r for r in S.known if r["sample_id"] in S.seq}
    carriers: dict = {}
    for m in S.muts:
        if m.get("type") == "sub":
            carriers.setdefault(f"{m['ref']}{m['pos']}{m['alt']}", set()).add(m["sample"])
    n = len(cases)
    out, skipped = [], 0
    rows = list(cases.values())
    comp = [r for r in rows if S.age(r) is not None and S.sex(r)]
    fits: dict = {}                     # carrier set -> (un, adj): linked substitutions carried by the same cases share one fit
    for var, carr in sorted(carriers.items()):
        cin = [s for s in carr if s in cases]
        nin, nout = len(cin), n - len(cin)
        if nin < S.min_carriers or nout < S.min_carriers:
            skipped += 1
            continue
        d_in = sum(1 for s in cin if cases[s]["outcome"] == DEAD)
        d_out = sum(1 for s, r in cases.items() if s not in carr and r["outcome"] == DEAD)
        fe = stats.fisher_exact(d_in, nin - d_in, d_out, nout - d_out)
        key = frozenset(cin)
        if key not in fits:
            X1 = [[1.0 if r["sample_id"] in key else 0.0] for r in rows]
            un = firth_fit(X1, S.y(rows), ["variant"])
            adj = None
            if len(comp) >= 4:
                X2 = [[1.0 if r["sample_id"] in key else 0.0, S.age(r) / 10.0 - 4.0, 1.0 if S.sex(r) == "M" else 0.0] for r in comp]
                adj = firth_fit(X2, S.y(comp), ["variant", "age_per_10y", "male"], profile=["variant"])      # only the variant term is reported
            fits[key] = (un, adj)
        un, adj = fits[key]
        out.append({"variant": var, "carriers": nin, "noncarriers": nout, "d_in": d_in, "d_out": d_out, "fisher_p": fe["p"], "un": un, "adj": adj})
    p_f = [r["fisher_p"] for r in out]
    for r, h, b in zip(out, holm(p_f), modeling.bh(p_f) if out else []):
        r["holm"], r["bh"] = h, b
    return {"rows": out, "n": n, "skipped": skipped, "n_carriers_total": len(carriers)}


def p_var_tab(S):
    pid, title = "o_var_tab", "Gene-of-interest variants against outcome"
    if not S.muts:
        return not_assessed(pid, title, "needs the gene-of-interest mutation table", "gene of interest step (10_gpc/gpc_mutations.tsv)")
    V = variant_table(S)
    if V["n"] < 2 * S.min_events or not V["rows"]:
        return insufficient(pid, title, V["n"], 2 * S.min_events, f"needs at least {2 * S.min_events} sequenced, outcome-known cases and a variant carried by {S.min_carriers}+ cases with {S.min_carriers}+ non-carriers")
    k = S.k
    tab, shown = [], 0
    for r in V["rows"]:
        shown += 1
        un, adj = r["un"], r["adj"]
        ucoef = (un.get("coef") or {}).get("variant")
        acoef = ((adj or {}).get("coef") or {}).get("variant")
        masked = (0 < r["d_in"] < k) or (0 < r["carriers"] - r["d_in"] < k)
        tab.append([r["variant"], r["carriers"], f"<{k}" if 0 < r["d_in"] < k else r["d_in"], r["noncarriers"], f"<{k}" if 0 < r["d_out"] < k else r["d_out"],
                    "" if masked else _f(100 * r["d_in"] / r["carriers"], 0), _ps(_f(r["fisher_p"], 4)), _ps(_f(r["holm"], 4)), _ps(_f(r["bh"], 4)),
                    ucoef["or"] if ucoef else "", f"{ucoef['lo']}-{ucoef['hi']}" if ucoef else "", acoef["or"] if acoef else "", f"{acoef['lo']}-{acoef['hi']}" if acoef else "",
                    (un.get("status") if un.get("status") != "ok" else "") or ((adj or {}).get("status", "") if (adj or {}).get("status") != "ok" else "")])
    cols = ["Variant", "Carriers", "Died (carriers)", "Non-carriers", "Died (non-carriers)", "Died % (carriers)", "Fisher p", "Holm p", "BH p", "OR (Firth)", "95% interval", "Adjusted OR", "95% interval ", "Model note"]
    return ok(pid, title, f"Cases in the sequenced risk set only (a case never sequenced is not a non-carrier). {len(V['rows'])} variant(s) tested; adjusted = age per 10 years and sex, complete cases. Raw, Holm and Benjamini-Hochberg p are shown.",
              type="table", table=table_of(cols, tab),
              note=f"{V['skipped']} variant(s) were not tested because fewer than {S.min_carriers} cases carried them or lacked them. Counts below {k} are shown as '<k'; the share who died is hidden when a cell is masked. {len(V['rows'])} comparisons were made: raw p-values over-call.")


def p_var_forest(S):
    pid, title = "o_var_forest", "Variants: odds ratio of dying (Firth)"
    if not S.muts:
        return not_assessed(pid, title, "needs the gene-of-interest mutation table", "gene of interest step")
    V = variant_table(S)
    if V["n"] < 2 * S.min_events or not V["rows"]:
        return insufficient(pid, title, V["n"], 2 * S.min_events, "see the variant table")
    rows, tab = [], []
    for r in V["rows"]:
        for key, lab in (("un", "unadjusted"), ("adj", "adjusted")):
            x = _or_row(f"{r['variant']} ({lab})", r[key], "variant")
            if x and x["lo"] is not None and x["hi"] is not None:
                rows.append(x)
                tab.append([x["label"], x["n"], x["deaths"], x["epv"], x["or"], x["lo"], x["hi"], _ps(x["p"]), x["flag"] or "ok"])
    if not rows:
        return not_assessed(pid, title, "no variant model converged", "")
    rows = rows[:40]
    return ok(pid, title, "Penalised (Firth) odds ratios with profile-likelihood 95% intervals; the line is at 1 (no association). Wide intervals mean the data cannot tell.", type="orforest", rows=rows,
              xlabel="odds ratio (log scale)", table=table_of(["Model", "Cases", "Deaths", "Events/variable", "OR", "Low", "High", "LR p", "Status"], tab))


def p_var_focus(S):
    pid, title = "o_var_focus", "Pre-specified variant of interest"
    if not S.focus:
        return not_assessed(pid, title, "name the variant to focus on before looking at the results (for example A76T)", "setting dashboard_focus_variant")
    V = variant_table(S)
    hit = next((r for r in V["rows"] if r["variant"].upper() == S.focus.upper()), None)
    if not hit:
        return insufficient(pid, title, 0, S.min_carriers, f"{S.focus} was not tested: fewer than {S.min_carriers} cases carry it or lack it, or no sequenced outcome-known cases")
    un = (hit["un"].get("coef") or {}).get("variant")
    adj = ((hit["adj"] or {}).get("coef") or {}).get("variant")
    items = [["Variant", S.focus], ["Carriers / non-carriers", f"{hit['carriers']} / {hit['noncarriers']}"], ["Unadjusted OR (Firth)", f"{un['or']} ({un['lo']}-{un['hi']})" if un else "not fitted"],
             ["Adjusted OR (age, sex)", f"{adj['or']} ({adj['lo']}-{adj['hi']})" if adj else "not fitted"], ["Fisher p (raw)", _f(hit["fisher_p"], 4)],
             ["Why this one", "named in the settings before the run: it is the only variant tested without a multiple-comparison penalty. State when you chose it."]]
    return ok(pid, title, "A variant fixed in advance is a hypothesis test; every other variant is exploration.", type="cards_kv", items=items, table=table_of(["Item", "Value"], items))


# ---------------------------------------------------------------- tab 5: multivariable
def full_model(S):
    if "full" not in S._cache:
        S._cache["full"] = _full_model(S)
    return S._cache["full"]


def _full_model(S):
    """death ~ age + sex + Ct(target with most cases) + [focus variant] + [largest other group], adding terms while events per variable stays at 5 or more."""
    rows = list(S.known)
    ct = max(S.ct_targets, key=lambda c: len(_ct_rows(S, c)), default=None)
    need = [lambda r: S.age(r) is not None, lambda r: S.sex(r) is not None]
    if ct:
        need.append(lambda r, ct=ct: C.num(r.get(ct)) is not None)
    use = [r for r in rows if all(f(r) for f in need)]
    y = S.y(use)
    events = int(min(sum(y), len(y) - sum(y))) if use else 0
    terms = [("age_per_10y", "Age, per 10 years", lambda r: S.age(r) / 10.0 - 4.0), ("male", "Male sex", lambda r: 1.0 if S.sex(r) == "M" else 0.0)]
    if ct:
        m = float(np.mean([C.num(r[ct]) for r in use])) if use else 0.0
        terms.append(("ct", f"Ct ({ct}), per cycle", lambda r, ct=ct, m=m: C.num(r[ct]) - m))
    dropped = []
    chosen = []
    for key, lab, fn in terms:
        if events / (len(chosen) + 1) >= MIN_EPV:
            chosen.append((key, lab, fn))
        else:
            dropped.append(f"{lab}: events per variable would fall below {MIN_EPV}")
    return {"use": use, "chosen": chosen, "dropped": dropped, "events": events, "ct": ct}


def p_models(S):
    pid, title = "o_models", "Models fitted and their events per variable"
    if len(S.known) < 4:
        return insufficient(pid, title, len(S.known), 4, "needs outcome-known cases")
    tab = []
    for c in S.ct_targets:
        m = ct_models(S, c)
        if m["status"] == "insufficient":
            tab.append([f"Ct {c}", "not fitted", m["n"], "", "", f"fewer than {S.min_events} in the smaller outcome group"])
            continue
        for key, lab in (("un", "unadjusted"), ("adj", "adjusted: age, sex")):
            f = m.get(key)
            if f:
                tab.append([f"Ct {c}, {lab}", f["status"], f["n"], f["events"], f["epv"], "overfitted, do not interpret" if f["status"] == "overfitted" else ""])
    F = full_model(S)
    if F["use"] and F["chosen"]:
        f = _full_fit(S)
        tab.append(["Full model: " + ", ".join(lab for _, lab, _ in F["chosen"]), f["status"], f["n"], f["events"], f["epv"], "; ".join(F["dropped"])])
    elif F["use"]:
        tab.append(["Full model", "not fitted", len(F["use"]), F["events"], "", "; ".join(F["dropped"])])
    if not tab:
        return insufficient(pid, title, len(S.known), 2 * S.min_events, "no model could be fitted")
    return ok(pid, title, f"Events = the smaller of deaths and survivors. Events per variable below {MIN_EPV} means the model has more predictors than the data can support. Complete cases only, no imputation.",
              type="table", table=table_of(["Model", "Status", "Cases", "Events", "Events per variable", "Note"], tab))


def _full_fit(S):
    if "fullfit" not in S._cache:
        F = full_model(S)
        S._cache["fullfit"] = firth_fit([[fn(r) for _, _, fn in F["chosen"]] for r in F["use"]], S.y(F["use"]), [k for k, _, _ in F["chosen"]]) if F["chosen"] and F["use"] else None
    return S._cache["fullfit"]


def p_adj_forest(S):
    pid, title = "o_adj_forest", "Full model: adjusted odds ratios"
    F = full_model(S)
    if not F["chosen"] or F["events"] < S.min_events:
        return insufficient(pid, title, F["events"], S.min_events, "needs at least the minimum number of deaths and survivors with age, sex and Ct recorded (setting outcome_min_events)")
    f = _full_fit(S)
    if not f["coef"]:
        return not_assessed(pid, title, f"the model could not be fitted ({f['status']})", "")
    rows, tab = [], []
    for key, lab, _ in F["chosen"]:
        x = _or_row(lab, f, key)
        if x:
            rows.append(x)
            tab.append([lab, x["or"], x["lo"], x["hi"], _ps(x["p"]), f["epv"], x["flag"] or "ok"])
    return ok(pid, title, "All terms in one Firth model (complete cases). Each odds ratio is adjusted for the others. Association only.", type="orforest", rows=rows, xlabel="odds ratio (log scale)",
              table=table_of(["Term", "OR", "Low", "High", "LR p", "Events/variable", "Status"], tab),
              note=("Left out: " + "; ".join(F["dropped"]) + ". ") if F["dropped"] else "")


def p_vif(S):
    pid, title = "o_vif", "Collinearity among numeric predictors"
    F = full_model(S)
    cols = [[S.age(r), C.num(r[F["ct"]])] for r in F["use"]] if F["ct"] else []
    if len(cols) < 6:
        return insufficient(pid, title, len(cols), 6, "needs cases with age and Ct")
    v = vif(cols, ["age", F["ct"]])
    return ok(pid, title, "Variance inflation factor between age and Ct (1 = none; above 5 means the two move together and their separate effects cannot be told apart). With two predictors both values are equal.",
              type="table", table=table_of(["Predictor", "VIF"], [[a, b] for a, b in v]))


def p_coef(S):
    pid, title = "o_coef", "Full model: coefficients"
    F = full_model(S)
    if not F["chosen"] or F["events"] < S.min_events:
        return insufficient(pid, title, F["events"], S.min_events, "see the full-model forest")
    f = _full_fit(S)
    tab = [[lab, f["coef"][k]["or"], f["coef"][k]["lo"], f["coef"][k]["hi"], _ps(f["coef"][k]["lr_p"]), _ps(f["coef"][k]["p"])] for k, lab, _ in F["chosen"] if k in f["coef"]]
    if not tab:
        return not_assessed(pid, title, f"the model could not be fitted ({f['status']})", "")
    return ok(pid, title, "Odds ratios with profile-likelihood intervals and likelihood-ratio p (Wald p alongside).", type="table",
              table=table_of(["Term", "OR", "Low", "High", "LR p", "Wald p"], tab))


# ---------------------------------------------------------------- tab 6: bias
def _days(S, rows):
    out = []
    for r in rows:
        a, b = str(r.get("onset_date") or ""), str(r.get("collection_date") or "")
        try:
            import datetime as dt
            d = (dt.date.fromisoformat(b[:10]) - dt.date.fromisoformat(a[:10])).days
        except ValueError:
            continue
        if 0 <= d <= 60:
            out.append(d)
    return out


def p_bias(S):
    pid, title = "o_bias", "Who is missing: survivorship, referral and reporting (schematic with live numbers)"
    if not S.pos:
        return not_assessed(pid, title, "needs PCR-positive cases", "PCR result column in the metadata")
    npos, nk = len(S.pos), len(S.known)
    dk, du = _days(S, S.known), _days(S, S.unknown)
    live = [("PCR-positive cases", npos), ("Outcome known", nk), ("Outcome unknown", len(S.unknown)),
            ("Share with unknown outcome", f"{100 * len(S.unknown) / npos:.0f}%"),
            ("Onset to sample, median days (outcome known)", f"{stats.median(dk):.0f}" if len(dk) >= S.k else "not enough data"),
            ("Onset to sample, median days (outcome unknown)", f"{stats.median(du):.0f}" if len(du) >= S.k else "not enough data")]
    steps = [{"label": "Becomes ill", "text": "Mild and early-recovering illness may never reach a hospital.", "live": None},
             {"label": "Reaches a facility and is tested", "text": "Referral decides who is tested. Sicker patients are more often referred; so are those who live closer.", "live": f"{npos} test-positive"},
             {"label": "Is sampled", "text": "People who die early may be sampled late, after a delay, or not at all (survivorship bias in the other direction).", "live": f"{len(dk)} with onset-to-sample date" if dk else None},
             {"label": "Outcome is recorded", "text": "Discharge, transfer and loss to follow-up are recorded unevenly; 'unknown' is not 'survived'.", "live": f"{len(S.unknown)} unknown ({100 * len(S.unknown) / npos:.0f}%)"},
             {"label": "Genome is sequenced", "text": "Only samples with enough virus are sequenced, which favours high viral load.", "live": f"{sum(1 for r in S.known if r['sample_id'] in S.seq)} of {nk} outcome-known sequenced"}]
    return ok(pid, title, "SCHEMATIC: the boxes are an explanation, not data. The live numbers under them are this run's own counts.", type="outcome_schematic", steps=steps, live=live,
              table=table_of(["Item", "Value"], [[a, b] for a, b in live]),
              note="Deaths among test-negatives and among never-tested patients are outside this analysis; the associations here describe sequenced test-positives only.")


def p_sens(S):
    pid, title = "o_sens", "Sensitivity: what if the unknown outcomes were all survivors, or all deaths"
    if not S.known:
        return not_assessed(pid, title, "needs PCR-positive cases with a known outcome", "outcome column in the metadata")
    npos, nk, nu = len(S.pos), len(S.known), len(S.unknown)
    seqk = [r for r in S.known if r["sample_id"] in S.seq]

    def row(label, d, n):
        lo, hi = stats.wilson(d, n) if n else (float("nan"), float("nan"))
        return [label, n, d, _f(100 * d / n, 1) if n else "", f"{_f(100 * lo, 1)}-{_f(100 * hi, 1)}" if n else ""]

    tab = [row("Complete cases (outcome known)", S.dead, nk), row("Unknown treated as survived (lower bound)", S.dead, npos), row("Unknown treated as died (upper bound)", S.dead + nu, npos)]
    if seqk:
        tab.append(row("Restricted to sequenced cases", sum(1 for r in seqk if r["outcome"] == DEAD), len(seqk)))
    lo_b, hi_b = 100 * S.dead / npos, 100 * (S.dead + nu) / npos
    groups = [{"title": "", "rows": [_share_row(t[0], t[2], t[1], S.k) for t in tab if t[1]]}]
    return ok(pid, title, f"The share who died ranges from {lo_b:.0f}% to {hi_b:.0f}% depending on how the unknown outcomes are treated. The wider that range, the less the complete-case figure can be trusted. Not a case fatality rate.",
              type="sharebars", groups=groups, table=table_of(["Assumption", "Cases", "Died", "Died (%)", "95% interval"], tab))


def p_tipping(S):
    """Q32: how many of the unknown outcomes would have to be deaths before an association disappears?

    The extreme-case panel already shows what happens if every unknown outcome went one way. That is a bound,
    and a bound that wide is easy to dismiss. The question a reader actually has is narrower: how far from the
    observed pattern would the missing cases have to be before the finding stops holding? Counting that is one
    loop, and it turns 'the unknowns could change everything' into a number.
    """
    pid, title = "o_tipping", "How many unknown outcomes would it take to overturn the comparison?"
    cap = ("For each group comparison, the smallest number of cases with an unknown outcome that, if they had all "
           "died, would remove the difference between the groups. A small number means the comparison rests on the "
           "missing data as much as on the observed data.")
    if not S.known:
        return not_assessed(pid, title, "needs PCR-positive cases with a known outcome", "outcome column in the metadata", cap)
    if not S.unknown:
        return ok(pid, title, cap, type="table", table=table_of(["Grouping", "Comparison", "Cases needed", "Of unknown"], []),
                  note="Every positive case has a recorded outcome, so there is nothing missing that could overturn anything. "
                       "The comparisons still rest on the numbers of cases involved, which the other panels state.")

    field, _curated = S.R.lineage_field()
    groupings = [("State", "state"), ("Sex", "sex"), ("Lineage" if _curated else "Reference group", field)]
    unknown_by = {}
    for r in S.unknown:
        for label, col in groupings:
            unknown_by.setdefault(label, Counter())[str(r.get(col, "") or "").strip() or "Unknown"] += 1

    rows = []
    for label, col in groupings:
        dead_by, total_by = Counter(), Counter()
        for r in S.known:
            g = str(r.get(col, "") or "").strip() or "Unknown"
            total_by[g] += 1
            if r["outcome"] == DEAD:
                dead_by[g] += 1
        groups = [g for g in total_by if total_by[g] >= S.k and g != "Unknown"]
        if len(groups) < 2:
            continue
        groups.sort(key=lambda g: -(dead_by[g] / total_by[g]))
        high, low = groups[0], groups[-1]
        p_high, p_low = dead_by[high] / total_by[high], dead_by[low] / total_by[low]
        if p_high <= p_low:
            continue
        spare = unknown_by.get(label, Counter()).get(low, 0)
        # Add unknown cases of the lower group as deaths, one at a time, until it catches the higher group.
        needed, d, n = None, dead_by[low], total_by[low]
        for extra in range(1, spare + 1):
            if (d + extra) / (n + extra) >= p_high:
                needed = extra
                break
        rows.append([label, f"{high} against {low}", (needed if needed is not None else f"more than {spare}"),
                     spare, f"{100 * p_high:.0f}% against {100 * p_low:.0f}%"])
    if not rows:
        return insufficient(pid, title, 0, 2, f"no grouping has two groups with at least k={S.k} cases of known outcome and a difference to overturn", cap)
    fragile = [r for r in rows if isinstance(r[2], int) and r[2] <= 3]
    note = (f"{len(S.unknown)} of {len(S.pos)} positive case(s) have no recorded outcome. Each row asks how many of the lower group's unknown cases would "
            "have to have died for the two groups to level. ")
    note += (f"{len(fragile)} comparison(s) turn on three cases or fewer, which is not a finding so much as a reminder of what is missing. "
             if fragile else "No comparison here turns on three cases or fewer. ")
    note += ("This is a what-if over the cases that exist, not an imputation: it says how much the missing outcomes would have to differ from the observed "
             "ones, and says nothing about whether they do. Groups below the small-cell limit are left out, so a grouping can be missing here while appearing "
             "elsewhere on the page.")
    return ok(pid, title, cap, type="table",
              table=table_of(["Grouping", "Comparison", "Cases needed", "Unknown outcomes available", "Observed shares"], rows),
              note=note)


def p_survival(S):
    """C4: how long cases take to resolve, and the fatality share once unresolved cases are allowed for."""
    from .. import survival as SV
    pid, title = "o_survival", "How long until an outcome, and what the share who died becomes"
    cap = ("Time from onset to a recorded outcome, using every case for as long as it was observed, with the "
           "share who died recomputed against the cases that have had time to resolve.")
    if not S.pos:
        return not_assessed(pid, title, "needs PCR-positive cases", "PCR result column in the metadata", cap)
    cases, delays = [], []
    for r in S.pos:
        onset = C.month_of(r.get("onset_date")) and _date(r.get("onset_date"))
        last = _date(r.get("outcome_date")) or _date(r.get("hosp_date")) or _date(r.get("collection_date"))
        if onset is None or last is None:
            continue
        days = (last - onset).days
        if days < 0 or days > 365:
            continue                                               # an implausible interval is a data error, not a duration
        outcome = str(r.get("outcome", "")).strip().lower()
        resolved = outcome in ("dead", "alive")
        cases.append({"duration": float(days), "event": 1 if resolved else 0,
                      "died": outcome == "dead", "group": str(r.get("state", "") or "unknown")})
        if resolved:
            delays.append(float(days))
    if len(cases) < 10:
        return insufficient(pid, title, len(cases), 10,
                            "fewer than ten cases have an onset date and a later date to measure to", cap)
    got = SV.run({"cases": cases, "all_cases": len(S.pos), "delays": delays}, {})
    if got["status"] != "ok":
        return insufficient(pid, title, got.get("resolved", 0), SV.MIN_RESOLVED, got["need"], cap)
    curve, fatality = got["curve"], got["fatality"]
    rows = [["Cases with a measurable interval", got["cases"]],
            ["Reached a recorded outcome", got["resolved"]],
            ["Still unresolved at their last date", got["censored"]],
            ["Median days to an outcome", curve["median"] if curve["median"] is not None else "not reached"]]
    if fatality.get("status") == "ok":
        rows.append(["Share who died, complete cases", round(100 * fatality["naive"], 1)])
        rows.append(["Share who died, allowing for unresolved cases", round(100 * fatality["adjusted"], 1)])
        rows.append(["Median onset-to-outcome days", fatality["median_delay_days"]])
    comparison = got.get("comparison") or {}
    note = (f"{got['cases']} case(s) could be measured; {got['censored']} were still unresolved at their last "
            "recorded date and are counted for as long as they were observed rather than dropped. ")
    if fatality.get("status") == "ok":
        note += (f"The complete-case share is {100 * fatality['naive']:.0f}%; allowing for the "
                 f"{100 * (1 - fatality['resolved_share']):.0f}% of cases not yet resolved gives "
                 f"{100 * fatality['adjusted']:.0f}%. ")
    else:
        note += fatality.get("need", "") + " "
    if comparison.get("status") == "ok":
        note += (f"Between {comparison['groups'][0]} and {comparison['groups'][1]} the pace of resolution differs with "
                 f"log-rank p = {comparison['p']:.3g}. ")
    note += ("None of this is a case-fatality rate for the population: these are cases that were tested, sequenced and "
             "recorded, which is a selected set, and the interval measured is between recorded dates rather than "
             "clinical events. Exploratory.")
    return ok(pid, title, cap, type="survival", curve=curve["points"], fatality=fatality, comparison=comparison,
              table=table_of(["What", "Value"], rows), note=note)


def _date(value):
    """A date from the usual formats, or None. Shared by the survival panel."""
    import datetime as _dt
    text = str(value or "").strip()[:10]
    for fmt in ("%Y-%m-%d", "%d/%m/%Y", "%m/%d/%Y", "%Y/%m/%d"):
        try:
            return _dt.datetime.strptime(text, fmt).date()
        except ValueError:
            continue
    return None


def p_bias_bounds(S):
    """C5: how strong an unmeasured difference would have to be to explain each association away."""
    from .. import bias
    pid, title = "o_evalue", "How strong would a hidden difference have to be?"
    cap = ("For each association on this page, the smallest association an unmeasured difference would need to have "
           "with both the group and the outcome to account for the whole effect.")
    if not S.known:
        return not_assessed(pid, title, "needs PCR-positive cases with a known outcome", "outcome column in the metadata", cap)
    baseline = (S.dead / len(S.known)) if S.known else None
    # The estimates come from the panels this pack has already built, which the builder hands over in
    # `built`. Guessing at an attribute that does not exist leaves the panel quietly empty, which looks the
    # same as a run with no associations in it.
    estimates = []
    for panel_id in ("o_lin_or", "o_ct_or", "o_adj_forest", "o_var_forest"):
        got = (getattr(S, "built", None) or {}).get(panel_id)
        if not got or got.get("status") != "ok":
            continue
        for row in (got.get("rows") or []):
            value, lo, hi = row.get("or"), row.get("lo"), row.get("hi")
            if value and value > 0:
                estimates.append({"label": f"{got.get('title', panel_id)}: {row.get('label', '')}".strip(": "),
                                  "odds_ratio": value, "low": lo, "high": hi, "baseline": baseline})
    got = bias.run({"estimates": estimates,
                    "outcomes": {"dead": S.dead, "alive": len(S.known) - S.dead, "unknown": len(S.unknown)}}, {})
    bounds = got.get("outcome_bounds") or {}
    rows = [[r["label"], round(r["odds_ratio"], 3), r["risk_ratio"], r["e_value"],
             (r["e_value_limit"] if not r["interval_includes_no_effect"] else "nothing to explain away")]
            for r in got.get("rows", [])]
    note = ""
    if bounds.get("status") == "ok":
        note += (f"Among {bounds['resolved']} case(s) with a recorded outcome, {100 * bounds['complete_case']:.0f}% died. "
                 f"With {bounds['unknown']} outcome(s) never recorded, that share could be anywhere from "
                 f"{100 * bounds['lowest']:.0f}% to {100 * bounds['highest']:.0f}% depending on how they went, so it is "
                 "not a case-fatality rate. ")
    if rows:
        note += ("An E-value is the smallest association an unmeasured difference would need with both the group and "
                 "the outcome to account for the whole effect. Compare it with the associations that were measured: a "
                 "difference weaker than those cannot explain the finding on its own. The bound for the interval limit "
                 "matters more than the one for the estimate, because an interval that already includes no effect needs "
                 "no explaining away. ")
        if got.get("weakest"):
            note += f"The least robust estimate here is {got['weakest']}. "
    else:
        note += ("No odds ratio on this page could be read for a bound; the outcome bounds above stand on their own. ")
    note += ("The outcome is common here, so an odds ratio overstates a risk ratio and is converted before the bound is "
             "computed. These are bounds, not corrections: nothing here says a confounder exists. Exploratory.")
    if not rows and bounds.get("status") != "ok":
        return insufficient(pid, title, 0, 1, "no estimate and no outcome counts to work from", cap)
    return ok(pid, title, cap, type="table",
              table=table_of(["Estimate", "Odds ratio", "As a risk ratio", "E-value", "E-value for the limit"], rows),
              bounds=bounds, note=note)


def p_power(S):
    pid, title = "o_power", "What size of association could this data detect"
    n = len(S.known)
    if n < 6 or S.dead == 0 or S.alive == 0:
        return insufficient(pid, title, n, 6, "needs outcome-known cases with both deaths and survivors")
    p0 = S.dead / n
    tab = []
    for prev in (0.10, 0.25, 0.50):
        tab.append([f"Binary exposure carried by {int(prev * 100)}% of cases", power_or_binary(n, p0, prev) or "not detectable at any OR up to 40"])
    tab.append(["Continuous predictor (Ct, age): odds ratio per standard deviation", power_or_per_sd(n, p0) or ""])
    return ok(pid, title, f"Smallest odds ratio detectable with 80% power at 5% (two-sided), given the {n} outcome-known cases and {S.dead} deaths ({100 * p0:.0f}%). A normal approximation. "
              "A result smaller than this cannot be told from no association; an unmeasured confounder can still produce one larger.", type="table", table=table_of(["Situation", "Minimum detectable odds ratio"], tab))


# ---------------------------------------------------------------- tab 7: limitations
def p_limits(S):
    pid, title = "o_limits", "What this analysis can and cannot say (with this run's numbers)"
    npos, nk = len(S.pos), len(S.known)
    can = [f"Describe who died and who survived among {nk} sequenced-or-tested PCR-positive cases with a known outcome ({len(S.unknown)} more have none).",
           "Show whether Ct, group or variant differ between those who died and those who survived, with intervals that say how uncertain that is.",
           "State what size of difference this data could have detected, and where it cannot say."]
    cannot = ["Say that a variant, lineage or viral load causes death: confounding by age, delay to care, place and treatment is not removed by adjustment.",
              "Give a case fatality rate: untested, unreported and outcome-unknown cases are missing, and not at random.",
              f"Support firm conclusions from small numbers: with {S.dead} deaths and {S.alive} survivors, {int(min(S.dead, S.alive) / MIN_EPV)} predictor(s) at most give events per variable of {MIN_EPV} or more.",
              "Compare Ct across laboratories or days of illness, or treat a lineage that is really a nearest-reference group as a lineage."]
    follow = ["Record outcome for every case with a defined follow-up window, including 'unknown' reasons.",
              f"Collect onset date and sampling date for all cases (see the live numbers under 'who is missing').",
              "State the variant or group of interest before looking at the data (setting dashboard_focus_variant) to avoid multiple comparisons.",
              f"Increase the number of deaths and survivors: at least {S.min_events} of each are needed before a model is fitted here (setting outcome_min_events)."]
    return ok(pid, title, "The numbers in the text are this run's own.", type="lists", lists=[{"title": "What this analysis can say", "items": can}, {"title": "What it cannot say", "items": cannot}, {"title": "Suggested follow-up", "items": follow}],
              table=table_of(["Section", "Statement"], [["can"] + [x] for x in can] + [["cannot", x] for x in cannot] + [["follow-up", x] for x in follow]))


# ---------------------------------------------------------------- assembly
def _kpis(S):
    n = len(S.known)
    share = f"{100 * S.dead / n:.0f}%" if n >= S.k else "n/a"
    return [kpi("PCR-positive cases", len(S.pos)), kpi("Outcome known", n, f"{len(S.unknown)} unknown"), kpi("Deaths among them", S.dead if S.dead >= S.k or S.dead == 0 else f"<{S.k}"),
            kpi("Share who died", share, "not a case fatality rate"), kpi("Smaller outcome group (events)", min(S.dead, S.alive), f"model minimum {S.min_events}"),
            kpi("Variants tested", len(variant_table(S)["rows"]) if S.muts and n else 0)]


def build(R, **opts) -> dict:
    S = _S(R, **opts)
    funcs = [("o_flow", p_flow), ("o_age", p_age), ("o_sex", p_sex), ("o_state", p_state), ("o_chars", p_chars),
             ("o_ct_dist", p_ct_dist), ("o_ct_share", p_ct_share), ("o_ct_or", p_ct_or),
             ("o_lin_tab", p_lin_tab), ("o_lin_share", p_lin_share), ("o_lin_or", p_lin_or),
             ("o_var_tab", p_var_tab), ("o_var_forest", p_var_forest), ("o_var_focus", p_var_focus),
             ("o_models", p_models), ("o_adj_forest", p_adj_forest), ("o_vif", p_vif), ("o_coef", p_coef),
             ("o_bias", p_bias), ("o_survival", p_survival), ("o_sens", p_sens), ("o_tipping", p_tipping), ("o_evalue", p_bias_bounds), ("o_power", p_power), ("o_limits", p_limits)]
    panels = {}
    for pid, fn in funcs:
        # Panels are built in order and each sees the ones before it through `S.built`, which is how the
        # bias bounds read the odds ratios this pack has already fitted rather than refitting them.
        S.built = panels
        panels[pid] = _guard(fn, pid, pid[2:].replace("_", " ").capitalize())(S)
    kp = _kpis(S)
    tabs = [
        {"id": "cohort", "title": "1 · Cohort", "kpis": [], "panels": ["o_flow", "o_age", "o_sex", "o_state", "o_chars"]},
        {"id": "ct", "title": "2 · Viral load", "kpis": [], "panels": ["o_ct_dist", "o_ct_share", "o_ct_or"]},
        {"id": "lineage", "title": "3 · " + ("Lineage" if S.lin_curated else "Reference group"), "kpis": [], "panels": ["o_lin_tab", "o_lin_share", "o_lin_or"]},
        {"id": "variants", "title": "4 · Variants", "kpis": [], "panels": ["o_var_tab", "o_var_forest", "o_var_focus"]},
        {"id": "models", "title": "5 · Multivariable", "kpis": [], "panels": ["o_models", "o_adj_forest", "o_vif", "o_coef"]},
        {"id": "bias", "title": "6 · Sensitivity & bias", "kpis": [], "panels": ["o_bias", "o_survival", "o_sens", "o_tipping", "o_evalue", "o_power"]},
        {"id": "limits", "title": "7 · Limitations", "kpis": [], "panels": ["o_limits"]},
    ]
    pack = C.pack_payload("outcomes", TITLE, tabs, panels, [{"title": a, "text": b} for a, b in RULES])
    pack["cats"] = [DEAD, ALIVE, "Other"]
    pack["strip"] = [{"l": k["l"], "v": k["v"]} for k in kp]
    pack["exploratory"] = EXPLORATORY
    pack["settings"] = {"min_events": S.min_events, "min_carriers": S.min_carriers, "focus_variant": S.focus, "min_epv": MIN_EPV}
    return pack


PACK = {"kind": "outcomes", "build": build, "js": "pack_outcomes.js"}
