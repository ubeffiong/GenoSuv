"""Interpretation entries for the negatives pack (workstream C: the PCR-negative cohort, LASV read recovery, assay drift, other organisms,
co-detections, unresolved fraction, outcome description, re-prep triage).

Format: see genosuv/dashboard/interp/__init__.py. The 'how' texts follow genosuv/dashboard/negatives.py (and genosuv/audit.py for the verdict rule);
setting values are shown live by the card, never typed here.
"""
from __future__ import annotations

import re
from collections import Counter

from . import generic as G


# ---------------------------------------------------------------- helpers
def _rows(p):
    t = p.get("table") or {}
    cols = t.get("columns") or []
    return [dict(zip(cols, r)) for r in t.get("rows") or []]


def _k(ctx):
    try:
        return int(ctx["R"].k)
    except Exception:                                                                            # noqa: BLE001
        return 5


def _n(x, k):
    """A count as text; a count between 1 and k-1 is never spelled out."""
    x = int(round(x))
    return f"fewer than {k}" if 0 < x < k else f"{x:,}"


def _u(x, k, unit):
    return f"{_n(x, k)} {unit}"


def _pc(a, b):
    return G.pct(a / b) if b else "0%"


def _ci(a, b):
    if b < 10:
        return ""
    lo, hi = G.wilson(a, b)
    return f", 95% CI {G.pct(lo)} to {G.pct(hi)}"


def _ctl(p):
    note = str(p.get("note") or "")
    if "Control-adjusted" in note:
        return "Read evidence is control-adjusted."
    if "UNCONTROLLED" in note:
        return "No usable negative control: these are leads, not calls."
    return ""


def _label_n(rows, key="label", val="n"):
    return [(r.get(key), r.get(val) or 0) for r in rows]


# ---------------------------------------------------------------- readings
def r_cohort(p, ctx):
    k = _k(ctx)
    it = {str(a): b for a, b in (p.get("items") or [])}
    seq = G.num(it.get("Sequenced samples in the table")) or 0
    neg = G.num(it.get("In this analysis (result NEGATIVE)")) or 0
    pos = G.num(it.get("Left out: PCR-positive")) or 0
    oth = G.num(it.get("Left out: result missing or something else")) or 0
    out = [f"{_u(neg, k, 'samples')} of {_n(seq, k)} sequenced samples ({_pc(neg, seq)}) have a PCR result of NEGATIVE and form this analysis; "
           f"{_u(pos, k, 'PCR-positive samples')} and {_u(oth, k, 'samples with another or missing result')} are left out."]
    un = it.get("PCR-negative in the metadata but not matched to a sequenced sample")
    if un is not None:
        out.append(f"{_u(G.num(un) or 0, k, 'PCR-negative samples')} in the metadata could not be matched to a sequenced sample.")
    out.append(str(it.get("Negative control") or ""))
    return [s for s in out if s]


def r_nstack(row_word, what):
    def f(p, ctx):
        k = _k(ctx)
        rows = p.get("rows") or []
        tot = sum(r.get("total") or 0 for r in rows)
        if not rows or not tot:
            return []
        parts = ", ".join(f"{r['group']} {_n(r['total'], k)}" for r in rows[:5])
        out = [f"{_u(tot, k, what)} in {len(rows)} {row_word}{'s' if len(rows) != 1 else ''}: {parts}."]
        cat = Counter()
        for r in rows:
            for c, v in (r.get("parts") or {}).items():
                cat[c] += v
        if cat:
            c, v = max(cat.items(), key=lambda t: t[1])
            out.append(f"Across the groups the largest category is {c} with {_n(v, k)} ({_pc(v, tot)}{_ci(v, tot)}).")
        if "Unknown" in cat and cat["Unknown"]:
            out.append(f"{_pc(cat['Unknown'], tot)} of values are Unknown, so any pattern describes only the recorded part.")
        if p.get("uncontrolled"):
            out.append("No usable negative control: organism candidates here are leads, not calls.")
        return out
    return f


def r_countbars(unit, extra=None):
    def f(p, ctx):
        k = _k(ctx)
        rows = p.get("rows") or []
        tot = sum(r.get("n") or 0 for r in rows)
        if not rows or not tot:
            return []
        top = max(rows, key=lambda r: r.get("n") or 0)
        out = [f"{_u(tot, k, unit)} in {len(rows)} group{'s' if len(rows) != 1 else ''}; the largest is '{top['label']}' with {_n(top['n'], k)} ({_pc(top['n'], tot)}{_ci(top['n'], tot)})."]
        pooled = [r for r in rows if str(r["label"]).startswith("Below k")]
        if pooled:
            out.append(f"{_n(pooled[0]['n'], k)} are in groups below the small-cell limit and pooled.")
        if extra:
            out += extra(p, ctx, rows, tot)
        n = str(p.get("note") or "")
        m = re.search(r"(\d[\d,]*) of (\d[\d,]*) samples have both dates", n)
        if m and extra is None and "dates" in n:
            out.append(f"{_n(int(m.group(1).replace(',', '')), k)} of {m.group(2)} samples have both dates; the others cannot be placed in a band.")
        return out
    return f


def _type_extra(p, ctx, rows, tot):
    k = _k(ctx)
    dbs = [r for r in rows if re.search(r"dbs|dried", str(r["label"]), re.I)]
    if dbs:
        return [f"Dried blood spots are {_pc(dbs[0]['n'], tot)} of the cohort; this specimen type usually yields less nucleic acid, which lowers the chance of any read evidence."]
    return []


def r_quality(p, ctx):
    rows = _rows(p)
    out = []
    for r in rows[:4]:
        n = r.get("Samples with a value")
        if str(r.get("Median")) == "hidden":
            out.append(f"{r.get('Field')}: fewer than {_k(ctx)} samples have a value, so no summary is shown.")
        else:
            out.append(f"{r.get('Field')}: median {r.get('Median')} (middle half {r.get('Middle half (IQR)')}) over {_n(G.num(n) or 0, _k(ctx))} samples.")
    miss = p.get("missing") or []
    if miss:
        out.append(f"{len(miss)} quality field{'s' if len(miss) != 1 else ''} not recorded ({'; '.join(m.split(':')[0] for m in miss)}), so the re-prep rules cannot use them.")
    return out[:4]


def r_thresholds(p, ctx):
    it = {str(a): b for a, b in (p.get("items") or [])}
    out = [f"This run required breadth of at least {it.get('LASV evidence: breadth at 10x at least')} at 10x (strong) or {it.get('LASV evidence: breadth at 1x at least')} at 1x (low-level) and "
           f"{it.get('LASV evidence: fold over the negative control at least')}-fold over the control; other organisms need {it.get('Other organisms: reads at least')} reads and "
           f"{it.get('Other organisms: reads per million at least')} reads per million."]
    out.append(f"Thresholds {'match the shipped defaults' if str(it.get('Same as the shipped defaults')) == 'yes' else 'were changed from the shipped defaults'}; "
               f"{'a negative control was sequenced' if p.get('control') else 'no usable negative control was found'}.")
    if p.get("hash"):
        out.append(f"Threshold hash {str(p['hash'])[:12]}, verdict files written {p.get('run_time') or 'at an unknown time'}: compare both with a dated protocol before calling them pre-registered.")
    return out


def r_reads(p, ctx):
    k = _k(ctx)
    pts = p.get("points") or []
    n = len(pts)
    if not n:
        return []
    pos = [x for x in pts if (x.get("reads") or 0) > 0]
    cc = Counter(x.get("call") for x in pts)
    lab = p.get("calls") or {}
    out = [f"{_u(len(pos), k, 'of the')} {_n(n, k)} samples ({_pc(len(pos), n)}) have at least one read mapping to the LASV panel; reads alone are not infection."]
    named = [f"{lab.get(c, c)} {_n(v, k)}" for c, v in cc.most_common() if c != "NO_LASV_EVIDENCE"]
    if named:
        out.append("Pipeline verdicts: " + "; ".join(named) + ".")
    reads = sorted(x.get("reads") or 0 for x in pts)
    out.append(f"The median is {G.v_fmt(reads[n // 2])} mapped reads; the highest sample has {G.v_fmt(reads[-1])}. {_ctl(p) or ''}".strip())
    return out


def r_categories(p, ctx):
    k = _k(ctx)
    rows = p.get("rows") or []
    tot = sum(r["n"] for r in rows)
    out = []
    for r in rows[:3]:
        out.append(f"{r['label']}: {_n(r['n'], k)} of {_n(tot, k)} samples ({_pc(r['n'], tot)}{_ci(r['n'], tot)}).")
    c = _ctl(p)
    if c:
        out.append(c)
    return out


def r_recdetail(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    n = len(rows)
    strong = sum(1 for r in rows if "strong" in str(r.get("Verdict")))
    mm = sum(1 for r in rows if str(r.get("Primer/probe sites")) == "oligo mismatch")
    out = [f"{_u(n, k, 'samples')} are listed as candidates for confirmatory testing: {_n(strong, k)} with strong and {_n(n - strong, k)} with low-level read evidence."]
    b10 = sorted(G.num(r.get("Breadth 10x")) for r in rows if G.num(r.get("Breadth 10x")) is not None)
    if b10:
        out.append(f"Breadth at 10x ranges from {G.v_fmt(b10[0])} to {G.v_fmt(b10[-1])} across them.")
    if any(str(r.get("Primer/probe sites")) != "needs the assay table" for r in rows):
        out.append(f"{_n(mm, k)} of the {_n(n, k)} carry a mismatch in a deployed primer or probe site.")
    return out


def r_breakdown(p, ctx):
    k = _k(ctx)
    rows = p.get("rows") or []
    tot = sum(r["n"] for r in rows)
    out = [f"Among {_u(tot, k, 'samples')} with LASV read evidence: " + "; ".join(f"{r['label']} {_n(r['n'], k)}" for r in rows) + "."]
    div = next((r for r in rows if str(r["label"]).startswith("Divergent")), None)
    if div and tot >= 10:
        out.append(f"The divergent share is {_pc(div['n'], tot)}{_ci(div['n'], tot)}.")
    elif tot:
        out.append("The cohort is too small for an interval on these shares; read them as a list, not a rate.")
    return out


def _cells(p):
    ol = p.get("oligos") or []
    rows = p.get("rows") or []
    per = Counter()
    term = 0
    total = 0
    for r in rows:
        for i, ps in (r.get("cells") or {}).items():
            for x in ps:
                total += 1
                per[f"{ol[int(i)]['assay']} {ol[int(i)]['oligo']}"] += 1
                term += 1 if x.get("term") else 0
    return ol, rows, per, term, total


def r_map(p, ctx):
    k = _k(ctx)
    ol, rows, per, term, total = _cells(p)
    out = [f"{_u(len(rows), k, 'divergent samples')} carry {_n(total, k)} mismatches across {len(ol)} oligo{'s' if len(ol) != 1 else ''}; {_n(term, k)} of them fall in the 3' terminal five bases."]
    if per:
        o, v = per.most_common(1)[0]
        out.append(f"The most affected oligo is {o} with {_n(v, k)} mismatch(es).")
    return out


def r_calls(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    n = len(rows)
    mm = sum(G.num(r.get("Mismatches (all oligos)")) or 0 for r in rows)
    three = sum(1 for r in rows if (G.num(r.get("At the 3' end")) or 0) > 0)
    grp = Counter(str(r.get("Lineage or group")) for r in rows)
    out = [f"{_u(n, k, 'divergent samples')} with {_n(mm, k)} mismatches in total; {_n(three, k)} carry at least one at the 3' end."]
    if grp:
        out.append("By lineage or group: " + "; ".join(f"{g} {_n(v, k)}" for g, v in grp.most_common(3)) + ".")
    return out


def r_mmdetail(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    col = next((c for c in (p.get("table") or {}).get("columns", []) if c.startswith("Positions")), None)
    term = sum(1 for r in rows if "*" in str(r.get(col)))
    return [f"{_u(len(rows), k, 'sample-oligo rows')} listed; {_n(term, k)} include a mismatch marked * (3' terminal five bases)."]


def r_freq(p, ctx):
    k = _k(ctx)
    rows = p.get("rows") or []
    tot = sum(r["n"] for r in rows)
    out = [f"{len(rows)} organism group{'s' if len(rows) != 1 else ''}: " + "; ".join(f"{r['label']} {_n(r['n'], k)}" for r in rows[:4]) + "."]
    out.append(("No usable negative control: all of these are candidates that cannot be called." if p.get("uncontrolled") else "A negative control was used, so these are control-adjusted candidates.")
               + " One sample can appear under more than one organism.")
    return out


def r_scatter(p, ctx):
    k = _k(ctx)
    pts = p.get("points") or []
    det = [x for x in pts if x.get("detected")]
    taxa = sorted({x["taxon"] for x in det})
    r = p.get("rule") or {}
    out = [f"{_u(len(pts), k, 'organism calls')} were screened; {_n(len(det), k)} meet the rule ({r.get('min_reads')} reads, {r.get('min_rpm')} reads per million, {r.get('fold')}-fold over the control)."]
    if taxa:
        out.append(f"Organisms meeting it: {', '.join(taxa[:5])}.")
    ctl = [x for x in pts if (x.get("ntc_rpm") or 0) > 0]
    if ctl:
        out.append(f"{_n(len(ctl), k)} calls have a nonzero control value in the same organism, which is the contamination floor.")
    return out


def r_amatrix(p, ctx):
    k = _k(ctx)
    rows = p.get("rows") or []
    cols = p.get("cols") or []
    called = sum(1 for r in rows for v in r["v"] if v == 2)
    sub = sum(1 for r in rows for v in r["v"] if v == 1)
    return [f"{_u(len(rows), k, 'samples')} with at least one call across {len(cols)} organism{'s' if len(cols) != 1 else ''}: {_n(called, k)} cells meet the rule and {_n(sub, k)} show reads that do not."]


def r_adetail(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    c = Counter(str(r.get("Status")) for r in rows)
    return [f"{_u(len(rows), k, 'organism calls')}: " + "; ".join(f"{s} {_n(v, k)}" for s, v in c.most_common(4)) + "."]


def r_comatrix(p, ctx):
    k = _k(ctx)
    g = p.get("grid") or []
    orgs = p.get("orgs") or []
    vals = []
    hidden = 0
    for i, row in enumerate(g):
        for j, v in enumerate(row):
            if j <= i or v is None:
                continue
            if G.is_suppressed(v):
                hidden += 1
            elif (G.num(v) or 0) > 0:
                vals.append((G.num(v), orgs[i], orgs[j]))
    out = []
    if vals:
        v, a, b = max(vals)
        out.append(f"The most common pair is {a} with {b} in {_n(v, k)} samples.")
    out.append(f"{hidden} pair{'s are' if hidden != 1 else ' is'} withheld because fewer than {k} samples carry both.")
    return out


def r_batch(p, ctx):
    rows = _rows(p)
    sus = [r.get("Organism") for r in rows if str(r.get("Status")) != "ok"]
    out = [f"{len(rows)} organism{'s' if len(rows) != 1 else ''} checked against the control; {len(sus)} {'are' if len(sus) != 1 else 'is'} contamination-suspect"
           + (f" ({', '.join(map(str, sus[:4]))})." if sus else ".")]
    if p.get("note"):
        out.append(str(p["note"]).split(". ")[-1].strip().rstrip(".") + ".")
    return out


def r_codetected(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    sus = sum(1 for r in rows if str(r.get("Contamination status")).startswith("contamination-suspect"))
    nobatch = sum(1 for r in rows if str(r.get("Batch")) == "no batch info")
    return [f"{_u(len(rows), k, 'samples')} carry two or more organisms; {_n(sus, k)} include a contamination-suspect organism.",
            ("No batch is recorded for them, so a shared reagent lot or plate cannot be examined." if nobatch == len(rows) and rows else "Batch is recorded for some of them.")]


def r_fraction(p, ctx):
    k = _k(ctx)
    rows = p.get("rows") or []
    n = sum(r["n"] for r in rows)
    u = sum(r["u"] for r in rows)
    if not n:
        return []
    out = [f"{_n(u, k)} of {_n(n, k)} samples ({_pc(u, n)}{_ci(u, n)}) are unresolved: no LASV candidate and no other-organism candidate."]
    if len(rows) > 1:
        hi = max(rows, key=lambda r: r["frac"])
        lo = min(rows, key=lambda r: r["frac"])
        ov = hi["ci"] and lo["ci"] and hi["ci"][0] <= lo["ci"][1]
        out.append(f"The highest stratum is '{hi['label']}' at {G.pct(hi['frac'])} (n={_n(hi['n'], k)}) and the lowest '{lo['label']}' at {G.pct(lo['frac'])} (n={_n(lo['n'], k)}); "
                   + ("their intervals overlap, so the data do not separate them." if ov else "their intervals do not overlap."))
    return out


def r_unr_table(p, ctx):
    rows = _rows(p)
    by = Counter(str(r.get("Stratified by")) for r in rows)
    fr = [(G.num(r.get("Fraction")) or 0, r) for r in rows]
    out = [f"{len(rows)} strata across {len(by)} stratifier{'s' if len(by) != 1 else ''} ({', '.join(by)})."]
    if fr:
        f, r = max(fr, key=lambda t: t[0])
        out.append(f"The highest unresolved fraction is {G.pct(f)} in '{r.get('Stratum')}' ({r.get('Stratified by')}), 95% interval {r.get('95% interval (Wilson)')}.")
    return out


def r_outdesc(p, ctx):
    k = _k(ctx)
    bl = p.get("blocks") or []
    out = []
    for b in bl[:3]:
        rows = b.get("rows") or []
        tot = sum(r["total"] for r in rows)
        out.append(f"{b['name']}: {_u(tot, k, 'samples')} in {len(rows)} outcome group{'s' if len(rows) != 1 else ''} (" + ", ".join(f"{r['group']} {_n(r['total'], k)}" for r in rows) + ").")
    out.append("No test or adjustment was applied; cells below the small-cell limit are pooled.")
    return out[:4]


def r_schematic(p, ctx):
    k = _k(ctx)
    st = p.get("stages") or []
    nums = [int(x.replace(",", "")) for s in st for x in re.findall(r"\d[\d,]*", str(s.get("note")))]
    sent = []
    m = re.search(r"(\d[\d,]*) of (\d[\d,]*) here have a known outcome", " ".join(str(s.get("note")) for s in st))
    if m:
        a, b = int(m.group(1).replace(",", "")), int(m.group(2).replace(",", ""))
        sent.append(f"Of {_u(b, k, 'sequenced PCR-negative samples')}, {_n(a, k)} ({_pc(a, b)}) have a known outcome, so {_pc(b - a, b)} drop out at the last selection step.")
    sent.append("The other steps are not observed in this dataset, so how far the cohort differs from all febrile patients cannot be measured here.")
    return sent


def r_rpscatter(p, ctx):
    k = _k(ctx)
    pts = p.get("points") or []
    c = Counter(x["tier"] for x in pts)
    und = sum(1 for x in pts if x.get("und"))
    return [f"{_u(len(pts), k, 'unresolved samples')}: " + "; ".join(f"{t} {_n(v, k)}" for t, v in c.most_common()) + ".",
            f"{_n(und, k)} have at least one criterion undeterminable because a field is missing; missing never counts as met."]


def r_tiers(p, ctx):
    k = _k(ctx)
    rows = p.get("rows") or []
    tot = sum(r["n"] for r in rows)
    out = [f"{_u(tot, k, 'unresolved samples')} are tiered: " + "; ".join(f"{r['label']} {_n(r['n'], k)} ({_pc(r['n'], tot)})" for r in rows) + "."]
    return out


def r_rpcand(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    cols = [c for c in (p.get("columns") or []) if c not in ("Sample", "Tier")]
    und = {c: sum(1 for r in rows if r.get(c) == "undeterminable") for c in cols}
    miss = {c: sum(1 for r in rows if r.get(c) == "missed") for c in cols}
    top = max(miss, key=miss.get) if miss else None
    out = [f"{_u(len(rows), k, 'unresolved samples')} are listed with {len(cols)} criteria each."]
    if top and miss[top]:
        out.append(f"The criterion most often missed is {top} ({_n(miss[top], k)} samples).")
    mu = max(und, key=und.get) if und else None
    if mu and und[mu]:
        out.append(f"The criterion most often undeterminable is {mu} ({_n(und[mu], k)} samples): the field is not recorded.")
    return out


def r_rpalt(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    c = Counter()
    for r in rows:
        for x in str(r.get("Criteria missed")).split(", "):
            if x:
                c[x] += 1
    return [f"{_u(len(rows), k, 'samples')} are not suitable for unbiased re-preparation; criteria missed: " + "; ".join(f"{a} {_n(b, k)}" for a, b in c.most_common(4)) + "."]


# ---------------------------------------------------------------- text
PACK = {
    "why": "A PCR-negative result in a suspected case can be a true negative, a missed LASV infection (assay drift, low titre) or another illness; sequencing the negatives is a way to tell which, and to improve the assay and the case definition.",
    "informs": "It can inform which negatives to follow up and which assays to review; every finding here is a lead for confirmatory testing by the laboratory, not a diagnosis.",
    "cautions": ["Read evidence is a candidate, not a detection, and is uncontrolled unless a negative control was sequenced and named.",
                 "Thresholds are operational defaults fixed by this run's settings; they are not validated cut-offs.",
                 "Reads are not infection: contamination, carry-over and index hopping also produce reads that map to a reference."],
}

CAND = "A candidate is a lead for confirmatory testing, not a detection or a diagnosis."
DESC = "Deaths and survivors among test-negative patients reflect who was referred, tested and sequenced as much as the illness."
AUDIT = ["neg_min_breadth10", "neg_min_breadth1", "neg_min_fold", "ntc_ids"]
ORG = ["min_reads", "min_rpm", "ntc_fold", "ntc_ids", "kraken_targets"]
REPREP = ["reprep_min_rin", "reprep_max_days", "reprep_min_volume_ul", "reprep_min_complexity", "reprep_sample_types"]
UNR = "Unresolved means neither a LASV candidate nor an other-organism candidate; it does not mean the sample is empty of pathogens."
BIAS = "Who was sequenced is not a random sample of PCR-negative patients, so fractions describe this cohort only."
STRAT = ["Fractions come with Wilson 95% intervals; strata below the small-cell limit are pooled. Overlapping intervals mean the data do not separate the strata.",
         "No test is applied and strata are not adjusted for each other."]

# The research question each panel answers; the panel shows it under its title and the card opens with it.
QUESTIONS = {
    "cohort_definition": "Which test-negative samples are in this analysis?",
    "coh_age": "Does age differ between the outcome groups among these samples?",
    "coh_sex": "Does the outcome differ between the sexes among these samples?",
    "coh_type": "What kinds of sample are these?",
    "coh_time": "How long did these samples wait before processing?",
    "coh_quality": "How good were the samples and libraries themselves?",
    "rec_thresholds": "What detection thresholds and controls does this analysis rest on?",
    "rec_reads": "How many reads in each negative sample map to the target pathogen?",
    "rec_categories": "How do the negatives split between genuinely negative and something else?",
    "rec_detail": "Which negatives carry read evidence of the target pathogen?",
    "drift_breakdown": "Are the unexplained negatives divergent, or simply low titre?",
    "drift_map": "Where do the divergent samples mismatch the assay?",
    "drift_calls": "Which samples look divergent from the assay's targets?",
    "drift_detail": "What does the mismatch evidence look like per sample?",
    "aet_freq": "Which other organisms were detected, and in how many samples?",
    "aet_scatter": "How strong is the detection evidence for each organism?",
    "aet_matrix": "Which organisms were found in which samples?",
    "aet_detail": "What does each organism call rest on?",
    "cod_matrix": "Which organisms are found together?",
    "cod_batch": "Could the detections be contamination from the control?",
    "cod_samples": "Which samples carry more than one organism?",
    "unr_rin": "Does the unresolved share follow sample integrity?",
    "unr_time": "Does the unresolved share follow the time to processing?",
    "unr_lib": "Does the unresolved share follow library complexity?",
    "unr_type": "Does the unresolved share differ by sample type?",
    "unr_table": "What is the unresolved share within each stratum?",
    "out_description": "What outcomes do the test-negative cases have?",
    "out_organisms": "Do the candidate organisms differ between outcome groups?",
    "out_schematic": "Why can outcomes among test-negatives mislead?",
    "out_table": "How do outcomes line up with what was found in each sample?",
    "rp_scatter": "Which samples are worth preparing again?",
    "rp_tiers": "How do the re-preparation candidates tier?",
    "rp_candidates": "Which specific samples should be prepared again?",
    "rp_alternatives": "What should be done with samples not worth preparing again?",
}


ENTRIES = {
    "cohort_definition": {
        "what": "Which samples make up this analysis and how many were left out.",
        "why": "Every number in the pack counts PCR-negative samples only, so the definition has to be explicit before any result is read.",
        "how": ["Rows of the sample table whose result column says NEGATIVE are the cohort; PCR-positive and other or missing results are counted and left out.",
                "If the cleaned metadata is present, PCR-negatives in it that never reached a sequenced sample are counted separately."],
        "settings": ["ntc_ids"],
        "significance": ["There is nothing to test: read the counts, and check that the left-out groups are what you expect."],
        "informs": "It can inform whether the cohort matches the case definition in the protocol; the laboratory network or study lead decides that.",
        "cautions": ["The table records PCR result, not which assay targets were negative; the case definition comes from the protocol.",
                     "Only sequenced samples appear, so negatives that were never sequenced are invisible here.",
                     "A missing or misspelt result value drops a sample into 'something else'."],
        "reading": r_cohort,
    },
    "coh_age": {
        "what": "Age bands of the PCR-negative cohort, split by recorded outcome.",
        "why": "Age and outcome frame who is in the cohort before any sequencing result is read.",
        "how": ["Ages from the sample table are put in bands (six bands for 60 or more samples, three otherwise) and counted within each outcome group; groups and categories below the small-cell limit are pooled."],
        "significance": ["Counts only; no test and no adjustment. Compare bands with what you know of who attends the referral sites."],
        "informs": "It can inform interpretation of the later panels and whether children or older adults are under-represented.",
        "cautions": [DESC, "Unknown age or outcome is its own group and can be large.", "Pooled cells hide detail on purpose."],
        "reading": r_nstack("outcome group", "samples"),
    },
    "coh_sex": {
        "what": "Female and male counts of the cohort within each outcome group.",
        "why": "To describe the cohort and to see whether one sex is missing from the sequenced negatives.",
        "how": ["Values m/male and f/female are counted within each outcome group; anything else is Unknown. Small groups and categories are pooled."],
        "significance": ["Counts only; no test and no adjustment."],
        "informs": "It can inform interpretation of the later panels.",
        "cautions": [DESC, "A sex imbalance can reflect who is tested, not who is ill.", "Unknown values are shown, not guessed."],
        "reading": r_nstack("outcome group", "samples"),
    },
    "coh_type": {
        "what": "The specimen types received for the PCR-negative samples.",
        "why": "Whole blood and plasma suit unbiased sequencing, dried blood spots recover less; the mix limits what read recovery can show.",
        "how": ["Specimen types from the sample table are counted (lower-cased); types below the small-cell limit are pooled into one group."],
        "significance": ["Counts only. A large share of low-yield types lowers the expected recovery."],
        "informs": "It can inform specimen collection guidance and the re-prep suitability rules.",
        "cautions": ["Free-text types that differ only in spelling split counts.", "Type is recorded by sites with differing practice.", "Pooled types are not zero."],
        "reading": r_countbars("samples", _type_extra),
    },
    "coh_time": {
        "what": "Days between sample collection and sequencing.",
        "why": "RNA degrades with time and temperature, so long delays reduce the chance of any detection.",
        "how": ["Where both dates exist and sequencing is not before collection, the difference in days is placed in six bands; bands below the small-cell limit are pooled."],
        "significance": ["Counts only. The re-prep rules use a maximum days setting (an operational default, not validated)."],
        "informs": "It can inform logistics: transport and storage time between site and sequencing laboratory.",
        "cautions": ["Only samples with both dates are counted.", "Date errors or format problems drop samples silently from the bands.", "Collection to sequencing is not collection to extraction."],
        "settings": ["reprep_max_days"],
        "reading": r_countbars("samples"),
    },
    "coh_quality": {
        "what": "Median and middle half of the sample and library quality fields the laboratory recorded.",
        "why": "These fields drive the re-prep triage; it matters which of them exist at all.",
        "how": ["For reads after cleaning (from the mapping statistics), RIN, residual volume, library complexity and days to sequencing, the median and the 25th to 75th percentile are computed over samples with a value; a field with fewer samples than the small-cell limit is hidden.",
                "Fields that are not in the sample table are listed as missing, never guessed."],
        "significance": ["Descriptive only; compare medians with the re-prep criteria in the triage tab."],
        "informs": "It can inform which quality fields to record routinely so the triage can be applied.",
        "cautions": ["RIN and complexity are not measured by every protocol.", "Medians hide a tail of very poor samples.", "Complexity on a 0-100 scale is converted to 0-1 only in the re-prep rules."],
        "reading": r_quality,
    },
    "rec_thresholds": {
        "what": "The detection thresholds this run used, whether they are the shipped defaults, and whether a negative control exists.",
        "why": "A verdict only means something with its threshold and its control known; 'pre-registered' needs thresholds fixed before the data were looked at.",
        "how": ["Thresholds are the settings of the run (else the code defaults). A hash is computed over exactly the thresholds and control ids, and the time the verdict files were written is shown.",
                "A file cannot show that the thresholds were set in advance; the hash lets you compare it with a dated protocol."],
        "settings": AUDIT + ORG,
        "significance": ["There is nothing to test. A threshold changed from its default after seeing data is a different analysis, not a refinement."],
        "informs": "It can inform an audit trail for the analysis; the study lead decides whether it counts as pre-registered.",
        "cautions": ["Thresholds are operational defaults, not validated limits.", "Without a negative control, detections are uncontrolled and cannot be called.",
                     "The hash covers thresholds and control ids, not the whole parameter file (that hash is also recorded).",
                     "Breadth is not measured for the other-organism screen: Kraken2 classifies reads and gives no coverage."],
        "reading": r_thresholds,
    },
    "rec_reads": {
        "what": "Reads mapping to the LASV panel for each PCR-negative sample, on a log scale, coloured by the pipeline's verdict.",
        "why": "It shows whether PCR-negative samples carry LASV read evidence and how far that sits above noise.",
        "how": ["Mapped reads and total reads come from the mapping statistics; reads per million is mapped divided by total times one million.",
                "The verdict is the pipeline's own (negatives audit): strong if breadth at 10x and fold over the control reach their thresholds, low-level if breadth at 1x does, signal at the floor if breadth is met but the control or index-hopping floor is not exceeded."],
        "settings": AUDIT,
        "significance": ["Judge a sample by its verdict and breadth, not by read count alone: a few reads in one spot are not a genome.",
                         "Breadth thresholds are operational defaults, not validated."],
        "informs": "It can inform which negatives to re-test by an independent method, usually decided by the laboratory.",
        "cautions": [CAND, "Without a negative control the verdicts are not control-adjusted.", "Reads are not infection: index hopping, barcode bleed and carry-over from a positive run produce reads in true negatives.",
                     "Reads depend on depth and capture; zero reads at low depth is not absence."],
        "reading": r_reads,
    },
    "rec_categories": {
        "what": "How many PCR-negative samples fall in each verdict category of the negatives audit.",
        "why": "It gives the headline: what share of negatives carry LASV read evidence.",
        "how": ["The audit's verdict for each negative sample is counted; categories below the small-cell limit are pooled.",
                "Rule (genosuv/audit.py): strong = breadth at 10x and fold over the control reach their thresholds; low-level = breadth at 1x does; floor = breadth met but not above the control; else none."],
        "settings": AUDIT,
        "significance": ["Shares come with Wilson intervals from counting noise only; they do not correct for who was sequenced."],
        "informs": "It can inform whether a missed-detection problem is plausible and how many samples deserve follow-up.",
        "cautions": [CAND, "A share among sequenced negatives is not a rate of missed infection in all negatives.", "The audit thresholds are operational defaults.", "No control means no category is called."],
        "reading": r_categories,
    },
    "rec_detail": {
        "what": "The PCR-negative samples with LASV read evidence, with breadth, fold over control and the primer-site status.",
        "why": "These are the leads for confirmatory testing and for the divergent-or-low-titre question.",
        "how": ["The audit's candidates (strong or low-level verdicts) are listed with reads, reads per million, breadth, fold over the control and the pipeline's notes.",
                "Primer-site status is taken from the assay results when an assay table exists: any scored oligo mismatch = oligo mismatch; all oligos fully called with none = clean."],
        "settings": AUDIT + ["assays"],
        "significance": ["Higher breadth and a larger fold over the control make a candidate more credible; there is no formula that turns them into a probability."],
        "informs": "It can inform the confirmatory-testing list; the laboratory decides what to re-test.",
        "cautions": [CAND, "Rows use anonymous labels and technical fields only.", "Clean oligo sites mean none were found, not that the assay works.", "Lineage shown is a nearest-reference group unless a curated lineage exists."],
        "reading": r_recdetail,
    },
    "drift_breakdown": {
        "what": "Of the samples with LASV read evidence, how many have clean primer and probe sites (low titre) and how many carry a mismatch (possible drift).",
        "why": "The two explanations call for different remedies: deeper sequencing and re-preparation versus assay redesign.",
        "how": ["Each sample with LASV read evidence is classed from the assay results: divergent if any scored oligo has a mismatch, low titre if every oligo of every assay was fully called with none, undeterminable otherwise, none if there is no genome.",
                "Groups below the small-cell limit are pooled."],
        "settings": ["assays"],
        "significance": ["Small cohorts give wide uncertainty; no interval is shown below 10 samples."],
        "informs": "It can inform whether to review assay design or to improve input; the assay owner and laboratory decide.",
        "cautions": ["In-silico mismatch is not wet-lab failure; it must be re-tested.", "Undeterminable is expected when low coverage leaves N under an oligo.",
                     "All assays in the table are assumed to have been run on every negative, which the data do not record.", "Low titre is inferred from absence of mismatch, not measured."],
        "reading": r_breakdown,
    },
    "drift_map": {
        "what": "Where mismatches fall along each deployed primer and probe in divergent samples, counted from the 3' end.",
        "why": "Mismatches in the last five bases of a primer's 3' end are the ones most likely to hinder extension.",
        "how": ["For each divergent sample and oligo, mismatch positions from the assay results are converted to distance from the oligo's 3' end (1 = terminal) using the length from your assay table; * marks the pipeline's own 3' terminal-five flag."],
        "settings": ["assays"],
        "significance": ["A mismatch in the 3' terminal five bases is weighted more than an internal one by convention; the weighting is not calibrated."],
        "informs": "It can inform primer or probe redesign and which oligo to test in the wet laboratory.",
        "cautions": ["The 3' terminal weighting is a convention, not a measurement.", "A probe's 3' end does not extend, so a probe mismatch means something different.", "Positions rest on the consensus genome, which can contain errors.", "Mismatch does not show the assay failed."],
        "reading": r_map,
    },
    "drift_calls": {
        "what": "Lineage or group and mismatch count for each divergent sample.",
        "why": "Drift is judged against the lineage the assay was designed on.",
        "how": ["For each divergent sample, mismatches over all its oligos are summed, those marked at the 3' end are counted, and the lineage field (or nearest-reference group) is shown."],
        "significance": ["Counts only; compare lineages with the design lineage from your assay documentation."],
        "informs": "It can inform whether divergence clusters in one lineage, which can guide assay updates.",
        "cautions": ["Groups below the nearest-reference label are not lineages.", "Few samples cannot show clustering.", "Counts of mismatches ignore their position except the 3' flag."],
        "reading": r_calls,
    },
    "drift_detail": {
        "what": "A position-by-position list of mismatches per divergent sample and oligo.",
        "why": "It is the evidence behind the map, for the person designing the re-test.",
        "how": ["The same rows as the mismatch map in table form, with positions from the 3' end and the pipeline's status for the site."],
        "settings": ["assays"],
        "significance": ["A * marks the 3' terminal five bases. Read position and base together, not the count alone."],
        "informs": "It can inform the design of corrected oligos.",
        "cautions": ["Anonymous labels only.", "Consensus errors can create apparent mismatches.", "Mismatch is in-silico evidence only."],
        "reading": r_mmdetail,
    },
    "aet_freq": {
        "what": "How many PCR-negative samples meet the detection rule for each organism, with LASV read evidence alongside.",
        "why": "PCR-negative suspected cases may have another infection; this shows which candidates sequencing finds.",
        "how": ["Organisms the screen called (reads, reads per million and fold over the control all at their thresholds) are counted per sample; LASV candidates come from the negatives audit; groups below the small-cell limit are pooled."],
        "settings": ORG,
        "significance": ["Counts only; a sample can count under several organisms."],
        "informs": "It can inform which alternative diagnoses to test for and whether the case definition is too broad.",
        "cautions": [CAND, "A detected organism is not necessarily the reason for the illness: colonisers and contaminants are common.", "Only organisms in the target list can be found.", "Without a control the numbers are uncontrolled."],
        "reading": r_freq,
    },
    "aet_scatter": {
        "what": "Every organism call plotted as reads against reads per million, with the rule's minimums shaded.",
        "why": "It shows how far calls sit beyond the thresholds and which are borderline.",
        "how": ["Each point is an organism in a sample, with reads, reads per million and the control's highest value for that organism; the fold-over-control rule is applied on top of the minimums."],
        "settings": ORG,
        "significance": ["Points close to a threshold are fragile: a small change in the setting moves them."],
        "informs": "It can inform whether the thresholds suit this data.",
        "cautions": ["Breadth is not available: Kraken2 classifies reads and does not give coverage.", "Thresholds are operational defaults, not validated.", "Near-identical relatives can be misclassified.", CAND],
        "reading": r_scatter,
    },
    "aet_matrix": {
        "what": "Which samples carry which organisms: dark where the rule is met, light where reads exist but do not meet it.",
        "why": "It shows whether calls cluster in a few samples or organisms.",
        "how": ["Rows are samples with at least one call (anonymous labels), columns are called organisms; a cell is dark if called, light if reads were found but not called."],
        "settings": ORG,
        "significance": ["Patterns across rows are descriptive; light cells are not detections."],
        "informs": "It can inform which samples to review for mixed infections or contamination.",
        "cautions": [CAND, "Shared organisms across samples can reflect a reagent contaminant.", "Light cells show reads that did not meet the rule."],
        "reading": r_amatrix,
    },
    "aet_detail": {
        "what": "Each organism read found in the cohort with reads, reads per million, the control value and the call status.",
        "why": "It is the full evidence for the call counts.",
        "how": ["Every row of the other-organism screen with reads is listed; control-adjusted reads per million is the sample value minus the control's highest value (not below zero); status follows the rule in order: read minimum, reads-per-million minimum, contamination floor."],
        "settings": ORG,
        "significance": ["Control-adjusted values near zero mean the signal is not above the control."],
        "informs": "It can inform which calls to check with a second method.",
        "cautions": [CAND, "Subtracting the control is a simple adjustment, not a model.", "Anonymous labels only.", "A single control may not represent every batch."],
        "reading": r_adetail,
    },
    "cod_matrix": {
        "what": "Pairs of organisms found in the same sample, including LASV read evidence.",
        "why": "Co-detections may be true mixed infection, a contaminated reagent or carry-over from a high-load sample.",
        "how": ["For samples with two or more organisms, each pair is counted once; a pair carried by fewer samples than the small-cell limit is hidden."],
        "significance": ["Counts only; a hidden cell is not zero."],
        "informs": "It can inform contamination investigation and clinical review of mixed findings.",
        "cautions": ["A co-detection is not necessarily co-infection.", "Common contaminants appear together by chance.", "Cells below the limit are withheld.", CAND],
        "reading": r_comatrix,
    },
    "cod_batch": {
        "what": "For each organism, the negative control's highest reads per million against the highest sample value.",
        "why": "An organism whose control signal is a large fraction of the sample signal may be reagent contamination.",
        "how": ["For each organism, the highest control value and the highest PCR-negative sample value are compared; the ratio above the flag fraction (one over the fold-over-control setting) is marked contamination-suspect."],
        "settings": ["ntc_ids", "ntc_fold"],
        "significance": ["A ratio above the flag fraction is a prompt to look, not a verdict; the flag fraction follows the fold-over-control setting, an operational default."],
        "informs": "It can inform reagent lot checks and repeat extractions; the laboratory decides.",
        "cautions": ["Needs a control sequenced with the run and named in the settings.", "Without batch information contamination cannot be localised to a plate.", "One control does not cover every extraction batch.", "Highest values are driven by single samples."],
        "reading": r_batch,
    },
    "cod_samples": {
        "what": "Each sample with two or more organisms, its batch if recorded and whether an organism is contamination-suspect.",
        "why": "To follow co-detections back to samples and batches.",
        "how": ["Samples with at least two organisms (LASV evidence counts as one) are listed; contamination-suspect uses the same control rule as the contamination panel."],
        "settings": ["ntc_ids", "ntc_fold"],
        "significance": ["Counts only; examine the batch column for clustering where it is recorded."],
        "informs": "It can inform which batches to re-extract.",
        "cautions": ["Anonymous labels only.", "'Uncontrolled' means no control was available.", "No batch information means no batch conclusion.", CAND],
        "reading": r_codetected,
    },
    "unr_type": {
        "what": "The share of samples left without any call, by specimen type.",
        "why": "If unresolved samples cluster in a type, the problem is likely input quality, not pathogen absence.",
        "how": ["Unresolved samples (no LASV candidate, no other-organism candidate, with sequencing data) are counted per specimen type; each fraction has a Wilson 95% interval; strata below the small-cell limit are pooled."],
        "significance": STRAT,
        "informs": "It can inform specimen guidance and which types to re-collect.",
        "cautions": [UNR, BIAS, "A signal at the contamination floor counts as unresolved.", "Specimen type is correlated with site and delay."],
        "reading": r_fraction,
    },
    "unr_rin": {
        "what": "The share of samples left without any call, by RNA integrity band.",
        "why": "Low RIN predicts failure to recover any pathogen.",
        "how": ["Samples are placed in bands (below 5, 5 to under 7, 7 or more; operational bands) by RIN, and unresolved counts are computed as in the other strata."],
        "significance": STRAT,
        "informs": "It can inform whether a RIN minimum belongs in the intake rules.",
        "cautions": [UNR, BIAS, "RIN is poorly defined for low-concentration viral RNA.", "RIN is recorded only by some protocols."],
        "reading": r_fraction,
    },
    "unr_time": {
        "what": "The share of samples left without any call, by days from collection to sequencing.",
        "why": "Long delays degrade RNA and may explain unresolved samples.",
        "how": ["Days between collection and sequencing are placed in the bands of the cohort time panel and unresolved counts are computed per band."],
        "significance": STRAT,
        "informs": "It can inform transport and storage targets.",
        "cautions": [UNR, BIAS, "Delay is tied to distance from the laboratory and to site.", "Only samples with both dates are stratified."],
        "reading": r_fraction,
    },
    "unr_lib": {
        "what": "The share of samples left without any call, by library complexity (thirds of the observed range).",
        "why": "Low library complexity means few unique molecules, which limits detection.",
        "how": ["Observed complexity values are cut at the one-third and two-thirds quantiles, and unresolved counts are computed per third; needs at least three times the small-cell limit in samples with a value."],
        "significance": STRAT,
        "informs": "It can inform whether to repeat library preparation for low-complexity samples.",
        "cautions": [UNR, BIAS, "Thirds are relative to this run, not absolute levels.", "Complexity is protocol-dependent."],
        "reading": r_fraction,
    },
    "unr_table": {
        "what": "All stratified unresolved fractions in one table.",
        "why": "It lets a reader compare stratifiers side by side and take the numbers into a report.",
        "how": ["The rows of the specimen-type, RIN, time and library-complexity panels are stacked, with Wilson 95% intervals."],
        "significance": STRAT,
        "informs": "It can inform which input quality field matters most; no test ranks them.",
        "cautions": [UNR, BIAS, "Each stratifier is analysed alone, not adjusted for the others.", "Many strata raise the chance that one looks different."],
        "reading": r_unr_table,
    },
    "out_description": {
        "what": "Counts of age band, sex and sample type within each outcome group.",
        "why": "It describes who the outcome groups are before any claim is made about them.",
        "how": ["Each variable is counted within outcome groups; groups and categories below the small-cell limit are pooled. Nothing is tested or adjusted."],
        "significance": ["Counts only; most cells are hidden in a small cohort, which is intended."],
        "informs": "It can inform discussion of selection in the cohort; it cannot inform comparisons of outcome.",
        "cautions": [DESC, "Unknown outcome is its own group and may be large.", "Pooled cells hide detail on purpose.", "Nothing is adjusted for age, site or delay."],
        "reading": r_outdesc,
    },
    "out_organisms": {
        "what": "Organisms with read evidence, split by outcome.",
        "why": "To see which candidate organisms appear among deaths and survivors, descriptively.",
        "how": ["Each sample's candidate organisms (LASV evidence and called taxa) are counted by outcome group; organisms below the small-cell limit are pooled."],
        "settings": ORG,
        "significance": ["Counts only. No comparison of outcome between organisms is tested or adjusted."],
        "informs": "It can inform hypotheses for a properly designed study, not conclusions about organisms.",
        "cautions": [DESC, CAND, "A sample counts once per organism.", "Small numbers mean wide uncertainty."],
        "reading": r_nstack("organism", "organism calls"),
    },
    "out_schematic": {
        "what": "A schematic, not data, of the selection steps before an outcome is recorded among test-negative patients.",
        "why": "It explains why deaths among test-negatives can mislead.",
        "how": ["Fixed stages are drawn; only the number sequenced and the number with a known outcome come from this cohort."],
        "significance": ["Nothing to test; the schematic shows where selection can enter."],
        "informs": "It can inform how cautiously outcome tables are read.",
        "cautions": ["It is a schematic: the selection effects are not measured here.", DESC, "Unrecorded outcome is not survival.", "Follow-up differs by site."],
        "reading": r_schematic,
    },
    "out_table": {
        "what": "Each outcome group split into mutually exclusive findings: LASV evidence, other organism only, unresolved, no sequencing result.",
        "why": "It puts the findings next to outcome in one view, descriptively.",
        "how": ["Each sample is placed in one finding group in this order: LASV and other organism, LASV evidence, other organism only, unresolved, no sequencing result; counts are by outcome; small cells are pooled."],
        "settings": ORG,
        "significance": ["Counts only; no association is tested."],
        "informs": "It can inform the design of an outcome study; it does not show risk.",
        "cautions": [DESC, CAND, "Pooled cells hide detail.", "No adjustment for age, delay or site."],
        "reading": r_nstack("outcome group", "samples"),
    },
    "rp_scatter": {
        "what": "Unresolved samples by how many re-prep criteria they meet and their sequencing depth, coloured by tier.",
        "why": "To see which unresolved samples are worth a second preparation.",
        "how": ["Each unresolved sample is checked against five criteria (sample type, RIN, time to processing, residual volume, library complexity) using the re-prep settings; each is met, missed or undeterminable when the field is missing."],
        "settings": REPREP,
        "significance": ["The tier rule is shown in the note. It is a transparent rule list, not a score."],
        "informs": "It can inform the re-prep list; the laboratory decides.",
        "cautions": ["Tiers are rule-based and the decision is the laboratory's.", "Criteria are operational defaults, not validated.", "Missing fields are undeterminable, never assumed fine.", "Depth is after cleaning."],
        "reading": r_rpscatter,
    },
    "rp_tiers": {
        "what": "How many unresolved samples fall in each re-prep tier.",
        "why": "To size the second-preparation workload.",
        "how": ["Not suitable if sample type or residual volume is missed, or two or more criteria are missed; Priority if none is missed and at least three are met; otherwise Possible. Tiers below the small-cell limit are pooled."],
        "settings": REPREP,
        "significance": ["The tier rule is operational and not validated; shares have no interval because tiers are rules, not estimates."],
        "informs": "It can inform bench planning; the laboratory makes the decision.",
        "cautions": ["Tiers are rule-based and the decision is the laboratory's.", "Changing a setting moves samples between tiers.", "A sample in Priority is not more likely infected, only more suitable.", "Pooled tiers are not zero."],
        "reading": r_tiers,
    },
    "rp_candidates": {
        "what": "Every unresolved sample with each criterion shown as met, missed or undeterminable.",
        "why": "It shows exactly why each sample got its tier.",
        "how": ["One row per unresolved sample, ordered by tier, with the five criteria evaluated against the re-prep settings."],
        "settings": REPREP,
        "significance": ["Read missed and undeterminable separately: the second is a data gap, not a failure."],
        "informs": "It can inform which fields to start recording; the laboratory decides re-prep.",
        "cautions": ["Tiers are rule-based and the decision is the laboratory's.", "Anonymous labels only.", "Undeterminable never counts as met.", "Residual volume may have changed since recording."],
        "reading": r_rpcand,
    },
    "rp_alternatives": {
        "what": "For samples not suitable for unbiased re-preparation, a suggested next step.",
        "why": "Not every unresolved sample can be improved by sequencing again; other tests may serve better.",
        "how": ["Each not-suitable sample's missed criteria are listed with a fixed text: other specimen, new sample, or targeted testing for alternative diagnoses."],
        "settings": REPREP,
        "significance": ["Suggestions follow from the missed criteria in fixed order; they are not ranked by likelihood."],
        "informs": "It can inform discussion with the treating team; the laboratory and clinicians decide.",
        "cautions": ["Suggestions, not instructions.", "A patient may no longer be reachable for a new sample.", "Targeted tests are only as good as the differential considered.", "Anonymous labels only."],
        "reading": r_rpalt,
    },
}
