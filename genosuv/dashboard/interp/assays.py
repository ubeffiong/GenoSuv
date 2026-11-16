"""Interpretation entries for the assays pack (workstream B: in-silico assay evaluation).

Format: see genosuv/dashboard/interp/__init__.py. The 'how' texts follow genosuv/dashboard_assays.py (the statistics are its own: OLS with HC3 robust
standard errors, Student t intervals, permutation p-values with a fixed seed, Holm adjustment within a family, Wilson intervals, Fisher exact test).
The panels 'ct_<assay>' and 'adj_<assay>' are named after the assays in the user's table, so ENTRIES resolves those two prefixes dynamically.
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
    x = int(round(x))
    return f"fewer than {k}" if 0 < x < k else f"{x:,}"


def _u(x, k, unit):
    return f"{_n(x, k)} {unit}"


def _pc(a, b):
    return G.pct(a / b) if b else "0%"


def _f(x, d=2):
    v = G.num(x)
    return "?" if v is None else G.v_fmt(v, d)


def _pv(x):
    return "< 0.001" if x is not None and x < 0.001 else "= " + G.v_fmt(x, 3)


def _sg(x):
    return f"{x:+.2f}"


def _effect(st, unit):
    """One sentence for an effect with its interval: it never says 'significant' and states what the interval does or does not exclude."""
    lo, hi, e = st["lo"], st["hi"], st["effect"]
    side = "excludes 0" if (lo > 0 or hi < 0) else "includes 0"
    return f"{_sg(e)} cycles per {unit} (95% CI {_sg(lo)} to {_sg(hi)}), an interval that {side}"


# ---------------------------------------------------------------- readings
def r_oligo_map(p, ctx):
    ol = p.get("oligos") or []
    segs = sorted({o["segment"] for o in ol})
    assays = sorted({o["assay"] for o in ol})
    sp = [o.get("spread") or 0 for o in ol]
    out = [f"{len(ol)} oligos of {len(assays)} assay{'s' if len(assays) != 1 else ''} are placed on {len(segs)} segment{'s' if len(segs) != 1 else ''} ({', '.join(segs)})."]
    if sp:
        w = max(ol, key=lambda o: o.get("spread") or 0)
        sp_ = w.get("spread") or 0
        out.append("Every oligo starts at the same position in all samples." if sp_ == 0 else
                   f"The start position varies by at most {sp_} bases across samples (oligo {w['assay']} {w['oligo']}); a wide spread points to indels or poor placement.")
    return out


def r_oligo_table(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    nl = sum(G.num(r.get("not located")) or 0 for r in rows)
    nn = sum(G.num(r.get("N under oligo")) or 0 for r in rows)
    ln = [G.num(r.get("length")) for r in rows if G.num(r.get("length"))]
    out = [f"{len(rows)} oligos listed" + (f", {int(min(ln))} to {int(max(ln))} nucleotides long." if ln else ".")]
    out.append(f"{_u(nl, k, 'placements')} could not be located and {_u(nn, k, 'have N under the oligo')}; neither is counted as a clean match.")
    return out


def r_oligo_summary(p, ctx):
    cats = p.get("categories") or []
    ser = {s["name"]: s["values"] for s in (p.get("series") or [])}
    mm = ser.get("mean mismatches per sample") or []
    pairs = [(v, c) for v, c in zip(mm, cats) if v is not None]
    out = []
    if pairs:
        v, c = max(pairs)
        out.append(f"The highest mean is {G.v_fmt(v)} mismatches per fully called sample on {c}; the lowest is {G.v_fmt(min(pairs)[0])} on {min(pairs)[1]}.")
    share = next((x["values"] for x in (p.get("series") or []) if str(x.get("name")).startswith("share")), [])
    sh = [(v, c) for c, v in zip(cats, share) if v is not None]
    if sh:
        v, c = max(sh)
        out.append(f"The largest share inside the 3' terminal window is {G.pct(v)} on {c}.")
    return out


def r_assay_summary(p, ctx):
    k = _k(ctx)
    out = []
    for r in _rows(p)[:4]:
        full = G.num(r.get("fully called")) or 0
        w = G.num(r.get("with ≥1 3′ primer mismatch")) or 0
        m = re.match(r"([\d.]+) \(([\d.]+)\D+([\d.]+)\)", str(r.get("% (95% CI)") or ""))
        out.append(f"{r.get('assay')}: {_n(w, k)} of {_n(full, k)} fully called samples carry at least one 3' primer mismatch"
                   + (f" ({m.group(1)}%, 95% CI {m.group(2)}% to {m.group(3)}%)." if m else "."))
    return out


def r_heatmap(p, ctx):
    k = _k(ctx)
    rows = p.get("rows") or []
    cols = p.get("cols") or []
    cells = [c for r in rows for c in r["cells"]]
    h = sum(1 for c in cells if c.get("h"))
    mx = max((r.get("burden") or 0 for r in rows), default=0)
    out = [f"The {_u(len(rows), k, 'samples')} with the highest burden are shown across {len(cols)} oligos; the highest weighted burden is {G.v_fmt(mx)}."]
    out.append(f"{_n(h, k)} cells carry a mismatch in the 3' terminal five bases.")
    return out


def r_three_vs_mid(p, ctx):
    cats = p.get("categories") or []
    s = {x["name"]: x["values"] for x in p.get("series") or []}
    t, m = s.get("3′ terminal") or [], s.get("internal") or []
    pr = [(a, c) for a, c in zip(t, cats) if a is not None]
    out = []
    if pr:
        a, c = max(pr)
        out.append(f"The oligo with the most 3' terminal mismatches is {c} ({G.v_fmt(a)} per fully called sample).")
    ts, ms = sum(x or 0 for x in t), sum(x or 0 for x in m)
    if ts + ms:
        out.append(f"Over all oligos {_pc(ts, ts + ms)} of mismatches fall in the 3' terminal window, which covers 5 of the oligo's bases.")
    return out


def r_positions(p, ctx):
    cats = p.get("categories") or []
    ser = {s["name"]: s["values"] for s in p.get("series") or []}
    out = []
    pr = ser.get("primers") or []
    if pr:
        win = [v for v in pr[:5] if v is not None]
        rest = [v for v in pr[5:] if v is not None]
        if win and rest:
            out.append(f"For primers the mean rate is {G.v_fmt(sum(win) / len(win), 3)} mismatches per placement in positions 1 to 5 from the 3' end and {G.v_fmt(sum(rest) / len(rest), 3)} beyond.")
        pk = max(range(len(pr)), key=lambda i: pr[i] or 0)
        out.append(f"The highest primer rate is at distance {cats[pk]} from the 3' end ({G.v_fmt(pr[pk] or 0, 3)}).")
    if ser.get("probes"):
        out.append("Probes are shown separately: a probe is not extended from its 3' end, so its 3' window means something different.")
    return out


def r_detail(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    w = sum(1 for r in rows if (G.num(r.get("3′ primer")) or 0) > 0)
    nf = sum(1 for r in rows if str(r.get("call status")) != "fully called")
    out = [f"{_u(len(rows), k, 'sample-assay rows')} shown (highest burden first); {_n(w, k)} carry a 3' primer mismatch."]
    out.append(f"{_n(nf, k)} rows are not fully called, so their counts are lower bounds." if nf else "Every row shown is fully called, so no count is a lower bound.")
    return out


def r_pair_bars(p, ctx):
    st = p.get("stats") or {}
    if not st:
        return []
    k = _k(ctx)
    side = "excludes 0" if (st["lo"] > 0 or st["hi"] < 0) else "includes 0"
    return [f"Over {_u(st['n'], k, 'samples')} with both targets fully called the mean weighted-burden difference (first minus second target) is {_sg(st['diff'])} "
            f"(95% CI {_sg(st['lo'])} to {_sg(st['hi'])}), an interval that {side}; sign-flip permutation p {_pv(st['p_perm'])}."]


def r_pair_scatter(p, ctx):
    k = _k(ctx)
    pts = p.get("points") or []
    a = sum(1 for x in pts if x["y"] > x["x"])
    b = sum(1 for x in pts if x["y"] < x["x"])
    c = len(pts) - a - b
    return [f"Of {_u(len(pts), k, 'samples')}, {_n(a, k)} carry more burden on the first target, {_n(b, k)} more on the second and {_n(c, k)} equal."]


def r_assay_target(p, ctx):
    cats = p.get("categories") or []
    ser = {s["name"]: s["values"] for s in p.get("series") or []}
    out = []
    for name in ("forward primer", "reverse primer", "probe"):
        v = ser.get(name) or []
        pr = [(a, c) for a, c in zip(v, cats) if a is not None]
        if pr:
            a, c = max(pr)
            out.append(f"Highest mean weighted burden for the {name}: {G.v_fmt(a)} on {c}.")
    return out


def r_burden_by_group(p, ctx):
    k = _k(ctx)
    rows = p.get("rows") or []
    shown = [r for r in rows if not r.get("suppressed")]
    sup = len(rows) - len(shown)
    out = [f"{len(shown)} assay-group cells are shown and {sup} are suppressed because the group has fewer than {k} fully called samples."]
    if shown:
        hi = max(shown, key=lambda r: r["q50"])
        out.append(f"The highest median weighted burden is {G.v_fmt(hi['q50'])} for {hi['assay']} in group {hi['group']} (n = {_n(hi['n'], k)}, 5% to 95% range {G.v_fmt(hi['q05'])} to {G.v_fmt(hi['q95'])}).")
    if p.get("design"):
        out.append("Design lineages are named in the assay table: " + ", ".join(f"{a} {b}" for a, b in p["design"].items()) + ".")
    return out


def r_pair_by_group(p, ctx):
    k = _k(ctx)
    gl = p.get("groups") or []
    shown = [g for g in gl if not g.get("suppressed")]
    out = [f"{len(shown)} of {len(gl)} groups have at least {k} fully called samples on both targets and are shown."]
    if shown:
        g = max(shown, key=lambda g: abs(g["m1"] - g["m2"]))
        out.append(f"The largest gap between the target medians is in group {g['group']}: {G.v_fmt(g['m1'])} against {G.v_fmt(g['m2'])} (n = {_n(g['n1'], k)}).")
    return out


def r_matrix(p, ctx):
    k = _k(ctx)
    vals = p.get("values") or []
    rows = p.get("rows") or []
    cols = p.get("cols") or []
    best = None
    sup = 0
    for i, r in enumerate(vals):
        for j, v in enumerate(r):
            if v is None:
                sup += 1
            elif best is None or v > best[0]:
                best = (v, rows[i], cols[j])
    out = [f"{len(rows)} groups by {len(cols)} oligos; {sup} cells are blank because fewer than {k} samples contribute."]
    if best:
        out.append(f"The highest mean is {G.v_fmt(best[0])} mismatches per sample for {best[2]} in group {best[1]}.")
    return out


def r_ct(p, ctx):
    k = _k(ctx)
    st = p.get("stats")
    if not st:
        return []
    return [f"Among {_u(st['n'], k, 'positives')} the Ct changes by {_effect(st, '3′ primer mismatch')}; permutation p {_pv(st['p_perm'])}, and {_n(st['n_carriers'], k)} carry at least one 3' mismatch.",
            "This is an association in a confounded setting: viral load and lineage move both Ct and mismatches."]


def r_adj(p, ctx):
    rows = (p.get("rows") or [])
    if not rows:
        return []
    out = []
    for r in rows:
        if r.get("effect") is None:
            continue
        side = "excludes 0" if (r["lo"] > 0 or r["hi"] < 0) else "includes 0"
        out.append(f"{r['name']}: {_sg(r['effect'])} cycles per 3' mismatch (95% CI {_sg(r['lo'])} to {_sg(r['hi'])}; n = {_n(r['n'], _k(ctx))}), an interval that {side}.")
    return out[:3]


def r_regression(p, ctx):
    rows = _rows(p)
    est = [r for r in rows if r.get("effect (cycles)")]
    ins = [r for r in rows if str(r.get("note", "")).startswith("insufficient")]
    out = [f"{len(rows)} models listed: {len(est)} with an estimate and {len(ins)} without enough data."]
    if est:
        r = max(est, key=lambda r: abs(float(str(r["effect (cycles)"]).replace("+", ""))))
        out.append(f"The largest estimate is {r['effect (cycles)']} cycles ({r['assay']}, {r['model']}), 95% CI {r['95% CI']}.")
    return out


def r_ct_summary(p, ctx):
    k = _k(ctx)
    out = []
    for r in _rows(p)[:3]:
        n = G.num(r.get("n")) or 0
        if n:
            out.append(f"{r.get('assay')} ({r.get('target')}): median Ct {r.get('median Ct')} over {_u(n, k, 'positives')}; median {r.get('median Ct (with)') or 'n/a'} with and {r.get('median Ct (without)') or 'n/a'} without a 3' primer mismatch.")
        else:
            out.append(f"{r.get('assay')}: no positive has a measured Ct and a fully called assay.")
    return out


def r_dct_hist(p, ctx):
    k = _k(ctx)
    bins = p.get("bins") or []
    tot = sum(b["n"] for b in bins)
    fl = sum(b["n"] for b in bins if b["flag"])
    th = p.get("thresholds") or [0, 0]
    return [f"Of {_u(tot, k, 'positives')} with both Cts, {_n(fl, k)} ({_pc(fl, tot)}) lie beyond the ±{G.v_fmt(th[1])} cycle threshold and are flagged."]


def r_dct_burden(p, ctx):
    st = p.get("stats")
    if not st:
        return []
    return [f"Across {_u(st['n'], _k(ctx), 'positives')} the ΔCt changes by {_effect(st, 'net 3′ primer mismatch')}; permutation p {_pv(st['p_perm'])}.",
            "Net means mismatches on the first target minus those on the second; it is an association, not a measured effect of mismatch."]


def r_explained(p, ctx):
    k = _k(ctx)
    n_fl, pr, ne, un = p.get("flagged") or 0, p.get("probable") or 0, p.get("not_explained") or 0, p.get("undeterminable") or 0
    det = pr + ne
    out = [f"{_u(n_fl, k, 'positives')} are flagged discordant: {_n(pr, k)} probable mismatch cases, {_n(ne, k)} not explained by mismatch and {_n(un, k)} undeterminable."]
    if det and p.get("ci"):
        out.append(f"Among the {_u(det, k, 'determinable ones')}, {_pc(pr, det)} carry a 3' primer mismatch in the lagging target (95% CI {G.pct(p['ci'][0])} to {G.pct(p['ci'][1])}).")
    if p.get("background_n"):
        bg = p.get("background_fraction")
        out.append(f"Among {_u(p['background_n'], k, 'unflagged positives')} the same share is {G.pct(bg)}"
                   + (f" (95% CI {G.pct(p['background_ci'][0])} to {G.pct(p['background_ci'][1])})" if p.get("background_ci") else "")
                   + (f"; Fisher exact p {_pv(p['fisher_p'])}." if p.get("fisher_p") is not None else "."))
    return out


def r_flagged(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    c = Counter(str(r.get("classification")) for r in rows)
    out = [f"{_u(len(rows), k, 'positives')} exceed the ΔCt threshold: " + "; ".join(f"{a} {_n(b, k)}" for a, b in c.most_common()) + "."]
    d = [abs(G.num(r.get("ΔCt")) or 0) for r in rows]
    if d:
        out.append(f"The absolute ΔCt ranges from {G.v_fmt(min(d))} to {G.v_fmt(max(d))} cycles.")
    return out


def r_fn_table(p, ctx):
    k = _k(ctx)
    ctl = {"no_ntc": "No negative-template control: nothing is called missed.", "clean": "A clean negative-template control was present.", "adjusted": "Evidence is adjusted against the negative-template control."}.get(p.get("control"), "")
    out = [f"{_u(p.get('n_candidates') or 0, k, 'of')} {_n(p.get('n_negatives') or 0, k)} PCR-negative samples with reads are candidate false negatives."]
    dec = Counter(str(r.get("decomposition")) for r in _rows(p))
    if dec:
        out.append("Decomposition: " + "; ".join(f"{a} {_n(b, k)}" for a, b in dec.most_common()) + ".")
    return out + ([ctl] if ctl else [])


def r_fn_profile(p, ctx):
    k = _k(ctx)
    rows = _rows(p)
    n3 = sum(1 for r in rows if (G.num(r.get("3′ primer mismatches")) or 0) > 0)
    cs = Counter(str(r.get("call status")) for r in rows)
    return [f"{_u(len(rows), k, 'candidate-assay rows')}: {_n(n3, k)} carry a 3' primer mismatch.", "Call status: " + "; ".join(f"{a} {_n(b, k)}" for a, b in cs.most_common(3)) + "."]


def r_fn_decomp(p, ctx):
    k = _k(ctx)
    cats = p.get("categories") or []
    vals = (p.get("series") or [{}])[0].get("values") or []
    tot = sum(vals)
    return [f"{_u(tot, k, 'candidates')} by category: " + "; ".join(f"{c} {_n(v, k)}" for c, v in zip(cats, vals)) + ".",
            "The categories are rule-based probable explanations to test, applied in a fixed order."]


# ---------------------------------------------------------------- text
PACK = {
    "own_significance": True,        # every entry states the statistics it really uses; the shape-based generic text does not apply
    "sources": ["09_assays/assay_oligo_mismatches.tsv", "09_assays/assay_summary.tsv", "11_summary/sample_table.tsv",
                "14_negatives_audit/negatives_audit.tsv", "05_genome_qc/consensus_qc.tsv"],      # the assays pack does not use the provenance recorder
    "why": "A primer or probe that no longer matches circulating genomes can lower the sensitivity of an RT-PCR assay; sequencing lets a laboratory network look for that before it shows up as missed cases.",
    "informs": "It can inform which oligos to re-test or redesign; the assay owner decides, after wet-laboratory confirmation.",
    "cautions": ["In-silico mismatch is not wet-laboratory failure; it needs a re-test with corrected oligos.",
                 "Mismatch and Ct are both moved by viral load and lineage: associations here are confounded.",
                 "Thresholds are operational defaults, not validated cut-offs."],
}

INSILICO = "In-silico mismatch is not wet-laboratory failure; a re-test with corrected oligos is needed before it changes any diagnostic decision."
THREE = "The 3' terminal weighting (3 for the last 5 bases, 1 for internal) is a convention, not a calibrated effect."
CONF = "Viral load and lineage confound the link between mismatch and Ct; adjusting for the other target's Ct helps but does not remove it."
ASSAY = ["assays", "k_anonymity"]
CTSET = ["assays", "assay_min_mismatch_samples"]
EFFECT_SIG = ["Effects are cycles per mismatch with an HC3-robust Student-t 95% CI and a fixed-seed permutation p-value; an interval that includes 0 means the data do not rule out no shift, not that there is none.",
              "The minimum number of samples and of mismatch carriers are operational defaults (assay_min_mismatch_samples and a built-in 10-sample minimum, not validated); below them no line is drawn."]
DCT = ["assay_dct_threshold"]

# The research question each panel answers; the panel shows it under its title and the card opens with it.
# Panels whose id carries the assay name share one question, declared once here.
QUESTION_PREFIXES = {
    "ct_": "What does this assay's Ct distribution look like across the samples it was run on?",
    "adj_": "Does this assay's Ct shift once the other recorded factors are accounted for?",
}

QUESTIONS = {
    "assay_summary": "How do the PCR assays perform against the circulating genomes?",
    "assay_target": "Which target does each assay bind, and where?",
    "oligo_map": "Where do the primers and probes sit on the genome?",
    "oligo_summary": "How many oligos mismatch the genomes, and by how much?",
    "oligo_table": "Which oligos mismatch, and at which positions?",
    "positions": "Which oligo positions carry the mismatches?",
    "three_vs_mid": "Do the mismatches sit at the three-prime end, where they matter most?",
    "heatmap": "Which samples mismatch which oligos?",
    "matrix": "How do mismatches distribute across assays and groups?",
    "burden_by_group": "Does the mismatch burden differ between groups?",
    "ct_summary": "What do the Ct values look like for these assays?",
    "ct_ASSAY": "What does this assay's Ct distribution look like?",
    "adj_ASSAY": "Does this assay's Ct shift once other factors are accounted for?",
    "dct_hist": "How large is the gap between the two assays' Ct values?",
    "dct_vs_burden": "Does the Ct gap follow the mismatch burden?",
    "pair_bars": "How do paired assay results compare?",
    "pair_by_group": "Does the paired comparison differ between groups?",
    "pair_scatter": "How do the two assays' values track one another sample by sample?",
    "regression_table": "What does the Ct-against-mismatch model estimate?",
    "fn_profile": "Which samples could an assay miss?",
    "fn_decomp": "What would drive a false negative here?",
    "fn_table": "Which samples carry the highest risk of being missed?",
    "flagged": "Which assay and sample combinations are flagged?",
    "explained": "Which flags are explained by the evidence here?",
    "detail": "What does the per-sample assay detail show?",
}


ENTRIES = {
    "oligo_map": {
        "what": "Where each primer and probe from your assay table sits on the consensus genomes, as a median start position.",
        "why": "Placement tells whether each oligo is found at a consistent place; the later mismatch analysis rests on it.",
        "how": ["Each oligo is placed on every sample consensus by the pipeline's in-silico search; the median start across samples is drawn with arrows for primers and rectangles for probes; spread is the range of starts."],
        "settings": ASSAY,
        "significance": ["There is nothing to test. A large spread across samples points to indels or poor placement."],
        "informs": "It can inform whether the table's oligos correspond to the targets you expect; the assay owner checks that.",
        "cautions": ["Sequences and names are only those in your assay table; GenoSuv bundles none.", "Placement uses the consensus, which can contain errors.", "A site that could not be placed is not evidence the assay matches.", INSILICO],
        "reading": r_oligo_map,
    },
    "oligo_table": {
        "what": "The oligos as you supplied them, with length, GC content and placement counts.",
        "why": "It is the record of what was evaluated, so a reader can check it against the assay documentation.",
        "how": ["Sequences are copied from the assay table; length and GC % are computed; counts say how many consensus placements were fully called, had N under the oligo, or could not be located."],
        "settings": ASSAY,
        "significance": ["Counts only. A large 'not located' or 'N under oligo' count shrinks the data that later panels can use."],
        "informs": "It can inform data quality checks before the mismatch panels are read.",
        "cautions": ["Not located is not a match.", "N under an oligo makes mismatch counts lower bounds.", "GC % is of the sequence given, with no degenerate-base handling beyond what the table has."],
        "reading": r_oligo_table,
    },
    "oligo_summary": {
        "what": "Mean mismatches per fully called sample for each oligo, and the share of those inside the 3' terminal five bases.",
        "why": "It shows which oligos fit these genomes worst and whether their mismatches sit where they matter.",
        "how": ["Over placements with every position called, the mismatches are averaged per sample; the share is mismatches in the 3' terminal 5 bases divided by all mismatches of that oligo."],
        "settings": ASSAY,
        "significance": ["There is no threshold. A high mean with a high 3' share is the pattern most worth a wet-laboratory check."],
        "informs": "It can inform which oligo to review first; the assay owner decides.",
        "cautions": [INSILICO, THREE, "Oligos with N under them or no located site are counted separately, not as clean.", "A share is undefined for an oligo with no mismatches."],
        "reading": r_oligo_summary,
    },
    "assay_summary": {
        "what": "Per assay, how many fully called samples carry a 3' primer mismatch, with a 95% interval.",
        "why": "It is the one-line in-silico picture of each assay on this panel of genomes.",
        "how": ["Samples with every oligo of the assay fully called are counted; those with at least one 3' terminal primer mismatch (probes excluded) give a share with a Wilson 95% interval, and the mean weighted burden is shown."],
        "settings": ASSAY,
        "significance": ["The interval reflects counting noise only. No sensitivity percentage is claimed from this."],
        "informs": "It can inform which assay deserves a wet-laboratory re-test.",
        "cautions": [INSILICO, THREE, "The sequenced panel is not a random sample of circulating virus.", "Samples that are not fully called are excluded, which can hide the most divergent ones."],
        "reading": r_assay_summary,
    },
    "heatmap": {
        "what": "Mismatch counts per sample and oligo for the samples with the highest burden.",
        "why": "It shows which samples and oligos drive the burden.",
        "how": ["Rows are the samples with the largest weighted burden (a built-in cap of 40 rows, not a setting), columns are oligos; the cell value is mismatches; an orange border marks a mismatch in the 3' terminal 5 bases; hatched means N under the oligo."],
        "settings": ASSAY,
        "significance": ["Rows are the top of a ranking, so they overstate typical burden; read them as examples."],
        "informs": "It can inform which genomes to examine at read level.",
        "cautions": ["Top rows are selected for high burden.", INSILICO, "Hatched cells are lower bounds.", "Anonymous labels only."],
        "reading": r_heatmap,
    },
    "three_vs_mid": {
        "what": "Mean mismatches per oligo split into the 3' terminal five bases and the rest.",
        "why": "Internal mismatches are mostly tolerated and 3' ones are not, which is an expectation, not something measured here.",
        "how": ["Over fully called placements, mismatches are separated by whether they fall in the 3' terminal window and averaged per sample."],
        "settings": ASSAY,
        "significance": ["There is no threshold; compare the two parts across oligos."],
        "informs": "It can inform which oligos to prioritise for redesign.",
        "cautions": [THREE, INSILICO, "For probes the 3' end does not extend, so the 3' window means something different.", "Means hide skew from a few divergent samples."],
        "reading": r_three_vs_mid,
    },
    "positions": {
        "what": "How often a mismatch occurs at each distance from the oligo's 3' end, for primers and probes.",
        "why": "It shows whether mismatches pile up near the 3' end.",
        "how": ["For fully called placements, mismatches at each distance from the 3' end are divided by the number of placements long enough to reach that distance; the 3' window is shaded; primers and probes are kept apart."],
        "settings": ASSAY,
        "significance": ["Rates at single distances are small and noisy; look at the window as a whole."],
        "informs": "It can inform which part of an oligo needs most attention in a redesign.",
        "cautions": [THREE, "Needs oligo lengths from your assay table.", "Longer distances have fewer long oligos behind them.", INSILICO],
        "reading": r_positions,
    },
    "detail": {
        "what": "One row per sample and assay with mismatch counts and call status.",
        "why": "It is the underlying list for the burden panels.",
        "how": ["Mismatches, 3' primer and 3' probe counts, internal count and the weighted burden are listed; the page shows the highest 300 rows and the full tables are in the assay results folder."],
        "settings": ASSAY,
        "significance": ["The weighted burden uses 3 for the last five bases and 1 for internal; it is an operational weighting."],
        "informs": "It can inform sample selection for re-testing.",
        "cautions": [THREE, "Anonymous labels only.", "Rows not fully called are lower bounds.", "The list is cut to the highest rows."],
        "reading": r_detail,
    },
    "pair_bars": {
        "what": "Mean 3'-weighted burden of the first and second target's oligo sets over the same samples.",
        "why": "One target may fit circulating genomes worse than the other.",
        "how": ["Samples with both targets fully called are compared; the paired difference has a Student-t 95% interval and a sign-flip permutation p-value with a fixed seed."],
        "settings": ASSAY,
        "significance": ["The interval gives the size and uncertainty of the difference; an interval that includes 0 means the data do not separate the targets."],
        "informs": "It can inform which target assay to review first.",
        "cautions": ["A difference says the oligo sets differ in fit; it does not say which region evolves faster, since different oligos sample different bases.", THREE, INSILICO, "Only fully called samples are used."],
        "reading": r_pair_bars,
    },
    "pair_scatter": {
        "what": "Each sample's burden on the first target against the second, with the diagonal.",
        "why": "It shows whether the asymmetry is general or driven by a few samples.",
        "how": ["Each point is a sample with both targets fully called; points are jittered to show overlap; points above the diagonal carry more burden on the first target."],
        "settings": ASSAY,
        "significance": ["Counts above and below the diagonal are descriptive; no test is applied here."],
        "informs": "It can inform whether a pair-wise difference is widespread.",
        "cautions": ["Jitter is for display only.", THREE, "Samples are not independent if they come from one outbreak.", INSILICO],
        "reading": r_pair_scatter,
    },
    "assay_target": {
        "what": "Mean weighted burden by assay and oligo role (forward primer, reverse primer, probe).",
        "why": "It shows which part of each assay carries the burden.",
        "how": ["For each assay, weighted burden of fully called placements is averaged by oligo role; each assay is labelled by the target its Ct column measures."],
        "settings": ASSAY,
        "significance": ["There is no threshold; compare roles within an assay."],
        "informs": "It can inform which oligo of an assay to redesign.",
        "cautions": [THREE, "A probe's burden is not extension-relevant in the way a primer's is.", "Roles with few oligos are averages of few things.", INSILICO],
        "reading": r_assay_target,
    },
    "burden_by_group": {
        "what": "The spread of per-sample burden within each lineage or nearest-reference group, per assay.",
        "why": "Assays are usually designed on one lineage and may fit others worse.",
        "how": ["Within each group the 5th, 25th, 50th, 75th and 95th percentiles of weighted burden are drawn per assay; groups with fewer fully called samples than the small-cell limit are suppressed."],
        "settings": ASSAY,
        "significance": ["Medians are shown with their quantile ranges, not intervals; groups below the limit are not zero, they are withheld."],
        "informs": "It can inform whether an assay needs a lineage-specific update.",
        "cautions": ["Nearest-reference groups are not lineages unless a curated lineage exists.", "Lineage is confounded with place and time.", THREE, "Suppressed cells hide small groups."],
        "reading": r_burden_by_group,
    },
    "pair_by_group": {
        "what": "Median burden of the two targets within each lineage or group.",
        "why": "If one target's fit degrades faster across divergent groups, the two lines separate.",
        "how": ["Within each group, the median weighted burden of each target is computed over fully called samples; groups below the small-cell limit on either target are suppressed."],
        "settings": ASSAY,
        "significance": ["Medians only; no test. A gap in one group is a lead, not a finding."],
        "informs": "It can inform which lineages to prioritise for an assay update.",
        "cautions": ["Group labels may be nearest-reference groups.", THREE, "Small groups have unstable medians.", INSILICO],
        "reading": r_pair_by_group,
    },
    "matrix": {
        "what": "Mean mismatches per sample for every oligo within each lineage or group.",
        "why": "High cells mark oligos poorly matched to a group.",
        "how": ["For each group and oligo the mean mismatch count over fully called placements is shown; cells with fewer samples than the small-cell limit are blank."],
        "settings": ASSAY,
        "significance": ["There is no threshold; read relative differences."],
        "informs": "It can inform which oligo-lineage combination to test in the wet laboratory.",
        "cautions": ["Blank cells are withheld, not zero.", INSILICO, "Group labels may not be lineages.", THREE],
        "reading": r_matrix,
    },
    "ct_ASSAY": {
        "what": "Ct against the number of 3' primer mismatches for PCR-positives, with a fitted line and band.",
        "why": "If a mismatch delays amplification, Ct should rise with the number of 3' mismatches.",
        "how": ["Positives with a measured (uncensored) Ct on this assay's target and every oligo fully called are used; the fit is ordinary least squares with HC3-robust standard errors and a Student-t 95% interval, and a Freedman-Lane style permutation p-value with a fixed seed.",
                "No line is drawn unless the minimum numbers of samples and of mismatch carriers are met."],
        "settings": CTSET,
        "significance": EFFECT_SIG,
        "informs": "It can inform whether a predicted mismatch has an empirical Ct shift worth a wet-laboratory test.",
        "cautions": [CONF, THREE, "Only fully called samples enter; an N under an oligo would bias the count.", "Ct is assay-specific and not comparable across assays.", "An association is not a measured effect of mismatch."],
        "reading": r_ct,
    },
    "adj_ASSAY": {
        "what": "The same effect after adjusting for the other target's Ct, with a sensitivity analysis.",
        "why": "The other target's Ct stands in for viral load, the main confounder.",
        "how": ["Ct is modelled on the 3' mismatch count plus the other target's Ct; the forest rows are the unadjusted model, the adjusted model and the adjusted model restricted to samples whose other target has no 3' mismatch."],
        "settings": CTSET,
        "significance": EFFECT_SIG,
        "informs": "It can inform how much of the Ct shift survives a viral-load proxy.",
        "cautions": [CONF, "If the other target also carries mismatches its Ct is a biased proxy; the restricted row addresses that.", "Restricting shrinks the sample and widens the interval.", "Still an association."],
        "reading": r_adj,
    },
    "regression_table": {
        "what": "Every Ct-on-mismatch model in one table, with Holm-adjusted p-values.",
        "why": "It makes the whole family of tests visible so none is picked after the fact.",
        "how": ["Each row is an effect in cycles per 3' primer mismatch (or per weighted-burden unit) with the HC3-robust interval and the permutation p; Holm adjustment is applied within each family (one test per assay); rows without an estimate say why."],
        "settings": CTSET,
        "significance": EFFECT_SIG + ["Holm-adjusted p keeps the chance of any false positive in the family at the stated level; it does not remove confounding."],
        "informs": "It can inform which assays have an empirical shift worth confirming.",
        "cautions": [CONF, "A p-value is not an effect size; read the interval.", "Rows without an estimate are missing data, not no effect.", "Few assays means few tests, but also few chances to cross-check."],
        "reading": r_regression,
    },
    "ct_summary": {
        "what": "The Ct distribution per target, and median Ct with and without a 3' primer mismatch.",
        "why": "It gives the descriptive numbers behind the regression.",
        "how": ["For positives with a measured Ct and a fully called assay, the median and middle half of Ct are computed, and the medians with and without at least one 3' primer mismatch."],
        "settings": CTSET,
        "significance": ["Descriptive only; no test. A difference in medians is confounded by viral load and lineage."],
        "informs": "It can inform interpretation of the effect estimates.",
        "cautions": [CONF, "Groups with few samples give unstable medians.", "Ct is not a viral load.", "Only fully called samples are included."],
        "reading": r_ct_summary,
    },
    "dct_hist": {
        "what": "The distribution of ΔCt, the Ct on the first target minus that on the second.",
        "why": "Large gaps between targets in the same sample are the signal a mismatch in one assay can leave.",
        "how": ["For positives with a measured Ct on both targets, ΔCt is binned into one-cycle bins; samples beyond plus or minus the ΔCt threshold are flagged."],
        "settings": DCT + ["assays"],
        "significance": ["The threshold is an operational default, not validated. A median far from 0 reflects calibration differences between assays, not a mismatch finding."],
        "informs": "It can inform which samples to look at in the flagged table.",
        "cautions": ["Assays differ in efficiency, so ΔCt has an offset.", "Samples with a very late Ct on both targets are noisy.", "The threshold choice changes who is flagged.", INSILICO],
        "reading": r_dct_hist,
    },
    "dct_vs_burden": {
        "what": "ΔCt against the difference in 3' primer mismatches between the two targets.",
        "why": "If mismatches delay amplification, ΔCt should rise with the net mismatch difference.",
        "how": ["Positives with both Cts and both assays fully called are used; ΔCt is regressed on the net count with the same HC3 and permutation method as the single-target panels."],
        "settings": CTSET + DCT,
        "significance": EFFECT_SIG,
        "informs": "It can inform whether discordance between targets tracks predicted mismatches.",
        "cautions": [CONF, THREE, "A net difference of zero can hide mismatches on both targets.", "Association only."],
        "reading": r_dct_burden,
    },
    "explained": {
        "what": "Of flagged discordant samples, how many carry a 3' primer mismatch in the lagging target, against other positives.",
        "why": "A discordance that mismatches explain should have mismatches more often than chance.",
        "how": ["A flagged sample is a probable mismatch case when the target with the higher Ct has at least one 3' primer mismatch and is fully called; 'not explained' when it has none; 'undeterminable' when its oligos are not fully called or placed.",
                "The share among determinable flagged samples has a Wilson 95% interval and is compared with the same share among unflagged positives by Fisher's exact test."],
        "settings": DCT,
        "significance": ["Compare the two shares with their intervals; a Fisher p-value alone does not give the size of the difference.", "The ΔCt threshold is an operational default, not validated."],
        "informs": "It can inform whether mismatch is a plausible explanation for discordance in this data.",
        "cautions": ["'Probable mismatch case' needs the lagging target's 3' primer mismatch; without it the discordance has other explanations (low load, inhibition, sampling).", INSILICO, CONF, "The background share depends on the threshold."],
        "reading": r_explained,
    },
    "flagged": {
        "what": "The positives beyond the ΔCt threshold, each with its classification.",
        "why": "It is the working list for a wet-laboratory re-test.",
        "how": ["Positives with |ΔCt| above the threshold are listed with the lagging target, its 3' primer mismatch count, the other target's, the lagging target's call status and the classification."],
        "settings": DCT,
        "significance": ["The classification follows the rule in the explained panel; it is not a probability."],
        "informs": "It can inform which samples to re-test with corrected oligos.",
        "cautions": ["Anonymous labels only.", INSILICO, "The ΔCt threshold is an operational default.", "Not explained does not mean no mismatch elsewhere."],
        "reading": r_flagged,
    },
    "fn_table": {
        "what": "PCR-negative samples that have LASV reads, as candidate false negatives, with the audit's verdict and a decomposition.",
        "why": "If an assay misses real infections, some PCR-negatives will show LASV read evidence.",
        "how": ["Samples the negatives audit called likely missed or possible low-level (breadth at 10x or at 1x at their thresholds, above the control floor) are listed with breadth, fold over the control and notes.",
                "Decomposition rules in order: undeterminable if no oligo set could be evaluated; mismatch-explained if every evaluable assay carries a 3' primer mismatch and none is clean; low-viral-load-compatible if the evidence is low-level only; otherwise unexplained."],
        "settings": ["neg_min_breadth10", "neg_min_breadth1", "neg_min_fold", "ntc_ids", "assays"],
        "significance": ["Audit breadth thresholds are operational defaults. Read evidence is a lead, never a detection."],
        "informs": "It can inform the re-test list and whether an assay shows a sensitivity gap; the laboratory decides.",
        "cautions": ["Candidate false negatives are leads: with no negative-template control the evidence is not control-adjusted and nothing is called missed.", "The data do not record which targets each negative was tested with.", INSILICO, "Reads are not infection: carry-over and index hopping occur."],
        "reading": r_fn_table,
    },
    "fn_profile": {
        "what": "The 3' primer mismatches and burden of each assay's oligo set for every candidate.",
        "why": "It shows whether the candidates' consensus carries mismatches in the deployed assays.",
        "how": ["For each candidate and assay, the 3' primer mismatch count and weighted burden on the consensus are listed with the call status; blank means the site was not placed."],
        "settings": ["assays"],
        "significance": ["Counts only. Consensus from low-coverage samples is often incomplete, so N under oligos is common."],
        "informs": "It can inform which assay to test on the candidate's stored extract.",
        "cautions": ["Low coverage gives lower-bound counts.", INSILICO, THREE, "Anonymous labels only."],
        "reading": r_fn_profile,
    },
    "fn_decomp": {
        "what": "Candidate false negatives grouped by probable explanation.",
        "why": "It tells whether the candidates look like drift or low viral load.",
        "how": ["Each candidate falls in one category by the fixed rules given under the candidate table; categories are counted."],
        "settings": ["assays"],
        "significance": ["Counts only; the categories are probable explanations to test, not diagnoses."],
        "informs": "It can inform whether to review assay design or sample input; the laboratory decides.",
        "cautions": ["Probable explanations, not findings.", "Low-viral-load-compatible is inferred from low breadth, not measured.", INSILICO, "All assays in the table are assumed tested."],
        "reading": r_fn_decomp,
    },
}


class _Entries(dict):
    """ENTRIES with two dynamic families: 'ct_<assay>' and 'adj_<assay>' share the text registered under 'ct_ASSAY' and 'adj_ASSAY'."""

    def get(self, key, default=None):
        if key in self:
            return self[key]
        if isinstance(key, str):
            if key.startswith("ct_") and key != "ct_summary":
                return dict.get(self, "ct_ASSAY", default)
            if key.startswith("adj_"):
                return dict.get(self, "adj_ASSAY", default)
        return default


ENTRIES = _Entries(ENTRIES)
