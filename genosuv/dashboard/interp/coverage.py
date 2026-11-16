"""Interpretation entries for the coverage pack (workstream E: sequence-level comparison with the user's vaccine inserts and antibody contact residues, glycans, T-cell layer, flags).

Format: see genosuv/dashboard/interp/__init__.py. The 'how' texts follow genosuv/dashboard/coverage.py; setting values are shown live by the card.
Everything here is a SEQUENCE comparison: no sentence says or implies neutralisation, efficacy or population-level immunity.
"""
from __future__ import annotations

import re

from . import generic as G

UNIT = "genomes"
DEFAULT_THR = {"coverage_flag_contact_subs": 2, "coverage_flag_min_identity": 0.95, "coverage_flag_group_share": 0.25, "coverage_window": 25}


# ---------------------------------------------------------------- helpers
def _rows(p):
    t = p.get("table") or {}
    cols = t.get("columns") or []
    return [dict(zip(cols, r)) for r in t.get("rows") or []]


def _cols(p):
    return (p.get("table") or {}).get("columns") or []


def _n(x):
    return G.num(x)


def _k(ctx):
    try:
        return int(ctx["R"].k)
    except Exception:
        return 5


def _thr(ctx, name):
    try:
        v = ctx["R"].params.get(name)
        v = G.num(v)
    except Exception:
        v = None
    return DEFAULT_THR[name] if v is None else v


def _sizes(ctx):
    """Genomes per group, from the group panel (pooled groups included)."""
    try:
        p = ctx["pack"]["panels"]["cov_mix"]
        return {str(r[0]): _n(r[1]) for r in p["table"]["rows"] if _n(r[1]) is not None}
    except Exception:
        return {}


def _cnt(v, k):
    """A count for a sentence: a withheld cell ('<5') is never spelled out."""
    x = _n(v)
    if x is None:
        return f"fewer than {k}" if G.is_suppressed(v) else "?"
    return G.n_fmt(x)


def _note_stats(p, limit=1):
    sents = re.split(r"(?<=[.!?])\s+", str(p.get("note") or ""))
    return [s.strip() for s in sents if re.search(r"\d", s)][:limit]


def _ci(share, n):
    """'95% CI a to b' for a share (0-1) among n genomes."""
    if not n or n < 10 or share is None:
        return ""
    ci = G.wilson(round(share * n), n)
    return f", 95% CI {G.pct(ci[0])} to {G.pct(ci[1])}" if ci else ""


def _grid(p):
    """(row labels, column labels, [[value or None]]) for a heat-style table whose first column is the row label."""
    cols = _cols(p)
    rows = (p.get("table") or {}).get("rows") or []
    return [str(r[0]) for r in rows], cols[1:], [[_n(v) for v in r[1:]] for r in rows]


def _extreme(labels, heads, mat, fn):
    best = None
    for i, row in enumerate(mat):
        for j, v in enumerate(row):
            if v is not None and (best is None or fn(v, best[0])):
                best = (v, labels[i], heads[j])
    return best


# ---------------------------------------------------------------- readings
def r_mix(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    vals = [(r.get(cols[0]), _n(r.get(cols[1]))) for r in rows if _n(r.get(cols[1])) is not None]
    tot = sum(v for _, v in vals)
    if not vals or tot <= 0:
        return ["No genome with a gene-of-interest sequence is grouped here."]
    top = max(vals, key=lambda t: t[1])
    out = [f"{G.n_fmt(tot)} genomes in {len(vals)} group{'s' if len(vals) != 1 else ''}; the largest is '{top[0]}' with {G.n_fmt(top[1])} ({G.pct(top[1] / tot)}{_ci(top[1] / tot, tot)})."]
    if len(vals) > 1 and any(G.POOLED_RE.match(str(a)) for a, _ in vals):
        out.append("Groups too small to show on their own are pooled into one row.")
    return out


def r_identity(p, ctx):
    labels, heads, mat = _grid(p)
    lo = _extreme(labels, heads, mat, lambda a, b: a < b)
    hi = _extreme(labels, heads, mat, lambda a, b: a > b)
    if not lo:
        return []
    sz = _sizes(ctx)
    out = [f"Mean identity runs from {G.v_fmt(lo[0], 3)} ('{lo[1]}' against {lo[2]}" + (f", {G.n_fmt(sz[lo[1]])} genomes" if lo[1] in sz else "") + f") to {G.v_fmt(hi[0], 3)} ('{hi[1]}' against {hi[2]}) over {len(labels)} groups and {len(heads)} inserts."]
    thr = _thr(ctx, "coverage_flag_min_identity")
    best = [max([v for v in row if v is not None] or [None]) for row in mat if any(v is not None for v in row)]
    below = sum(1 for b in best if b is not None and b < thr)
    out.append(f"{below} of {len(best)} groups have a best-insert mean identity below the identity-rule setting ({G.v_fmt(thr, 2)}); the rule itself counts single genomes, not group means.")
    return out


def r_contacts(p, ctx):
    labels, heads, mat = _grid(p)
    top = _extreme(labels, heads, mat, lambda a, b: a > b)
    if not top:
        return []
    sz = _sizes(ctx)
    n = sz.get(top[1])
    out = [f"The highest share is {G.pct(top[0])} of '{top[1]}' genomes" + (f" (n = {G.n_fmt(n)}{_ci(top[0], n)})" if n else "") + f" with a changed contact residue of {top[2]}."]
    cells = [v for row in mat for v in row if v is not None]
    half = sum(1 for v in cells if v >= 0.5)
    out.append(f"{half} of {len(cells)} group-by-antibody cells are at 50% or more; each cell counts genomes with at least one changed residue of that antibody, against the nearest insert.")
    return out


def r_flag_summary(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    if not rows:
        return []
    fired = [(r.get(cols[0]), _n(r.get(cols[1])), _n(r.get(cols[2]))) for r in rows]
    out = ["; ".join(f"{a}: {G.n_fmt(b)} of {G.n_fmt(c)} groups" for a, b, c in fired) + "."]
    out += _note_stats(p)
    return out[:3]


def r_ins_subs(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    out = []
    for ins in sorted({r.get(cols[0]) for r in rows}):
        sub = [r for r in rows if r.get(cols[0]) == ins and _n(r.get("Mean")) is not None]
        if not sub:
            continue
        lo = min(sub, key=lambda r: _n(r["Mean"]))
        hi = max(sub, key=lambda r: _n(r["Mean"]))

        def f(r):
            m, se = _n(r["Mean"]), _n(r.get("SE"))
            iv = f", approx. 95% interval {G.v_fmt(m - 1.96 * se, 1)} to {G.v_fmt(m + 1.96 * se, 1)}" if se is not None else ""
            return f"'{r[cols[1]]}' {G.v_fmt(m, 1)} (n = {_cnt(r.get('Genomes'), _k(ctx))}{iv})"
        out.append(f"Against {ins}, the mean substitutions per genome run from {f(lo)} to {f(hi)}." if lo is not hi else f"Against {ins}, one group is shown: {f(lo)}.")
    return out[:4]


def r_ins_region(p, ctx):
    cols = _cols(p)
    rows = (p.get("table") or {}).get("rows") or []
    out = []
    for j, ins in enumerate(cols[1:], start=1):
        vals = [(r[0], _n(r[j])) for r in rows if _n(r[j]) is not None]
        if not vals:
            continue
        hi = max(vals, key=lambda t: t[1])
        lo = min(vals, key=lambda t: t[1])
        out.append(f"Against {ins}: highest density in residues {hi[0]} ({G.v_fmt(hi[1], 2)} substitutions per genome), lowest in {lo[0]} ({G.v_fmt(lo[1], 2)}), over {len(vals)} windows.")
    return out[:3]


def r_ins_detail(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    if not rows:
        return []
    low = min(rows, key=lambda r: _n(r.get("Lowest identity")) if _n(r.get("Lowest identity")) is not None else 9)
    unrec = sum(1 for r in rows if str(r.get(cols[-1], "")).strip().lower() in ("", "not recorded"))
    out = [f"{len(rows)} group-by-insert comparisons; the lowest single-genome identity is {G.v_fmt(_n(low.get('Lowest identity')), 3)} ('{low.get(cols[0])}' against {low.get('Insert')}, mean {G.v_fmt(_n(low.get('Mean identity')), 3)})."]
    out.append(f"{unrec} of {len(rows)} comparisons have no insert source recorded in your table." if unrec else "Every comparison has an insert source recorded in your table.")
    return out


def r_mab_sites(p, ctx):
    labels, heads, mat = _grid(p)
    if not labels:
        return ["No contact residue differs from the nearest insert in this data set."]
    top = _extreme(labels, heads, mat, lambda a, b: a > b)
    sz = _sizes(ctx)
    n = sz.get(top[2])
    everywhere = sum(1 for row in mat if row and all(v is not None and v > 0 for v in row))
    out = [f"{len(labels)} changed contact position{'s' if len(labels) != 1 else ''} listed (at most 30); the highest share is {G.pct(top[0])} of '{top[2]}' genomes" + (f" (n = {G.n_fmt(n)}{_ci(top[0], n)})" if n else "") + f" for {top[1]}."]
    out.append(f"{everywhere} of them {'is' if everywhere == 1 else 'are'} seen in every group shown.")
    return out


def r_mab_class(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    out = []
    for r in rows:
        pc, n = _n(r.get(cols[1])), _n(r.get("Genomes"))
        if pc is None or not n:
            continue
        out.append(f"{r.get(cols[0])}: {G.v_fmt(pc, 1)}% of {G.n_fmt(n)} genomes{_ci(pc / 100, n)} have at least one changed contact residue.")
    return out[:4]


def r_mab_examined(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    tot = sum(_n(r.get(cols[1])) or 0 for r in rows)
    out = [f"{len(rows)} antibod{'y' if len(rows) == 1 else 'ies'} with {G.n_fmt(tot)} contact residues in your table."]
    out += _note_stats(p)
    return out


def r_gly_events(p, ctx):
    labels, heads, mat = _grid(p)
    if not labels:
        return ["No glycosylation site was lost or gained in this data set."]
    top = _extreme(labels, heads, mat, lambda a, b: a > b)
    sz = _sizes(ctx)
    n = sz.get(top[2])
    return [f"{len(labels)} lost or gained site{'s' if len(labels) != 1 else ''} listed; the most common is '{top[1]}' in {G.pct(top[0])} of '{top[2]}' genomes" + (f" (n = {G.n_fmt(n)}{_ci(top[0], n)})." if n else ".")]


def r_gly_counts(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    k = _k(ctx)
    n = sum(_n(r.get(cols[1])) or 0 for r in rows)
    if not n:
        return []
    out = [f"{G.n_fmt(n)} genomes in {len(rows)} groups."]
    for col in (cols[2], cols[3]):
        vals = [_n(r.get(col)) for r in rows]
        if any(v is None for v in vals):
            out.append(f"{col}: some group cells are below {k} and are withheld.")
        else:
            s = sum(vals)
            out.append(f"{col}: {G.n_fmt(s)} of {G.n_fmt(n)} genomes ({G.pct(s / n)}{_ci(s / n, n)}).")
    return out[:3]


def r_gly_overlap(p, ctx):
    rows = _rows(p)
    k = _k(ctx)
    if not rows:
        return ["No lost or gained glycosylation site touches an antibody contact residue."]
    out = [f"{len(rows)} site-by-antibody overlap{'s' if len(rows) != 1 else ''} listed."]
    for r in rows[:2]:
        out.append(f"A {r.get('Event')} site {r.get('Sequon')} overlaps a contact position of {r.get('Antibody')} in {_cnt(r.get('Genomes'), k)} genomes.")
    return out


def r_tc_groups(p, ctx):
    labels, heads, mat = _grid(p)
    out = []
    sz = _sizes(ctx)
    for j, h in enumerate(heads):
        col = [(labels[i], mat[i][j]) for i in range(len(labels)) if mat[i][j] is not None]
        if not col:
            continue
        top = max(col, key=lambda t: t[1])
        n = sz.get(top[0])
        out.append(f"Highest share with a predicted {h.lower()}: {G.pct(top[1])} of '{top[0]}' genomes" + (f" (n = {G.n_fmt(n)}{_ci(top[1], n)})." if n else "."))
    return out


def r_tc_variants(p, ctx):
    rows = _rows(p)
    if not rows:
        return []
    cols = _cols(p)
    top = rows[0]
    return [f"{len(rows)} substitutions listed (at most 25), ordered by predicted binder-change calls; the first is {top.get(cols[0])}, carried by {_cnt(top.get(cols[1]), _k(ctx))} genomes with {G.n_fmt(_n(top.get(cols[2])))} loss and {G.n_fmt(_n(top.get(cols[3])))} gain calls (peptide windows times alleles)."]


def r_tc_allele(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    if not rows:
        return []
    ls = [_n(r.get(cols[1])) or 0 for r in rows]
    gs = [_n(r.get(cols[2])) or 0 for r in rows]
    rng = lambda a: f"{G.n_fmt(min(a))} on every allele" if min(a) == max(a) else f"from {G.n_fmt(min(a))} to {G.n_fmt(max(a))}"
    return [f"{len(rows)} allele{'s' if len(rows) != 1 else ''}; predicted binder losses per allele: {rng(ls)} windows; gains: {rng(gs)}."]


def r_tc_hla(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    if not rows:
        return []
    top = rows[0]
    out = [f"{len(rows)} substitution window{'s' if len(rows) != 1 else ''} listed; the top one ({top.get(cols[0])}) has a predicted binder loss on {G.pct(_n(top.get(cols[1])) or 0)} of the allele frequency you supplied."]
    out += _note_stats(p)
    return out[:3]


def r_tc_conservation(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    vals = [(r.get(cols[0]), _n(r.get(cols[1])), _n(r.get(cols[2]))) for r in rows if _n(r.get(cols[1])) is not None]
    if not vals:
        return []
    hi = max(vals, key=lambda t: t[1])
    lo = min(vals, key=lambda t: t[1])
    n = int(lo[2] or 0)
    return [f"Over {len(vals)} windows and {G.n_fmt(n)} genomes: the most conserved window is residues {hi[0]} ({G.v_fmt(hi[1], 1)}% of genomes unchanged), the least conserved {lo[0]} ({G.v_fmt(lo[1], 1)}%{_ci(lo[1] / 100, n)})."]


def r_tc_details(p, ctx):
    rows = _rows(p)
    out = [f"{len(rows)} items written by the epitope step: " + ", ".join(str(r.get("Item")) for r in rows) + "."]
    for r in rows:
        if r.get("Item") == "Backend":
            out.append(f"Backend and windows: {r.get('Value')}.")
    return out


def r_geo_xtab(p, ctx):
    cols = _cols(p)
    rows = (p.get("table") or {}).get("rows") or []
    k = _k(ctx)
    tot, supp, top = 0.0, 0, None
    for r in rows:
        for j, v in enumerate(r[1:], start=1):
            x = _n(v)
            if x is None:
                supp += 1 if G.is_suppressed(v) else 0
                continue
            tot += x
            if top is None or x > top[0]:
                top = (x, r[0], cols[j])
    if not top:
        return []
    out = [f"{G.n_fmt(tot)} genomes in the cells shown, across {len(rows)} groups and {len(cols) - 1} places; the largest cell is '{top[1]}' in {top[2]} ({G.n_fmt(top[0])})."]
    if supp:
        out.append(f"{supp} cell{'s' if supp != 1 else ''} below {k} {'is' if supp == 1 else 'are'} withheld.")
    return out


def r_geo_flags(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    if not rows:
        return []
    ids = [(r.get(cols[0]), _n(r.get(cols[1]))) for r in rows if _n(r.get(cols[1])) is not None]
    out = []
    if ids:
        lo = min(ids, key=lambda t: t[1])
        hi = max(ids, key=lambda t: t[1])
        out.append(f"Mean identity to the nearest insert runs from {G.v_fmt(lo[1], 3)} ({lo[0]}) to {G.v_fmt(hi[1], 3)} ({hi[0]}) over {len(ids)} places.")
    sh = [(r.get(cols[0]), _n(r.get(cols[2]))) for r in rows if _n(r.get(cols[2])) is not None]
    if sh:
        top = max(sh, key=lambda t: t[1])
        out.append(f"The largest share with a changed contact residue is {G.pct(top[1])} ({top[0]}); places with few genomes are pooled.")
    return out


def r_flags_table(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    if not rows:
        return []
    rule_cols = cols[2:]
    fired = 0
    na = 0
    for r in rows:
        v = [str(r.get(c, "")).lower() for c in rule_cols]
        fired += 1 if any(x.startswith("yes") for x in v) else 0
        na += sum(1 for x in v if x.startswith("not assessed"))
    out = [f"{fired} of {len(rows)} groups raise at least one of {len(rule_cols)} rules; {na} rule check{'s' if na != 1 else ''} could not be assessed for lack of inputs."]
    each = [f"'{r.get(cols[0])}' {sum(1 for c in rule_cols if str(r.get(c, '')).lower().startswith('yes'))}" for r in rows[:6]]
    out.append("Rules fired per group: " + ", ".join(each) + ".")
    return out


def r_missing(p, ctx):
    rows = _rows(p)
    cols = _cols(p)
    have = [r for r in rows if str(r.get(cols[1], "")).lower() == "yes"]
    miss = [str(r.get(cols[0])) for r in rows if str(r.get(cols[1], "")).lower() != "yes"]
    out = [f"{len(have)} of {len(rows)} inputs are present."]
    if miss:
        out.append("Missing: " + "; ".join(miss) + ".")
    return out


def r_limits(p, ctx):
    rows = (p.get("table") or {}).get("rows") or []
    can = sum(1 for r in rows if r and r[0])
    cannot = sum(1 for r in rows if len(r) > 1 and r[1])
    return [f"Static text: {can} things this analysis can address and {cannot} it cannot; the numbers elsewhere on the page are live."]


# ---------------------------------------------------------------- entries
PACK = {
    "why": "Before a vaccine or antibody is deployed, a surveillance team wants to know how far the sequences now circulating are from what the product was built on, at the positions that matter.",
    "informs": "It can inform which groups, positions and places to prioritise for binding or neutralisation testing and for further sequencing; it cannot say whether any product works.",
    "cautions": ["A sequence match or mismatch is not neutralisation and is not efficacy.", "Inserts, contact residues and epitope positions are your own tables, with the source you recorded; GenoSuv ships none.",
                 "Predicted MHC binding is not immunogenicity.", "Groups below k are pooled; sequenced genomes over-represent places that sequence more."],
}

CAV_SEQ = "Sequence match is not neutralisation and not efficacy; a mismatch is a lead for binding or neutralisation testing."
CAV_TABLES = "The insert and contact tables are yours: a wrong residue or numbering in them gives a wrong figure, and none is bundled."
CAV_SAMPLING = "Genomes describe who was sequenced, not the population; places and groups that sequence more weigh more."
CAV_GROUP = "Groups are lineages only when the labels are curated; otherwise they are nearest-reference clusters and must not be reported as lineages."
CAV_TCELL = "Predicted binding is not immunogenicity, and the HLA alleles are the list you chose, not matched to any population."
RULES_SET = ["coverage_flag_contact_subs", "coverage_flag_min_identity", "coverage_flag_group_share"]

# The research question each panel answers; the panel shows it under its title and the card opens with it.
QUESTIONS = {
    "cov_mix": "Which groups are the genomes in this comparison drawn from?",
    "cov_identity": "How close is each group's protein to each vaccine insert?",
    "cov_contacts": "How often does a group differ from an insert at a residue an antibody contacts?",
    "cov_flags_summary": "How many groups meet each of the supplied rules?",
    "ins_subs": "Which substitutions separate these genomes from each insert?",
    "ins_region": "Where along the protein do the genomes depart from each insert?",
    "ins_detail": "Which inserts were compared, and where did they come from?",
    "mab_sites": "Which antibody contact positions changed, and in which groups?",
    "mab_class": "Does the change at contact residues differ between antibody classes?",
    "mab_examined": "Which contact residues could be examined at all?",
    "gly_events": "Which glycosylation sites were lost or gained, and in which groups?",
    "gly_counts": "How many glycosylation gains and losses are there in total?",
    "gly_overlap": "Do the glycan changes sit next to antibody contact residues?",
    "tc_groups": "How many predicted T-cell binders change in each group?",
    "tc_variants": "Which substitutions account for the most predicted binder changes?",
    "tc_allele": "Do the predicted binder changes differ between HLA alleles?",
    "tc_hla": "What do the predicted changes look like weighted by HLA frequency?",
    "tc_conservation": "Which parts of the protein are conserved, independent of HLA?",
    "tc_details": "How was the T-cell layer run, and with what?",
    "geo_xtab": "How do the groups distribute across places?",
    "geo_flags": "Where do the genomes differ most from the inserts?",
    "flags_table": "Which rule-based flags does each group raise?",
    "flags_missing": "Which inputs are missing before this comparison can be complete?",
    "limits": "What can a sequence-only coverage comparison not establish?",
}


ENTRIES = {
    "cov_mix": {
        "what": "How many genomes with a gene-of-interest sequence fall in each lineage (or nearest-reference group).",
        "why": "Every later share on this page is a share of these groups, so their sizes show where the comparison is well supported and where it is thin.",
        "how": ["Counts genomes that have a gene-of-interest protein in 10_gpc/gpc_proteins.faa, grouped by the lineage column when labels are curated, else by nearest-reference group; groups below k genomes are pooled into one row."],
        "settings": ["k_anonymity"],
        "significance": ["A group of a few dozen genomes gives wide intervals on any share; the card quotes the 95% Wilson interval where n is 10 or more."],
        "cautions": [CAV_SAMPLING, CAV_GROUP, "Pooled groups mix lineages and cannot be read as one."],
        "reading": r_mix,
    },
    "cov_identity": {
        "what": "The mean amino-acid identity of each group's gene-of-interest sequences to each vaccine insert you supplied.",
        "why": "It is the simplest question before a rollout: how far is what circulates from what the product was built on.",
        "how": ["Each genome's gene-of-interest protein is compared with each insert; identity is 1 minus substitutions divided by the residues compared (indels are not counted); the cell is the mean over the genomes of the group.",
                "Inserts come from your table (setting vaccine_immunogens) or from a saved vaccine_match.tsv; GenoSuv ships none."],
        "settings": ["vaccine_immunogens", "coverage_flag_min_identity"],
        "significance": ["1.00 is identical; the colour runs from the lowest value shown to 1.00 and is not a scale of efficacy.", "The identity rule on the flags tab uses the setting coverage_flag_min_identity, an operational default, not validated."],
        "informs": "It can inform which groups differ most from an insert and so which are worth testing first, usually by vaccine developers and reference laboratories.",
        "cautions": [CAV_SEQ, CAV_TABLES, "A mean hides spread: one divergent genome and many close ones can give the same mean.", CAV_SAMPLING],
        "also_from": ["cov_mix"],
        "reading": r_identity,
    },
    "cov_contacts": {
        "what": "The share of each group's genomes with at least one changed contact residue of each antibody, against the nearest insert.",
        "why": "A change at a residue an antibody touches is where binding could differ, so it points to which antibody-by-group pairs to test.",
        "how": ["A genome's nearest insert is the one with the highest identity; a contact position counts as changed when the genome's residue differs from the insert's. A position that cannot be read is unknown, never unchanged. The cell is the share of the group's genomes with one or more changed positions of that antibody (setting mab_contacts).",
                "The cell is the share of the group's genomes with one or more changed positions of that antibody; contact residues come from your table (setting mab_contacts)."],
        "settings": ["mab_contacts"],
        "significance": ["There is no validated threshold for a share: it is a hot-spot indicator, and colour runs from 0 to 100%.", "The flag rule on the last tab uses the settings coverage_flag_contact_subs and coverage_flag_group_share (operational defaults, not validated)."],
        "informs": "It can inform which antibody and group combinations to prioritise for binding or neutralisation assays, by antibody developers and reference laboratories.",
        "cautions": [CAV_SEQ, CAV_TABLES, "A residue in your table with a different numbering from the insert makes this panel wrong; check the numbering note on the contact tab.", "Not covered is not unchanged: unknown positions are left out.", CAV_SAMPLING],
        "also_from": ["cov_mix"],
        "reading": r_contacts,
    },
    "cov_flags_summary": {
        "what": "How many groups raise each of the rules on the flags tab.",
        "why": "To show at a glance which rules fire, without a composite score that would hide which rule or which missing input lies behind a flag.",
        "how": ["Counts, for each rule on the flags tab, the groups where it fired and the groups where it could be assessed; rules whose inputs are missing are not counted as 'no'."],
        "settings": RULES_SET,
        "significance": ["The rules and their thresholds are operational defaults, not validated; a count of rules is not a risk score."],
        "informs": "It can inform which groups to look at first on the flags tab, by the team that curates the product comparison.",
        "cautions": ["A flag is a prompt to test, not a finding about efficacy.", "'Assessable' depends on which of your tables exist.", "Different thresholds change the counts; the live setting values are shown with the card."],
        "also_from": ["flags_table"],
        "reading": r_flag_summary,
    },
    "ins_subs": {
        "what": "The mean number of amino-acid substitutions per genome against each insert, by group, with its standard error.",
        "why": "It puts a size on the distance between circulating sequences and each insert, group by group.",
        "how": ["Per genome and insert, substitutions are counted from the alignment of the gene-of-interest protein to the insert (indels are not counted); the bar is the group mean and the whisker one standard error."],
        "settings": ["vaccine_immunogens"],
        "significance": ["The standard error is the spread of the mean, not of genomes; the card gives an approximate 95% interval as mean plus or minus 1.96 standard errors.", "No threshold separates a small from a large distance."],
        "cautions": [CAV_SEQ, "Substitutions anywhere count equally, whether at a contact residue or not.", CAV_TABLES, CAV_SAMPLING],
        "also_from": ["cov_mix"],
        "reading": r_ins_subs,
    },
    "ins_region": {
        "what": "Where along the insert the genomes differ from it: mean substitutions per genome in consecutive windows.",
        "how": ["Each substitution is assigned to a window of the insert's own numbering; the cell is the number of substitutions in the window divided by the number of genomes compared; indels are not counted."],
        "settings": ["coverage_window", "vaccine_immunogens"],
        "significance": ["Window size is an operational default (setting coverage_window), not validated; the colour scale runs from 0 to the highest value shown."],
        "cautions": ["A dense window is not necessarily antigenic; the panel knows no structure.", "Window boundaries are arbitrary: a cluster that straddles two windows is split.", CAV_TABLES],
        "also_from": ["cov_mix"],
        "reading": r_ins_region,
    },
    "ins_detail": {
        "what": "For each group and insert: genomes compared, mean and lowest identity, and the source you recorded for the insert.",
        "how": ["Aggregates the same genome-by-insert comparisons as the identity panel: count, mean and minimum identity per group and insert; the source column is copied from your insert table."],
        "settings": ["vaccine_immunogens"],
        "significance": ["The lowest identity is a single genome: read it as a lead, not as a group property."],
        "cautions": ["'Not recorded' means your table had no source; the comparison is then hard to reproduce.", CAV_SEQ, CAV_SAMPLING],
        "also_from": ["cov_mix"],
        "reading": r_ins_detail,
    },
    "mab_sites": {
        "what": "Which antibody contact positions differ from the nearest insert, and the share of each group's genomes that carry the change.",
        "why": "It names the exact positions behind the antibody panel above, so a laboratory knows which residues to test.",
        "how": ["Each changed contact position of the nearest insert is listed as antibody, insert residue, position, genome residue; the cell is the share of the group's genomes with it; the 30 most frequent are shown."],
        "settings": ["mab_contacts"],
        "significance": ["A share close to 100% in a group means the group differs from the insert there; it still says nothing about binding.", "No threshold is applied; colour runs from 0 to 100%."],
        "informs": "It can inform which residue changes to make in binding or neutralisation experiments, by antibody developers and reference laboratories.",
        "cautions": ["A change at a contact residue is a hot-spot to test, not evidence of escape.", CAV_TABLES, "Numbering must match the insert; a wild-type mismatch is reported on the contact tab.", CAV_SAMPLING],
        "also_from": ["cov_mix"],
        "reading": r_mab_sites,
    },
    "mab_class": {
        "what": "The share of genomes with a changed contact residue of any antibody in each class you gave.",
        "why": "Antibodies of one class often target the same region, so a class-level view shows whether a whole class is affected.",
        "how": ["For each class (the class column of your contact or epitope table) counts genomes with at least one changed contact residue of any antibody in it, against the nearest insert, divided by all genomes compared."],
        "settings": ["mab_contacts"],
        "significance": ["The class labels are yours and no threshold is applied; the interval quoted by the card is a 95% Wilson interval for the share."],
        "informs": "It can inform which antibody classes to prioritise in testing, by antibody developers.",
        "cautions": ["All genomes are pooled, so group differences are hidden here; see the group heat map.", CAV_SEQ, CAV_TABLES, "Classes with many antibodies are more likely to show a change by chance of coverage alone."],
        "also_from": ["cov_mix"],
        "reading": r_mab_class,
    },
    "mab_examined": {
        "what": "The contact residues each antibody has in your table, with class and source, and whether their wild-type residues agree with the insert.",
        "how": ["Lists the antibodies and the number of contact residues per antibody in your table, with the class and source you recorded; the note counts comparisons where your table's wild-type residue differs from the insert at that position."],
        "settings": [],
        "significance": ["Any wild-type disagreement means the numbering of your table and the insert differ; fix it before using the contact panels."],
        "cautions": [CAV_TABLES, "An epitope table has no wild-type residues, so the numbering check cannot run.", "Sources are as you typed them; they are not checked."],
        "also_from": ["cov_mix"],
        "reading": r_mab_examined,
    },
    "gly_events": {
        "what": "The share of each group's genomes that lose or gain an N-linked glycosylation site at a position, against the reference.",
        "why": "A glycan can shield or expose a region, so a site that changes in many genomes is worth checking where antibodies bind.",
        "how": ["A site is an N-X-S/T sequon (X not proline), taken from the epitope step's glycan scan or else the gene-of-interest summary; the cell is the share of the group's genomes with that event. A sequon that cannot be read is uncertain, not lost."],
        "settings": [],
        "significance": ["No threshold applies; shares are read next to the group size. Positions are in reference numbering for lost sites."],
        "informs": "It can inform which glycan changes to examine in structural or binding work, by structural biologists.",
        "cautions": ["A predicted sequon is not proof that the site is glycosylated.", "A loss or gain is positional; its effect on binding needs experiments.", CAV_GROUP, CAV_SAMPLING],
        "also_from": ["cov_mix"],
        "reading": r_gly_events,
    },
    "gly_counts": {
        "what": "How many genomes in each group lose a site, gain a site, or neither.",
        "how": ["Counts, per group, genomes with at least one lost site, at least one gained site, and neither, from the same glycan events; cells below k are shown as '<k'."],
        "settings": ["k_anonymity"],
        "significance": ["The card gives a 95% Wilson interval for pooled shares; cells below k are withheld, so a total cannot be recovered by subtraction."],
        "cautions": ["A genome can lose one site and gain another and appears in both columns.", "A sequon is predicted from sequence only.", CAV_SAMPLING],
        "also_from": ["cov_mix", "gly_events"],
        "reading": r_gly_counts,
    },
    "gly_overlap": {
        "what": "Lost or gained sequons whose three residues include an antibody contact position from your table.",
        "why": "A glycan next to a contact residue could hide or expose the epitope, so these overlaps are the glycan changes worth testing first.",
        "how": ["For each lost or gained site at position p, checks whether any contact position of an antibody in your table is p, p+1 or p+2 (the N-X-S/T residues); lists event, sequon, antibody and the number of genomes, masked below k."],
        "settings": ["mab_contacts"],
        "significance": ["An overlap is positional only; the effect on binding needs experiments."],
        "informs": "It can inform which glycan and antibody pairs to examine in binding experiments, by antibody developers.",
        "cautions": ["Numbering: lost sites use reference numbering and your table's numbering is used as given; a mismatch gives wrong overlaps.", "Predicted sequons are not measured glycans.", CAV_TABLES],
        "also_from": ["cov_mix", "gly_events"],
        "reading": r_gly_overlap,
    },
    "tc_groups": {
        "what": "The share of each group's genomes with a predicted loss or gain of an MHC class I binder around a substitution, over the HLA alleles you chose.",
        "why": "Substitutions can remove or create peptides that T cells could recognise, so this is a first look at the T-cell layer.",
        "how": ["The epitope step predicts MHC class I binding for peptides around each substitution, with and without it, for the alleles you chose; a window that stops or starts being a binder is a loss or gain. The cell is the share of the group's genomes with at least one."],
        "settings": ["epitope_aff_nm", "epitope_rank_pct"],
        "significance": ["Binder thresholds are operational defaults in the epitope step, not validated; the details panel shows the backend and settings used."],
        "informs": "It can inform which substitutions to examine in T-cell assays, by immunology groups.",
        "cautions": [CAV_TCELL, "Predictors are least accurate for alleles with few training data.", "Only substitutions seen in the sequenced genomes are examined.", CAV_SAMPLING],
        "also_from": ["cov_mix"],
        "reading": r_tc_groups,
    },
    "tc_variants": {
        "what": "The substitutions with the most predicted binder changes, with the number of genomes carrying them.",
        "how": ["Per substitution from the epitope step: genomes carrying it and predicted loss and gain calls (windows times alleles); the 25 with most calls are shown; fewer than k genomes shows '<k'."],
        "settings": [],
        "significance": ["Calls count windows times alleles, not people; more alleles give more calls."],
        "cautions": [CAV_TCELL, "A high call count may reflect many overlapping windows, not a stronger effect.", CAV_SAMPLING],
        "reading": r_tc_variants,
    },
    "tc_allele": {
        "what": "The number of peptide windows whose predicted binder status changes, per HLA allele you chose.",
        "how": ["Counts, per allele, predicted binder losses and gains over all windows and substitutions from the epitope step."],
        "settings": [],
        "significance": ["Counts are windows, not people, and the allele list is yours; there is no threshold."],
        "cautions": [CAV_TCELL, "Equal counts across alleles can simply mean the same windows were counted for each.", "Allele frequencies are not applied here; see the weighting panel."],
        "also_from": ["tc_groups"],
        "reading": r_tc_allele,
    },
    "tc_hla": {
        "what": "For each substitution window, the frequency-weighted share of your listed alleles with a predicted binder loss.",
        "why": "An allele common in the population you care about matters more than a rare one, so frequencies turn allele counts into a weighted share.",
        "how": ["Uses the allele frequencies in your table (setting hla_frequencies): per substitution window, the weight of alleles with a predicted loss divided by the weight of all listed alleles that have a frequency; alleles missing from your table carry no weight."],
        "settings": [],
        "significance": ["No threshold applies; the share is only as good as the frequency table you supply."],
        "informs": "It can inform which substitution windows matter most for the population your table describes, by immunology and vaccine teams.",
        "cautions": ["This is a weighted share of listed alleles, not population coverage of T-cell responses.", CAV_TCELL, "The table is yours; GenoSuv bundles no frequencies."],
        "also_from": ["tc_groups"],
        "reading": r_tc_hla,
    },
    "tc_conservation": {
        "what": "The share of genomes with no substitution in each window of the protein, against the reference.",
        "why": "Conserved windows vary little across the sequenced genomes, which is the property that makes a region a more stable target; it ignores HLA.",
        "how": ["Each substitution in 10_gpc/gpc_mutations.tsv is assigned to a window; the bar is 100% minus the share of genomes with at least one substitution in it; the last window drawn is the last with a substitution."],
        "settings": ["coverage_window"],
        "significance": ["Window size is an operational default (setting coverage_window), not validated; the card quotes a 95% Wilson interval for the least conserved window."],
        "informs": "It can inform where to look for stable T-cell or antibody targets, by vaccine designers.",
        "cautions": ["Conservation in the genomes sequenced now does not mean conservation later.", "A conserved window is not necessarily immunogenic or accessible.", CAV_SAMPLING],
        "also_from": ["cov_mix"],
        "reading": r_tc_conservation,
    },
    "tc_details": {
        "what": "The backend, alleles, status and caveats written by the epitope step.",
        "how": ["Copies the status and caveat files of the epitope step and summarises the backend and alleles from its predictions."],
        "settings": ["epitope_backend"],
        "significance": ["Not applicable: this is a record of how the layer was run."],
        "cautions": ["The caveats are the step's own; read them before using the T-cell panels.", CAV_TCELL, "Backend and thresholds are operational defaults, not validated."],
        "reading": r_tc_details,
    },
    "geo_xtab": {
        "what": "The number of genomes in each group and place.",
        "how": ["Counts genomes by group and by place (state, or LGA when geo_level says so); places and cells below k are pooled or shown as '<k'."],
        "settings": ["geo_level", "k_anonymity"],
        "significance": ["Counts only; shading uses the numbers shown and '<k' cells carry no value."],
        "cautions": [CAV_SAMPLING, CAV_GROUP, "Finer places increase re-identification risk and more small cells."],
        "also_from": ["cov_mix"],
        "reading": r_geo_xtab,
    },
    "geo_flags": {
        "what": "By place: the mean identity to the nearest insert and the share of genomes with a changed contact residue.",
        "why": "It shows whether the genomes that differ most from the inserts come from particular places.",
        "how": ["Per place, the mean identity to each genome's nearest insert and the share of genomes with at least one changed contact residue; places below k are pooled."],
        "settings": ["geo_level", "k_anonymity"],
        "significance": ["No threshold is applied; read both columns with the number of genomes per place from the group-by-place panel."],
        "informs": "It can inform where to sample or test first, by surveillance and reference laboratories.",
        "cautions": ["Places that sequence more are over-represented: this describes the genomes, not the population.", CAV_SEQ, CAV_TABLES],
        "also_from": ["cov_mix"],
        "reading": r_geo_flags,
    },
    "flags_table": {
        "what": "Each rule, group by group, with the number behind it ('yes', 'no' or 'not assessed').",
        "why": "Short visible rules are easier to challenge than a single score: the table shows which rule fired and what is missing.",
        "how": ["Four rules per group, on each genome's nearest insert: changed contact residues, identity below the setting, a glycan change at a contact position, and whether an insert lists the lineage (curated lineages only). A rule fires when its share reaches the group-share setting.", "A rule whose inputs are missing says 'not assessed'."],
        "settings": RULES_SET,
        "significance": ["The thresholds are operational defaults, not validated; changing them changes which rules fire."],
        "informs": "It can inform which groups to bring to binding or neutralisation testing first, by reference laboratories and product developers.",
        "cautions": ["A flag is a prompt to test; it is not a finding about efficacy.", "'Not assessed' differs from 'no': it means the input is missing.", CAV_TABLES, CAV_GROUP],
        "also_from": ["cov_flags_summary", "cov_mix", "gly_events"],
        "reading": r_flags_table,
    },
    "flags_missing": {
        "what": "Which inputs are present and which would make the page more complete, with where each comes from.",
        "how": ["Checks whether each input exists (insert table, contact table, gene sequences, glycan scan, T-cell predictions, HLA frequencies, curated lineages) and lists how to add the missing ones."],
        "settings": [],
        "significance": ["Not applicable: this is a checklist."],
        "cautions": ["An input being present does not mean it is correct.", "A missing input makes its panels 'not assessed', which is not 'no escape found'.", CAV_TABLES],
        "also_from": ["cov_mix", "tc_hla"],
        "reading": r_missing,
    },
    "limits": {
        "what": "What the analysis can and cannot address.",
        "why": "To state the boundary before anyone quotes a figure from this page.",
        "how": ["Static text; no analysis is computed."],
        "significance": ["Not applicable: this panel states scope."],
        "informs": "It can inform how results from the page are described.",
        "cautions": ["The page describes sequences; neutralisation and efficacy need assays.", CAV_TABLES, CAV_SAMPLING],
        "reading": r_limits,
    },
}
