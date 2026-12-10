"""Interpretation entries for the lineage pack (workstream A: genomes, lineage, diversity, quality, place and time).

Format: see genosuv/dashboard/interp/__init__.py. Every `how` below describes what genosuv/dashboard/lineage.py actually does for that panel.
Values of settings are not typed here: the card shows the live value of each setting the panel read.
"""
from __future__ import annotations

from . import generic as G


def _rows(p):
    t = p.get("table") or {}
    cols = t.get("columns") or []
    return [dict(zip(cols, r)) for r in t.get("rows") or []]


def _n(x):
    return G.num(x)


PACK = {
    "why": "Genomic surveillance asks what is circulating, how complete the sequencing is and whether the genomes tell a coherent story in time and place.",
    "informs": "It can inform where to look next (more sequencing, a closer look at some genomes, or a check of the laboratory step); a single panel is not a basis for action.",
    "cautions": ["This page describes the genomes that were sequenced; they are not a random sample of all cases.",
                 "Groups with fewer genomes than the small-cell limit are pooled or withheld, so totals may not add up and a withheld cell is not zero.",
                 "Depth, completeness and divergence limits are operational defaults of this pipeline, not validated cut-offs."],
}

SEG_NOTE = "Segments are never combined: recovery and signal differ between them."


# ---------------------------------------------------------------- dynamic readings
def r_diversity(p, ctx):
    rows = _rows(p)
    out = []
    for r in rows:
        if str(r.get("Group")) in ("ALL", "All", "all"):
            out.append(f"Segment {r.get('Segment')}: pi = {r.get('pi per site')} per site and Tajima's D = {r.get(chr(84) + 'ajima' + chr(39) + 's D')} over n = {G.n_fmt(_n(r.get('n')))} genomes.")
    return out or [f"{len(rows)} segment-by-group estimates; the largest group has n = {G.n_fmt(max((_n(r.get('n')) or 0 for r in rows), default=0))} genomes."]


def r_novelty(p, ctx):
    rows = _rows(p)
    segs = [c for c in (p.get("table", {}).get("columns") or [])[1:]]
    out = []
    ok_row = next((r for r in rows if r.get("Class") == "Confidently placed"), None)
    for s in segs:
        tot = sum(_n(r.get(s)) or 0 for r in rows)
        good = _n(ok_row.get(s)) if ok_row else 0
        if tot:
            ci = G.wilson(good or 0, tot)
            out.append(f"Segment {s}: {G.n_fmt(good)} of {G.n_fmt(tot)} genomes ({G.pct((good or 0) / tot)}"
                       + (f", 95% CI {G.pct(ci[0])} to {G.pct(ci[1])}" if ci and tot >= 10 else "") + ") are confidently placed on the reference panel.")
    other = [r for r in rows if r.get("Class") != "Confidently placed" and any((_n(r.get(s)) or 0) > 0 for s in segs)]
    if other:
        out.append("Not confidently placed: " + "; ".join(f"{r['Class']} ({', '.join(f'{s} {G.n_fmt(_n(r.get(s)))}' for s in segs if _n(r.get(s)))})" for r in other[:3]) + ".")
    return out


def r_candidates(p, ctx):
    rows = _rows(p)
    div = [r for r in rows if str(r.get("Flag", "")).strip().lower() not in ("ok", "")]
    return [f"{len(rows)} genome-segment pair{'s' if len(rows) != 1 else ''} listed; {len(div)} carry a flag other than 'ok' (divergent, ambiguous or not called)."
            + (f" The lowest k-mer containment is {min((_n(r.get('k-mer containment')) for r in rows if _n(r.get('k-mer containment')) is not None), default=None)}." if rows else "")]


def r_rarefaction(p, ctx):
    rows = _rows(p)
    if not rows:
        return []
    last, prev = rows[-1], rows[max(0, len(rows) // 2)]
    c1, c0 = _n(last.get("Categories (median)")), _n(prev.get("Categories (median)"))
    h1 = _n(last.get("Haplotypes (median)"))
    return [f"With all {G.n_fmt(_n(last.get('Genomes')))} genomes the median is {G.n_fmt(c1)} categories (5th to 95th percentile of random orders: {G.n_fmt(_n(last.get('Categories 5th')))} to {G.n_fmt(_n(last.get('Categories 95th')))}) and {G.n_fmt(h1)} distinct sequences."
            + (" Categories had already reached their final number by half the genomes: the curve is flat at the end." if c0 is not None and c1 is not None and c0 >= c1 else " Categories were still rising at half the genomes: more sequencing would probably find more.")]


def r_pairdist(p, ctx):
    rows = _rows(p)
    out = []
    for seg in sorted({r["Segment"] for r in rows}):
        rs = [r for r in rows if r["Segment"] == seg]
        tot = sum(_n(r.get("Pairs")) or 0 for r in rs)
        if tot:
            med = None
            acc = 0
            for r in rs:
                acc += _n(r.get("Pairs")) or 0
                if acc >= tot / 2:
                    med = _n(r.get("Distance (bin centre)"))
                    break
            out.append(f"Segment {seg}: {G.n_fmt(tot)} pairs; the median distance is near {med} (bin centre), and the largest distance seen is near {max((_n(r.get('Distance (bin centre)')) for r in rs if (_n(r.get('Pairs')) or 0) > 0), default=None)}.")
    return out


def r_tanglegram(p, ctx):
    rows = _rows(p)
    flagged = [r for r in rows if str(r.get("Flag", "")).lower() not in ("concordant", "")]
    unin = [r for r in flagged if "uninform" in str(r.get("Flag", "")).lower()]
    return [f"{len(rows)} genomes are listed with a screen result; {len(flagged) - len(unin)} are flagged as discordant between segments and {len(unin)} could not be assessed (uninformative)."]


def r_dnds(p, ctx):
    rows = _rows(p)
    out = [f"{r.get('Region')}: dN/dS = {r.get('dN/dS')} over {G.n_fmt(_n(r.get('Pairs')))} pairs." for r in rows[:3]]
    low = [r for r in rows if _n(r.get("dN/dS")) is not None and _n(r.get("dN/dS")) < 1]
    if rows:
        out.append(f"{len(low)} of {len(rows)} regions have a ratio below 1 (more silent than amino-acid-changing differences).")
    return out


def r_completeness(p, ctx):
    if p.get("summary"):
        out = [p.get("answer", "")]
        summary = p["summary"]
        for seg, n in (p.get("summary", {}).get("segment_pass") or {}).items():
            total = summary.get("total", 0)
            pct = G.pct(n / total) if total else "not available"
            partial = (summary.get("segment_partial") or {}).get(seg, 0)
            unassessed = (summary.get("segment_not_assessed") or {}).get(seg, 0)
            comp = (summary.get("median_completeness") or {}).get(seg)
            depth = (summary.get("median_depth") or {}).get(seg)
            sentence = f"Segment {seg}: {G.n_fmt(n)} of {G.n_fmt(total)} samples ({pct}) meet both the completeness and depth rules; {G.n_fmt(partial)} are partial and {G.n_fmt(unassessed)} are not assessed."
            if comp is not None:
                sentence += f" Median completeness is {G.v_fmt(comp)}%."
            if depth is not None:
                sentence += f" Median mean depth is {G.v_fmt(depth)}×."
            out.append(sentence)
        calls = summary.get("call_agreement") or {}
        if calls.get("assessed"):
            out.append(f"For samples with both calls recorded, {G.n_fmt(calls.get('agree'))} of {G.n_fmt(calls.get('assessed'))} have an exact label match; {G.n_fmt(calls.get('differ'))} labels differ.")
        return [x for x in out if x]
    rows = _rows(p)
    cols = [c for c in (p.get("table", {}).get("columns") or []) if c.endswith("completeness")]
    out = [f"{len(rows)} genomes listed."]
    for c in cols:
        vals = [_n(r.get(c)) for r in rows if _n(r.get(c)) is not None]
        if vals:
            full = sum(1 for v in vals if v >= 90)
            out.append(f"{c}: median {G.v_fmt(G.median(vals))}%; {full} of {len(vals)} genomes ({G.pct(full / len(vals))}) are at least 90% complete.")
    return out


def r_ct(p, ctx):
    rows = _rows(p)
    out = []
    for seg in sorted({r.get("Segment") for r in rows}):
        pts = [(_n(r.get("Ct")), _n(r.get("Completeness"))) for r in rows if r.get("Segment") == seg and _n(r.get("Ct")) is not None and _n(r.get("Completeness")) is not None]
        if len(pts) >= 4:
            def rank(v):
                order = sorted(range(len(v)), key=lambda i: v[i])
                rk = [0.0] * len(v)
                i = 0
                while i < len(order):
                    j = i
                    while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                        j += 1
                    for q in range(i, j + 1):
                        rk[order[q]] = (i + j) / 2 + 1
                    i = j + 1
                return rk
            rr = G.pearson(rank([a for a, _ in pts]), rank([b for _, b in pts]))
            if rr:
                out.append(f"Segment {seg}: {len(pts)} genomes; Spearman rho = {rr[0]:.2f}" + (f" (95% CI {rr[1]:.2f} to {rr[2]:.2f})" if rr[1] is not None else "") + ".")
    return out or [f"{len(rows)} points; too few per segment to describe a relationship."]


def r_clock(p, ctx):
    rows = _rows(p)
    return [f"Segment {r.get('Segment')}: {r.get('Verdict')}; n = {G.n_fmt(_n(r.get('Tips')))} tips over {r.get('Date span (yr)')} years; R2 = {r.get('R2')}, randomisation p = {r.get('Randomisation p')}." for r in rows]


def r_method(p, ctx):
    rows = _rows(p)
    out = []
    for f in sorted({r.get("Factor") for r in rows}):
        rs = [r for r in rows if r.get("Factor") == f and _n(r.get("Mean %")) is not None]
        if len(rs) >= 2:
            hi = max(rs, key=lambda r: _n(r["Mean %"]))
            lo = min(rs, key=lambda r: _n(r["Mean %"]))
            delta = (_n(hi.get("Mean %")) or 0) - (_n(lo.get("Mean %")) or 0)
            out.append(f"{f}: observed mean completeness spans {lo.get('Mean %')}% ({lo.get('Group')}, n = {G.n_fmt(_n(lo.get('n')))}) to {hi.get('Mean %')}% ({hi.get('Group')}, n = {G.n_fmt(_n(hi.get('n')))}), a {G.v_fmt(delta, 1)} percentage-point difference; standard errors are {lo.get('SE %')} and {hi.get('SE %')}.")
    return out[:3]


def r_depth(p, ctx):
    rows = _rows(p)
    out = []
    for seg in sorted({r.get("Segment") for r in rows}):
        med = [_n(r.get("Median")) for r in rows if r.get("Segment") == seg and _n(r.get("Median")) is not None]
        if med:
            out.append(f"Segment {seg}: the median share of positions called across {len(med)} bins is {G.pct(G.median(med))}, lowest in a bin {G.pct(min(med))}.")
    return out


def r_cases(p, ctx):
    rows = _rows(p)
    g = sum(_n(r.get("Genomes")) or 0 for r in rows)
    c = sum(_n(r.get("Cases")) or 0 for r in rows)
    if not c:
        return [f"{G.n_fmt(g)} genomes over {len(rows)} periods; no case counts were available."]
    ci = G.wilson(g, c) if g <= c else None
    return [f"{G.n_fmt(g)} genomes against {G.n_fmt(c)} reported cases over {len(rows)} periods: {G.pct(g / c)} of cases were sequenced overall"
            + (f" (95% CI {G.pct(ci[0])} to {G.pct(ci[1])})" if ci and c >= 10 else "") + "."]


def r_cases_place(p, ctx):
    """Coverage by place, as shares of reported cases - not 'intervals that exclude 0'.

    Every one of these intervals excludes zero, because every place shown has genomes. Saying so says nothing.
    What the reader wants is the spread: which place is best covered, which worst, and by how much.
    """
    rows = _rows(p)
    if not rows:
        return []
    def share(r):
        return _n(r.get("Share sequenced")) or 0
    best, worst = max(rows, key=share), min(rows, key=share)
    g = sum(_n(r.get("Genomes")) or 0 for r in rows)
    c = sum(_n(r.get("Reported cases")) or 0 for r in rows)
    out = [f"{G.n_fmt(g)} genomes against {G.n_fmt(c)} reported cases across {len(rows)} place(s): "
           f"{G.pct(g / c) if c else 'no share'} of the cases reported in them were sequenced."]
    if len(rows) > 1:
        out.append(f"Coverage runs from {G.pct(share(best))} in {best.get('Place')} down to {G.pct(share(worst))} in "
                   f"{worst.get('Place')}; the interval on each is in the table.")
    return out


def r_structure(p, ctx):
    """The structure panel's own reading.

    The generic one reads the table as counts by group and says things like "111 genomes in total across 17
    groups", which is adding up the same genomes once per residue. The numbers that mean something here are
    the residues drawn, how many of them varied, and the denominator the shares are over.
    """
    points = p.get("points") or []
    varied = [pt for pt in points if pt.get("f")]
    if not points:
        return []
    total = p.get("samples")
    where = ""
    if varied:
        top = max(varied, key=lambda pt: pt["f"])
        shown = f"{G.pct(top['f'])} of genomes" + (f" ({top['n']})" if top.get("n") is not None else ", count withheld")
        where = f" The most variable residue drawn is {top.get('a') or 'residue'} {top['p']}, at {shown}."
    over = f", over {G.n_fmt(total)} genomes with this gene" if total else " in these genomes"
    return [f"{G.n_fmt(len(points))} residues of chain {p.get('chain', '?')} are drawn, {G.n_fmt(len(varied))} of them "
            f"carrying a substitution{over}.{where}"]


def r_mantel(p, ctx):
    rows = _rows(p)
    return [f"Segment {r.get('Segment')}: Mantel r = {r.get('r')} (one-sided p = {r.get('p (one-sided)')}) over {G.n_fmt(_n(r.get('Genomes')))} genomes; mean distance {r.get('Mean distance, same place')} within a state against {r.get('Mean distance, different place')} between states." for r in rows]


def r_module(p, ctx):
    files = p.get("files") or []
    if not files:
        return ["The step wrote no result tables; see its notes."]
    return [f"{len(files)} result file{'s' if len(files) != 1 else ''} shown: " + ", ".join(f"{f['name']} ({f['n_rows']} row{'s' if f['n_rows'] != 1 else ''})" for f in files[:4]) + "."]


def r_meta(p, ctx):
    rows = _rows(p)
    low = [r for r in rows if _n(r.get("Filled %")) is not None and _n(r.get("Filled %")) < 80]
    worst = min(rows, key=lambda r: _n(r.get("Filled %")) if _n(r.get("Filled %")) is not None else 101) if rows else None
    return [f"{len(rows)} fields checked; {len(low)} are filled in less than 80% of records." + (f" The least complete is {worst.get('Field')} at {worst.get('Filled %')}% of {G.n_fmt(_n(worst.get('Records')))} records." if worst else "")]


def r_tiers(p, ctx):
    rows = _rows(p)
    out = []
    for r in rows:
        t = [_n(r.get(f"Tier {i}")) or 0 for i in (1, 2, 3, 4)]
        tot = sum(t)
        if tot:
            ci = G.wilson(t[0], tot)
            out.append(f"Segment {r.get('Segment')}: {G.n_fmt(t[0])} of {G.n_fmt(tot)} genomes ({G.pct(t[0] / tot)}" + (f", 95% CI {G.pct(ci[0])} to {G.pct(ci[1])}" if ci and tot >= 10 else "") + f") are tier 1; {G.n_fmt(t[3])} are tier 4 (nothing usable).")
    return out


def r_tree(p, ctx):
    rows = _rows(p)
    out = []
    for seg in sorted({r.get("Segment") for r in rows}):
        rs = [r for r in rows if r.get("Segment") == seg]
        ref = sum(1 for r in rs if str(r.get("Kind", "")).lower().startswith("ref"))
        out.append(f"Segment {seg}: {len(rs) - ref} study genomes and {ref} reference sequences are on the tree.")
    return out


def r_tile(p, ctx):
    rows = _rows(p)
    g = sum(_n(r.get("Genomes")) or 0 for r in rows if _n(r.get("Genomes")) is not None)
    zones = sorted({r.get("Zone") for r in rows if r.get("Zone")})
    return [f"{len(rows)} places listed ({G.n_fmt(g)} genomes) in {len(zones)} zone{'s' if len(zones) != 1 else ''}; the largest is {max(rows, key=lambda r: _n(r.get('Genomes')) or 0).get('Place')} with {G.n_fmt(max((_n(r.get('Genomes')) or 0 for r in rows), default=0))} genomes."] if rows else []


def r_workflow(p, ctx):
    s = p.get("summary") or {}
    if s.get("tasks") is None:
        out = ["No readable Nextflow task trace was available in this run; the planned stage list is shown where present."]
    else:
        out = [f"The trace records {G.n_fmt(s.get('tasks'))} tasks: {G.n_fmt(s.get('completed'))} completed, {G.n_fmt(s.get('cached'))} cached, {G.n_fmt(s.get('failed'))} failed and {G.n_fmt(s.get('other'))} with another status. Summed task duration is {G.v_fmt(s.get('task_hours'), 3)} hours; parallel tasks overlap, so this is not wall time."]
    stage_counts = p.get("stage_counts") or {}
    if p.get("stage_total"):
        out.append(f"The plan lists {G.n_fmt(p['stage_total'])} stages: {G.n_fmt(stage_counts.get('run', 0))} selected, {G.n_fmt(stage_counts.get('auto', 0))} added as dependencies, {G.n_fmt(stage_counts.get('off', 0))} switched off, {G.n_fmt(stage_counts.get('skipped', 0))} skipped and {G.n_fmt(stage_counts.get('unavailable', 0))} unavailable.")
    rows = p.get("processes") or []
    slow = next((r for r in rows if _n(r.get("p90_sec")) is not None), None)
    if slow:
        out.append(f"Longest P90 task duration: {slow['process']} at {G.v_fmt(_n(slow.get('p90_sec')))} seconds, from {G.n_fmt(_n(slow.get('tasks')))} tasks (median {G.v_fmt(_n(slow.get('median_sec')))} seconds).")
    failed = [r for r in rows if (_n(r.get("failed")) or 0) > 0]
    if failed:
        out.append("Processes with failed tasks: " + "; ".join(f"{r['process']} ({G.n_fmt(_n(r['failed']))})" for r in failed[:3]) + ".")
    out.append("Retry counts are available in this trace." if s.get("retry_recorded") else "Retry counts were not recorded in this trace.")
    return out


# ---------------------------------------------------------------- entries
# The research question each panel answers; the panel shows it under its title and the card opens with it.
QUESTIONS = {
    "mod_epitopes": "What did the epitope and glycosylation prediction step produce for these genomes?",
    "mod_denovo": "What did de novo assembly recover for the samples that no reference fitted?",
    "mod_beast": "What did the BEAST skygrid run produce, as an alternative to the dated tree?",
    "mod_transmission": "What would a transmission-tree module be able to suggest, and under what assumptions?",
    "mod_epimodels": "What do the case-count models estimate from the reported cases?",
    "lineage_by_place": "Which lineages or reference groups circulate in each state?",
    "tile_map": "How are the sequenced genomes distributed across the country?",
    "explore": "How does the composition change when the genomes are grouped and split in different ways?",
    "lineage_drill": "Does the composition differ below the state, where that detail is allowed?",
    "temporal": "How has the mix of lineages or groups changed over the sampling window?",
    "diversity": "How genetically diverse are the sequenced genomes?",
    "tree": "How do these genomes sit relative to the reference panel?",
    "novelty": "Which genomes are confidently placed, and which look unusual to both tools?",
    "candidates": "Which genomes diverge enough from every reference to deserve a closer look?",
    "rarefaction": "Has the sampling been deep enough to have found the categories that are there?",
    "pairdist": "How far apart are these genomes from one another?",
    "tanglegram": "Do the segments of the same samples tell the same story?",
    "gpc_sites": "Which positions of the gene of interest vary, and does that differ between groups?",
    "gpc_structure": "Where on the folded gene do the varying residues sit, and are they together or scattered?",
    "gpc_baseline": "Which substitutions have appeared since the stated baseline window?",
    "epitope_sites": "Does the variation fall inside the epitopes that were supplied?",
    "epitope_burden": "How many epitope changes does each group carry?",
    "dnds": "Is any region of the gene of interest under measurable selection?",
    "selection_tests": "Do formal tests find episodic selection on the gene of interest, and could recombination invalidate them?",
    "segment_concordance": "Do the segment-level calls agree with one another?",
    "completeness": "Which samples produced a sequence complete enough to use, and which did not?",
    "ct_scatter": "Does the amount of target detected predict how complete the genome is?",
    "temporal_signal": "Do these genomes carry enough temporal signal for a dated analysis?",
    "method_perf": "Which run or sample factors go with a more complete genome?",
    "depth_profile": "Where along each segment are positions called, and where are they not?",
    "growth": "Is any category growing or shrinking as a share of what was sequenced?",
    "lineage_advantage": "Is any lineage taking a larger share of what gets sequenced, quarter on quarter?",
    "forecast_skill": "Could a fit like this have called the quarters this run already holds?",
    "forecast_scores": "How well did the monthly projections score on their own past?",
    "pipeline_comparison": "Where do GenoSuv and a reference pipeline give different answers on the same samples?",
    "nextclade_rules": "Which Nextclade quality rule is behind a genome's overall grade?",
    "seasonal_pattern": "Do the counts rise and fall with the calendar, or is this the one epidemic in view?",
    "cases_vs_seq": "What share of the reported cases was sequenced, period by period?",
    "cases_by_place": "Which places are sequenced least, relative to the cases reported there?",
    "case_clusters": "Is any run of places and months holding more cases than its own margins imply?",
    "recurrent_sites": "Did this change arise once and get inherited, or arise over and over?",
    "reassortment_strength": "Do two segments disagree about who is related to whom, more than one shared history would make them?",
    "placement": "How firmly could the sequences added later be placed on the existing tree?",
    "tree_support": "Which of the groupings this tree draws would survive a different tree?",
    "place_structure": "Do neighbouring places report alike, and how much does a small count really say?",
    "migration": "How many changes of place does the tree need between the sampled places?",
    "mantel": "Are genetically close genomes more likely to come from the same place?",
    "metadata_completeness": "Which metadata fields are present often enough to analyse?",
    "workflow_perf": "Which workflow processes used this run's compute, and did any fail?",
    "quality_tiers": "How do the genomes distribute across the quality tiers?",
    "cross_tool": "Do the lineage callers agree with one another?",
    "qc_fail": "Why did the genomes that failed quality control fail?",
}


ENTRIES = {
    "lineage_by_place": {
        "what": "The share of genomes in each lineage (or reference group) for each state.",
        "why": "To see whether the same lineages circulate everywhere or whether places differ, which shapes where sequencing and public-health attention are needed.",
        "how": ["Each genome is assigned to its state from the sample table and to a lineage from the sample table's lineage column (or, if the labels are not curated lineages, to its nearest reference group).",
                "States and categories with fewer genomes than the small-cell limit are pooled so that no small cell can be recovered by subtraction."],
        "settings": ["geo_level"],
        "significance": ["Differences between states are read with their counts: a state with few genomes has wide intervals and an unstable mix."],
        "informs": "It can inform which states may need more sequencing and whether a lineage appears confined to one area; surveillance leads and laboratory managers usually act on this.",
        "cautions": ["Shares describe who was sequenced; states that sequence more are over-represented.", "A nearest-reference group is a clustering label, not a lineage, unless the panel title says lineage.",
                     "Pooled cells are withheld, not zero."],
    },
    "tile_map": {
        "what": "A map of Nigeria's state boundaries with a ring at each state capital. Ring size reflects the number of sequenced genomes and its sectors show category shares; the state map can be opened to inspect LGA boundaries.",
        "why": "To show the geographic context of the sequenced sample and make the state-to-LGA geography easy to explore.",
        "how": ["State and LGA outlines use the bundled GRID3 operational boundary layers (CC BY 4.0).", "Rings are centred on state capitals, not sample locations; their sectors show the state's category mix.", "Click a state to open its LGA map. LGA values are drawn only when geographic detail is set to LGA; small LGAs are pooled and remain visually unlabelled.", "The Tiles by zone view is a schematic layout, not geography."],
        "settings": ["geo_level"],
        "significance": ["The rings encode sample counts and composition; shaded state fills only identify the leading category. They do not show incidence."],
        "informs": "It can inform where the sample is thin and how category composition varies geographically; it does not show incidence or sample coordinates.",
        "cautions": ["The state-capital ring positions are reference points, not locations of patients or collection sites.", "Operational administrative boundaries are contextual and may not represent gazetted legal boundaries.", "Small LGA groups are withheld, not zero."],
        "reading": r_tile,
    },
    "lineage_drill": {
        "what": "The lineage composition below state level (local government area) for a chosen state.",
        "why": "To look for local structure inside a state when finer detail is justified.",
        "how": ["Shown only when place detail is set to local government area, because small areas can identify people.", "Areas with fewer genomes than the small-cell limit are pooled."],
        "settings": ["geo_level"],
        "significance": ["Counts per area are small; treat patterns as leads, not findings."],
        "informs": "It can inform targeted follow-up in a district when local detail is permitted and the counts are adequate.",
        "cautions": ["Finer geography raises re-identification risk: keep it off for anything shared.", "Pooled areas are withheld, not zero."],
    },
    "temporal": {
        "what": "How the lineage or group mix changes over sampling periods.",
        "why": "To see replacement of one lineage by another, emergence or disappearance over the sampling window.",
        "how": ["Genomes are binned by collection month into quarters (or months for short windows) using the sample table's collection date, then counted by category.",
                "Periods with fewer genomes than the small-cell limit are shown as gaps; genomes without a date or call are left out."],
        "significance": ["A change in share between two periods is read with the number of genomes in each: shares from fewer than 10 genomes move a lot by chance."],
        "informs": "It can inform whether sequencing should be intensified when a lineage appears to be rising; epidemiologists and surveillance leads usually discuss this.",
        "cautions": ["The pattern follows sampling effort over time and is not incidence.", "Genomes without a collection date are excluded, which can bias the picture.", "Quarterly bins smooth short-term changes."],
    },
    "diversity": {
        "what": "How genetically varied the study genomes are, per segment: nucleotide diversity and Tajima's D.",
        "why": "To describe how much variation circulates and whether the pattern looks like recent expansion or older structure.",
        "how": ["Nucleotide diversity (pi) is the average proportion of sites that differ between two genomes, from the alignment of the study genomes for that segment.",
                "Tajima's D compares pi with the number of variable sites; groups below the small-cell limit are left out."],
        "significance": ["There is no fixed threshold: compare segments and groups with each other, and read D only as a description of the sample because outbreak sampling is clustered."],
        "informs": "It can inform the choice of the next analysis (for example whether a dated analysis is worth trying) and how representative the sample is.",
        "cautions": [SEG_NOTE, "Tajima's D assumes a randomly mating population of constant size, which outbreak data are not.", "Sites with gaps or N are handled by the diversity command's complete-site rules."],
        "reading": r_diversity,
    },
    "tree": {
        "what": "The maximum-likelihood tree of the study genomes (and reference sequences) for each segment.",
        "why": "To see how the genomes relate to each other and to known references: clusters, long branches and where new genomes sit.",
        "how": ["The tree file written by the alignment-and-tree step (IQ-TREE on a MAFFT alignment) is read and drawn; tip colour is the lineage or the place.", "Branch lengths are substitutions per site; support values appear only if IQ-TREE wrote them."],
        "significance": ["Short branches in a tree of near-identical genomes cannot resolve relationships; look at branch support where it exists before trusting a grouping."],
        "informs": "It can inform which genomes cluster together and which sit apart, a starting point for follow-up rather than a conclusion about transmission.",
        "cautions": ["A tree is an estimate; different methods can give different shapes.", "References are context and are never a substitute for study genomes.", "Large sets are not drawn above the tip limit."],
        "reading": r_tree,
    },
    "novelty": {
        "what": "How confidently each genome was placed on the reference panel, and what Nextclade's quality check says when it was run.",
        "why": "To find genomes that are not well described by the references, which could be new variants or poor sequences.",
        "how": ["A k-mer screen compares each genome with every reference and reports the share of its k-mers found in the nearest one (containment) and the margin over the runner-up.", "Genomes are classed as confidently placed, divergent, ambiguous between two groups, not called (too incomplete) or lacking a reference."],
        "significance": ["The classes use operational limits on containment and margin set by the pipeline, not validated cut-offs."],
        "informs": "It can inform which genomes deserve a closer look with an independent method such as Nextclade or a tree.",
        "cautions": ["A divergent flag is a screen, not evidence of a new lineage.", "The k-mer screen and Nextclade are two views; disagreement needs review by a person."],
        "reading": r_novelty,
    },
    "candidates": {
        "what": "The genomes the screen could not place confidently, with the numbers behind that call.",
        "why": "So a person can inspect the specific genomes that may be novel or poor quality.",
        "how": ["Lists genome-segment pairs whose screen flag is not 'ok' (low containment, a small margin to the runner-up, or not called), with Nextclade's QC status beside them when it was run."],
        "significance": ["Low containment with a small margin is what 'divergent' means here; read both numbers, not the flag alone."],
        "informs": "It can inform which genomes to re-check with an independent tree, a read-level look or Nextclade before anyone calls a new lineage.",
        "cautions": ["A candidate is not a claim that a new lineage exists.", "Genomes with much missing sequence can look divergent because of the gaps.", "Anonymous labels are used; the key is held in the laboratory."],
        "reading": r_candidates,
    },
    "rarefaction": {
        "what": "How many lineages (or groups) and distinct sequences are found as genomes are added.",
        "why": "To judge whether the sequencing effort has found most of the variety that is there or would find more with more genomes.",
        "how": ["Genomes are added in random order 200 times; at each size the median and the 5th to 95th percentile of the number of categories and of distinct aligned sequences are drawn."],
        "significance": ["A curve that is flat at the end suggests the effort has found most of the variety; a rising curve suggests more sequencing would find more."],
        "informs": "It can inform whether more genomes are needed to describe what circulates.",
        "cautions": ["Distinct sequences count gaps and Ns as differences, so poor sequences inflate it.", "It describes sampled genomes, not all cases."],
        "reading": r_rarefaction,
    },
    "pairdist": {
        "what": "The spread of pairwise genetic distances between the study genomes, per segment.",
        "why": "To see how related the genomes are: many near-zero distances suggest clusters of close relatives, a long right tail suggests divergent genomes.",
        "how": ["For each pair of genomes the p-distance (share of compared sites that differ; gaps and Ns are not compared) is counted into bins.", "At most 500 genomes per segment are used (a fixed random sample) to keep the calculation fast."],
        "significance": ["There is no threshold; compare the shape between segments and between runs."],
        "informs": "It can inform the choice of the SNP threshold for clusters and whether divergent genomes warrant a closer look.",
        "cautions": ["Pairs are not independent: one divergent genome appears in many pairs.", "A random sample of genomes is used above the cap."],
        "reading": r_pairdist,
    },
    "tanglegram": {
        "what": "The same genomes on the S-segment tree and the L-segment tree, joined by lines; flagged genomes are in red.",
        "why": "To look for genomes whose two segments tell different stories, which would be a reassortment candidate.",
        "how": ["Trees for both segments are drawn with matching genomes joined; a neighbour-based screen from the evolution step flags genomes whose closest relatives differ between segments, and a normalised Robinson-Foulds distance compares the two trees."],
        "significance": ["The distance and the flags are screens: a high distance does not show reassortment, and an absence of flags does not rule it out."],
        "informs": "It can inform which genomes to check with read-level evidence and independent trees; it is context, not a conclusion.",
        "cautions": ["Poorly resolved trees produce false discordance.", "Genomes with a missing segment cannot be assessed (listed as uninformative)."],
        "also_from": ["tree"],
        "reading": r_tanglegram,
    },
    "gpc_structure": {
        "what": "The backbone of the structure you supplied, one point per residue, coloured by the share of genomes carrying a substitution there.",
        "why": "A list of positions says which residues vary. Seeing them on the fold says whether they vary together in one patch - a surface, a pocket, an interface - or scattered through the protein, which are different stories.",
        "how": ["The builder reads the alpha carbon of each residue of one chain from your PDB or mmCIF file and joins it to the per-position substitution frequencies from the gene-of-interest step.",
                "The structure's residue numbers are converted to the gene's own numbering with the offset you set; a residue carrying an insertion code is left out rather than renumbered.",
                "A count of genomes below the small-cell limit is withheld while the share is kept, because a share names nobody.",
                "Only the coordinates reach the page: it rotates them in the browser, with no structure library and no network."],
        "significance": ["Read the colour against the denominator in the note: a dark residue in a run of thirty genomes is thirty genomes, not a population."],
        "informs": "It can inform which varying residues are worth examining together, as a region rather than one by one.",
        "cautions": ["The structure is the one you supplied and is evidence about the protein, not about these genomes.",
                     "Where a residue sits says nothing about what a substitution there does.",
                     "A position with no residue in this chain is not drawn, and the note says how many."],
        "reading": r_structure,
    },
    "gpc_sites": {
        "what": "The share of genomes carrying a substitution at the most variable positions of the gene of interest, by group.",
        "why": "To see which positions of the protein vary and whether groups differ at them.",
        "how": ["The gene of interest is extracted from every genome and compared with the reference protein; the most variable positions are shown by group, in the reference's numbering."],
        "significance": ["Frequencies near 1 mean almost every genome in the group differs from the reference at that position; groups with few genomes are left out."],
        "informs": "It can inform which positions deserve a look in the context of known functional sites, for example by structural or immunological colleagues.",
        "cautions": ["Numbering follows the reference protein, not the literature.", "A substitution is a difference from one reference, not necessarily a change that matters."],
    },
    "gpc_baseline": {
        "what": "Substitutions of the gene of interest that appear after a stated baseline window and were not seen inside it.",
        "why": "Without a fixed baseline, 'new' quietly means 'new since the last time I looked': the comparison set moves every time samples are added.",
        "how": ["The baseline window is a setting, not a guess, and is named in the note with the number of genomes inside it.",
                "A substitution counts as new only when it is absent from the baseline window and from anything earlier.",
                "Genomes without a collection date cannot be placed on either side and are counted separately.",
                "A substitution carried by fewer genomes than the small-cell limit is withheld."],
        "significance": ["New here means new to this data set, not new to the virus: the same change may simply never have been sequenced before.",
                         "The share is over genomes collected after the window, so it is a share of the recent set and not of all infections.",
                         "A wider baseline window makes fewer things look new; the window is shown so the comparison can be judged."],
        "informs": "It can inform which positions to watch and which to raise with colleagues who know the protein.",
        "cautions": ["Sequencing effort changes over time, so a substitution can appear new because sampling moved rather than because the virus did.",
                     "Numbering follows the reference protein, not the literature.",
                     "This panel does not test whether a change matters; it only separates the familiar from the unfamiliar in this run."],
    },
    "epitope_sites": {
        "what": "The share of genomes in each group with at least one substitution inside each curated epitope.",
        "why": "To see whether the variation falls inside regions that antibodies or T cells are known to target.",
        "how": ["Epitope positions come from your curated epitope table; each genome's substitutions are checked against them."],
        "significance": ["A high share means many genomes differ inside that epitope from the reference; it is a lead for laboratory testing."],
        "informs": "It can inform which epitopes to test in the laboratory and where a vaccine or antibody assessment may be needed.",
        "cautions": ["A substitution inside an epitope does not show immune escape.", "Without a curated epitope table this panel cannot be drawn."],
    },
    "dnds": {
        "what": "The ratio of amino-acid-changing to silent change (dN/dS) in each region of the gene of interest.",
        "why": "To describe the kind of selection acting on the protein: below 1 suggests constraint, above 1 suggests variation is favoured.",
        "how": ["Between sampled sequences, non-synonymous and synonymous differences are counted per site (Nei-Gojobori) and summed over pairs; the ratio of those sums is reported per region."],
        "significance": ["A ratio below 1 is the usual pattern; a ratio above 1 over a few differences is unstable. Compare regions with each other and note the number of pairs."],
        "informs": "It can inform which regions are under constraint and which may tolerate change, for assay and vaccine design discussions.",
        "cautions": ["With few differences the ratio is unstable.", "Pairs of closely related sequences share ancestry and are not independent.", "It describes the sample, not a test of selection."],
        "reading": r_dnds,
    },
    "selection_tests": {
        "what": "Results of HyPhy's gene-wide test (BUSTED), per-branch test (aBSREL), relaxation test (RELAX, only if supplied) and recombination screen (GARD), with p-values and false-discovery adjusted q-values across branches.",
        "why": "To check whether any signal of episodic selection survives a formal test, and whether recombination makes that test unreliable.",
        "how": ["Each test comes from a HyPhy run on the codon alignment and tree of the gene; GARD searches for breakpoints and, when it finds any, the verdicts of the other tests are withheld.", "Where several branches are tested the table adds a Benjamini-Hochberg q-value across them."],
        "significance": ["A small q-value on a branch, or a small gene-wide p-value, is a lead; compare it with the recombination line and the number of tests."],
        "informs": "It can inform which genes or lineages deserve a closer look with larger, longer-spanning samples.",
        "cautions": ["Exploratory: short outbreaks inflate omega, so a signal over weeks of spread is weak evidence of selection.", "Recombination invalidates the tests; a GARD breakpoint withholds their verdicts, and finding no breakpoint is not evidence that there is none.", "The HyPhy field names were not checked against a real HyPhy run."],
    },
    "epitope_burden": {
        "what": "The mean number of substitutions inside curated epitope sites per genome, by group.",
        "why": "To compare how much the groups differ from the reference at sites that matter for immunity.",
        "how": ["For each genome the substitutions inside the epitope table's positions are counted; the mean and its standard error are shown per group with enough genomes."],
        "significance": ["A larger mean means more differences at epitope sites in that group; compare means with their standard errors and the group sizes."],
        "informs": "It can inform which groups to prioritise for antibody or vaccine matching.",
        "cautions": ["More substitutions at epitope sites is a reason to look, not a measure of immune escape.", "The count depends on how your epitope table was curated."],
    },
    "segment_concordance": {
        "what": "A table of the lineage call on one segment against the call on the other segment.",
        "why": "To find genomes whose two segments fall in different lineages, which could point to reassortment or to a labelling problem.",
        "how": ["Each genome is counted in the cell for its call on the first segment (rows) and its call on the second (columns); cells below the small-cell limit show '<k'."],
        "significance": ["Cells on the diagonal are agreement; off-diagonal cells are candidates to check. Hidden cells are not zero."],
        "informs": "It can inform which genomes to check with independent trees and read-level evidence.",
        "cautions": ["Totals are not shown so a hidden cell cannot be recovered.", "Mismatches can come from poor assembly or naming differences, not only reassortment."],
    },
    "mod_epitopes": {
        "what": "Results of the optional epitope and glycosylation prediction step, as the step wrote them.",
        "why": "To bring predicted T-cell binding and N-glycan changes into the same dashboard.",
        "how": ["Shows the step's summary tables and its caveat text; nothing is recomputed here."],
        "significance": ["Predicted binding is a model output; read the step's own thresholds and caveats."],
        "informs": "It can inform which variants to test experimentally.",
        "cautions": ["Predicted binding is not immunogenicity or escape.", "The HLA list is yours to choose and is not matched to a population by default."],
        "reading": r_module,
    },
    "completeness": {
        "what": "A sample-by-sample QC chart of overall genome status, per-segment completeness and depth, read yield, mapped-read share, and available lineage calls.",
        "why": "Which samples meet the configured sequence-readiness rules, and do the available lineage callers assign the same label to each sample?",
        "how": ["For each anonymous sample label, the chart pairs overall genome status with per-segment completeness and mean depth, total and mapped reads, the dashboard group call, and a Nextclade call when present.", "A segment passes only when both its completeness threshold and minimum mean depth are met. Call agreement is an exact case-insensitive label comparison, matching the cross-tool matrix; missing calls are not assessed. Samples are ordered by their weakest segment, and search, status filter, sort and paging operate on the displayed sample records."],
        "settings": ["min_depth"],
        "significance": ["The pass share describes the samples in this run that meet both configured rules; it is a sequencing QC summary, not a measure of disease severity or transmission.", "The completeness and depth thresholds are operational settings, not validated clinical cut-offs; compare segments and read the sample counts alongside each percentage."],
        "informs": "It can inform which samples and workflow stages merit QC review, and which caller disagreements need naming or call-quality review. Compare these records with the aggregate cross-tool panel and tree support summaries.",
        "cautions": [SEG_NOTE, "A low value can reflect sample material, library preparation, sequencing or mapping; this panel cannot tell those explanations apart.", "Call labels can differ because callers use different nomenclature; a mismatch is a review cue, not proof that either caller is wrong.", "The per-segment pass share counts samples meeting both rules; samples without the required completeness or depth data remain not assessed.", "Place, date and nucleotide changes are not shown in this per-sample view. Sample labels remain anonymous unless the dashboard was explicitly configured to show IDs."],
        "reading": r_completeness,
    },
    "workflow_perf": {
        "what": "The analysis-stage plan and aggregated Nextflow task status, duration and resource-use metadata for this run.",
        "why": "Which analysis stages were selected or unavailable, and which executed workflow processes consumed the most compute or had failed tasks?",
        "how": ["stage_plan.tsv supplies each analysis stage and its planned state (selected, added automatically, switched off, skipped or unavailable).", "Tasks are grouped by the process name in pipeline_info/trace.txt; any parenthesized task/sample suffix is removed before display. Median and 90th-percentile task durations, summed task hours, failure counts, retries when recorded, median CPU and peak resident memory are summarized per process."],
        "significance": ["A high P90 means a minority of tasks in that process ran longer than most; use task counts and the run configuration when comparing processes.", "Summed task duration includes parallel work and is not elapsed run time. CPU and memory fields depend on what the execution environment recorded."],
        "informs": "Helps pipeline maintainers prioritize performance or reliability review and interpret this run alongside its recorded workflow versions and settings.",
        "cautions": ["These are workflow task metrics, not sample turnaround times or biological findings.", "A failed task is a pipeline event; this panel does not diagnose its cause.", "Task labels are aggregated by process and sample/task suffixes are removed before display. Retry counts are marked unavailable when the trace lacks attempt data."],
        "reading": r_workflow,
    },
    "ct_scatter": {
        "what": "Each genome's diagnostic Ct against how much of its segment was called.",
        "why": "To check the expected link between viral load (low Ct) and complete genomes, and to spot samples that behave differently.",
        "how": ["Each point pairs a Ct from the sample table with the segment completeness; a Spearman rank correlation is computed over the points."],
        "significance": ["A negative correlation is expected (higher Ct, less virus, less complete); the interval around rho shows how well it is determined."],
        "informs": "It can inform a Ct cut-off for sequencing and whether failures are explained by low viral load.",
        "cautions": ["Ct is assay-specific and not comparable across assays or laboratories.", "Different Ct columns are different assays.", "Correlation is not cause."],
        "reading": r_ct,
    },
    "temporal_signal": {
        "what": "Whether genetic distance from the root grows with sampling date, per segment.",
        "why": "A dated (time-scaled) analysis is only meaningful if there is a clock-like signal; this decides whether to attempt one.",
        "how": ["Distances from the root of the tree are regressed on collection date; a randomisation test shuffles the dates to give a p-value; the slope gives a rate."],
        "significance": ["A verdict of weak or no signal means a dated analysis would rest on the model, not on the data; R2 describes the pattern but only the randomisation p-value tests it."],
        "informs": "It can inform whether to run TreeTime or BEAST at all, or to rely on a non-dated tree.",
        "cautions": ["Tips share ancestry, so the ordinary regression p-value is not valid; use the randomisation p-value.", "Dates are shown to the month.", "A short sampling window gives little power."],
        "reading": r_clock,
    },
    "method_perf": {
        "what": "Observed mean completeness on the weakest segment, grouped by sequencing run, Ct band, PCR result and sex when those fields are present.",
        "why": "Do sequencing-run or sample groups show different completeness patterns that can help target a QC review?",
        "how": ["The panel selects the segment with the lowest median completeness, then calculates each available group's mean completeness and standard error from the sample table.", "Ct values are grouped into fixed bands; small groups are pooled at k. The comparisons are descriptive and unadjusted."],
        "significance": ["The percentage-point difference describes the observed gap between the lowest- and highest-mean groups; it is not a tested effect, and the factor may simply travel with something else.", "Read means with each group's sample count and standard error. Groups can differ in more than one factor."],
        "informs": "It can prioritize which sequencing runs or sample groups to review alongside the individual QC panel.",
        "cautions": ["Groups are not adjusted for each other: Ct, PCR result, sex and sequencing run may overlap.", "Association is not cause; these are surveillance-run data, not a controlled comparison.", "Only fields present in the sample table are analyzed."],
        "reading": r_method,
    },
    "depth_profile": {
        "what": "Where along each segment positions were called, by position bin.",
        "why": "To see whether dropout is concentrated in particular regions, which points to primer or capture problems.",
        "how": ["The consensus genomes are split into 50 bins along each segment; the share of positions that are A, C, G or T is computed per genome and the median and middle half across genomes are drawn."],
        "settings": ["min_depth"],
        "significance": ["A dip in the median at a position shows many genomes lack coverage there."],
        "informs": "It can inform capture or amplification redesign and masking decisions.",
        "cautions": ["It is computed from the consensus, not from read depth.", "Bins average over many positions."],
        "reading": r_depth,
    },
    "mod_denovo": {
        "what": "Results of the optional de novo assembly step for samples the reference route handled badly.",
        "why": "To show genomes recovered without a reference alongside the reference-based ones.",
        "how": ["Shows the step's summary tables and notes as written; the genomes are never added to the trees on this page."],
        "significance": ["Read the step's status for each sample: coverage of the nearest reference and contig length tell how complete the assembly is."],
        "informs": "It can inform whether highly divergent samples can be rescued.",
        "cautions": ["Assemblies from low-depth capture data can be chimeric or truncated.", "Placement works only up to a moderate divergence from the panel."],
        "reading": r_module,
    },
    "lineage_advantage": {
        "what": "Each lineage's change in share per quarter against the most common one, from a multinomial fit, with intervals and a test of whether the lineages differ at all.",
        "why": "A lineage rising from a tenth of sequenced cases to a third is the standard surveillance signal, and it deserves a fit rather than two bars read side by side. What it is a signal of is the harder question, which the wording is careful about.",
        "how": ["A multinomial logistic regression of lineage counts on quarter, with the largest lineage as the reference so every slope reads against the one most people will have in mind.",
                "Lineages with too few genomes are left out rather than fitted as noise, and a lineage below the small-cell limit is not shown on its own.",
                "A likelihood-ratio test against a model with no time terms says whether the shares move at all."],
        "significance": ["Read the interval, not the slope. A slope whose interval includes zero is a lineage whose share has not been shown to move."],
        "informs": "It can inform which lineage to look at next, alongside where and when it was sequenced.",
        "cautions": ["This is a share of what was sequenced, not of infections: a rising share can mean a lineage spread, or that the places it was already in started sequencing more.",
                     "Nothing here is a growth rate, a transmissibility estimate or a forecast.",
                     "Sequencing effort moves between quarters, which this model does not adjust for."],
    },
    "growth": {
        "what": "Change over time of each category's share, as a logistic slope with a 95% interval.",
        "why": "To describe whether a lineage is becoming more or less common in the sequenced samples.",
        "how": ["For each category with enough genomes, its share of quarterly periods is fitted against time by logistic regression (one category against all others), giving a slope in log-odds per year and a 95% interval; at least 10 genomes on each side are needed."],
        "significance": ["A slope whose interval includes 0 means the data do not rule out no change; a positive slope with an interval above 0 describes a rising share among sequenced genomes."],
        "informs": "It can inform whether a rising lineage should be followed more closely.",
        "cautions": ["Exploratory: it describes the sequenced samples, not incidence.", "A few periods or uneven sampling make the slope fragile.", "Many categories are tested at once."],
    },
    "cases_vs_seq": {
        "what": "Genomes sequenced per period against reported cases, and the share of cases sequenced.",
        "why": "To judge how representative the sequenced genomes are of the reported cases.",
        "how": ["Genomes per period come from the sample table; reported cases per period come from the case-count file you supplied."],
        "significance": ["A low share sequenced means the genomes may not represent the cases; a high share improves representativeness."],
        "informs": "It can inform sequencing targets by period.",
        "cautions": ["Needs a case-count file; without it the panel cannot be drawn.", "Periods with fewer genomes than the small-cell limit show no bar."],
        "reading": r_cases,
    },
    "cases_by_place": {
        "what": "The share of reported cases that produced a genome, place by place, with 95% intervals.",
        "why": "A place can look quiet because little was sequenced there. Putting the genome count over the cases reported in the same place separates a quiet place from an unexamined one.",
        "how": ["Genomes are counted by the place recorded for each sample; reported cases come from the place column of the case-count file you supplied.",
                "Place names are matched ignoring case, spacing and hyphens; a place with no matching case row is named in the note rather than counted as zero.",
                "Each share carries a Wilson 95% interval, and places with fewer genomes than the small-cell limit are not shown."],
        "significance": ["Compare places against each other, not against a target: the share depends on how completely cases were reported there as well as on sequencing."],
        "informs": "It can inform where sequencing capacity is thin relative to the burden already being reported.",
        "cautions": ["Case reporting completeness differs between places, so a high share can also mean cases were under-reported.",
                     "The two counts come from different systems and may cover different dates; this is coverage, not a linked record.",
                     "Needs a case-count file with a place column; without one the panel says so rather than guessing."],
        "reading": r_cases_place,
    },
    "seasonal_pattern": {
        "what": "A fit of counts per month carrying a trend and one annual wave, tested against the same fit without the wave.",
        "why": "A curve that rises in some months and falls in others looks seasonal, and so does a single outbreak that happened to start in November. One year of data cannot separate them.",
        "how": ["Seasonality is a claim that a pattern repeats, so it is not assessed on less than two years of months; below that the panel says why rather than fitting.",
                "The wave is a cosine and a sine of the month, which together make a wave of any phase, on top of a linear trend.",
                "The test is a likelihood ratio against the same model without the wave, so it asks whether the wave earns its place over a plain trend."],
        "significance": ["The peak-to-trough ratio says how much of a season it is, not only that there is one.",
                         "A rising series with no wave is not seasonal, and the fit separates the two rather than calling every growing series seasonal."],
        "informs": "It can inform when to expect the next rise, alongside what is already known about the pathogen and the place.",
        "cautions": ["Where the counts are sequenced genomes they are counts of sequencing: a quieter laboratory month becomes a trough the fit cannot tell from the pathogen.",
                     "A peak month estimated from the years in hand says where the peaks were, not where the next one will be; this is not a forecast.",
                     "Two years is the floor rather than a comfortable amount: a wave fitted to two repeats is a wave fitted to two repeats."],
    },
    "forecast_skill": {
        "what": "The share fit, walked forward one quarter at a time, scored against what happened and against two baselines that cost nothing.",
        "why": "A slope whose interval clears zero says the share moved. It says nothing about whether the next quarter can be called, and those are different claims.",
        "how": ["For each quarter in turn, the fit is given everything before it and asked for that quarter's share; the answer is scored against what happened.",
                "Two baselines are scored on exactly the same quarters: carrying the last quarter forward, and the average so far.",
                "Both scoring rules used are proper, meaning a forecaster minimises them by reporting what it believes rather than by hedging."],
        "significance": ["Skill is one minus the fit's score over a baseline's: positive is better than that baseline, zero is no better, negative is worse.",
                         "A model that cannot beat carrying the last quarter forward has no claim on the next quarter, and that is printed rather than left out."],
        "informs": "It can inform how much weight to put on the share trend above before using it to plan.",
        "cautions": ["The scores rest on the handful of quarters this run holds; scoring well here does not mean the next quarter will be called.",
                     "The quantity forecast is a share of what was sequenced, so a well-calibrated forecast of it is a forecast of sequencing, not of an epidemic.",
                     "Quarters with fewer genomes than the small-cell limit are left out."],
    },
    "forecast_scores": {
        "what": "Each monthly projection method walked forward one month at a time over this run's own history, scored on how close it came and on whether its stated ranges held the truth.",
        "why": "A projection with a range is only useful if the range means what it says. A method that is close on average but whose 90% range holds the truth half the time is overconfident, and the point value alone hides that.",
        "how": ["For each month in turn, a method is given only the months before it and asked for a median and 50% and 90% ranges.",
                "The ranges come from that method's own earlier misses at the same distance ahead, using only misses already resolved at that point, so nothing is looked up from the future.",
                "The weighted interval score adds the distance of the median from the truth to the width of each range and a penalty for each miss; lower is better.",
                "Coverage is the share of months the range held the truth."],
        "significance": ["A relative score below 1 beats carrying the last month forward; above 1 does not.",
                         "Coverage near 0.5 for the 50% range and near 0.9 for the 90% range means the ranges are honest; far below means overconfident, far above means too wide to be useful."],
        "informs": "It can inform whether any monthly projection of sequencing volume is worth showing, and how wide its range must be.",
        "cautions": ["This is a backtest on past months, not a promise about the next one.",
                     "The series is a count of what was sequenced, so a well-scored projection is a projection of sequencing effort, not of the epidemic.",
                     "A series shorter than twelve months is not scored, and a handful of backtests leaves the scores themselves uncertain."],
    },
    "pipeline_comparison": {
        "what": "GenoSuv's consensus sequences, variant calls, lineage calls and run time set beside those of a reference pipeline run on the same samples, one row per measure, with each disagreement listed.",
        "why": "Two pipelines given the same reads rarely agree everywhere. Seeing where they differ shows which calls depend on the pipeline chosen.",
        "how": ["Consensus sequences of the same name and length are compared position by position; positions where either side has N or an ambiguity code are counted separately from base-against-base differences.",
                "Variant calls are matched on chromosome, position, reference and alternate allele; each call present on one side only is listed.",
                "Lineage calls are matched by sample and label, and every pair that differs is listed.",
                "Run times are those the user gave for each side."],
        "significance": ["High identity, a large shared share of variants and matching lineages mean the two pipelines reached similar answers on these samples.",
                         "Disagreements are the useful part: each one is a position, variant or sample to check against the reads."],
        "informs": "It can inform whether the two pipelines can be used interchangeably on this kind of sample, and which calls need checking by hand.",
        "cautions": ["Neither pipeline is the truth, so agreement is concordance, not accuracy.",
                     "Sequences of different length are not compared, because no alignment is done.",
                     "Run times depend on hardware, thread counts and what each step includes, so they are not a like-for-like speed test."],
    },
    "reassortment_strength": {
        "what": "How far apart two segments' trees are, against how far apart one segment's own two halves are.",
        "why": "A distance between two segments' trees is not a finding on its own: two trees built from two halves of the same segment also disagree, because each half holds half the evidence and the rest is resolved by guessing.",
        "how": ["The baseline is the distance between trees built from two random halves of one segment's columns, which is one shared history and sampling noise alone.",
                "The measured distance is built the same way - a half of one segment against a half of the other - so both rest on the same amount of evidence.",
                "The p-value is how often one history produced a distance as large as the one the two segments produced."],
        "significance": ["Read the measured distance against the baseline shown beside it, never against zero.",
                         "Comparing a full-alignment distance against a half-alignment baseline would make every pair look concordant; that is the trap this design exists to avoid."],
        "informs": "It can inform which segment pairs deserve a look at the reads, and the per-genome screen says which genomes sit behind the disagreement.",
        "cautions": ["An assembly chimera, a mixed sample, a contaminated well or a mapping error produce the same signal as reassortment.",
                     "It measures disagreement; it is not a count of events and cannot say which segment moved or when.",
                     "Where more genomes are available than the trees can be rebuilt on, a fixed-seed subsample is taken and the panel says so."],
    },
    "recurrent_sites": {
        "what": "For each position, the fewest changes along the tree's branches that explain the genomes, against the fewest any tree would need.",
        "why": "Two genomes carrying the same change either inherited it from one ancestor or acquired it separately. The alignment cannot tell those apart; the tree can, because inheritance leaves the carriers together on one branch and recurrence scatters them.",
        "how": ["Fitch parsimony reconstructs the ancestral states at every internal node and counts the changes needed along the branches.",
                "The minimum for a position is one fewer than the number of bases present, so a position costing exactly its minimum arose once per base and was inherited.",
                "Each position is also compared against itself shuffled across the tips many times, which says what a position of that composition costs when it carries no phylogenetic information at all."],
        "significance": ["The consistency index is the minimum over the changes needed; the retention index is how far down from the worst case the tree brought the position.",
                         "A position above its minimum but inside its shuffled null is not telling the tree anything, and is reported that way rather than as convergence."],
        "informs": "It can inform which changes deserve a look at the reads, and which are simply inherited.",
        "cautions": ["A recurrent position is as often a mapping or alignment artefact as a biological convergence; this names the pattern, not the cause.",
                     "The counts are minima: parsimony cannot see a change that was reversed on the same branch.",
                     "They are counted along the branches of one tree, and a different topology gives a different count.",
                     "Positions whose minority base is carried by fewer than the small-cell limit are not shown."],
    },
    "placement": {
        "what": "Sequences added to a tree that already existed, each attached where it adds the fewest substitutions, counted by how firmly it sits and how far it is from the tree.",
        "why": "Rebuilding a whole tree for every new batch is slow, so new sequences are often added to the old one. Knowing how many were placed with one best position, and how many tied, shows how much to lean on those placements.",
        "how": ["Each state of the existing tree's edges is worked out by parsimony, and a new sequence is attached where it needs the fewest extra substitutions; unknown bases and ambiguity codes are never counted as differences.",
                "Several positions can add the same number of substitutions; that is a tie, and the table says how many sequences tied rather than choosing silently.",
                "Sequences are added one at a time and each joins the tree before the next, so the order used is part of the result."],
        "significance": ["A sequence with one best position and a short distance from the tree sits where the data point most clearly; a tie or a long distance means the position is less certain."],
        "informs": "It can inform whether new sequences can be read against the old tree for now, and when a full rebuild is due.",
        "cautions": ["The tree's shape is fixed, so a new sequence never changes the relationships among the old ones; a full rebuild can differ.",
                     "This is parsimony, not a likelihood estimate, and the attachment point on an edge is its midpoint rather than an estimate.",
                     "The share of tips placed before a rebuild is advised is a default rule of thumb, not a validated cutoff.",
                     "Groups holding fewer sequences than the small-cell limit are pooled, and no sequence names are shown."],
    },
    "tree_support": {
        "what": "How much of the evidence stands behind each grouping the tree draws, as a share of a sample of trees holding it.",
        "why": "Every result read off a phylogeny is read off one estimate of the tree, and the places it is least certain are the shallow branches that clusters and transmission claims are built on.",
        "how": ["Each internal branch divides the genomes into two sides, and that division is the claim being supported.",
                "Where the tree step wrote branch support values, those are read rather than recomputed, since they came from the full substitution model.",
                "Where it wrote none, a sample of trees is rebuilt by resampling the alignment's columns, which is a screen for fragility rather than a re-estimate of the phylogeny; the panel says which of the two it used."],
        "significance": ["Seventy per cent is the conventional reading line and is stated rather than hidden inside a comparison.",
                         "A grouping below it is the tree's drawing rather than the data's, so anything read off it carries that fragility."],
        "informs": "It can inform how much weight to put on a cluster, a date or a route before acting on it.",
        "cautions": ["Support says how stable a grouping is under resampling, not whether it is right: every tree in the sample was built the same way, and a shared mistake is invisible to all of them.",
                     "Bootstrap replicates and a posterior sample are different quantities and should not be read as if they were the same number.",
                     "Groupings holding fewer genomes than the small-cell limit are not shown."],
    },
    "case_clusters": {
        "what": "The set of places and consecutive months holding more reported cases than the row and column totals imply, with a p-value from a permutation null.",
        "why": "A map always has a darkest area and a calendar always has a worst month, so the question is never whether a hotspot exists but whether this one is more than the map being uneven.",
        "how": ["Every circle of states by every run of consecutive months is scored against what the place totals and the month totals imply, which is Kulldorff's space-time permutation statistic.",
                "The months are then reshuffled across cases many times and the best window of each shuffle is kept, so the observed best window is judged against the best window chance produces.",
                "Only the top window carries a p-value; the windows below it are shown as the next most unusual, and windows overlapping one already reported are skipped."],
        "significance": ["A p-value here is about the whole scan, not about one window, which is why a plain test on the darkest area would call almost every map significant.",
                         "Windows holding fewer cases than the small-cell limit are not shown."],
        "informs": "It can inform where to look first, alongside what the field already knows about reporting and testing in those places.",
        "cautions": ["A window is not an outbreak: a place that started reporting, or a testing campaign, produces the same signal.",
                     "Reported cases are not infections, and the case file is not the sequenced set.",
                     "Places that match no state boundary are named in the note and left out rather than counted as zero."],
    },
    "place_structure": {
        "what": "Moran's I over reported cases by state against a permutation null, with each state's count also shown pulled toward its neighbours.",
        "why": "Quoting an autocorrelation statistic without a null is quoting a number, and a map of small counts shouts loudest where it knows least.",
        "how": ["Neighbours are states sharing a boundary in the bundled administrative layer.",
                "Moran's I is computed over the state counts, then recomputed on many random reassignments of those counts to give the p-value.",
                "The adjusted column is an empirical-Bayes estimate: each state keeps its own count in proportion to how much that count carries, and is otherwise described by its neighbourhood."],
        "significance": ["Read I against its expected value under no structure, not against zero.",
                         "A state whose weight on its own count is near zero is being described by its neighbours; that is the estimator working, not a fault."],
        "informs": "It can inform whether places should be read together or one at a time when deciding where to look.",
        "cautions": ["No population denominator is held, so these are counts: a large state reports more because more people live there.",
                     "Neighbouring states can look alike because they share a reporting system rather than because disease is shared.",
                     "States below the small-cell limit are not shown."],
    },
    "migration": {
        "what": "The expected number of place changes along the tree between each pair of states.",
        "why": "To describe which places are linked on the tree, as a lead for movement between places.",
        "how": ["A discrete-trait reconstruction over the S tree (from the phylogeography step) gives expected place changes between each pair of states; states below the small-cell limit are left out."],
        "significance": ["Read relative sizes between pairs; there is no absolute threshold, and the diagonal is omitted."],
        "informs": "It can inform where to look for links between places, together with epidemiological information.",
        "cautions": ["It describes the sampled sequences; an over-sampled state is favoured as a source.", "It is not the route or direction of spread."],
    },
    "mantel": {
        "what": "Whether genetically close genomes tend to come from the same place.",
        "why": "To test whether place carries genetic structure, which supports local circulation.",
        "how": ["Genetic distance between genomes is compared with a same-place/different-place indicator by a Mantel test; the mean distances within and between states are shown."],
        "significance": ["A positive r with a small one-sided p-value means genomes from the same state are closer than chance would give; the size of r shows how strong the pattern is."],
        "informs": "It can inform whether place is worth including in further phylogeographic work.",
        "cautions": ["Association, not a process.", "Clusters of near-identical genomes and sampling that follows cases can create or hide the pattern."],
        "reading": r_mantel,
    },
    "mod_beast": {
        "what": "Results of the optional BEAST skygrid step, as the step wrote them.",
        "why": "To show a Bayesian dated tree and population-size history next to the other analyses.",
        "how": ["Shows the step's summary, status and trajectory tables; read the status first: the step refuses without enough dated samples and flags chains that have not converged."],
        "significance": ["A chain flagged as not converged must not be interpreted; read the effective sample sizes in the summary."],
        "informs": "It can inform timing and population-history questions when the chain has converged.",
        "cautions": ["Default chain lengths are a starting point.", "Population size here is not the number of cases."],
        "reading": r_module,
    },
    "mod_transmission": {
        "what": "Results of the optional transmission-tree step, as the step wrote them.",
        "why": "To show hypotheses about who could have infected whom, next to the other analyses.",
        "how": ["Shows the step's summary and link tables and its caveat file; nothing is recomputed here."],
        "significance": ["Links have support values; the generation-time settings are placeholders unless you set them."],
        "informs": "It can inform where to look in contact-tracing data; it is a hypothesis, not a finding.",
        "cautions": ["Lassa is mostly rodent-to-human spillover; these methods assume person-to-person chains.", "Sample labels are anonymous in this page."],
        "reading": r_module,
    },
    "mod_epimodels": {
        "what": "Results of the optional case-count models (Rt, nowcast, unusual-week signals, scenario), as the step wrote them.",
        "why": "To show transmission and reporting-delay estimates next to the genomic results.",
        "how": ["Shows the step's tables and caveats; nothing is recomputed here."],
        "significance": ["From the sample table these describe sequenced samples only; use a case-count file for incidence."],
        "informs": "It can inform discussions of transmission trends.",
        "cautions": ["The scenario part is not a prediction.", "The serial interval defaults are placeholders unless you set them.", "The Rt status line comes from the validation record: a model checked on simulated epidemics is still not checked on real data, and a wrong serial interval makes the intervals miss."],
        "reading": r_module,
    },
    "metadata_completeness": {
        "what": "The share of records with each metadata field filled in.",
        "why": "Many analyses depend on fields such as place, date and age; gaps limit what can be said.",
        "how": ["For each field of the sample table, blank, NA and unknown values count as missing; the filled share and the number of records are shown; fields below 80% are flagged."],
        "significance": ["The 80% flag is an operational threshold, not a standard."],
        "informs": "It can inform data-collection follow-up with the field or laboratory teams.",
        "cautions": ["A field can be complete but wrong.", "Missingness may not be random."],
        "reading": r_meta,
    },
    "quality_tiers": {
        "what": "How many genomes fall in each completeness tier, per segment.",
        "why": "To summarise sequence quality in four levels that map to what each genome can support.",
        "how": ["Tier 1 is at least the pathogen profile's pass fraction of the segment called, tier 2 at least its partial fraction, tier 3 some sequence, tier 4 none."],
        "significance": ["Tier cut-offs come from the pathogen profile and are operational defaults, not validated limits."],
        "informs": "It can inform which genomes to include in trees and analyses.",
        "cautions": [SEG_NOTE, "Tier 1 supports confident placement on a tree; tier 4 does not."],
        "reading": r_tiers,
    },
    "cross_tool": {
        "what": "Agreement between Nextclade's clade and the k-mer screen's call, genome by genome.",
        "why": "Two independent methods agreeing makes a call more reliable; disagreement flags genomes for review.",
        "how": ["Each genome is counted in the cell for Nextclade's clade (rows) and the screen's call (columns)."],
        "significance": ["Diagonal cells are agreement; off-diagonal cells need review."],
        "informs": "It can inform which genomes to review and whether the lineage naming of the two tools needs mapping.",
        "cautions": ["The tools use different naming, so a mismatch can be a naming difference.", "Needs Nextclade to have been run."],
    },
    "nextclade_rules": {
        "what": "How many genomes Nextclade graded good, mediocre or bad on each of its quality rules.",
        "why": "An overall grade hides which rule failed; the per-rule counts show whether the problem is missing data, mixed sites, private mutations, clustered SNPs, frame shifts or stop codons.",
        "how": ["Each row is one rule Nextclade reported; each column is a grade. Counts are genomes, from the Nextclade table of this run."],
        "settings": ["nextclade_auto"],
        "significance": ["Grades come from Nextclade's own dataset thresholds, not from GenoSuv."],
        "informs": "It can inform whether a failing genome needs a closer look at its reads (mixed sites), its coverage (missing data) or its assembly (frame shifts, stop codons).",
        "cautions": ["Only the rules present in this run's Nextclade output are shown.", "A flag is a reason to look, not a verdict on the sample.", "Small cells are masked, and a neighbouring cell may be masked with them."],
    },
    "qc_fail": {
        "what": "Why genomes did not reach the completeness cut-off, counted by first limiting reason.",
        "why": "To find the main cause of failed genomes so the laboratory can fix the step that matters.",
        "how": ["Each genome below the pass fraction on any segment is counted once under its first limiting reason: fewer than 1,000 reads, almost no reads mapped, mean depth below the depth limit, few reads mapped, or sequence mapped but incomplete."],
        "settings": ["min_depth"],
        "significance": ["The read and mapping limits are operational defaults, not validated cut-offs; the most common reason is where to look first."],
        "informs": "It can inform whether the problem is upstream (low viral load, few reads) or in capture and mapping.",
        "cautions": ["Each genome has one reason although several may apply.", "Reasons are read from read counts and depth in the sample table."],
    },
}
