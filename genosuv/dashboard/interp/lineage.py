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
            out.append(f"{f}: mean completeness ranges from {lo.get('Mean %')}% ({lo.get('Group')}, n = {G.n_fmt(_n(lo.get('n')))}) to {hi.get('Mean %')}% ({hi.get('Group')}, n = {G.n_fmt(_n(hi.get('n')))}); standard errors {lo.get('SE %')} and {hi.get('SE %')}.")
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


# ---------------------------------------------------------------- entries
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
        "what": "A tile for each state, grouped by geopolitical zone, coloured by the most common category and labelled with its genome count.",
        "why": "To give a quick geographic picture of where the sequenced genomes come from without implying a boundary or a route.",
        "how": ["One tile per state; the colour is the most common lineage or group in that state, or 'mixed' when no single category leads.", "Tiles with fewer genomes than the small-cell limit (or pooled with one that is) are grey and show no count.",
                "Tile positions are a layout by zone, not geography."],
        "settings": ["geo_level"],
        "significance": ["The colour is the leading category, not a measure of how dominant it is; open the table for the counts."],
        "informs": "It can inform where the sample is thin; it does not show incidence.",
        "cautions": ["Grey tiles are withheld by the small-cell rule, not empty.", "A place that sequences more looks more important on this map."],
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
    "gpc_sites": {
        "what": "The share of genomes carrying a substitution at the most variable positions of the gene of interest, by group.",
        "why": "To see which positions of the protein vary and whether groups differ at them.",
        "how": ["The gene of interest is extracted from every genome and compared with the reference protein; the most variable positions are shown by group, in the reference's numbering."],
        "significance": ["Frequencies near 1 mean almost every genome in the group differs from the reference at that position; groups with few genomes are left out."],
        "informs": "It can inform which positions deserve a look in the context of known functional sites, for example by structural or immunological colleagues.",
        "cautions": ["Numbering follows the reference protein, not the literature.", "A substitution is a difference from one reference, not necessarily a change that matters."],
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
        "what": "For each genome, the share of each segment that was called at sufficient depth.",
        "why": "To find genomes that are incomplete and so less reliable for lineage calls and trees.",
        "how": ["Completeness is the share of the expected segment length called at the depth limit; genomes are sorted with the least complete first and labelled anonymously."],
        "settings": ["min_depth"],
        "significance": ["Completeness is read against the pathogen profile's pass and partial fractions; those, and the depth limit, are operational defaults, not validated cut-offs."],
        "informs": "It can inform which samples to re-sequence or exclude from trees, and whether the laboratory step needs attention; laboratory managers usually act on this.",
        "cautions": [SEG_NOTE, "A low value can come from few reads, low viral load or a failed library, not only from the sequencing run.", "Rows are anonymous labels; the key is kept in the laboratory."],
        "reading": r_completeness,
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
        "what": "Mean segment completeness by batch, Ct band and other sample characteristics.",
        "why": "To find which laboratory or sample factors go with better genomes, for improving the protocol.",
        "how": ["Mean completeness (with one standard error) is computed for each group of a factor from the sample table; groups below the small-cell limit are pooled."],
        "significance": ["Compare means with their standard errors and group sizes; overlapping ranges mean the groups are not clearly different."],
        "informs": "It can inform laboratory optimisation, for example which batches or Ct ranges need attention.",
        "cautions": ["Groups are not adjusted for each other: Ct and batch overlap.", "Association is not cause."],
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
        "cautions": ["The scenario part is not a prediction.", "The serial interval defaults are placeholders unless you set them."],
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
