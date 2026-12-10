"""Interpretation entries for the phylodynamics pack (workstream D: dating, places on the tree, directionality, population history, clusters, spillover patterns).

Format: see genosuv/dashboard/interp/__init__.py. The 'how' texts follow genosuv/dashboard/phylodynamics.py; setting values are shown live by the card.
Everything on this page is hypothesis-generating: no sentence here claims a route, a direction of spread or a case-to-case link.
"""
from __future__ import annotations

import re

from . import generic as G


def _rows(p):
    t = p.get("table") or {}
    cols = t.get("columns") or []
    return [dict(zip(cols, r)) for r in t.get("rows") or []]


def _n(x):
    return G.num(x)


def _note_stats(p, limit=1):
    sents = re.split(r"(?<=[.!?])\s+", str(p.get("note") or ""))
    return [s.strip() for s in sents if re.search(r"\d", s)][:limit]


def _with_note(fn=None):
    def reading(p, ctx):
        out = fn(p, ctx) if fn else G.analyse(p.get("table") or {})["sentences"]
        return (list(out) + _note_stats(p))[:4]
    return reading


def r_gate(p, ctx):
    out = []
    for r in _rows(p):
        out.append(f"Segment {r.get('Segment')}: clock-signal verdict {r.get('Clock-signal verdict')} over n = {G.n_fmt(_n(r.get('Tips')))} tips (randomisation p = {r.get('Randomisation p')}, R2 = {r.get('R2')}, date span {r.get('Date span (yr)')} years).")
    return out


def r_tmrca(p, ctx):
    rows = _rows(p)
    cols = (p.get("table") or {}).get("columns") or []
    if not rows:
        return []
    dc = next((c for c in cols if c.lower().startswith("years before")), None)
    ys = [(r.get("Item"), _n(r.get(dc))) for r in rows if dc and _n(r.get(dc)) is not None]
    out = [f"{len(rows)} common-ancestor date{'s' if len(rows) != 1 else ''} with intervals are shown."]
    if ys:
        top = max(ys, key=lambda t: t[1])
        out.append(f"The deepest is {top[0]}, {G.v_fmt(top[1])} years before the most recent sample.")
    return out


def r_timeline(p, ctx):
    rows = _rows(p)
    places = sorted({r.get("Place") for r in rows if r.get("Place")})
    return [f"{len(rows)} cluster{'s' if len(rows) != 1 else ''} are placed in {len(places)} place{'s' if len(places) != 1 else ''} with an inferred common-ancestor date."] if rows else []


def r_clades(p, ctx):
    rows = _rows(p)
    g = sum(_n(r.get("Genomes")) or 0 for r in rows)
    return [f"{len(rows)} cluster{'s' if len(rows) != 1 else ''} of at least the small-cell limit, {G.n_fmt(g)} genomes in total; the largest has {G.n_fmt(max((_n(r.get('Genomes')) or 0 for r in rows), default=0))}."] if rows else []


def r_perm(p, ctx):
    rows = _rows(p)
    cols = (p.get("table") or {}).get("columns") or []
    out = []
    for r in rows:
        vals = {c: r.get(c) for c in cols}
        out.append(f"Segment {r.get('Segment')}: n = {G.n_fmt(_n(r.get('Genomes with a place')))} genomes with a place in {r.get('Places')} places; " + "; ".join(f"{c} {vals[c]}" for c in cols[3:6] if vals.get(c) not in (None, "")) + ".")
    return out


def r_mantel(p, ctx):
    return [f"Segment {r.get('Segment')}: Mantel r = {r.get('r')} (one-sided p = {r.get('p (one-sided)')}) over {G.n_fmt(_n(r.get('Genomes')))} genomes." for r in _rows(p)]


def r_matrix_diff(p, ctx):
    rows = _rows(p)
    cols = (p.get("table") or {}).get("columns") or []
    same, diff = [], []
    for r in rows:
        lab = r.get(cols[0])
        for c in cols[1:]:
            v = _n(r.get(c))
            if v is None:
                continue
            (same if lab == c else diff).append(v)
    if same and diff:
        return [f"Mean distance within a place is about {G.v_fmt(sum(same) / len(same))}, between places about {G.v_fmt(sum(diff) / len(diff))} (averages of the cells shown, over {len(same)} places)."]
    return G.analyse(p.get("table") or {})["sentences"]


def r_ancestral(p, ctx):
    rows = _rows(p)
    cols = (p.get("table") or {}).get("columns") or []
    out = [f"{len(rows)} node{'s' if len(rows) != 1 else ''} with a most probable place."]
    pc = next((c for c in cols if c.lower().startswith("posterior")), None)
    if pc:
        hi = [r for r in rows if (_n(r.get(pc)) or 0) >= 0.8]
        out.append(f"{len(hi)} of {len(rows)} have a posterior of at least 0.8 for their most probable place (an operational reading, not a standard).")
    return out


def r_routes(p, ctx):
    rows = _rows(p)
    cols = (p.get("table") or {}).get("columns") or []
    sup = [r for r in rows if str(r.get(cols[-1], "")).lower() in ("yes", "true")] if cols else []
    out = [f"{len(rows)} place-to-place rate{'s' if len(rows) != 1 else ''} listed; {len(sup)} meet the support rule (Bayes factor and inclusion probability limits set in the BEAST step)."]
    return out


def r_skygrid(p, ctx):
    rows = _rows(p)
    segs = sorted({r.get("Segment") for r in rows if r.get("Segment")})
    return [f"{len(rows)} epochs over {len(segs)} segment{'s' if len(segs) != 1 else ''}; each point is the posterior median of effective population size times generation time with its 95% interval."] if rows else []


def r_ne(p, ctx):
    return [f"Segment {r.get('Segment')}: first epoch median {r.get('Median')} ({r.get('95% HPD')}), last epoch {list(r.values())[5] if len(r) > 5 else ''}." for r in _rows(p)][:2]


def r_season(p, ctx):
    return [f"Segment {r.get('Segment')}: mean skygrid median {r.get('Mean Ne in season')} in {r.get('Epochs in season')} in-season epochs against {r.get('Mean Ne outside')} in {r.get('Epochs outside')} other epochs." for r in _rows(p)]


def r_cluster_struct(p, ctx):
    rows = _rows(p)
    cols = (p.get("table") or {}).get("columns") or []
    g = sum(_n(r.get("Genomes")) or 0 for r in rows)
    mono = next((c for c in cols if "monophyl" in c.lower()), None)
    out = [f"{len(rows)} cluster{'s' if len(rows) != 1 else ''} covering {G.n_fmt(g)} genomes."]
    if mono:
        yes = [r for r in rows if str(r.get(mono, "")).lower().startswith(("yes", "1", "0.9", "1.0"))]
        out.append(f"{len(yes)} of {len(rows)} are one clade on the tree used (a single tree has no uncertainty).")
    return out


def r_years(p, ctx):
    rows = _rows(p)
    return [f"{G.n_fmt(sum(_n(r.get('Genomes')) or 0 for r in rows))} genomes across the {len(rows)} years compared."] if rows else []


def r_grades(p, ctx):
    rows = _rows(p)
    cnt: dict = {}
    for r in rows:
        cnt[r.get("Pattern", "")] = cnt.get(r.get("Pattern", ""), 0) + 1
    return [f"{len(rows)} cluster{'s' if len(rows) != 1 else ''} graded: " + "; ".join(f"{k or 'no pattern'} {v}" for k, v in sorted(cnt.items(), key=lambda t: -t[1])) + "."] if rows else []


def r_pairs(p, ctx):
    rows = _rows(p)
    cols = (p.get("table") or {}).get("columns") or []
    tot = sum(_n(r.get(cols[1])) or 0 for r in rows) if len(cols) > 1 else 0
    return [f"{G.n_fmt(tot)} genetically close pairs are binned by the days between their dates (bins with few pairs are hidden)."] if rows else []


def r_module(p, ctx):
    rows = _rows(p)
    return [f"{len(rows)} result item{'s' if len(rows) != 1 else ''} shown, as the step wrote them: " + ", ".join(str(next(iter(r.values()))) for r in rows[:4]) + "."] if rows else ["The step wrote no result tables; see its notes."]


def r_missing(p, ctx):
    rows = _rows(p)
    return [f"{len(rows)} items of input are summarised (the Value column holds the live numbers)."] if rows else []


PACK = {
    "why": "Time and place analyses ask when lineages arrived, whether places carry genetic structure and whether patterns look like local chains or repeated introductions; every answer here is a hypothesis.",
    "informs": "It can inform which hypotheses to pursue with epidemiological and contact data; it cannot establish routes, directions of spread or case-to-case links.",
    "cautions": ["Everything describes the sequenced samples, which over-represent places and times that sequence more.", "Dates are only as good as the temporal signal; read them next to the dating gate.",
                 "Lassa cases often share a rodent source, so genetic closeness is not evidence of person-to-person transmission."],
}

# The research question each panel answers; the panel shows it under its title and the card opens with it.
QUESTIONS = {
    "framing": "What can a phylogeographic analysis of this run honestly address?",
    "tree": "How do these genomes relate, and where did each come from?",
    "sampling": "How evenly were the places and years sampled?",
    "onset": "How many genomes have an onset date to work from?",
    "dating_gate": "Is a dated analysis justified by these sequences at all?",
    "tmrca": "When did the sampled genomes last share an ancestor?",
    "timeline": "When does each place first appear in the tree?",
    "clades": "What does each cluster look like?",
    "perm": "Do the places structure the tree more than chance would?",
    "mantel": "Does genetic distance track geographic distance?",
    "within_between": "Are genomes from the same place genetically closer?",
    "ancestral": "Which place does the reconstruction put at the root and at each cluster?",
    "pg_introductions": "How many separate arrivals does each place need to explain the tree?",
    "pg_route_stability": "Do the movements between places survive even sampling?",
    "pg_cluster_cards": "What evidence does this run hold for each group of close genomes?",
    "pg_cluster_trend": "Is a cluster taking a larger share of what is sequenced, or did the sequencing just stop?",
    "pg_dispersal": "How far do lineages travel along the tree, and is that less than the places alone would give?",
    "pg_sampling_bias": "Is sequencing spread across places in proportion to reported cases?",
    "pg_onset_sensitivity": "Would the dated results on this page be different if they used onset dates instead of collection dates?",
    "routes": "Which movements between places does the model support?",
    "jumps": "How many changes of place does the model expect between each pair?",
    "transitions": "How do the expected transitions distribute?",
    "external": "What does the comparison with external context genomes show?",
    "skygrid": "How has effective population size changed over time?",
    "ne_summary": "What is the overall direction of the population-size estimate?",
    "season": "Do the sampled cases follow a season?",
    "cluster_struct": "Does each cluster form one clade, or several?",
    "years": "How do two calendar years compare in place and clustering?",
    "evidence": "What evidence pattern does each cluster and place show?",
    "pairs": "How much time separates genetically close pairs?",
    "transmission": "What would a transmission-tree module be able to say here?",
    "epi_models": "What do the epidemic models estimate from the case counts?",
    "beast_card": "Did the BEAST analysis run, and can its output be interpreted?",
    "missing": "Which inputs are missing from this analysis?",
    "cancannot": "What can this phylodynamic analysis not establish?",
}


ENTRIES = {
    "framing": {
        "what": "What this page is for and what it is not.",
        "why": "To set the reading frame before any date or route is shown.",
        "how": ["A summary of the run's inputs (genomes, dated genomes, places, clusters) and the framing statement; no analysis is computed."],
        "significance": ["Not applicable: this panel states scope."],
        "informs": "It can inform how results from the page are described.",
        "cautions": ["The page is exploratory and not validated on real data unless a validation record says so."],
        "reading": _with_note(None),
    },
    "tree": {
        "what": "The tree of the study genomes with places and clusters; dated on a calendar axis when TreeTime ran.",
        "why": "To see how places and clusters sit on the tree and, where dating is justified, when branches arose.",
        "how": ["If a TreeTime dated tree exists it is drawn on a calendar axis with tips rounded to the month; otherwise the ML tree is drawn in substitutions per site and nothing on it is a date.", "Tips are coloured by place; references are grey; clusters come from the SNP-distance step."],
        "settings": ["geo_level"],
        "significance": ["Read dated nodes only where the dating gate supports a clock signal."],
        "informs": "It can inform which clusters and places to examine, together with epidemiological information.",
        "cautions": ["Node dates are model outputs; without a clock signal they are the model's prior.", "Tips are anonymous and dates are rounded to the month."],
        "reading": _with_note(None),
    },
    "sampling": {
        "what": "How many genomes there are per place and collection year.",
        "why": "Uneven sampling affects every rate, population-size and place-based inference, so it must be seen first.",
        "how": ["Genomes are counted by place and collection year from the sample table; places with fewer dated genomes than the small-cell limit are pooled and no totals are shown."],
        "settings": ["geo_level"],
        "significance": ["Cells that are empty or hidden mean thin sampling there; there is no threshold."],
        "informs": "It can inform where sampling is too thin to support place-based inference.",
        "cautions": ["Hidden cells are not zero.", "Counts describe sequencing, not incidence."],
    },
    "onset": {
        "what": "The share of genomes with a recorded onset date, overall and by place.",
        "why": "Onset dates are needed to estimate timing between cases; sparse dates limit those estimates.",
        "how": ["For each place the share of sample-table rows with an onset date is computed; places below the small-cell limit are pooled."],
        "significance": ["A low share means timing analyses rest on collection dates, which lag onset."],
        "informs": "It can inform data-collection follow-up with clinicians.",
        "cautions": ["Collection dates follow onset by an unknown delay.", "Small places are pooled."],
        "reading": _with_note(None),
    },
    "dating_gate": {
        "what": "Whether a dated analysis is justified, per segment: the clock-signal test, TreeTime's check and BEAST's convergence.",
        "why": "Every date on this page is only as reliable as the temporal signal; this panel is the gate.",
        "how": ["The root-to-tip clock-signal test regresses distance from the root on collection date with a randomisation p-value; TreeTime's estimate and the BEAST convergence summary are shown beside it when they ran."],
        "significance": ["If the verdict is weak or no signal, dates reflect the model's prior, not the data."],
        "informs": "It can inform whether to rely on dated results at all.",
        "cautions": ["Tips share ancestry, so only the randomisation p-value is valid.", "Short sampling windows give little power."],
        "reading": r_gate,
    },
    "tmrca": {
        "what": "The date of the most recent common ancestor of each cluster (and of the whole tree where estimated), with intervals.",
        "why": "To describe how long ago a cluster's genomes shared an ancestor, read against the depth thresholds this run uses: above the deep threshold the lineage has been present for years, below the shallow one it arrived in the recent window, and the thresholds are named beside every class.",
        "how": ["Dates come from the BEAST discrete-trait cluster table if it exists, otherwise from the BEAST skygrid summary, otherwise from the TreeTime dated tree; each is shown with its interval and the years before the most recent sample.", "Depth classes (deep and shallow) use the depth settings."],
        "settings": ["dashboard_depth_deep_years", "dashboard_depth_shallow_years"],
        "significance": ["The depth classes are operational choices: a deep date is not evidence of anything by itself, and an interval that is wide means the date is poorly determined."],
        "informs": "It can inform whether a cluster looks long established or recently arrived, once the dating gate supports it.",
        "cautions": ["Read each date next to the dating gate.", "Sources differ in method; do not compare dates across sources as if equal."],
        "reading": r_tmrca,
    },
    "timeline": {
        "what": "Where each cluster is concentrated and when its common ancestor lived.",
        "why": "To look at whether clusters appear one after another or together across places.",
        "how": ["A cluster is placed on a place's row only if that place holds at least half of it and at least the small-cell limit; its date and interval come from the tMRCA table."],
        "significance": ["Overlapping intervals mean the order of clusters is not resolved."],
        "informs": "It can inform hypotheses about the order of arrival, to be checked with other data.",
        "cautions": ["Clusters spread over several places are not placed.", "Dates carry the dating-gate caveat."],
        "reading": r_timeline,
    },
    "clades": {
        "what": "Each cluster with its size, main place, lineage, common-ancestor date and depth class.",
        "why": "A single table for review of the clusters behind the other panels.",
        "how": ["Lists clusters with at least the small-cell limit of genomes, from the SNP-distance step, with the dominant lineage and the tMRCA table's date and interval."],
        "settings": ["cluster_snps", "dashboard_depth_deep_years", "dashboard_depth_shallow_years"],
        "significance": ["Cluster size depends on the SNP limit; compare clusters only at the same limit."],
        "informs": "It can inform which clusters to follow up.",
        "cautions": ["Clusters are defined by a distance limit, an operational choice.", "The main place is shown only when it holds enough of the cluster."],
        "reading": r_clades,
    },
    "perm": {
        "what": "Whether sequences from the same place sit closer on the tree than chance, from a permutation test.",
        "why": "To test whether place carries phylogenetic structure; a model-comparison Bayes factor is not computed.",
        "how": ["The observed number of place changes on the tree is compared with the number when places are shuffled over the tips many times; the p-value is the share of shuffles that give as few changes."],
        "significance": ["A small p-value with fewer changes than expected means same-place sequences cluster; it does not say how much or by what mechanism."],
        "informs": "It can inform whether place-based analyses are worth pursuing.",
        "cautions": ["It describes the sample; over-sampled places can create structure.", "Not a model comparison."],
        "reading": r_perm,
    },
    "mantel": {
        "what": "Whether genetically close genomes come from the same place (isolation by distance).",
        "why": "To check for spatial structure with a second, distance-based method.",
        "how": ["A Mantel test compares genetic distance with a same-place/different-place indicator; the mean distances within and between states are shown."],
        "significance": ["A positive r with a small one-sided p-value means same-state genomes are closer than chance; the size of r shows how strong the pattern is."],
        "informs": "It can inform whether place should be included in further analyses.",
        "cautions": ["Association, not a process.", "Clusters of near-identical genomes can create the pattern."],
        "reading": r_mantel,
    },
    "within_between": {
        "what": "Mean genetic distance between genomes of the same place and of each pair of places.",
        "why": "A well-mixed population shows similar values everywhere; lower values on the diagonal point to local structure.",
        "how": ["From the S alignment, mean p-distance is computed within each place (outlined diagonal) and between each pair; places below the small-cell limit are left out and a fixed number of genomes is used for speed."],
        "settings": ["geo_level"],
        "significance": ["Compare the diagonal with the off-diagonal cells; there is no threshold."],
        "informs": "It can inform which places are genetically distinct.",
        "cautions": ["Means hide clusters.", "A subset of genomes is used when there are many."],
        "reading": r_matrix_diff,
    },
    "ancestral": {
        "what": "The posterior probability of each place at the root and at each cluster's common ancestor.",
        "why": "To describe where lineages are inferred to have been, conditional on the sampled places.",
        "how": ["From the BEAST discrete-trait analysis: the share of posterior trees in which each node was in each place; places below the small-cell limit are merged into 'Other'."],
        "significance": ["A probability above 0.8 supports a specific origin in this reading; diffuse probabilities are uncertainty, not a finding."],
        "informs": "It can inform hypotheses about origins, with epidemiological data.",
        "cautions": ["An over-sampled place is favoured as a source.", "Needs a converged chain."],
        "reading": r_ancestral,
    },
    "routes": {
        "what": "Place-to-place rates ranked by Bayes factor under BSSVS, with expected Markov jumps.",
        "why": "To describe which place pairs the data support linking on the tree.",
        "how": ["The BEAST discrete-trait analysis estimates a rate between each pair of places with variable selection; the Bayes factor compares the posterior and prior chance that the rate is non-zero; expected jumps are counted along the trees."],
        "settings": ["beast_dta_min_bf"],
        "significance": ["A Bayes factor at or above the setting, with an inclusion probability of at least 0.5, is called supported; this is support for a rate, not a route or a direction of spread."],
        "informs": "It can inform where to look for links between places.",
        "cautions": ["Over-sampled places are favoured as sources.", "Not interpretable if the chain did not converge.", "'n/a' means the Bayes factor could not be computed."],
        "reading": r_routes,
    },
    "jumps": {
        "what": "Expected number of place changes from each row place to each column place.",
        "why": "To show asymmetry in place changes along the trees.",
        "how": ["Markov jump counts from the BEAST discrete-trait analysis are averaged over posterior trees; outlined cells are the supported rates."],
        "significance": ["Asymmetry is a signal, not an established direction."],
        "informs": "It can inform hypotheses about movement between places.",
        "cautions": ["Shared roads, markets or animal movement could produce the same pattern.", "Needs a converged chain."],
    },
    "transitions": {
        "what": "Expected number of place changes between each pair of states on the tree, from a parsimony reconstruction.",
        "why": "A BEAST-free view of place changes that works when only the ML tree exists.",
        "how": ["The place-structure step reconstructs ancestral places on the S tree and counts expected changes between each pair of states; states below the small-cell limit are left out."],
        "significance": ["Compare pairs with each other; there is no threshold."],
        "informs": "It can inform which place pairs share lineages.",
        "cautions": ["Describes the sampled sequences; an over-sampled state is favoured as a source.", "Not the route or direction of spread."],
    },
    "external": {
        "what": "Whether supported routes follow plausible corridors such as roads or markets.",
        "why": "To relate inferred links to real movement routes.",
        "how": ["Not computed: GenoSuv has no data on movement corridors."],
        "significance": ["Not applicable."],
        "informs": "It could inform plausibility checks if corridor data are supplied by others.",
        "cautions": ["A plausible corridor would not show that a route exists."],
    },
    "beast_card": {
        "what": "The BEAST step's status per segment and its discrete-trait caveats.",
        "why": "To read the convergence and refusal messages before using any BEAST-based panel.",
        "how": ["Shows the status table and the caveat file as written by the BEAST step."],
        "significance": ["A not-converged status means dependent panels must not be interpreted."],
        "informs": "It can inform whether longer chains are needed.",
        "cautions": ["Chains must be run long enough to converge."],
        "reading": r_module,
    },
    "skygrid": {
        "what": "Effective population size times generation time over calendar time, with a 95% interval.",
        "why": "To describe how genetic diversity changed through time.",
        "how": ["From the BEAST skygrid: the posterior median and 95% highest posterior density interval for each epoch; shaded months mark the assumed season, and reported cases appear in a separate strip only if a case-count file was supplied."],
        "settings": ["dashboard_season_months"],
        "significance": ["A band that widens back in time is the data running out; do not read a trend from the line alone."],
        "informs": "It can inform when diversity was growing or shrinking, as a lead for epidemiological study.",
        "cautions": ["It is not the number of cases.", "Seasonal sampling effort confounds any comparison with cases.", "Not interpretable if the chain did not converge."],
        "reading": r_skygrid,
    },
    "ne_summary": {
        "what": "The first and last drawn skygrid epoch with their intervals.",
        "why": "To state plainly how the population-size estimate compares at the two ends, without a trend claim.",
        "how": ["Takes the first and last drawn epoch of the skygrid and shows each median and 95% interval and whether the intervals overlap."],
        "significance": ["Overlapping intervals mean the data do not separate the two ends."],
        "informs": "It can inform whether the population-size change deserves more analysis.",
        "cautions": ["No slope is claimed; skygrid smoothing links neighbouring epochs.", "Sampling effort changes over time."],
        "reading": r_ne,
    },
    "season": {
        "what": "The mean skygrid median in epochs inside the assumed season against the others.",
        "why": "To look descriptively for a seasonal pattern in population size.",
        "how": ["Skygrid epochs that fall in the assumed season months (a setting) are averaged and compared with the rest; shown only when epochs are narrow enough to resolve a season."],
        "settings": ["dashboard_season_months"],
        "significance": ["Descriptive only: no test is run."],
        "informs": "It can inform whether seasonal sampling needs to be considered.",
        "cautions": ["The season months are an assumption.", "Seasonal sampling effort confounds this."],
        "reading": r_season,
    },
    "pg_introductions": {
        "what": "For each place, the fewest separate arrivals of the virus that can explain the tree, beside the number of genomes sequenced there.",
        "why": "It separates the two stories behind a lot of genomes in one place: one arrival that spread locally, or the virus arriving there again and again.",
        "how": ["Places are placed on the tree by Fitch parsimony: the reconstruction that needs the fewest changes of place along branches.",
                "An arrival is a branch entering that place, plus the place the reconstruction puts at the start of the tree.",
                "Tips with no recorded place, and places with fewer than k genomes, take no part in the reconstruction."],
        "significance": ["Many genomes per arrival is consistent with local chains of infection; about one genome per arrival is consistent with repeated introduction from outside.",
                         "The count is a minimum that one topology allows, not a count of events: the true number can only be larger.",
                         "A place that sequenced more genomes is favoured both as a starting point and as a destination, so read this beside the sampling panel."],
        "informs": "It can inform where to ask whether local transmission is happening, and where repeated introduction is the better description.",
        "cautions": ["For Lassa fever most human infections come from rodents, so an arrival is not evidence of person-to-person spread.",
                     "A place that sequenced nothing cannot appear in the reconstruction at all.",
                     "One tree carries no uncertainty: a different topology can give a different count."],
    },
    "pg_route_stability": {
        "what": "How often each movement between places, and each starting place, survives when every place is cut back to the same number of genomes.",
        "why": "Uneven sequencing is the main reason a place looks like a source, so the honest question is whether a movement survives even sampling.",
        "how": ["Each repeat keeps at most the same number of genomes per place, chosen at random, and the reconstruction is run again.",
                "The share of repeats in which a movement appears is reported, beside whether it appears in the full tree at all."],
        "significance": ["A movement in nearly every repeat does not depend on one place being sequenced more.",
                         "A movement in few repeats is as much a sampling artefact as a finding, however large it looks in the full tree.",
                         "The same applies to the starting place: if it changes between repeats, the origin is not established by these data."],
        "informs": "It can inform which spatial statements are worth repeating outside this run, and which need more even sequencing first.",
        "cautions": ["Subsampling cannot repair a place that was never sequenced.",
                     "A movement is a change of place along a branch of one tree: it is not a transmission event and not a route between two people."],
    },
    "pg_sampling_bias": {
        "what": "For each place, the reported cases and the genomes sequenced, their shares, and a chi-square test of whether the genomes are spread across places the way the cases are.",
        "why": "Every place-based result on this page (routes, introductions, clusters) can only describe the places that were sequenced. If sequencing follows convenience rather than cases, those results describe the laboratory's catchment.",
        "how": ["Place names are compared case-blind with a trailing 'State' dropped, so the genomes and the case file meet.",
                "Expected genomes per place are the total genomes times the place's share of reported cases; the chi-square sums (observed - expected) squared over expected.",
                "A place with 1 to k-1 genomes is left out of the table and the test, and its cases with it, so the test cannot give a withheld count back."],
        "significance": ["A small p-value says the spread differs from the cases; a large one says only that no difference was found, which with few genomes is weak evidence."],
        "informs": "It can inform where to sequence more before reading place-based results, and which places those results do not describe.",
        "cautions": ["Reported cases are a biased count of infections, so matching them is not the same as being representative of infection.",
                     "Only places are compared: age, sex, severity and time are not.",
                     "With fewer than 5 expected genomes in a place the p-value is approximate."],
    },
    "pg_onset_sensitivity": {
        "what": "The same date-based summary computed from onset dates and from collection dates, side by side, with the delay between the two where both exist.",
        "why": "Every time-scaled result on this page uses collection dates, because that column is the more complete one. Collection is not onset, and the gap between them is not constant. This panel shows what the choice costs rather than leaving the reader to assume it costs nothing.",
        "how": ["Each view uses the genomes that carry that date; the medians come with a bootstrap interval so the two can be compared against their own uncertainty.",
                "The delay is computed only on genomes carrying both dates, and reported as a median with quartiles.",
                "The panel says how many genomes carry each date, since the two views are not over the same set."],
        "significance": ["If the two medians sit far apart relative to their intervals, read every dated result here as describing when samples were taken rather than when people fell ill."],
        "informs": "It can inform how much weight to put on timing, and whether recording onset more completely would change the picture.",
        "cautions": ["The genomes carrying an onset date are not a random subset of the others, so this compares two views rather than correcting one.",
                     "A reported onset date is itself recalled, and recall is worse for longer illnesses.",
                     "This panel does not re-run any time-scaled analysis on onset dates; it compares the date distributions those analyses rest on."],
    },
    "pg_dispersal": {
        "what": "The distance lineages cover along the tree's branches per unit of branch length, against the distance the same places give when shuffled across the genomes.",
        "why": "Discrete phylogeography names which sampled place an ancestor was in and can say nothing about distance. Treating position as a continuous trait asks how far a lineage gets, which is a different question.",
        "how": ["Each ancestor's position is reconstructed by the standard two-pass Brownian method: going up the tree a node takes the precision-weighted mean of its descendants, and going down it is combined with what its parent knows.",
                "The great-circle distances along the branches are summed and divided by the branch length they were travelled over.",
                "The same coordinates are then shuffled across the genomes many times, and the measured distance is read against that distribution."],
        "significance": ["A small distance is not evidence on its own: a tree whose related genomes came from one place puts them near each other in space whatever happened.",
                         "Only the comparison against the shuffles separates geographic signal from the sampling already implying it."],
        "informs": "It can inform whether place is worth reading off the tree at all before any route or origin is discussed.",
        "cautions": ["The branch lengths here are substitutions, not years, so this is distance per substitution and cannot be read as kilometres per year.",
                     "Every genome from one state sits at that state's centroid, so the movement measured is between administrative centres, not between people.",
                     "A lineage cannot be reconstructed anywhere nobody sequenced, so the sampled places bound the whole reconstruction.",
                     "It is not a relaxed random walk: branch rates do not vary, there is no posterior, and the comparison comes from shuffling rather than from a model of the data."],
    },
    "pg_cluster_trend": {
        "what": "Each cluster's share of the genomes sequenced in the same quarter, fitted over time, with an interval on the rate of change.",
        "why": "A cluster that gained five members last quarter and none this one looks the same whether it ended, the laboratory fell behind, or its places stopped sending samples.",
        "how": ["The fit is on share rather than count, because a cluster's size rises when sequencing rises with no change in the cluster at all.",
                "A logistic regression of in-this-cluster against quarter gives the change in log-odds per quarter and its 95% interval.",
                "The quarters inside the run's collection-to-sequencing delay are set aside, since the most recent one is always incomplete; the panel says how many, and whether the number had to be assumed."],
        "significance": ["Read the interval, not the slope: one that crosses zero is a cluster whose share has not been shown to move.",
                         "A cluster can be taking a larger share while its raw count falls, which is the case a size chart gets exactly backwards."],
        "informs": "It can inform which groups of close genomes are worth following up now rather than in retrospect.",
        "cautions": ["A cluster is a set of genomes within a SNP distance of one another, not a transmission chain.",
                     "A rising share is not a reproduction number and not incidence: if the cluster's places began sequencing more, its share rises without one extra infection.",
                     "Clusters smaller than the small-cell limit are not shown, and quarters with too few genomes sequenced carry no share."],
    },
    "pg_cluster_cards": {
        "what": "One card per cluster of close genomes: how many, from where, how well dated, whether they form one clade, and what that is consistent with.",
        "why": "A cluster is where people most want a transmission story; the card shows the evidence that exists and names what it cannot settle.",
        "how": ["Clusters are the SNP-distance groups of the cluster step; only those with at least k genomes are shown.",
                "Each step of the ladder is a fact from this run: dated genomes, onset dates, the months spanned, one clade or several, and the arrivals its place needs.",
                "A place inside a cluster is named only when k of its genomes are there."],
        "significance": ["A filled ladder is a description worth investigating, not a conclusion: every step can also arise from how samples were chosen.",
                         "A wide date span with one clade is consistent with sustained local presence; a short span with several clades is consistent with repeated introduction.",
                         "Near-identical genomes usually form one clade by construction, so that step is weak evidence on its own."],
        "informs": "It can inform which clusters to take to a field investigation, with the specific gap in the evidence named.",
        "cautions": ["None of this establishes that one case infected another; for Lassa fever most infections come from rodents.",
                     "Clusters depend on the SNP limit, and on which samples were sequenced at all.",
                     "Clusters below k are not listed, so the page is not a complete list of clusters."],
    },
    "cluster_struct": {
        "what": "Each cluster's size, main place and whether its genomes form one clade.",
        "why": "One clade is consistent with a single introduction followed by local spread; several clades are consistent with repeated introductions.",
        "how": ["Clusters are SNP-distance groups. Monophyly comes from the BEAST posterior (share of trees where the cluster is one clade) if BEAST ran, otherwise yes or no on the single ML tree."],
        "settings": ["cluster_snps"],
        "significance": ["Monophyly of a near-identical cluster is the usual result and is weak evidence about the number of introductions."],
        "informs": "It can inform which clusters are worth a closer look at the epidemiological level.",
        "cautions": ["A single tree has no uncertainty.", "Cluster definition depends on the SNP limit."],
        "reading": r_cluster_struct,
    },
    "years": {
        "what": "Two calendar years compared: places sampled and how many genomes sit in clusters of two or more.",
        "why": "To describe differences in sampling and clustering between two years, descriptively.",
        "how": ["The two years are the setting, or the earliest and latest years with enough genomes; counts of genomes, places and clustered genomes are shown with small cells hidden."],
        "settings": ["dashboard_compare_years"],
        "significance": ["A difference may reflect different sampling, not different transmission; no test is applied unless numbers are adequate."],
        "informs": "It can inform whether sampling was comparable between the years.",
        "cautions": ["Not a test of change in transmission.", "Counts below the small-cell limit are hidden."],
        "reading": r_years,
    },
    "evidence": {
        "what": "A descriptive pattern for each cluster: local chains, repeated introductions, mixed, or insufficient data.",
        "why": "To organise clusters for follow-up while keeping the language hypothesis-generating.",
        "how": ["Rules combine monophyly, pairs of genomes within the SNP limit and the day limit of each other, and concentration in one place; 'local chains' needs one clade, a close pair and at least 80% in one place; 'repeated introductions' means the cluster is not one clade; fewer than 3 dated genomes is insufficient data."],
        "settings": ["dashboard_h2h_max_days", "cluster_snps"],
        "significance": ["The limits are operational defaults, not validated, and a pattern is never a verdict or a count of person-to-person cases."],
        "informs": "It can inform which clusters to investigate with contact and rodent-exposure data.",
        "cautions": ["Genetic closeness does not show a case-to-case link: Lassa cases often share a rodent source.", "No contact data are used.", "Transmission-tree output is not used in these grades."],
        "reading": r_grades,
    },
    "pairs": {
        "what": "The days between genetically close pairs of genomes.",
        "why": "To see how close in time close relatives were sampled or became ill.",
        "how": ["Pairs within the SNP limit are binned by the days between their onset dates, using collection dates where onset is missing; bins below the small-cell limit show as hidden and no total is shown."],
        "settings": ["cluster_snps"],
        "significance": ["A cluster of short intervals is a pattern, not a serial interval."],
        "informs": "It can inform hypotheses about clustering in time.",
        "cautions": ["Direction is unknown, a shared rodent source cannot be excluded, and dates may be collection rather than onset."],
        "reading": r_pairs,
    },
    "transmission": {
        "what": "Output of the optional transmission-tree step, with its own caveats.",
        "why": "To show hypotheses about who could have infected whom next to the patterns above.",
        "how": ["Shows the step's tables and caveat file as written; links use anonymous labels; nothing is recomputed here."],
        "significance": ["Link support values come from the step; the generation-time settings are placeholders unless you set them."],
        "informs": "It can inform where to look in contact-tracing data.",
        "cautions": ["Lassa is mostly rodent-to-human spillover; these methods assume person-to-person chains."],
        "reading": r_module,
    },
    "epi_models": {
        "what": "Results of the optional case-count models (Rt, nowcast, unusual-week signals, scenario).",
        "why": "To relate transmission estimates to the genomic patterns.",
        "how": ["Shows the step's tables and caveats as written."],
        "significance": ["From the sample table these describe sequenced samples only."],
        "informs": "It can inform discussion of transmission trends.",
        "cautions": ["The scenario is not a prediction.", "The serial-interval defaults are placeholders unless you set them."],
        "reading": r_module,
    },
    "missing": {
        "what": "What this analysis had to work with, as live numbers.",
        "why": "To show which inputs are thin or absent before any conclusion is drawn.",
        "how": ["Counts of genomes, dated genomes, onset dates, places, clusters and files present are taken from the sample table and the result folders."],
        "significance": ["Read a low number as a limit on what the other panels can say."],
        "informs": "It can inform which data to collect next.",
        "cautions": ["Contact-tracing data are never an input, so serial-interval claims are not possible."],
        "reading": r_missing,
    },
    "cancannot": {
        "what": "What this analysis can and cannot say.",
        "why": "To state limits next to the results so they are reported honestly.",
        "how": ["Static lists with live numbers from this run filled in."],
        "significance": ["Not applicable: this panel states limits."],
        "informs": "It can inform how the results are worded in reports.",
        "cautions": ["It does not replace judgement about your own data."],
        "reading": lambda p, ctx: ["This panel lists what the analysis can and cannot say; the numbers in it are this run's own."],
    },
}
