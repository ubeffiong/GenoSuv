"""Interpretation cards for the antiviral target-site pack.

Three sentences appear in nearly every card, because they are the three ways this page is most likely to be
misread: variation at a drug-target site is not resistance; a residue that could not be read is excluded
rather than counted as the reference; and nothing here describes an individual patient or a treatment outcome.
"""
from __future__ import annotations

from . import generic as G

NOT_RESISTANCE = "Variation at a drug-target site is not resistance: whether a change alters susceptibility is measured in a laboratory, not read off a sequence."
UNCALLABLE = "A residue that could not be read is uncallable: it is left out of the denominator and is never counted as the reference residue."
NOT_A_PERSON = "This describes the sequenced samples as a group. It says nothing about an individual's infection, treatment or outcome."
SOURCED = "Only the markers, targets and regions supplied for this run were screened, each row with its source; a site absent from those tables is never reported here."


def _marker_reading(panel, ctx):
    """x of n per marker, in the panel's own numbers. The generic table reader would otherwise treat the carrier
    column as a composition and print a share of carriers rather than a share of readable genomes."""
    rows = panel.get("rows") or []
    if not rows:
        return []
    out = []
    top = sorted(rows, key=lambda r: -(r.get("value") or 0))[:2]
    for r in top:
        out.append(f"{r['label']}: {r['hits']} of {r['n']} readable genomes carried the change "
                   f"({r['value']:.1f}%, 95% interval {r['lo']:.1f}% to {r['hi']:.1f}%).")
    zero = [r for r in rows if not r.get("hits")]
    if zero:
        out.append(f"{len(zero)} marker(s) were not seen in any readable genome; that is an absence in what could be read, not an absence of resistance.")
    out.append("A share here counts genomes that differ from the reference at the site. It is not a measure of how a drug would work.")
    return out


def _funnel_reading(panel, ctx):
    steps = panel.get("steps") or []
    if len(steps) < 2:
        return []
    first, last = steps[0], steps[-1]
    lost = (first.get("n") or 0) - (last.get("n") or 0)
    worst = (panel.get("reasons") or [{}])[0]
    out = [f"{last.get('n', 0)} of {first.get('n', 0)} samples reach the last step shown ({last.get('label', '')}); {lost} are lost on the way."]
    if worst.get("label"):
        out.append(f"The most common reason for a loss is: {worst['label']} ({worst.get('n', 0)}).")
    out.append("Samples lost here are excluded from every share on this page; they are never counted as carrying the reference residue.")
    return out


def _region_reading(panel, ctx):
    rows = (panel.get("table") or {}).get("rows") or []
    if not rows:
        return []
    novel = [r for r in rows if str(r[-2]).strip().lower() == "no"]
    out = [f"{len(rows)} site(s) in the screened regions differ from the reference in enough readable genomes to show."]
    if novel:
        out.append(f"{len(novel)} of them are not in the supplied marker table, so nobody has asked about them yet.")
    out.append("A difference from the reference is a question for a laboratory, not a finding about a drug.")
    return out

PACK = {
    "why": "To describe, honestly and with its gaps, how often circulating genomes differ from the reference at the drug-target sites someone asked about.",
    "informs": "Can inform which residues deserve a laboratory question and whether the data can support the question at all.",
    "cautions": [NOT_RESISTANCE, UNCALLABLE, NOT_A_PERSON, SOURCED,
                 "This analysis has been tested on simulated truth only and is not validated on real sequence data."],
}

# The research question each panel answers; the panel shows it under its title and the card opens with it.
QUESTIONS = {
    "amr_funnel": "How much of each drug-target protein could actually be read in these genomes?",
    "amr_track": "Where do the supplied markers sit on each target protein, how often was each seen, and could that part of the protein be read at all?",
    "amr_markers": "Which of the supplied markers were seen, and in how many of the genomes that could be read?",
    "amr_grid": "Does any marker vary between places, periods or lineages, over the genomes readable in each?",
    "amr_targets": "What was screened, in which numbering, and which sourced table did each row come from?",
    "amr_novel": "What varies inside the target regions beyond the supplied marker table?",
    "amr_variant_rank": "Which of the substitutions seen here are most unlike the protein family, and does that ordering know anything?",
    "amr_regions": "Which residues of the screened regions differ from the reference, and in how many readable genomes?",
    "amr_minor": "What sits below the consensus at the marker sites, and how much of the run had the depth to look?",
    "amr_selection": "At the drug-target residues, does the gene show the marks of selection in these genomes?",
    "amr_bacterial_genes": "Which bacterial resistance elements turn up in the assembled contigs, and out of how many samples that were actually searched?",
    "amr_evidence": "Does the screen report readable residues in genomes the evidence map says were barely read at all?",
    "amr_pooled": "How much of the difference in carrier share between places, periods or lineages is more than sampling noise?",
    "amr_cooccur": "Do two target-site changes travel together beyond what shared ancestry already explains?",
    "amr_signal": "Did this change arise once and spread, or arise again and again?",
    "amr_spread": "Are a marker's carriers explained by one change spreading, or by the change arising repeatedly?",
    "amr_spacetime": "When and where was each marker seen, over the genomes readable in each place and quarter?",
    "amr_catalogue": "Where can a sourced marker table for this pathogen come from?",
    "amr_treatment": "Can this run say anything about variation appearing under treatment?",
    "amr_bacterial": "Could the bacteria co-detected here be screened for resistance genes at all?",
    "amr_limits": "What can this page not establish, whatever its numbers show?",
}


def r_bacterial_genes(p, ctx):
    """One denominator, not a sum of element counts.

    The generic reading adds the sample counts of every element together and divides by that sum; a sample
    carrying two elements is then counted twice and the share is over nothing real. The denominator here is
    the samples the tool was run on, which the panel carries.
    """
    searched = p.get("searched") or 0
    rows = (p.get("table") or {}).get("rows", [])
    if not rows or not searched:
        return []
    cols = {c: i for i, c in enumerate((p.get("table") or {}).get("columns", []))}
    def cell(r, name):
        i = cols.get(name)
        return r[i] if i is not None and i < len(r) else None
    top = max(rows, key=lambda r: (cell(r, "Samples") or 0))
    n = cell(top, "Samples") or 0
    lo, hi = G.wilson(n, searched)
    out = [f"{len(rows)} element(s) reached the small-cell limit out of {G.n_fmt(searched)} sample(s) searched. "
           f"The most widespread is {cell(top, 'Element')} ({cell(top, 'Class')}) in {G.n_fmt(n)} of them, "
           f"{G.pct(n / searched)} (95% CI {G.pct(lo)} to {G.pct(hi)})."]
    partial = sum(int(cell(r, "Partial") or 0) for r in rows)
    if partial:
        out.append(f"{G.n_fmt(partial)} hit(s) were partial: a fragment of an element, not another element.")
    return out


def r_selection(p, ctx):
    """How many marker codons the fit covered, and how many it flagged - not a median of position numbers."""
    summary = p.get("summary") or {}
    rows = (p.get("table") or {}).get("rows", [])
    if not rows:
        return []
    cols = {c: i for i, c in enumerate((p.get("table") or {}).get("columns", []))}
    vi, mi = cols.get("Verdict"), cols.get("Marker")
    flagged = sorted({r[mi] for r in rows if vi is not None and r[vi] not in ("", "not_significant", "not reported")})
    uncovered = sorted({r[mi] for r in rows if r[cols.get("Method", 0)] == "not covered by the fit"})
    out = [f"The fit covers {summary.get('gene', 'the gene')}: {G.n_fmt(summary.get('markers_fitted', 0))} marker position(s) "
           f"were fitted and {G.n_fmt(summary.get('calls_flagged', 0))} call(s) came back other than not significant"
           + (f" ({', '.join(flagged)})." if flagged else ".")]
    if uncovered:
        out.append(f"{len(uncovered)} marker position(s) were not covered by the fit, which is not the same as not under selection: "
                   + ", ".join(uncovered[:6]) + ("..." if len(uncovered) > 6 else "") + ".")
    return out


def r_pooled(p, ctx):
    """Whether the groups differ at all comes first; the per-group numbers are only worth reading after that."""
    icc, pval = p.get("icc"), p.get("lrt_p")
    rows = (p.get("table") or {}).get("rows", [])
    if icc is None or not rows:
        return []
    verdict = ("more than sampling noise would produce" if (pval is not None and pval < 0.05)
               else "no more than sampling noise would produce")
    out = [f"Across {len(rows)} {p.get('grouping', 'group')}(s), the spread in carrier share is {verdict} "
           f"(p = {pval:.3g}); {G.pct(icc)} of it survives as real difference between groups."]
    shown = [r for r in rows if isinstance(r[4], (int, float))]
    if shown:
        moved = max(shown, key=lambda r: abs((r[4] or 0) - (r[3] or 0)))
        out.append(f"The group pulled furthest by pooling is {moved[0]}: {moved[3]}% observed in {moved[2]} readable "
                   f"genome(s), {moved[4]}% after pooling. The observed count is the one to quote about that group.")
    return out


def r_evidence(p, ctx):
    """Where the two accounts disagree, said as a count rather than left for the reader to spot."""
    rows = (p.get("table") or {}).get("rows", [])
    cols = {c: i for i, c in enumerate((p.get("table") or {}).get("columns", []))}
    if not rows:
        return []
    out = [f"{G.n_fmt(p.get('genomes', 0))} genome(s) are in both the evidence map and the screen, over "
           f"{G.n_fmt(p.get('markers', 0))} marker(s), in {len(rows)} coverage band(s)."]
    low = next((r for r in rows if str(r[0]).startswith("Under 50%")), None)
    if low is not None and "All readable" in cols:
        v = low[cols["All readable"]]
        if isinstance(v, int) and v:
            out.append(f"{G.n_fmt(v)} genome(s) were read over less than half the reference and still came back readable at "
                       "every marker; look at the target's alignment in those before reading their calls.")
        elif isinstance(v, str) and v.startswith("<"):
            out.append("Fewer than k genomes were read over less than half the reference and still came back readable at "
                       "every marker; the count is withheld, but it is not zero.")
        else:
            out.append("No genome was read over less than half the reference while coming back readable at every marker.")
    return out


def r_catalogue(p, ctx):
    """What ships and what can be fetched - not a median of a two-row status table."""
    rows = {str(r[0]): r for r in (p.get("table") or {}).get("rows", [])}
    tier = next((r[1] for k, r in rows.items() if k.lower().startswith("catalogue tier")), "")
    supplied = next((r[1] for k, r in rows.items() if k.lower().startswith("markers supplied")), 0)
    shipped = next((r[1] for k, r in rows.items() if k.lower().startswith("markers shipped")), 0)
    sources = (p.get("sources") or {}).get("rows", [])
    fetchable = [f"{r[0]} ({r[2]})" for r in sources if len(r) > 4 and str(r[4]).lower() == "yes"]
    out = [f"{G.n_fmt(supplied)} marker(s) were supplied for this run and {G.n_fmt(shipped)} ship with GenoSuv for this pathogen"
           + (f"; catalogue tier {tier}." if tier else ".")]
    if fetchable:
        out.append(f"{len(fetchable)} registered source(s) have a parser in this build and can be fetched as draft rows, "
                   f"for the pathogen named beside each: {', '.join(fetchable)}.")
    elif sources:
        out.append(f"{len(sources)} public source(s) are registered; none has a parser in this build, so a catalogue is downloaded by hand.")
    return out


ENTRIES = {
    "amr_funnel": {
        "what": "How many samples survive each step from the sample table to a residue that could actually be read.",
        "why": "A share of carriers means nothing without knowing how many genomes could be read at all; this is that denominator, with the reasons for every loss.",
        "how": ["Counted over one primary library per sample.",
                "The target gene is located in each genome by aligning to the supplied reference protein; a gene below the identity setting counts as not found.",
                "A residue is readable when its codon resolves to exactly one amino acid; a masked, ambiguous or missing codon is counted as a loss with its reason."],
        "significance": ["A steep drop at 'target gene found' usually means the genomes are too incomplete for this target, not that the target is conserved.",
                         "The 'fewest readable at a marker' step is the weakest denominator on the page: a share based on it is the least certain.",
                         "Losses are operational, so they are counted exactly rather than pooled."],
        "reading": _funnel_reading,
        "informs": "Can inform whether this run can answer target-site questions at all, and what to fix if it cannot.",
        "cautions": [UNCALLABLE, "A readable residue is not a verified one: it is what this run's consensus called."],
    },
    "amr_track": {
        "what": "Each drug-target protein drawn to scale, with its annotated regions, one lollipop per marker, and how much of each residue could be read.",
        "why": "It answers three questions in one picture: where the markers are, how often each was seen, and whether the protein could be read there at all.",
        "how": ["The protein length and numbering come from the fetched reference protein; regions come from the supplied region table and are drawn on separate lanes where they overlap.",
                "A lollipop's height is carriers over readable genomes, with a Wilson 95% interval; a count between 1 and the small-cell limit is withheld and drawn hollow.",
                "The band underneath is the share of genomes that called each residue; hatching means nothing was read there, and a shaded bar means fewer than half could read it.",
                "Darker lollipops rest on stronger evidence in the supplied table; the shade is the evidence level, never an effect size."],
        "significance": ["A tall lollipop over a poorly readable stretch is the combination to distrust: read the band before the height.",
                         "A region block says which kind of region it is, not that a change there matters.",
                         "A marker with fewer than ten readable genomes carries no interval, because the share would be meaningless."],
        "informs": "Can inform which residue to take to a laboratory, and where sequencing needs to improve before any of it can be read.",
        "cautions": [NOT_RESISTANCE, UNCALLABLE, SOURCED,
                     "Positions follow the numbering each target states; a different numbering moves every lollipop."],
    },
    "amr_markers": {
        "what": "For each supplied marker, how many readable genomes carried the listed change, with a 95% interval.",
        "why": "This is the question the marker table was written to ask, answered over the genomes that could actually be read.",
        "how": ["Carriers over readable genomes, printed as x/n, with a Wilson 95% interval.",
                "A marker with fewer than ten readable genomes is listed without an estimate.",
                "A carrier count between one and the small-cell limit, or a non-carrier count that small, is withheld; a count of zero is shown exactly, since it points at nobody.",
                "A marker seen in nobody carries the highest prevalence still consistent with the number of genomes read (an exact Clopper-Pearson upper limit), because 0 of 50 and 0 of 500 are different statements and neither is absence.",
                "Effect and evidence are reproduced from the supplied table, never inferred."],
        "significance": ["Read the interval, not the point: with few readable genomes it spans most of the range.",
                         "Evidence level describes the published claim behind the marker, not the strength of what this run observed.",
                         "A marker seen in no genome is not an absence of resistance: it is an absence of that change in what could be read here."],
        "reading": _marker_reading,
        "informs": "Can inform which residues to raise with a laboratory, and which markers this run simply cannot speak to.",
        "cautions": [NOT_RESISTANCE, UNCALLABLE, NOT_A_PERSON,
                     "Two published claims about one site are both kept and flagged; this page does not choose between them."],
    },
    "amr_targets": {
        "what": "The targets and tables behind the screen: which protein, which numbering, which file, and the rows that were rejected.",
        "why": "A target-site result is only as good as the table it came from, so the table, its checksum and its problems are shown beside the numbers.",
        "how": ["Targets, markers and regions are read from the supplied files; a row without a source is rejected and listed as a problem with its line number.",
                "Positions are read in the numbering each target states; nothing is renumbered.",
                "The checksum records which version of a table produced this page."],
        "significance": ["A long list of rejected rows usually means a numbering or column problem in the table, not a problem with the genomes.",
                         "If the reference residue disagrees with the table's wildtype, the numbering is probably different from the one assumed."],
        "informs": "Can inform corrections to the marker table before the screen is trusted.",
        "cautions": [SOURCED, "A table that is present is not a validated catalogue; the source column is what makes a row checkable."],
    },
    "amr_grid": {
        "what": "Every marker against every group, as the share itself, rescaled within a marker, or ranked among the groups, with the two largest groups compared beside it.",
        "why": "It is the comparative view: whether a marker is seen everywhere, in one place, or only where enough genomes could be read.",
        "how": ["Carriers over readable genomes in each group, counted once in Python; all three views come from those same counts, so switching cannot change which cells are shown.",
                "A cell is shown only where the carriers and the non-carriers both reach the small-cell limit, or where nobody carried it; a group with fewer than ten readable genomes at that marker is left empty.",
                "The comparison is Fisher's exact test on the two largest groups, Holm-adjusted across the markers shown. Nothing is adjusted for place, time or anything else."],
        "significance": ["Read the share with its denominator: a group with few readable genomes swings between views without meaning anything.",
                         "Rescaling within a marker compares the shape of a row, not its size; ranks say nothing about how big a difference is.",
                         "A Holm-adjusted p-value below 0.05 is a reason to look again, not a finding: groups differ in how they were sampled as well as in what they carry."],
        "informs": "Can inform where to look next, and which comparison is worth repeating with more even sequencing.",
        "cautions": [NOT_RESISTANCE, UNCALLABLE,
                     "Groups here are the genomes that were sequenced, which follow sampling effort rather than infections.",
                     "Several markers compared at once is why the adjustment is there; without it some of these p-values would be noise."],
    },
    "amr_variant_rank": {
        "what": "A protein language model's score for each substitution seen in this run, used only to put them in an order to look at.",
        "why": "A screen finds more substitutions than anyone can follow up. Something has to decide which to open first, and an ordering is honest about being an ordering in a way that a label is not.",
        "how": ["The model is run once, offline, by a maintainer; what ships is a table of scores. Nothing in a run loads a model, so the install stays small and the numbers are fixed and versioned.",
                "The score is how much less likely the substituted residue is than the original one in its context, so a larger score means more unlike the protein family.",
                "Before anything is shown, the ordering is checked against the catalogue: do the positions already named as drug-associated score above the rest of this protein? Where they do not, the ranking is withheld rather than shown under a caveat."],
        "significance": ["Read it as an order to look in, never as a size of effect.",
                         "A substitution the catalogue already names is kept in the list and marked, so you can see where the ordering agrees with what is known before acting on where it does not."],
        "informs": "It can inform which of the substitutions outside the marker table are worth opening first.",
        "cautions": ["A high score means unusual for the protein family, which includes everything the protein needs in order to work and has nothing to do with any drug.",
                     "The model has no notion of drugs: a substitution where no drug binds can score as high as one in a binding pocket.",
                     "It is the weakest tier the catalogue has, it never adds a row to the marker table, and nothing here is evidence, a phenotype or resistance.",
                     "A substitution with no score in the table is left out of the order rather than placed at the bottom, and substitutions carried by fewer genomes than the small-cell limit are not named."],
    },
    "amr_novel": {
        "what": "How varied each residue of the screened regions is, how many genomes could read it, and which residues were actually seen at a residue you open.",
        "why": "Restricting the screen to listed markers would miss everything nobody has asked about yet; this is where tomorrow's questions come from.",
        "how": ["Entropy per residue is computed over the genomes that could read it: zero means every readable genome agreed.",
                "A residue read by fewer than ten genomes is drawn as unread rather than given an entropy of zero, and is left out of the ranking and the region summary.",
                "Opening a residue shows what was seen there as a logo, where letter height is how much the site is pinned down; a residue carried by fewer than the small-cell limit is pooled as 'other' and never named.",
                "The ranked table lists substitutions inside the regions that are not in the marker table."],
        "significance": ["Entropy depends on how many genomes could be read: it falls when fewer can, so read it beside the band underneath.",
                         "A tall single letter means every readable genome agreed at that residue; a split logo means the site varies.",
                         "A substitution high in the ranking is a question for a curator or a laboratory, not a finding."],
        "informs": "Can inform which residues to add to a sourced marker table, and which regions need better coverage before anything can be said about them.",
        "cautions": [NOT_RESISTANCE, UNCALLABLE, SOURCED,
                     "A novel substitution is an observation. It is not evidence that the change does anything, least of all to a drug."],
    },
    "amr_regions": {
        "what": "Every residue inside the screened regions where a readable genome differed from the reference, whether or not it is a listed marker.",
        "why": "Variation outside the table is where tomorrow's questions come from, and it is invisible if only listed markers are counted.",
        "how": ["Counted over readable genomes per site, with a Wilson 95% interval and the site's entropy in bits.",
                "Sites below the small-cell limit, and regions with fewer than ten readable genomes, are withheld and counted in the note."],
        "significance": ["Entropy near zero means every readable genome agreed; higher values mean the site varies.",
                         "A site that is common here and absent from the table is a question for a curator, not a finding.",
                         "Sites in a poorly covered region will be missing entirely rather than appearing conserved."],
        "reading": _region_reading,
        "informs": "Can inform which residues to add to a sourced marker table, and which regions need better coverage.",
        "cautions": [NOT_RESISTANCE, UNCALLABLE, "Differences from one reference depend on that reference; a different reference moves which residues look unusual."],
    },
    "amr_signal": {
        "what": "How clustered each marker's carriers are on the tree, measured against two simulated worlds: carriers labelled at random, and the change arising once and being inherited.",
        "why": "The same carrier share means two opposite things. A change that arose once and spread is a lineage to follow; one that keeps arising is a site under pressure. Where the carriers sit on the tree is what separates them.",
        "how": ["The statistic sums how far apart sister clades are in carrier proportion, which is small when carriers sit together and large when they alternate.",
                "It is scaled between the two nulls, each simulated on this tree: D near 1 is as scattered as random labelling, D near 0 as clustered as descent alone would produce.",
                "Both p-values are reported, because D is a position on a scale and means nothing without the ends of it.",
                "A tip that could not be read contributes nothing rather than counting as a non-carrier, and markers too one-sided to test are listed with the reason."],
        "significance": ["Read the two p-values before D. Clustered and not explained by descent is the interesting case; clustered and fully explained by descent is one lineage."],
        "informs": "It can inform whether to follow a lineage or look at the site itself.",
        "cautions": ["This is about where a change sits on one tree, not about a drug and not about whether the change does anything.",
                     "The tree's own errors are inherited whole; a mis-rooted or recombinant tree moves the answer.",
                     "A marker carried by almost everyone or almost nobody has little power here, whatever D says."],
    },
    "amr_cooccur": {
        "what": "For every pair of markers, how often the same genome carries both, with a test whose null shuffles carriers within clades of the tree.",
        "why": "Packages of substitutions are what change a phenotype when single sites do not, so pairs are worth testing. They are also the easiest association to manufacture: two changes that arose once in the same lineage are carried by the same descendants, and a test treating genomes as independent calls that a near-certain association.",
        "how": ["Fisher's exact statistic summarises the 2x2, but its p-value assumes independent genomes, which these are not; it is shown and labelled naive.",
                "The reported test permutes carrier states within clades of the tree, so the reshuffled data keep the tree's own clustering and differ only in which genomes carry what.",
                "Without a usable tree no such null can be built, and the panel says so rather than letting the naive p-value stand in for one.",
                "A 2x2 cell between one and the small-cell limit is withheld; the test is still reported, since it is computed from counts that are not shown."],
        "significance": ["Compare the two p-values. A pair that is certain naively and unremarkable under the tree-aware null is a pair explained by descent."],
        "informs": "It can inform which combinations are worth a laboratory question as a package rather than one site at a time.",
        "cautions": ["Association is not epistasis, and neither is about a drug.",
                     "The permutation holds the tree fixed, so it inherits whatever that tree gets wrong.",
                     "Carriers often share a place and a period as well as a lineage, and this null addresses only ancestry."],
    },
    "amr_pooled": {
        "what": "Carrier share by group, shown as observed and after partial pooling, with how much of the spread between groups survives as real difference.",
        "why": "Split a run by place or quarter and the cells become small, and small cells swing. Before reading a group difference it is worth knowing whether there is a difference to read: pooling asks that question and, where the answer is no, pulls the extremes back toward the common rate.",
        "how": ["A beta-binomial is fitted across the groups by marginal likelihood; each group's estimate is its own count combined with that fitted prior, so a large group moves little and a small one moves a lot.",
                "The spread is tested against a single common rate with a likelihood-ratio test, corrected for the null sitting on the boundary; the share of spread that is real is reported as an intraclass correlation.",
                "A group whose own count is withheld under the small-cell rule has its pooled value withheld too, and groups below the minimum size are left out of the fit rather than dragging it.",
                "The grouping shown is whichever of place, period or lineage has the most groups that clear the gate."],
        "significance": ["Read the test first. If the spread is no more than sampling noise, the differences between these groups are not a finding, however different the raw shares look."],
        "informs": "It can inform whether a group difference is worth following up, and which groups have enough data to speak for themselves.",
        "cautions": ["Pooling is for reading the pattern across groups; a pooled value is never the number to quote about one group, and the observed count sits beside it for that reason.",
                     "The fit assumes groups are exchangeable, which they are not: a place sequenced for a different reason is not a draw from the same urn.",
                     "This is exploratory, and says nothing about why the groups differ."],
        "reading": r_pooled,
    },
    "amr_evidence": {
        "what": "Genomes grouped by how much of the reference the per-position evidence map could read, crossed with how many marker residues the screen could read in them.",
        "why": "The screen judges readability from the codon it finds in the target gene; the evidence map judges it per nucleotide against the whole-genome reference. Neither can check itself. Crossing them catches the case the screen cannot see: a gene aligned confidently in a genome that has very little sequence to align.",
        "how": ["The evidence map's per-sample summary gives, per genome, how many reference positions were called; segments are weighted by their own lengths rather than averaged, so one long unread segment is not offset by one short complete one.",
                "The screen's per-sample rows give, per genome, how many marker residues came back readable.",
                "Both are per-sample and stay in the run folder; what reaches the page is the crossed count, pooled so that no cell and no row total falls between 1 and the small-cell limit."],
        "significance": ["Read the top-left cell first: genomes read over less than half the reference, yet readable at every marker. Anything there is a reason to look at the target's alignment before reading its calls."],
        "informs": "It can inform whether the screen's denominators can be taken at face value for this run.",
        "cautions": ["Agreement between the two does not make either correct; it means they do not contradict each other.",
                     "A genome missing from the evidence map is not counted here, so this panel speaks only to the genomes both steps saw.",
                     "Coverage of the whole reference is not coverage of the target gene: a genome can be well read overall and unread exactly where the target sits."],
        "reading": r_evidence,
    },
    "amr_bacterial_genes": {
        "what": "Resistance elements AMRFinderPlus reported in the de novo contigs, as a share of the samples it was run on.",
        "why": "When contigs exist, reading them is cheap and the answer is concrete: these elements were there, in this many of the samples that were searched. It is the one bacterial question this data can answer at all.",
        "how": ["AMRFinderPlus runs per sample over that sample's contigs; the step records which samples were searched and pools the reports.",
                "The denominator is the searched samples, never the whole run: a sample with no assembly was not searched.",
                "An element carried by fewer than the small-cell limit of samples is not listed, and the count of samples with any element is withheld on the same rule.",
                "A partial hit is counted and labelled as a fragment of an element, not as a different element."],
        "significance": ["Read the share beside the searched count that produced it: a large share of a handful of assembled samples is a small number of samples."],
        "informs": "It can inform whether a targeted bacterial assay is worth doing on these specimens.",
        "cautions": ["These libraries are probe-captured for the target virus, so any bacterium in them arrived by accident and need have nothing to do with the illness.",
                     "A gene in an assembly is not a susceptibility result and says nothing about a person's infection or treatment.",
                     "Point-mutation rules are organism-specific; without an organism set, acquired genes are reported and point mutations are not."],
        "reading": r_bacterial_genes,
    },
    "amr_selection": {
        "what": "The per-site selection fit read at each marker position, when the fitted gene is the gene the targets are in.",
        "why": "A residue under selection in these genomes is a residue something is acting on. That is a reason to ask a laboratory question about it, and it is a different question from whether anything there resists a drug.",
        "how": ["The selection step (setting ref_protein) fits one gene with HyPhy and numbers its sites by that gene's codons; dnds.tsv records which gene that was.",
                "A marker is read at the codon its position maps to, using the target table's own numbering offset. Nothing is renumbered silently: when the fitted gene is not the target's gene, the panel says so and joins nothing.",
                "A codon the fit did not cover is reported as not covered."],
        "significance": ["Read a verdict beside its q-value: the fit tests every codon, so the q-value is what keeps a handful of sites from looking remarkable by chance."],
        "informs": "It can inform which target residues are worth a laboratory question first.",
        "cautions": ["Selection describes the gene's history in these genomes, not a drug effect.",
                     "A site that is not flagged is not reassurance about any treatment.",
                     "Genomes from one outbreak are a sample of polymorphism, so a site-level fit on a short, closely related set has little to work with."],
        "reading": r_selection,
    },
    "amr_minor": {
        "what": "What was seen below the consensus at the marker sites, how many samples had the depth to look, and what a given depth could have found at all.",
        "why": "A change can sit in a minority of the virus in one person long before it reaches a consensus genome, and a run that could not look at all must not read as a run that found nothing.",
        "how": ["Within-host variant rows are mapped to the marker codon and judged by the depth, frequency and strand gates of the within-host variant step, unchanged.",
                "Frequencies are counted into bands per marker; a band holding fewer than the small-cell limit is withheld, and no reading is drawn as its own point.",
                "The coverage bars split the run into samples deep enough to assess, samples below the depth gate, and samples with no reading at a marker at all.",
                "The curves are arithmetic on the binomial: the chance of seeing at least three supporting reads at a given depth and frequency. They use no sample data."],
        "significance": ["Read the curves before reading an absence: at the depth most samples reach, a 1% allele is often invisible, so nothing found means little.",
                         "A sample below the depth gate is not assessable; that is a different statement from no minority variant, and the bars keep them apart.",
                         "Minority frequencies are the most error-prone measurement on this page: treat small differences as noise."],
        "informs": "Can inform whether deeper sequencing would answer the question, and which markers are worth looking at within hosts.",
        "cautions": [NOT_RESISTANCE, NOT_A_PERSON,
                     "Capture and amplification distort within-host frequencies, and the consensus caller rarely reports alleles in the lowest few percent.",
                     "Treatment exposure is reported only where it was recorded; nothing here infers it from sequence."],
    },
    "amr_spread": {
        "what": "How often each marker is carried in each lineage, and how many separate origins the tree needs to explain its carriers.",
        "why": "The same number of carriers means something different if they share one ancestor than if the change arose independently again and again.",
        "how": ["Lineage shares are carriers over readable genomes in that lineage, with Wilson 95% intervals, shown only where carriers and non-carriers both reach the small-cell limit.",
                "Origins are counted by Fitch parsimony on the tree for the segment: the fewest changes along branches that explain which tips carry it.",
                "A tip nobody could read takes no part at all rather than counting as a non-carrier, and where the reconstruction cannot choose it prefers the non-carrier state.",
                "A marker with fewer than ten readable tips, or fewer carriers than the small-cell limit, carries no origin count and is listed with the reason."],
        "significance": ["Many carriers from few origins is consistent with one change spreading; about one origin per carrier is consistent with the change arising repeatedly.",
                         "The origin count is a minimum one topology allows, never a count of events: the true number can only be larger.",
                         "Lineages differ in how many genomes were sequenced, so a share in a small lineage swings on a few samples."],
        "informs": "Can inform whether a change is spreading or recurring, as a question for a laboratory or a field investigation.",
        "cautions": [NOT_RESISTANCE, NOT_A_PERSON,
                     "An origin is a change along a branch of one tree. It is not a transmission event, and nothing here says one case infected another.",
                     "One tree carries no uncertainty: a different topology can give a different count."],
    },
    "amr_spacetime": {
        "what": "For one marker at a time: the carrier share in each place, the places ranked, the share by quarter, and the two crossed in a table.",
        "why": "Surveillance questions are asked in places and periods, and the answer has to carry the denominator that belongs to each of them.",
        "how": ["Carriers over readable genomes in that place or quarter, with Wilson 95% intervals; the map, the ranking and the trend all follow the marker selector.",
                "A place or quarter with fewer than ten readable genomes, or whose carriers or non-carriers number fewer than the small-cell limit, is marked not shown.",
                "The trend is drawn only when at least four quarters qualify, and no trend test is reported.",
                "Only the places this run holds are drawn on the map, so the page does not carry a whole country of outlines."],
        "significance": ["Where and when a marker is seen follows where and when samples were sequenced, which is not the same as where it is.",
                         "A place with few readable genomes swings wildly: read the interval and the denominator together.",
                         "Crossing place with quarter divides the data twice, so most cells go to not shown long before the map or the trend do."],
        "informs": "Can inform where to sequence more before a geographic or temporal claim is worth making.",
        "cautions": [NOT_RESISTANCE, UNCALLABLE,
                     "Not shown is not zero: it means too few genomes could be read there to say anything.",
                     "Place is where a sample was recorded, not necessarily where the infection happened."],
    },
    "amr_treatment": {
        "what": "Whether this run can say anything about variation appearing under treatment.",
        "why": "Treatment-emergent change is the question people most want answered here, and it cannot be answered from sequences alone.",
        "how": ["Checks the sample table for treatment exposure and sample timing fields.",
                "Without paired samples from the same patient, before and after treatment, no comparison is attempted at all."],
        "significance": ["A blocked state here is a statement about the data collected, not about the virus.",
                         "Even with the fields, an association between treatment and a variant is not evidence that the treatment produced it."],
        "informs": "Can inform exactly which fields to record so the question becomes answerable: exposure, treatment start, sample timepoint, drug and days of dosing.",
        "cautions": [NOT_A_PERSON, "A sequence cannot show that a change arose under treatment; only paired sampling with recorded exposure can raise the question."],
    },
    "amr_bacterial": {
        "what": "Whether this run holds enough bacterial reads from co-detections to look for resistance genes at all.",
        "why": "Asking the feasibility question openly is better than leaving a page that looks as if bacterial resistance had been screened.",
        "how": ["Read counts per detected organism come from the other-organism screen; no gene calling is performed.",
                "Libraries here are made with probe capture for the target pathogen, so bacterial reads are incidental."],
        "significance": ["Low read counts mean a dedicated assay is needed; they say nothing about whether resistance genes are present.",
                         "This panel never identifies a resistance gene and no treatment statement follows from it."],
        "informs": "Can inform whether a separate bacterial assay is worth planning.",
        "cautions": ["Incidental reads from a capture protocol are not a bacterial survey.", NOT_A_PERSON],
    },
    "amr_catalogue": {
        "what": "What marker table this run used, what ships for this pathogen, and the public databases a catalogue can be fetched from.",
        "why": "Most runs have no marker table, and the honest reason matters: nobody has supplied one here, which is not the same as the virus having no resistance.",
        "how": ["The supplied count comes from the resistance_markers setting; the shipped count from the catalogue folder for this pathogen.",
                "Registered sources carry their URL, licence and what they cover; GenoSuv ships no rows written from memory.",
                "A fetched row is written as draft and stays draft until a person checks it against the source."],
        "significance": ["A pathogen with no catalogue is a blocked question, not a finding of no resistance.",
                         "A draft row has been parsed but not checked; it is kept out of any headline.",
                         "Even a reviewed catalogue only says where to look: it does not say what a drug will do."],
        "informs": "Can inform which table to supply, and which public database to take it from with its licence.",
        "cautions": [NOT_RESISTANCE, SOURCED, "A catalogue is a snapshot of a database that keeps changing: the fetch date travels with the rows."],
        "reading": r_catalogue,
    },
    "amr_limits": {
        "what": "The limits of this page, stated beside its numbers.",
        "why": "Every number here can be read as a clinical claim; saying plainly what it is not is part of reporting it.",
        "how": ["Written from the rules this pack applies: the callable denominator, the small-cell limit, the supplied tables, and the absence of phenotype data."],
        "significance": ["These limits do not weaken with more samples: more genomes narrow intervals, they do not turn variation into resistance."],
        "informs": "Can inform how a result from this page should be described in a report or a meeting.",
        "cautions": [NOT_RESISTANCE, NOT_A_PERSON],
    },
}
