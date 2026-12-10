"""Antiviral drug-target variation (public tier).

What this pack is careful about, in the order the rules matter:

* Variation at a drug-target site is **not** resistance. No panel title, caption or note calls a genome
  resistant; a phenotype appears only when the user supplied a sourced phenotype table, and it belongs to the
  variant, never to a patient.
* A residue that could not be read is **uncallable**: it leaves the denominator and is counted in the loss
  accounting. Every share is carriers over callable samples, printed as x/n.
* Carrier counts are masked unless the carriers and the non-carriers both reach k, because a count of people
  carrying a particular genotype is sensitive. No sample identifier, sequence or codon reaches the page.

The pack reads `30_amr/` (written by `genosuv amr`). Without the user's marker table, or without usable
genomes, it renders blocked states that name exactly what is missing. That is an honest nothing, not a null result.
"""
from __future__ import annotations

from collections import Counter, defaultdict

from . import common as C
from .. import sparse
from .common import insufficient, not_assessed, ok, table_of

CALLED_STATES = ("reference", "variant", "marker_alt", "other_variant", "deletion")

TITLE = "Antiviral target-site variation"
MIN_GENOMES = 10
NEED_MARKERS = "needs a marker table with a source on every row (setting: resistance_markers), and the amr step run on this results folder"
NEED_STEP = "needs the antiviral target-site step to have run (writes 30_amr/) on genomes from this run"

RULES = [
    ("Variation is not resistance", "This page counts how often a genome differs from the reference at a drug-target site. "
     "Whether such a change alters susceptibility is a laboratory question; nothing here measures it, and no panel describes a genome as resistant."),
    ("Unknown is not reference", "A residue that could not be read is uncallable: it is removed from the denominator and counted in the loss accounting. "
     "A site with little coverage therefore shows a wide interval or no estimate, never a reassuring zero."),
    ("The tables are yours", "Markers, targets and regions come from the files supplied for this run, each row with its source. "
     "GenoSuv ships no resistance catalogue, so an empty table gives a blocked panel, not a finding."),
    ("Nothing here is about a person", "Counts are pooled and small cells are withheld. No sample identifier, sequence or codon appears on this page, "
     "and no statement here speaks to an individual's infection or treatment."),
]


def _wilson(pos, total):
    """A 95% interval for a share. One implementation, in common, so every pack agrees."""
    return C.wilson(pos, total)


class _S:
    """What every panel of this pack needs, read once."""

    def __init__(self, R):
        self.R = R
        self.k = R.k
        self.status = R.read_json("30_amr/amr_status.json") or {}
        self.sites = R.tsv("30_amr/amr_sites.tsv")
        self.funnel = R.tsv("30_amr/amr_callable.tsv")
        self.regions = R.tsv("30_amr/amr_regions.tsv")
        self.minor = R.tsv("30_amr/amr_minor.tsv")
        self.markers = {m["id"]: m for m in self.status.get("markers", [])}
        self.targets = {t["id"]: t for t in self.status.get("targets", [])}
        self.phenotypes = defaultdict(list)
        for row in self.status.get("phenotypes", []):
            self.phenotypes[row.get("marker_id", "")].append(row)
        self.by_sample = {r["sample_id"]: r for r in R.table}
        self.ready = R.genome_ready()

    @property
    def has_inputs(self) -> bool:
        return bool(self.markers)

    def callable_rows(self, marker_id=None):
        return [r for r in self.sites if (marker_id is None or r.get("marker_id") == marker_id) and r.get("state") in ("reference", "variant", "marker_alt", "other_variant", "deletion")]

    def carriers(self, marker_id):
        rows = self.callable_rows(marker_id)
        carrying = [r for r in rows if r.get("state") in ("marker_alt", "variant") or (r.get("state") == "other_variant")]
        return len(carrying), len(rows)

    def group_of(self, sample, how):
        row = self.by_sample.get(sample)
        if not row:
            return "Unknown"
        if how == "state":
            return C.blank(row.get("state")) and "Unknown" or str(row.get("state")).strip()
        if how == "period":
            month = C.month_of(row.get("collection_date"))
            return C.period_of(month, "quarter") if month else "Unknown"
        field = self.R.lineage_field()[0]
        return "Unassigned" if C.blank(row.get(field)) else str(row.get(field)).strip()


def _blocked(S, pid, title, cap=""):
    """The honest empty state: name the input, never imply a result."""
    if not S.has_inputs:
        return not_assessed(pid, title, NEED_MARKERS, "setting: resistance_markers", cap)
    if not S.sites:
        return not_assessed(pid, title, NEED_STEP, "step: antiviral target sites (30_amr)", cap)
    return None


def p_funnel(S):
    pid, title = "amr_funnel", "How much of each target could be read"
    cap = "Samples counted at each step from the sample table to a residue that could actually be read, with the reasons they were lost."
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    steps, reasons = [], []
    totals = Counter()
    for row in S.funnel:
        if row.get("marker_id") != "*":
            continue
        n = int(C.num(row.get("n")) or 0)
        if row.get("step") == "lost":
            reasons.append({"label": row.get("reason", ""), "n": int(C.num(row.get("count")) or 0)})
        else:
            totals[row.get("step")] += n
    callable_rows = len(S.callable_rows())
    distinct = len({r["sample"] for r in S.sites}) or 0
    steps = [{"label": "Samples screened", "n": totals.get("samples", distinct)},
             {"label": "Segment present", "n": totals.get("segment present", 0)},
             {"label": "Target gene found", "n": totals.get("gene found", 0)}]
    by_marker = Counter()
    for r in S.callable_rows():
        by_marker[r.get("marker_id")] += 1
    if by_marker:
        worst = min(by_marker.values())
        steps.append({"label": "Readable at every marker (fewest)", "n": worst})
    merged = Counter()
    for r in reasons:
        merged[r["label"]] += r["n"]
    return ok(pid, title, cap, type="funnel", steps=steps, reasons=[{"label": k, "n": v} for k, v in merged.most_common()],
              table=table_of(["Step", "Samples", "Lost here"], [[s["label"], s["n"], "" if i == 0 else steps[i - 1]["n"] - s["n"]] for i, s in enumerate(steps)]),
              note=f"{callable_rows} readable marker readings in all. A sample that could not be read at a marker is excluded from that marker's denominator, never counted as carrying the reference residue.")


def p_markers(S):
    pid, title = "amr_markers", "Markers screened, and how often each was seen"
    cap = "For every marker in the supplied table: how many readable genomes carried the listed change, with a Wilson 95% interval."
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    rows, tab, masked, zeros = [], [], 0, 0
    for mid, m in sorted(S.markers.items(), key=lambda x: (x[1].get("target_id", ""), x[1].get("position", 0))):
        sites = S.callable_rows(mid)
        total = len(sites)
        carrying = sum(1 for r in sites if r.get("state") in ("marker_alt", "variant"))
        other = sum(1 for r in sites if r.get("state") == "other_variant")
        label = f"{m.get('target_id', '')} {m.get('position', '')} ({mid})"
        if total < MIN_GENOMES:
            tab.append([label, m.get("drug", ""), m.get("effect", ""), m.get("evidence", ""), total, "too few readable genomes", "", "", "", "; ".join(m.get("sources", []))[:120]])
            continue
        # A zero count is shown exactly: 'no readable genome carried it' is honest and discloses nobody.
        # A count between 1 and k-1, or a non-carrier count that small, is withheld, because it would point at individuals.
        if carrying and (carrying < S.k or total - carrying < S.k):
            masked += 1
            tab.append([label, m.get("drug", ""), m.get("effect", ""), m.get("evidence", ""), total, f"<{S.k}", "", "", "", "; ".join(m.get("sources", []))[:120]])
            continue
        lo, hi = _wilson(carrying, total)
        # What a zero rules out is the question a zero actually raises, so the exact upper limit travels with
        # it. Wilson is kept for the estimate itself; at zero carriers it has nothing to say.
        bound = sparse.zero_carrier_bound(carrying, total)
        if carrying == 0:
            zeros += 1
        rows.append({"label": label, "value": 100 * carrying / total, "lo": 100 * lo, "hi": 100 * hi, "n": total, "hits": carrying,
                     "evidence": m.get("evidence", ""), "effect": m.get("effect", ""), "other": other,
                     "upper": round(100 * bound["high"], 2) if bound["high"] is not None else None,
                     "bound_note": bound["sentence"]})
        tab.append([label, m.get("drug", ""), m.get("effect", ""), m.get("evidence", ""), total, carrying, round(100 * carrying / total, 2),
                    f"{100 * lo:.1f} to {100 * hi:.1f}",
                    (f"up to {100 * bound['high']:.1f}%" if carrying == 0 and bound["high"] is not None else ""),
                    "; ".join(m.get("sources", []))[:120]])
    if not tab:
        return insufficient(pid, title, 0, 1, "no marker could be screened on these genomes", cap)
    note = (f"Share is carriers over readable genomes, printed as x/n. Markers with fewer than {MIN_GENOMES} readable genomes are listed without an estimate; "
            f"a carrier count below k={S.k} (or a non-carrier count below k) is shown as <{S.k}. " +
            (f"{masked} marker(s) are masked this way. " if masked else "") +
            "A marker being present says nothing about whether a drug would work: that needs a laboratory measurement.")
    if zeros:
        smallest = min(r["n"] for r in rows if r["hits"] == 0)
        note += (f" {zeros} marker(s) were seen in nobody. That is not absence: the column beside each gives the highest prevalence still "
                 f"consistent with the number of genomes read, which for the thinnest of them ({smallest} genome(s)) leaves a good deal open. "
                 f"Ruling out a prevalence of 1% takes about {sparse.genomes_needed(0.01)} readable genomes, and 5% about "
                 f"{sparse.genomes_needed(0.05)}.")
    if not rows:
        return insufficient(pid, title, 0, S.k, f"no marker reached k={S.k} carriers and k non-carriers among readable genomes", cap)
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="% of readable genomes carrying the change",
              table=table_of(["Marker", "Drug", "Reported effect", "Evidence", "Readable genomes", "Carriers", "Share %",
                              "95% interval", "If none seen, consistent with up to", "Source"], tab), note=note)


def p_pooled(S):
    """A2: how much of the spread between groups survives as a real difference."""
    pid, title = "amr_pooled", "How much of the difference between groups is real?"
    cap = ("Carrier share by group, shown as observed and after partial pooling. Pooling borrows strength across "
           "groups, so a small group's extreme share is pulled toward the others by as much as the data allow.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    best = None
    for how, label in (("state", "place"), ("period", "quarter"), ("lineage", "lineage")):
        groups = {}
        for r in S.callable_rows():
            g = S.group_of(r.get("sample"), how)
            if g in ("Unknown", "Unassigned"):
                continue
            carriers, total = groups.get(g, (0, 0))
            groups[g] = (carriers + (1 if r.get("state") in ("marker_alt", "variant", "other_variant") else 0), total + 1)
        got = sparse.shrink(groups)
        if got["status"] == "ok" and (best is None or got["groups"] > best[1]["groups"]):
            best = (label, got)
    if best is None:
        return insufficient(pid, title, 0, sparse.MIN_GROUPS,
                            f"no grouping has at least {sparse.MIN_GROUPS} groups with {sparse.MIN_PER_GROUP} or more "
                            "readable genomes each, so there is nothing to pool across; the raw counts are the honest view", cap)
    label, got = best
    rows, tab = [], []
    for r in got["rows"]:
        if r["carriers"] and (r["carriers"] < S.k or r["callable"] - r["carriers"] < S.k):
            tab.append([r["group"], f"<{S.k}", r["callable"], "", "", ""])
            continue                                               # the shrunk value of a withheld cell is withheld too
        rows.append({"label": str(r["group"]), "value": 100 * r["shrunk"], "lo": 100 * r["low"], "hi": 100 * r["high"],
                     "n": r["callable"], "raw": round(100 * r["raw"], 2)})
        tab.append([r["group"], r["carriers"], r["callable"], round(100 * r["raw"], 2),
                    round(100 * r["shrunk"], 2), f"{100 * r['low']:.1f} to {100 * r['high']:.1f}"])
    if len(rows) < 2:
        return insufficient(pid, title, len(rows), 2, f"fewer than two groups can be shown without a cell below k={S.k}", cap)
    spread = "more than sampling noise" if got["lrt_p"] < 0.05 else "no more than sampling noise"
    note = (f"Grouped by {label}: {got['groups']} group(s), pooled share {100 * got['pooled']:.1f}%. The spread between them is {spread} "
            f"(likelihood-ratio p = {got['lrt_p']:.3g}); the share of the spread that survives as real difference is {100 * got['icc']:.0f}%. "
            "The observed x/n is in the table beside every pooled value, and a group whose own count is withheld has its pooled value withheld "
            "too. Pooling is for reading the pattern across groups; it is not a statement about any one of them, and it is exploratory.")
    return ok(pid, title, cap, type="dotwhisker", rows=rows, unit="% of readable genomes (pooled)",
              table=table_of(["Group", "Carriers", "Readable genomes", "Observed %", "Pooled %", "95% credible interval"], tab),
              grouping=label, icc=round(got["icc"], 4), lrt_p=got["lrt_p"], note=note)


def p_signal(S):
    """B3: is a marker clustered on the tree, or scattered across it?"""
    from .. import signal
    pid, title = "amr_signal", "Did this change arise once, or again and again?"
    cap = ("For each marker, how clustered its carriers are on the tree, against two simulated worlds: one where "
           "the carriers are labelled at random, and one where the change arose once and was inherited.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    tree, segment = "", ""
    for seg in S.R.segments:
        text = S.R.text(f"07_phylo/{seg}.treefile", 2_000_000)
        if text and "(" in text:
            tree, segment = text, seg
            break
    if not tree:
        return not_assessed(pid, title, "needs a tree for a segment (07_phylo/<segment>.treefile) to measure clustering against",
                            "step: alignment and tree", cap)
    # Tree tips are written as "sample|segment"; the screen keys on the sample alone. Matching them by the
    # whole string silently finds nothing, which reads as "no marker could be tested" rather than as a bug.
    import re as _re
    tip_names = set(_re.findall(r"[(,]\s*([^(),:;]+)", tree))
    by_sample = {}
    for name in tip_names:
        by_sample.setdefault(name.split("|")[0].strip(), name.strip())
    markers = {}
    for r in S.sites:
        marker, sample, state = r.get("marker_id"), r.get("sample"), r.get("state")
        tip = by_sample.get(str(sample or "").strip())
        if not marker or not tip:
            continue
        per = markers.setdefault(marker, {})
        per[tip] = None if state == "uncallable" else state in ("marker_alt", "variant", "other_variant")
    if not markers:
        return insufficient(pid, title, 0, 1, "no screened sample matches a tip of the tree, so clustering cannot be "
                            "measured; the tree and the screen may come from different runs", cap)
    got = signal.run({"tree": tree, "markers": markers}, {"simulations": 500, "min_per_state": S.k})
    if got["status"] != "ok":
        return insufficient(pid, title, 0, S.k, got.get("need", "no marker could be tested on this tree"), cap)
    rows = []
    for r in got["rows"]:
        if r["status"] != "ok":
            rows.append([r["marker"], r.get("carriers", ""), r.get("others", ""), "", "", "", r.get("need", "")])
            continue
        rows.append([r["marker"], r["carriers"], r["others"], r["d"], r["p_random"], r["p_brownian"], r["reading"]])
    tested = [r for r in got["rows"] if r["status"] == "ok"]
    note = (f"Measured on the {segment} tree over {len(tested)} marker(s) that could be tested. D near 1 means the "
            "carriers are as scattered as random labelling, which fits a change arising more than once; D near 0 means "
            "as clustered as descent alone would produce, which fits one change spreading. The two p-values are against "
            "those two worlds, and D is only meaningful because both are reported. "
            "This is about where the change sits on the tree, not about a drug, and not about whether it does anything. "
            "Exploratory.")
    return ok(pid, title, cap, type="table",
              table=table_of(["Marker", "Carriers", "Non-carriers", "D", "p (vs random)", "p (vs descent)", "Reading"], rows),
              segment=segment, note=note)


def p_cooccur(S):
    """A7: do two markers travel together beyond what descent explains?"""
    pid, title = "amr_cooccur", "Do these changes travel together?"
    cap = ("For every pair of markers, how often they are carried by the same genome, tested against a null that "
           "shuffles carriers within clades so shared ancestry is not counted as association.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    from .. import cooccur

    states = {}
    for r in S.sites:
        marker, sample, state = r.get("marker_id"), r.get("sample"), r.get("state")
        if not marker or not sample:
            continue
        per = states.setdefault(marker, {})
        if state == "uncallable":
            per[sample] = None
        else:
            per[sample] = state in ("marker_alt", "variant", "other_variant")
    tree = ""
    for seg in S.R.segments:
        text = S.R.text(f"07_phylo/{seg}.treefile", 2_000_000)
        if text and "(" in text:
            tree = text
            break
    got = cooccur.run({"states": states, "tree": tree or None}, {"min_carriers": S.k})
    if got["status"] != "ok":
        return insufficient(pid, title, got.get("markers", 0), 2, got["need"], cap)
    rows = []
    for r in got["pairs"]:
        # A cell between 1 and k-1 would point at a handful of people, so the 2x2 is withheld unless every
        # cell is safe; the test itself is still reported, since it is computed from counts not shown.
        cells = [r["both"], r["a_only"], r["b_only"], r["neither"]]
        safe = all(c == 0 or c >= S.k for c in cells)
        rows.append([r["marker_a"], r["marker_b"], r["n"],
                     (r["both"] if safe else f"<{S.k}"), (r["a_only"] if safe else f"<{S.k}"),
                     (r["b_only"] if safe else f"<{S.k}"), r["phi"],
                     round(r["p_naive"], 4), round(r["p_permutation"], 4), round(r["q_permutation"], 4)])
    note = ("Genomes are related, so two changes that arose once in the same lineage are carried by the same "
            "descendants; a test that treats genomes as independent calls that an association. ")
    if got["tree_aware"]:
        note += (f"The permutation here shuffles carriers within {got['clades']} clade(s) of the tree, so what "
                 "survives it is association beyond what descent explains. Read the permutation p, not the naive one. ")
    else:
        note += (f"No tree-aware null could be built ({got['tree_note']}), so only the naive test is shown and it "
                 "cannot separate association from shared ancestry. Read it as a description of who carries what. ")
    note += f"Counts below k={S.k} are withheld. Exploratory, and nothing here is about a drug."
    return ok(pid, title, cap, type="table",
              table=table_of(["Marker A", "Marker B", "Genomes reading both", "Both", "A only", "B only",
                              "Correlation", "p (naive)", "p (tree-aware)", "q (tree-aware)"], rows),
              tree_aware=got["tree_aware"], clades=got["clades"], note=note)


def p_targets(S):
    pid, title = "amr_targets", "Targets, regions and the tables they came from"
    cap = "What was screened, in which numbering, and which file and source each row came from."
    if not S.has_inputs:
        return not_assessed(pid, title, NEED_MARKERS, "setting: resistance_markers", cap)
    rows = []
    for tid, t in sorted(S.targets.items()):
        rows.append([tid, t.get("gene", ""), t.get("segment", ""), t.get("numbering", ""), t.get("length", ""), t.get("accession", ""), str(t.get("source", ""))[:120]])
    files = S.status.get("inputs", {})
    file_rows = [[name, rec.get("file", ""), rec.get("sha256", ""), rec.get("bytes", "")] for name, rec in sorted(files.items())]
    problems = S.status.get("problems", [])
    return ok(pid, title, cap, type="amr_inputs", table=table_of(["Target", "Gene or product", "Segment", "Numbering", "Protein length", "Accession", "Source"], rows),
              files=table_of(["Table", "File", "Checksum", "Bytes"], file_rows),
              problems=table_of(["Table", "Line", "Problem", "What it says"], [[p.get("table", ""), p.get("line", ""), p.get("code", ""), p.get("message", "")] for p in problems[:50]]),
              note="Positions are read in the numbering each target states; nothing is renumbered here. Rows without a source were rejected when the tables were read and are listed as problems."
                   + (f" {len(problems)} problem(s) were reported." if problems else ""))


def p_track(S):
    """The signature figure: each target protein with its regions, its markers, and how much of it could be read.

    Three layers on one residue axis, all computed here: the protein with its annotated regions, a lollipop per
    marker (carriers over readable genomes, with a Wilson interval), and the readable fraction per residue.
    The third layer is what keeps the first two honest: a stretch nobody could read must not look conserved.
    """
    pid, title = "amr_track", "Where the markers sit on each target protein"
    cap = ("Each target protein on its own residue axis: annotated regions above, one lollipop per marker (carriers over readable genomes, with a 95% interval), "
           "and the readable fraction underneath, hatched where fewer than half the genomes could read it.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    track_rows = S.R.tsv("30_amr/amr_track.tsv")
    by_target: dict = defaultdict(list)
    for r in track_rows:
        by_target[r.get("target_id", "")].append(r)
    charts, tab = [], []
    for tid, target in sorted(S.targets.items()):
        length = int(C.num(target.get("length")) or 0)
        if not length:
            continue
        regions = [{"name": r.get("region_name", ""), "start": int(C.num(r.get("start")) or 0), "end": int(C.num(r.get("end")) or 0), "kind": r.get("kind", "other")}
                   for r in S.status.get("regions", []) if r.get("target_id") == tid]
        markers = []
        for mid, m in sorted(S.markers.items(), key=lambda x: x[1].get("position", 0)):
            if m.get("target_id") != tid:
                continue
            sites = S.callable_rows(mid)
            total = len(sites)
            carrying = sum(1 for r in sites if r.get("state") in ("marker_alt", "variant"))
            masked = bool(carrying) and (carrying < S.k or total - carrying < S.k)
            lo, hi = _wilson(carrying, total) if total and not masked else (None, None)
            markers.append({"marker_id": mid, "position": int(C.num(m.get("position")) or 0),
                            "drug": m.get("drug", ""), "effect": m.get("effect", ""), "evidence": m.get("evidence", ""),
                            "sources": "; ".join(m.get("sources", []))[:160],
                            "callable": total, "carriers": (None if masked else carrying),
                            "masked": masked, "k": S.k,
                            "share": (None if masked or not total else round(100 * carrying / total, 2)),
                            "lo": (None if lo is None else round(100 * lo, 2)), "hi": (None if hi is None else round(100 * hi, 2)),
                            "enough": total >= MIN_GENOMES})
            tab.append([tid, mid, markers[-1]["position"], m.get("drug", ""), m.get("evidence", ""), total,
                        ("<%d" % S.k) if masked else carrying, "" if markers[-1]["share"] is None else markers[-1]["share"]])
        rows = sorted((r for r in by_target.get(tid, [])), key=lambda r: int(C.num(r.get("position")) or 0))
        genomes = max([int(C.num(r.get("n_callable")) or 0) for r in rows] or [0])
        readable = [{"position": int(C.num(r.get("position")) or 0),
                     "callable": round((int(C.num(r.get("n_callable")) or 0) / genomes) if genomes else 0, 4),
                     "entropy": C.num(r.get("entropy_bits")) or 0.0,
                     "variants": int(C.num(r.get("n_variant")) or 0)} for r in rows]
        charts.append({"target_id": tid, "gene": target.get("gene", ""), "segment": target.get("segment", ""),
                       "length": length, "numbering": target.get("numbering", "reference"), "accession": target.get("accession", ""),
                       "regions": regions, "markers": markers, "readable": readable, "genomes": genomes})
    if not charts:
        return insufficient(pid, title, 0, 1, "no target has a protein length recorded, so nothing can be drawn to scale", cap)
    covered = sum(len(c["readable"]) for c in charts)
    return ok(pid, title, cap, type="amr_track", charts=charts,
              table=table_of(["Target", "Marker", "Position", "Drug", "Evidence", "Readable genomes", "Carriers", "Share %"], tab),
              note=(f"{covered} residue(s) carry a readable-fraction value; a residue outside the screened regions has none and is drawn empty rather than as zero. "
                    f"A carrier count between 1 and k-1 (k={S.k}) is withheld and its lollipop is drawn hollow. A marker with fewer than {MIN_GENOMES} readable genomes "
                    "carries no interval. Region blocks are drawn from the supplied table and their colour says which kind they are, never that they matter."))


def _holm(ps: list) -> list:
    """Holm-adjusted p-values, in the order given. Comparing several markers at once needs it or nothing does."""
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    out, running, m = [None] * len(ps), 0.0, len(ps)
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (m - rank) * ps[i]))
        out[i] = round(running, 4)
    return out


def _grid(S, how: str) -> dict:
    """Carriers over readable genomes for every marker in every group of one grouping.

    All three views the panel offers (the share itself, the share rescaled within a marker, and the marker's
    rank among the groups) are computed here, so switching view cannot change which cells are shown. A cell is
    shown only where the carriers and the non-carriers both clear k, or where nobody carried it.
    """
    cells: dict = defaultdict(lambda: defaultdict(lambda: [0, 0]))     # marker -> group -> [carriers, callable]
    for row in S.sites:
        if row.get("state") not in ("reference", "variant", "marker_alt", "other_variant", "deletion"):
            continue
        group = S.group_of(row.get("sample"), how)
        if not group or group in ("Unknown", "Unassigned"):
            continue
        cell = cells[row.get("marker_id")][group]
        cell[1] += 1
        cell[0] += int(row.get("state") in ("marker_alt", "variant"))
    totals: dict = Counter()
    for by_group in cells.values():
        for group, (_, n) in by_group.items():
            totals[group] += n
    groups = [g for g, _ in sorted(totals.items(), key=lambda kv: -kv[1]) if any(by[g][1] >= S.k for by in cells.values())][:8]
    rows, masked = [], 0
    for mid in sorted(cells, key=lambda m: (S.markers.get(m, {}).get("target_id", ""), S.markers.get(m, {}).get("position", 0))):
        line, raw = [], []
        for g in groups:
            carriers, callable_n = cells[mid][g]
            if callable_n < max(S.k, MIN_GENOMES):
                line.append({"text": "", "value": None, "state": "insufficient", "n": callable_n})
            elif carriers and (carriers < S.k or callable_n - carriers < S.k):
                masked += 1
                line.append({"text": f"<{S.k}", "value": None, "state": "masked", "n": callable_n})
            else:
                share = round(100 * carriers / callable_n, 2)
                raw.append(share)                                  # the rounded value, so the rescaled view reaches exactly 100
                line.append({"text": f"{carriers}/{callable_n}", "value": share, "state": "ok", "n": callable_n, "carriers": carriers})
        if not any(c["state"] == "ok" for c in line):
            continue
        top = max(raw) if raw else 0
        ranked = sorted({c["value"] for c in line if c["value"] is not None}, reverse=True)
        for c in line:
            # Rescaled within the marker, and the group's rank among the groups shown for it. A marker whose
            # cells are all withheld stays neutral in every view rather than reading as zero.
            c["scaled"] = None if c["value"] is None else (round(100 * c["value"] / top, 2) if top else 0.0)
            c["rank"] = None if c["value"] is None else ranked.index(c["value"]) + 1
        rows.append({"marker_id": mid, "label": f"{S.markers.get(mid, {}).get('target_id', '')} {S.markers.get(mid, {}).get('position', '')} ({mid})",
                     "evidence": S.markers.get(mid, {}).get("evidence", ""), "cells": line})
    return {"groups": groups, "rows": rows, "masked": masked, "ranks": len(groups)}


def _compare(S, how: str) -> dict:
    """The two largest groups of a grouping, compared marker by marker with Fisher's exact test and Holm.

    Two groups only, and only where both sides clear k. Comparing more than two groups, or adjusting for
    anything, is outside what this data can carry: the panel says so rather than fitting a model.
    """
    from .. import stats
    got = _grid(S, how)
    if len(got["groups"]) < 2:
        return {}
    a, b = got["groups"][0], got["groups"][1]
    rows, ps = [], []
    for r in got["rows"]:
        ca, cb = r["cells"][0], r["cells"][1]
        if ca["state"] != "ok" or cb["state"] != "ok":
            continue
        fe = stats.fisher_exact(ca["carriers"], ca["n"] - ca["carriers"], cb["carriers"], cb["n"] - cb["carriers"])
        rows.append({"marker_id": r["marker_id"], "label": r["label"], "evidence": r["evidence"],
                     "a": f"{ca['carriers']}/{ca['n']}", "b": f"{cb['carriers']}/{cb['n']}",
                     "share_a": ca["value"], "share_b": cb["value"], "p": round(float(fe["p"]), 4)})
        ps.append(float(fe["p"]))
    if not rows:
        return {}
    for r, q in zip(rows, _holm(ps)):
        r["holm"] = q
    return {"groups": [a, b], "rows": rows, "label": {"state": "place", "period": "quarter", "lineage": "lineage"}.get(how, how)}


def p_grid(S):
    """Panel 3's grid: which markers vary where, with the comparison that is honest at this size."""
    pid, title = "amr_grid", "Each marker against each group"
    cap = ("Carriers over readable genomes for every marker in every group, as the share itself, rescaled within a marker, or ranked among the groups. "
           "A cell is shown only where carriers and non-carriers both reach k; a group too small to assess is left empty, not drawn as zero.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    grids = {}
    for how, label in (("state", "Place"), ("period", "Quarter"), ("lineage", "Lineage")):
        got = _grid(S, how)
        if got["rows"] and len(got["groups"]) >= 2:
            grids[how] = dict(got, label=label)
    if not grids:
        return insufficient(pid, title, 0, 2, f"no grouping has two groups with at least k={S.k} readable genomes at the same marker", cap)
    compare = {}
    for how in grids:
        got = _compare(S, how)
        if got:
            compare[how] = got
    first = grids[next(iter(grids))]
    tab = [[r["label"], r["evidence"]] + [c["text"] or "not assessed" for c in r["cells"]] for r in first["rows"]]
    return ok(pid, title, cap, type="amr_grid", grids=grids, compare=compare, start=next(iter(grids)),
              table=table_of(["Marker", "Evidence"] + first["groups"], tab),
              note=(f"Switching the view never changes which cells are shown: all three are computed from the same counts. "
                    f"{first['masked']} cell(s) in the first view are withheld because the carriers or the non-carriers number fewer than k={S.k}. "
                    f"A group needs {MIN_GENOMES} readable genomes at a marker before it is assessed at all. "
                    "A difference between groups here describes the genomes that were sequenced, which follow sampling effort. "
                    + ("The two largest groups are compared marker by marker with Fisher's exact test, Holm-adjusted across the markers shown; it is exploratory, "
                       "and no model adjusts for anything." if compare else "No two groups are large enough on both sides to compare.")))


def p_regions(S):
    pid, title = "amr_regions", "Variation inside the target regions"
    cap = "Every residue of the screened regions where a readable genome differed from the reference, whether or not it is in the marker table."
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    if not S.regions:
        return insufficient(pid, title, 0, 1, "no readable genome differed from the reference inside the screened regions", cap)
    rows, hidden = [], 0
    for r in S.regions:
        n_callable = int(C.num(r.get("n_callable")) or 0)
        alt_n = int(C.num(r.get("alt_n")) or 0)
        if n_callable < MIN_GENOMES:
            hidden += 1
            continue
        if alt_n < S.k or n_callable - alt_n < S.k:
            hidden += 1
            continue
        lo, hi = _wilson(alt_n, n_callable)
        rows.append([r.get("target_id", ""), r.get("region", ""), int(C.num(r.get("position")) or 0), r.get("ref_aa", ""), r.get("alt_aa", ""),
                     alt_n, n_callable, round(100 * alt_n / n_callable, 2), f"{100 * lo:.1f} to {100 * hi:.1f}",
                     "yes" if str(r.get("known_marker", "")).strip() in ("1", "True", "true") else "no", C.num(r.get("entropy_bits"))])
    if not rows:
        return insufficient(pid, title, 0, S.k, f"every observed difference sits below k={S.k} carriers or in a region with fewer than {MIN_GENOMES} readable genomes", cap)
    rows.sort(key=lambda x: -x[5])
    return ok(pid, title, cap, type="table", table=table_of(["Target", "Region", "Position", "Reference", "Seen", "Genomes with it", "Readable genomes", "Share %", "95% interval", "In the marker table", "Entropy (bits)"], rows),
              note=f"{hidden} site(s) are withheld because they sit below k={S.k} or in a region with fewer than {MIN_GENOMES} readable genomes. "
                   "A difference from the reference is not a resistance marker: it is a position worth asking about.")


def p_novel(S):
    """Panel 4: what varies inside the target regions, including the substitutions nobody listed.

    Three things on one axis: how varied each residue is (entropy), how much of it could be read, and what the
    residues actually are at a site worth opening. A residue that could not be read is drawn as unread, never
    as agreement with the reference, because a stretch nobody sequenced must not read as conserved.
    """
    pid, title = "amr_novel", "Variation across the target regions"
    cap = ("Per residue of the screened regions: how varied it is among the genomes that could read it, and how many could. "
           "Open a site to see which residues were seen there, including substitutions that are not in the marker table.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    track = S.R.tsv("30_amr/amr_track.tsv")
    if not track:
        return not_assessed(pid, title, "needs the per-residue track the screen writes (30_amr/amr_track.tsv); re-run the antiviral target-site step",
                            "step: antiviral target sites (30_amr)", cap)
    alts: dict = defaultdict(lambda: defaultdict(int))             # (target, position) -> residue -> genomes
    region_of: dict = {}
    for r in S.regions:
        key = (r.get("target_id", ""), int(C.num(r.get("position")) or 0))
        alt = str(r.get("alt_aa", "")).strip()
        if alt:
            alts[key][alt] += int(C.num(r.get("alt_n")) or 0)
        if r.get("region"):
            region_of[key] = r["region"]
    # Region membership comes from the region table's own bounds, so a residue inside a region belongs to it
    # whether or not anything varied there. Taking it from the variant rows would place only variable sites.
    bounds = [(r.get("target_id", ""), str(r.get("region_name", "")), int(C.num(r.get("start")) or 0), int(C.num(r.get("end")) or 0))
              for r in S.status.get("regions", [])]
    charts, novel_rows, region_rows = [], [], []
    for tid, target in sorted(S.targets.items()):
        rows = [r for r in track if r.get("target_id") == tid]
        if not rows:
            continue
        genomes = max([int(C.num(r.get("n_callable")) or 0) for r in rows] or [0])
        sites, by_region = [], defaultdict(list)
        for r in rows:
            pos = int(C.num(r.get("position")) or 0)
            callable_n = int(C.num(r.get("n_callable")) or 0)
            variants = int(C.num(r.get("n_variant")) or 0)
            ref_aa = str(r.get("ref_aa", "")).strip()
            composition, hidden = [], 0
            for residue, n in sorted(alts.get((tid, pos), {}).items(), key=lambda kv: -kv[1]):
                if n < S.k:
                    hidden += n                                    # a residue carried by fewer than k genomes is pooled, never named
                    continue
                composition.append({"residue": residue, "n": n, "reference": False})
            ref_n = callable_n - variants
            if ref_n >= S.k or ref_n == 0:
                composition.insert(0, {"residue": ref_aa, "n": ref_n, "reference": True})
            elif ref_n:
                hidden += ref_n
            if hidden:
                composition.append({"residue": "other", "n": hidden, "reference": False, "pooled": True})
            site = {"position": pos, "ref_aa": ref_aa, "callable": callable_n, "variants": variants,
                    "entropy": C.num(r.get("entropy_bits")) or 0.0,
                    "readable": round(callable_n / genomes, 4) if genomes else 0.0,
                    "conservation": round((callable_n - variants) / callable_n, 4) if callable_n else None,
                    "known_marker": str(r.get("known_marker", "")).strip() in ("1", "True", "true"),
                    "region": region_of.get((tid, pos)) or next((name for t, name, a, b in bounds if t == tid and a <= pos <= b), ""),
                    "composition": composition,
                    "assessed": callable_n >= MIN_GENOMES}
            sites.append(site)
            if site["region"]:
                by_region[site["region"]].append(site)
            if variants and not site["known_marker"] and site["assessed"]:
                for part in composition:
                    if part.get("reference") or part.get("pooled"):
                        continue
                    novel_rows.append([tid, pos, ref_aa, part["residue"], callable_n, part["n"],
                                       round(100 * part["n"] / callable_n, 2), round(site["entropy"], 3), site["region"] or "", "no"])
        charts.append({"target_id": tid, "gene": target.get("gene", ""), "length": int(C.num(target.get("length")) or 0),
                       "numbering": target.get("numbering", "reference"), "genomes": genomes, "sites": sites})
        for name, group in sorted(by_region.items()):
            assessed = [x for x in group if x["assessed"]]
            if len(assessed) < MIN_GENOMES:
                region_rows.append([tid, name, len(group), "too few readable residues to summarise", "", "", ""])
                continue
            variable = sum(1 for x in assessed if x["variants"])
            mean_entropy = sum(x["entropy"] for x in assessed) / len(assessed)
            region_rows.append([tid, name, len(group), len(assessed), variable,
                                round(mean_entropy, 3),
                                round(100 * sum(x["readable"] for x in assessed) / len(assessed), 1)])
    if not charts:
        return insufficient(pid, title, 0, 1, "no target has a readable residue to describe", cap)
    novel_rows.sort(key=lambda r: -r[5])
    return ok(pid, title, cap, type="amr_novel", charts=charts,
              table=table_of(["Target", "Position", "Reference", "Seen instead", "Readable genomes", "Genomes with it", "Share %", "Entropy (bits)", "Region", "In the marker table"], novel_rows),
              regions_table=table_of(["Target", "Region", "Residues", "Readable residues", "Residues that vary", "Mean entropy (bits)", "Mean readable %"], region_rows),
              note=(f"A residue carried by fewer than k={S.k} genomes is pooled as 'other' and never named, so a site can show fewer residues than were seen. "
                    f"A site with fewer than {MIN_GENOMES} readable genomes is drawn as unread rather than as conserved, and is left out of the ranking and the "
                    "region summary. Entropy depends on how many genomes could be read: it falls when fewer can. A substitution listed here is an observation, "
                    "not evidence that it changes what a drug does."))


def _detection_power(depths, freqs, min_reads: int = 3) -> list:
    """How often a minority allele at a given frequency would be seen at all, at a given depth.

    Pure arithmetic on the binomial: the chance of seeing at least `min_reads` supporting reads. It uses no
    sample data, so it is safe to show whatever the run holds, and it is the honest answer to "we saw nothing":
    at shallow depth, nothing is what you would expect to see.
    """
    out = []
    for freq in freqs:
        row = {"freq": freq, "points": []}
        for depth in depths:
            miss = 0.0
            term = (1 - freq) ** depth
            for k_ in range(min_reads):
                if k_:
                    term = term * (depth - k_ + 1) / k_ * freq / (1 - freq) if freq < 1 else 0.0
                miss += term
            row["points"].append({"depth": depth, "power": round(max(0.0, min(1.0, 1 - miss)), 4)})
        out.append(row)
    return out


def p_minor(S):
    """Panel 5: what was seen below the consensus, and how much of the run could be looked at at all."""
    pid, title = "amr_minor", "Minority variants at the marker sites"
    cap = ("What was seen below the consensus at the marker sites, and how much of the run had the depth to look. "
           "Frequencies are shown as aggregate bins, never as one point per sample.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    gate_depth = int(C.num(S.R.params.get("amr_minor_min_depth")) or 100)
    gate_af = float(C.num(S.R.params.get("amr_minor_min_af")) or 0.03)
    power = _detection_power([25, 50, 100, 200, 400, 800, 1600], [0.01, 0.02, 0.05, 0.10])
    ribavirin = sum(1 for r in S.R.table if not C.blank(r.get("ribavirin")) or not C.blank(r.get("treatment")))
    context = {"gate_depth": gate_depth, "gate_af": gate_af, "ribavirin_recorded": ribavirin, "samples": len(S.R.table)}
    if not S.minor:
        panel = not_assessed(pid, title, "needs the within-host variant table from the evolution step, and the antiviral target-site step run with it "
                                         "(setting: resistance_use_isnv)", "step: within-host variants", cap)
        panel["power"] = power                                     # the detection curves need no sample data, so they show anyway
        panel["context"] = context
        return panel
    yes = lambda v: str(v).strip() in ("1", "True", "true")         # noqa: E731
    assessable = [r for r in S.minor if yes(r.get("assessable"))]
    passing = [r for r in assessable if yes(r.get("passes_gates"))]
    # A. the frequency distribution, in bins, per marker
    bins = [(0.0, 0.03), (0.03, 0.05), (0.05, 0.10), (0.10, 0.20), (0.20, 0.35), (0.35, 0.50)]
    labels = ["under 3%", "3-5%", "5-10%", "10-20%", "20-35%", "35-50%"]
    dist, hidden_bins = [], 0
    for mid in sorted({r.get("marker_id") for r in passing}):
        counts = []
        for lo, hi in bins:
            n = sum(1 for r in passing if r.get("marker_id") == mid and lo <= float(C.num(r.get("alt_freq")) or 0) < hi)
            if n and n < S.k:
                hidden_bins += 1
                counts.append({"label": labels[bins.index((lo, hi))], "n": None, "masked": True})
            else:
                counts.append({"label": labels[bins.index((lo, hi))], "n": n, "masked": False})
        samples = len({r.get("sample") for r in assessable if r.get("marker_id") == mid})
        dist.append({"marker_id": mid, "bins": counts, "assessable_samples": samples})
    # B. who could be looked at at all
    all_samples = {r["sample_id"] for r in S.R.table}
    seen = {r.get("sample") for r in S.minor}
    deep = {r.get("sample") for r in assessable}
    coverage = [{"label": "Deep enough to assess", "n": len(deep)},
                {"label": "Below the depth gate", "n": len(seen - deep)},
                {"label": "No within-host reading at a marker", "n": len(all_samples - seen)}]
    coverage = [c for c in coverage if c["n"] == 0 or c["n"] >= S.k]
    # C. depth against frequency, as a grid of counts
    depth_bins = [(0, 100), (100, 250), (250, 500), (500, 10 ** 9)]
    depth_labels = ["under 100", "100-249", "250-499", "500+"]
    grid, hidden_cells = [], 0
    for (dlo, dhi), dlabel in zip(depth_bins, depth_labels):
        line = []
        for (flo, fhi), flabel in zip(bins, labels):
            n = sum(1 for r in S.minor
                    if dlo <= float(C.num(r.get("depth")) or 0) < dhi and flo <= float(C.num(r.get("alt_freq")) or 0) < fhi)
            if n and n < S.k:
                hidden_cells += 1
                line.append({"text": f"<{S.k}", "value": None})
            else:
                line.append({"text": str(n) if n else "", "value": n})
        grid.append({"label": dlabel, "cells": line})
    # D. the strand and status gates
    status_counts = Counter(str(r.get("status", "")).strip() or "not recorded" for r in S.minor)
    reasons = Counter(str(r.get("reason", "")).strip() for r in S.minor if str(r.get("reason", "")).strip())
    gates = [[k_, C.mask(v, S.k)] for k_, v in status_counts.most_common()] + \
            [["excluded: " + k_, C.mask(v, S.k)] for k_, v in reasons.most_common()]
    mapping = (S.status.get("minority_mapping") or {})
    outside = int(C.num(mapping.get("outside_target")) or 0)
    seen_rows = int(C.num(mapping.get("rows_seen")) or 0)
    frame = ""
    if seen_rows and outside > seen_rows / 2:
        frame = (f"Most within-host variant rows ({outside} of {seen_rows}) fell outside every target gene, so the variant table and the consensus may not share "
                 "coordinates. Read this panel as unverified until that is checked. ")
    tab = [[d["marker_id"], d["assessable_samples"]] + [("<%d" % S.k) if b["masked"] else b["n"] for b in d["bins"]] for d in dist]
    note = (frame + f"{len(assessable)} of {len(S.minor)} readings had the depth to assess ({gate_depth}x or more), and {len(passing)} also cleared the "
            f"frequency and strand gates. A site below the depth gate is not assessable, which is not the same as no minority variant: the curves show what "
            f"a given depth could have detected at all. {hidden_bins + hidden_cells} cell(s) are withheld because they hold fewer than k={S.k} readings. "
            "Capture and amplification distort within-host frequencies, and the consensus caller rarely reports alleles in the lowest few percent, so absence "
            "here is not evidence of absence."
            + (f" Treatment or ribavirin exposure is recorded for {ribavirin} of {len(S.R.table)} sample(s); nothing here infers exposure from sequence."
               if ribavirin else " No treatment or ribavirin exposure is recorded in this run, and nothing here infers it from sequence."))
    if not dist and not any(c["n"] for c in coverage):
        return insufficient(pid, title, len(passing), S.k, "no marker site has enough readings to describe without showing a small cell", cap)
    return ok(pid, title, cap, type="amr_minor", distribution=dist, bin_labels=labels, coverage=coverage, grid=grid,
              depth_labels=depth_labels, gates=table_of(["Gate or reason", "Readings"], gates), power=power, context=context,
              table=table_of(["Marker", "Samples deep enough"] + labels, tab), note=note)


def p_spread(S):
    """Panel 6: how the variation sits across lineages, and how many separate origins the tree needs."""
    pid, title = "amr_spread", "How the variation sits across lineages"
    cap = ("Carriers over readable genomes in each lineage, and, where a tree exists, how many carriers each marker has against the fewest separate "
           "origins that explain them. Many carriers from few origins is consistent with one change spreading; as many origins as carriers is consistent "
           "with the change arising again and again.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    lineages = _grid(S, "lineage")
    rows, tab = [], []
    for row in lineages["rows"]:
        for cell, group in zip(row["cells"], lineages["groups"]):
            if cell["state"] != "ok":
                continue
            lo, hi = _wilson(cell["carriers"], cell["n"])
            rows.append({"label": f"{row['marker_id']} · {group}", "marker_id": row["marker_id"], "lineage": group,
                         "value": cell["value"], "lo": round(100 * lo, 2), "hi": round(100 * hi, 2),
                         "n": cell["n"], "hits": cell["carriers"]})
            tab.append([row["marker_id"], group, cell["carriers"], cell["n"], cell["value"], round(100 * lo, 1), round(100 * hi, 1)])
    origins_rows = S.R.tsv("30_amr/amr_origins.tsv")
    dumbbell, waiting = [], []
    for r in origins_rows:
        mid = r.get("marker_id", "")
        carriers = int(C.num(r.get("carriers")) or 0)
        tips = int(C.num(r.get("tips")) or 0)
        m = C.num(r.get("origins"))
        if r.get("note") or m is None:
            waiting.append([mid, tips, r.get("note") or "no origin count"])
            continue
        if carriers and carriers < S.k:
            waiting.append([mid, tips, f"fewer than k={S.k} carriers on the tree: withheld"])
            continue
        if not carriers:
            waiting.append([mid, tips, "no readable tip carries it"])
            continue
        dumbbell.append({"marker_id": mid, "carriers": carriers, "origins": int(m), "tips": tips,
                         "ratio": round(carriers / m, 2) if m else None,
                         "reading": ("consistent with one change spreading" if m and carriers / m >= 3 else
                                     "consistent with the change arising repeatedly" if m and carriers / m <= 1.5 else "mixed")})
    if not rows and not dumbbell:
        need = "needs a lineage for the genomes, or a tree for the segment (07_phylo) and the antiviral target-site step run with it"
        return not_assessed(pid, title, need, "step: alignment and tree", cap)
    note = (f"Lineage shares are carriers over readable genomes in that lineage, with Wilson 95% intervals; a lineage is shown only where carriers and "
            f"non-carriers both reach k={S.k}. "
            + (f"Origins are counted by parsimony on the tree of {origins_rows[0].get('tips', '?')} readable tip(s): a tip nobody could read takes no part, "
               "and where the reconstruction cannot choose it prefers the non-carrier state rather than deciding the ancestor already carried the change. "
               if dumbbell else "")
            + (f"{len(waiting)} marker(s) carry no origin count yet. " if waiting else "")
            + "An origin is a change along a branch of one tree. It is not a transmission event, and nothing here says one case infected another.")
    return ok(pid, title, cap, type="amr_spread", rows=rows, dumbbell=dumbbell,
              waiting=table_of(["Marker", "Readable tips", "Why there is no count"], waiting) if waiting else None,
              table=table_of(["Marker", "Lineage", "Carriers", "Readable genomes", "Share %", "Low", "High"], tab),
              origins_table=table_of(["Marker", "Carriers", "Fewest origins", "Carriers per origin", "Readable tips", "Consistent with"],
                                     [[d["marker_id"], d["carriers"], d["origins"], d["ratio"], d["tips"], d["reading"]] for d in dumbbell]),
              note=note)


def p_spacetime(S):
    """Panel 7: when and where each marker was seen, over the genomes that could be read there."""
    pid, title = "amr_spacetime", "When and where each marker was seen"
    cap = ("Carrier share by quarter and by place for one marker at a time, over the genomes that could be read there. "
           "A place or quarter without enough readable genomes is marked not shown, never drawn as zero.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    by_place = _grid(S, "state")
    by_quarter = _grid(S, "period")
    if not by_place["rows"] and not by_quarter["rows"]:
        return not_assessed(pid, title, "needs a state and a collection date for the sequenced samples", "sample metadata", cap)
    def _series(grid, groups_label):
        out = {}
        for row in grid["rows"]:
            points = []
            for cell, group in zip(row["cells"], grid["groups"]):
                if cell["state"] == "ok":
                    lo, hi = _wilson(cell["carriers"], cell["n"])
                    points.append({"group": group, "value": cell["value"], "lo": round(100 * lo, 2), "hi": round(100 * hi, 2),
                                   "carriers": cell["carriers"], "n": cell["n"], "state": "ok"})
                else:
                    points.append({"group": group, "value": None, "n": cell["n"],
                                   "state": cell["state"], "label": "not shown" if cell["state"] == "masked" else "too few readable genomes"})
            out[row["marker_id"]] = points
        return out
    quarters = sorted(by_quarter["groups"])
    places = by_place["groups"]
    series_time = _series(by_quarter, "quarter")
    series_place = _series(by_place, "place")
    # The map carries only the places this run actually holds, so the page does not grow by a whole country.
    wanted = {str(p_).strip() for p_ in places}
    boundaries = [b for b in C.nigeria_boundaries() if b["name"] in wanted]
    # Place against quarter, for the marker shown first.
    matrix = {}
    for mid in series_place:
        cells = []
        for place in places:
            line = []
            for quarter in quarters:
                carriers = sum(1 for r in S.sites
                               if r.get("marker_id") == mid and r.get("state") in ("reference", "variant", "marker_alt", "other_variant", "deletion")
                               and S.group_of(r.get("sample"), "state") == place and S.group_of(r.get("sample"), "period") == quarter
                               and r.get("state") in ("marker_alt", "variant"))
                total = sum(1 for r in S.sites
                            if r.get("marker_id") == mid and r.get("state") in ("reference", "variant", "marker_alt", "other_variant", "deletion")
                            and S.group_of(r.get("sample"), "state") == place and S.group_of(r.get("sample"), "period") == quarter)
                if total < max(S.k, MIN_GENOMES):
                    line.append({"text": "", "value": None, "n": total})
                elif carriers and (carriers < S.k or total - carriers < S.k):
                    line.append({"text": f"<{S.k}", "value": None, "n": total})
                else:
                    line.append({"text": f"{carriers}/{total}", "value": round(100 * carriers / total, 2), "n": total})
            cells.append({"place": place, "cells": line})
        matrix[mid] = cells
    markers = sorted(set(series_place) | set(series_time))
    first = markers[0] if markers else ""
    tab = []
    for mid in markers:
        for pt in series_place.get(mid, []):
            tab.append([mid, pt["group"], pt["n"], pt["carriers"] if pt["state"] == "ok" else pt.get("label", "not shown"),
                        pt["value"] if pt["state"] == "ok" else "", f"{pt['lo']} to {pt['hi']}" if pt["state"] == "ok" else ""])
    enough_quarters = len(quarters) >= 4
    note = (f"Each point is carriers over readable genomes in that place or quarter, with a Wilson 95% interval. A group without at least {MIN_GENOMES} readable "
            f"genomes, or whose carriers or non-carriers number fewer than k={S.k}, is marked not shown rather than drawn as zero. "
            + ("" if enough_quarters else f"Only {len(quarters)} quarter(s) qualify, so the trend over time is not drawn: at least four are needed. ")
            + "No trend test is reported. Where and when a marker is seen follows where and when samples were sequenced, which is not the same as where it is.")
    return ok(pid, title, cap, type="amr_spacetime", markers=markers, start=first,
              quarters=quarters, places=places, by_quarter=series_time, by_place=series_place,
              matrix=matrix, boundaries=boundaries, enough_quarters=enough_quarters,
              table=table_of(["Marker", "Place", "Readable genomes", "Carriers", "Share %", "95% interval"], tab), note=note)


def p_treatment(S):
    pid, title = "amr_treatment", "Is the variation treatment-emergent?"
    cap = "Whether this run can say anything about variation appearing under treatment."
    # The names the metadata reader produces (genosuv/metadata.py), with the specification's names as aliases.
    fields = {"exposure to the drug": ("ribavirin", "treatment", "ribavirin_exposure", "drug"),
              "when treatment started": ("treatment_start_date", "treatment_start", "dose_days"),
              "when the sample was taken relative to treatment": ("timepoint", "sample_timepoint", "pre_treatment_sample")}
    present, missing = {}, []
    for label, names in fields.items():
        got = next((n for n in names if any(not C.blank(r.get(n)) for r in S.R.table)), None)
        if got:
            present[label] = got
        else:
            missing.append(f"{label} (any of: {', '.join(names)})")
    if len(present) < 2:
        return not_assessed(pid, title, "needs treatment exposure and sample timing in the sample table: " + "; ".join(missing), "sample metadata", cap)
    timing = present.get("when the sample was taken relative to treatment")
    have = ", ".join(f"{label} ({col})" for label, col in present.items())
    pairs, problems = _treatment_pairs(S, timing)
    needed = max(2 * S.k, 10)
    if len(pairs) < needed:
        return insufficient(pid, title, len(pairs), needed,
                            f"this run records {have}" + (f", but still needs {'; '.join(missing)}" if missing else "") +
                            f"; a before-and-after comparison needs paired samples from the same patient, and this run has {len(pairs)}"
                            + (f" ({problems})" if problems else ""), cap)

    # One row per marker: of the patients sampled before and after, how many changed, and in which direction.
    from ..stats import mcnemar_exact
    rows, raw = [], []
    for marker in sorted(S.markers):
        b = c = both = neither = 0
        for before, after in pairs:
            was = _carrier_state(S, before, marker)
            now = _carrier_state(S, after, marker)
            if was is None or now is None:
                continue                                           # the residue could not be read on one side
            if was and now:
                both += 1
            elif not was and not now:
                neither += 1
            elif now and not was:
                c += 1                                             # gained after treatment started
            else:
                b += 1                                             # lost
        n = both + neither + b + c
        if n < S.k:
            continue
        # The two directions, their total and the p-value are one fact in four shapes: the total minus one
        # direction gives the other, and the exact p inverts to (b, c) once the total is known. So a row is
        # either shown whole or withheld whole. A direction of exactly zero is safe, since it names nobody.
        small = [v for v in (b, c) if 0 < v < S.k]
        if small:
            rows.append([marker, n, f"<{S.k}", f"<{S.k}", (both if (both == 0 or both >= S.k) else f"<{S.k}"),
                         f"<{S.k}", "", ""])
            continue
        got = mcnemar_exact(b, c)
        raw.append((marker, got["p"]))
        rows.append([marker, n, c, b,
                     (both if (both == 0 or both >= S.k) else f"<{S.k}"),
                     got["discordant"], round(got["p"], 4)])
    if not rows:
        return insufficient(pid, title, len(pairs), S.k,
                            f"{len(pairs)} paired patient(s) were found, but no marker could be read on both sides in at least k={S.k} of them", cap)
    adjusted = _holm([p_ for _, p_ in raw]) if raw else []
    tested = [row for row in rows if isinstance(row[-1], (int, float))]
    for row, q in zip(tested, adjusted):
        row.append(round(q, 4))
    for row in rows:
        if len(row) < 8:
            row.append("")
    return ok(pid, title, cap, type="table",
              table=table_of(["Marker", "Paired patients", "Gained after", "Lost after", "Present both times",
                              "Pairs that changed", "p (exact McNemar)", "Holm-adjusted p"], rows),
              table_status_cols=[], pairs=len(pairs),
              note=f"{len(pairs)} patient(s) have a sample from before and a sample from after treatment started, and this run records {have}. "
                   "Only the pairs that changed carry information, so the test is an exact binomial on those; the adjustment is Holm across the markers "
                   "shown. A marker whose two directions cannot both be shown is withheld whole, because the total and the exact p each give the "
                   "withheld direction back. A change after treatment began is a change in time, not a change caused by the drug: these samples were not randomised, the "
                   "second sample is taken because someone decided to take it, and a residue that could not be read on either side is left out of that "
                   f"marker's pairs rather than counted as unchanged. Counts below k={S.k} are withheld.")


def _treatment_pairs(S, timing):
    """[(before_sample, after_sample)] for patients sampled on both sides, and a note about what was dropped.

    A patient is paired only on an identifier the two rows share. Where the sample table carries no patient
    identifier of its own, nothing is paired: guessing that two samples belong to one person is exactly the
    mistake that turns a surveillance table into a clinical claim.
    """
    if not timing:
        return [], ""
    keys = ("patient_id", "case_id", "person_id", "epid", "subject_id")
    key = next((k for k in keys if any(not C.blank(r.get(k)) for r in S.R.table)), None)
    if key is None:
        return [], "the sample table carries no patient identifier, so samples cannot be paired"
    before_words = ("pre", "before", "baseline", "day0", "d0", "t0")
    after_words = ("post", "after", "follow", "day7", "d7", "t1", "on_treatment")
    by_patient = defaultdict(lambda: {"before": [], "after": []})
    unclear = 0
    for r in S.R.table:
        pid_ = str(r.get(key, "") or "").strip()
        when = str(r.get(timing, "") or "").strip().lower().replace("-", "_")
        if not pid_ or not when:
            continue
        if any(w in when for w in before_words):
            by_patient[pid_]["before"].append(r["sample_id"])
        elif any(w in when for w in after_words):
            by_patient[pid_]["after"].append(r["sample_id"])
        else:
            unclear += 1
    pairs = []
    for pid_, got in sorted(by_patient.items()):
        if got["before"] and got["after"]:
            pairs.append((sorted(got["before"])[0], sorted(got["after"])[0]))
    note = f"{unclear} sample(s) had a timing value this panel could not read as before or after" if unclear else ""
    return pairs, note


def _carrier_state(S, sample, marker):
    """True (carries), False (reference) or None (the residue could not be read in that sample)."""
    for r in S.sites:
        if r.get("sample") == sample and r.get("marker_id") == marker:
            state = r.get("state")
            if state in ("marker_alt", "variant", "other_variant"):
                return True
            if state in ("reference", "deletion"):
                return False            # read, and not carrying the listed change
            return None
    return None


def p_bacterial(S):
    pid, title = "amr_bacterial", "Could co-detected bacteria be screened for resistance genes?"
    cap = "A feasibility question only: whether this run holds enough bacterial reads to call resistance genes at all. No gene calls are made."
    rows = S.R.tsv("03_taxonomy/pathogen_calls.tsv")
    if not rows:
        return not_assessed(pid, title, "needs the other-organism screen (03_taxonomy/pathogen_calls.tsv), which needs a Kraken2 database (setting: kraken_db)",
                            "setting: kraken_db", cap)
    need = int(C.num(S.R.params.get("amr_bacterial_min_reads")) or 1_000_000)
    by_org: dict = {}
    for r in rows:
        name = str(r.get("organism") or r.get("name") or r.get("taxon") or "").strip()
        reads = C.num(r.get("reads") or r.get("read_count") or r.get("n_reads"))
        if not name or reads is None:
            continue
        got = by_org.setdefault(name, {"reads": 0.0, "samples": 0})
        got["reads"] += float(reads)
        got["samples"] += 1
    out = []
    for name, got in sorted(by_org.items(), key=lambda kv: -kv[1]["reads"])[:40]:
        if got["samples"] < S.k:
            continue                                               # how many samples carry an organism is a count of people
        out.append([name, int(got["reads"]), got["samples"], "no" if got["reads"] < need else "possibly, with a targeted assay"])
    if not out:
        return insufficient(pid, title, len(by_org), S.k, f"no organism is detected in at least k={S.k} samples with a read count to judge feasibility", cap)
    return ok(pid, title, cap, type="bars", rows=[{"label": r[0], "mean": r[1], "se": None, "n": r[2]} for r in out], unit="reads", ref=need,
              table=table_of(["Organism detected", "Reads", "Samples", "Enough for gene calling?"], out),
              note=f"The line is the read count a targeted assay would need ({need:,} reads, setting amr_bacterial_min_reads). These libraries are made with probe capture for the "
                   f"target pathogen, so bacterial reads are incidental, and an organism found in fewer than k={S.k} samples is not listed. Nothing here identifies a resistance "
                   "gene, and no treatment statement follows from this panel.")


def p_evidence(S):
    """Does the screen read markers in genomes the evidence map says were barely read at all?

    The screen decides for itself whether a residue could be read, from the codon it finds in the consensus.
    The evidence map decides, independently and per nucleotide, how much of the reference each genome could
    speak to at all. The two should agree in direction: a genome that is mostly unread should not be coming
    back readable at every marker. Crossing them is the check that neither can do alone, and it is the only
    place the AMR page takes a denominator from outside its own step.
    """
    pid, title = "amr_evidence", "The screen's readings against the evidence map"
    cap = ("Genomes grouped by how much of the reference the per-position evidence map could read, crossed with how "
           "many marker residues the screen could read in them.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    summary = S.R.tsv("31_posmap/posmap_summary.tsv")
    if not summary:
        return not_assessed(pid, title, "needs the per-position evidence map (step posmap, 31_posmap), which is what gives "
                            "this panel its independent denominator", "step: per-position evidence map (31_posmap)", cap)
    # A genome may appear once per segment; the share that matters is the one over the whole genome, so the
    # segments are weighted by their own lengths rather than averaged.
    called, length = Counter(), Counter()
    for row in summary:
        sample = str(row.get("sample", "") or "")
        n, L = C.num(row.get("called")), C.num(row.get("length"))
        if not sample or n is None or not L:
            continue
        called[sample] += n
        length[sample] += L
    if not length:
        return insufficient(pid, title, 0, 1, "the evidence map holds no genome with a length to divide by", cap)

    markers = sorted({str(r.get("marker_id")) for r in S.sites if r.get("marker_id")})
    readable: dict = defaultdict(int)
    seen: dict = defaultdict(int)
    for r in S.sites:
        sample = str(r.get("sample", "") or "")
        if not sample:
            continue
        seen[sample] += 1
        if r.get("state") in CALLED_STATES:
            readable[sample] += 1

    both = [s for s in length if s in seen]
    if len(both) < S.k:
        return insufficient(pid, title, len(both), S.k,
                            "fewer than k genomes appear in both the evidence map and the screen, so the two cannot be "
                            "crossed without showing a small cell", cap)

    bands = [("Under 50% read", 0.0, 0.5), ("50-80% read", 0.5, 0.8), ("80-95% read", 0.8, 0.95), ("95% or more read", 0.95, 1.01)]
    how = [("None readable", lambda n, t: n == 0), ("Some readable", lambda n, t: 0 < n < t), ("All readable", lambda n, t: n == t and t > 0)]
    grid: dict = defaultdict(lambda: Counter())
    for sample in both:
        share = called[sample] / length[sample] if length[sample] else 0.0
        band = next(b for b, lo, hi in bands if lo <= share < hi)
        n, total = readable.get(sample, 0), seen.get(sample, 0)
        label = next((lab for lab, rule in how if rule(n, total)), "None readable")
        grid[band][label] += 1

    rows, withheld = [], 0
    for band, _, _ in bands:
        counts = grid.get(band)
        if not counts:
            continue
        total = sum(counts.values())
        kept, pooled, hidden = C.pool_small(dict(counts), S.k)
        withheld += len(hidden)
        rows.append([band, total if total >= S.k else f"<{S.k}"]
                    + [(kept.get(lab) if lab in kept else (f"<{S.k}" if counts.get(lab) else 0)) for lab, _ in how])
    if not rows:
        return insufficient(pid, title, len(both), S.k, "no coverage band holds enough genomes to show", cap)

    # The finding this panel exists to surface: a genome the map could barely read, yet every marker readable.
    suspect = grid.get("Under 50% read", Counter()).get("All readable", 0)
    note = (f"{len(both)} genome(s) appear in both the evidence map and the screen; {len(markers)} marker(s) were screened. "
            "The two were computed independently - the map per nucleotide against the reference, the screen per codon in "
            "the target gene - so this is a check, not a restatement. ")
    note += ("A genome that is mostly unread but readable at every marker would sit in the top-left cell: there "
             + (f"are {suspect if suspect >= S.k else 'fewer than k'} such genome(s), which is worth a look at the target's alignment."
                if suspect else "are none.") + " ")
    note += (f"Counts below k={S.k} are withheld, with the band's own total pooled on the same rule, so a withheld cell "
             "cannot be recovered by subtraction.")
    return ok(pid, title, cap, type="table",
              table=table_of(["Genome read by the evidence map", "Genomes"] + [lab for lab, _ in how], rows),
              note=note, genomes=len(both), markers=len(markers))


def p_bacterial_genes(S):
    """What AMRFinderPlus found in the assembled contigs, over the samples it was actually run on."""
    pid, title = "amr_bacterial_genes", "Bacterial resistance elements in the assembled contigs"
    cap = ("Resistance elements AMRFinderPlus reported in the de novo contigs, as a share of the samples it was run on. "
           "Bacterial sequence in a virus capture library is incidental; a hit is a gene in an assembly, not a susceptibility result.")
    elements = S.R.tsv("32_amrfinder/amrfinder_elements.tsv")
    status = S.R.read_json("32_amrfinder/amrfinder_status.json") or {}
    if not status:
        return not_assessed(pid, title, "needs the bacterial resistance-element step (setting run_amrfinder, which also needs the de novo "
                            "assembly step run_denovo and the AMRFinderPlus database)", "setting: run_amrfinder", cap)
    searched = int(C.num(status.get("searched")) or 0)
    if not searched:
        return not_assessed(pid, title, "the step ran but no sample was searched: nothing was assembled to search", "setting: run_denovo", cap)
    if not elements:
        seen = int(C.num(status.get("elements_seen")) or 0)
        withheld = int(C.num(status.get("elements_withheld")) or 0)
        need = (f"{seen} element(s) were seen across {searched} searched sample(s), but none reached k={S.k} samples, so none can be shown"
                if seen else f"no resistance element was reported in the {searched} searched sample(s)")
        return insufficient(pid, title, withheld or seen, S.k, need, cap)
    rows, table = [], []
    for r in elements:
        n = int(C.num(r.get("samples")) or 0)
        share = C.num(r.get("share"))
        label = str(r.get("symbol", ""))
        rows.append({"label": label, "mean": round(100 * share, 1) if share is not None else 0,
                     "se": None, "n": n, "note": str(r.get("class", ""))})
        table.append([label, str(r.get("class", "")), str(r.get("name", "")), n, searched,
                      share, int(C.num(r.get("complete")) or 0), int(C.num(r.get("partial")) or 0),
                      C.num(r.get("median_identity")), str(r.get("methods", ""))])
    hit = status.get("with_a_hit")
    hit_text = (f"{int(C.num(hit))} of {searched} searched sample(s) carried at least one element. "
                if hit not in (None, "", "None") else f"How many of the {searched} searched sample(s) carried an element is withheld as a small cell. ")
    note = (f"The denominator is the {searched} sample(s) AMRFinderPlus was actually run on, not the whole run: a sample with no assembly was "
            f"not searched and is not a sample without resistance genes. " + hit_text
            + f"An element found in fewer than k={S.k} samples is not listed ({int(C.num(status.get('elements_withheld')) or 0)} withheld). "
            "A partial hit is a fragment of an element, not a different element. These libraries are probe-captured for the target virus, so the "
            "bacteria here are incidental and unlinked to any clinical specimen result: nothing on this panel describes an organism's "
            "susceptibility, a person's infection or a treatment.")
    return ok(pid, title, cap, type="bars", rows=rows, unit="% of searched samples",
              table=table_of(["Element", "Class", "Name", "Samples", "Searched", "Share", "Complete", "Partial",
                              "Median % identity", "Methods"], table),
              note=note, searched=searched)


def _selection_gene(S) -> tuple:
    """(gene name, site rows) from the selection step, or ('', []).

    The selection step fits one gene - the gene of interest named by `ref_protein` - and numbers its sites by the
    codons of that gene's alignment. `dnds.tsv` records which gene that was. Nothing here renumbers anything:
    the name is what lets a marker position be laid beside a site, and without it nothing is joined.
    """
    sites = S.R.tsv("21_gpc_selection/selection_sites.tsv")
    dn = S.R.tsv("21_gpc_selection/dnds.tsv")
    gene = ""
    for row in dn:
        if str(row.get("start", "")).strip() in ("1", ""):
            gene = str(row.get("region", "") or "").strip()
            if gene:
                break
    return gene, sites


def p_selection(S):
    """Do the drug-target residues sit where the gene is under selection? Only when the same gene was fitted."""
    pid, title = "amr_selection", "Selection at the drug-target residues"
    cap = ("Per-site selection from the HyPhy fit, read at the marker positions. Sites are joined only when the "
           "fitted gene is the gene the targets are in, and positions are converted with the target's own numbering offset.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    gene, sites = _selection_gene(S)
    if not sites:
        return not_assessed(pid, title, "needs the selection step (setting ref_protein, which fits the gene of interest with HyPhy): "
                            "no per-site selection table was written", "setting: ref_protein", cap)
    target_genes = {str(t.get("gene", "") or "").strip(): t for t in S.targets.values() if t.get("gene")}
    matched = next((g for g in target_genes if gene and g.lower() == gene.lower()), "")
    if not matched:
        return not_assessed(pid, title,
                            f"the selection step fitted {gene or 'an unnamed gene'}, and the drug targets are in "
                            f"{', '.join(sorted(target_genes)) or 'another gene'}. Codon numbers from one gene say nothing about "
                            "another, so nothing is joined here. Point ref_protein at the target gene to fill this panel",
                            "setting: ref_protein", cap)
    target = target_genes[matched]
    tid = target.get("id") or target.get("target_id")
    # The site table holds one row per method per codon. A marker is reported against each method that
    # covered its codon; a codon no method covered is said to be uncovered, never "not under selection".
    by_site: dict = {}
    for r in sites:
        try:
            codon = int(str(r.get("site", "")).strip())
        except ValueError:
            continue
        by_site.setdefault(codon, []).append(r)
    # The status file records the numbering as written in the target table ('reference' or 'mature:<offset>'),
    # so the offset is read from it here rather than assumed to be zero.
    numbering = str(target.get("numbering", "reference") or "reference").lower()
    offset = 0
    if numbering.startswith("mature:"):
        try:
            offset = int(numbering.split(":", 1)[1])
        except ValueError:
            offset = 0
    rows, flagged, covered = [], 0, 0
    for mid, m in sorted(S.markers.items(), key=lambda kv: (str(kv[1].get("target_id")), int(kv[1].get("position", 0) or 0))):
        if str(m.get("target_id")) != str(tid):
            continue
        pos = int(m.get("position", 0) or 0)
        codon = pos + offset
        hits = by_site.get(codon, [])
        if not hits:
            rows.append([mid, pos, codon, "not covered by the fit", "", "", ""])
            continue
        covered += 1
        for h in hits:
            verdict = str(h.get("verdict", "") or "")
            if verdict and verdict != "not_significant":
                flagged += 1
            rows.append([mid, pos, codon, str(h.get("method", "")), verdict or "not reported",
                         C.num(h.get("dn_ds")), C.num(h.get("q"))])
    if not rows:
        return insufficient(pid, title, 0, 1, f"no marker is on {matched}, so there is nothing to read the fit at", cap)
    note = (f"The fit covers {matched}; {covered} of {sum(1 for m in S.markers.values() if str(m.get('target_id')) == str(tid))} "
            f"marker position(s) on it were fitted. "
            + (f"Positions are converted with this target's numbering offset ({offset:+d}). " if offset else "")
            + "A site the fit did not cover is reported as not covered, never as not under selection. Selection at a residue is "
            "about the gene's history, not about a drug: a site under selection is a site worth a laboratory question, and a site "
            "that is not is no reassurance about any treatment.")
    return ok(pid, title, cap, type="table",
              table=table_of(["Marker", "Position (marker numbering)", "Codon (fitted gene)", "Method", "Verdict", "dN/dS", "q"], rows),
              table_status_cols=[4], note=note,
              summary={"gene": matched, "markers_fitted": covered, "calls_flagged": flagged})


def p_variant_rank(S):
    """A language model's ordering of the substitutions this run found - and whether it knows anything."""
    from .. import variantscore as VS
    pid, title = "amr_variant_rank", "Which observed substitutions are most unlike the protein family?"
    cap = ("A protein language model's score for each substitution seen here, used only to put them in an "
           "order. Shown only where the model can separate the positions the catalogue already names from "
           "the rest of the protein.")
    blocked = _blocked(S, pid, title, cap)
    if blocked:
        return blocked
    pathogen = str((S.R.profile.id if hasattr(S.R, "profile") else "") or S.R.params.get("pathogen") or "").lower()
    shipped = VS.load(pathogen)
    if not shipped["rows"]:
        return not_assessed(pid, title, shipped["empty_reason"] or "no variant-score table ships for this "
                            "pathogen", "tools/esm_precompute.py", cap)
    observed, pooled = [], 0
    for r in S.regions:
        alt = str(r.get("alt_aa", "")).strip().upper()
        position = int(C.num(r.get("position")) or 0)
        n = int(C.num(r.get("alt_n")) or 0)
        if not alt or position < 1:
            continue
        if n < S.k:
            pooled += 1                                            # a substitution carried by fewer than k is not named
            continue
        observed.append({"target_id": str(r.get("target_id", "")).strip(), "position": position,
                         "alt": alt, "genomes": n})
    if not observed:
        return insufficient(pid, title, 0, 1,
                            f"no substitution is carried by at least k={S.k} genomes, so none can be named", cap)
    markers = [{"target_id": m.get("target_id", ""), "position": m.get("position", 0)}
               for m in S.markers.values()]
    got = VS.run({"scores": shipped["rows"], "provenance": shipped["provenance"],
                  "markers": markers, "observed": observed},
                 {"replicates": int(S.R.params.get("variant_score_replicates", 999)), "limit": 25})
    sep = got.get("separation") or {}
    if got["status"] != "ok":
        note = (got.get("need", "") + " ")
        if sep.get("status") == "ok":
            note += (f"The check was made against {sep['known_positions']} scored substitution(s) at "
                     f"positions the catalogue names: a known position outscores a random other one "
                     f"{sep['auc']:.0%} of the time (p = {sep['p']:.3g}). ")
        note += ("The ranking is withheld rather than shown under a caveat, because a list of numbers on a "
                 "page gets acted on. " + _SCORE_LIMITS)
        return insufficient(pid, title, got.get("scored", 0), VS.MIN_SCORED, note, cap)
    rows = [{"label": f"{r['target_id']} {r['position']}{r['alt']}", "value": r["score"],
             "n": r.get("genomes"), "note": ("already in the marker table" if r["already_known"] else "")}
            for r in got["ranked"]]
    tab = [[r["target_id"], r["position"], r["alt"], r.get("genomes"), round(r["score"], 3),
            "yes" if r["already_known"] else "no"] for r in got["ranked"]]
    note = (f"Scored with {got['provenance'].get('model', 'an unnamed model')}, computed "
            f"{got['provenance'].get('computed', 'at an unrecorded date')} "
            f"({got['provenance'].get('licence', 'licence not stated')}). "
            f"On this protein, {sep['reading']}. "
            f"{got['observed']} substitution(s) carried by at least k={S.k} genomes were ranked")
    if got["unscored"]:
        note += (f", of which {got['unscored']} had no score in the table and are left out of the order "
                 "rather than placed at the bottom: a gap in the table is not evidence that a variant is "
                 "unremarkable")
    note += ". "
    if pooled:
        note += f"{pooled} substitution(s) are carried by fewer than k={S.k} genomes and are not named. "
    note += _SCORE_LIMITS
    return ok(pid, title, cap, type="dotwhisker", rows=rows,
              unit="log-likelihood ratio against the wildtype residue",
              auc=sep.get("auc"), p=sep.get("p"), model=got["provenance"].get("model", ""),
              table=table_of(["Target", "Position", "Substitution", "Genomes", "Score",
                              "Already in the marker table"], tab),
              note=note)


_SCORE_LIMITS = (
    "A high score means the substitution is unusual for this protein family, which includes everything the "
    "protein needs in order to work and has nothing to do with any drug: the model has no notion of drugs, "
    "and a substitution at a position no drug touches can score as high as one in a binding pocket. This is "
    "an order to look in, not evidence, not a phenotype and not resistance; it is the weakest tier the "
    "catalogue has, and it never adds a row to the marker table. Exploratory.")


def p_catalogue(S):
    """Where a marker table could come from, when this run has none."""
    pid, title = "amr_catalogue", "Where a marker table can come from"
    cap = "What ships with GenoSuv for this pathogen, and the public sources a catalogue can be fetched from and reviewed."
    from .. import amrcatalog
    pathogen = str((S.R.profile.id if hasattr(S.R, "profile") else "") or S.R.params.get("pathogen") or "").lower()
    shipped = amrcatalog.load(pathogen)
    rows = [["Markers supplied for this run", len(S.markers), "from the resistance_markers setting" if S.markers else "none supplied"],
            ["Markers shipped for " + (pathogen or "this pathogen"), len(shipped["markers"]),
             ("%d reviewed, %d draft" % (len(shipped["reviewed"]), len(shipped["draft"]))) if shipped["markers"] else "none ship"]]
    tier, why = amrcatalog.tier_of(pathogen, shipped)
    rows.append(["Catalogue tier for " + (pathogen or "this pathogen"), tier, why])
    sources = [[sid, src["name"], src["pathogen"], src["licence"],
                "yes" if amrcatalog._PARSERS.get(sid) else "by hand",
                "yes" if src.get("redistributable") else "fetch only"] for sid, src in sorted(amrcatalog.SOURCES.items())]
    note = (shipped["empty_reason"] or "") + (" " if shipped["empty_reason"] else "")
    note += (f"Tier {tier}: {why}. The tier is read off what this build holds, so it changes when a catalogue is fetched or "
             "reviewed, not when anyone's opinion does. "
             "A catalogue row is a citable claim about a drug and a residue, so GenoSuv ships none written from memory. "
             "`genosuv fetch-catalogue --list` shows the public sources registered in this build; a fetched row stays draft until a person checks it "
             "against the source. Variation at a drug-target site is not resistance, whatever the catalogue says.")
    return ok(pid, title, cap, type="table", table=table_of(["What", "Markers", "Note"], rows),
              sources=table_of(["Source id", "Database", "Pathogen", "Licence", "Fetchable here", "May be shipped"], sources), note=note)


def p_limits(S):
    pid, title = "amr_limits", "What this page cannot say"
    rows = [
        ["Resistance", "A difference from the reference at a drug-target site is not resistance; susceptibility is measured in a laboratory, not inferred from a sequence.",
         "Pair a marker with a sourced phenotype before describing an effect."],
        ["An individual", "Every count here is pooled across genomes. Nothing on this page speaks to one person's infection, treatment or outcome.",
         "Clinical questions need the treating team and a validated test."],
        ["Unreadable sites", "A residue that could not be read is excluded, not counted as the reference. A low callable count makes a reassuring share meaningless.",
         "Read the share beside the readable-genome count that produced it."],
        ["Catalogue completeness", "Only the markers in the supplied table were screened. A site absent from the table is not screened and will never appear here.",
         "Extend the table with sourced rows to widen the screen."],
        ["Validation", "This analysis has been tested on simulated truth only. It is not validated on real sequence data.",
         "Treat every number as exploratory until a validation record says otherwise."],
    ]
    return ok(pid, title, "The limits of this page, stated beside its numbers.", type="table",
              table=table_of(["What", "Why", "What to do instead"], rows),
              note="These limits hold whatever the numbers show, and they do not weaken with more samples.")


def _guard(fn, pid, title):
    def run(S):
        try:
            return fn(S)
        except Exception as e:                                     # noqa: BLE001 - a panel that cannot be computed says so
            return not_assessed(pid, title, f"the inputs could not be read ({type(e).__name__})", "step: antiviral target sites (30_amr)")
    return run


def build(R, **opts) -> dict:
    S = _S(R)
    panels = {}
    for pid, title, fn in (("amr_funnel", "How much of each target could be read", p_funnel),
                           ("amr_track", "Where the markers sit on each target protein", p_track),
                           ("amr_markers", "Markers screened, and how often each was seen", p_markers),
                           ("amr_grid", "Each marker against each group", p_grid),
                           ("amr_targets", "Targets, regions and the tables they came from", p_targets),
                           ("amr_regions", "Variation inside the target regions", p_regions),
                           ("amr_novel", "Variation across the target regions", p_novel),
                           ("amr_minor", "Minority variants at the marker sites", p_minor),
                           ("amr_spread", "How the variation sits across lineages", p_spread),
                           ("amr_spacetime", "When and where each marker was seen", p_spacetime),
                           ("amr_treatment", "Is the variation treatment-emergent?", p_treatment),
                           ("amr_bacterial", "Could co-detected bacteria be screened for resistance genes?", p_bacterial),
                           ("amr_pooled", "How much of the difference between groups is real?", p_pooled),
                           ("amr_cooccur", "Do these changes travel together?", p_cooccur),
                           ("amr_signal", "Did this change arise once, or again and again?", p_signal),
                           ("amr_evidence", "The screen's readings against the evidence map", p_evidence),
                           ("amr_bacterial_genes", "Bacterial resistance elements in the assembled contigs", p_bacterial_genes),
                           ("amr_selection", "Selection at the drug-target residues", p_selection),
                           ("amr_variant_rank", "Which observed substitutions are most unlike the protein family?", p_variant_rank),
                           ("amr_catalogue", "Where a marker table can come from", p_catalogue),
                           ("amr_limits", "What this page cannot say", p_limits)):
        panels[pid] = _guard(fn, pid, title)(S)
    readable = len(S.callable_rows())
    tabs = [
        {"id": "screen", "title": "1 · What was screened and read",
         "question": "Which drug-target residues could be read in these genomes, and which markers were screened for?",
         "informs": "Shows how much of each target the data can speak to, and which supplied table produced the screen.",
         "limit": "A residue that could not be read is excluded from every share on this page; it is never counted as the reference residue.",
         "kpis": [C.kpi("Targets", len(S.targets)), C.kpi("Markers", len(S.markers)), C.kpi("Readable readings", readable)],
         "panels": ["amr_track", "amr_funnel", "amr_markers", "amr_targets", "amr_evidence"]},
        {"id": "variation", "title": "2 · Variation seen",
         "question": "Where do these genomes differ from the reference inside the drug-target regions, including sites not in the marker table?",
         "informs": "Points to residues worth a laboratory question; it does not answer one.",
         "limit": "A difference from the reference is variation, not resistance, and small cells are withheld.",
         "kpis": [], "panels": ["amr_grid", "amr_pooled", "amr_cooccur", "amr_novel", "amr_variant_rank", "amr_regions", "amr_minor", "amr_selection"]},
        {"id": "context", "title": "3 · Context and limits",
         "question": "What would it take to say more: treatment history, a bacterial assay, or a laboratory phenotype?",
         "informs": "Names the data that would turn a blocked question into an answerable one.",
         "limit": "Nothing on this page describes an individual, a treatment outcome or a phenotype.",
         "kpis": [], "panels": ["amr_spacetime", "amr_spread", "amr_signal", "amr_catalogue", "amr_treatment", "amr_bacterial", "amr_bacterial_genes", "amr_limits"]},
    ]
    pack = C.pack_payload("amr", TITLE, tabs, panels, [{"title": a, "text": b} for a, b in RULES])
    pack["tier"] = "public"
    pack["strip"] = [C.kpi("Targets screened", len(S.targets)), C.kpi("Markers screened", len(S.markers)),
                     C.kpi("Readable readings", readable), C.kpi("Genomes ready", S.ready["ready"], "meet this run's QC gates")]
    return pack


PACK = {"kind": "amr", "build": build, "js": "pack_amr.js"}
