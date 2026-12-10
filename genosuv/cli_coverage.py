"""Commands that close the surveillance-question gaps: cluster rule-in/out, k-mer distance, superspreading, adaptive sampling, completeness,
importations and signal-lead scans. Each writes its tables and prints plain sentences; each says what it does not know."""
from __future__ import annotations

import json
import math
from pathlib import Path

from . import metadata
from .core.tsv import read_rows
from .seqio import read_fasta


def _out(a) -> Path:
    p = Path(a.outdir)
    p.mkdir(parents=True, exist_ok=True)
    return p


def _json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=1, default=lambda x: None if isinstance(x, float) and math.isinf(x) else str(x)), encoding="utf-8")


def _refuse(name, res) -> int:
    print(f"{name}: {res['status']}")
    return 0                                   # too little data is a result, not a failure


def cmd_cluster_link(a):
    from . import linkage
    aln = read_fasta(a.alignment)
    if not aln:
        print("cluster-link: the alignment is empty")
        return 1
    dates = {r["sample_id"]: r.get(a.date_column, "") for r in read_rows(a.table) if r.get("sample_id")}
    # tips are named `<sample>|<segment>` in the pipeline; the table is keyed on the sample id
    dates = {i: dates.get(i, dates.get(i.split("|")[0], "")) for i in aln}
    res = linkage.assess(aln, dates, a.rate, a.slack_days, a.alpha, a.informative_share, a.min_compared)
    if res["status"] != "ok":
        return _refuse("cluster-link", res)
    out = _out(a)
    metadata.write_tsv(res["pairs"], out / "cluster_link_pairs.tsv")
    metadata.write_tsv([res["summary"]], out / "cluster_link_summary.tsv")
    _json(out / "cluster_link.json", {"summary": res["summary"], "caveats": res["caveats"]})
    print("\n".join(linkage.sentences(res)))
    return 0


def cmd_cluster_kmer(a):
    from . import kmerdist
    g = {}
    for p in a.fasta:
        for k, v in read_fasta(p).items():
            g.setdefault(k, v)
    res = kmerdist.pairwise(g, a.k, a.min_shared_fraction)
    if res["status"] != "ok":
        return _refuse("cluster-kmer", res)
    out = _out(a)
    metadata.write_tsv(res["pairs"], out / "kmer_distance_pairs.tsv")
    low = sum(1 for r in res["pairs"] if r["shared_fraction"] < 0.5)
    print(f"cluster-kmer: {len(g)} genomes, {len(res['pairs'])} pairs at k={a.k}; {low} pair(s) share under half their k-mers "
          f"(their SNP counts are lower bounds). {res['caveats'][0]}")
    return 0


def cmd_superspread(a):
    from . import superspread
    edges = read_rows(a.edges)
    if not edges:
        print("transmission-superspread: the edge file is empty or missing")
        return 1
    counts = superspread.offspring_counts(edges, a.min_probability)
    res = superspread.analyse(counts, a.bootstrap, a.seed)
    if res["status"] != "ok":
        return _refuse("transmission-superspread", res)
    out = _out(a)
    metadata.write_tsv([{"case": c, "offspring": n} for c, n in sorted(counts.items(), key=lambda t: -t[1])], out / "offspring_counts.tsv")
    row = {k: v for k, v in res.items() if k != "caveats"}
    metadata.write_tsv([row], out / "superspreading_summary.tsv")
    _json(out / "superspreading.json", res)
    print(f"transmission-superspread: {res['cases']} cases, R = {res['R_mean']} ({res['R_lo']}-{res['R_hi']}), k = {res['k']} "
          f"({res['k_lo']}-{res['k_hi']}); {res['share_of_cases_for_80pct'] * 100:.0f}% of cases account for 80% of onward infections. {res['reading']}.")
    return 0


def cmd_sampling_plan(a):
    from . import samplingplan
    rows = read_rows(a.strata)
    res = samplingplan.plan(rows, a.capacity, a.random_share, a.growth_power, a.novel_weight, a.min_blind)
    if res["status"] != "ok":
        return _refuse("epi-sampling-plan", res)
    out = _out(a)
    metadata.write_tsv(res["rows"], out / "sampling_plan.tsv")
    _json(out / "sampling_plan.json", {"summary": res["summary"], "caveats": res["caveats"]})
    top = [f"{r['stratum']} {r['allocate']} ({r['reason']})" for r in res["rows"] if r["allocate"]][:5]
    print(f"epi-sampling-plan: {res['summary']['capacity']} genomes across {res['summary']['strata']} strata, "
          f"{res['summary']['blind_spots']} blind spot(s). Largest: " + "; ".join(top))
    return 0


def cmd_completeness(a):
    from . import samplingplan
    rows = read_rows(a.table)
    res = samplingplan.completeness([r.get(a.column, "") for r in rows], a.reported_cases)
    if res["status"] != "ok":
        return _refuse("epi-completeness", res)
    out = _out(a)
    metadata.write_tsv([{k: v for k, v in res.items() if k != "caveats"}], out / "completeness.tsv")
    _json(out / "completeness.json", res)
    print(f"epi-completeness: {res['reading']}.")
    return 0


def cmd_importation(a):
    from . import importation
    table = {r["sample_id"]: r.get(a.trait, "") for r in read_rows(a.table) if r.get("sample_id")}
    res = importation.analyse(Path(a.tree).read_text(encoding="utf-8"), table, a.focal, a.min_tips, a.min_posterior)
    if res["status"] != "ok":
        return _refuse("epi-importation", res)
    out = _out(a)
    metadata.write_tsv(res["introductions"], out / "importations.tsv")
    metadata.write_tsv([res["summary"]], out / "importation_summary.tsv")
    _json(out / "importation.json", {"summary": res["summary"], "caveats": res["caveats"]})
    print(f"epi-importation: {res['summary']['reading']}")
    return 0


def cmd_signal_lag(a):
    from . import signallag
    ga = signallag.weekly(read_rows(a.genomic), a.genomic_date, a.genomic_value, a.genomic_agg)
    oa = signallag.weekly(read_rows(a.outside), a.outside_date, a.outside_value, a.outside_agg)
    x, y, weeks = signallag.align(oa, ga, a.fill)
    res = signallag.lag_scan(x, y, a.max_lag, a.permutations, not a.no_difference, a.seed)
    if res["status"] != "ok":
        return _refuse("epi-signal-lag", res)
    out = _out(a)
    metadata.write_tsv(res["rows"], out / "signal_lag_scan.tsv")
    metadata.write_tsv([res["summary"]], out / "signal_lag_summary.tsv")
    _json(out / "signal_lag.json", {"summary": res["summary"], "caveats": res["caveats"]})
    print(f"epi-signal-lag: {res['summary']['reading']}")
    return 0


def register(sp):
    def add(name, help, f):
        s = sp.add_parser(name, help=help)
        s.set_defaults(f=f)
        return s

    s = add("cluster-link", "rule cases in or out of one chain: SNPs against the clock for the days between them, and whether this closeness is rare", cmd_cluster_link)
    s.add_argument("alignment", help="aligned FASTA of the genomes (equal lengths)")
    s.add_argument("--table", required=True, help="sample table with sample_id and a collection-date column")
    s.add_argument("--date-column", default="collection_date", help="column holding the sample date")
    s.add_argument("--rate", type=float, required=True, help="substitution rate per site per year; no default is offered because it is pathogen-specific")
    s.add_argument("--slack-days", type=float, default=30.0, help="extra path length in days for within-host time before the earlier sample (a setting)")
    s.add_argument("--alpha", type=float, default=0.01, help="tail probability below which a pair is ruled out or flagged as closer than the clock")
    s.add_argument("--informative-share", type=float, default=0.05, help="a pair is 'supported' only if at most this share of all pairs are as close")
    s.add_argument("--min-compared", type=int, default=1, help="fewest sites compared in both genomes for a pair to be tested")
    s.add_argument("--outdir", required=True, help="folder for cluster_link_pairs.tsv, cluster_link_summary.tsv and cluster_link.json")

    s = add("cluster-kmer", "reference-free pairwise SNP counts from split k-mers (no alignment); a lower bound that says how much was comparable", cmd_cluster_kmer)
    s.add_argument("fasta", nargs="+", help="FASTA file(s) of genomes, unaligned is fine")
    s.add_argument("--k", type=int, default=15, help="k-mer length, odd, at least 5")
    s.add_argument("--min-shared-fraction", type=float, default=0.0, help="leave out pairs sharing a smaller fraction of k-mers than this")
    s.add_argument("--outdir", required=True, help="folder for kmer_distance_pairs.tsv")

    s = add("transmission-superspread", "do a few cases cause most onward spread: offspring counts, dispersion k and the share responsible for 80 percent", cmd_superspread)
    s.add_argument("edges", help="who-infected-whom table with infector and infectee columns (transmission_links.tsv works)")
    s.add_argument("--min-probability", type=float, default=0.0, help="ignore links whose probability is below this")
    s.add_argument("--bootstrap", type=int, default=500, help="bootstrap resamples for the intervals")
    s.add_argument("--seed", type=int, default=1, help="random seed")
    s.add_argument("--outdir", required=True, help="folder for superspreading_summary.tsv, offspring_counts.tsv and superspreading.json")

    s = add("epi-sampling-plan", "adaptive sequencing: split a genome budget across places by reported cases, coverage gaps, growth and divergence", cmd_sampling_plan)
    s.add_argument("strata", help="table with stratum, cases, sequenced; optional cases_prior and novel_share")
    s.add_argument("--capacity", type=int, required=True, help="genomes that can be sequenced in the next period")
    s.add_argument("--random-share", type=float, default=0.5, help="share of the capacity spread in proportion to cases, so a representative core stays")
    s.add_argument("--growth-power", type=float, default=1.0, help="how strongly growing places are favoured (0 ignores growth)")
    s.add_argument("--novel-weight", type=float, default=1.0, help="how strongly places with recent divergent genomes are favoured (0 ignores it)")
    s.add_argument("--min-blind", type=int, default=1, help="genomes given first to any place with cases and no genomes")
    s.add_argument("--outdir", required=True, help="folder for sampling_plan.tsv and sampling_plan.json")

    s = add("epi-completeness", "how much diversity has been seen: Chao1 unseen lineages or clusters, Good-Turing coverage and the sequenced share", cmd_completeness)
    s.add_argument("table", help="sample table")
    s.add_argument("--column", default="lineage", help="column holding the lineage or cluster label")
    s.add_argument("--reported-cases", type=int, default=0, help="reported cases for the same period, to give the sequenced share with an interval")
    s.add_argument("--outdir", required=True, help="folder for completeness.tsv and completeness.json")

    s = add("epi-importation", "for one place: how many separate introductions, how big, and how much of it is local spread", cmd_importation)
    s.add_argument("tree", help="rooted Newick tree whose tips are sample ids")
    s.add_argument("--table", required=True, help="sample table with sample_id and the place column")
    s.add_argument("--trait", default="region", help="column holding the place")
    s.add_argument("--focal", required=True, help="the place whose introductions are counted")
    s.add_argument("--min-tips", type=int, default=5, help="places with fewer tips are pooled as Other")
    s.add_argument("--min-posterior", type=float, default=0.8, help="posterior needed on both ends of a branch to count an introduction")
    s.add_argument("--outdir", required=True, help="folder for importations.tsv, importation_summary.tsv and importation.json")

    s = add("epi-signal-lag", "does an outside weekly signal (syndromic, mobility, search, wastewater, animal) lead the genomic one, and by how many weeks", cmd_signal_lag)
    s.add_argument("genomic", help="table with the genomic series (dates and a number)")
    s.add_argument("outside", help="table with the outside series")
    s.add_argument("--genomic-date", default="date", help="date column of the genomic table")
    s.add_argument("--genomic-value", default="value", help="number column of the genomic table")
    s.add_argument("--genomic-agg", choices=["sum", "mean"], default="sum", help="how rows in one week combine: sum for counts, mean for an index")
    s.add_argument("--outside-date", default="date", help="date column of the outside table")
    s.add_argument("--outside-value", default="value", help="number column of the outside table")
    s.add_argument("--outside-agg", choices=["sum", "mean"], default="sum", help="how rows in one week combine: sum for counts, mean for an index")
    s.add_argument("--fill", choices=["zero", "skip"], default="zero", help="a week missing inside the span: count it as 0 or skip it")
    s.add_argument("--max-lag", type=int, default=8, help="largest lag in weeks scanned each way")
    s.add_argument("--permutations", type=int, default=999, help="circular-shift permutations for the p value")
    s.add_argument("--no-difference", action="store_true", help="correlate levels instead of week-to-week changes (trend will inflate it)")
    s.add_argument("--seed", type=int, default=1, help="random seed")
    s.add_argument("--outdir", required=True, help="folder for signal_lag_scan.tsv, signal_lag_summary.tsv and signal_lag.json")
