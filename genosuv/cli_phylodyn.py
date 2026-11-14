"""Commands for the optional phylodynamic modules: BEAST skygrid (an alternative to TreeTime) and transmission-tree inference.

genosuv beast-xml        build the BEAST XML for one segment alignment (no run)
genosuv beast-run        prepare -> XML -> run BEAST -> summarise, for one segment; a refusal or failure is written to beast_status.tsv, exit 0
genosuv beast-summary    summarise an existing BEAST log
genosuv transmission-prepare   write the inputs TransPhylo / outbreaker2 need (or say why not)
genosuv transmission-run       prepare -> Rscript -> tidy tables + caveat file, for one segment
genosuv transmission-summary   read R result tables (<prefix>_links.tsv / _params.tsv) into the tidy outputs
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from . import beast, genomes, metadata, transmission
from .seqio import read_fasta


def _rows(path):
    return metadata.read_tsv(path) if path and Path(path).exists() else []


def _exclude(include_refs: bool):
    return (lambda n: False) if include_refs else (lambda n: genomes.is_reference_id(n))


def _beast_opts(a):
    return dict(model=a.model, clock=a.clock, grid_points=a.grid_points, cutoff=a.cutoff, chain=a.chain, sample_every=a.sample_every, seed=a.seed,
                burnin=a.burnin, min_dated=a.min_dated, min_span_days=a.min_span_days, partial=a.partial, rate_prior=a.rate_prior,
                trait=a.trait, trait_min_tips=a.trait_min_tips, bssvs=a.bssvs, jumps=a.jumps, dta_min_bf=a.dta_min_bf,
                clusters=__import__("genosuv.beast_dta", fromlist=["x"]).load_clusters(a.clusters, a.segment))


def cmd_beast_xml(a):
    rows = _rows(a.table)
    dates = {r.get("sample_id"): (r.get("collection_date") or "").strip() for r in rows}
    prep = beast.prepare(read_fasta(a.alignment), dates, a.segment, a.min_dated, a.min_span_days, a.partial, _exclude(a.include_refs))
    for d in prep["dropped"]:
        print(f"left out {d['taxon']}: {d['reason']}")
    if not prep["ready"]:
        print("NOT READY:", prep["reason"])
        return 1
    cutoff = a.cutoff or beast.auto_cutoff(prep["tips"])
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    prefix = a.prefix or (f"beast_{a.segment}" if a.segment else "beast")
    trait = None
    if a.trait != "none":
        from . import beast_dta
        tr = beast_dta.dta_trait(prep["tips"], rows, a.trait, a.trait_min_tips, a.bssvs, a.jumps)
        print("place trait:", ", ".join(tr["states"]) if tr["ready"] else "not used (" + tr["reason"] + ")")
        trait = tr if tr["ready"] else None
    xml = beast.build_xml(prep["tips"], prefix, a.model, a.clock, a.grid_points, cutoff, a.chain, a.sample_every, a.rate_prior, trait=trait)
    (out / f"{prefix}.xml").write_text(xml, encoding="utf-8")
    print(f"wrote {out / (prefix + '.xml')} ({len(prep['tips'])} dated sequences, skygrid cutoff {cutoff} years)")
    return 0


def cmd_beast_run(a):
    res = beast.analyse_segment(a.alignment, _rows(a.table), a.outdir, a.segment, a.status, _exclude(a.include_refs), run=not a.xml_only,
                                treeannotate=not a.no_mcc, **_beast_opts(a))
    print(f"{a.segment or 'beast'}: {res['status']}" + (f" ({res['reason']})" if res.get("reason") else ""))
    if res.get("summary"):
        print(res["summary"]["verdict"])
    return 0                                    # a refusal or failure never fails the pipeline: it is in the status table


def cmd_beast_summary(a):
    tips = None
    if a.tips and Path(a.tips).exists():
        tips = [{"date": float(r["date"])} for r in metadata.read_tsv(a.tips)]
    res = beast.summarise(a.log, tips, a.burnin, a.cutoff or None, None, a.max_date)
    beast.write_summary(res, a.outdir, a.prefix)
    print(res.get("verdict") or res.get("reason"))
    return 0 if res.get("ok") else 1


def _topts(a):
    return dict(iterations=a.iterations, burnin=a.burnin, seed=a.seed, min_tips=a.min_tips, gen_mean_days=a.gen_mean, gen_sd_days=a.gen_sd,
                samp_mean_days=a.samp_mean, samp_sd_days=a.samp_sd)


def cmd_transmission_prepare(a):
    prep = transmission.prepare(_rows(a.table), a.outdir, a.method, a.tree, a.alignment, a.segment, _exclude(a.include_refs), **_topts(a))
    (Path(a.outdir) / "transmission_prepare.json").write_text(json.dumps({k: v for k, v in prep.items()}, indent=1, default=str), encoding="utf-8")
    print("ready" if prep["ready"] else "NOT READY: " + prep["reason"], f"({prep['n_tips']} samples)")
    return 0 if prep["ready"] else 1


def cmd_transmission_run(a):
    res = transmission.run(_rows(a.table), a.outdir, a.method, a.tree, a.alignment, a.segment, _exclude(a.include_refs), a.status, **_topts(a))
    print(f"{a.segment or a.method}: {res['status']}" + (f" ({res['reason']})" if res.get("reason") else ""))
    return 0


def cmd_transmission_summary(a):
    prep = {"options": dict(transmission.DEFAULTS, method=a.method, **{k: v for k, v in _topts(a).items() if v is not None})}
    res = transmission.summarise(a.prefix, a.outdir, a.method, prep, a.segment)
    print(res)
    return 0 if res.get("ok") else 1


def register(sp):
    def add(name, help, f):
        s = sp.add_parser(name, help=help)
        s.set_defaults(f=f)
        return s

    D = beast.DEFAULTS

    def beast_args(s, run=True):
        s.add_argument("alignment"); s.add_argument("--table", required=True, help="sample table (sample_id, collection_date)")
        s.add_argument("--segment", default=""); s.add_argument("--outdir", default=".")
        s.add_argument("--model", choices=beast.MODELS, default=D["model"]); s.add_argument("--clock", choices=beast.CLOCKS, default=D["clock"])
        s.add_argument("--grid-points", type=int, default=D["grid_points"], help="skygrid population-size parameters")
        s.add_argument("--cutoff", type=float, default=D["cutoff"], help="years before the latest sample the skygrid covers (0 = automatic)")
        s.add_argument("--chain", type=int, default=D["chain"]); s.add_argument("--sample-every", type=int, default=D["sample_every"], help="0 = chain/2000")
        s.add_argument("--seed", type=int, default=D["seed"]); s.add_argument("--burnin", type=float, default=D["burnin"])
        s.add_argument("--min-dated", type=int, default=D["min_dated"]); s.add_argument("--min-span-days", type=float, default=D["min_span_days"])
        s.add_argument("--partial", choices=beast.PARTIAL, default=D["partial"], help="YYYY-MM / YYYY dates: sample within the month/year, or drop the sample")
        s.add_argument("--rate-prior", choices=("ctmc", "oneonx"), default=D["rate_prior"])
        s.add_argument("--include-refs", action="store_true")
        s.add_argument("--trait", choices=("none", "state", "region", "lga", "lineage"), default=D["trait"],
                       help="table column to run a discrete-trait analysis on (none = skygrid only)")
        s.add_argument("--trait-min-tips", type=int, default=D["trait_min_tips"], help="places with fewer samples are pooled as 'Other'")
        s.add_argument("--bssvs", action=argparse.BooleanOptionalAction, default=D["bssvs"], help="BSSVS: switch each route on or off")
        s.add_argument("--jumps", action=argparse.BooleanOptionalAction, default=D["jumps"], help="count Markov jumps between places")
        s.add_argument("--dta-min-bf", type=float, default=D["dta_min_bf"], help="Bayes factor a route needs to be called supported")
        s.add_argument("--clusters", default="", help="08_clusters/clusters_all.tsv: cluster TMRCAs and monophyly are computed for these")

    s = add("beast-xml", "build a BEAST (1.10/X) skygrid XML for one segment alignment", cmd_beast_xml)
    beast_args(s); s.add_argument("--prefix", default="")
    s = add("beast-run", "BEAST skygrid for one segment: XML, run, summary (refusals go to the status table)", cmd_beast_run)
    beast_args(s); s.add_argument("--status", help="status TSV to append to (default <outdir>/beast_status.tsv)")
    s.add_argument("--xml-only", action="store_true"); s.add_argument("--no-mcc", action="store_true", help="skip treeannotator")
    s = add("beast-summary", "summarise a BEAST log: mean/HPD/ESS, clock rate, root date, skygrid trajectory", cmd_beast_summary)
    s.add_argument("log"); s.add_argument("--tips", help="<prefix>_tips.tsv written by beast-run (for the latest tip date)")
    s.add_argument("--max-date", type=float, help="decimal year of the latest tip (alternative to --tips)")
    s.add_argument("--cutoff", type=float, default=0.0); s.add_argument("--burnin", type=float, default=D["burnin"])
    s.add_argument("--outdir", default="."); s.add_argument("--prefix", default="beast")

    T = transmission.DEFAULTS

    def t_args(s):
        s.add_argument("--table", required=True); s.add_argument("--outdir", default="."); s.add_argument("--segment", default="")
        s.add_argument("--method", choices=transmission.METHODS, default=T["method"])
        s.add_argument("--tree", help="dated tree (TreeTime timetree.nexus) for TransPhylo"); s.add_argument("--alignment", help="alignment for outbreaker2")
        s.add_argument("--iterations", type=int, default=T["iterations"]); s.add_argument("--burnin", type=float, default=T["burnin"])
        s.add_argument("--seed", type=int, default=T["seed"]); s.add_argument("--min-tips", type=int, default=T["min_tips"])
        s.add_argument("--gen-mean", type=float, default=T["gen_mean_days"], help="generation time mean, days (PLACEHOLDER default)")
        s.add_argument("--gen-sd", type=float, default=T["gen_sd_days"]); s.add_argument("--samp-mean", type=float, default=T["samp_mean_days"],
                       help="infection-to-collection delay mean, days (PLACEHOLDER default)")
        s.add_argument("--samp-sd", type=float, default=T["samp_sd_days"]); s.add_argument("--include-refs", action="store_true")

    s = add("transmission-prepare", "write TransPhylo / outbreaker2 inputs, or say why they cannot be made", cmd_transmission_prepare)
    t_args(s)
    s = add("transmission-run", "transmission-tree inference (hypothesis only): prepare, Rscript, tidy tables, caveat file", cmd_transmission_run)
    t_args(s); s.add_argument("--status")
    s = add("transmission-summary", "read an R result prefix (<prefix>_links.tsv, _params.tsv) into the tidy outputs", cmd_transmission_summary)
    t_args(s); s.add_argument("--prefix", required=True)
