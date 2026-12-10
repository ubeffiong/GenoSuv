"""Commands for choosing and starting a study: `genosuv plan` and `genosuv import-study`."""
from __future__ import annotations

import json
import sys


def _kv(items) -> dict:
    out = {}
    for it in items or []:
        k, _, v = it.partition("=")
        out[k.strip()] = v.strip()
    return out


def cmd_plan(a):
    from . import studies
    params = _kv(a.set)
    for k in ("study", "stages", "skip_stages", "run_dir", "fastq_dir", "fasta_dir", "alignment_dir", "tree_dir", "assays", "ref_protein"):
        v = getattr(a, k, None)
        if v:
            params[k] = v
    if a.on:
        for n in a.on:
            params[n if n.startswith("run_") else "run_" + n] = "true"
    try:
        plan = studies.plan_for(params)
    except studies.PlanError as e:
        print("ERROR: " + str(e), file=sys.stderr)
        return 1
    if a.json:
        print(json.dumps(plan, indent=1))
        return 0
    print(f"study: {params.get('study', 'full')}   input: {studies.entry_for(params.get('run_dir'), params.get('fastq_dir'), params.get('fasta_dir'), params.get('alignment_dir'), params.get('tree_dir'))}")
    mark = {"run": "RUN ", "auto": "AUTO", "off": "off ", "skipped": "skip", "unavailable": "n/a "}
    for r in plan:
        if r["state"] == "off" and not a.all:
            continue
        print(f"  {mark[r['state']]}  {r['id']:<14} {r['title']}" + (f"  ({r['reason']})" if r["reason"] else ""))
    return 0


def cmd_import_study(a):
    from . import studyio
    try:
        res = studyio.import_study(a.outdir, a.genomes_dir, a.alignment_dir, a.tree_dir, a.metadata)
    except studyio.StudyInputError as e:
        print("ERROR: " + str(e), file=sys.stderr)
        return 1
    if a.json:
        print(json.dumps(res, default=str))
    else:
        print(f"imported {res['samples']} sample(s) into {a.outdir}")
        for r in res["rows"]:
            print(f"  {r['kind']:<9} {r['segment']:<4} {r['sample']} {r['length']} {r['note']}")
        for w in res["warnings"][:15]:
            print("  warning:", w)
    return 0


def cmd_cohort(a):
    from . import cohorts
    if a.action == "list":
        for c in cohorts.describe():
            print(f"{c['id']:<22} {c['pathogen']:<10} {c['title']}")
            print(f"    {c['description']}")
        return 0
    if not a.id:
        print("ERROR: name a cohort (see `genosuv cohort list`)", file=sys.stderr)
        return 1
    try:
        r = cohorts.fetch(a.id, a.outdir, a.n)
    except (ValueError, OSError) as e:
        print("ERROR: " + str(e), file=sys.stderr)
        return 1
    print(f"fetched {r['n']} genomes ({r['dates'][0]} to {r['dates'][1]}) into {r['dir']}")
    print(f"  use: genosuv --pathogen {cohorts.COHORTS[a.id]['pathogen']} ... --fasta_dir {r['dir']}/genomes --metadata {r['dir']}/metadata.tsv")
    return 0


def cmd_fetch(a):
    from . import fetchacc, pathogens
    try:
        r = fetchacc.fetch(a.accessions, a.outdir, a.max_pairs, pathogens.active())
    except fetchacc.FetchError as e:
        print("ERROR: " + str(e), file=sys.stderr)
        return 1
    flag = "--fasta_dir" if r["kind"] == "fasta" else "--fastq_dir"
    print(f"fetched {r['n']} {'genome' if r['kind'] == 'fasta' else 'sample'}{'' if r['n'] == 1 else 's'} into {r['dir']}")
    for w in r["warnings"]:
        print("  warning:", w)
    print(f"  use: {flag} {r['input']} --metadata {r['metadata']}")
    return 0


def cmd_context(a):
    from . import context, fetchacc, pathogens
    from . import metadata as md
    rows = []
    if a.focal_metadata:
        try:
            rows = md.read_table(a.focal_metadata)
            rows = [{"collection_date": r.get("collection_date") or r.get("Collection date") or r.get("date") or "",
                     "country": r.get("country") or r.get("Country") or ""} for r in rows]
        except (OSError, ValueError) as e:
            print("ERROR: " + str(e), file=sys.stderr)
            return 1
    excl = list(a.exclude or [])
    try:
        countries = [c for x in (a.country or []) for c in str(x).split(",") if c.strip()] or None
        man = context.build(pathogens.active(), a.outdir, a.n, a.strategy, rows, excl, countries, a.since or None, a.until or None, window=a.window)
    except fetchacc.FetchError as e:
        print("ERROR: " + str(e), file=sys.stderr)
        return 1
    print(f"context: {len(man['accessions'])} public genome(s) chosen by {man['strategy']} -> {a.outdir}/context.fasta")
    for seg, v in man["segments"].items():
        print(f"  {seg}: searched {v['searched']}, kept {v['kept']}, dropped {v['dropped']}")
    print(f"  use: --context_fasta {a.outdir}/context.fasta")
    return 0


def register(sp):
    s = sp.add_parser("fetch", help="fetch a chosen isolate by accession: a GenBank genome (MZ123456.1) or sequencing run (SRR1234567)")
    s.add_argument("accessions", nargs="+")
    s.add_argument("--outdir", default="fetched")
    s.add_argument("--max-pairs", type=int, default=0, help="reads: keep only the first N read pairs (0 = the whole run)")
    s.set_defaults(f=cmd_fetch)

    s = sp.add_parser("context", help="fetch public genomes of this pathogen as context for a tree (your isolate among published ones)")
    s.add_argument("--outdir", default="context")
    s.add_argument("--n", type=int, default=50, help="genomes per segment")
    s.add_argument("--strategy", choices=["closest", "temporal_uniform", "geographic_weighted", "max_diversity"], default="closest")
    s.add_argument("--focal-metadata", help="your samples' table (collection_date, country): the choice is steered towards their time and place")
    s.add_argument("--country", action="append", help="only genomes from this place; repeatable or comma list. A country name, @samples (the countries in your metadata, the "
                                                      "default), @any (no filter), or a group: @west_africa @central_africa @east_africa @southern_africa @north_africa @africa @europe @asia @americas @oceania")
    s.add_argument("--window", choices=["auto", "wide", "any"], default="auto", help="time window when --since/--until are not given: the years of your samples +/- 1 (auto), +/- 2 (wide), or any time")
    s.add_argument("--since"); s.add_argument("--until")
    s.add_argument("--exclude", action="append", help="accession to leave out (your own isolate); repeatable")
    s.set_defaults(f=cmd_context)

    s = sp.add_parser("cohort", help="list or fetch an example cohort of real public genomes from NCBI (optional; for trying a study)")
    s.add_argument("action", choices=["list", "fetch"])
    s.add_argument("id", nargs="?")
    s.add_argument("--outdir", default="cohort"); s.add_argument("--n", type=int, help="how many genomes (default: the cohort's own)")
    s.set_defaults(f=cmd_cohort)

    s = sp.add_parser("plan", help="which stages run for a study (and why), without running anything")
    s.add_argument("--study", help="full, phylo, typing, genome_qc, antigen, assays, surveillance")
    s.add_argument("--stages", help="run exactly these stages (comma list); prerequisites are added")
    s.add_argument("--skip-stages", dest="skip_stages", help="never run these stages (comma list)")
    s.add_argument("--run-dir"); s.add_argument("--fastq-dir"); s.add_argument("--fasta-dir")
    s.add_argument("--alignment-dir"); s.add_argument("--tree-dir")
    s.add_argument("--assays"); s.add_argument("--ref-protein", "--ref-gpc", dest="ref_protein", help="reference protein of the gene of interest (--ref-gpc is the old name)")
    s.add_argument("--on", action="append", help="switch an optional module on (treetime, beast, ...); repeatable")
    s.add_argument("--set", action="append", help="name=value for any other setting; repeatable")
    s.add_argument("--all", action="store_true", help="also list the stages that are off")
    s.add_argument("--json", action="store_true")
    s.set_defaults(f=cmd_plan)

    s = sp.add_parser("import-study", help="check a folder of genomes, a ready alignment or a ready tree and write what the workflow reads")
    s.add_argument("--outdir", required=True)
    s.add_argument("--genomes-dir"); s.add_argument("--alignment-dir"); s.add_argument("--tree-dir")
    s.add_argument("--metadata", help="optional table (.xlsx/.csv/.tsv), any column names")
    s.add_argument("--json", action="store_true")
    s.set_defaults(f=cmd_import_study)
