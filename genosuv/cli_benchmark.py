"""`genosuv benchmark-plan`: a reproducible benchmark plan against reference pipelines, and collection of their results.

    genosuv benchmark-plan --list
    genosuv benchmark-plan DATASET --outdir PLAN_DIR [--set key=value ...]
    genosuv benchmark-plan --collect MANIFEST.json --results-dir RESULTS_DIR

Plans and scripts only; it runs no pipeline and downloads nothing. See docs/BENCHMARKING.md.
"""
from __future__ import annotations


def cmd_benchmark_plan(a):
    from . import benchmark_run as B
    try:
        if a.list:
            for i, d in B.datasets().items():
                print(f"{i}\t{d['class']}\t{d['pathogen']}\t{len(d['accessions'])} accession(s)")
            return 0
        if a.collect:
            if not a.results_dir:
                print("--collect needs --results-dir")
                return 2
            got = B.collect(a.collect, a.results_dir)
            print(f"wrote {got['rows']} rows for {', '.join(got['references'])} to {got['tsv']} (concordance, neither pipeline is truth)")
            return 0
        if not a.dataset or not a.outdir:
            print("give DATASET and --outdir, or --list, or --collect")
            return 2
        vals = {}
        for kv in a.set or []:
            k, sep, v = kv.partition("=")
            if not sep or not k:
                print(f"--set needs key=value, not {kv!r}")
                return 2
            vals[k] = v
        got = B.plan(B.load_dataset(a.dataset), a.outdir, vals)
        print(f"wrote {got['plan']}, {len(got['scripts'])} script(s) and {got['manifest_template']}; manual steps for: {', '.join(got['manual']) or 'none'}")
        return 0
    except B.BenchmarkError as ex:
        print(f"benchmark-plan: {ex}")
        return 2


def register(sp):
    s = sp.add_parser("benchmark-plan", help="write a plan and scripts for benchmarking against reference pipelines, or collect their results into the comparison")
    s.add_argument("dataset", nargs="?", help="a shipped dataset id (see --list) or a dataset JSON path")
    s.add_argument("--outdir", help="where to write plan.md, the scripts and the manifest template")
    s.add_argument("--set", action="append", help="placeholder value for the scripts, key=value (repeatable)")
    s.add_argument("--list", action="store_true", help="list the shipped datasets")
    s.add_argument("--collect", metavar="MANIFEST", help="compare the files named in this manifest")
    s.add_argument("--results-dir", help="results folder; the comparison goes to RESULTS_DIR/21_benchmark")
    s.set_defaults(f=cmd_benchmark_plan)
