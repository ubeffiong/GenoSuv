"""Commands for the optional de novo assembly and epitope/glycosylation modules (registered by cli.py when this file exists).

  denovo-select     does this sample need a de novo assembly?  (writes <sample>.denovo_decision.tsv, prints yes|no)
  denovo-annotate   place contigs on the reference panel (minimap2) and write the summary + genomes
  denovo-run        select + assemble + annotate one sample (what the pipeline step runs)
  denovo-merge      combine the per-sample files of a folder
  epitope-predict   predicted MHC class I binding of reference vs sample peptides around every protein change
  epitope-summary   per-sample and per-variant tables from epitope-predict output
  glyco-scan        N-glycosylation sequons retained / lost / gained (optionally with NetNGlyc output)
"""
from __future__ import annotations

import sys
from pathlib import Path

from . import denovo, epitope, mapstats, pathogens
from .seqio import read_fasta


def _ref_protein(path: str | None) -> str:
    prof = pathogens.active()
    if path:
        raw = Path(path).read_text(encoding="utf-8", errors="replace").strip()
        return "".join(l.strip() for l in raw.splitlines() if not l.startswith(">")).upper()
    if prof.antigen:
        return prof.antigen["protein"].upper()
    raise ValueError(f"no reference protein: give --ref-protein, or use a pathogen profile that has a gene of interest ({prof.name} has none)")


# ------------------------------------------------------------------ de novo
def cmd_denovo_select(a):
    cons = denovo._fasta_or_empty(a.consensus)
    fs = mapstats.parse_flagstat(a.flagstat) if a.flagstat and Path(a.flagstat).exists() else None
    has = bool(a.reads) and Path(a.reads).exists() and Path(a.reads).stat().st_size > 0
    d = denovo.decide(a.sample, cons, fs, a.when, a.min_completeness, a.min_mapped, has)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    denovo.write_tsv([d], out / f"{a.sample}.denovo_decision.tsv", denovo.DECISION_COLUMNS)
    print(d["decision"])
    print(f"{a.sample}: {d['reasons']}", file=sys.stderr)


def cmd_denovo_annotate(a):
    contigs = read_fasta(a.contigs)
    refs = read_fasta(a.refs)
    hits = denovo.run_minimap2(a.contigs, a.refs, a.threads)
    cons = denovo._fasta_or_empty(a.consensus)
    rows, fasta = denovo.annotate(a.sample, contigs, refs, hits, a.assembler, a.min_cover, pathogens.active(),
                                  denovo.segment_completeness(cons) if cons else None)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    denovo.write_tsv(rows, out / f"{a.sample}.denovo_summary.tsv", denovo.DENOVO_COLUMNS)
    if fasta:
        from .seqio import write_fasta
        write_fasta(fasta, out / f"{a.sample}.denovo_genomes.fasta")
    print(f"{a.sample}: " + ", ".join(f"{r['segment']} {r['status']}" for r in rows))


def cmd_denovo_run(a):
    res = denovo.run_sample(a.sample, a.reads1, a.reads2 or None, a.consensus, a.flagstat, a.refs, a.outdir, a.when, a.assembler, a.min_completeness,
                            a.min_mapped, a.min_contig, a.min_cover, a.threads, a.mem_gb, timeout_min=a.timeout_min)
    print(f"{a.sample}: {res['decision']['decision']}" + (": " + ", ".join(f"{r['segment']} {r['status']}" for r in res["rows"]) if res["rows"] else ""))


def cmd_denovo_merge(a):
    print(denovo.merge(a.dir, a.outdir))


# ------------------------------------------------------------------ epitopes and glycans
def _status(out: Path, text: str):
    out.mkdir(parents=True, exist_ok=True)
    (out / "epitope_status.txt").write_text(text + "\n", encoding="utf-8")


def cmd_epitope_predict(a):
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "epitope_caveats.txt").write_text(epitope.CAVEATS, encoding="utf-8")
    try:
        ref = _ref_protein(a.ref_protein)
        prots = read_fasta(a.proteins) if a.proteins and Path(a.proteins).exists() and Path(a.proteins).stat().st_size else {}
        alleles = epitope.parse_alleles(a.alleles or epitope.DEFAULT_ALLELES)
        lengths = epitope.parse_lengths(a.lengths)
        if not prots:
            raise LookupError("no gene-of-interest proteins were found for these samples")
        pred = epitope.get_predictor(a.backend, a.netmhcpan or "", out)
    except (RuntimeError, LookupError, ValueError) as e:
        if a.skip_if_unavailable:
            _status(out, f"skipped: {e}")
            print(f"epitope prediction skipped: {e}", file=sys.stderr)
            return 0
        raise SystemExit(f"epitope-predict: {e}")
    rows, notes = epitope.predict_samples(ref, prots, pred, alleles, lengths, a.aff_nm, a.rank_pct)
    epitope.write_tsv(rows, out / "epitope_predictions.tsv", epitope.PRED_COLUMNS)
    srows, vrows = epitope.summarise(rows, sorted(prots))
    epitope.write_tsv(srows, out / "epitope_summary.tsv", ["sample", "windows_tested", "binder_loss_calls", "binder_gain_calls", "alleles_with_loss", "alleles_with_gain"])
    epitope.write_tsv(vrows, out / "epitope_variants.tsv", ["variant", "n_samples", "loss_calls", "gain_calls"])
    _status(out, f"ok: backend {pred.name}; {len(prots)} samples; {len(alleles)} alleles; lengths {lengths[0]}-{lengths[-1]}; binder = affinity <= {a.aff_nm} nM "
                 f"and percentile rank <= {a.rank_pct}" + "".join(f"\n{s}: {n}" for s, ns in notes.items() for n in ns))
    print(f"{len(rows)} peptide x allele predictions for {len(prots)} samples ({pred.name})")


def cmd_epitope_summary(a):
    rows = epitope.read_tsv(a.predictions)
    srows, vrows = epitope.summarise(rows)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    epitope.write_tsv(srows, out / "epitope_summary.tsv", ["sample", "windows_tested", "binder_loss_calls", "binder_gain_calls", "alleles_with_loss", "alleles_with_gain"])
    epitope.write_tsv(vrows, out / "epitope_variants.tsv", ["variant", "n_samples", "loss_calls", "gain_calls"])
    print(f"{len(srows)} samples, {len(vrows)} variants")


def cmd_glyco_scan(a):
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    try:
        ref = _ref_protein(a.ref_protein)
    except ValueError as e:
        if a.skip_if_unavailable:
            _status(out, f"skipped: {e}")
            return 0
        raise SystemExit(f"glyco-scan: {e}")
    prots = read_fasta(a.proteins) if a.proteins and Path(a.proteins).exists() and Path(a.proteins).stat().st_size else {}
    nn = None
    if a.netnglyc_output:
        nn = epitope.parse_netnglyc(Path(a.netnglyc_output).read_text(encoding="utf-8", errors="replace"))
    elif a.netnglyc:
        nn = epitope.parse_netnglyc(epitope.run_netnglyc(a.netnglyc, a.proteins))
    rows = epitope.glyco_scan(ref, prots, nn)
    epitope.write_tsv(rows, out / "glyco_scan.tsv", epitope.GLYCO_COLUMNS)
    (out / "epitope_caveats.txt").write_text(epitope.CAVEATS, encoding="utf-8")
    c = {}
    for r in rows:
        c[r["state"]] = c.get(r["state"], 0) + 1
    print(f"{len(prots)} samples: " + ", ".join(f"{k} {v}" for k, v in sorted(c.items())))


def register(sp):
    def add(name, help, f):
        s = sp.add_parser(name, help=help)
        s.set_defaults(f=f)
        return s

    s = add("denovo-select", "does this sample need a de novo assembly? prints yes or no", cmd_denovo_select)
    s.add_argument("--sample", required=True); s.add_argument("--consensus", required=True); s.add_argument("--flagstat")
    s.add_argument("--reads", help="R1 FASTQ (an empty file = no reads)")
    s.add_argument("--when", choices=denovo.WHEN, default="divergent")
    s.add_argument("--min-completeness", type=float, default=0.9); s.add_argument("--min-mapped", type=float, default=0.2)
    s.add_argument("--outdir", default=".")

    s = add("denovo-annotate", "place assembled contigs on the reference panel and report them", cmd_denovo_annotate)
    s.add_argument("--sample", required=True); s.add_argument("--contigs", required=True); s.add_argument("--refs", required=True)
    s.add_argument("--assembler", default=""); s.add_argument("--consensus", help="the reference-based consensus, for comparison")
    s.add_argument("--min-cover", type=float, default=0.5); s.add_argument("--threads", type=int, default=2); s.add_argument("--outdir", default=".")

    s = add("denovo-run", "decide, assemble (SPAdes/MEGAHIT) and annotate one sample", cmd_denovo_run)
    s.add_argument("--sample", required=True); s.add_argument("--reads1", required=True); s.add_argument("--reads2")
    s.add_argument("--consensus", required=True); s.add_argument("--flagstat"); s.add_argument("--refs", required=True)
    s.add_argument("--when", choices=denovo.WHEN, default="divergent"); s.add_argument("--assembler", choices=denovo.ASSEMBLERS, default="spades")
    s.add_argument("--min-completeness", type=float, default=0.9); s.add_argument("--min-mapped", type=float, default=0.2)
    s.add_argument("--min-contig", type=int, default=500); s.add_argument("--min-cover", type=float, default=0.5)
    s.add_argument("--threads", type=int, default=4); s.add_argument("--mem-gb", type=int, default=8); s.add_argument("--outdir", default=".")
    s.add_argument("--timeout-min", type=float, default=60.0, help="stop an assembler that runs longer than this many minutes (0 = no limit)")

    s = add("denovo-merge", "combine the per-sample de novo files in a folder", cmd_denovo_merge)
    s.add_argument("dir"); s.add_argument("--outdir", default=".")

    s = add("epitope-predict", "predicted MHC class I binding of reference vs sample peptides around each protein change", cmd_epitope_predict)
    s.add_argument("--proteins", required=True, help="gpc_proteins.faa: one protein per sample")
    s.add_argument("--ref-protein", help="reference protein FASTA (default: the pathogen profile's gene of interest)")
    s.add_argument("--alleles", help="comma-separated HLA class I alleles (default: a short list of widely used reference alleles, NOT population-matched)")
    s.add_argument("--backend", choices=["auto", "mhcflurry", "netmhcpan"], default="auto")
    s.add_argument("--netmhcpan", help="path of your own NetMHCpan installation (licensed software)")
    s.add_argument("--lengths", default="8-11"); s.add_argument("--aff-nm", type=float, default=500.0); s.add_argument("--rank-pct", type=float, default=2.0)
    s.add_argument("--skip-if-unavailable", action="store_true", help="write epitope_status.txt and exit 0 when no predictor or protein is available")
    s.add_argument("--outdir", default=".")

    s = add("epitope-summary", "per-sample and per-variant tables from epitope_predictions.tsv", cmd_epitope_summary)
    s.add_argument("predictions"); s.add_argument("--outdir", default=".")

    s = add("glyco-scan", "N-glycosylation sequons retained / lost / gained against the reference", cmd_glyco_scan)
    s.add_argument("--proteins", required=True); s.add_argument("--ref-protein")
    s.add_argument("--netnglyc", help="path of your own NetNGlyc installation (licensed software)")
    s.add_argument("--netnglyc-output", help="a saved NetNGlyc output file to read instead of running it")
    s.add_argument("--skip-if-unavailable", action="store_true"); s.add_argument("--outdir", default=".")
