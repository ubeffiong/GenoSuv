"""Commands for the optional publishing modules: `qreport` (Quarto report) and `submit-package` (ENA / Pathoplexus package).

Registered by genosuv.cli when this file exists. Neither command uploads anything.
"""
from __future__ import annotations

from pathlib import Path


def cmd_qreport(a):
    from . import qreport
    info = qreport.build_qmd(a.results, a.outdir, run_name=a.run_name, run_dir=a.run_dir, k=a.k, per_sample=a.per_sample)
    print(f"report.qmd written: {info['qmd']} ({len(info['sections'])} section(s))")
    for w in info["warnings"]:
        print("warning:", w)
    if a.no_render:
        print("not rendered (--no-render). Render it with: quarto render report.qmd --to html")
        return 0
    res = qreport.render(info["qmd"], formats=a.formats)
    print(res["status"])
    return 0                                    # a report that could not be rendered must never fail a run


def cmd_submit_package(a):
    from . import export, submission_pkg
    try:
        salt = export.resolve_salt(a.salt, a.salt_file)
        res = submission_pkg.build_package(
            a.table, a.outdir, a.target, salt=salt, confirm_release=a.confirm_release, institution=a.institution or "", fasta=a.fasta or None,
            results_dir=a.results, k=a.k, min_completeness=a.min_completeness, include_partial=a.include_partial, collector=a.collector_name or "",
            specimen=a.specimen_type or "", study=a.study or "", sample_accessions=a.sample_accessions, platform=a.platform or "",
            authors=a.authors or "", affiliation=a.affiliation or "", terms=a.data_use_terms or "", restricted_until=a.restricted_until or "",
            pathoplexus_organism=a.pathoplexus_organism, instrument=a.instrument or "", protocol=a.protocol or "", online=a.online)
    except ValueError as e:
        print("REFUSED:", e)
        return 1
    print(f"{res['status']} -> {res['folder']}")
    for name, t in res["targets"].items():
        print(f"  {name}: {t.get('samples', 0)} sample(s), {t.get('blocking', 0)} blocking problem(s)" + (f" ({t['note']})" if t.get("unsupported") else ""))
    print("Nothing was uploaded. Read validation_report.tsv and the README in each folder.")
    return 0


def register(sp):
    s = sp.add_parser("qreport", help="Quarto report (report.qmd) from a run's results folder; renders to HTML/DOCX when quarto is installed")
    s.add_argument("results", help="the run's results folder (the one holding 11_summary/ ...)")
    s.add_argument("--outdir", help="default: <results>/27_quarto")
    s.add_argument("--run-name"); s.add_argument("--run-dir", help="folder holding params_used.json (default: the parent of results)")
    s.add_argument("--formats", nargs="+", default=["html"], choices=["html", "docx"])
    s.add_argument("--k", type=int, default=5, help="small counts below this are suppressed (never below %d)" % 3)
    s.add_argument("--per-sample", dest="per_sample", action="store_true", help="print one-row-per-sample tables (internal use; lab ids are still never printed)")
    s.add_argument("--no-render", dest="no_render", action="store_true"); s.set_defaults(f=cmd_qreport)

    s = sp.add_parser("submit-package", help="one folder per repository (ENA, Pathoplexus) with metadata, FASTA, manifests, a validation report and upload steps; uploads nothing")
    s.add_argument("table", help="sample_table.tsv"); s.add_argument("--outdir", required=True)
    s.add_argument("--target", choices=["ena", "pathoplexus", "both"], default="both")
    s.add_argument("--fasta", nargs="+", help="consensus FASTA file(s)/folder(s) with records named <sample_id>|<segment>")
    s.add_argument("--results", help="results folder: used to check the aliases against 13_exports/release/public_release_metadata.csv")
    s.add_argument("--salt"); s.add_argument("--salt-file", dest="salt_file")
    s.add_argument("--confirm-release", dest="confirm_release", action="store_true",
                   help="you confirm consent/ethics approval and the data-sharing agreement cover public release")
    s.add_argument("--k", type=int, default=5); s.add_argument("--min-completeness", dest="min_completeness", type=float, default=0.9)
    s.add_argument("--include-partial", dest="include_partial", action="store_true")
    s.add_argument("--institution", help="collecting institution (ENA, required)"); s.add_argument("--collector-name", dest="collector_name", help="collector (ENA, required)")
    s.add_argument("--specimen-type", dest="specimen_type"); s.add_argument("--study", help="ENA study accession PRJEB...")
    s.add_argument("--sample-accessions", dest="sample_accessions", help="tsv with sample_alias and accession (from the ENA sample receipt)")
    s.add_argument("--platform", help="sequencing platform for the ENA manifest, e.g. 'Illumina NextSeq 500'")
    s.add_argument("--authors", help="Pathoplexus: 'Surname, Given; Surname, Given'"); s.add_argument("--affiliation")
    s.add_argument("--data-use-terms", dest="data_use_terms", choices=["open", "restricted"], help="Pathoplexus terms: your decision, no default")
    s.add_argument("--restricted-until", dest="restricted_until"); s.add_argument("--pathoplexus-organism", dest="pathoplexus_organism")
    s.add_argument("--instrument"); s.add_argument("--protocol")
    s.add_argument("--online", action="store_true", help="read Pathoplexus's live metadata template (network)")
    s.set_defaults(f=cmd_submit_package)
