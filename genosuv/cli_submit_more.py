"""`genosuv submit-ncbi`: BioSample + GenBank source-modifier files for NCBI, written locally for you to review and submit yourself.

GenoSuv never uploads. GISAID is deliberately not offered: its batch-upload format is not publicly documented (see submission_ncbi).
"""
from __future__ import annotations


def cmd_submit_ncbi(a):
    from . import export, submission_ncbi as sn
    try:
        salt = export.resolve_salt(a.salt, a.salt_file)
        res = sn.build_package(a.table, a.outdir, package=a.package, salt=salt, confirm_release=a.confirm_release, collected_by=a.collected_by or "",
                               host_disease=a.host_disease or "", isolation_source=a.isolation_source or "", lat_lon=a.lat_lon or "", fasta=a.fasta or None,
                               results_dir=a.results, k=a.k, min_completeness=a.min_completeness, include_partial=a.include_partial, draft=a.draft)
    except ValueError as e:                     # SubmissionRefused is a ValueError
        print("REFUSED:", e)
        return 1
    print(f"{res['status']} -> {res['folder']} ({res['samples']} sample(s), {res['sequences']} sequence(s))")
    print("Nothing was uploaded. Read README.txt and validation_report.tsv, then submit it yourself.")
    return 0


def register(sp):
    s = sp.add_parser("submit-ncbi", help="NCBI BioSample attributes + GenBank source-modifier table from the anonymised release; uploads nothing")
    s.add_argument("table", help="sample_table.tsv"); s.add_argument("--outdir", required=True)
    s.add_argument("--package", choices=["pathogen-cl", "virus"], default="pathogen-cl",
                   help="BioSample package: pathogen-cl = Pathogen.cl.1.0 (NCBI says viral pathogens use this), virus = Virus.1.0 (not disease-associated)")
    s.add_argument("--fasta", nargs="+", help="consensus FASTA file(s)/folder(s) with records named <sample_id>|<segment>")
    s.add_argument("--results", help="results folder: aliases are checked against 13_exports/release/public_release_metadata.csv")
    s.add_argument("--salt"); s.add_argument("--salt-file", dest="salt_file")
    s.add_argument("--confirm-release", dest="confirm_release", action="store_true", help="you confirm consent/ethics approval and the data-sharing agreement cover public release")
    s.add_argument("--k", type=int, default=5); s.add_argument("--min-completeness", dest="min_completeness", type=float, default=0.9)
    s.add_argument("--include-partial", dest="include_partial", action="store_true")
    s.add_argument("--collected-by", dest="collected_by", help="person or institute that collected the samples (mandatory in Pathogen.cl.1.0)")
    s.add_argument("--host-disease", dest="host_disease", help="disease name from the BioPortal/MeSH vocabulary (mandatory in Pathogen.cl.1.0)")
    s.add_argument("--isolation-source", dest="isolation_source", help="sample type, e.g. 'serum' (mandatory)")
    s.add_argument("--lat-lon", dest="lat_lon", help="a coarse coordinate you are willing to publish, e.g. '9.08 N 7.40 E' (mandatory in Pathogen.cl.1.0)")
    s.add_argument("--draft", action="store_true", help="write the files even when required fields are missing (status NOT READY, see validation_report.tsv)")
    s.set_defaults(f=cmd_submit_ncbi)
