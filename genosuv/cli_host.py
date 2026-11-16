"""`fetch-host`: download the human reference genome from NCBI for host read removal (see genosuv.hostref).

Registered by genosuv.cli when this file exists. It fetches a public reference only; no sample data is read or sent.
"""
from __future__ import annotations


def cmd_fetch_host(a):
    from . import hostref
    try:
        res = hostref.fetch(a.which, a.dest)
    except hostref.HostRefError as e:
        print("ERROR:", e)
        return 1
    print("HOST_REF=" + res["path"])                        # the settings page reads this line to fill in the field
    print(f"{res['accession']}: {res['bytes'] / 1e9:.2f} GB" + (" (already present, not downloaded again)" if res["reused"] else ""))
    return 0


def cmd_fetch_ref(a):
    from . import fetchacc, fetchref, pathogens
    try:
        if a.what == "targets":
            from . import amr_inputs
            if not a.targets_file:
                print("ERROR: --targets is needed: the table naming the drug targets to fetch proteins for")
                return 1
            prof = pathogens.load(a.pathogen or pathogens.DEFAULT)
            rows, problems = amr_inputs.read_targets(a.targets_file, [x["id"] for x in prof.segments])
            for x in problems:
                print(f"line {x['line']}: {x['code']}: {x['message']}")
            if not rows:
                print("ERROR: no usable target row (every row needs a source)")
                return 1
            r = fetchref.target_proteins(prof, rows, a.dest)
            for tid, rec in sorted(r["proteins"].items()):
                print(f"{tid}: {rec['accession'] or '(local)'}, {rec['length']} amino acids from {rec['source']}")
            for x in r["problems"]:
                print("PROBLEM:", x["message"])
            if not r["proteins"]:
                print("ERROR: no target protein could be fetched; nothing was written")
                return 1
            print("Positions in the screen follow these proteins. Put the path in the target table's ref_protein_file column, or keep the accessions in ref_accession.")
        elif a.what == "protein":
            prof = pathogens.load(a.pathogen or pathogens.DEFAULT)
            r = fetchref.reference_protein(prof, a.dest, accession=a.accession or "")
            print(f"{r['protein_id']}: {r['length']} amino acids from {r['source']}")
            print("NOTE:", r["note"])
        else:
            orgs = [o for o in (a.organisms or "").replace("\n", ";").split(";") if o.strip()] or fetchref.SUGGESTED_OFFTARGETS
            r = fetchref.related_genomes(orgs, a.dest)
            for x in r["records"]:
                print(f"{x['accession']}: {x['length']} bases ({x['organism']})")
            if r["missing"]:
                print("WARNING: no RefSeq genome found for: " + ", ".join(r["missing"]))
    except (fetchacc.FetchError, pathogens.ProfileError, ValueError) as e:
        print("ERROR:", e)
        return 1
    print("FETCHED_FILE=" + r["path"])                      # the settings page reads this line to fill in the field
    return 0


def cmd_install_viewer(a):
    from . import viewers
    try:
        r = viewers.install(a.tool)
    except viewers.ViewerError as e:
        print("ERROR:", e)
        return 1
    print("VIEWER_READY=" + r["exe"])
    return 0


def register(sp):
    s = sp.add_parser("install-viewer", help="install a desktop viewer for result files (AliView, FigTree, TreeViewer): portable, checksum-verified, no administrator rights")
    s.add_argument("--tool", required=True, choices=["aliview", "figtree", "treeviewer"])
    s.set_defaults(f=cmd_install_viewer)

    s = sp.add_parser("fetch-ref", help="fetch a reference file from NCBI: the gene-of-interest protein, or RefSeq genomes of other organisms for assay specificity")
    s.add_argument("--what", required=True, choices=["protein", "offtarget", "targets"])
    s.add_argument("--dest", required=True, help="folder to write the FASTA into")
    s.add_argument("--pathogen", help="pathogen profile id (protein)"); s.add_argument("--accession", help="protein accession (NP_...) or genome record to read it from")
    s.add_argument("--organisms", help="organism names separated by ';' (offtarget; default: a suggested differential list)")
    s.add_argument("--targets", dest="targets_file", help="resistance_targets.tsv (targets): the reference protein of each drug target is fetched and its accession recorded")
    s.set_defaults(f=cmd_fetch_ref)

    s = sp.add_parser("fetch-host", help="download the human reference genome from NCBI for host read removal (about 1 GB download, 3 GB on disk)")
    s.add_argument("--which", default="t2t", choices=["t2t", "grch38"], help="t2t = T2T-CHM13v2.0 (recommended); grch38 = GRCh38.p14")
    s.add_argument("--dest", required=True, help="folder to keep it in (needs about 5 GB free while it runs)")
    s.set_defaults(f=cmd_fetch_host)
