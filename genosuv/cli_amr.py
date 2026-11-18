"""`genosuv amr`: screen consensus genomes at the antiviral drug-target sites a user supplied.

Reads the user's sourced tables (genosuv.amr_inputs), runs the screen (genosuv.amr) and writes 30_amr/.
It ships no markers of its own: without a marker table the command stops and says what is missing, which is a
blocked state, not a finding. Nothing here interprets: variation at a drug-target site is not resistance.
"""
from __future__ import annotations

import json
from pathlib import Path

OUTDIR = "30_amr"


def _read_fasta(path) -> dict:
    from .seqio import read_fasta
    return read_fasta(str(path))


def _sample_of(name: str) -> tuple:
    """Consensus headers are written as 'sample|segment' by the pipeline; a bare name counts as one segment."""
    head = str(name).split()[0]
    if "|" in head:
        sample, seg = head.rsplit("|", 1)
        return sample, seg
    return head, ""


def _write_tsv(path: Path, columns: list, rows: list) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")                  # write then rename, so an interrupted run leaves no half file
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c, "")) for c in columns) + "\n")
    tmp.replace(path)


def _tree_origins(tree_path, sites, min_tips: int = 10) -> tuple:
    """Per marker: how many tips carry it and the fewest separate origins the tree needs.

    A tip that could not be read takes no part at all, rather than counting as a non-carrier, and the
    reconstruction prefers the non-carrier state where it cannot choose, so it never quietly decides that the
    ancestor already carried the change. Fewer than `min_tips` readable tips and the marker is left out.
    """
    from . import amr, phylo
    try:
        root, nodes = phylo.parse_newick(Path(tree_path).read_text(encoding="utf-8"))
    except (OSError, ValueError) as e:
        return [], {"code": "tree_unreadable", "message": f"the tree could not be read ({type(e).__name__})"}
    tips = [n for n in nodes if not n.children and n.name]
    by_sample = {}
    for node in tips:
        by_sample.setdefault(str(node.name).split("|")[0], node.name)
    out = []
    for mid in sorted({r["marker_id"] for r in sites}):
        states = {}
        carriers = 0
        for r in sites:
            if r["marker_id"] != mid or not amr.is_callable(r["state"]):
                continue
            name = by_sample.get(r["sample"])
            if not name:
                continue
            carrier = r["state"] in ("marker_alt", "variant")
            states[name] = "carrier" if carrier else "other"
            carriers += int(carrier)
        if len(states) < min_tips:
            out.append({"marker_id": mid, "tips": len(states), "carriers": carriers, "origins": "", "ratio": "",
                        "note": f"fewer than {min_tips} readable tips on the tree"})
            continue
        got = phylo.fitch_states(root, nodes, states, prefer="other")
        m = int(got["introductions"].get("carrier", 0))
        out.append({"marker_id": mid, "tips": len(states), "carriers": carriers, "origins": m,
                    "ratio": round(carriers / m, 2) if m else "", "note": ""})
    return out, None


def cmd_amr(a):
    from . import amr, amr_inputs, pathogens
    outdir = Path(a.outdir or OUTDIR)
    prof = None
    try:
        prof = pathogens.load(a.pathogen) if a.pathogen else None
    except Exception:                                              # noqa: BLE001 - an unknown profile only costs the segment check
        prof = None
    segments = [s["id"] for s in prof.segments] if prof else None
    chk = amr_inputs.check(a.targets, a.markers, a.regions, a.phenotypes, segments=segments)
    blocking = [p for p in chk["problems"] if p["code"] in ("file_missing",)]
    for p in chk["problems"]:
        print(f"{p.get('table', '?')} line {p['line']}: {p['code']}: {p['message']}")
    if not chk["targets"] or not chk["markers"]:
        print("ERROR: the screen needs a target table and a marker table, each row with a source. Nothing was written.")
        print("       templates: genosuv/data/amr_targets_template.tsv and genosuv/data/amr_markers_template.tsv")
        return 1 if blocking or not chk["targets"] else 1
    ref_proteins = {}
    for t in chk["targets"]:
        if t.get("ref_protein_file") and Path(t["ref_protein_file"]).is_file():
            seqs = _read_fasta(t["ref_protein_file"])
            if seqs:
                ref_proteins[t["target_id"]] = list(seqs.values())[0].upper()
    missing_ref = [t["target_id"] for t in chk["targets"] if t["target_id"] not in ref_proteins]
    if missing_ref:
        print("ERROR: no reference protein for: " + ", ".join(missing_ref))
        print("       give ref_protein_file in the target table, or fetch it with: genosuv fetch-ref --what protein")
        return 1
    samples: dict = {}
    for name, seq in _read_fasta(a.consensus).items():
        sample, seg = _sample_of(name)
        samples.setdefault(sample, {})[seg or (segments[0] if segments else "S")] = seq
    if not samples:
        print(f"ERROR: no sequences were read from {a.consensus}")
        return 1
    res = amr.screen(samples, chk["targets"], chk["markers"], ref_proteins, chk["regions"], min_identity=float(a.min_identity))
    minor, minor_report = [], {}
    if a.isnv and Path(a.isnv).is_file():
        from . import metadata
        orfs = {}
        for t in chk["targets"]:
            for sample, segs in samples.items():
                seq = segs.get(t["segment"], "")
                if seq:
                    orfs[(sample, t["target_id"])] = amr.extract_orf(seq, ref_proteins[t["target_id"]], float(a.min_identity))
        minor, minor_report = amr.minority_at_markers(metadata.read_tsv(a.isnv), res["sites"], orfs,
                                                      min_depth=int(a.minor_min_depth), min_af=float(a.minor_min_af))
    _write_tsv(outdir / "amr_sites.tsv", ["sample", "target_id", "marker_id", "position", "ref_aa", "sample_aa", "codon", "state", "reason", "aln_identity", "note", "codon_index"], res["sites"])
    _write_tsv(outdir / "amr_callable.tsv", ["target_id", "marker_id", "step", "n", "reason", "count"], res["funnel"])
    origins, origins_problem = ([], None)
    if a.tree and Path(a.tree).is_file():
        origins, origins_problem = _tree_origins(a.tree, res["sites"])
        if origins_problem:
            print("WARNING:", origins_problem["message"])
    _write_tsv(outdir / "amr_origins.tsv", ["marker_id", "tips", "carriers", "origins", "ratio", "note"], origins)
    _write_tsv(outdir / "amr_track.tsv", ["target_id", "position", "ref_aa", "n_callable", "n_variant", "entropy_bits", "known_marker"], res.get("tracks", []))
    _write_tsv(outdir / "amr_regions.tsv", ["target_id", "region", "position", "ref_aa", "n_callable", "alt_aa", "alt_n", "entropy_bits", "known_marker"], res["regions"])
    _write_tsv(outdir / "amr_minor.tsv", ["sample", "target_id", "marker_id", "position", "major_aa", "minor_aa", "alt_freq", "depth", "assessable", "passes_gates", "status", "reason"], minor)
    status = {"version": 1, "inputs": chk["files"], "problems": chk["problems"],
              "depth_check": "consensus_masking_only" if not a.isnv else "isnv_table",
              "coordinate_frame": "the consensus of each sample, which is built on the mapping reference, so within-host variant positions share its coordinates; an indel breaks that and shows up as rows landing outside every target gene",
              "minority_mapping": minor_report,
              "origins": {"computed": bool(origins), "problem": origins_problem},
              "targets": [{"id": t["target_id"], "gene": t["gene"], "segment": t["segment"], "numbering": t["numbering"],
                           "accession": t.get("ref_accession", ""), "length": len(ref_proteins[t["target_id"]]), "source": t["source"]} for t in chk["targets"]],
              "markers": [{"id": m["marker_id"], "target_id": m["target_id"], "position": m["position"], "effect": m["effect"],
                           "evidence": m["evidence"], "drug": m.get("drug", ""), "conflicting_effect": m["conflicting_effect"], "sources": m["sources"]} for m in chk["markers"]],
              "regions": chk["regions"], "phenotypes": chk["phenotypes"], "counts": res["status"],
              "caveats": ["Variation at a drug-target site is not resistance; a phenotype is shown only from a sourced phenotype table.",
                          "A residue that could not be read is uncallable and is left out of the denominator; it is never counted as the reference residue.",
                          "Consensus calling rarely reports an allele below about a tenth of the reads, so absence of a minority variant is not evidence of absence."]}
    (outdir / "amr_status.json").write_text(json.dumps(status, indent=1, sort_keys=True, default=str), encoding="utf-8")
    called = sum(1 for s in res["sites"] if amr.is_callable(s["state"]))
    print(f"screened {len(samples)} sample(s) against {len(chk['markers'])} marker(s) on {len(chk['targets'])} target(s)")
    print(f"callable readings: {called} of {len(res['sites'])}; wrote {outdir}")
    for w in res["status"]["warnings"]:
        print("WARNING:", w["message"])
    if minor_report.get("rows_seen"):
        outside = minor_report.get("outside_target", 0)
        print(f"within-host variants: {minor_report['in_target']} of {minor_report['rows_seen']} row(s) fell inside a target gene")
        if outside and outside > minor_report["in_target"]:
            print("WARNING: most within-host variant rows fell outside every target gene. The variant table and the consensus may not share coordinates; "
                  "the minority-variant panel will say so rather than show an empty result.")
    return 0



def cmd_fetch_catalogue(a):
    """List the public sources a drug-target catalogue can come from, or fetch one as draft rows for review."""
    from . import amrcatalog
    if a.list_sources or not a.source:
        print("Public sources registered in this build (nothing is shipped from memory):")
        for sid, src in sorted(amrcatalog.SOURCES.items()):
            print(f"  {sid}: {src['name']} [{src['pathogen']}]")
            print(f"      {src['url']}")
            print(f"      licence: {src['licence']}")
            print(f"      covers:  {src['covers']}")
            print(f"      fetch:   {'yes, this build has a parser' if amrcatalog._PARSERS.get(sid) else 'not in this build; download it by hand and supply it with resistance_markers'}")
            print(f"      shipping: {'the licence permits redistribution, with its attribution terms' if src.get('redistributable') else 'NOT established: fetch it to a folder of your own with --dest; it is not written into the shipped catalogue'}")
            if src.get("note"):
                print(f"      note:    {src['note']}")
        print()
        rows = amrcatalog.status()
        print("Catalogues that ship with this build:")
        for row in rows:
            if row["shipped"]:
                print(f"  {row['pathogen']}: {row['markers']} marker(s), {row['reviewed']} reviewed, from {row['source'] or 'a supplied file'}")
        if not any(r["shipped"] for r in rows):
            print("  none. Every pathogen reports that no sourced catalogue exists for it, which is a blocked question, not a finding.")
        print()
        print("Tier per pathogen profile, derived from what this build holds:")
        for letter in ("A", "B", "C"):
            named = [r["pathogen"] for r in rows if r["tier"] == letter]
            if named:
                print(f"  {letter} ({amrcatalog.TIER_MEANING[letter]}): {', '.join(named)}")
        return 0
    try:
        got = amrcatalog.fetch(a.source, dest=a.dest)
    except ValueError as e:
        print("ERROR:", e)
        return 1
    for pr in got["problems"]:
        print(f"{pr['code']}: {pr['message']}")
    if not got["rows"]:
        print("nothing was written.")
        return 1
    print(f"wrote {len(got['rows'])} draft row(s) from {got['source']['name']}")
    print("Every row is 'draft' until you check it against the source and mark it 'reviewed'. Variation at a drug-target site is not resistance.")
    return 0


def register(sp):
    s = sp.add_parser("amr", help="screen genomes at user-supplied antiviral drug-target sites (no marker catalogue is shipped)")
    s.add_argument("consensus", help="consensus FASTA (headers 'sample|segment')")
    s.add_argument("--targets", required=True, help="resistance_targets.tsv (every row needs a source)")
    s.add_argument("--markers", required=True, help="resistance_markers.tsv (every row needs a source)")
    s.add_argument("--regions", default=None, help="resistance_regions.tsv (optional, annotation only)")
    s.add_argument("--phenotypes", default=None, help="resistance_phenotypes.tsv (optional)")
    s.add_argument("--tree", default=None, help="a tree for this pathogen's segment (07_phylo/<SEG>.treefile): how many separate origins each marker needs")
    s.add_argument("--isnv", default=None, help="within-host variant table, to look for minority variants at marker sites")
    s.add_argument("--pathogen", default=None, help="pathogen profile id, used to check the segment names")
    s.add_argument("--min-identity", dest="min_identity", default=0.6, help="lowest protein identity at which the target gene counts as found")
    s.add_argument("--minor-min-depth", dest="minor_min_depth", default=100, help="depth below which a site cannot be assessed for minority variants")
    s.add_argument("--minor-min-af", dest="minor_min_af", default=0.03, help="lowest alternative-allele fraction reported")
    s.add_argument("--outdir", default=OUTDIR)
    s.set_defaults(f=cmd_amr)

    c = sp.add_parser("fetch-catalogue", help="list the public sources an antiviral drug-target catalogue can come from, or fetch one as draft rows")
    c.add_argument("--source", default=None, help="source id (see --list)")
    c.add_argument("--list", dest="list_sources", action="store_true", help="list the registered sources and what ships")
    c.add_argument("--dest", default=None, help="folder to write the draft catalogue into (default: the shipped folder for that pathogen)")
    c.set_defaults(f=cmd_fetch_catalogue)
