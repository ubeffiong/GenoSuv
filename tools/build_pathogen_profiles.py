"""Build genosuv/data/pathogens/*.json from tools/pathogen_registry.py, filling in everything that can be looked up.

    python tools/build_pathogen_profiles.py            # fetch from NCBI and the Nextclade index, write the profile files
    python tools/build_pathogen_profiles.py --check    # re-check the written profiles against the sources; write nothing

What is looked up, rather than taken from memory: each accession (it must exist), its length (the expected length of the
segment), the gene annotation of the reference record, the protein sequence of the antigen, and each Nextclade dataset name.
A value that cannot be confirmed stops the build with a message: a profile with a wrong accession would quietly fetch the wrong
reference. Needs internet; takes a few minutes (NCBI is asked for at most about three requests a second).
"""
from __future__ import annotations

import argparse
import datetime
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from genosuv import pathogens, profile_verify as pv   # noqa: E402
from pathogen_registry import DEFAULT_TOLERANCE, REGISTRY   # noqa: E402

OUT = ROOT / "genosuv" / "data" / "pathogens"


def verified_synonyms(pairs: dict) -> dict:
    """{alias: accession} for names of the SAME sequence, each pair checked by comparing the two sequences at NCBI."""
    out = {}
    for alias, acc in pairs.items():
        a = pv.efetch_fasta(alias)
        b = pv.efetch_fasta(acc)
        if a != b:
            raise SystemExit(f"{alias} and {acc} are not the same sequence: refusing to record them as synonyms")
        out[alias] = acc
    return out


def build_one(spec: dict, summaries: dict, datasets: set, records: dict) -> dict:
    pid = spec["id"]
    tol = spec.get("tolerance", DEFAULT_TOLERANCE)
    segs_in = spec["segments"]
    segments, annotation, verified = [], [], []
    for seg, s in segs_in.items():
        acc = s["accession"]
        got = summaries.get(acc.split(".")[0])
        if not got:
            raise SystemExit(f"{pid}: accession {acc} was not found at NCBI")
        if got["accession"] != acc:
            print(f"  note: {pid} {seg}: {acc} is now {got['accession']} at NCBI; using the registry version", file=sys.stderr)
        n = got["length"]
        legacy = (spec.get("legacy_lengths") or {}).get(seg)             # Lassa: the lengths its QC has always used, kept so results do not move
        ex, lo, hi = legacy if legacy else (n, int(n * (1 - tol)), int(n * (1 + tol)))
        segments.append({"id": seg, "name": s["name"], "expected_length": ex, "min_length": lo, "max_length": hi, "genes": s.get("genes", [])})
        verified.append({"segment": seg, "accession": got["accession"], "length": n, "title": got["title"]})
        rec = records.get(acc)
        if rec:
            annotation += pv.annotate(rec, seg)
    ref_acc = {seg: s["accession"] for seg, s in segs_in.items()}
    first_tax = summaries[next(iter(segs_in.values()))["accession"].split(".")[0]]

    variants = []
    for v in spec.get("variants", []) or []:
        vv = {"id": v["id"], "name": v["name"], "accessions": v.get("accessions", {}), "nextclade": v.get("nextclade", {})}
        if v.get("strain"):
            vv["strain"] = v["strain"]
        lens = {}
        for seg, a in vv["accessions"].items():
            got = summaries.get(a.split(".")[0])
            if not got:
                raise SystemExit(f"{pid}: variant {v['id']} accession {a} was not found at NCBI")
            lens[seg] = got["length"]
            verified.append({"segment": f"{v['id']}:{seg}", "accession": got["accession"], "length": got["length"], "title": got["title"]})
        if lens:
            vv["lengths"] = lens
        variants.append(vv)
    if variants and variants[0].get("accessions"):
        ref_acc = variants[0]["accessions"]

    antigen = None
    a = spec.get("antigen")
    if a:
        seg = a["segment"]
        rec = records.get(segs_in[seg]["accession"])
        try:
            prot, desc = pv.protein_of(rec, a["spec"])
        except ValueError as e:
            raise SystemExit(f"{pid}: antigen not found ({e})")
        antigen = {"gene": a.get("name") or (a["spec"].get("gene") or "").strip("^$") or desc, "product": desc, "segment": seg, "derived_from": segs_in[seg]["accession"],
                   "protein_length": len(prot), "protein": prot}

    nc_names = list((spec.get("nextclade") or {}).values()) + list((spec.get("region_nextclade") or {}).values())
    for v in variants:
        nc_names += list(v["nextclade"].values())
    for n in nc_names:
        if n not in datasets:
            raise SystemExit(f"{pid}: Nextclade dataset '{n}' is not in the current index")

    profile = {
        "id": pid, "name": spec["name"], "short": spec["short"], "family": spec["family"], "category": spec["category"],
        "taxonomy": {"taxid": first_tax["taxid"], "organism": first_tax["organism"], "source": "NCBI nuccore record of the reference"},
        "africa_priority": bool(spec["africa_priority"]), "regions": spec["regions"], "genome_type": spec["genome_type"], "topology": spec["topology"],
        "genome": f"{spec['genome_type']}; {', '.join(f'{s['id']} {s['expected_length']:,} bases' for s in segments)}" if len(segments) > 1 else
                  f"{spec['genome_type']}; about {segments[0]['expected_length']:,} bases",
        "segments": segments, "primary_segment": spec["primary"],
        "lineage": {"name": spec["lineage"]["name"], "pattern": spec["lineage"]["pattern"], "note": spec["lineage"]["note"]},
        "genome_qc": {"pass": 0.90, "partial": 0.70, "lineage_min_completeness": 0.70},
        "reference": {"organism_query": spec.get("organism_query", ""), "accessions": ref_acc, "variants": variants, "strategy": spec["strategy"],
                      "min_references": spec["min_references"], **({"default_panel": spec["default_panel"]} if spec.get("default_panel") else {}), "synonyms": verified_synonyms(spec.get("synonyms") or {}),
                      "note": "RefSeq genome(s) as a starting point; a panel of several references of the types you expect is better where the organism is diverse.",
                      "verified": {"date": datetime.date.today().isoformat(), "source": "NCBI nuccore (esummary, efetch)", "records": verified}},
        "nextclade": {"datasets": spec.get("nextclade") or {}, "region_datasets": spec.get("region_nextclade") or {},
                      "note": spec.get("nextclade_note") or ("Dataset names were checked against the Nextclade index on " + datetime.date.today().isoformat() +
                                                             "; they change, so re-check with `genosuv pathogens check` or `nextclade dataset list`." if (spec.get("nextclade") or spec.get("region_nextclade"))
                                                             else "No dataset for this organism is in the current Nextclade index (checked " + datetime.date.today().isoformat() + ").")},
        "target_regions": spec.get("target_regions", []),
        "amplicon": spec["amplicon"], "protocols": spec.get("protocols", []), "flags": spec.get("flags", {}), "programmes": spec.get("programmes", []),
        "antigen": antigen, "reporting": spec.get("reporting", {}), "annotation": annotation,
        "modules": spec.get("modules", ["assays"]), "status": spec["status"], "caveats": spec["caveats"],
    }
    if spec.get("length_split"):
        profile["length_split"] = spec["length_split"]
    return profile


OTHER = {
    "id": "other", "name": "Other virus (single segment)", "short": "other", "family": "Not specified", "category": "Other",
    "africa_priority": False, "regions": "", "genome_type": "not specified", "topology": "linear", "genome": "One genome, length taken from your reference",
    "segments": [{"id": "G", "name": "Genome", "expected_length": None, "genes": []}], "primary_segment": "G",
    "lineage": {"name": "No lineage scheme", "pattern": None, "note": "Reference-panel labels are reported as groups, never as lineages. Use a Nextclade dataset for the organism if one exists."},
    "genome_qc": {"pass": 0.90, "partial": 0.70, "lineage_min_completeness": 0.70},
    "reference": {"organism_query": "", "accessions": {}, "variants": [], "strategy": "single", "min_references": 1, "note": "Provide a reference panel (accession|label|G) for your organism."},
    "nextclade": {"datasets": {}, "region_datasets": {}, "note": ""}, "target_regions": [],
    "amplicon": {"typical": False, "note": "Give a primer BED if your protocol is a tiled-amplicon scheme."}, "protocols": [], "flags": {}, "programmes": [],
    "antigen": None, "reporting": {}, "annotation": [], "modules": ["assays"],
    "status": "A generic starting point: not validated for any organism.",
    "caveats": ["No expected genome length is known, so completeness is the called share of the sequence you supplied, not of a full genome. Check that the genomes are really complete before relying on a PASS.",
                "Everything organism-specific (lineages, annotations, clock rates) must come from you."],
}


def resolve_strain_variants(specs: list) -> None:
    """For a variant given as strain names (influenza: there is no per-subtype RefSeq, and the RefSeq genomes are laboratory strains of
    1934 and 1940), find the eight segment records of the first strain that resolves, and make the default variant's records the
    profile's reference. Mutates the specs; a variant that cannot be resolved is dropped with a message, and the build fails if the
    default one cannot."""
    for s in specs:
        vs = s.get("variants") or []
        if not any(v.get("strains") for v in vs):
            continue
        expected = {seg: x.get("expected") for seg, x in s["segments"].items()}
        # typical segment lengths come from the RefSeq records the registry names (a lower bound for complete coding sequences)
        refsum = pv.esummary([x["accession"].split(".")[0] for x in s["segments"].values()])
        expected = {seg: refsum[x["accession"].split(".")[0]]["length"] for seg, x in s["segments"].items()}
        kept = []
        for i, v in enumerate(vs):
            got = None
            for strain in v["strains"]:
                try:
                    got = pv.resolve_flu_strain(strain, expected)
                    v["strain"] = strain
                    break
                except LookupError as e:
                    print(f"  {s['id']} {v['id']}: {e}", file=sys.stderr)
            if got is None:
                if i == 0:
                    raise SystemExit(f"{s['id']}: the default variant {v['id']} could not be resolved from {v['strains']}")
                print(f"  {s['id']}: variant {v['id']} dropped (none of {v['strains']} has eight complete records)", file=sys.stderr)
                continue
            v["accessions"] = {seg: r["accession"] for seg, r in got.items()}
            v["strain_records"] = {seg: r for seg, r in got.items()}
            kept.append(v)
        s["variants"] = kept
        default = kept[0]
        for seg in s["segments"]:                      # the default variant's records become the segments' reference
            s["segments"][seg]["accession"] = default["accessions"][seg]


def fetch_all(specs):
    accs = []
    for s in specs:
        accs += [x["accession"] for x in s["segments"].values()]
        for v in s.get("variants", []) or []:
            accs += list((v.get("accessions") or {}).values())
    uniq = sorted({a.split(".")[0] for a in accs})
    print(f"looking up {len(uniq)} accessions at NCBI ...", file=sys.stderr)
    summaries = pv.esummary(uniq)
    records = {}
    for s in specs:
        for seg, x in s["segments"].items():
            acc = x["accession"]
            if acc not in records:
                print(f"  reading {acc} ({s['id']} {seg})", file=sys.stderr)
                records[acc] = pv.parse_genbank(pv.efetch_genbank(acc))
    return summaries, records


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="re-check the written profiles against NCBI and Nextclade; write nothing")
    ap.add_argument("--only", help="build only this profile id (for testing)")
    a = ap.parse_args()
    if a.check:
        bad = 0
        ds = pv.nextclade_datasets()
        for pid in pathogens.ids():
            p = json.loads((OUT / f"{pid}.json").read_text(encoding="utf-8"))
            for sev, text in pv.check_profile(p, datasets=ds):
                print(f"{pid}: {sev}: {text}")
                bad += sev == "error"
        print("all profiles match their sources" if not bad else f"{bad} problem(s)")
        return 1 if bad else 0
    specs = [s for s in REGISTRY if not a.only or s["id"] == a.only]
    resolve_strain_variants(specs)
    datasets = pv.nextclade_datasets()
    summaries, records = fetch_all(specs)
    OUT.mkdir(parents=True, exist_ok=True)
    failed = []
    for s in specs:
        try:
            prof = build_one(s, summaries, datasets, records)
            pathogens.validate(json.loads(json.dumps(prof)))
        except (SystemExit, pathogens.ProfileError) as e:
            failed.append(f"{s['id']}: {e}")
            continue
        (OUT / f"{s['id']}.json").write_text(json.dumps(prof, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"wrote {s['id']}: {len(prof['segments'])} segment(s), {len(prof['annotation'])} annotated features, antigen {'yes' if prof['antigen'] else 'no'}")
    if failed:
        print("\nNOT WRITTEN:\n  " + "\n  ".join(failed), file=sys.stderr)
        return 1
    if not a.only:
        (OUT / "other.json").write_text(json.dumps(OTHER, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
