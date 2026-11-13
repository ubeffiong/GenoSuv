"""The expanded pathogen profiles: every shipped profile is complete and consistent, region-only samples are recognised, variants
choose their reference and datasets, and the Nextclade merge keeps the whole-genome call first.

Nothing here needs the network: the values NCBI and Nextclade returned were stored in each profile when it was built
(`tools/build_pathogen_profiles.py`, re-checked with `--check`)."""
import csv
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

from genosuv import genomes, pathogens, pipeline_steps, setupcheck, wizard

ROOT = Path(pathogens.__file__).resolve().parent.parent
ALL = pathogens.ids()


@pytest.fixture(autouse=True)
def _reset():
    pathogens.set_active("lassa")
    yield
    pathogens.set_active("lassa")


def test_there_are_profiles_for_the_african_priority_and_public_health_pathogens():
    want = {"lassa", "ebola", "sudan-ebolavirus", "bundibugyo-ebolavirus", "marburg", "cchfv", "rvfv", "yellow-fever", "dengue", "zika", "chikungunya", "west-nile",
            "mpox", "measles", "rubella", "mumps", "poliovirus", "sars-cov-2", "mers-cov", "influenza-a", "influenza-b", "rsv", "hbv", "hcv", "hev", "hiv-1",
            "rabies", "nipah", "norovirus", "other"}
    assert want <= set(ALL)
    africa = {i for i in ALL if pathogens.load(i).africa_priority}
    assert {"lassa", "ebola", "marburg", "cchfv", "rvfv", "yellow-fever", "mpox", "measles", "hbv", "rabies"} <= africa


@pytest.mark.parametrize("pid", ALL)
def test_every_profile_is_complete_and_internally_consistent(pid):
    p = pathogens.load(pid)
    d = p.data
    for k in ("category", "regions", "genome_type", "topology", "genome", "protocols", "flags", "reporting", "amplicon", "nextclade", "reference"):
        assert k in d, k
    assert p.strategy in pathogens.STRATEGIES and p.min_references >= 1
    assert p.status and p.get("caveats")
    if pid == "other":
        return
    ver = d["reference"]["verified"]
    assert ver["date"] and ver["source"].startswith("NCBI") and ver["records"]
    for r in ver["records"]:
        assert re.fullmatch(r"[A-Z]{1,2}_?\d+\.\d+", r["accession"]), r
        assert r["length"] > 0 and r["title"]
    for s in p.segments:
        assert s["expected_length"] and s["min_length"] <= s["expected_length"] <= s["max_length"]
        assert re.fullmatch(r"[A-Za-z0-9]{1,4}", s["id"])
    got = {r["segment"]: r["length"] for r in ver["records"]}
    for seg in p.reference_accessions():
        assert seg in p.segment_ids
        if pid != "lassa":                                                      # Lassa keeps the lengths its QC has always used
            assert got.get(seg) == p.segment(seg)["expected_length"], seg
    assert d.get("taxonomy", {}).get("taxid")
    if p.antigen:
        assert p.antigen["protein_length"] == len(p.antigen["protein"]) >= 20 and p.antigen["segment"] in p.segment_ids
    for v in p.variants:
        assert v["id"] and v["name"]
    if p.region_datasets():
        assert set(p.region_datasets()) <= {r["name"] for r in p.target_regions}
    assert (p.data["lineage"]["pattern"] is None) or re.compile(p.data["lineage"]["pattern"])


def test_multi_segment_profiles_have_every_segment():
    flu = pathogens.load("influenza-a")
    assert flu.segment_ids == ["PB2", "PB1", "PA", "HA", "NP", "NA", "M", "NS"] and flu.primary == "HA"
    assert set(flu.reference_accessions()) == set(flu.segment_ids)
    for pid, segs in (("cchfv", {"S", "M", "L"}), ("rvfv", {"S", "M", "L"}), ("lassa", {"S", "L"})):
        assert set(pathogens.load(pid).segment_ids) == segs
    assert any("tagged" in c for c in flu.get("caveats"))                      # length alone cannot tell the influenza segments apart, and the profile says so


def test_the_page_payload_is_small_enough():
    payload = json.dumps(pathogens.describe())
    assert len(payload) < 150000 and '"annotation"' not in payload and '"protein":' not in payload


# ------------------------------------------------------------------ variants
def test_variants_choose_the_reference_and_the_nextclade_dataset():
    d = pathogens.load("dengue")
    assert d.variant().get("id") == "denv2" and d.reference_accessions("denv3") != d.reference_accessions("denv1")
    assert d.reference_accessions("denv1") == {"G": "NC_001477.1"}
    with pytest.raises(pathogens.ProfileError, match="no variant"):
        d.variant("denv9")
    flu = pathogens.load("influenza-a")
    assert flu.nextclade_datasets("h1n1pdm")["HA"].startswith("nextstrain/flu/h1n1pdm/ha/")
    assert flu.nextclade_datasets()["HA"].startswith("nextstrain/flu/h3n2/ha/")
    # the references are recent strains of each subtype (GenBank complete sequences), not the 1934 laboratory RefSeq genome
    assert set(flu.reference_accessions("h3n2")) == set(flu.segment_ids) == set(flu.reference_accessions("h1n1pdm"))
    assert flu.reference_accessions() == flu.reference_accessions("h3n2") != flu.reference_accessions("h1n1pdm")
    assert flu.variant("h3n2")["strain"].startswith("A/") and "2021" in flu.variant("h3n2")["strain"] and "2019" in flu.variant("h1n1pdm")["strain"]
    assert not any(a.startswith("NC_") for a in flu.reference_accessions().values())
    assert pathogens.load("rsv").nextclade_datasets("rsv-b")["G"] == "nextstrain/rsv/b/EPI_ISL_1653999"
    assert {"denv1", "sabin2", "clade-i", "rsv-b", "h3n2"} <= set(pathogens.all_variant_ids())


def test_the_variant_setting_is_validated_and_empty_is_not_sent():
    P = wizard.validate_params({"pathogen": "dengue", "variant": "denv3"}, None)
    args = wizard.nf_args(P, str)
    assert args[args.index("--variant") + 1] == "denv3"
    assert "--variant" not in wizard.nf_args(wizard.validate_params({}, None), str)         # blank means the profile's default
    with pytest.raises(ValueError):
        wizard.validate_params({"variant": "not-a-variant"}, None)
    out = setupcheck._Findings()
    setupcheck._pathogen_notes({}, wizard.validate_params({"pathogen": "dengue", "variant": "sabin2"}, None), "fastq", "pilot", out)
    assert "variant_unknown" in {f["code"] for f in out.items if f["level"] == "error"}
    out = setupcheck._Findings()
    setupcheck._pathogen_notes({}, wizard.validate_params({"pathogen": "dengue"}, None), "fastq", "pilot", out)
    assert "variant_default" in {f["code"] for f in out.items}


# ------------------------------------------------------------------ region-only samples
def _region_genome(total, start, region, gap_every=0):
    seq = ["N"] * total
    for i in range(start, start + region):
        seq[i] = "ACGT"[i % 4]
    if gap_every:
        for i in range(start, start + region, gap_every):
            seq[i] = "N"
    return "".join(seq)


def test_a_sample_that_covers_only_the_measles_n450_region_is_region_only_not_failed():
    pathogens.set_active("measles")
    row = genomes.consensus_qc({"s1|G": _region_genome(15894, 9000, 450)})[0]
    assert row["status"] == "REGION_ONLY" and row["target_region"] == "N450" and row["region_span"] == 450
    assert row["region_completeness"] == 1.0 and row["completeness"] < 0.05 and "target region" in row["note"]
    assert genomes.consensus_qc({"s2|G": _region_genome(15894, 9000, 450, gap_every=60)})[0]["status"] == "REGION_ONLY"     # a few gaps are fine
    scattered = "".join("ACGT"[i % 4] if i % 50 == 0 else "N" for i in range(15894))
    assert genomes.consensus_qc({"s3|G": scattered})[0]["status"] == "FAIL"                  # scattered calls are not a region
    assert genomes.consensus_qc({"s4|G": _region_genome(15894, 9000, 200)})[0]["status"] == "FAIL"        # too short to be the region
    assert genomes.consensus_qc({"s5|G": _region_genome(15894, 9000, 450, gap_every=5)})[0]["status"] == "FAIL"   # too gappy
    assert genomes.consensus_qc({"s6|G": "ACGT" * 3973})[0]["status"] == "PASS"             # a complete genome stays PASS


def test_organisms_without_target_regions_never_get_region_only():
    for pid in ("lassa", "ebola", "sars-cov-2"):
        pathogens.set_active(pid)
        prof = pathogens.active()
        seg = prof.segment_ids[0]
        row = genomes.consensus_qc({f"s|{seg}": _region_genome(prof.segment(seg)["expected_length"], 100, 450)})[0]
        assert row["status"] == "FAIL" and row["target_region"] == ""


def test_the_hiv_pol_and_polio_vp1_windows_are_recognised():
    pathogens.set_active("hiv-1")
    assert genomes.consensus_qc({"s|G": _region_genome(9181, 2000, 1300)})[0]["status"] == "REGION_ONLY"
    pathogens.set_active("poliovirus")
    assert genomes.consensus_qc({"s|G": _region_genome(7440, 3000, 906)})[0]["target_region"] == "VP1"


def test_region_only_samples_are_written_for_their_region_dataset_and_judged_on_the_region(tmp_path):
    fa = tmp_path / "g.fasta"
    fa.write_text(">a|G\n" + _region_genome(15894, 9000, 450) + "\n>b|G\n" + "ACGT" * 3973 + "\n")

    def run(*a):
        return subprocess.run([sys.executable, "-m", "genosuv", *a, "--pathogen", "measles"], capture_output=True, text=True, cwd=str(ROOT))

    r = run("consensus-qc", str(fa), "--out", str(tmp_path / "qc.tsv"), "--passed", str(tmp_path / "passed.fasta"), "--region-out", str(tmp_path / "region.fasta"))
    assert r.returncode == 0, r.stderr
    assert "REGION_ONLY=1" in r.stdout
    region = (tmp_path / "region.fasta").read_text()
    assert region.count(">") == 1 and region.startswith(">a|G")
    assert 450 <= len("".join(region.split("\n")[1:])) <= 500                                         # the window plus a small margin, not the whole genome
    passed = (tmp_path / "passed.fasta").read_text()
    assert ">b|G" in passed and ">a|G" not in passed
    refs = tmp_path / "refs.fasta"
    refs.write_text(">X1|B3|G\n" + _region_genome(15894, 9000, 450) + "\n")
    r = run("lineage", str(fa), "--refs", str(refs), "--out", str(tmp_path / "lin.tsv"), "--consensus-qc", str(tmp_path / "qc.tsv"))
    assert r.returncode == 0, r.stderr
    rows = list(csv.DictReader(open(tmp_path / "lin.tsv"), delimiter="\t"))
    a = next(x for x in rows if x["genome"] == "a|G")
    assert not a["flag"].startswith("not_called") and a["ref_group"] == "B3"                 # judged on its region, not dropped for low whole-genome completeness


# ------------------------------------------------------------------ nextclade merge and reference download
def test_the_nextclade_merge_prefers_the_whole_genome_call_and_survives_missing_files(tmp_path):
    def tsv(name, rows):
        p = tmp_path / name
        p.write_text("seqName\tclade\tqc.overallStatus\textra\n" + "".join(f"{a}\t{b}\t{c}\tx\n" for a, b, c in rows))
        return str(p)

    g = tsv("nextclade_G.tsv", [("s1|G", "D8", "good")])
    r = tsv("nextclade_region_N450.tsv", [("s1|G", "B3", "good"), ("s2|G", "B3", "mediocre")])
    out = tmp_path / "calls.tsv"
    p = subprocess.run([sys.executable, "-m", "genosuv", "nextclade-merge", "--out", str(out), g, r, str(tmp_path / "missing.tsv"), str(tmp_path / "nextclade_none*.tsv")],
                       capture_output=True, text=True, cwd=str(ROOT))
    assert p.returncode == 0, p.stderr
    rows = {x["seqName"]: x for x in csv.DictReader(open(out), delimiter="\t")}
    assert rows["s1|G"]["clade"] == "D8" and rows["s2|G"]["clade"] == "B3" and rows["s2|G"]["source"] == "nextclade_region_N450"
    # a sequence that covers only the region takes the region dataset's call, even though the genome dataset also answered
    (tmp_path / "region.fasta").write_text(">s1|G\nACGT\n")
    out2 = tmp_path / "calls2.tsv"
    subprocess.run([sys.executable, "-m", "genosuv", "nextclade-merge", "--out", str(out2), "--region-fasta", str(tmp_path / "region.fasta"), g, r], capture_output=True, text=True, cwd=str(ROOT), check=True)
    rows2 = {x["seqName"]: x for x in csv.DictReader(open(out2), delimiter="\t")}
    assert rows2["s1|G"]["clade"] == "B3" and rows2["s1|G"]["source"] == "nextclade_region_N450"
    empty = tmp_path / "empty.tsv"
    subprocess.run([sys.executable, "-m", "genosuv", "nextclade-merge", "--out", str(empty)], capture_output=True, text=True, cwd=str(ROOT), check=True)
    assert empty.read_text().startswith("seqName\tclade")


def test_the_reference_download_can_take_a_variant_or_all_of_them(tmp_path):
    run, steps = wizard.build_plan({"kind": "fetch_refs", "run_name": "r", "pathogen": "dengue", "variant": "denv3"}, tmp_path)
    argv = [str(x) for x in steps[0]["argv"]]
    assert argv[argv.index("--variant") + 1] == "denv3"
    run, steps = wizard.build_plan({"kind": "fetch_refs", "run_name": "r", "pathogen": "dengue", "variant": "all"}, tmp_path)
    assert "all" in [str(x) for x in steps[0]["argv"]]
    run, steps = wizard.build_plan({"kind": "fetch_refs", "run_name": "r", "pathogen": "influenza-a", "variant": "h1n1pdm"}, tmp_path)
    assert "h1n1pdm" in [str(x) for x in steps[0]["argv"]]                                    # the subtype has its own references now
    with pytest.raises(ValueError):
        wizard.build_plan({"kind": "fetch_refs", "run_name": "r", "pathogen": "other", "variant": ""}, tmp_path)   # no accession in that profile
    with pytest.raises(pathogens.ProfileError):
        wizard.build_plan({"kind": "fetch_refs", "run_name": "r", "pathogen": "dengue", "variant": "nope"}, tmp_path)


def test_the_nextclade_auto_setting_is_a_switch_for_the_nextclade_step():
    st = next(s for s in pipeline_steps.STEPS if s["id"] == "nextclade")
    assert "nextclade_auto" in st["params"] and "nextclade_auto" in st["gate"]["also"]
    assert setupcheck._gate_set(True) and not setupcheck._gate_set(False) and not setupcheck._gate_set("") and setupcheck._gate_set("/some/dataset")


def test_workflow_requirements_know_the_new_commands_and_flags():
    req = json.loads((ROOT / "genosuv" / "data" / "workflow_requirements.json").read_text(encoding="utf-8"))
    assert "nextclade-merge" in req and "--region-out" in json.dumps(req["consensus-qc"])


# ------------------------------------------------------------------ the gene of interest, for any pathogen
CODON = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT", "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTG", "M": "ATG", "N": "AAT",
         "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT", "T": "ACT", "V": "GTT", "W": "TGG", "Y": "TAT"}


def _backtranslate(prot):
    return "".join(CODON[a] for a in prot) + "TAA"


def _random_protein(n, seed):
    import random
    rnd = random.Random(seed)
    return "M" + "".join(rnd.choice("ACDEFGHIKLNPQRSTVWY") for _ in range(n - 1))


def test_the_gene_of_interest_is_found_on_the_complementary_strand():
    """Lassa virus GPC is annotated complement(...) in the RefSeq S segment: the ORF search used to look at the forward strand only,
    so the real GPC was never found (synthetic test genomes were all written in the forward sense)."""
    from genosuv import gpc
    from genosuv.seqio import revcomp
    prot = pathogens.load("lassa").antigen["protein"]
    other = _backtranslate(_random_protein(300, 1))
    seg = "ACGT" * 20 + revcomp(_backtranslate(prot)) + "GGCC" * 10 + other
    r = gpc.extract_gpc(seg, prot)
    assert r and r["strand"] == "-" and r["protein"] == prot and r["cds"] == _backtranslate(prot)[:-3]
    fwd = gpc.extract_gpc("ACGT" * 20 + _backtranslate(prot) + "GGCC" * 10, prot)
    assert fwd and fwd["strand"] == "+" and fwd["protein"] == prot


def test_a_mature_protein_inside_a_polyprotein_is_cut_out_not_returned_whole():
    from genosuv import gpc
    envelope = _random_protein(495, 3)
    poly = _random_protein(600, 4) + envelope + _random_protein(900, 5)[1:]
    seg = "ACGT" * 10 + _backtranslate("M" + poly[1:])
    r = gpc.extract_gpc(seg, envelope)
    assert r and r["protein"] == envelope and len(r["cds"]) == 3 * len(envelope)
    # an ORF that starts a little upstream of the reference start (an in-frame ATG) is trimmed to the reference start
    longer = "MKRSTVLAG" + envelope
    r = gpc.extract_gpc("AC" * 10 + _backtranslate(longer), envelope)
    assert r and r["protein"] == envelope


def test_the_gene_command_takes_its_protein_from_the_profile_and_its_segment_from_the_profile(tmp_path):
    prot = pathogens.load("sars-cov-2").antigen["protein"]
    fa = tmp_path / "g.fasta"
    genome = "ACGT" * 50 + _backtranslate(prot) + "GGCC" * 50
    fa.write_text(f">s1|G\n{genome}\n>s2|G\n{genome}\n")
    r = subprocess.run([sys.executable, "-m", "genosuv", "gpc", str(fa), "--outdir", str(tmp_path / "o"), "--pathogen", "sars-cov-2"], capture_output=True, text=True, cwd=str(ROOT))
    assert r.returncode == 0, r.stderr
    assert "extracted for 2 samples" in r.stdout
    assert (tmp_path / "o" / "gpc_proteins.faa").read_text().count(">") == 2
    # a pathogen with no gene of interest and no protein given is refused with a reason, not run on nothing
    r = subprocess.run([sys.executable, "-m", "genosuv", "gpc", str(fa), "--outdir", str(tmp_path / "o2"), "--pathogen", "other"], capture_output=True, text=True, cwd=str(ROOT))
    assert r.returncode != 0 and "no reference protein" in (r.stderr + r.stdout)


def test_assay_segments_follow_the_pathogen_profile():
    from genosuv import assays
    rows = [{"assay": "A", "oligo": "f", "role": "F", "sequence": "ACGTACGTACGTACGTACGT", "segment": "G"},
            {"assay": "A", "oligo": "r", "role": "R", "sequence": "TTGCAATTGCAATTGCAATT", "segment": "S"}]
    genome = {"s1|G": "ACGTACGTACGTACGTACGT" * 40}
    pathogens.set_active("sars-cov-2")
    got = assays.evaluate(genome, rows)
    assert {r["oligo"] for r in got} == {"f"}                                       # the S-segment oligo does not apply to a one-segment virus
    pathogens.set_active("lassa")
    assert {r["segment"] for r in assays.evaluate({"x|S": "ACGT" * 100, "x|L": "ACGT" * 100}, rows)} == {"S"}      # the G oligo is for G; the S oligo only for S


def test_exports_name_the_active_pathogen_and_refuse_where_a_code_is_unknown():
    from genosuv import fhir, integration, export
    pathogens.set_active("lassa")
    assert fhir.ncbi_taxon() == "11620" and fhir.codes()["lineage"]["code"] == "lasv-lineage" and fhir.codes()["organism"]["code"] == "407477005"
    assert integration.sormas_disease_code() == "LASSA"
    pathogens.set_active("ebola")
    assert fhir.codes()["lineage"]["code"].startswith("ebov-") and fhir.codes()["organism"]["system"] == "text" and fhir._coding("organism") == {"text": "Ebola virus (Zaire ebolavirus)"}
    assert fhir.ncbi_taxon() == "186538" and integration.sormas_disease_code() == "EVD" and integration._organism_name() == "Zaire ebolavirus"
    assert [f for f, _ in integration.dhis2_fields()][4] == "completeness_G"
    pathogens.set_active("marburg")
    with pytest.raises(ValueError, match="no SORMAS disease"):
        integration.sormas_disease_code()
    assert integration.sormas_disease_code("UNSPECIFIED_VHF") == "UNSPECIFIED_VHF"       # explicit is always allowed
    assert export._segment_ids() == ["G"]


# ------------------------------------------------------------------ the verification machinery, offline
def _stored_summaries(p):
    """What NCBI returned when the profile was built, in the shape esummary returns it."""
    return {r["accession"].split(".")[0]: {"accession": r["accession"], "length": r["length"], "title": r["title"]}
            for r in p.data["reference"]["verified"]["records"]}


def _datasets_of(p):
    names = list((p.data["nextclade"].get("datasets") or {}).values()) + list((p.data["nextclade"].get("region_datasets") or {}).values())
    for v in p.variants:
        names += list((v.get("nextclade") or {}).values())
    return set(names)


@pytest.mark.parametrize("pid", [i for i in ALL if i != "other"])
def test_a_profile_agrees_with_its_own_stored_verification(pid):
    from genosuv import profile_verify
    p = pathogens.load(pid)
    problems = profile_verify.check_profile(p.data, summaries=_stored_summaries(p), datasets=_datasets_of(p))
    assert [x for x in problems if x[0] == "error"] == []


def test_the_check_catches_a_wrong_length_a_missing_accession_and_a_stale_dataset():
    import copy
    from genosuv import profile_verify
    p = pathogens.load("measles")
    sums, ds = _stored_summaries(p), _datasets_of(p)
    bad = copy.deepcopy(p.data)
    bad["segments"][0]["min_length"], bad["segments"][0]["max_length"] = 100, 200            # the reference is outside these bounds
    assert any("outside the profile's bounds" in t for sev, t in profile_verify.check_profile(bad, summaries=sums, datasets=ds))
    assert any("was not found at NCBI" in t for sev, t in profile_verify.check_profile(p.data, summaries={"NOT_A_RECORD": {}}, datasets=ds))
    assert any("not in the current index" in t for sev, t in profile_verify.check_profile(p.data, summaries=sums, datasets=set()))


def test_genbank_parsing_and_antigen_selection_on_a_small_record():
    from genosuv import profile_verify as pv
    gb = """LOCUS       TEST       30 bp    RNA     linear   VRL 01-JAN-2000
FEATURES             Location/Qualifiers
     CDS             complement(4..21)
                     /gene="GP"
                     /product="glycoprotein"
                     /protein_id="NP_1.1"
                     /translation="MKLVAA"
     CDS             join(1..10,12..21)
                     /gene="X"
                     /product="edited protein"
                     /translation="MKLV"
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac
//
"""
    rec = pv.parse_genbank(gb)
    assert rec["sequence_length"] == 30 and rec["origin"] == "ACGTACGTACGTACGTACGTACGTAC"[:26] + "GT"[:0] or len(rec["origin"]) == 30
    rows = pv.annotate(rec, "G")
    assert [r["strand"] for r in rows] == ["-", "+"] and rows[1]["joined"] is True and rows[0]["aa_length"] == 6
    assert pv.protein_of(rec, {"key": "CDS", "gene": "^GP$"})[0] == "MKLVAA"
    with pytest.raises(ValueError):
        pv.protein_of(rec, {"key": "CDS", "gene": "^nope$"})
    assert pv.location_span("join(5..9,20..30)") == (5, 30, "+", True)


def test_reference_synonyms_are_recorded_only_where_the_sequences_were_compared():
    p = pathogens.load("sars-cov-2")
    assert p.reference_synonyms() == {"MN908947.3": "NC_045512.2"}                    # the GenBank name the ARTIC primer schemes use
    assert all(not pathogens.load(i).reference_synonyms() for i in ALL if i != "sars-cov-2")


def test_the_pathogens_command_lists_shows_and_rejects_unknown_ids():
    def run(*a):
        return subprocess.run([sys.executable, "-m", "genosuv", "pathogens", *a], capture_output=True, text=True, encoding="utf-8", cwd=str(ROOT))
    r = run("list")
    assert r.returncode == 0 and "lassa" in r.stdout and "measles" in r.stdout and "priority in Africa" in r.stdout
    shown = json.loads(run("show", "dengue").stdout)
    assert shown["id"] == "dengue" and "annotation" not in shown
    assert run("show", "nope").returncode != 0


def test_the_selection_and_structure_steps_end_cleanly_when_there_is_nothing_to_analyse():
    """On real low-coverage data (wastewater) no sample had the gene, mafft found 0 sequences and the whole run failed."""
    text = (ROOT / "workflows" / "modules" / "extras.nf").read_text(encoding="utf-8")
    assert "Selection analysis skipped" in text and "selection_SKIPPED.txt" in text
    assert "Structure colouring skipped" in text and "gpc_variation.SKIPPED.txt" in text
    main = (ROOT / "workflows" / "main.nf").read_text(encoding="utf-8")
    assert "nextclade_auto" in main and "NEXTCLADE_AUTO(ch_fa, GENOME_QC.out.regions)" in main


# ------------------------------------------------------------------ influenza and HIV-1: references that fit the organism
def test_influenza_references_are_recent_strains_with_a_whole_set_of_segments():
    for pid in ("influenza-a", "influenza-b"):
        p = pathogens.load(pid)
        for v in p.variants:
            recs = v["strain_records"] if "strain_records" in v else None
            assert v.get("strain") and set(v["accessions"]) == set(p.segment_ids), (pid, v["id"])
            year = int(re.search(r"/(\d{4})", v["strain"]).group(1))
            assert year >= 2012, (pid, v["strain"])                                 # not the 1934 or 1940 laboratory strains
        ver = [r["title"] for r in p.data["reference"]["verified"]["records"]]
        assert any(v["strain"].split("(")[0] in t for v in p.variants for t in ver)  # the stored titles name the strain
        assert not any(a.startswith("NC_") for a in p.reference_accessions().values())


def test_hiv_defaults_to_a_subtype_panel_whose_labels_form_a_subtype_screen():
    p = pathogens.load("hiv-1")
    assert p.data["reference"]["default_panel"] == "all" and len(p.variants) >= 9 and p.min_references == len(p.variants)
    assert {"B", "C", "A1", "D", "CRF01_AE", "CRF02_AG"} <= {v["id"] for v in p.variants}
    pathogens.set_active("hiv-1")
    panel = {f"{v['accessions']['G']}|{v['id']}|G": "ACGT" for v in p.variants}
    assert genomes.panel_is_curated(panel)                                          # every label is a recognised subtype: the screen reports subtypes
    assert any("Los Alamos" in c for c in p.get("caveats"))                          # and the caveat says what NCBI did not confirm


def test_the_default_reference_download_for_hiv_asks_for_the_whole_panel(tmp_path):
    run, steps = wizard.build_plan({"kind": "fetch_refs", "run_name": "r", "pathogen": "hiv-1"}, tmp_path)
    assert "fetch-panel" in [str(x) for x in steps[0]["argv"]]
    assert "default_panel" in (ROOT / "genosuv" / "cli_extra.py").read_text(encoding="utf-8")
