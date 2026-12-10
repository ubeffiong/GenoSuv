"""Pathogen profiles: Lassa behaves exactly as before, the other profiles are valid, and the code follows the active one."""
import json
import random
import re
import subprocess
import sys
from pathlib import Path

import pytest

from genosuv import genomes, pathogens, refs, setupcheck, tool_params, wizard

ROOT = Path(pathogens.__file__).resolve().parent.parent
NF = [p for p in (ROOT / "workflows").rglob("*.nf")]


@pytest.fixture(autouse=True)
def _reset():
    pathogens.set_active("lassa")
    yield
    pathogens.set_active("lassa")


def _legacy_detect_segment(gid, seq):
    """The function this replaced, kept here as the specification Lassa must still meet."""
    if "|" in gid:
        tag = gid.split("|")[-1].upper()
        if tag in ("S", "L"):
            return tag
    m = re.search(r"[_\-.](S|L)$", gid)
    if m:
        return m.group(1)
    return "L" if len(seq) > 5000 else "S"


# ------------------------------------------------------------------ the profiles themselves
def test_every_shipped_profile_loads_and_validates():
    got = pathogens.ids()
    assert got[0] == "lassa" and {"sars-cov-2", "ebola", "mpox", "measles", "other"} <= set(got)
    for i in got:
        p = pathogens.load(i)
        assert p.segment_ids and p.primary in p.segment_ids and p.status and p.get("caveats")


def test_malformed_profiles_are_refused_with_a_reason():
    good = json.loads((pathogens.DATA / "ebola.json").read_text(encoding="utf-8"))
    for mutate, text in (
        (lambda d: d.pop("segments"), "missing segments"),
        (lambda d: d["segments"].append(dict(d["segments"][0])), "unique"),
        (lambda d: d["genome_qc"].update(partial=0.95, **{"pass": 0.9}), "partial"),
        (lambda d: d.update(id="Bad Id"), "lowercase"),
        (lambda d: d.update(lineage={"pattern": "([unclosed"}), "not a valid expression"),
        (lambda d: d.update(primary_segment="Z"), "primary_segment"),
        (lambda d: d["segments"][0].update(expected_length=10, min_length=100, max_length=200), "outside its bounds"),
    ):
        d = json.loads(json.dumps(good))
        mutate(d)
        with pytest.raises(pathogens.ProfileError, match=text):
            pathogens.validate(d)
    with pytest.raises(pathogens.ProfileError, match="unknown pathogen"):
        pathogens.load("not-a-pathogen")
    with pytest.raises(pathogens.ProfileError):
        pathogens.load("../lassa")                                          # a name, never a path


# ------------------------------------------------------------------ Lassa is unchanged
def test_lassa_profile_equals_the_old_constants():
    p = pathogens.load("lassa")
    assert p.expected_lengths() == genomes.EXPECTED_LEN == {"S": 3400, "L": 7200}
    assert p.length_bounds() == refs.LENGTH_BOUNDS
    assert (p.pass_frac, p.partial_frac) == (genomes.PASS_FRAC, genomes.PARTIAL_FRAC)
    assert p.lineage_min_completeness == genomes.LINEAGE_MIN_COMPLETENESS


def test_lassa_segment_detection_matches_the_old_function_everywhere():
    rnd = random.Random(7)
    ids = ["x|S", "x|L", "a_S", "a-L", "a.S", "sample1", "z|1234", "weird_name", "s|s", "q|G"]
    for gid in ids:
        for n in (100, 2999, 3400, 4999, 5000, 5001, 7200, 12000):
            seq = "A" * n
            assert genomes.detect_segment(gid, seq) == _legacy_detect_segment(gid, seq), (gid, n)
    for _ in range(200):
        gid, n = f"id{rnd.randint(0, 99)}", rnd.randint(50, 9000)
        assert genomes.detect_segment(gid, "A" * n) == _legacy_detect_segment(gid, "A" * n)


def test_lassa_lineage_rule_matches_the_old_pattern():
    for label in ("I", "II", "III", "IV", "V", "VI", "VII", "lineage II", "Lineage_IV", "VIII", "G1", "SG3", "", "B.1", "2a"):
        assert genomes.is_curated_lineage(label) == bool(genomes.CURATED_LINEAGE.match(label.strip())), label


# ------------------------------------------------------------------ other pathogens
def test_single_segment_pathogens_name_their_segment_and_score_against_their_length():
    pathogens.set_active("sars-cov-2")
    seq = "ACGT" * 7000                                                       # 28,000 bases, all called
    assert genomes.detect_segment("sample1", seq) == "G" and genomes.detect_segment("sample1|G", seq) == "G"
    row = genomes.consensus_qc({"sample1|G": seq})[0]
    assert row["segment"] == "G" and row["expected_length"] == 29903 and row["status"] == "PASS"
    assert genomes.consensus_qc({"s|G": "ACGT" * 3000})[0]["status"] == "FAIL"   # 12 kb of 29.9 kb
    assert genomes.segment_presence([row])[0]["status"] == "ALL_SEGMENTS"


def test_two_segments_still_report_the_missing_one_by_name():
    qc = [{"genome": "s1|S", "segment": "S", "completeness": 1.0}]
    r = genomes.segment_presence(qc)[0]
    assert r["status"] == "MISSING_L" and r["segments_missing"] == "L"


def test_lineage_schemes_are_per_organism_and_never_borrowed():
    assert pathogens.load("sars-cov-2").is_curated_lineage("BA.2.86") and pathogens.load("sars-cov-2").is_curated_lineage("24A")
    assert pathogens.load("mpox").is_curated_lineage("IIb") and pathogens.load("mpox").is_curated_lineage("B.1")
    assert pathogens.load("measles").is_curated_lineage("D8") and pathogens.load("measles").is_curated_lineage("B3")
    assert not pathogens.load("ebola").is_curated_lineage("II")                # no scheme: nothing is ever "curated"
    assert not pathogens.load("other").is_curated_lineage("I")
    assert not pathogens.load("measles").is_curated_lineage("lineage 12")


def test_a_panel_is_curated_only_under_the_active_pathogens_scheme():
    refs_ = {"a|II|G": "ACGT", "b|III|G": "ACGT"}
    pathogens.set_active("lassa")
    assert genomes.panel_is_curated(refs_)
    pathogens.set_active("ebola")
    assert not genomes.panel_is_curated(refs_)


def test_unknown_names_and_the_environment_variable(monkeypatch):
    with pytest.raises(pathogens.ProfileError):
        pathogens.set_active("nope")
    monkeypatch.setenv("GENOSUV_PATHOGEN", "mpox")
    assert pathogens.set_active(None).id == "mpox"
    assert pathogens.set_active("measles").id == "measles"                     # an argument beats the environment


def test_two_segment_length_rule_with_a_third_segment_uses_the_nearest_expected_length():
    p = pathogens.Profile(pathogens.validate({
        "id": "tri", "name": "Tri", "status": "x", "reference": {},
        "genome_qc": {"pass": 0.9, "partial": 0.7},
        "segments": [{"id": "L", "expected_length": 6400}, {"id": "M", "expected_length": 4400}, {"id": "S", "expected_length": 1700}]}))
    assert [p.detect_segment("x", "A" * n) for n in (1500, 4000, 6000)] == ["S", "M", "L"]


# ------------------------------------------------------------------ the command line
def _run(*args):
    return subprocess.run([sys.executable, "-m", "genosuv", *args], capture_output=True, text=True, cwd=str(ROOT))


def test_the_command_line_follows_the_pathogen_flag_after_the_command_name(tmp_path):
    fa = tmp_path / "g.fasta"
    fa.write_text(">s1\n" + "ACGT" * 6500 + "\n>s2|G\n" + "ACGT" * 7400 + "\n")
    out = tmp_path / "qc.tsv"
    r = _run("consensus-qc", str(fa), "--out", str(out), "--pathogen", "sars-cov-2")
    assert r.returncode == 0, r.stderr
    rows = [l.split("\t") for l in out.read_text().splitlines()]
    seg = rows[0].index("segment")
    assert {x[seg] for x in rows[1:]} == {"G"}
    r = _run("--pathogen", "nope", "consensus-qc", str(fa), "--out", str(out))
    assert r.returncode == 2 and "unknown pathogen" in r.stderr


# ------------------------------------------------------------------ settings, workflow and checks
def test_the_pathogen_setting_lists_every_profile_and_reaches_nextflow():
    p = wizard.PARAM_BY_ID["pathogen"]
    assert p["choices"] == pathogens.ids() and p["default"] == "lassa"
    P = wizard.validate_params({"pathogen": "mpox"}, None)
    args = wizard.nf_args(P, str)
    assert args[args.index("--pathogen") + 1] == "mpox"
    with pytest.raises(ValueError):
        wizard.validate_params({"pathogen": "smallpox2"}, None)


def test_no_workflow_code_names_the_lassa_segments_any_more():
    for f in NF:
        text = f.read_text(encoding="utf-8")
        assert "for SEG in S L" not in text, f
        assert "('S', 'L')" not in text, f
    cfg = (ROOT / "workflows" / "nextflow.config").read_text(encoding="utf-8")
    assert "env.GENOSUV_PATHOGEN = params.pathogen" in cfg and "pathogen = 'lassa'" in cfg


def test_assay_and_gene_of_interest_steps_now_apply_to_every_pathogen():
    from genosuv import pipeline_steps
    by = {s["id"]: s for s in pipeline_steps.STEPS}
    assert by["assays"]["pathogens"] is None and by["gpc"]["pathogens"] is None       # no longer Lassa-only
    assert "run_antigen" in by["gpc"]["params"] and "run_antigen" in by["gpc"]["gate"]["also"]
    assert by["qc"]["pathogens"] is None and by["pathogen"]["widget"] == "pathogen"
    assert pipeline_steps.STEPS[0]["id"] == "pathogen"                          # the user starts by choosing the organism


def _fa(path, entries):
    path.write_text("".join(f">{k}\n{v}\n" for k, v in entries.items()))
    return str(path)


def test_the_setup_check_catches_a_panel_for_the_wrong_organism(tmp_path):
    lassa_like = _fa(tmp_path / "lassa.fa", {f"A{i}|II|S": "ACGT" * 850 for i in range(4)} | {f"B{i}|II|L": "ACGT" * 1800 for i in range(4)})
    P = wizard.validate_params({"pathogen": "sars-cov-2"}, None)
    out = setupcheck._Findings()
    setupcheck._refs({"refs": lassa_like}, "pilot", P, out)
    codes = {f["code"] for f in out.items if f["level"] == "error"}
    assert "refs_wrong_pathogen" in codes
    out = setupcheck._Findings()
    setupcheck._refs({"refs": lassa_like}, "pilot", wizard.validate_params({}, None), out)
    assert not [f for f in out.items if f["level"] == "error"]                 # the same panel is right for Lassa


def test_a_single_segment_panel_needs_the_segment_tag_g(tmp_path):
    ok = _fa(tmp_path / "ok.fa", {f"NC_045512.{i}|B|G": "ACGT" * 7400 for i in range(1, 4)})
    bad = _fa(tmp_path / "bad.fa", {f"ref{i}": "ACGT" * 7400 for i in range(1, 4)})
    P = wizard.validate_params({"pathogen": "sars-cov-2"}, None)
    out = setupcheck._Findings()
    setupcheck._refs({"refs": ok}, "pilot", P, out)
    assert not [f for f in out.items if f["level"] == "error"]
    out = setupcheck._Findings()
    setupcheck._refs({"refs": bad}, "pilot", P, out)
    assert [f["code"] for f in out.items if f["level"] == "error"] == ["refs_ids"]


def test_primer_bed_is_checked_before_the_run(tmp_path):
    ref = _fa(tmp_path / "r.fa", {"NC_045512.2|B|G": "ACGT" * 7400})
    good = tmp_path / "p.bed"
    good.write_text("NC_045512.2\t30\t54\tnCoV-2019_1_LEFT\t60\t+\nNC_045512.2\t1183\t1205\tnCoV-2019_1_RIGHT\t60\t-\n")
    P = wizard.validate_params({"pathogen": "sars-cov-2", "primer_bed": str(good)}, None)
    out = setupcheck._Findings()
    setupcheck._primer_bed({"refs": ref}, P, "fastq", "pilot", out)
    assert out.items == []
    other = tmp_path / "o.bed"
    other.write_text("MN908947.3\t30\t54\tx\t60\t+\n")
    out = setupcheck._Findings()
    setupcheck._primer_bed({"refs": ref}, wizard.validate_params({"primer_bed": str(other)}, None), "fastq", "pilot", out)
    assert [f["code"] for f in out.items] == ["primer_bed_contig"]
    broken = tmp_path / "b.bed"
    broken.write_text("NC_045512.2\t90\t54\tx\n")
    out = setupcheck._Findings()
    setupcheck._primer_bed({"refs": ref}, wizard.validate_params({"primer_bed": str(broken)}, None), "fastq", "pilot", out)
    assert [f["code"] for f in out.items if f["level"] == "error"] == ["primer_bed_rows"]


def test_profiles_that_were_not_validated_say_so_before_a_run():
    out = setupcheck._Findings()
    setupcheck._pathogen_notes({}, wizard.validate_params({"pathogen": "mpox"}, None), "fastq", "pilot", out)
    assert "pathogen_unvalidated" in {f["code"] for f in out.items}
    out = setupcheck._Findings()
    setupcheck._pathogen_notes({}, wizard.validate_params({}, None), "fastq", "pilot", out)
    assert out.items == []                                                      # Lassa: run on real data, nothing to add


def test_the_reference_download_follows_the_pathogen(tmp_path):
    plan = wizard.build_plan
    run, steps = plan({"kind": "fetch_refs", "run_name": "r", "pathogen": "mpox"}, tmp_path)
    argv = [str(x) for x in steps[0]["argv"]]
    assert argv[argv.index("--pathogen") + 1] == "mpox" and "fetch-panel" in argv
    run, steps = plan({"kind": "fetch_refs", "run_name": "r"}, tmp_path)           # no pathogen: the Lassa panel builder, as before
    assert any("fetch_lasv_panel.py" in str(x) for x in steps[0]["argv"])
    with pytest.raises(ValueError):
        plan({"kind": "fetch_refs", "run_name": "r", "pathogen": "other"}, tmp_path)      # no accession in that profile
    with pytest.raises(pathogens.ProfileError):
        plan({"kind": "fetch_refs", "run_name": "r", "pathogen": "nope"}, tmp_path)


def test_a_sample_with_no_reads_is_reported_not_fatal():
    """minimap2 writes no SAM header for empty input, so `| samtools sort` failed and one empty sample ended a whole run."""
    text = (ROOT / "workflows" / "modules" / "processes.nf").read_text(encoding="utf-8")
    assert "has no reads after QC" in text and "samtools view -b -o screen.bam -" in text
    assert '[ ! -s "${r2}" ] && [ -s "${r1}" ]' in text          # the empty-R2 refusal applies only when R1 has reads


def test_outcome_states_are_explicit_and_consistent_with_detected():
    from genosuv import pathogen as P
    rule = dict(P.DEFAULT_RULE)
    cases = [((3, 50.0, 0.0, None), "insufficient_reads"), ((50, 0.5, 0.0, None), "below_rpm"),
             ((50, 20.0, 5.0, None), "explained_by_control"), ((50, 20.0, 0.0, 0.01), "low_breadth"), ((50, 20.0, 0.0, 0.5), "detected")]
    for args, want in cases:
        assert P.outcome_of(*args, rule) == want
    assert set(P.OUTCOMES) == {w for _, w in cases}


def test_call_rows_carry_outcome_matching_detected(tmp_path):
    from genosuv import pathogen as P
    rep = {"total": 1_000_000, "taxa": {"X": {"clade_reads": 4}}}
    rows = P.call({"s1": rep}, ["X"])
    assert rows[0]["outcome"] == "insufficient_reads" and rows[0]["detected"] == 0
