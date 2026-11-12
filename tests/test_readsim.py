"""The read-level simulator and the benchmark that scores a real pipeline against it.

These tests check the simulator's own model (an error model that does not produce errors
tests nothing) and that the scorer actually fails the bug classes the audit found - above all
a consensus that fills unresolved sites with the reference base, which the old
evidence-file benchmark could never have caught.
"""
from __future__ import annotations

import gzip
import json
import random
from pathlib import Path

import pytest

from genosuv import readbench, readcohort, readsim
from genosuv.cli import main
from genosuv.metadata import read_tsv
from genosuv.seqio import read_fasta, write_fasta


# ---------------------------------------------------------------- error model
def test_errors_occur_at_the_reported_quality():
    """A base reported Q20 must be wrong about 1% of the time: the quality string has to mean
    something, or a quality-aware caller is being flattered rather than tested."""
    rnd = random.Random(1)
    model = readsim.ErrorModel(q_start=20.0, q_end=20.0, read_len=100, indel_rate=0.0)
    template = "".join(rnd.choice("ACGT") for _ in range(100))
    errs = bases = 0
    for _ in range(400):
        obs, qual, subs, _ = model.apply(template, rnd)
        errs += subs
        bases += len(obs)
        assert len(qual) == len(obs) == 100
    rate = errs / bases
    assert 0.005 < rate < 0.02, rate


def test_quality_decays_along_the_read():
    model = readsim.ErrorModel(q_start=38, q_end=27, read_len=150)
    assert model.quality_at(0) > model.quality_at(75) > model.quality_at(149)
    assert round(model.quality_at(0)) == 38 and round(model.quality_at(149)) == 27


def test_indels_are_produced_and_homopolymers_are_worse():
    rnd = random.Random(2)
    model = readsim.ErrorModel(q_start=40, q_end=40, read_len=200, indel_rate=0.02)
    plain = "".join(rnd.choice("ACGT") for _ in range(200))
    homo = ("A" * 10 + "C" * 10) * 10
    n_plain = sum(model.apply(plain, rnd)[3] for _ in range(60))
    n_homo = sum(model.apply(homo, rnd)[3] for _ in range(60))
    assert n_plain > 0 and n_homo > n_plain


def test_capture_bias_has_dropout_regions():
    rnd = random.Random(3)
    bias = readsim.CaptureBias(3000, rnd, dropouts=2, dropout_len=200, dropout_depth=0.02)
    weights = [bias.weight(p) for p in range(3000)]
    assert min(weights) < 0.1 * (sum(weights) / len(weights)), "no region drops out"
    assert max(weights) > 0.5


def test_depth_falls_with_ct():
    """The confounder itself: a high-Ct sample must yield far less data."""
    assert readsim.depth_for_ct(18) > readsim.depth_for_ct(28) > readsim.depth_for_ct(36)
    assert readsim.depth_for_ct(36) < 0.25 * readsim.depth_for_ct(22)


# ---------------------------------------------------------------- one library
def test_simulated_library_has_host_duplicates_and_adapters(tmp_path):
    rnd = random.Random(4)
    genome = {"X|S": "".join(rnd.choice("ACGT") for _ in range(3000))}
    host = readsim._host_genome(rnd, 20000)
    r1, r2 = tmp_path / "a_R1.fastq.gz", tmp_path / "a_R2.fastq.gz"
    st = readsim.simulate_sample(genome, 40, r1, r2, rnd, host_fraction=0.3, host_seq=host,
                                 duplicate_rate=0.1)
    assert st["target_pairs"] > 0 and st["host_pairs"] > 0 and st["duplicate_pairs"] > 0
    assert 0.6 < st["on_target_fraction"] < 0.8          # host background is really there
    lines = gzip.open(r1, "rt").read().splitlines()
    assert len(lines) % 4 == 0 and lines[0].startswith("@")
    assert all(len(lines[i + 1]) == len(lines[i + 3]) for i in range(0, min(400, len(lines)), 4))
    # both mates present, same names, in the same order
    n1 = [l for l in lines if l.startswith("@")]
    n2 = [l for l in gzip.open(r2, "rt").read().splitlines() if l.startswith("@")]
    assert len(n1) == len(n2)


def test_reads_are_not_identical_to_the_template():
    """If the simulator wrote perfect reads, every mapper and caller would look perfect."""
    rnd = random.Random(5)
    model = readsim.ErrorModel(read_len=100)
    template = "".join(rnd.choice("ACGT") for _ in range(100))
    observed = {model.apply(template, rnd)[0] for _ in range(50)}
    assert len(observed) > 1 and template not in observed or len(observed) > 5


# ---------------------------------------------------------------- the cohort
@pytest.fixture(scope="module")
def cohort(tmp_path_factory):
    d = tmp_path_factory.mktemp("readsim")
    summary = readcohort.simulate_run(d, n_samples=6, seed=11, depth_scale=0.05)
    return d, summary


def test_cohort_writes_reads_truth_and_criteria(cohort):
    d, summary = cohort
    assert (d / "fastq").is_dir() and list((d / "fastq").glob("*_R1.fastq.gz"))
    for name in ("truth_samples.tsv", "truth_variants.tsv", "truth_genomes.fasta",
                 "refs.fasta", "metadata.tsv", "criteria.json", "truth_meta.json"):
        assert (d / name).exists(), name
    assert summary["cluster_members"]


def test_criteria_are_fixed_before_the_analyses_and_include_negative_ones(cohort):
    d, _ = cohort
    crit = json.loads((d / "criteria.json").read_text(encoding="utf-8"))
    assert crit["no_spurious_variant_outcome_association"]["max_significant_variants"] == 0
    assert crit["index_hopping_not_a_detection"]["must_not_equal"] == "LIKELY_MISSED_LASV"
    assert "max_reference_filled_fraction" in crit["no_reference_bases_at_unresolved_sites"]


def test_reference_panel_does_not_contain_the_true_genomes(cohort):
    """A benchmark whose reference panel includes the answer measures nothing."""
    d, _ = cohort
    refs = set(read_fasta(d / "refs.fasta").values())
    truth = set(read_fasta(d / "truth_genomes.fasta").values())
    assert not (refs & truth)


def test_outcome_is_confounded_with_ct_and_not_with_the_genome(cohort):
    d, _ = cohort
    rows = [r for r in read_tsv(d / "truth_samples.tsv") if r["outcome"] in ("Dead", "Alive")]
    dead = [float(r["ct_gpc"]) for r in rows if r["outcome"] == "Dead"]
    alive = [float(r["ct_gpc"]) for r in rows if r["outcome"] == "Alive"]
    if dead and alive:                                  # the association is built into the model
        assert sum(dead) / len(dead) <= sum(alive) / len(alive) + 2.0
    assert json.loads((d / "truth_meta.json").read_text(encoding="utf-8"))["note"].startswith("outcome depends on Ct")


def test_negative_control_receives_hopped_reads(cohort):
    """The control is contaminated by construction: an audit that calls it a missed case is wrong."""
    d, _ = cohort
    ntc = [r for r in read_tsv(d / "truth_samples.tsv") if r["sample_id"] == "NTC1"]
    assert ntc and int(ntc[0]["hopped_in_pairs"]) > 0


def test_sequencing_depth_tracks_ct_across_the_cohort(cohort):
    d, _ = cohort
    rows = [r for r in read_tsv(d / "truth_samples.tsv") if r["ct_gpc"]]
    pairs = sorted((float(r["ct_gpc"]), int(r["total_pairs"])) for r in rows)
    assert pairs[0][1] > pairs[-1][1], "the lowest-Ct library should be the deepest"


# ---------------------------------------------------------------- the scorer
def test_scorer_passes_a_perfect_pipeline(cohort, tmp_path):
    """Feeding the truth back in must pass: a scorer that fails everything proves nothing."""
    d, _ = cohort
    cons = tmp_path / "perfect"
    cons.mkdir()
    write_fasta(read_fasta(d / "truth_genomes.fasta"), cons / "all.consensus.fasta")
    rows = readbench.score(d, cons)
    by = {r["criterion"]: r for r in rows}
    assert by["consensus_accuracy"]["pass"]
    assert by["no_reference_bases_at_unresolved_sites"]["pass"]


def test_scorer_catches_reference_bases_at_unresolved_sites(cohort, tmp_path):
    """The exact bug the audit found: filling filtered sites with the reference base. The old
    evidence-file benchmark could not see it, because no consensus was ever built."""
    d, _ = cohort
    truth = read_fasta(d / "truth_genomes.fasta")
    refs = read_fasta(d / "refs.fasta")
    bad = {}
    for key, seq in truth.items():
        nearest = readbench._nearest_ref(refs, key, seq)
        bad[key] = nearest if nearest else seq          # hand back the reference, not the sample
    cons = tmp_path / "reffilled"
    cons.mkdir()
    write_fasta(bad, cons / "all.consensus.fasta")
    by = {r["criterion"]: r for r in readbench.score(d, cons)}
    assert not by["no_reference_bases_at_unresolved_sites"]["pass"]
    assert not by["consensus_accuracy"]["pass"]


def test_a_criterion_nothing_was_eligible_for_is_not_a_pass_in_disguise(cohort, tmp_path):
    """The shallow test cohort has no deep library, so genome recovery was not tested. That has
    to be stated, not scored as 100%."""
    d, _ = cohort
    empty = tmp_path / "empty"
    empty.mkdir()
    write_fasta({}, empty / "none.consensus.fasta")
    by = {r["criterion"]: r for r in readbench.score(d, empty)}
    assert by["recovered_genomes"]["value"] == "NOT_APPLICABLE"
    assert "not tested" in by["recovered_genomes"]["note"]


def test_scorer_fails_when_eligible_libraries_produced_nothing(cohort, tmp_path):
    d, _ = cohort
    crit = json.loads((d / "criteria.json").read_text(encoding="utf-8"))
    crit["recovered_genomes"]["min_depth_x"] = 1          # every library is now eligible
    empty = tmp_path / "empty2"
    empty.mkdir()
    write_fasta({}, empty / "none.consensus.fasta")
    by = {r["criterion"]: r for r in readbench.score(d, empty, crit)}
    assert not by["recovered_genomes"]["pass"] and by["recovered_genomes"]["value"] == 0.0


def test_downstream_scoring_fails_a_missing_audit(cohort, tmp_path):
    d, _ = cohort
    results = tmp_path / "results"
    results.mkdir()
    by = {r["criterion"]: r for r in readbench.score_downstream(d, results)}
    assert not by["index_hopping_not_a_detection"]["pass"]
    assert not by["sequencing_selection_is_reported"]["pass"]


def test_downstream_scoring_fails_a_spurious_variant_association(cohort, tmp_path):
    from genosuv.metadata import write_tsv
    d, _ = cohort
    results = tmp_path / "results2"
    results.mkdir()
    write_tsv([{"sample_id": "NTC1", "call": "NO_LASV_EVIDENCE"}], results / "negatives_audit.tsv")
    write_tsv([{"variant": "E123K", "fisher_q_bh": "0.001"}], results / "variant_outcome.tsv")
    by = {r["criterion"]: r for r in readbench.score_downstream(d, results)}
    assert by["index_hopping_not_a_detection"]["pass"]
    assert not by["no_spurious_variant_outcome_association"]["pass"]


# ---------------------------------------------------------------- CLI
def test_benchmark_without_tools_is_skipped_not_passed(cohort, tmp_path, monkeypatch):
    """A benchmark that could not run must never be reported as a pass."""
    d, _ = cohort
    monkeypatch.setattr(readbench.shutil, "which", lambda n: None)
    rc = main(["read-benchmark", "--simdir", str(d), "--outdir", str(tmp_path / "b"), "--mode", "tools"])
    assert rc == 2
    status = json.loads((tmp_path / "b" / "run_status.json").read_text(encoding="utf-8"))
    assert status["status"] == "SKIPPED" and "minimap2" in status["reason"]


def test_read_sim_command_writes_a_run(tmp_path):
    out = tmp_path / "sim"
    assert main(["read-sim", "--outdir", str(out), "--samples", "3", "--depth-scale", "0.03",
                 "--seed", "5"]) == 0
    assert list((out / "fastq").glob("*_R1.fastq.gz")) and (out / "criteria.json").exists()


# ---------------------------------------------------------------- bugs found by running it
def test_failed_pipeline_run_is_not_scored(cohort, tmp_path, monkeypatch):
    """A failed run and a wrong answer are different findings. Scoring a failed run reported
    '0 of 3 criteria met', which reads as 'the pipeline answered and was wrong' when in fact
    it never produced an answer."""
    d, _ = cohort
    monkeypatch.setattr(readbench, "run_nextflow",
                        lambda *a, **k: {"status": "FAILED", "exit": 1, "detail": "boom"})
    out = tmp_path / "failed"
    rc = main(["read-benchmark", "--simdir", str(d), "--outdir", str(out), "--mode", "nextflow"])
    assert rc == 3
    assert not (out / "read_benchmark.tsv").exists(), "a failed run must not produce a score sheet"
    assert json.loads((out / "run_status.json").read_text(encoding="utf-8"))["status"] == "FAILED"


def test_tool_detection_looks_inside_wsl_not_only_the_host_path(monkeypatch):
    """On Windows these tools live in WSL by design; checking only the Windows PATH reported
    'nextflow is not installed' on a machine that had it."""
    monkeypatch.setattr(readbench.shutil, "which", lambda n: None if n != "wsl" else "wsl")
    monkeypatch.setattr(readbench, "IS_WIN", True)
    monkeypatch.setattr(readbench, "wsl_available", lambda: True)
    monkeypatch.setattr(readbench, "in_wsl",
                        lambda cmd, **k: (0, "/usr/bin/minimap2") if "minimap2" in cmd else (1, ""))
    where = readbench.tools_available(["minimap2", "samtools"])
    assert where["minimap2"] == "wsl" and where["samtools"] == ""


def test_relative_paths_are_resolved_before_translation(tmp_path, monkeypatch):
    """`genosuv read-benchmark --simdir sim_run` passes a relative path; translating one for
    WSL is refused by design, so it must be resolved first."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "sub").mkdir()
    got = readbench._p(False, "sub")
    assert got == str((tmp_path / "sub").resolve())


def test_fastq_channel_accepts_a_directory_of_only_one_extension():
    """checkIfExists on a LIST of patterns requires EVERY pattern to match, so a directory
    holding only .fastq.gz failed with 'no files match *.fq.gz'."""
    nf = (Path(__file__).resolve().parent.parent / "workflows" / "main.nf").read_text(encoding="utf-8")
    block = nf.split("params.fastq_dir)")[1][:1200]
    assert "checkIfExists: true" not in block.split("ch_lane_files")[1][:600]
    assert "ifEmpty" in block


def test_memory_ceiling_is_not_hard_coded():
    """A hard-coded ceiling above the machine's RAM means resourceLimits never caps anything
    and tasks fail before running."""
    cfg = (Path(__file__).resolve().parent.parent / "workflows" / "nextflow.config").read_text(encoding="utf-8")
    assert "MemTotal" in cfg and "max_memory = '32.GB'" not in cfg


def test_downstream_outputs_are_found_in_the_numbered_publish_directories(cohort, tmp_path):
    """The pipeline publishes to 08_clusters, 12_surveillance, 14_negatives_audit and so on.
    Looking in one directory found none of them and scored every criterion as missing."""
    from genosuv.metadata import write_tsv
    d, _ = cohort
    results = tmp_path / "tree"
    (results / "14_negatives_audit").mkdir(parents=True)
    (results / "12_surveillance").mkdir(parents=True)
    write_tsv([{"sample_id": "NTC1", "call": "NO_LASV_EVIDENCE"}],
              results / "14_negatives_audit" / "negatives_audit.tsv")
    write_tsv([{"group": "sequenced", "n": 3}], results / "12_surveillance" / "sequencing_selection.tsv")
    by = {r["criterion"]: r for r in readbench.score_downstream(d, results)}
    assert by["index_hopping_not_a_detection"]["pass"]
    assert by["sequencing_selection_is_reported"]["pass"]


def test_selftest_covers_everything_the_workflow_calls():
    """A container built before a new option existed fails deep inside a task with
    'unrecognized arguments', and -resume cannot tell that the image changed. The preflight
    turns that into one clear failure at the start, so its requirement list must stay in step
    with what the workflow actually invokes."""
    import re
    from genosuv.cli_extra import WORKFLOW_REQUIREMENTS
    root = Path(__file__).resolve().parent.parent
    nf = "\n".join((root / "workflows" / p).read_text(encoding="utf-8")
                   for p in ("main.nf", "modules/processes.nf", "modules/extras.nf"))
    called = set(re.findall(r"genosuv ([a-z][a-z0-9-]+)", nf)) - {"selftest"}
    declared = {c for c, _ in WORKFLOW_REQUIREMENTS}
    assert called <= declared, f"the workflow calls commands the preflight does not check: {called - declared}"


def test_selftest_passes_on_this_installation():
    from genosuv.cli import main
    assert main(["selftest"]) == 0
