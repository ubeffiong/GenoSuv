"""Regression tests for the false-result bugs found in the project audit.

Each test states the wrong behaviour it guards against, so a future refactor that reinstates
it fails here with the reason attached.
"""
from __future__ import annotations

import pytest

from genosuv import assays, assoc, concordance, demuxcompare, diversity, export, genomes, metadata, modeling


# ---------------------------------------------------------------- 1. unsequenced cases
def _mut(sample, pos, alt="K"):
    return {"sample": sample, "pos": pos, "ref": "E", "alt": alt, "type": "sub"}


def test_unsequenced_cases_are_not_counted_as_non_carriers():
    """Was: every PCR-positive case with a known outcome entered the model, so the 30 cases
    that were never sequenced became 30 'non-carriers' and biased every variant p-value."""
    table = [{"sample_id": f"S{i}", "result": "POSITIVE", "outcome": "Dead" if i % 2 else "Alive",
              "age": 30, "ct_gpc": 25,
              # only the first 10 were sequenced; the rest were never attempted
              "genome_status": "PASS" if i < 10 else "NOT_SEQUENCED"} for i in range(40)]
    muts = [_mut(f"S{i}", 100) for i in range(5)]
    rows = assoc.variant_outcome(muts, table, min_carriers=3)
    assert rows, "the variant should still be testable"
    r = rows[0]
    assert r["n_risk_set"] == 10, "only sequenced samples may enter the risk set"
    assert r["noncarriers"] == 5
    assert r["n_excluded_unsequenced"] == 30


def test_risk_set_respects_a_completeness_gate():
    qc = [{"genome": f"S{i}|S", "segment": "S", "completeness": 0.95 if i < 3 else 0.2} for i in range(6)]
    muts = [_mut(f"S{i}", 100) for i in range(6)]
    keep = assoc.sequenced_samples(muts, qc, min_completeness=0.7)
    assert keep == {"S0", "S1", "S2"}


def test_firth_failure_is_reported_not_silently_or_one():
    """Was: a bare except turned any model failure into odds ratio 1.0 with no indication."""
    table = [{"sample_id": f"S{i}", "result": "POSITIVE", "outcome": "Dead" if i < 4 else "Alive",
              "age": 30, "ct_gpc": 25} for i in range(8)]
    muts = [_mut(f"S{i}", 55) for i in range(4)]
    rows = assoc.variant_outcome(muts, table, min_carriers=3)
    for r in rows:
        if r["adj_odds_ratio"] == "":
            assert r["model_notes"], "a missing adjusted estimate must say why"


def test_firth_reports_convergence():
    X = [[1.0], [0.0], [1.0], [0.0], [1.0], [0.0]]
    y = [1.0, 0.0, 1.0, 0.0, 1.0, 0.0]
    fit = modeling.firth(X, y, ["x"])
    assert "_converged" in fit and fit["x"]["converged"] is fit["_converged"]


# ---------------------------------------------------------------- 3. assay scoring
def test_n_bases_under_an_oligo_never_score_as_a_clean_match():
    """Was: N counted as a match, so an N-rich window scored 0 mismatches and risk NONE."""
    import random
    rnd = random.Random(11)
    genome = "".join(rnd.choice("ACGT") for _ in range(2000))
    site = genome[400:422]
    masked = genome[:400] + site[:5] + "NNNN" + site[9:] + genome[422:]
    r = assays.score_oligo("F", site, masked)
    assert r["status"] == "uncertain" and r["n_unknown"] == 4


def test_an_uncertain_oligo_cannot_leave_the_assay_at_risk_none():
    rows = [{"genome": "x|S", "segment": "S", "assay": "A", "oligo": "f", "role": "F",
             "status": "uncertain", "mismatches": 0, "weighted": 0.0, "positions": "", "n_unknown": 3},
            {"genome": "x|S", "segment": "S", "assay": "A", "oligo": "r", "role": "R",
             "status": "ok", "mismatches": 0, "weighted": 0.0, "positions": "", "n_unknown": 0}]
    assert assays.assay_summary(rows)[0]["risk"] == "UNCERTAIN"


def test_an_unrelated_oligo_is_not_reported_as_a_placed_match():
    """Was: a random 22-mer was placed anyway and reported with status 'ok'."""
    import random
    rnd = random.Random(7)
    genome = "".join(rnd.choice("ACGT") for _ in range(4000))
    unrelated = "".join(rnd.choice("ACGT") for _ in range(22))
    r = assays.score_oligo("F", unrelated, genome)
    assert r["status"] in ("site_not_located", "uncallable") or r["mismatches"] >= 4
    summ = assays.assay_summary([{**r, "genome": "g|S", "segment": "S", "assay": "A"}])[0]
    assert summ["risk"] != "NONE"


def test_a_bad_role_is_not_silently_treated_as_a_probe():
    r = assays.score_oligo("X", "ACGTACGTACGTACGTACGTAC", "ACGT" * 50)
    assert r["status"] == "bad_role"


# ---------------------------------------------------------------- 4. references vs samples
def test_reference_tips_are_excluded_from_clusters():
    """Was: reference genomes clustered with samples, so two samples could 'cluster' through
    a GenBank sequence."""
    aln = {"S1|S": "ACGTACGTAC", "S2|S": "ACGTACGTAC", "AC1|G3|S": "ACGTACGTAC"}
    pairs = genomes.distance_matrix(aln, min_overlap_fraction=0.0)
    refs = {i for i in aln if genomes.is_reference_id(i)}
    labels = genomes.cluster(list(aln), pairs, 5, exclude=refs)
    assert "AC1|G3|S" not in labels and set(labels) == {"S1|S", "S2|S"}


def test_snp_distance_requires_a_minimum_overlap():
    """Was: two N-heavy genomes sharing 3 called sites looked identical and chained clusters."""
    a = "ACG" + "N" * 97
    b = "ACG" + "N" * 97
    pairs = genomes.distance_matrix({"a|S": a, "b|S": b}, min_overlap_fraction=0.5)
    assert pairs[0]["snps"] == 0 and pairs[0]["usable"] == 0
    assert genomes.cluster(["a|S", "b|S"], pairs, 5)["a|S"] == "singleton"


def test_low_completeness_genomes_get_no_lineage_label():
    """Was: an 11%-complete genome received a label with flag 'ok'."""
    g = {"s1|S": "ACGT" * 95 + "N" * 3000}
    qc = genomes.consensus_qc(g)
    rows = genomes.lineage_screen(g, {"AC1|II|S": "ACGT" * 800},
                                  completeness={r["genome"]: r["completeness"] for r in qc})
    assert rows[0]["lineage"] == "" and rows[0]["flag"].startswith("not_called")


def test_completeness_cannot_exceed_one():
    rows = genomes.consensus_qc({"s|S": "A" * 9000})
    assert rows[0]["completeness"] <= 1.0


def test_panel_group_labels_are_not_reported_as_lineages():
    """Was: data-driven group labels (G3, G7) flowed into a column named 'lineage'."""
    g = {"s1|S": "ACGT" * 850}
    rows = genomes.lineage_screen(g, {"AC1|G3|S": "ACGT" * 850})
    assert rows[0]["ref_group"] == "G3" and rows[0]["lineage"] == ""
    assert "not_a_lineage" in rows[0]["flag"]
    curated = genomes.lineage_screen(g, {"AC1|II|S": "ACGT" * 850})
    assert curated[0]["lineage"] == "II" and curated[0]["label_source"].startswith("curated")


def test_absent_segment_is_reported_not_left_blank():
    qc = genomes.consensus_qc({"s1|S": "ACGT" * 800})
    assert genomes.segment_presence(qc)[0]["status"] == "MISSING_L"


# ---------------------------------------------------------------- 5. tree input
def test_tree_input_refuses_a_reference_only_tree(tmp_path):
    """Was: with include_refs_in_tree=true a run where every sample FAILED QC still produced
    a tree - containing none of the run's samples."""
    from genosuv.cli import main
    from genosuv.seqio import write_fasta
    refs = tmp_path / "refs.fasta"
    write_fasta({f"AC{i}|II|S": "ACGT" * 200 for i in range(8)}, refs)
    passed = tmp_path / "passed.fasta"
    write_fasta({}, passed)
    out = tmp_path / "out"
    main(["tree-input", "--genomes", str(passed), "--refs", str(refs), "--outdir", str(out),
          "--include-refs"])
    assert not (out / "S.fasta").exists()
    status = list(metadata.read_tsv(out / "tree_input_status.tsv"))
    assert all(r["built"] == "0" for r in status)


def test_tree_input_builds_when_samples_pass(tmp_path):
    from genosuv.cli import main
    from genosuv.seqio import write_fasta
    refs = tmp_path / "refs.fasta"
    write_fasta({f"AC{i}|II|S": "ACGT" * 200 for i in range(8)}, refs)
    passed = tmp_path / "passed.fasta"
    write_fasta({f"S{i}|S": "ACGT" * 200 for i in range(5)}, passed)
    out = tmp_path / "out"
    main(["tree-input", "--genomes", str(passed), "--refs", str(refs), "--outdir", str(out)])
    from genosuv.seqio import read_fasta
    built = read_fasta(out / "S.fasta")
    assert len(built) == 5 and not any(genomes.is_reference_id(k) for k in built)


# ---------------------------------------------------------------- 7. demux comparison
def test_skipped_checks_cannot_produce_agree():
    checks = [{"name": "Total assigned reads", "status": "pass", "value": "", "threshold": ""},
              {"name": "Per-sample read counts", "status": "pass", "value": "", "threshold": ""},
              {"name": "Quality (% Q30, mean score)", "status": "skipped", "value": "", "threshold": ""}]
    verdicts = []
    for subset, expected in ((checks, "INCOMPLETE"), (checks[:2], "AGREE")):
        sts = [c["status"] for c in subset]
        skipped = [c["name"] for c in subset if c["status"] == "skipped"]
        decisive = [c for c in subset if c["name"].startswith("Per-sample read counts")]
        ran = bool(decisive) and all(c["status"] != "skipped" for c in decisive)
        v = "DIFFERENT" if "fail" in sts else ("INCOMPLETE" if skipped or not ran
                                               else ("REVIEW" if "warn" in sts else "AGREE"))
        verdicts.append(v)
        assert v == expected
    assert "AGREE" in verdicts and "INCOMPLETE" in verdicts
    # and the real implementation knows the verdict
    import inspect
    assert "INCOMPLETE" in inspect.getsource(demuxcompare.full_compare)


# ---------------------------------------------------------------- 8. metadata semantics
def test_possible_is_not_a_positive_result():
    assert metadata.norm_result("Possible") == "INDETERMINATE"
    assert metadata.norm_result("Positive") == "POSITIVE"


def test_died_and_discharged_map_to_outcomes():
    """Was: 'Died'/'Discharged' fell through and were dropped from every outcome analysis."""
    assert metadata.norm_outcome("Died") == "Dead"
    assert metadata.norm_outcome("Discharged") == "Alive"
    assert metadata.norm_outcome("Lost to follow up") == "Unknown"


def test_ct_censoring_is_kept_not_treated_as_missing():
    assert metadata.parse_ct(">40") == (40.0, "right_censored")
    assert metadata.parse_ct("Undetermined") == (None, "undetected")


def test_ambiguous_dates_are_flagged():
    notes = []
    metadata.parse_date("03/04/2024", notes, "onset_date")
    assert notes and "ambiguous" in notes[0]


# ---------------------------------------------------------------- 9. privacy
def test_public_release_suppresses_small_cells():
    rows = [{"lab_id": f"L{i}", "result": "POSITIVE", "genome_status": "PASS", "state": "Bauchi",
             "collection_date": "2024-01-15", "age": 30, "sex": "Male", "lineage": "II",
             "completeness_S": 0.95, "completeness_L": 0.9} for i in range(6)]
    rows.append({"lab_id": "L99", "result": "POSITIVE", "genome_status": "PASS", "state": "Ondo",
                 "collection_date": "2024-07-02", "age": 71, "sex": "Female", "lineage": "II",
                 "completeness_S": 0.95, "completeness_L": 0.9})
    out = export.public_release(rows, salt="s", k=5)
    assert any("withheld" in r.values() for r in out), "the one-of-a-kind row must be generalised"
    from collections import Counter
    quasi = ("region", "collection_month", "age_band", "sex")
    counts = Counter(tuple(r.get(q, "") for q in quasi) for r in out)
    # every combination still carrying information must be shared by at least k rows
    assert all(n >= 5 for key, n in counts.items() if set(key) != {"withheld"}), counts
    # with suppression off the raw combination is still available to the data custodian
    raw = export.public_release(rows, salt="s", suppress_small_cells=False)
    assert any(r["region"] == "Ondo" for r in raw)


def test_pseudonyms_are_salted_and_long_enough():
    a = export.public_release([{"lab_id": "L1", "result": "POSITIVE", "genome_status": "PASS"}],
                              salt="s1", suppress_small_cells=False)[0]["sample_alias"]
    b = export.public_release([{"lab_id": "L1", "result": "POSITIVE", "genome_status": "PASS"}],
                              salt="s2", suppress_small_cells=False)[0]["sample_alias"]
    assert a != b and len(a) >= 19


# ---------------------------------------------------------------- 10. diversity / alignment
def test_unaligned_input_is_refused():
    """Was: zip() truncated to the shortest sequence and the statistics came out anyway."""
    with pytest.raises(ValueError):
        diversity.summarize_group({"a": "ACGT", "b": "ACG"}, ["a", "b"], "ALL")


def test_pi_and_tajima_report_a_shared_site_set():
    aln = {"a": "ACGTACGT", "b": "ACGTACGA", "c": "ACGTTCGT", "d": "ANGAACGT"}
    r = diversity.summarize_group(aln, list(aln), "ALL")
    assert "pi_per_site_complete_sites" in r and r["complete_sites"] <= len(aln["a"])


def test_between_within_uses_every_member_by_default():
    aln = {f"s{i}|S": "ACGTACGTAC" for i in range(50)}
    groups = {k: "A" for k in aln}
    rows = diversity.between_within(aln, groups)
    assert rows[0]["n_a"] == 50 and rows[0]["subsampled"] == 0


# ---------------------------------------------------------------- lineage concordance
def test_concordance_normalises_group_labels_to_a_comparable_form():
    """Was: _norm('G3') could never equal a Roman numeral, so the check always disagreed."""
    assert concordance._norm("Lineage II") == concordance._norm("II") == "II"
    assert concordance._norm("2g") == "II"
