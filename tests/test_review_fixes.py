"""Regression tests for findings from the review of the user's seven commits (read benchmark,
exports, readiness, lineage calling, TreeTime wiring). Each test states the wrong behaviour."""
from __future__ import annotations

import pytest

from genosuv import export, genomes, lineagecall, readiness

STRONG = "a-long-private-test-salt-0123"


# ---------------------------------------------------------------- salt and k floors
def test_a_short_salt_or_a_tiny_k_is_refused_where_a_release_is_made():
    """Was: a one-character salt and k=1 were accepted, so aliases could be re-derived from the
    small lab-id space and single people were released as they are."""
    with pytest.raises(ValueError, match="at least 12"):
        export.check_release_params("short", 5)
    with pytest.raises(ValueError, match="k must be"):
        export.check_release_params(STRONG, 1)
    export.check_release_params(STRONG, 3)
    from genosuv import integration
    rows = [{"lab_id": "L1", "result": "POSITIVE", "genome_status": "PASS", "state": "X"}]
    with pytest.raises(ValueError, match="at least 12"):
        integration.genbank_source_modifiers(rows, "s", consent_confirmed=True)
    with pytest.raises(ValueError, match="k must be"):
        integration.pathoplexus_metadata(rows, STRONG, consent_confirmed=True, k=1)


def test_the_salt_can_come_from_the_environment(monkeypatch):
    monkeypatch.setenv("GENOSUV_SALT", STRONG)
    assert export.resolve_salt(None) == STRONG
    assert export.resolve_salt("explicit-value") == "explicit-value"
    monkeypatch.delenv("GENOSUV_SALT")
    assert export.resolve_salt(None) == ""


def test_federated_summary_refuses_identifying_columns_and_small_k():
    """Was: --by accepted any column (lab_id, age, collection_date) and --k 1 released everything."""
    rows = [{"sample_id": f"S{i}", "state": "A", "collection_date": "2024-11-02", "genome_status": "PASS",
             "lab_id": f"L{i}"} for i in range(10)]
    for bad in ("lab_id", "sample_id", "collection_date", "age"):
        with pytest.raises(ValueError, match="cannot aggregate"):
            export.federated_summary(rows, by=bad, k=5)
    with pytest.raises(ValueError, match="k must be"):
        export.federated_summary(rows, by="state", k=1)
    agg, issues = export.federated_summary(rows, by="state", k=5)
    assert agg and agg[0]["genomes"] == 10


def test_federated_issues_do_not_state_the_suppressed_genome_count():
    """Was: 'N genome(s) fall in cells too small' - against a known total that number reveals the
    suppressed cells."""
    rows = ([{"sample_id": f"S{i}", "state": "A", "genome_status": "PASS", "collection_date": "2024-11-02"} for i in range(8)]
            + [{"sample_id": "T1", "state": "B", "genome_status": "PASS", "collection_date": "2024-11-02"}])
    agg, issues = export.federated_summary(rows, by="state", k=5)
    text = " ".join(i["detail"] for i in issues)
    assert "1 cell(s) were suppressed" in text and "deliberately not stated" in text
    assert "1 genome" not in text


# ---------------------------------------------------------------- readiness: informative, not just filled
def _row(i, **kw):
    base = {"lab_id": f"L{i}", "result": "POSITIVE", "genome_status": "PASS", "specimen_type": "blood",
            "timepoint": "1", "host_species": "human", "lga": "Toro", "outcome": "Alive", "ct_gpc": "25"}
    base.update(kw)
    return base


def test_filled_but_uninformative_columns_are_not_ready():
    """Was: five rows that all said blood / human / one LGA / timepoint 1 gave READY for One Health,
    compartment analysis, within-host evolution and Mantel."""
    rep = {r["analysis"]: r for r in readiness.report([_row(i) for i in range(5)])}
    for name in ("One Health / reservoir genomics", "compartment analysis (persistence)",
                 "within-host longitudinal evolution", "isolation by distance (Mantel)", "outcome association"):
        assert rep[name]["status"] != "READY", name
        assert rep[name]["why_not_ready"], name


def test_informative_data_are_ready():
    rows = []
    for i in range(40):
        rows.append(_row(i, specimen_type="blood" if i % 2 else "semen", lga=f"LGA{i % 4}",
                         outcome="Dead" if i % 4 == 0 else "Alive", host_species="human" if i % 5 else "Mastomys natalensis",
                         timepoint=str(i % 2 + 1), lab_id=f"P{i // 2}_{i % 2}", person_id=f"P{i // 2}"))
    rep = {r["analysis"]: r for r in readiness.report(rows)}
    for name in ("One Health / reservoir genomics", "compartment analysis (persistence)",
                 "within-host longitudinal evolution", "isolation by distance (Mantel)", "outcome association"):
        assert rep[name]["status"] == "READY", (name, rep[name]["why_not_ready"])


def test_readiness_is_judged_on_the_rows_the_analysis_uses():
    """Was: sequencing_date was measured against every row, including PCR-negatives and failed
    libraries that never get one."""
    rows = [_row(i, sequencing_date="2024-06-01", collection_date="2024-05-01") for i in range(10)]
    rows += [_row(100 + i, genome_status="FAIL") for i in range(30)]
    t = {r["analysis"]: r for r in readiness.report(rows)}["turnaround audit"]
    assert t["status"] == "READY" and t["judged_on"].startswith("10 ")


# ---------------------------------------------------------------- lineage calling
def test_a_label_less_panel_is_not_curated():
    """Was: all([]) is True, so a panel whose ids had no label field was treated as curated."""
    assert not genomes.panel_is_curated({})
    assert not genomes.panel_is_curated({"AC1": "ACGT", "AC2": "ACGT"})
    assert not genomes.panel_is_curated({"AC1|SG3|S": "ACGT"})
    assert not genomes.panel_is_curated({"AC1|II|S": "ACGT", "AC2|SG3|L": "ACGT"})
    assert genomes.panel_is_curated({"AC1|II|S": "ACGT", "AC2|IV|L": "ACGT"})


def _region_rows(s_label, l_label):
    return [{"genome": "X|S", "segment": "S", "region": "GPC", "label": s_label, "margin": 0.3, "flag": "ok",
             "containment": 0.9, "start": 1, "end": 100},
            {"genome": "X|L", "segment": "L", "region": "L", "label": l_label, "margin": 0.3, "flag": "ok",
             "containment": 0.9, "start": 1, "end": 100}]


def test_group_labels_from_different_segment_namespaces_are_not_reassortment():
    """Was: S=SG1 and L=LG1 are two vocabularies, not two lineages; every genome with both
    segments was flagged putative_reassortant."""
    d = lineagecall.discordance(_region_rows("SG1", "LG1"), curated=False)
    assert d[0]["verdict"] == "concordant"
    d = lineagecall.discordance(_region_rows("II", "IV"), curated=True)
    assert d[0]["verdict"] == "putative_reassortant"


def test_an_ambiguous_clinical_region_is_not_an_actionable_call():
    """Was: a GPC window whose best and runner-up groups were nearly tied still produced 'match
    antibody panels against this call'."""
    rows = _region_rows("II", "II")
    rows[0].update(flag="ambiguous", margin=0.01, runner_up_group="III")
    act = lineagecall.actionable_call(rows, curated=True, clinical_region="GPC")[0]
    assert "ambiguous" in act["clinical_call"] and "no clinical call" in act["action"]
    rows[0].update(flag="ok", margin=0.3)
    ok = lineagecall.actionable_call(rows, curated=True, clinical_region="GPC")[0]
    assert "GPC lineage = II" in ok["clinical_call"] and "match antibody panels" in ok["action"]


# ---------------------------------------------------------------- read-benchmark scorer
from test_readsim import cohort  # noqa: E402,F401  (fixture)
from genosuv import readbench  # noqa: E402
from genosuv.seqio import read_fasta, write_fasta  # noqa: E402


def _score(d, records, tmp_path, name):
    cons = tmp_path / name
    cons.mkdir()
    write_fasta(records, cons / "all.consensus.fasta")
    return {r["criterion"]: r for r in readbench.score(d, cons)}


def test_renamed_consensus_records_fail_instead_of_passing_vacuously(cohort, tmp_path):
    """Was: records whose ids were not in the truth were skipped, so a pipeline that renamed
    '<id>|S' to '<id>' scored 'no sample had a comparable reference' - a pass."""
    d, _ = cohort
    truth = read_fasta(d / "truth_genomes.fasta")
    renamed = {k.split("|")[0] + "_x": v for k, v in truth.items()}
    by = _score(d, renamed, tmp_path, "renamed")
    assert not by["consensus_ids_match_truth"]["pass"]
    assert not by["no_reference_bases_at_unresolved_sites"]["pass"]
    assert by["no_reference_bases_at_unresolved_sites"]["value"] == "NOT_EVALUATED"
    assert not by["consensus_accuracy"]["pass"]


def test_a_false_indel_is_caught_by_the_length_check(cohort, tmp_path):
    d, _ = cohort
    truth = read_fasta(d / "truth_genomes.fasta")
    key = next(iter(truth))
    broken = dict(truth)
    broken[key] = truth[key][:500] + truth[key][501:]          # one base deleted
    by = _score(d, broken, tmp_path, "indel")
    assert not by["consensus_length_matches_truth"]["pass"] and by["consensus_length_matches_truth"]["value"] == 1.0
    assert _score(d, truth, tmp_path, "perfect2")["consensus_length_matches_truth"]["pass"]


def test_an_all_n_consensus_is_not_accurate(cohort, tmp_path):
    d, _ = cohort
    truth = read_fasta(d / "truth_genomes.fasta")
    by = _score(d, {k: "N" * len(v) for k, v in truth.items()}, tmp_path, "alln")
    assert not by["consensus_accuracy"]["pass"] and "all N" in by["consensus_accuracy"]["note"]


def test_a_control_that_was_not_assessed_is_not_a_pass(cohort, tmp_path):
    """Was: a missing NTC1 row or NO_MAPPING_DATA counted as 'not called a missed case'."""
    from genosuv.metadata import write_tsv
    d, _ = cohort
    results = tmp_path / "r"
    results.mkdir()
    write_tsv([{"sample_id": "S1", "call": "NO_LASV_EVIDENCE"}], results / "negatives_audit.tsv")
    by = {r["criterion"]: r for r in readbench.score_downstream(d, results)}
    assert not by["index_hopping_not_a_detection"]["pass"]
    write_tsv([{"sample_id": "NTC1", "call": "NO_MAPPING_DATA"}], results / "negatives_audit.tsv")
    assert not {r["criterion"]: r for r in readbench.score_downstream(d, results)}["index_hopping_not_a_detection"]["pass"]


def test_criteria_that_were_not_tested_are_marked_as_such(cohort, tmp_path):
    d, _ = cohort
    results = tmp_path / "r2"
    results.mkdir()
    by = {r["criterion"]: r for r in readbench.score_downstream(d, results)}
    for name in ("lineage_assignment", "host_depletion"):
        assert by[name]["evaluated"] is False and "NOT tested" in by[name]["note"]
    vo = by.get("no_spurious_variant_outcome_association")
    assert vo is None or vo["evaluated"] is False                  # file absent -> not tested
    truth = read_fasta(d / "truth_genomes.fasta")
    by = _score(d, truth, tmp_path, "perfect3")
    assert by["recovered_genomes"]["evaluated"] is False           # shallow cohort: no deep library


# ---------------------------------------------------------------- workflow <-> CLI consistency
def test_every_flag_the_workflow_passes_exists_in_the_cli(capsys):
    """Was: the stale-image selftest only checked a short hand-written table, so a flag the workflow
    passes but an older image lacks ('unrecognized arguments') still failed mid-run. This checks the
    CURRENT code against the real parser, so drift fails here instead."""
    import re
    from pathlib import Path
    from genosuv import workflowreq
    from genosuv.cli import main
    calls = workflowreq.extract(Path(__file__).resolve().parent.parent / "workflows")
    assert len(calls) >= 25, calls
    missing = {}
    for sub, flags in sorted(calls.items()):
        with pytest.raises(SystemExit):
            main([sub, "--help"])
        help_text = capsys.readouterr().out
        assert help_text, f"{sub}: not a genosuv subcommand"
        for fl in flags:
            if not re.search(r"(?<![\w-])" + re.escape(fl) + r"(?![\w-])", help_text):
                missing.setdefault(sub, []).append(fl)
    assert not missing, f"the workflow passes flags the CLI does not accept: {missing}"


def test_the_committed_requirements_file_matches_the_workflow():
    """The container selftest reads genosuv/data/workflow_requirements.json. If a flag is added to the
    workflow and the file is not regenerated, a half-stale image would pass the selftest."""
    from pathlib import Path
    from genosuv import workflowreq
    root = Path(__file__).resolve().parent.parent
    assert workflowreq.load() == workflowreq.extract(root / "workflows"),         "run: python tools/gen_workflow_requirements.py"


def test_the_selftest_checks_every_flag_the_workflow_passes():
    from pathlib import Path
    from genosuv import cli_extra, workflowreq
    listed = {c: set(f) for c, f in cli_extra.WORKFLOW_REQUIREMENTS}
    for sub, flags in workflowreq.extract(Path(__file__).resolve().parent.parent / "workflows").items():
        assert sub in listed and set(flags) <= listed[sub], (sub, set(flags) - listed.get(sub, set()))


def test_the_selftest_matches_whole_flags_not_substrings(tmp_path, capsys, monkeypatch):
    """Was: `o not in help_text`, so '--include-refs' was satisfied by '--include-refs-x'."""
    from genosuv import cli_extra
    monkeypatch.setattr(cli_extra, "WORKFLOW_REQUIREMENTS", [("cluster", ["--include-refs-x"])])
    rc = cli_extra.cmd_selftest(type("A", (), {"out": None})())
    out = capsys.readouterr().out
    assert "MISSING cluster: --include-refs-x" in out and rc not in (0, None)
