"""Validation harness and curation core: planted truth, no model fitting, no network."""
import numpy as np

from genosuv import curation, mlvalidate as mv


def test_temporal_split_leaves_undated_out():
    tr, te = mv.temporal_split([1, 2, None, 5, float("nan"), 7], 5)
    assert tr == [0, 1] and te == [3, 5]


def test_group_split_holds_out_whole_groups():
    tr, te = mv.group_split(["a", "b", "a", "c"], {"a"})
    assert te == [0, 2] and tr == [1, 3]


def test_clusters_and_folds_never_split_a_cluster():
    d = np.full((6, 6), 50.0)
    for i, j in ((0, 1), (2, 3), (4, 5)):
        d[i, j] = d[j, i] = 0
    np.fill_diagonal(d, 0)
    cl = mv.clusters_from_distance(d, 1)
    assert cl[0] == cl[1] and cl[2] == cl[3] and cl[4] == cl[5] and len(set(cl)) == 3
    for tr, te in mv.leakage_free_folds(cl, k=3):
        assert not ({cl[i] for i in tr} & {cl[i] for i in te})


def test_nan_distance_is_unknown_not_close():
    d = np.array([[0, np.nan], [np.nan, 0]])
    assert mv.clusters_from_distance(d, 100) == [0, 1]


def test_leakage_report_counts_twins():
    d = np.array([[0, 1, 90, 90], [1, 0, 90, 90], [90, 90, 0, 90], [90, 90, 90, 0]], float)
    r = mv.leakage_report(d, train=[0, 2], test=[1, 3], threshold=2)
    assert r["twins"] == 1 and r["share"] == 0.5


def test_brier_and_calibration_on_known_values():
    assert mv.brier([1, 0], [1, 0]) == 0
    assert mv.brier([0.5, 0.5], [1, 0]) == 0.25
    c = mv.calibration([0.1] * 10 + [0.9] * 10, [0] * 9 + [1] + [1] * 9 + [0])
    assert abs(c["ece"]) < 1e-9 and len(c["bins"]) == 2


def test_overconfident_model_has_high_ece():
    assert mv.calibration([0.95] * 20, [1] * 10 + [0] * 10)["ece"] > 0.4


def test_baseline_comparison_and_events_rule():
    y = np.array([1, 0] * 20)
    good = mv.compare_to_baseline(np.where(y == 1, 0.9, 0.1), y)
    bad = mv.compare_to_baseline(np.full(len(y), 0.9), y)
    assert good["beats_baseline"] and not bad["beats_baseline"]
    assert not mv.min_events_ok([1] * 5 + [0] * 50, predictors=2)["ok"]
    assert mv.min_events_ok([1] * 30 + [0] * 50, predictors=2)["ok"]


def test_bootstrap_is_deterministic():
    a = mv.bootstrap_ci(lambda x: float(np.mean(x)), np.arange(30.0))
    assert a == mv.bootstrap_ci(lambda x: float(np.mean(x)), np.arange(30.0))


OLD = [{"marker_id": "M1", "effect": "reduced", "source": "s1", "licence": "CC-BY"},
       {"marker_id": "M2", "effect": "reduced", "source": "s1", "licence": "CC-BY"}]
NEW = [{"marker_id": "M1", "effect": "increased", "source": "s2", "licence": "CC-BY"},
       {"marker_id": "M3", "effect": "reduced", "source": "s3", "licence": "Proprietary"}]


def test_release_diff_added_removed_changed():
    d = curation.diff(OLD, NEW, ("marker_id",))
    assert d["added"] == [["m3"]] and d["removed"] == [["m2"]] and d["changed"][0]["fields"]["effect"] == ["reduced", "increased"]


def test_conflicts_keep_both_sources():
    c = curation.conflicts(OLD + NEW, ("marker_id",), "effect")
    assert c == [{"key": ["m1"], "values": ["increased", "reduced"], "sources": ["s1", "s2"]}]


def test_licence_and_gate_block_missing_source():
    rows = NEW + [{"marker_id": "M4", "effect": "x", "source": "", "licence": ""}]
    g = curation.review_gate(rows, old=OLD, value_field="effect")
    assert not g["approvable"] and any("no source" in b for b in g["blockers"]) and any("Proprietary" in n for n in g["notes"])
    assert curation.review_gate(OLD, old=OLD)["approvable"]


def test_provenance_hash_ignores_row_order():
    assert curation.provenance(OLD, "x", fetched="2026-01-01")["sha256"] == curation.provenance(OLD[::-1], "x", fetched="2026-01-01")["sha256"]
    assert curation.provenance(OLD, "x")["sha256"] != curation.provenance(NEW, "x")["sha256"]


def test_catalogue_review_command(tmp_path, capsys):
    import pytest
    from genosuv import cli
    old, new = tmp_path / "old.tsv", tmp_path / "new.tsv"
    old.write_text("marker_id\teffect\tsource\tlicence\nM1\treduced\ts1\tCC-BY\n", encoding="utf-8")
    new.write_text("marker_id\teffect\tsource\tlicence\nM1\treduced\ts1\tCC-BY\nM2\tx\t\tCC-BY\n", encoding="utf-8")
    rc = cli.main(["catalogue-review", str(new), "--old", str(old), "--value", "effect"])
    out = capsys.readouterr().out
    assert rc == 2 and "no source" in out and '"approvable": false' in out
    new.write_text("marker_id\teffect\tsource\tlicence\nM1\treduced\ts1\tCC-BY\n", encoding="utf-8")
    assert cli.main(["catalogue-review", str(new), "--old", str(old)]) == 0
