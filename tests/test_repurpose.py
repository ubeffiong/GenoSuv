"""Compound prioritisation: planted structure-activity signal, no network, no RDKit needed."""
import numpy as np

from genosuv import repurpose as rp


def _tsv(tmp_path, rows):
    p = tmp_path / "act.tsv"
    p.write_text("compound_id\tactivity_value\tunit\trelation\tsource\tfingerprint\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n", encoding="utf-8")
    return p


def _fp(rng, scaffold, n=14):
    base = set(range(scaffold * 40, scaffold * 40 + 25))
    drop = set(rng.choice(sorted(base), size=5, replace=False))
    extra = set(rng.integers(5000, 5100, size=3))
    return ",".join(map(str, sorted((base - drop) | extra)))


def _planted(tmp_path, n_scaffolds=12, per=8, seed=1):
    """Scaffolds 0-5 are active chemotypes (values 50 nM), 6-11 inactive (50 uM): activity follows structure."""
    rng = np.random.default_rng(seed)
    rows = []
    for s in range(n_scaffolds):
        for j in range(per):
            active = s < n_scaffolds // 2
            rows.append((f"C{s}_{j}", 50 if active else 50, "nM" if active else "uM", "=", "src", _fp(rng, s)))
    return _tsv(tmp_path, rows)


def test_reader_labels_and_reports_bad_rows(tmp_path):
    p = _tsv(tmp_path, [("a", 10, "nM", "=", "s", "1,2"), ("b", 5, "uM", "=", "s", "1,2"), ("c", 5000, "nM", "<", "s", "1,2"),
                        ("d", 5, "nM", ">", "s", "1,2"), ("e", "x", "nM", "=", "s", "1"), ("f", 1, "kg", "=", "s", "1"), ("g", 1, "nM", "=", "", "1")])
    rows, problems = rp.read_activities(p)
    lab = {r["compound_id"]: r["label"] for r in rows}
    assert lab == {"a": 1, "b": 0, "c": None, "d": None}                     # ambiguous values are kept but unlabelled
    assert {x["code"] for x in problems} == {"bad_value", "bad_unit", "missing_id_or_source"}


def test_refuses_without_enough_negatives(tmp_path):
    rows, _ = rp.read_activities(_tsv(tmp_path, [(f"a{i}", 10, "nM", "=", "s", "1,2,3") for i in range(60)]))
    rep = rp.evaluate(rows)
    assert rep["status"] == "insufficient" and rep["inactives"] == 0
    out = rp.rank(rows, [{"compound_id": "x", "fp": frozenset({1})}])
    assert out["ranking"] == [] and out["withheld"]


def test_planted_signal_is_recovered_on_held_out_clusters(tmp_path):
    rows, problems = rp.read_activities(_planted(tmp_path))
    assert not problems
    rep = rp.evaluate(rows)
    # activity follows scaffold and every scaffold is a cluster, so held-out clusters carry no signal: the model must NOT look good
    assert rep["status"] == "ok" and rep["leaked_test_items"] == 0
    assert not rep["useful"]


def test_signal_that_generalises_across_clusters_is_ranked(tmp_path):
    rng = np.random.default_rng(2)
    rows = []
    for i in range(80):                                      # a shared 'active motif' (bits 0-9) in many unrelated compounds
        active = i % 2 == 0
        bits = set(rng.integers(100, 400, size=20)) | (set(range(10)) if active else set(range(10, 20)))
        rows.append((f"C{i}", 20 if active else 40, "nM" if active else "uM", "=", "s", ",".join(map(str, sorted(bits)))))
    train, _ = rp.read_activities(_tsv(tmp_path, rows))
    cand = [{"compound_id": "hit", "fp": frozenset(set(range(10)) | {150, 151, 152})},
            {"compound_id": "miss", "fp": frozenset(set(range(10, 20)) | {160, 161})},
            {"compound_id": "blank", "fp": None}]
    out = rp.rank(train, cand, top=5)
    assert out["evaluation"]["useful"] and [r["compound_id"] for r in out["ranking"]][0] == "hit"
    assert out["skipped_no_fingerprint"] == 1 and "not evidence" in out["note"]
    top = out["ranking"][0]
    assert top["max_similarity"] < 0.4 and top["in_domain"] is False        # only a shared motif, no close neighbour: flagged, not trusted
    assert top["neighbour_sources"] == ["s"]


def test_auc_ties_and_degenerate():
    assert rp.auc([0.5, 0.5, 0.5, 0.5], [1, 1, 0, 0]) == 0.5
    assert rp.auc([0.9, 0.8, 0.1, 0.2], [1, 1, 0, 0]) == 1.0
    assert rp.auc([1, 2], [1, 1]) != rp.auc([1, 2], [1, 1])                  # NaN when a class is missing
