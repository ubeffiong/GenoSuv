"""BUSTED / aBSREL / RELAX / GARD parsers and the dashboard panel.

The JSON fixtures are HAND-WRITTEN to the field names documented in genosuv/selection.py. Those names are NOT verified against real HyPhy
output; these tests show the parsers do what the docstring says with those names, nothing more.
"""
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))

from genosuv import selection as S  # noqa: E402


def dump(p, obj):
    Path(p).write_text(json.dumps(obj), encoding="utf-8")
    return p


BUSTED = {"test results": {"LRT": 8.2, "p": 0.0021}}
ABSREL = {"branch attributes": {"0": {
    "Node1": {"Uncorrected P-value": 0.001, "Corrected P-value": 0.004, "LRT": 12.0, "Rate classes": 2},
    "Node2": {"Uncorrected P-value": 0.04, "Corrected P-value": 0.16, "LRT": 3.1, "Rate classes": 1},
    "S001|S": {"Uncorrected P-value": 0.5, "Corrected P-value": 1.0, "LRT": 0.1, "Rate classes": 1},
    "S002|S": {"Uncorrected P-value": 0.9, "Corrected P-value": 1.0, "LRT": 0.0, "Rate classes": 1}}},
    "test results": {"P-value threshold": 0.05, "tested": 4, "positive test results": 1}}
RELAX = {"test results": {"LRT": 5.0, "p-value": 0.02, "relaxation or intensification parameter": 0.4}}
GARD_NONE = {"trees": {"0": "(A,B,C);"}}
GARD_BP = {"trees": {"0": "(A,B,C);", "1": "(A,C,B);"}, "improvements": {"0": {"breakpoints": [210], "deltaAICc": 35.5}}}


def test_busted(tmp_path):
    r = S.parse_busted(dump(tmp_path / "b.json", BUSTED))
    assert r["p"] == 0.0021 and r["verdict"] == "episodic_diversifying_selection" and r["statistic"] == 8.2
    assert S.parse_busted(dump(tmp_path / "b2.json", {"test results": {"p-value": 0.4}}))["verdict"] == "not_significant"
    with pytest.raises(ValueError):
        S.parse_busted(dump(tmp_path / "b3.json", {"test results": {"something": 1}}))


def test_absrel_adds_a_bh_q_across_branches_and_keeps_hyphys_own_p(tmp_path):
    rows = S.parse_absrel(dump(tmp_path / "a.json", ABSREL))
    by = {r["name"]: r for r in rows}
    assert len(rows) == 4
    # BH over p = [0.001, 0.04, 0.5, 0.9] (m=4): q = [0.004, 0.08, 0.6667, 0.9]
    assert by["Node1"]["q_fdr"] == pytest.approx(0.004) and by["Node2"]["q_fdr"] == pytest.approx(0.08)
    assert by["S001|S"]["q_fdr"] == pytest.approx(2 / 3)
    assert by["Node1"]["p_hyphy_corrected"] == 0.004
    assert by["Node1"]["verdict"] == "episodic_diversifying_selection" and by["Node2"]["verdict"] == "not_significant"
    with pytest.raises(ValueError):
        S.parse_absrel(dump(tmp_path / "a2.json", {"branch attributes": {"0": {"N": {"foo": 1}}}}))
    with pytest.raises(ValueError):
        S.parse_absrel(dump(tmp_path / "a3.json", {}))


def test_relax_direction(tmp_path):
    assert S.parse_relax(dump(tmp_path / "r.json", RELAX))["verdict"] == "selection_relaxed"
    up = {"test results": {"p": 0.01, "relaxation or intensification parameter": 2.5}}
    assert S.parse_relax(dump(tmp_path / "r2.json", up))["verdict"] == "selection_intensified"
    ns = {"test results": {"p-value": 0.5, "relaxation or intensification parameter": 0.4}}
    assert S.parse_relax(dump(tmp_path / "r3.json", ns))["verdict"] == "not_significant"


def test_gard_counts_breakpoints_and_refuses_to_read_an_unknown_file_as_none(tmp_path):
    assert S.parse_gard(dump(tmp_path / "g0.json", GARD_NONE))["n_breakpoints"] == 0
    g = S.parse_gard(dump(tmp_path / "g1.json", GARD_BP))
    assert g["n_breakpoints"] == 1 and g["breakpoints"] == [210] and g["delta_aicc"] == 35.5
    assert S.parse_gard(dump(tmp_path / "g2.json", {"improvements": {"0": {}, "1": {}}}))["n_breakpoints"] == 2
    assert S.parse_gard(dump(tmp_path / "g3.json", {"nothing": 1}))["n_breakpoints"] is None


def table(tmp_path, **docs):
    for k, v in docs.items():
        dump(tmp_path / f"selection_{k}.json", v)
    return S.summarise_tests(tmp_path)


def test_nothing_found_is_not_run_not_clean(tmp_path):
    rows = S.summarise_tests(tmp_path)
    assert len(rows) == 1 and rows[0]["status"] == "not_run" and rows[0]["verdict"] == "no_result"


def test_without_gard_the_rows_say_recombination_was_not_checked(tmp_path):
    rows = table(tmp_path, busted=BUSTED)
    assert rows[0]["verdict"] == "episodic_diversifying_selection" and "not checked" in rows[0]["recombination_gate"]
    assert rows[0]["exploratory"] == "yes" and "short outbreaks inflate omega" in rows[0]["note"]


def test_gard_breakpoints_withhold_the_other_verdicts(tmp_path):
    rows = table(tmp_path, busted=BUSTED, absrel=ABSREL, relax=RELAX, gard=GARD_BP)
    by_test = {}
    for r in rows:
        by_test.setdefault(r["test"], []).append(r)
    assert by_test["GARD"][0]["verdict"] == "recombination_detected"
    for t in ("BUSTED", "aBSREL", "RELAX"):
        for r in by_test[t]:
            assert r["verdict"] == "withheld_recombination" and "GARD found 1 breakpoint" in r["recombination_gate"]
    assert by_test["BUSTED"][0]["verdict_before_gate"] == "episodic_diversifying_selection"     # kept for audit
    assert by_test["aBSREL"][0]["q_fdr"] != "" and by_test["BUSTED"][0]["q_fdr"] == ""         # q only where several branches are tested


def test_gard_without_breakpoints_keeps_verdicts_with_a_limit_note(tmp_path):
    rows = table(tmp_path, busted=BUSTED, gard=GARD_NONE)
    b = [r for r in rows if r["test"] == "BUSTED"][0]
    assert b["verdict"] == "episodic_diversifying_selection" and "not evidence" in b["recombination_gate"]


def test_unreadable_and_failed_outputs_are_reported_not_hidden(tmp_path):
    (tmp_path / "selection_busted.json").write_text("{not json", encoding="utf-8")
    (tmp_path / "selection_absrel.FAILED.log").write_text("boom", encoding="utf-8")
    rows = S.summarise_tests(tmp_path)
    st = {r["test"]: r["status"] for r in rows}
    assert st == {"BUSTED": "unparsed", "aBSREL": "failed"}
    assert all(r["verdict"] == "no_result" for r in rows)


def test_cli_writes_the_table(tmp_path):
    from genosuv.cli import main
    dump(tmp_path / "selection_busted.json", BUSTED)
    dump(tmp_path / "selection_gard.json", GARD_NONE)
    assert main(["hyphy-tests", "--outdir", str(tmp_path), "--out", str(tmp_path / "selection_tests.tsv")]) in (0, None)
    from genosuv import metadata
    rows = metadata.read_tsv(tmp_path / "selection_tests.tsv")
    assert {r["test"] for r in rows} == {"BUSTED", "GARD"} and list(rows[0]) == S.TEST_COLUMNS


# ---------------------------------------------------------------- dashboard panel
@pytest.fixture(scope="module")
def fx(tmp_path_factory):
    import dashrun
    return dashrun.make_results(tmp_path_factory.mktemp("selfx"))


def _panel(fx, with_tests):
    from genosuv import dashboard, metadata
    res = fx["results"]
    d = res / "21_gpc_selection"
    if with_tests:
        dump(d / "selection_busted.json", BUSTED)
        dump(d / "selection_absrel.json", ABSREL)
        dump(d / "selection_gard.json", GARD_BP)
        metadata.write_tsv(S.summarise_tests(d), d / "selection_tests.tsv")
    page = dashboard.build(res, generated="2026-01-01 00:00")
    return page["packs"][0]["panels"]["selection_tests"]


def test_panel_says_not_assessed_without_the_step(fx):
    p = _panel(fx, False)
    assert p["status"] == "not_assessed" and "needs the HyPhy tests step" in p["need"] and "run_hyphy_tests" in p["setting"]


def test_panel_shows_results_the_gate_and_the_exploratory_label(fx):
    p = _panel(fx, True)
    assert p["status"] == "ok"
    cols = p["table"]["columns"]
    verdicts = [r[cols.index("Verdict")] for r in p["table"]["rows"]]
    assert "recombination_detected" in verdicts and "withheld_recombination" in verdicts
    assert all(r[cols.index("Exploratory")] == "yes" for r in p["table"]["rows"])
    assert "breakpoints" in p["recombination_gate"] and "omega" in p["note"] and "Benjamini-Hochberg" in p["note"]
    assert sorted(p["exploratory"]) == ["BUSTED", "GARD", "aBSREL"]
    shown = " ".join(str(c) for r in p["table"]["rows"] for c in r)
    assert "S001" not in shown and "S002" not in shown            # tip branch names are sample IDs: anonymised
