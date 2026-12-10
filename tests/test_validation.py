"""Real-read validation tiers are computed by fixed criteria, and every profile carries one."""
import json
import pytest
from genosuv import pathogens, validation as V, setupcheck


def _ids():
    return pathogens.ids()


def test_every_profile_has_a_tier_and_unrecorded_means_profile_only():
    for pid in _ids():
        st = pathogens.load(pid).validation
        assert st["tier"] in V.TIERS
        if pid not in V.records():
            assert st["tier"] == "profile_only" and st["missing"]


def test_records_name_known_pathogens_and_a_source():
    for pid, rec in V.records().items():
        assert pid in _ids(), pid
        assert rec["completeness"] in V.COMPLETENESS and rec.get("source"), pid


def test_nothing_is_validated_without_all_three_criteria():
    full = {"completeness": "pass", "lineage": {"n": 8, "agree": 8}, "negative_control": {"clean": True}, "source": "t"}
    assert V.evaluate(full)["tier"] == "validated"
    for drop in ("lineage", "negative_control"):
        r = {k: v for k, v in full.items() if k != drop}
        out = V.evaluate(r)
        assert out["tier"] == "reads_pass" and out["missing"], drop
    assert V.evaluate({**full, "lineage": {"n": 4, "agree": 4}})["tier"] == "reads_pass"           # too few labelled samples
    assert V.evaluate({**full, "lineage": {"n": 10, "agree": 8}})["tier"] == "reads_pass"          # 80% < 90%
    assert V.evaluate({**full, "negative_control": {"clean": False}})["tier"] == "reads_pass"
    assert V.evaluate({k: v for k, v in full.items() if k != "lineage"}, has_lineage_scheme=False)["tier"] == "validated"


def test_incomplete_and_absent_results_never_count():
    assert V.evaluate({"completeness": "partial", "source": "t"})["tier"] == "partial"
    assert V.evaluate({"completeness": "targeted", "source": "t"})["tier"] == "partial"
    for c in ("insufficient_organism", "no_run", "failed"):
        assert V.evaluate({"completeness": c, "source": "t"})["tier"] == "not_assessable"
    with pytest.raises(ValueError):
        V.evaluate({"completeness": "great"})


def test_addendum_31_results_are_carried_over_as_recorded():
    t = {p: pathogens.load(p).validation["tier"] for p in ("lassa", "dengue", "nipah", "mpox", "hbv", "marburg", "sars-cov-2")}
    assert t == {"lassa": "reads_pass", "dengue": "reads_pass", "nipah": "partial", "mpox": "partial",
                 "hbv": "not_assessable", "marburg": "not_assessable", "sars-cov-2": "reads_pass"}


def test_record_from_run_and_merge(tmp_path):
    rows = [{"run": "SRR1", "qc": ["S:PASS:0.97", "L:PASS:0.95"]}, {"run": "SRR2", "qc": ["S:PARTIAL:0.5"]}]
    rec = V.record_from_run("x", rows, "unit test", lineage_pairs=[("a", "a"), ("b", "c")], negative_control={"clean": True})
    assert rec["completeness"] == "pass" and (rec["lineage"]["n"], rec["lineage"]["agree"]) == (2, 1) and rec["negative_control"]["clean"]
    assert V.record_from_run("x", rows[1:], "t")["completeness"] == "partial"
    f = tmp_path / "r.json"
    f.write_text(json.dumps({"_about": "x"}), encoding="utf-8")
    V.merge_record("zzz", rec, f)
    got = json.loads(f.read_text(encoding="utf-8"))
    assert got["_about"] == "x" and got["zzz"]["completeness"] == "pass"
    V.records.cache_clear()


def test_the_page_and_the_setup_check_use_the_computed_tier():
    pub = pathogens.describe()["pathogens"]
    assert all("validation" in p and p["validation"]["label"] for p in pub)
    html = open(V.DATA.parent / "wizard.html", encoding="utf-8").read()
    assert "p.validation" in html and "only profile run on real data" not in html
    assert "only profile run on real data" not in open(V.DATA.parent.parent / "pipeline_steps.py", encoding="utf-8").read()


# ---------------------------------------------------------------- lineage pairs and negative control from a run's own rows
def _row(run, qc, screen=(), nc=None, curated=None):
    r = {"run": run, "qc": qc, "screen": list(screen), "nextclade": nc}
    if curated:
        r["curated"] = curated
    return r


def test_lineage_pairs_only_count_samples_with_both_labels_and_report_the_rest():
    rows = [_row("A", ["S:PASS:0.99"], ["IV"], ("iv", "good")), _row("B", ["S:PASS:0.99"], ["II"], ("III", "good")),
            _row("C", ["S:PASS:0.99"], [], ("IV", "good")),                     # no label of ours
            _row("D", ["S:PASS:0.99"], ["IV"], None),                           # no external label
            _row("E", ["S:PASS:0.99", "L:PASS:0.99"], ["IV", "II"], ("IV", "good")),   # two labels: ambiguous
            _row("F", ["S:PASS:0.99"], ["x"], ("x", "good"), curated="VII"),     # curated wins
            {"error": "pipeline did not finish"}]
    out = V.lineage_pairs(rows, True)
    assert out["pairs"] == [("iv", "iv"), ("ii", "iii"), ("vii", "x")]
    assert out["unpaired"] == 3 and "3 without both labels" in out["note"]


def test_no_lineage_scheme_means_no_pairs_and_says_so():
    out = V.lineage_pairs([_row("A", [], ["IV"], ("IV", "good"))], False)
    assert out["pairs"] == [] and "no lineage scheme" in out["note"]


def test_pairs_flow_into_the_record_and_the_tier():
    rows = [_row(f"S{i}", ["S:PASS:0.99"], ["IV"], ("IV", "good")) for i in range(5)]
    pairs = V.lineage_pairs(rows, True)["pairs"]
    rec = V.record_from_run("x", rows, "t", negative_control={"clean": True, "run": "NTC"}, lineage_pairs=pairs, note="n")
    assert (rec["lineage"]["n"], rec["lineage"]["agree"]) == (5, 5) and rec["negative_control"] == {"clean": True, "run": "NTC"} and rec["note"] == "n"
    assert V.evaluate(rec)["tier"] == "validated"
    rec2 = V.record_from_run("x", rows, "t", negative_control={"clean": True}, lineage_pairs=pairs[:4])
    assert V.evaluate(rec2)["tier"] == "reads_pass"            # four samples are too few to count


def test_negative_control_is_clean_only_below_the_partial_fraction():
    clean = V.negative_control_result([_row("NTC", ["S:FAIL:0.02"])], 0.5, "NTC")
    assert clean == {"clean": True, "run": "NTC"}
    dirty = V.negative_control_result([_row("NTC", ["S:PARTIAL:0.55"])], 0.5, "NTC")
    assert dirty["clean"] is False and "NTC" in dirty["reason"]
    assert V.negative_control_result([_row("NTC", ["S:PARTIAL:0.5"])], 0.5)["clean"] is False       # at the fraction counts
    assert V.negative_control_result([_row("NTC", [])], 0.5)["clean"] is True                        # no genome at all


def test_a_control_with_no_result_is_not_clean():
    assert V.negative_control_result([], 0.5)["clean"] is False
    assert V.negative_control_result([{"error": "the pipeline did not finish"}], 0.5)["clean"] is False


def test_a_dirty_control_blocks_validated():
    rows = [_row(f"S{i}", ["S:PASS:0.99"], ["IV"], ("IV", "good")) for i in range(5)]
    nc = V.negative_control_result([_row("NTC", ["S:PASS:0.95"])], 0.5, "NTC")
    rec = V.record_from_run("x", rows, "t", negative_control=nc, lineage_pairs=V.lineage_pairs(rows, True)["pairs"])
    assert V.evaluate(rec)["tier"] == "reads_pass"


def test_tool_label_beats_the_group_label_and_the_source_is_reported():
    base = {"run": "A", "qc": ["G:PASS:0.99"], "screen": ["SARS-CoV-2"], "nextclade": ("26F", "good")}
    # no tool ran: the group label is used and named as such; it cannot agree with a lineage call
    out = V.lineage_pairs([dict(base)], True)
    assert out["pairs"] == [("sars-cov-2", "26f")] and out["label_sources"] == {"screen_group_label": 1}
    # Pangolin ran: its lineage is used, compared with Nextclade's Pango column (not its clade)
    r = dict(base, tool="pangolin", tool_label="PJ.2.1", nextclade_pango="PJ.2.1")
    out = V.lineage_pairs([r], True)
    assert out["pairs"] == [("pj.2.1", "pj.2.1")] and out["label_sources"] == {"pangolin": 1} and "label source" in out["note"]
    # Pangolin label but no Nextclade Pango column: unpaired, never compared with a clade
    assert V.lineage_pairs([dict(base, tool="pangolin", tool_label="PJ.2.1")], True)["pairs"] == []
    # curated still wins over a tool
    assert V.lineage_pairs([dict(r, curated="BA.2")], True)["label_sources"] == {"curated": 1}
    # CLASV: compared with the Nextclade clade
    out = V.lineage_pairs([dict(base, tool="clasv", tool_label="IV", nextclade=("IV", "good"))], True)
    assert out["pairs"] == [("iv", "iv")] and out["label_sources"] == {"clasv": 1}


def test_exact_is_gated_and_parent_child_is_only_reported():
    assert V.parent_child("pj.2", "pj.2.1") and V.parent_child("pj.2.1", "pj.2") and not V.parent_child("pj.2", "pj.20")
    rows = [{"run": f"S{i}", "qc": ["G:PASS:0.99"], "tool": "pangolin", "tool_label": lab, "nextclade_pango": ext}
            for i, (lab, ext) in enumerate([("PJ.2", "PJ.2.1"), ("A", "A"), ("B", "B"), ("C", "C"), ("D", "D"), ("E", "E"), ("F", "F")])]
    lp = V.lineage_pairs(rows, True)
    assert lp["agree_exact"] == 6 and lp["agree_parent_child"] == 7
    rec = V.record_from_run("x", rows, "t", negative_control={"clean": True}, lineage_pairs=lp["pairs"], lineage_info=lp)
    assert rec["lineage"]["agree"] == 6 and rec["lineage"]["agree_parent_child"] == 7 and rec["lineage"]["label_source"] == {"pangolin": 7}
    assert V.evaluate(rec)["tier"] == "reads_pass"            # 6/7 = 86% exact is below 90%; parent/child (100%) must not rescue it


def test_external_negative_control_is_recorded_as_external():
    nc = V.negative_control_result([_row("NTC", ["G:FAIL:0.0"])], 0.5, "NTC", external=True, origin="another project")
    assert nc["clean"] and nc["external"] is True and nc["origin"] == "another project"
    rec = V.record_from_run("x", [_row("A", ["G:PASS:0.99"])], "t", negative_control=nc)
    assert rec["negative_control"]["external"] is True


def test_an_external_negative_control_cannot_make_a_record_validated():
    rec = {"completeness": "pass", "source": "s", "lineage": {"n": 7, "agree": 7},
           "negative_control": {"clean": True, "external": True, "origin": "another project"}}
    out = V.evaluate(rec)
    assert out["tier"] == "reads_pass" and any("same run" in m for m in out["missing"])
    rec["negative_control"] = {"clean": True}
    assert V.evaluate(rec)["tier"] == "validated"      # the same evidence with a same-run control does reach the tier
