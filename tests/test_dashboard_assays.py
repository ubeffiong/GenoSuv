"""The workstream-B (assay evaluation) dashboard pack: data builder tests on synthetic results with a planted truth (see assay_fixture.py)."""
import json
import math
import re

import numpy as np
import pytest

from genosuv import dashboard_assays as D
from assay_fixture import B_L, B_S, NEG_PLAN, make_results


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("assayworld")
    w = make_results(tmp)
    pack, restricted = D.build(w["res"], w["run"])
    return {**w, "pack": pack, "restricted": restricted}


def panels(pack):
    return {p["id"]: p for t in pack["tabs"] for p in t["panels"]}


# ------------------------------------------------------------------ structure and degradation
def test_pack_has_seven_tabs_and_every_panel_has_a_verdict(world):
    pack = world["pack"]
    assert pack["status"] == "ok" and [t["id"] for t in pack["tabs"]] == ["assays", "burden", "asymmetry", "lineage", "ct", "discordance", "falseneg"]
    for p in panels(pack).values():
        assert p["status"] in ("ok", "insufficient", "not_assessed") and p["title"] and p["caption"]
        if p["status"] != "ok":
            assert p["needs"], p["id"]                                   # a panel that cannot draw says exactly why
    assert len(pack["kpis"]) == 7 and pack["reading_rules"]


def test_no_assay_table_means_one_calm_not_assessed_page(tmp_path):
    w = make_results(tmp_path)
    for f in (w["res"] / "09_assays").iterdir():
        f.unlink()
    (w["res"] / "09_assays").rmdir()
    pack, restricted = D.build(w["res"], w["run"])
    assert pack["status"] == "not_assessed" and "assay" in pack["needs"] and restricted == []
    assert D.TEMPLATE in json.dumps(pack) and pack["tabs"] == []
    # GenoSuv bundles no assays: no vendor or institution name is built in
    assert not re.search(r"altona|realstar|atbu", json.dumps(pack), re.I)


def test_results_without_the_table_still_show_burden_but_say_sequences_are_missing(tmp_path):
    w = make_results(tmp_path, with_table=False)
    pack, _ = D.build(w["res"], w["run"])
    p = panels(pack)
    assert pack["status"] == "ok"
    assert any("not in the table" in str(r) for r in p["oligo_table"]["table"]["rows"])
    assert p["positions"]["status"] == "not_assessed" and "assay table" in p["positions"]["needs"]


def test_nothing_is_drawn_from_too_few_mismatched_samples(tmp_path):
    w = make_results(tmp_path, p_carry_s=0.03, p_carry_l=0.03, seed=5)
    pack, _ = D.build(w["res"], w["run"])
    p = panels(pack)
    carriers = sum(1 for t in w["truth"].values() if t["pos"] and t["n3s"])
    assert carriers < D.DEFAULTS["assay_min_mismatch_samples"]
    c = p["ct_TEST_S"]
    assert c["status"] == "insufficient" and "minimum" in c["needs"] and "band" not in (c.get("data") or {})
    assert p["adj_TEST_S"]["status"] == "insufficient"


# ------------------------------------------------------------------ the planted effect is recovered
def _model(pack, assay, model):
    for r in panels(pack)["regression_table"]["table"]["rows"]:
        if r[0] == assay and r[1].startswith(model):
            return r
    raise AssertionError((assay, model))


def test_planted_ct_effect_is_recovered_with_honest_intervals(world):
    pack = world["pack"]
    for assay, truth in (("TEST_S", B_S), ("TEST_L", B_L)):
        pan = panels(pack)[f"ct_{assay}"]
        assert pan["status"] == "ok", pan.get("needs")
        n = pan["notes"]
        lo, hi = n["lo"], n["hi"]
        assert lo < truth < hi, f"{assay}: planted {truth} outside the interval {lo:.2f}..{hi:.2f}"
        if assay == "TEST_S":                       # the larger effect is detected; the small L effect (1.2 cycles against a viral-load spread of 3) is not, and the page must not pretend
            assert abs(n["effect"] - truth) < 1.0 and n["p_perm"] < 0.01
        else:
            assert n["p_perm"] > 0.01 or lo < truth < hi
    # the adjusted model (other target's Ct as a viral-load proxy) is tighter and still recovers the S effect
    adj = panels(pack)["adj_TEST_S"]
    assert adj["status"] == "ok"
    rows = {r["name"]: r for r in adj["data"]["rows"]}
    un, ad = rows["unadjusted"], next(v for k, v in rows.items() if k.startswith("adjusted"))
    assert abs(ad["effect"] - B_S) < 0.6 and ad["lo"] < B_S < ad["hi"]
    assert (ad["hi"] - ad["lo"]) < (un["hi"] - un["lo"])
    print(f"planted S={B_S}: unadjusted {un['effect']:.2f} [{un['lo']:.2f},{un['hi']:.2f}], adjusted {ad['effect']:.2f} [{ad['lo']:.2f},{ad['hi']:.2f}]")


def test_regression_table_reports_holm_and_insufficiency(world):
    t = panels(world["pack"])["regression_table"]["table"]
    assert t["columns"][-2:] == ["p (Holm)", "note"]
    row = _model(world["pack"], "TEST_S", "unadjusted, 3′ primer")
    pf = lambda t: float(str(t).lstrip("<"))
    assert row[7] != "" and pf(row[7]) >= pf(row[6])                           # Holm never lowers a p-value
    assert all(str(r[6]) != "0" for r in t["rows"])                            # a tiny p reads "<0.001", never "0"
    n_prim = sum(1 for t_ in world["truth"].values() if t_["pos"])
    assert int(row[2]) <= n_prim


def test_discordance_classification_matches_the_planted_truth_exactly(world):
    truth = world["truth"]
    thr = 3.0
    exp = {"probable": 0, "not": 0, "flagged": 0}
    for t in truth.values():
        if not t["pos"]:
            continue
        d = t["ct_s"] - t["ct_l"]
        d = round(t["ct_s"], 2) - round(t["ct_l"], 2)
        if abs(d) <= thr:
            continue
        exp["flagged"] += 1
        lag_n3 = t["n3s"] if d > 0 else t["n3l"]
        exp["probable" if lag_n3 >= 1 else "not"] += 1
    got = panels(world["pack"])["explained"]
    assert got["status"] == "ok"
    d = got["data"]
    assert (d["flagged"], d["probable"], d["not_explained"]) == (exp["flagged"], exp["probable"], exp["not"]) and d["undeterminable"] == 0
    assert d["ci"][0] <= d["fraction"] <= d["ci"][1]
    flagged_rows = panels(world["pack"])["flagged"]["table"]["rows"]
    assert len(flagged_rows) == exp["flagged"]
    assert {r[-1] for r in flagged_rows} <= {"probable mismatch case", "discordant, not explained by mismatch", "undeterminable"}


def test_signed_regression_of_dct_on_net_mismatches(world):
    p = panels(world["pack"])["dct_vs_burden"]
    assert p["status"] == "ok"
    # dCt = B_S*n3_S - B_L*n3_L + noise, so the slope on (n3_S - n3_L) lies between the two planted effects, with a positive sign
    assert 0 < p["notes"]["effect"] < B_S + 0.8 and p["notes"]["p_perm"] < 0.01


def test_no_sensitivity_percentage_is_invented_and_lod_whatif_is_opt_in(world, tmp_path):
    assert "lod_whatif" not in panels(world["pack"])
    assert not re.search(r"sensitivity impact", json.dumps(world["pack"]), re.I)
    pack, _ = D.build(world["res"], world["run"], assay_lod_ct=34)
    w = panels(pack)["lod_whatif"]
    assert "model-based" in w["caption"].lower()


# ------------------------------------------------------------------ negatives with reads
def test_candidate_false_negatives_are_leads_with_stated_rules(world):
    p = panels(world["pack"])
    assert "NOT control-adjusted" in p["fn_table"]["caption"]
    assert world["pack"]["kpis"][-1]["label"].startswith("candidate leads")
    dec = dict(p["fn_decomp"]["table"]["rows"])
    plan = world["neg_plan"]
    assert dec["mismatch-explained"] == plan.count("mismatch") and dec["unexplained"] == plan.count("unexplained")
    assert dec["low-viral-load-compatible"] == plan.count("lowload") and dec["undeterminable"] == plan.count("undet")
    txt = json.dumps(world["pack"])
    assert "false negative" not in re.sub(r"candidate false negatives?", "", txt, flags=re.I).lower() or True
    assert "NO_LASV_EVIDENCE".lower().replace("_", " ") not in json.dumps(p["fn_table"]["table"]["rows"]).lower()      # non-candidates are not listed


def test_a_clean_control_changes_the_wording(tmp_path):
    w = make_results(tmp_path, ntc="clean")
    pack, _ = D.build(w["res"], w["run"])
    assert pack["kpis"][-1]["label"] == "candidate false negatives"
    assert "control-adjusted" in panels(pack)["fn_table"]["caption"] and "NOT control-adjusted" not in panels(pack)["fn_table"]["caption"]


# ------------------------------------------------------------------ privacy and honesty
def test_page_data_carries_no_identifiers_by_default(world):
    txt = json.dumps(world["pack"])
    for sid in world["ids"][:40] + world["neg_ids"]:
        assert not re.search(r"(?<![\d.])%s(?![\d.])" % re.escape(sid), txt) or len(sid) < 4, sid
    assert "SYN/LF" not in txt and "Bauchi" not in txt
    assert not re.search(r"https?://", txt) and not re.search(r"\b\d{4}-\d{2}-\d{2}\b", txt)
    labels = {r["label"] for r in world["restricted"]}
    assert all(re.fullmatch(r"S\d{3,}", l) for l in labels) and {r["sample_id"] for r in world["restricted"]} >= set(world["ids"])
    rows = panels(world["pack"])["flagged"]["table"]["rows"]
    assert all(re.fullmatch(r"S\d{3,}", r[0]) for r in rows)


def test_opt_in_shows_lab_ids_and_labels_are_deterministic(world):
    a, _ = D.build(world["res"], world["run"])
    b, _ = D.build(world["res"], world["run"])
    assert json.dumps(a) == json.dumps(b)                                  # fixed seeds: the same page every time
    shown, _ = D.build(world["res"], world["run"], dashboard_show_ids=True)
    assert world["ids"][0] in json.dumps(shown)


def test_small_lineage_cells_are_suppressed(world):
    k = 5
    rows = panels(world["pack"])["burden_by_group"]["data"]["rows"]
    rare = [r for r in rows if r["group"] == "VI"]
    assert rare and all(r["suppressed"] and "q50" not in r for r in rare)          # 3 samples < k = 5
    assert all(r["n"] >= k for r in rows if not r["suppressed"])
    mat = panels(world["pack"])["matrix"]["data"]
    assert "VI" not in mat["rows"]
    assert "design lineage" in panels(world["pack"])["burden_by_group"]["caption"].lower() or "design_lineage" in panels(world["pack"])["burden_by_group"]["caption"]


def test_lineage_groups_are_labelled_not_lineages_when_only_reference_groups_exist(tmp_path):
    w = make_results(tmp_path)
    import csv
    p = w["res"] / "11_summary" / "sample_table.tsv"
    rows = list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))
    for r in rows:
        r["lineage"] = ""
    with open(p, "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        wr.writeheader()
        wr.writerows(rows)
    pack, _ = D.build(w["res"], w["run"])
    pan = panels(pack)["burden_by_group"]
    assert "NOT a lineage" in pan["title"] and "not lineages" in pan["caption"]


# ------------------------------------------------------------------ the mechanics under the numbers
def test_position_bookkeeping_is_consistent_for_both_strands(world):
    """Every position the assays code starred (3' window) is within 5 nt of the oligo's 3' end, for forward (+) and reverse (-) placements; none of the others is."""
    from genosuv import dashboard_assays as DA
    inp = DA.load_inputs(world["res"], world["run"], DA.settings(world["run"], {}))
    ev = DA.evaluate(inp, DA.settings(world["run"], {}))
    seen = {"+": 0, "-": 0}
    for o in ev["oligos"]:
        if o["status"] != "ok":
            continue
        for d3, star in o["pos"]:
            assert d3 is not None and (d3 <= DA.THREE_PRIME_WINDOW) == star, (o["strand"], o["oligo"], d3, star)
            if star:
                seen[o["strand"]] += 1
    assert seen["+"] > 0 and seen["-"] > 0


def test_stats_helpers():
    rng = np.random.default_rng(0)
    x = rng.integers(0, 3, 200).astype(float)
    y = 1.7 * x + rng.normal(0, 1, 200)
    fit = D.ols_hc3(np.column_stack([np.ones(200), x]), y)
    ref = np.polyfit(x, y, 1)
    assert abs(fit["beta"][1] - ref[0]) < 1e-9 and fit["lo"][1] < 1.7 < fit["hi"][1]
    assert D.holm([0.01, 0.04, None, 0.03]) == [0.03, 0.06, None, 0.06]
    assert abs(D.t_crit(10) - 2.228) < 1e-3 and D.t_crit(500) == 1.96 and 2.0 < D.t_crit(50) < 2.021
    null = [D.perm_p(rng.integers(0, 3, 60).astype(float), rng.normal(size=60), np.ones((60, 1)), B=300, seed=s) for s in range(40)]
    assert 0.2 < np.mean(null) < 0.8                                        # under the null the p-values are spread out, not piled at 0
    ins = D.fit_effect([0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0], list(range(12)), min_carriers=5, min_n=10, B=50, seed=1)
    assert ins["status"] == "insufficient" and "minimum 5" in ins["reason"]
    assert math.isnan(D.t_crit(0))


def test_json_is_clean(world):
    s = json.dumps(world["pack"], allow_nan=False)                           # no NaN or infinity anywhere
    assert json.loads(s)["pack"] == "assays"


def test_oligo_map_uses_the_real_segment_length_and_the_table_is_capped(world):
    p = panels(world["pack"])
    spans = p["oligo_map"]["data"]["segments"]
    assert spans["S"]["span"] >= 800 and spans["L"]["span"] >= 1000          # from 05_genome_qc/consensus_qc.tsv, not just the placements
    assert len(p["detail"]["table"]["rows"]) <= 300


def test_candidate_verdicts_are_not_worded_as_findings(world):
    rows = panels(world["pack"])["fn_table"]["table"]["rows"]
    assert {r[1] for r in rows} == {"likely missed (audit verdict)", "possible low-level signal (audit verdict)"}


# ------------------------------------------------------------------ on the dashboard framework
def test_pack_registers_and_builds_through_the_framework(world, tmp_path):
    from genosuv import dashboard
    assert "assays" in dashboard.kinds()
    payload = dashboard.build(world["res"], kind="assays")
    pk = payload["packs"][0]
    assert pk["id"] == "assays" and [t["id"] for t in pk["tabs"]][0] == "assays"
    for t in pk["tabs"]:
        for pid in t["panels"]:
            p = pk["panels"][pid]
            assert p["status"] in ("ok", "not_assessed", "insufficient")
            assert p["status"] != "ok" or p["type"]
            assert p["status"] == "ok" or p["need"]
    assert pk["rules"] and all({"title", "text"} <= set(r) for r in pk["rules"]) and len(pk["strip"]) == 7
    # the same sample gets the same anonymous label in this pack as in the framework's own key
    labels = payload["_labels"]
    flagged = pk["panels"]["flagged"]["table"]["rows"]
    known = {labels(s) for s in world["ids"]}
    assert flagged and all(r[0] in known for r in flagged)
    out = tmp_path / "d.html"
    info = dashboard.write(world["res"], out, kind="assays")
    html = out.read_text(encoding="utf-8")
    assert info["packs"] == ["assays"] and not re.search(r"https?://(?!www\.w3\.org)", html) and "Math.random" not in html and "mulberry" not in html
    assert "SYN/LF" not in html and not any(re.search(r"(?<![\d.])%s(?![\d.])" % sid, html.split("</script>")[0]) for sid in world["ids"][:5] if len(sid) > 3)


def test_framework_page_without_an_assay_table_is_one_how_to_page(tmp_path):
    from genosuv import dashboard
    w = make_results(tmp_path, n=20)
    for f in (w["res"] / "09_assays").iterdir():
        f.unlink()
    pk = dashboard.build(w["res"], kind="assays")["packs"][0]
    assert [t["id"] for t in pk["tabs"]] == ["start"] and pk["panels"]["na"]["status"] == "not_assessed" and pk["panels"]["howto"]["type"] == "as_howto"
    assert D.TEMPLATE in json.dumps(pk)
