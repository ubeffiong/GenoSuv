"""The 'outcomes' dashboard pack: recovery of planted effects, refusal on thin data, privacy, and degradation."""
import json
import math
import random

import pytest

from genosuv import dashboard, firthfast, modeling
from genosuv.dashboard import common as C
from genosuv.dashboard import outcomes as O
import outrun as F


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    fx = F.make_outcomes_run(tmp_path_factory.mktemp("out"))
    R = C.Results(fx["results"], fx["run"])
    S = O._S(R)
    return fx, R, S, O.build(R)


def test_every_panel_is_built_and_json_safe(run):
    _, _, _, pack = run
    ids = [p for t in pack["tabs"] for p in t["panels"]]
    # The count is pinned so a panel cannot be dropped silently; raise it deliberately when one is added.
    assert len(ids) == len(set(ids)) == 25 and set(ids) == set(pack["panels"])
    json.dumps(pack, allow_nan=False)
    for p in pack["panels"].values():
        assert p["status"] in ("ok", "not_assessed", "insufficient")
        if p["status"] == "ok":
            assert p["table"]["columns"], p["id"]
    assert pack["panels"]["o_var_focus"]["status"] == "not_assessed"        # nothing is "pre-specified" unless the user names it


def test_cohort_is_positives_with_known_outcome(run):
    fx, _, S, pack = run
    pos = [r for r in fx["rows"] if r["result"] == "POSITIVE"]
    assert len(S.pos) == len(pos) and len(S.known) == sum(1 for r in pos if r["outcome"] in ("Dead", "Alive"))
    flow = {r["label"]: r["value"] for r in pack["panels"]["o_flow"]["rows"]}
    assert flow["PCR-positive"] == len(pos) and flow["Outcome known (died or survived)"] == len(S.known)


def test_planted_ct_effect_is_recovered(run):
    _, _, S, _ = run
    m = O.ct_models(S, "ct_l")
    planted = math.exp(F.CT_BETA)
    for key in ("un", "adj"):
        c = m[key]["coef"]["ct_per_cycle"]
        assert c["lo"] <= planted <= c["hi"], (key, c, planted)
        assert abs(c["or"] - planted) < 0.12


def test_planted_variant_is_recovered_and_the_null_variant_is_not(run):
    _, _, S, _ = run
    V = {r["variant"]: r for r in O.variant_table(S)["rows"]}
    a = V["A76T"]["un"]["coef"]["variant"]
    assert a["lo"] <= 3.0 <= a["hi"] and a["lo"] > 1                              # planted OR 3.0
    assert V["A76T"]["holm"] < 0.01
    n = V["V300I"]["un"]["coef"]["variant"]
    assert n["lo"] < 1 < n["hi"] and V["V300I"]["holm"] > 0.3                      # no planted effect: no signal after correction
    assert V["A76T"]["un"]["epv"] >= 5


def test_fast_firth_equals_the_reference_implementation():
    rng = random.Random(3)
    X = [[rng.gauss(0, 1), 1.0 if rng.random() < .3 else 0.0] for _ in range(40)]
    y = [1.0 if rng.random() < 1 / (1 + math.exp(-(-.5 + .8 * x[0] + 1.1 * x[1]))) else 0.0 for x in X]
    a = firthfast.firth(X, y, ["a", "b"], profile_ci=True)
    b = modeling.firth(X, y, ["a", "b"], profile_ci=True)
    for t in ("a", "b"):
        for k in ("odds_ratio", "ci_low_or", "ci_high_or", "lr_p", "p"):
            assert a[t][k] == pytest.approx(b[t][k], rel=1e-4, abs=1e-6)


def test_models_are_refused_with_too_few_events(tmp_path):
    fx = F.make_outcomes_run(tmp_path, n_pos=30, unknown_share=0.0)
    R = C.Results(fx["results"], fx["run"], k=5)
    pack = O.build(R, outcome_min_events=25)
    assert pack["panels"]["o_ct_or"]["status"] == "insufficient"
    assert pack["panels"]["o_adj_forest"]["status"] == "insufficient"
    assert pack["panels"]["o_var_tab"]["status"] == "insufficient"


def test_epv_is_reported_and_low_epv_is_flagged():
    rng = random.Random(1)
    X = [[rng.gauss(0, 1) for _ in range(5)] for _ in range(40)]
    y = [1.0] * 8 + [0.0] * 32
    f = O.firth_fit(X, y, list("abcde"))
    assert f["events"] == 8 and f["epv"] == pytest.approx(1.6) and f["status"] == "overfitted"


def test_holm_and_power_helpers():
    assert O.holm([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])
    big = O.power_or_binary(400, 0.3, 0.3)
    small = O.power_or_binary(60, 0.3, 0.3)
    assert 1 < big < small
    assert O.power_or_per_sd(400, 0.3) < O.power_or_per_sd(60, 0.3)


def test_focus_variant_only_when_named(tmp_path):
    fx = F.make_outcomes_run(tmp_path)
    R = C.Results(fx["results"], fx["run"])
    p = O.build(R, dashboard_focus_variant="A76T")["panels"]["o_var_focus"]
    assert p["status"] == "ok" and any("A76T" in str(i[1]) for i in p["items"])


def test_sensitivity_bounds_bracket_the_complete_case_share(run):
    _, _, S, pack = run
    rows = {r["label"]: r["share"] for r in pack["panels"]["o_sens"]["groups"][0]["rows"]}
    cc, lo, hi = rows["Complete cases (outcome known)"], rows["Unknown treated as survived (lower bound)"], rows["Unknown treated as died (upper bound)"]
    assert lo <= cc <= hi
    assert cc == pytest.approx(100 * S.dead / len(S.known), abs=0.1)


def test_privacy_no_lab_ids_no_individual_rows_and_small_cells_masked(run):
    fx, R, _, pack = run
    txt = json.dumps(pack)
    assert "LAB/SECRET" not in txt and not any(r["sample_id"] in txt for r in fx["rows"])
    # Ct is shown as quartiles by outcome group only
    assert pack["panels"]["o_ct_dist"]["type"] == "oquant"
    # a k above every group size pools everything and shows no group counts
    big = O.build(C.Results(fx["results"], fx["run"], k=500))
    st = big["panels"]["o_state"]
    assert st["status"] == "ok" and all(r["group"].startswith("Other") or r["total"] >= 500 for r in st["rows"])


def test_small_variant_cells_are_masked(tmp_path):
    fx = F.make_outcomes_run(tmp_path, n_pos=90, unknown_share=0.0, k=15)
    R = C.Results(fx["results"], fx["run"])
    p = O.build(R, outcome_min_events=5)["panels"]["o_var_tab"]
    if p["status"] == "ok":
        for row in p["table"]["rows"]:
            for cell in (row[2], row[4]):
                assert cell == "" or str(cell).startswith("<") or cell == 0 or cell >= 15


def test_degrades_without_ct_or_mutations_and_on_empty(tmp_path):
    fx = F.make_outcomes_run(tmp_path, with_ct=False, with_mutations=False)
    pack = O.build(C.Results(fx["results"], fx["run"]))
    assert pack["panels"]["o_ct_or"]["status"] == "not_assessed" and pack["panels"]["o_var_tab"]["status"] == "not_assessed"
    assert pack["panels"]["o_lin_or"]["status"] == "ok"                              # lineage does not need Ct
    empty = tmp_path / "empty" / "run" / "results"
    empty.mkdir(parents=True)
    pk = O.build(C.Results(empty, empty.parent))
    assert all(p["status"] != "ok" for p in pk["panels"].values() if p["id"] not in ("o_limits",))


def test_registered_and_writes_a_single_offline_page(run, tmp_path):
    fx, *_ = run
    assert "outcomes" in dashboard.kinds()
    out = tmp_path / "d.html"
    s = dashboard.write(fx["results"], out, kind="outcomes", run_dir=fx["run"])
    html = out.read_text(encoding="utf-8")
    assert s["packs"] == ["outcomes"] and "http://" not in html.replace("http://www.w3.org", "") and "https://" not in html
    assert "Math.random" not in html and "LAB/SECRET" not in html
