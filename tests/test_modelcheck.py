"""Simulate-and-recover harness (genosuv/modelcheck.py): planted truth for rt_cori, parsing/scoring for the transmission wrappers.

The R tools (outbreaker2, TransPhylo) are NOT run here; only input preparation, output parsing and scoring are tested, on synthetic files.
"""
import csv
import json

import numpy as np
import pytest

from genosuv import cli_modelcheck, epimodels, modelcheck as M, transmission as T
from genosuv.seqio import read_fasta


# ---------------------------------------------------------------- simulation
def test_renewal_simulation_is_seeded_and_follows_the_planted_r():
    w = epimodels.serial_interval_pmf(8, 4)
    a = M.simulate_renewal([(0, 1.6)], w, 60, seed=3)
    assert np.array_equal(a, M.simulate_renewal([(0, 1.6)], w, 60, seed=3))
    assert not np.array_equal(a, M.simulate_renewal([(0, 1.6)], w, 60, seed=4))
    assert a[-10:].sum() > a[10:20].sum()                       # R > 1 grows
    d = M.simulate_renewal([(0, 0.5)], w, 60, seed=3)
    assert d[-10:].sum() < d[10:20].sum()                       # R < 1 shrinks


def test_reporting_noise_thins_and_delays():
    inf = np.full(80, 100.0)
    thin = M.simulate_reported(inf, 0.3, None, seed=1)
    assert 0.25 < thin.sum() / inf.sum() < 0.35
    delayed = M.simulate_reported(np.r_[np.zeros(10), np.full(10, 50.0), np.zeros(30)], 1.0, np.r_[np.zeros(5), 1.0], seed=1)
    assert delayed[:15].sum() == 0 and delayed[15:25].sum() == 500   # every case shifted by exactly 5 days


def test_rt_by_day_pieces():
    assert list(M.rt_by_day([(0, 2.0), (3, 0.5)], 5)) == [2.0, 2.0, 2.0, 0.5, 0.5]


# ---------------------------------------------------------------- Rt harness (small replicate counts; the real run is `genosuv model-check`)
def test_baseline_recovers_planted_rt_with_nominal_coverage():
    r = M.check_rt(M.SCENARIOS["baseline"], reps=60, seed=5000, draws=1000)
    assert r["trials"] >= 100
    ok, why = M.passes(r)
    assert ok, why
    assert abs(r["mean_relative_bias"]) < M.BIAS_TOL


def test_wrong_generation_time_degrades_coverage():
    good = M.check_rt(M.SCENARIOS["baseline"], reps=40, seed=1, draws=500)
    bad = M.check_rt(M.SCENARIOS["generation_time_too_long"], reps=40, seed=1, draws=500)
    assert bad["coverage"] < 0.5 < good["coverage"]
    assert not M.passes(bad)[0]


def test_few_cases_give_wide_biased_intervals():
    few = M.check_rt(M.SCENARIOS["few_cases"], reps=40, seed=1, draws=500)
    base = M.check_rt(M.SCENARIOS["baseline"], reps=10, seed=1, draws=500)
    assert few["mean_interval_width"] > 5 * base["mean_interval_width"]


def test_passes_refuses_too_few_trials_and_flags_a_miscovering_result():
    assert not M.passes({"trials": 10, "coverage": 0.95, "tolerance": 0.1, "mean_relative_bias": 0})[0]
    ok, why = M.passes({"trials": 600, "coverage": 0.8, "tolerance": M.tolerance(600), "mean_relative_bias": 0.0})
    assert not ok and "coverage" in why[0]
    assert M.tolerance(600) < M.tolerance(60)


# ---------------------------------------------------------------- record and labels
def test_shipped_record_is_well_formed_and_never_drops_the_real_data_caveat():
    rec = M.load_record()
    assert rec["models"]["rt_cori"]["status"] in M.STATUSES
    for m in ("rt_cori", "outbreaker2", "transphylo"):
        assert rec["models"][m]["status"] in M.STATUSES
        assert "real data" in M.label(m, rec)
    assert rec["models"]["outbreaker2"]["status"] == "not_run" and rec["models"]["transphylo"]["status"] == "not_run"


def test_label_wording_for_each_status():
    mk = lambda st, **k: {"models": {"m": dict(status=st, **k)}}
    v = M.label("m", mk("validated_on_simulation", coverage=0.948, trials=600, date="2026-12-10"))
    assert v.startswith("Exploratory: validated on simulation only, not on real data") and "95%" in v
    assert "FAILED" in M.label("m", mk("failed")) and "real data" in M.label("m", mk("failed"))
    assert "not validated" in M.label("m", mk("not_run")) and "real data" in M.label("m", mk("not_run"))
    assert "not validated" in M.label("missing", mk("not_run"))


def test_record_is_written_with_failed_status_when_criteria_fail(tmp_path):
    res = {"baseline": {"replicates": 5, "trials": 10, "coverage": 0.5, "mean_relative_bias": 0.3, "passed": False, "why_failed": ["x"],
                        "gated": True}}
    ent = M.build_rt_entry(res, 5, 1)
    assert ent["status"] == "failed"
    p = tmp_path / "rec.json"
    M.write_record(ent, p)
    rec = json.loads(p.read_text())
    assert rec["models"]["rt_cori"]["status"] == "failed" and rec["models"]["outbreaker2"]["status"] == "not_run"
    assert "FAILED" in M.label("rt_cori", rec)


def test_epimodels_caveats_take_the_status_from_the_record():
    txt = epimodels.caveats("case_counts", {})
    assert M.label("rt_cori") in txt


def test_cli_show_and_write(tmp_path, capsys):
    import argparse
    p = argparse.ArgumentParser()
    cli_modelcheck.register(p.add_subparsers())
    rec = tmp_path / "r.json"
    a = p.parse_args(["model-check", "--reps", "30", "--sens-reps", "5", "--draws", "300", "--record", str(rec), "--write"])
    code = a.f(a)
    out = capsys.readouterr().out
    assert "baseline" in out and "recorded rt_cori as" in out
    # 30 replicates give 60 trials: below MIN_TRIALS, so the harness refuses to call it validated
    assert code == 1 and json.loads(rec.read_text())["models"]["rt_cori"]["status"] == "failed"
    a = p.parse_args(["model-check", "--show", "--record", str(rec)])
    assert a.f(a) == 0 and "rt_cori: failed" in capsys.readouterr().out


@pytest.mark.slow
def test_full_baseline_passes():
    r = M.run_checks(reps=300, scenarios=["baseline"])["baseline"]
    assert r["passed"], r["why_failed"]


# ---------------------------------------------------------------- transmission tree harness (Python parts only)
def test_outbreak_simulation_plants_a_valid_tree():
    s = M.simulate_outbreak(n_cases=20, seed=2)
    c = s["cases"]
    assert len(c) == 20 and c[0]["infector"] is None
    by = {x["id"]: x for x in c}
    for x in c[1:]:
        assert by[x["infector"]]["t_inf"] < x["t_inf"]
    assert s == M.simulate_outbreak(n_cases=20, seed=2)


def test_inputs_written_for_the_outbreaker2_wrapper_are_accepted_by_it(tmp_path):
    s = M.simulate_outbreak(n_cases=15, seed=3)
    f = M.write_outbreaker_inputs(s, tmp_path / "in")
    rows = list(csv.DictReader(open(f["samples"]), delimiter="\t"))
    prep = T.prepare(rows, tmp_path / "prep", "outbreaker2", alignment=f["alignment"], min_tips=5)
    assert prep["ready"], prep["reason"]
    assert set(read_fasta(f["alignment"])) == {x["id"] for x in s["cases"]}
    truth = M.read_truth(f["truth"])
    assert truth["C001"] is None and sum(1 for v in truth.values() if v) == 14


def _links(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["infectee", "infector", "probability"])
        w.writerows(rows)


def test_scoring_perfect_wrong_and_missing_links(tmp_path):
    truth = {"A": None, "B": "A", "C": "B", "D": "B"}
    _links(tmp_path / "l.tsv", [("B", "A", 0.9), ("B", "C", 0.1), ("C", "B", 0.8), ("C", "A", 0.2), ("D", "A", 0.7), ("D", "B", 0.3), ("A", "unsampled", 1.0), ("B", "x", "nan?")])
    links = M.read_links(tmp_path / "l.tsv")
    assert len(links) == 7                                            # the unparsable probability row is skipped
    s = M.score_links(truth, links)
    assert s["n_scored"] == 3 and s["top1_accuracy"] == pytest.approx(2 / 3)
    assert s["mean_probability_on_true_infector"] == pytest.approx((0.9 + 0.8 + 0.3) / 3)
    assert s["n_without_output"] == 0
    hi = [c for c in s["calibration"] if c["bin"] == "0.75-1.00"][0]
    assert hi["n"] == 3 and hi["fraction_true"] == pytest.approx(2 / 3)    # B<-A, C<-B, A<-unsampled(1.0; truth None so not a hit)
    assert M.score_links(truth, [])["n_without_output"] == 3


def test_wrapper_output_table_round_trips_into_the_scorer(tmp_path):
    """Synthetic R output -> transmission.summarise -> read_links -> score_links."""
    prefix = tmp_path / "r_out"
    with open(f"{prefix}_links.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["infector", "infectee", "probability"])
        w.writerows([("C001", "C002", 0.95), ("C002", "C003", 0.6), ("C001", "C003", 0.4)])
    with open(f"{prefix}_params.tsv", "w", newline="") as fh:
        fh.write("parameter\tmean\tlower95\tupper95\nmu\t0.01\t0.005\t0.02\n")
    prep = {"options": dict(T.DEFAULTS)}
    res = T.summarise(prefix, tmp_path, "outbreaker2", prep)
    assert res["ok"]
    links = M.read_links(tmp_path / "transmission_links.tsv")
    s = M.score_links({"C001": None, "C002": "C001", "C003": "C002"}, links)
    assert s["top1_accuracy"] == 1.0
