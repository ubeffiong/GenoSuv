"""Case-count models checked against simulated epidemics with KNOWN truth.

These tests show that each method recovers what a simulation put in when the simulation's own assumptions hold. They do not show the methods
are right on real surveillance data, and nothing here checks REACH's claims about its own accuracy.
"""
import argparse
import csv
import datetime as dt
import math

import numpy as np
import pytest

from genosuv import cli_epi, epimodels as E


# ---------------------------------------------------------------- helpers
def simulate_renewal(rt_by_day, w, i0=30, seed=1):
    rng = np.random.default_rng(seed)
    n = len(rt_by_day)
    I = np.zeros(n)
    I[:10] = rng.poisson(i0, 10)
    for t in range(10, n):
        lam = sum(I[t - k] * w[k] for k in range(1, min(t, len(w) - 1) + 1))
        I[t] = rng.poisson(rt_by_day[t] * lam)
    return I


# ---------------------------------------------------------------- building blocks
def test_gamma_cdf_known_values():
    assert E.gamma_cdf(1, 1, 1) == pytest.approx(1 - math.exp(-1), abs=1e-12)          # exponential
    assert E.gamma_cdf(4, 4, 1) == pytest.approx(0.5665298796, abs=1e-8)                # P(4, 4)
    assert E.gamma_cdf(30, 4, 1) == pytest.approx(1.0, abs=1e-9)


def test_serial_interval_is_a_distribution_with_the_requested_mean():
    w = E.serial_interval_pmf(8, 4)
    assert w[0] == 0 and w.sum() == pytest.approx(1.0) and np.dot(np.arange(w.size), w) == pytest.approx(8.0, abs=0.1)


def test_normal_quantile():
    assert E._norm_ppf(0.975) == pytest.approx(1.959964, abs=1e-5)
    assert E._norm_ppf(0.5) == pytest.approx(0.0, abs=1e-9)


# ---------------------------------------------------------------- Rt
def test_rt_interval_covers_the_true_value_about_95_percent_of_the_time():
    w = E.serial_interval_pmf(8, 4)
    hit, n_rep, truth = 0, 200, 1.6
    for rep in range(n_rep):
        I = simulate_renewal([truth] * 70, w, i0=15, seed=rep)
        r = E.rt_cori(I, w, window=14, step=70, seed=rep)            # one window, the last one
        assert r, "no estimate"
        hit += r[-1]["lo"] <= truth <= r[-1]["hi"]
    assert 0.90 <= hit / n_rep <= 0.995, hit / n_rep


def test_rt_tracks_a_change_in_the_true_value():
    w = E.serial_interval_pmf(8, 4)
    truth = np.array([1.8] * 60 + [0.8] * 60)
    I = simulate_renewal(truth, w, i0=20, seed=3)
    est = E.rt_cori(I, w, window=14, step=1, seed=1)
    by_t = {r["t"]: r for r in est}
    early = [by_t[t] for t in range(30, 56) if t in by_t]
    late = [by_t[t] for t in range(95, 120) if t in by_t]
    assert np.mean([r["median"] for r in early]) == pytest.approx(1.8, rel=0.12)
    assert np.mean([r["median"] for r in late]) == pytest.approx(0.8, rel=0.15)
    assert np.mean([r["lo"] <= 1.8 <= r["hi"] for r in early]) > 0.8
    assert np.mean([r["lo"] <= 0.8 <= r["hi"] for r in late]) > 0.8


def test_rt_needs_history_and_refuses_empty_windows():
    w = E.serial_interval_pmf(8, 4)
    assert E.rt_cori(np.zeros(60), w, window=14) == []                    # nothing to estimate from
    assert E.rt_cori(np.ones(10), w, window=14) == []                     # shorter than one window


# ---------------------------------------------------------------- nowcast
def simulate_reports(seed, days=100, growth=0.03, mean_delay=7, sd_delay=4):
    """Onsets ~ Poisson(60 exp(growth d)); delays gamma; observed only up to day `days`. Returns pairs and the true weekly onset counts."""
    rng = np.random.default_rng(seed)
    start = dt.date(2025, 1, 6)
    k, theta = (mean_delay / sd_delay) ** 2, sd_delay ** 2 / mean_delay
    pairs, truth = [], np.zeros(days)
    for d in range(days):
        n = rng.poisson(8 * math.exp(growth * d))
        truth[d] = n
        for lag in np.round(rng.gamma(k, theta, n)).astype(int):
            if d + lag <= days - 1:
                pairs.append((start + dt.timedelta(days=d), start + dt.timedelta(days=d + int(lag))))
    return start, pairs, truth


def test_nowcast_recovers_the_truncated_recent_weeks():
    hit = tot = 0
    raw_ratio = []
    for seed in range(60):
        start, pairs, truth = simulate_reports(seed)
        res = E.nowcast(pairs, max_delay=28, seed=seed)
        assert res["ok"]
        A = res["as_of"]
        weeks_true = {}
        for d, n in enumerate(truth):
            day = start + dt.timedelta(days=d)
            wk = day - dt.timedelta(days=day.weekday())
            weeks_true[wk] = weeks_true.get(wk, 0) + n
        for r in res["rows"]:
            if r["fraction_observed"] >= 0.999 or r["nowcast"] is None:
                continue
            full = all((r["week_start"] + dt.timedelta(days=i)) <= A for i in range(7))
            if not full:
                continue                                                      # the partial current week has no true total to compare with
            tot += 1
            hit += r["lo"] <= weeks_true[r["week_start"]] <= r["hi"]
            raw_ratio.append(r["observed"] / weeks_true[r["week_start"]])
    assert tot > 60
    assert hit / tot > 0.88, hit / tot                                         # intervals cover truth
    assert np.mean(raw_ratio) < 0.9                                            # and the raw counts really were truncated


def test_nowcast_refuses_without_enough_complete_cases_and_accepts_a_given_delay():
    start, pairs, _ = simulate_reports(1, days=30)
    res = E.nowcast(pairs, max_delay=28)
    assert not res["ok"] and "cases with onset" in res["reason"]
    ok = E.nowcast(pairs, max_delay=28, delay_mean=7, delay_sd=4)
    assert ok["ok"] and "gamma delay" in ok["method"]


def test_nowcast_withholds_the_newest_week_when_almost_nothing_can_be_in_yet():
    start, pairs, _ = simulate_reports(2)
    res = E.nowcast(pairs, max_delay=28, min_fraction=0.99)
    assert any(r["nowcast"] is None and "too recent" in r["note"] for r in res["rows"])


# ---------------------------------------------------------------- anomaly detection
def test_farrington_false_alarm_rate_is_near_the_stated_level_on_null_series():
    alerts = n = 0
    for seed in range(12):
        y = np.random.default_rng(seed).poisson(20, 200)
        res = E.farrington(y, baseline=26, guard=2, alpha=0.05, min_cases=0)
        alerts += sum(r["alert"] for r in res)
        n += len(res)
    assert 0.02 <= alerts / n <= 0.09, alerts / n


def test_ears_c2_false_alarm_rate_is_low_on_null_series():
    alerts = n = 0
    for seed in range(12):
        y = np.random.default_rng(100 + seed).poisson(20, 200)
        res = E.ears_c2(y, min_cases=0)
        alerts += sum(r["alert"] for r in res)
        n += len(res)
    assert alerts / n < 0.03, alerts / n


def test_planted_spikes_are_detected_and_normal_weeks_mostly_are_not():
    found = 0
    for seed in range(60):
        y = np.random.default_rng(seed).poisson(20, 80).astype(float)
        y[60] = 62                                                            # about 9 sd above the mean
        res = {r["index"]: r for r in E.farrington(y, baseline=26)}
        found += res[60]["alert"]
    assert found >= 57, found


def test_farrington_follows_a_trend_instead_of_alerting_all_the_way_up():
    y = np.round(np.exp(np.linspace(math.log(10), math.log(60), 80)) + np.random.default_rng(5).normal(0, 1, 80)).clip(0)
    res = E.farrington(y, baseline=26, min_cases=0)
    assert sum(r["alert"] for r in res) / len(res) < 0.15 and any(r["trend"] for r in res)


def test_ears_floors_the_sd_so_flat_zero_series_do_not_alert_on_one_case():
    assert not any(r["alert"] for r in E.ears_c2([0] * 20 + [1], min_cases=0))


# ---------------------------------------------------------------- SEIR
def test_seir_conserves_the_population():
    m = E.seir_ode(100000, 2.5, 6, 8, i0=10, days=200)
    tot = m["S"] + m["E"] + m["I"] + m["R"]
    assert np.max(np.abs(tot - 100000)) < 1e-6 * 100000
    assert (m["S"] >= -1e-6).all() and (m["I"] >= -1e-6).all()


def test_seir_early_growth_matches_the_analytic_rate():
    m = E.seir_ode(1e10, 2.0, 5, 7, i0=1000, days=60, dt_=0.05)
    I = m["I"]
    slope = (math.log(I[50]) - math.log(I[30])) / 20
    assert slope == pytest.approx(E.early_growth_rate(2.0, 5, 7), rel=0.01)
    assert E.early_growth_rate(0.8, 5, 7) < 0                                  # R0 < 1 decays


def test_seir_final_size_matches_the_closed_form():
    m = E.seir_ode(1e7, 2.0, 5, 7, i0=10, days=700)
    assert m["R"][-1] / 1e7 == pytest.approx(E.final_size(2.0), abs=0.003)
    assert E.final_size(1.0) == 0.0 and E.final_size(0.5) == 0.0


def test_an_intervention_lowers_the_peak_and_the_stochastic_runs_straddle_the_ode():
    base = E.seir_ode(1e6, 2.0, 5, 7, i0=200, days=150)
    cut = E.seir_ode(1e6, 2.0, 5, 7, i0=200, days=150, reduction=0.5, intervention_day=20)
    assert cut["I"].max() < base["I"].max()
    st = E.seir_stochastic(1_000_000, 2.0, 5, 7, 200, 40, 40, seed=2)
    ode = E.seir_ode(1e6, 2.0, 5, 7, i0=200, days=40)["I"][40]
    assert st.shape == (40, 41)
    assert np.quantile(st[:, 40], 0.05) * 0.5 < ode < np.quantile(st[:, 40], 0.95) * 2          # same order, same growth (discretisation differs)


# ---------------------------------------------------------------- tables, privacy, input
def write_table(path, n=240, seed=4, states=("Bauchi", "Taraba")):
    rng = np.random.default_rng(seed)
    start = dt.date(2025, 3, 3)
    rows = []
    for i in range(n):
        o = start + dt.timedelta(days=int(rng.integers(0, 120)))
        c = o + dt.timedelta(days=int(rng.gamma(4, 1.8)))
        rows.append({"sample_id": f"S{i}", "state": states[i % len(states)], "onset_date": o.isoformat(), "collection_date": c.isoformat()})
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return rows


def read(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_every_output_runs_from_a_sample_table_and_says_it_is_not_incidence(tmp_path):
    write_table(tmp_path / "t.tsv")
    st = E.run_all(str(tmp_path / "t.tsv"), str(tmp_path / "o"), None, 5)
    o = tmp_path / "o"
    for f in ("weekly_series.tsv", "rt.tsv", "nowcast.tsv", "anomalies.tsv", "seir_scenarios.tsv", "caveats.txt", "epi_models_status.json", "rt.svg", "seir.svg"):
        assert (o / f).exists(), f
    assert st["basis"] == "sequenced_samples"
    assert "not incidence" in (o / "caveats.txt").read_text() and "SCENARIO" in (o / "caveats.txt").read_text()
    assert {r["basis"] for r in read(o / "rt.tsv")} == {"sequenced_samples"}
    assert read(o / "seir_scenarios.tsv")[0]["note"].startswith("SCENARIO")
    assert (o / "rt.svg").read_text().startswith("<svg")


def test_no_count_below_k_is_ever_shown_and_thin_windows_are_withheld(tmp_path):
    write_table(tmp_path / "t.tsv", n=60, seed=9)                               # thin: weekly counts of a few cases
    E.run_all(str(tmp_path / "t.tsv"), str(tmp_path / "o"), None, 5, cfg={"epi_by": "state", "epi_min_cases": 20})
    for name, cols in (("weekly_series.tsv", ["cases"]), ("rt.tsv", ["cases_in_window"]), ("nowcast.tsv", ["observed"]), ("anomalies.tsv", ["observed"])):
        for r in read(tmp_path / "o" / name):
            for c in cols:
                v = r[c]
                assert v.startswith("<") or v == "" or float(v) >= 5 or float(v) == 0, (name, v)
    for r in read(tmp_path / "o" / "rt.tsv"):
        if r["cases_in_window"].startswith("<"):
            assert r["rt_median"] == "" and "withheld" in r["note"]
    for r in read(tmp_path / "o" / "nowcast.tsv"):
        if r["observed"].startswith("<"):
            assert r["nowcast"] == ""


def test_k_below_the_release_floor_is_refused(tmp_path):
    write_table(tmp_path / "t.tsv")
    with pytest.raises(ValueError):
        E.run_all(str(tmp_path / "t.tsv"), str(tmp_path / "o"), None, 1)


def test_a_case_count_file_is_preferred_drops_the_caveat_and_skips_masking(tmp_path):
    w = E.serial_interval_pmf(8, 4)
    I = simulate_renewal([1.5] * 90, w, i0=3, seed=2)
    d0 = dt.date(2025, 1, 1)
    with open(tmp_path / "cc.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["date", "place", "cases"])
        for i, n in enumerate(I):
            wr.writerow([(d0 + dt.timedelta(days=i)).isoformat(), "ALL", int(n)])
    st = E.run_all(None, str(tmp_path / "o"), str(tmp_path / "cc.csv"), 5)
    o = tmp_path / "o"
    assert st["basis"] == "case_counts"
    assert "case-count file" in (o / "caveats.txt").read_text() and "not incidence" not in (o / "caveats.txt").read_text()
    rt = read(o / "rt.tsv")
    assert rt and all(r["basis"] == "case_counts" for r in rt)
    assert "not provided for a case-count file" in st["parts"]["nowcast"]
    assert any(not r["cases"].startswith("<") for r in read(o / "weekly_series.tsv"))
    est = [float(r["rt_median"]) for r in rt if r["rt_median"]]
    assert np.mean(est[1:]) == pytest.approx(1.5, rel=0.2)


def test_weekly_case_counts_are_spread_over_their_week(tmp_path):
    with open(tmp_path / "cc.csv", "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["date", "place", "cases"])
        for i in range(10):
            wr.writerow([(dt.date(2025, 1, 5) + dt.timedelta(days=7 * i)).isoformat(), "ALL", 70])
    rows = E.read_case_counts(tmp_path / "cc.csv")
    start, daily, _ = E.daily_from_counts(rows, "ALL")
    assert daily.sum() == pytest.approx(700) and daily[:7].tolist() == [10.0] * 7


def test_bad_inputs_are_reported_not_fatal(tmp_path):
    (tmp_path / "t.tsv").write_text("sample_id\tstate\tonset_date\tcollection_date\nA\tX\t\t\n")
    st = E.run_all(str(tmp_path / "t.tsv"), str(tmp_path / "o"), None, 5)
    assert "no dated cases" in str(st["parts"]) and (tmp_path / "o" / "caveats.txt").exists()
    st2 = E.run_all(str(tmp_path / "missing.tsv"), str(tmp_path / "o2"), None, 5)
    assert "no sample table" in st2["parts"]["all"]
    (tmp_path / "bad.csv").write_text("date,place,cases\nnot-a-date,A,3\n")
    with pytest.raises(ValueError):
        E.read_case_counts(tmp_path / "bad.csv")


def test_the_commands_run_from_the_command_line_parser(tmp_path, capsys):
    write_table(tmp_path / "t.tsv")
    p = argparse.ArgumentParser()
    cli_epi.register(p.add_subparsers())
    for cmd, f in (("epi-rt", "rt.tsv"), ("epi-nowcast", "nowcast.tsv"), ("epi-anomaly", "anomalies.tsv"), ("epi-seir", "seir_scenarios.tsv"), ("epi-models", "rt.tsv")):
        a = p.parse_args([cmd, "--table", str(tmp_path / "t.tsv"), "--outdir", str(tmp_path / cmd), "--seir-reduction", "0.4"])
        assert a.f(a) == 0
        assert (tmp_path / cmd / f).exists(), cmd
    assert "reduced" in " ".join(r["scenario"] for r in read(tmp_path / "epi-seir" / "seir_scenarios.tsv"))
    assert "Read caveats.txt" in capsys.readouterr().out
