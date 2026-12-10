"""Rt with serial-interval uncertainty and reporting-delay adjustment, checked against planted truth.

The planted epidemics are the renewal process itself, run as expectations (no noise), so a recovered value is the method's doing and a
failure cannot be a bad random draw. They show the corrections do what they say when the assumptions hold; they do not show it on real data.
"""
import csv
import datetime as dt
import math

import numpy as np
import pytest

from genosuv import epimodels as E, rtadjust as RA

W = E.serial_interval_pmf(8, 4)
TRUTH = 1.3
PMF = np.array([0.5 ** (d + 1) for d in range(15)])
PMF = PMF / PMF.sum()                                          # a delay law: most cases reported within a few days


def expected_incidence(R=TRUTH, n=90, i0=40.0):
    I = np.zeros(n)
    I[:10] = i0
    for t in range(10, n):
        I[t] = R * sum(I[t - k] * W[k] for k in range(1, min(t, len(W) - 1) + 1))
    return I


# ---------------------------------------------------------------- the serial-interval draws
def test_no_widths_means_one_central_draw_and_widths_give_n_clipped_draws():
    assert RA.si_draws(8, 4) == [(8.0, 4.0)]
    d = RA.si_draws(8, 4, 2, 1, n=400, seed=3)
    m = np.array(d)
    assert len(d) == 400 and m[:, 0].min() >= RA.MIN_SI_MEAN and m[:, 1].min() >= RA.MIN_SI_SD
    assert abs(m[:, 0].mean() - 8) < 0.4 and abs(m[:, 1].mean() - 4) < 0.2


def test_bad_serial_interval_inputs_are_refused():
    for args in ((0, 4), (8, 0), (8, 4, -1, 0), (8, 4, 0, -1)):
        with pytest.raises(ValueError):
            RA.si_draws(*args)


# ---------------------------------------------------------------- the pooled posterior
def test_without_uncertainty_it_matches_the_plain_estimate():
    I = expected_incidence()
    plain = E.rt_cori(I, W, window=14, step=7, seed=1)
    pooled = RA.rt_pooled(I, 8, 4, window=14, step=7, seed=1)
    assert [r["t"] for r in plain] == [r["t"] for r in pooled] and all(r["n_si"] == 1 for r in pooled)
    for a, b in zip(plain, pooled):
        assert b["median"] == pytest.approx(a["median"], rel=0.02)
        assert (b["hi"] - b["lo"]) == pytest.approx(a["hi"] - a["lo"], rel=0.12)


def test_serial_interval_uncertainty_widens_the_interval_and_still_covers_the_truth():
    I = expected_incidence()
    plain = RA.rt_pooled(I, 8, 4, window=14, step=7, seed=1)[-1]
    wide = RA.rt_pooled(I, 8, 4, si_mean_sd=2.0, si_sd_sd=1.0, window=14, step=7, n_si=60, seed=1)[-1]
    assert wide["n_si"] > 1
    assert (wide["hi"] - wide["lo"]) > 1.5 * (plain["hi"] - plain["lo"])
    assert wide["lo"] <= TRUTH <= wide["hi"]


def test_a_window_with_no_cases_gives_no_row():
    I = np.concatenate([np.zeros(40), expected_incidence()[:50]])
    rows = RA.rt_pooled(I, 8, 4, window=14, step=7)
    assert all(r["window_cases"] > 0 for r in rows)


# ---------------------------------------------------------------- the delay adjustment
def test_delay_fraction_has_known_values_and_negative_ages_count_as_nothing_reported():
    f = RA.delay_fraction([0.5, 0.3, 0.2], [-1, 0, 1, 2, 10])
    assert list(f) == pytest.approx([0.0, 0.5, 0.8, 1.0, 1.0])
    with pytest.raises(ValueError):
        RA.delay_fraction([], [1])
    with pytest.raises(ValueError):
        RA.delay_fraction([0, 0], [1])


def observed_and_ages(I):
    n = I.size
    ages = np.arange(n)[::-1]                                  # day t is n-1-t days before the data cut
    return I * RA.delay_fraction(PMF, ages), ages


def test_adjustment_recovers_the_true_counts_and_drops_the_newest_days_it_cannot_trust():
    I = expected_incidence()
    obs, ages = observed_and_ages(I)
    a = RA.adjust_daily(obs, ages, PMF, min_fraction=0.5)
    # the first cell of the delay law is 0.5 / (1 - 0.5**15), just over 0.5, so even the newest day is kept at min_fraction 0.5
    keep = RA.delay_fraction(PMF, ages) >= 0.5
    assert a["kept"] == int(np.flatnonzero(keep)[-1]) + 1
    assert np.allclose(a["daily"], I[:a["kept"]])


def test_a_stricter_minimum_drops_more_days_and_every_dropped_day_is_at_the_end():
    I = expected_incidence()
    obs, ages = observed_and_ages(I)
    a5, a9 = RA.adjust_daily(obs, ages, PMF, 0.5), RA.adjust_daily(obs, ages, PMF, 0.95)
    assert a9["dropped"] > a5["dropped"] >= 0
    assert np.allclose(a9["daily"], I[:a9["kept"]])
    with pytest.raises(ValueError):
        RA.adjust_daily(obs, ages, PMF, 0.0)


def test_late_reports_bias_the_newest_rt_low_and_the_adjustment_removes_the_bias():
    I = expected_incidence()
    obs, ages = observed_and_ages(I)
    plain = E.rt_cori(obs, W, window=14, step=7, seed=1)[-1]["median"]
    a = RA.adjust_daily(obs, ages, PMF, 0.5)
    fixed = RA.rt_pooled(a["daily"], 8, 4, window=14, step=7, seed=1)[-1]["median"]
    assert plain < TRUTH - 0.1                                  # the problem is real: late reports pull the newest window down
    assert abs(fixed - TRUTH) < 0.05 and abs(fixed - TRUTH) < abs(plain - TRUTH)


# ---------------------------------------------------------------- the epi step: opt-in, a separate file, masking on observed counts
def write_reports(path, days=120, seed=5, growth=0.0):
    rng = np.random.default_rng(seed)
    start = dt.date(2025, 3, 3)
    k, theta = (4.0 / 2.0) ** 2, 2.0 ** 2 / 4.0               # delay: mean 4 d, sd 2 d
    rows, i = [], 0
    for d in range(days):
        for lag in np.round(rng.gamma(k, theta, rng.poisson(9 * math.exp(growth * d)))).astype(int):
            if d + lag <= days - 1:
                o = start + dt.timedelta(days=d)
                rows.append({"sample_id": f"S{i}", "state": "Bauchi", "onset_date": o.isoformat(),
                             "collection_date": (o + dt.timedelta(days=int(lag))).isoformat()})
                i += 1
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    return rows


def read(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run(tmp_path, **cfg):
    write_reports(tmp_path / "t.tsv")
    return E.run_all(str(tmp_path / "t.tsv"), str(tmp_path / "o"), None, 5, ("rt",), cfg)


def test_the_adjusted_file_exists_only_when_asked_for_and_the_plain_file_is_unchanged(tmp_path):
    run(tmp_path)
    assert not (tmp_path / "o" / "rt_adjusted.tsv").exists()
    plain = (tmp_path / "o" / "rt.tsv").read_text()
    run(tmp_path, rt_delay_adjust=1, rt_si_mean_sd=1.5, rt_si_sd_sd=0.5)
    assert (tmp_path / "o" / "rt.tsv").read_text() == plain
    rows = read(tmp_path / "o" / "rt_adjusted.tsv")
    assert rows and {r["delay_adjusted"] for r in rows} == {"yes"} and {r["si_uncertainty"] for r in rows} == {"yes"}
    assert "estimates" in rows[0]["note"] and "widths are yours" in rows[0]["note"]


def test_si_uncertainty_alone_widens_the_interval_without_touching_the_counts(tmp_path):
    run(tmp_path)
    plain = {r["window_end"]: r for r in read(tmp_path / "o" / "rt.tsv")}
    run(tmp_path, rt_si_mean_sd=2.0, rt_si_sd_sd=1.0)
    adj = read(tmp_path / "o" / "rt_adjusted.tsv")
    assert adj and {r["delay_adjusted"] for r in adj} == {"no"}
    r = adj[-1]
    p = plain[r["window_end"]]
    assert float(r["rt_hi95"]) - float(r["rt_lo95"]) > float(p["rt_hi95"]) - float(p["rt_lo95"])
    assert r["cases_in_window"] == p["cases_in_window"]


def test_delay_adjustment_drops_the_newest_days_and_says_so(tmp_path):
    st = run(tmp_path, rt_delay_adjust=1)
    adj = read(tmp_path / "o" / "rt_adjusted.tsv")
    assert adj and "newest" in adj[0]["note"] and "dropped" in adj[0]["note"]
    assert max(r["window_end"] for r in adj) <= max(r["window_end"] for r in read(tmp_path / "o" / "rt.tsv"))
    assert not any(k.startswith("rt_adjusted") for k in st["parts"])


def test_too_few_complete_cases_to_learn_the_delay_is_reported_not_guessed(tmp_path):
    write_reports(tmp_path / "t.tsv", days=40, seed=2)
    rows = read(tmp_path / "t.tsv")[:25]                       # 25 cases: under the 30 needed
    with open(tmp_path / "t.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    st = E.run_all(str(tmp_path / "t.tsv"), str(tmp_path / "o"), None, 5, ("rt",), {"rt_delay_adjust": 1, "epi_min_cases": 5})
    assert not (tmp_path / "o" / "rt_adjusted.tsv").exists() or not read(tmp_path / "o" / "rt_adjusted.tsv")
    assert not st["parts"] or all("rt_adjusted" not in k or "not applied" in v or "too short" in v for k, v in st["parts"].items())


def test_a_hand_set_delay_is_used_and_labelled(tmp_path):
    run(tmp_path, rt_delay_adjust=1, nowcast_delay_mean=4.0, nowcast_delay_sd=2.0)
    adj = read(tmp_path / "o" / "rt_adjusted.tsv")
    assert adj and "delay set by hand" in adj[0]["note"]


def test_the_cli_takes_the_new_settings_and_the_new_settings_are_registered(tmp_path):
    from genosuv import tool_params as T
    ids = {p["id"] for p in T.PARAMS} if hasattr(T, "PARAMS") else set()
    for key in ("rt_si_mean_sd", "rt_si_sd_sd", "rt_delay_adjust", "rt_delay_min_fraction"):
        assert key in E.DEFAULTS
        assert not ids or key in ids
