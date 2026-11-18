"""What Ct is needed for a usable genome: planted truth, the gates, and the refusals.

The point of this model is a number someone will act on — "do not bother sequencing above Ct 30" — so the
tests are mostly about the ways it could produce that number dishonestly:

* reading a cut-off off the far side of the data, where the run has no samples at all;
* mistaking one bad sequencing run for a Ct effect;
* producing a coefficient from a handful of samples because arithmetic does not refuse;
* reporting a cut-off when recovery does not fall with Ct in the first place.

The simulate-and-recover test plants a known curve and asks for it back; the calibration test asks whether the
interval around the cut-off covers the planted value at about its nominal rate.
"""
from __future__ import annotations

import math
import random

import pytest

from genosuv import recovery as R


def planted(n=400, midpoint=28.0, slope=-0.45, seed=5, batches=("R1", "R2", "R3"), batch_effect=0.0,
            lo=18.0, hi=36.0):
    """Samples whose chance of a usable genome follows a known logistic curve in Ct."""
    rng = random.Random(seed)
    rows = []
    for _ in range(n):
        ct = rng.uniform(lo, hi)
        batch = rng.choice(batches)
        shift = batch_effect if batch == batches[-1] else 0.0
        p = 1 / (1 + math.exp(-(slope * (ct - midpoint) + shift)))
        rows.append({"ct_l": ct, "comp": 0.95 if rng.random() < p else 0.2, "sequencing_run": batch})
    return rows


def fit(rows, **kw):
    return R.run({"rows": rows, "success": lambda r: r["comp"] >= 0.9}, kw)


# ---------------------------------------------------------------- simulate and recover
def test_the_planted_curve_comes_back():
    got = fit(planted())
    assert got["status"] == "ok"
    assert got["odds_ratio_per_cycle"] < 1.0                       # recovery falls as Ct rises
    assert got["cut50"]["ct"] == pytest.approx(28.0, abs=1.5)
    assert got["cut50"]["low"] < 28.0 < got["cut50"]["high"]
    assert got["cut80"]["ct"] < got["cut50"]["ct"]                 # more certainty needs a lower Ct
    assert got["exploratory"] is True


def test_the_interval_around_the_cut_off_covers_the_truth_about_right():
    """Calibration. The delta method needs the covariance between the two coefficients; without it the
    interval is so wide it always covers, which is its own kind of wrong."""
    covered = 0
    widths = []
    trials = 40
    for seed in range(trials):
        got = fit(planted(n=300, seed=100 + seed))
        if got["status"] != "ok" or got["cut50"]["ct"] is None:
            continue
        covered += got["cut50"]["low"] <= 28.0 <= got["cut50"]["high"]
        widths.append(got["cut50"]["high"] - got["cut50"]["low"])
    assert covered / trials >= 0.85, covered / trials
    assert sum(widths) / len(widths) < 6.0, sum(widths) / len(widths)   # and it says something


def test_a_batch_effect_is_not_mistaken_for_a_ct_effect():
    """One run that failed for its own reasons must not move the Ct cut-off much."""
    plain = fit(planted(n=500, seed=11))
    with_batch = fit(planted(n=500, seed=11, batch_effect=-2.5))
    assert with_batch["status"] == "ok"
    assert with_batch["cut50"]["ct"] == pytest.approx(plain["cut50"]["ct"], abs=2.0)
    assert with_batch["batch_spread"]["log_odds_range"] > 1.0      # and the batch spread is reported


# ---------------------------------------------------------------- the refusals
def test_a_cut_off_outside_the_observed_range_is_labelled_as_extrapolation():
    """A run that never sequenced a hard sample has nothing to say about where the line falls.

    The midpoint sits just past the highest Ct the run holds, so both outcomes are plentiful - the events gate
    is satisfied - and the cut-off still lands outside the data.
    """
    got = fit(planted(n=400, lo=15.0, hi=22.0, midpoint=23.5, seed=7))
    assert got["status"] == "ok", got.get("need")
    cut = got["cut50"]
    assert cut["ct"] is not None and cut["ct"] > 22.0
    assert cut["inside_observed"] is False
    assert "outside the Ct range" in cut["why"] and "extrapolation" in cut["why"]
    assert got["observed_ct"][1] <= 22.5


def test_no_cut_off_where_recovery_does_not_fall_with_ct():
    rng = random.Random(3)
    flat = [{"ct_l": rng.uniform(18, 36), "comp": 0.95 if rng.random() < 0.6 else 0.2,
             "sequencing_run": "R1"} for _ in range(300)]
    got = fit(flat)
    assert got["status"] == "ok"
    assert got["cut50"]["ct"] is None
    assert "does not fall as Ct rises" in got["cut50"]["why"]


def test_too_few_samples_or_too_few_events_is_refused():
    small = fit(planted(n=20))
    assert small["status"] == "insufficient"
    assert "at least" in small["need"] and "fitting noise" in small["need"]

    # Plenty of samples, but almost all succeed: the rarer outcome is what limits the fit.
    rng = random.Random(2)
    lopsided = [{"ct_l": rng.uniform(18, 22), "comp": 0.95 if rng.random() < 0.99 else 0.2,
                 "sequencing_run": "R1"} for _ in range(200)]
    got = fit(lopsided)
    assert got["status"] == "insufficient"
    assert str(got["events"]) in got["need"]


def test_what_was_dropped_is_counted_not_hidden():
    rows = planted(n=200)
    rows += [{"ct_l": "", "comp": 0.95, "sequencing_run": "R1"} for _ in range(5)]
    rows += [{"ct_l": 25.0, "comp": None, "sequencing_run": "R1"} for _ in range(3)]
    got = R.run({"rows": rows, "success": lambda r: None if r["comp"] is None else r["comp"] >= 0.9}, {})
    assert got["dropped"]["no Ct"] == 5
    assert got["dropped"]["no genome measurement"] == 3
    assert got["n"] == 200


def test_a_batch_too_small_to_fit_is_pooled_rather_than_given_its_own_indicator():
    rows = planted(n=200, batches=("R1", "R2"))
    rows += [{"ct_l": 25.0, "comp": 0.95, "sequencing_run": "oneoff"}]
    got = R.run({"rows": rows, "success": lambda r: r["comp"] >= 0.9}, {})
    assert "oneoff" in got["pooled_batches"]
    assert "oneoff" not in got["batches"]
    assert "other batches" in got["batches"]


def test_a_ct_of_forty_is_not_a_measurement():
    """40 is the convention for 'never crossed the threshold', not a reading of 40 cycles."""
    prepared = R.prepare([{"ct_l": 40.0, "comp": 0.2}, {"ct_l": 41.0, "comp": 0.2}, {"ct_l": 25.0, "comp": 0.95}],
                         success=lambda r: r["comp"] >= 0.9)
    assert len(prepared["rows"]) == 1
    assert prepared["dropped"]["no Ct"] == 2


def test_the_curve_stays_inside_the_data():
    got = fit(planted(n=300, lo=20.0, hi=30.0))
    cts = [p["ct"] for p in got["curve"]]
    assert min(cts) >= 19.9 and max(cts) <= 30.1
    ps = [p["p"] for p in got["curve"]]
    assert ps == sorted(ps, reverse=True)                          # recovery falls monotonically with Ct
    assert all(0.0 <= v <= 1.0 for v in ps)


# ---------------------------------------------------------------- the panel
def test_the_panel_refuses_a_run_whose_genomes_nearly_all_pass(tmp_path):
    """Both shipped fixtures trip the events gate, which is the honest answer, so it is asserted."""
    import sys
    sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
    import dashrun
    from genosuv import dashboard
    fx = dashrun.make_results(tmp_path)
    panels = {pid: p for pk in dashboard.build(fx["results"], kind="cohort", generated="2026-01-01 00:00")["packs"]
              for pid, p in pk["panels"].items()}
    panel = panels["recovery_curve"]
    assert panel["status"] == "insufficient"
    assert "rarer kind per variable" in panel["need"]


def test_the_panel_fits_and_reports_a_cut_off_when_the_run_holds_both_outcomes(tmp_path):
    import json
    import sys
    from pathlib import Path as _P
    sys.path.insert(0, str(_P(__file__).parent))
    import dashrun
    from genosuv import dashboard, metadata
    fx = dashrun.make_results(tmp_path)
    table = _P(fx["results"]) / "11_summary" / "sample_table.tsv"
    rows = metadata.read_tsv(table)
    rng = random.Random(21)
    for r in rows:                                                 # plant a known Ct-to-recovery curve
        ct = rng.uniform(18, 36)
        p = 1 / (1 + math.exp(-(-0.45 * (ct - 28))))
        good = rng.random() < p
        r["ct_l"] = f"{ct:.1f}"
        r["completeness_S"] = "0.97" if good else "0.30"
        r["completeness_L"] = "0.95" if good else "0.25"
        r["sequencing_run"] = rng.choice(["RUN-A", "RUN-B"])
    cols = list(rows[0].keys())
    table.write_text("\t".join(cols) + "\n"
                     + "\n".join("\t".join(str(r.get(c, "") or "") for c in cols) for r in rows) + "\n",
                     encoding="utf-8")
    panels = {pid: p for pk in dashboard.build(fx["results"], kind="cohort", generated="2026-01-01 00:00")["packs"]
              for pid, p in pk["panels"].items()}
    panel = panels["recovery_curve"]
    assert panel["status"] == "ok", panel.get("need")
    assert panel["cut50"]["ct"] == pytest.approx(28.0, abs=3.0)
    assert panel["curve"] and panel["curve"][0]["p"] > panel["curve"][-1]["p"]
    assert "assay-specific" in panel["note"] and "Exploratory" in panel["note"]
    labels = {r[0] for r in panel["table"]["rows"]}
    assert "Ct for an even chance" in labels and "Ct observed" in labels
