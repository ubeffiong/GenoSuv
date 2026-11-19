"""What explains within-host variant counts, and what only explains how hard we looked.

The count of minority variants in a sample rises with sequencing depth, because deeper reads find more. A
model that does not hold that still will report sequencing effort as biology, which is the single failure
this file is written around: the central test plants *no* real effect, only varying depth, and asserts the
model says so.

The rest is the usual contract: recover a planted rate, detect the overdispersion that makes a Poisson wrong
here, refuse below the events-per-variable gate, and count what was dropped rather than hiding it.
"""
from __future__ import annotations

import math
import random

import pytest

from genosuv import burden as B


def poisson(rng, lam):
    if lam > 500:
        return int(lam + rng.gauss(0, math.sqrt(lam)))
    target, count, product = math.exp(-lam), 0, 1.0
    while True:
        product *= rng.random()
        if product <= target:
            return count
        count += 1


def planted(n=300, log_rate=-9.0, per_cycle=-0.105, shape=5.0, seed=5, bases=(5000, 20000), ct=(18, 34)):
    """Samples whose variant rate per readable base follows a planted curve in Ct, with overdispersion."""
    rng = random.Random(seed)
    rows = []
    for i in range(n):
        this_ct = rng.uniform(*ct)
        n_bases = rng.uniform(*bases)
        mu = math.exp(log_rate + per_cycle * (this_ct - 26)) * n_bases
        lam = rng.gammavariate(shape, mu / shape) if shape else mu
        rows.append({"sample_id": f"S{i}", "isnv_count": poisson(rng, lam),
                     "callable_bases": n_bases, "ct": this_ct})
    return rows


def fit(rows, covariates=None, **params):
    covariates = covariates or {"ct": lambda r: r.get("ct")}
    return B.run({"rows": rows, "covariates": covariates}, params)


# ---------------------------------------------------------------- simulate and recover
def test_the_planted_rate_comes_back_as_an_incidence_rate_ratio():
    got = fit(planted())
    assert got["status"] == "ok"
    term = got["terms"]["ct"]
    assert term["low"] <= math.exp(-0.105) <= term["high"], term
    assert term["irr"] < 1.0 and term["crosses_one"] is False
    assert got["exploratory"] is True


def test_depth_alone_is_not_reported_as_a_finding():
    """The failure this model exists to prevent: counts that rise only because the samples were read deeper.

    Here the rate per readable base is identical for every sample; only the exposure varies. A model without
    the offset would see counts rising with depth and, since depth correlates with Ct in real runs, report a
    Ct effect. With the offset there is nothing left to find, and the interval must say so.
    """
    rng = random.Random(11)
    rows = []
    for i in range(300):
        n_bases = rng.uniform(2000, 40000)                         # a twentyfold spread in effort
        this_ct = 20 + (n_bases / 40000) * 12                      # deeper samples also have lower Ct
        rows.append({"sample_id": f"S{i}", "callable_bases": n_bases, "ct": this_ct,
                     "isnv_count": poisson(rng, math.exp(-9.0) * n_bases)})
    got = fit(rows)
    term = got["terms"]["ct"]
    assert term["crosses_one"] is True, term                       # no effect, and the model agrees
    assert term["low"] < 1.0 < term["high"]


def test_overdispersion_is_detected_rather_than_assumed_away():
    loose = fit(planted(shape=2.0, seed=7))                        # a lot of sample-to-sample spread
    tight = fit(planted(shape=0.0, seed=7))                        # pure Poisson
    assert loose["dispersion"] > tight["dispersion"]
    assert loose["overdispersed"] is True
    assert loose["loglik"] >= loose["loglik_poisson"] - 1e-6       # the wider model fits at least as well


def test_two_covariates_are_fitted_together():
    rng = random.Random(3)
    rows = planted(n=400, seed=3)
    for r in rows:
        r["days"] = rng.uniform(0, 20)
    got = fit(rows, {"ct": lambda r: r.get("ct"), "days": lambda r: r.get("days")})
    assert got["status"] == "ok" and got["variables"] == 2
    assert got["terms"]["ct"]["crosses_one"] is False              # the planted effect survives
    assert got["terms"]["days"]["crosses_one"] is True             # the noise covariate does not


# ---------------------------------------------------------------- the refusals
def test_the_events_per_variable_gate_refuses_to_fit_noise():
    got = fit(planted(n=20))
    assert got["status"] == "insufficient"
    assert "events per variable" in got["need"] and "fitting noise" in got["need"]

    sparse_counts = [{"sample_id": f"S{i}", "isnv_count": 0, "callable_bases": 10000, "ct": 25.0}
                     for i in range(100)]
    sparse_counts[0]["isnv_count"] = 3
    got2 = fit(sparse_counts)
    assert got2["status"] == "insufficient"
    assert "3 event(s)" in got2["need"]


def test_a_sample_without_an_exposure_is_dropped_and_counted():
    rows = planted(n=200)
    for r in rows[:4]:
        r["callable_bases"] = 0
    for r in rows[4:7]:
        r["isnv_count"] = None
    for r in rows[7:9]:
        r["ct"] = None
    got = fit(rows)
    assert got["dropped"]["no exposure"] == 4
    assert got["dropped"]["no count"] == 3
    assert got["dropped"]["missing a covariate"] == 2
    assert got["n"] == len(rows) - 9


def test_the_model_is_about_a_rate_not_a_count():
    """Doubling every exposure with the same rate must not move the coefficients."""
    rows = planted(n=300, seed=23)
    doubled = [dict(r, callable_bases=r["callable_bases"] * 2,
                    isnv_count=r["isnv_count"]) for r in rows]
    a = fit(rows)["terms"]["ct"]["irr"]
    b = fit(doubled)["terms"]["ct"]["irr"]
    assert a == pytest.approx(b, rel=0.05)                         # the slope is per cycle, not per base


def test_the_likelihood_matches_a_hand_computed_poisson_case():
    """With dispersion zero the NB likelihood is the Poisson one, which can be checked by hand."""
    y, mu = [2], [3.0]
    expected = -3.0 + 2 * math.log(3.0) - math.log(2)
    assert B._nb_loglik(y, mu, 0.0) == pytest.approx(expected, abs=1e-12)
    # And adding dispersion lowers the likelihood of a perfectly Poisson observation.
    assert B._nb_loglik(y, mu, 0.5) < B._nb_loglik(y, mu, 0.0)
