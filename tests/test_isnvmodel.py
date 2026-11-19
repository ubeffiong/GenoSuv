"""The floor under a minority variant, and whether a sample holds one infection or two.

A fixed 3% cut-off is a convention. In a deeply sequenced run it throws away real variants; in a noisy one it
lets artefacts through. Both failures land on drug-target sites, where a minority variant is the earliest
thing worth noticing, so the floor is worth deriving rather than assuming — and worth refusing to derive when
the controls cannot support it.

The tests plant a known background rate in control libraries and ask for it back; plant a known mixture and
ask whether it is seen; and check the two refusals that keep the models honest: too few controls leaves the
convention standing, and too few sites leaves the mixture unjudged.
"""
from __future__ import annotations

import random

import pytest

from genosuv import isnvmodel as M


def controls(n_controls=4, sites=300, depth=2000, ct_rate=0.004, other_rate=0.0005, seed=5):
    """Control libraries whose non-reference reads follow a planted per-class background rate."""
    rng = random.Random(seed)
    rows = []
    for s in range(n_controls):
        for i in range(sites):
            ref, alt = ("C", "T") if i % 3 == 0 else ("A", "G")
            rate = ct_rate if (ref, alt) == ("C", "T") else other_rate
            rows.append({"sample": f"NTC{s}", "ref": ref, "alt": alt, "depth": depth,
                         "alt_reads": sum(1 for _ in range(depth) if rng.random() < rate)})
    return rows


# ---------------------------------------------------------------- A3, the floor
def test_the_planted_background_rate_comes_back_per_class():
    got = M.error_rates(controls())
    assert got["status"] == "ok"
    assert got["classes"]["C>T"]["rate"] == pytest.approx(0.004, rel=0.3)
    assert got["classes"]["A>G"]["rate"] == pytest.approx(0.0005, rel=0.6)
    assert got["worst_class"] == "C>T"                             # the noisiest class is named
    assert got["classes"]["C>T"]["rate"] > got["classes"]["A>G"]["rate"] * 3


def test_a_class_with_no_errors_still_gets_an_upper_bound():
    """A clean class is not a certainty: the Jeffreys prior keeps its bound above zero."""
    clean = [{"sample": f"NTC{s}", "ref": "A", "alt": "G", "depth": 5000, "alt_reads": 0} for s in range(4)]
    got = M.error_rates(clean)
    assert got["status"] == "ok"
    assert got["classes"]["A>G"]["rate"] > 0
    assert got["classes"]["A>G"]["upper99"] > got["classes"]["A>G"]["rate"]


def test_too_few_controls_leaves_the_convention_standing():
    got = M.error_rates(controls(n_controls=2))
    assert got["status"] == "insufficient"
    assert got["floor"] == M.DEFAULT_FLOOR
    assert got["source"] == "convention"
    assert "fixed 3% floor stands" in got["need"]
    thin = M.error_rates(controls(n_controls=4, sites=2, depth=100))
    assert thin["status"] == "insufficient" and thin["source"] == "convention"


def test_a_noisy_laboratory_raises_the_floor_above_the_convention():
    got = M.error_rates(controls(ct_rate=0.06, other_rate=0.05, depth=3000))
    assert got["status"] == "ok"
    assert got["floor"] > M.DEFAULT_FLOOR
    assert got["source"] == "controls"


def test_a_quiet_laboratory_does_not_lower_the_floor_below_the_convention():
    """A data-driven floor may raise the bar; dropping it below the convention needs more than quiet controls."""
    got = M.error_rates(controls(ct_rate=0.0001, other_rate=0.0001, depth=5000))
    assert got["status"] == "ok"
    assert got["floor"] == M.DEFAULT_FLOOR and got["source"] == "convention"


def test_the_site_test_is_the_binomial_anyone_would_compute():
    assert M.site_pvalue(0, 1000, 0.01) == 1.0
    assert M.site_pvalue(5, 100, 0.5) > 0.9                        # five of a hundred at a coin flip is not news
    assert M.site_pvalue(60, 100, 0.01) < 1e-9                     # sixty at 1% background is
    assert M.site_pvalue(1, 0, 0.01) == 1.0


def test_sites_are_tested_against_their_own_class_and_adjusted_together():
    model = M.error_rates(controls())
    rows = [{"chrom": "S", "pos": 100 + i, "ref": "C", "alt": "T", "depth": 2000,
             "alt_reads": 8 if i else 300, "alt_freq": (0.004 if i else 0.15)} for i in range(50)]
    got = M.score_sites(rows, model)
    assert got["rows"][0]["above_background"] is True              # the planted real variant
    assert got["kept"] == 1                                        # and nothing else survives the adjustment
    assert all("q" in r and r["substitution"] == "C>T" for r in got["rows"])
    assert got["rows"][1]["background"] == pytest.approx(model["classes"]["C>T"]["rate"], abs=1e-6)


# ---------------------------------------------------------------- A4, one infection or two
def test_a_single_infection_is_not_called_a_mixture():
    rng = random.Random(3)
    freqs = [min(0.95, max(0.005, rng.gauss(0.02, 0.01))) for _ in range(60)]
    got = M.mixture(freqs)
    assert got["status"] == "ok" and got["mixed"] is False
    assert got["minor_fraction"] is None


def test_a_planted_mixture_is_found_with_about_the_right_fraction():
    rng = random.Random(5)
    freqs = ([min(0.95, max(0.005, rng.gauss(0.20, 0.03))) for _ in range(30)]
             + [min(0.95, max(0.005, rng.gauss(0.02, 0.01))) for _ in range(30)])
    got = M.mixture(freqs)
    assert got["mixed"] is True
    assert got["minor_fraction"] == pytest.approx(0.20, abs=0.07)
    assert got["evidence"] > 2.0                                   # BIC improvement, not a rounding difference


def test_too_few_sites_is_refused_rather_than_guessed():
    got = M.mixture([0.2, 0.21, 0.19])
    assert got["status"] == "insufficient"
    assert "at least" in got["need"] and "one shape from two" in got["need"]


def test_minority_alleles_shared_with_a_plate_neighbour_are_flagged_as_contamination_first():
    sites = {"A": {("S", 10, "T"), ("S", 20, "G"), ("S", 30, "C"), ("S", 40, "A"), ("S", 50, "T"), ("S", 60, "G")},
             "B": {("S", 10, "T"), ("S", 20, "G"), ("S", 30, "C"), ("S", 40, "A"), ("S", 50, "T")},
             "C": {("S", 99, "T")}}
    got = M.shared_with_neighbours("A", sites, ["B", "C"])
    assert got["flag"] is True and got["with"] == "B"
    assert got["share"] > 0.5
    alone = M.shared_with_neighbours("A", sites, ["C"])
    assert alone["flag"] is False


def test_contamination_is_preferred_over_mixture_when_both_fit():
    """The same spectrum fits both stories; the cheaper one to check is named first."""
    rng = random.Random(9)
    shared = [("S", 100 + i, "T") for i in range(40)]
    rows = [{"chrom": c, "pos": p, "alt": a, "ref": "C", "depth": 2000,
             "alt_reads": int(2000 * 0.2), "alt_freq": min(0.9, max(0.01, rng.gauss(0.2, 0.02)))}
            for c, p, a in shared]
    got = M.run({"controls": controls(), "samples": {"A": rows, "B": rows},
                 "neighbours": {"A": ["B"], "B": ["A"]}}, {})
    a = next(s for s in got["samples"] if s["sample"] == "A")
    assert a["contamination"]["flag"] is True
    assert a["flag"] == "possible contamination"


def test_nothing_is_excluded_only_flagged():
    rng = random.Random(11)
    rows = [{"chrom": "S", "pos": 100 + i, "ref": "C", "alt": "T", "depth": 2000,
             "alt_reads": int(2000 * 0.2), "alt_freq": min(0.9, max(0.01, rng.gauss(0.2, 0.02)))} for i in range(40)]
    got = M.run({"controls": controls(), "samples": {"A": rows}, "neighbours": {}}, {})
    a = got["samples"][0]
    assert a["sites"] == 40                                        # every site is still counted
    assert a["flag"] in ("", "possible mixture", "possible contamination")
    assert got["exploratory"] is True
    assert got["error_model"]["status"] in ("ok", "insufficient")


def test_without_controls_the_run_falls_back_to_the_convention_and_says_so():
    rng = random.Random(13)
    rows = [{"chrom": "S", "pos": 100 + i, "ref": "C", "alt": "T", "depth": 2000,
             "alt_reads": 80, "alt_freq": rng.uniform(0.01, 0.1)} for i in range(40)]
    got = M.run({"controls": [], "samples": {"A": rows}, "neighbours": {}}, {})
    assert got["error_model"]["status"] == "insufficient"
    assert got["error_model"]["source"] == "convention"
    assert got["samples"][0]["above_background"] == sum(1 for r in rows if r["alt_freq"] >= M.DEFAULT_FLOOR)


def test_a_noise_band_split_in_two_is_not_a_mixture():
    """Two components always fit a noise band slightly better by halving it; that is not a second strain."""
    rng = random.Random(3)
    freqs = [min(0.95, max(0.005, rng.gauss(0.02, 0.01))) for _ in range(60)]
    got = M.mixture(freqs)
    assert got["mixed"] is False
    assert got["evidence"] > 0                                     # the fit did improve
    assert got["candidate_fraction"] < M.MIN_MINOR_FRACTION        # it just improved in the wrong place
    assert "not far enough above the noise band" in got["why"]


def test_the_separation_rule_is_stated_as_a_threshold_not_a_hunch():
    assert 0 < M.MIN_MINOR_FRACTION < 0.5
    assert M.MIN_SEPARATION >= 2.0
    rng = random.Random(17)
    # A second strain at 30% against a 2% noise band clears both tests.
    freqs = ([min(0.95, max(0.005, rng.gauss(0.30, 0.03))) for _ in range(30)]
             + [min(0.95, max(0.005, rng.gauss(0.02, 0.01))) for _ in range(30)])
    got = M.mixture(freqs)
    assert got["mixed"] is True and got["minor_fraction"] == pytest.approx(0.30, abs=0.08)
    assert got["why"] == ""
