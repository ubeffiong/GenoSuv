"""Known-value tests: statistics checked against worked examples, not against our own output.

The audit's point was that the benchmark is circular - the simulator and the analyses share
assumptions - so these tests pin the arithmetic to values that can be derived by hand or from
a textbook, independently of GenoSuv.
"""
from __future__ import annotations

import math

from genosuv import dnds, stats


# ---------------------------------------------------------------- Nei-Gojobori site counting
def test_synonymous_site_counts_match_nei_gojobori():
    """TTT (Phe): of the 9 single-base changes, only TTC keeps Phe -> 1/3 synonymous sites.
    ATG (Met) and TGG (Trp) have no synonymous change at all -> 0 of 3."""
    s, n = dnds._sites("TTT")
    assert round(s, 6) == round(1 / 3, 6) and round(n, 6) == round(8 / 3, 6)
    assert dnds._sites("ATG") == (0.0, 3.0)
    assert dnds._sites("TGG") == (0.0, 3.0)
    # GTT (Val): every third-position change stays Val -> exactly 1 synonymous site
    s, n = dnds._sites("GTT")
    assert round(s, 6) == 1.0 and round(n, 6) == 2.0


def test_pairwise_differences_are_classified_correctly():
    syn = dnds.pair_dnds("TTTGTT", "TTCGTT")          # Phe->Phe: synonymous only
    assert syn["syn_diffs"] == 1.0 and syn["nonsyn_diffs"] == 0.0
    non = dnds.pair_dnds("TTTGTT", "TTAGTT")          # Phe->Leu: nonsynonymous only
    assert non["nonsyn_diffs"] == 1.0 and non["syn_diffs"] == 0.0


def test_two_difference_codon_is_averaged_over_pathways():
    """TTT (Phe) -> GTA (Val): both pathways give 1 nonsynonymous + 1 of the other kind,
    so the counts are averaged rather than taken from one arbitrary order."""
    s, n = dnds._pathway_diffs("TTT", "GTA")
    assert round(s + n, 6) == 2.0 and n >= 1.0


def test_identical_sequences_have_no_differences():
    r = dnds.pair_dnds("ATGGTTTTTAAA", "ATGGTTTTTAAA")
    assert r["syn_diffs"] == 0.0 and r["nonsyn_diffs"] == 0.0 and r["dn_ds"] == ""


def test_saturated_pair_reports_nothing_rather_than_a_number():
    """A pair whose synonymous divergence is at or beyond the Jukes-Cantor limit cannot have
    a corrected distance; reporting one would be an invented number."""
    r = dnds.pair_dnds("TTTGTTAAA", "TTCGTCAAG")
    assert r["dn_ds"] == "" or r["dS"] == ""


# ---------------------------------------------------------------- Mann-Whitney
def test_mann_whitney_matches_a_hand_computed_example():
    """a = [1,2,3,4], b = [5,6,7,8]: complete separation, so U = 0 and the rank sum of a is
    1+2+3+4 = 10."""
    r = stats.mann_whitney([1, 2, 3, 4], [5, 6, 7, 8])
    assert r["U"] == 0.0 and r["n1"] == 4 and r["n2"] == 4
    assert 0 < r["p"] < 0.05
    # symmetry: swapping the groups gives the same two-sided p
    assert abs(stats.mann_whitney([5, 6, 7, 8], [1, 2, 3, 4])["p"] - r["p"]) < 1e-12


def test_mann_whitney_identical_groups_are_not_significant():
    r = stats.mann_whitney([1, 2, 3, 4, 5], [1, 2, 3, 4, 5])
    assert r["p"] > 0.9


# ---------------------------------------------------------------- Fisher exact
def test_fisher_matches_the_tea_tasting_table():
    """Fisher's own 2x2: [[3,1],[1,3]] gives a two-sided p of 0.4857 (exact: 17/35)."""
    r = stats.fisher_exact(3, 1, 1, 3)
    assert abs(r["p"] - 17 / 35) < 1e-9


def test_fisher_is_symmetric_under_transposition():
    assert abs(stats.fisher_exact(3, 1, 1, 3)["p"] - stats.fisher_exact(1, 3, 3, 1)["p"]) < 1e-12


# ---------------------------------------------------------------- Wilson interval
def test_wilson_interval_matches_the_published_value():
    """15 of 20, z = 1.96: centre (p + z^2/2n)/(1 + z^2/n) = 0.70973, half-width
    z*sqrt(p(1-p)/n + z^2/4n^2)/(1 + z^2/n) = 0.17842, so the interval is (0.5313, 0.8881).
    (An earlier version of this test asserted (0.5445, 0.8752), which is not the Wilson
    interval; the implementation was right and the test was wrong.)"""
    lo, hi = stats.wilson(15, 20)
    assert abs(lo - 0.5313) < 0.0005 and abs(hi - 0.8881) < 0.0005


# ---------------------------------------------------------------- Tajima's D
def test_tajima_d_is_zero_for_the_neutral_expectation():
    """D = (pi - S/a1) / sqrt(var). Constructing an alignment whose pi equals S/a1 must give
    D = 0: with n = 4 (a1 = 1 + 1/2 + 1/3 = 11/6) and S = 1 segregating site shared by two of
    the four sequences, pi = 2*2/(4*3) * ... -> computed below from the same definition."""
    from genosuv import diversity
    aln = {"a": "AAAA", "b": "AAAA", "c": "CAAA", "d": "CAAA"}
    D, S, used = diversity.tajima_d(aln, list(aln))
    assert S == 1 and used == 4
    # pi for one site with 2:2 split over n=4 is 1 - (2*1 + 2*1)/(4*3) = 2/3
    # theta_W = S/a1 = 1/(11/6) = 6/11; D has the same sign as pi - theta_W
    assert D == D and D > 0          # 2/3 > 6/11, so D is positive
    # Hand value: a1=11/6, a2=49/36, b1=5/9, b2=23/54 -> c1=1/99, c2=0.012703, e1=0.0055096,
    # e2=0.0026901; Var = e1*S = 0.0055096; D = (2/3 - 6/11)/sqrt(Var) = 1.633
    assert abs(D - 1.633) < 0.01
    aln2 = {"a": "AAAA", "b": "AAAA", "c": "AAAA", "d": "CAAA"}
    D2, S2, _ = diversity.tajima_d(aln2, list(aln2))
    # a singleton gives pi = 1/2 < 6/11, so D turns negative
    assert S2 == 1 and D2 < 0
    assert abs(D2 - (-0.6124)) < 0.01      # (0.5 - 6/11) / 0.074227


def test_tajima_d_needs_four_sequences_and_a_segregating_site():
    from genosuv import diversity
    D, S, _ = diversity.tajima_d({"a": "AAAA", "b": "AAAA", "c": "AAAA"}, ["a", "b", "c"])
    assert D != D                      # NaN: n < 4
    D, S, _ = diversity.tajima_d({k: "AAAA" for k in "abcd"}, list("abcd"))
    assert S == 0 and D != D           # NaN: no segregating site


# ---------------------------------------------------------------- Firth logistic
def test_firth_is_finite_under_complete_separation():
    """Maximum likelihood gives an infinite coefficient here; Firth's penalty must not."""
    from genosuv import modeling
    X = [[0.0]] * 5 + [[1.0]] * 5
    y = [0.0] * 5 + [1.0] * 5
    fit = modeling.firth(X, y, ["x"])
    assert fit["_converged"]
    assert math.isfinite(fit["x"]["coef"]) and fit["x"]["coef"] > 0


def test_firth_agrees_with_plain_logistic_when_data_are_well_behaved():
    """With plenty of overlap the penalty is negligible, so Firth and the unpenalised fit
    must agree closely: a large discrepancy means one of them is wrong."""
    from genosuv import modeling
    # x = 0: 6 of 20 positive; x = 1: 14 of 20 positive. Both cells are populated, so there is
    # no separation (the earlier data had x = 0 never positive - quasi-separation, where the
    # two estimators legitimately differ a lot: Firth 4.3 against a ridge fit of 10.5).
    X = [[0.0]] * 20 + [[1.0]] * 20
    y = [1.0] * 6 + [0.0] * 14 + [1.0] * 14 + [0.0] * 6
    f = modeling.firth(X, y, ["x"])["x"]["coef"]
    g = modeling.logistic(X, y, ["x"])["x"]["coef"]
    ml = math.log((14 / 6) / (6 / 14))             # unpenalised MLE of the log odds ratio = 1.695
    assert abs(g - ml) < 0.3 and abs(f - ml) < 0.3 and abs(f - g) < 0.3


def test_benjamini_hochberg_matches_a_hand_computed_example():
    from genosuv import modeling
    q = modeling.bh([0.01, 0.02, 0.03, 0.04, 0.05])
    # q_i = min over j>=i of p_j * m / j, enforced monotone: here 0.05 for every value
    assert all(abs(x - 0.05) < 1e-12 for x in q)
    q2 = modeling.bh([0.001, 0.5])
    assert abs(q2[0] - 0.002) < 1e-12 and abs(q2[1] - 0.5) < 1e-12
