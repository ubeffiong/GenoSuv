"""Which positions are likely to be unreadable, and the line between a prediction and a measurement.

This model exists to answer a question one step before the funnel does: not "this marker could not be read in
half the genomes", but "given what the reference looks like here, that was to be expected". The risk of such a
model is that its output starts being read as data, so the tests cover both halves:

* it recovers a planted dropout region and names the feature behind it;
* it refuses a segment with nothing to explain, rather than fitting the noise;
* its output is labelled a prediction everywhere it surfaces, and never replaces the observed share.

The feature helpers are tested against values anyone can check by counting.
"""
from __future__ import annotations

import random

import pytest

from genosuv import callrisk as K


def planted(seed=7, bad=(1800, 2200), length=4000, genomes=50, bin_size=50):
    """A reference with an AT-rich, homopolymer-prone stretch that sequences badly, and bins to match."""
    rng = random.Random(seed)
    ref = []
    for i in range(length):
        ref.append(("A" if rng.random() < 0.9 else "T") if bad[0] <= i < bad[1] else rng.choice("ACGT"))
    ref = "".join(ref)
    bins = []
    for start in range(1, length, bin_size):
        end = min(start + bin_size - 1, length)
        centre = (start + end) / 2
        in_bad = bad[0] <= centre < bad[1]
        at_edge = centre < 500 or centre > length - 500
        p = 0.3 if in_bad else (0.6 if at_edge else 0.97)
        called = sum(1 for _ in range(genomes) if rng.random() < p)
        bins.append({"start": start, "end": end, "called": called * (end - start + 1), "genomes": genomes})
    return ref, bins


# ---------------------------------------------------------------- the features, by hand
def test_gc_and_homopolymer_are_what_anyone_would_count():
    assert K.gc_fraction("GCGC") == 1.0
    assert K.gc_fraction("ATAT") == 0.0
    assert K.gc_fraction("GCAT") == 0.5
    assert K.gc_fraction("NNNN") == 0.0                            # nothing readable is not GC-poor
    assert K.gc_fraction("GCNN") == 1.0                            # Ns are left out, not counted as AT
    assert K.longest_homopolymer("AAATTGGGGC") == 4
    assert K.longest_homopolymer("ACGT") == 1
    assert K.longest_homopolymer("") == 0
    assert K.longest_homopolymer("NNNNN") == 0                     # a run of unknowns is not a homopolymer


def test_the_edge_flag_measures_distance_from_whichever_end_is_nearer():
    length = 10000
    assert K.features("", 1, 50, length)["near_edge"] == 1.0
    assert K.features("", 9950, 10000, length)["near_edge"] == 1.0
    assert K.features("", 5000, 5050, length)["near_edge"] == 0.0


# ---------------------------------------------------------------- simulate and recover
def test_a_planted_dropout_region_is_predicted_to_be_risky():
    ref, bins = planted()
    got = K.run({"reference": ref, "bins": bins})
    assert got["status"] == "ok"
    middle = [r for r in got["rows"] if 1800 <= r["start"] < 2200]
    clean = [r for r in got["rows"] if 900 <= r["start"] < 1500]
    assert middle and clean
    mean = lambda rows, key: sum(r[key] for r in rows) / len(rows)
    assert mean(middle, "predicted") < 0.6
    assert mean(clean, "predicted") > 0.85
    assert mean(middle, "predicted") < mean(clean, "predicted") - 0.3
    assert all(r["risk"] == "high" for r in middle if r["predicted"] < 0.5)


def test_the_feature_behind_the_dropout_is_named():
    ref, bins = planted()
    got = K.run({"reference": ref, "bins": bins})
    # The planted bad region is AT-rich, so callability should rise with GC in this run.
    assert got["coefficients"]["gc"]["coef"] > 0
    assert got["coefficients"]["near_edge"]["coef"] < 0            # and fall at the ends, as planted
    assert set(got["coefficients"]) == {"gc", "homopolymer", "near_edge"}


def test_the_predictions_track_what_happened_without_being_flat():
    """A model that predicts the overall rate everywhere scores well on error and explains nothing."""
    ref, bins = planted()
    got = K.run({"reference": ref, "bins": bins})
    cal = got["calibration"]
    assert cal["mean_absolute_error"] < 0.15
    assert abs(cal["mean_predicted"] - cal["mean_observed"]) < 0.05
    assert cal["prediction_spread"] > 0.3, cal                     # it says different things in different places


# ---------------------------------------------------------------- the refusals
def test_a_segment_everyone_read_has_nothing_to_explain():
    rng = random.Random(3)
    bins = [{"start": s, "end": s + 49, "called": 50 * 50, "genomes": 50} for s in range(1, 4000, 50)]
    got = K.run({"reference": "".join(rng.choice("ACGT") for _ in range(4000)), "bins": bins})
    assert got["status"] == "insufficient"
    assert "no variation in callability" in got["need"]
    assert "good position to be in" in got["need"]


def test_too_few_bins_is_refused():
    ref, bins = planted()
    got = K.run({"reference": ref, "bins": bins[:5]})
    assert got["status"] == "insufficient"
    assert "at least" in got["need"] and "bins" in got["need"]


def test_bins_with_no_genomes_behind_them_are_left_out():
    ref, bins = planted()
    for b in bins[:10]:
        b["genomes"] = 0
    got = K.run({"reference": ref, "bins": bins})
    assert got["status"] == "ok"
    assert got["bins"] == len(bins) - 10


def test_everything_it_returns_is_marked_exploratory():
    ref, bins = planted()
    assert K.run({"reference": ref, "bins": bins})["exploratory"] is True
    assert K.run({"reference": ref, "bins": bins[:3]})["exploratory"] is True


def test_the_observed_share_is_kept_beside_every_prediction():
    """The prediction is a hint. The thing that happened must stay on the row, to be read instead."""
    ref, bins = planted()
    got = K.run({"reference": ref, "bins": bins})
    for row in got["rows"]:
        assert 0.0 <= row["observed"] <= 1.0
        assert 0.0 <= row["predicted"] <= 1.0
        assert row["risk"] in ("low", "medium", "high")
        assert {"start", "end", "observed", "predicted", "risk"} <= set(row)


# ---------------------------------------------------------------- the panel
def test_the_panel_refuses_a_run_whose_coverage_is_uniform(tmp_path):
    """The shipped fixture's genomes are complete everywhere, so there is nothing to explain, and it says so."""
    import sys
    from pathlib import Path as _P
    sys.path.insert(0, str(_P(__file__).parent))
    import dashrun
    from genosuv import dashboard
    fx = dashrun.make_results(tmp_path)
    panels = {pid: p for pk in dashboard.build(fx["results"], kind="alignment", generated="2026-01-01 00:00")["packs"]
              for pid, p in pk["panels"].items()}
    panel = panels["al_callrisk"]
    assert panel["status"] == "insufficient"
    assert "no variation in callability" in panel["need"]


def test_the_panel_finds_a_planted_dropout_in_the_alignment(tmp_path):
    """Mask one stretch in most genomes and the model should point at it, with the observed share beside it."""
    import sys
    from pathlib import Path as _P
    sys.path.insert(0, str(_P(__file__).parent))
    import dashrun
    from genosuv import dashboard
    from genosuv.seqio import read_fasta, write_fasta
    fx = dashrun.make_results(tmp_path)
    rng = random.Random(5)
    masked_any = False
    for path in _P(fx["results"]).glob("07_phylo/*.aln.fasta"):
        seqs = read_fasta(str(path))
        names = [n for n in seqs if not n.startswith("REF")]
        if len(names) < 10:
            continue
        length = len(next(iter(seqs.values())))
        lo, hi = int(length * 0.45), int(length * 0.55)
        for name in names:
            if rng.random() < 0.8:                                 # most genomes lose the same stretch
                s = seqs[name]
                seqs[name] = s[:lo] + "N" * (hi - lo) + s[hi:]
        write_fasta(seqs, str(path))
        masked_any = True
    assert masked_any, "the fixture should hold an alignment to mask"
    panels = {pid: p for pk in dashboard.build(fx["results"], kind="alignment", generated="2026-01-01 00:00")["packs"]
              for pid, p in pk["panels"].items()}
    panel = panels["al_callrisk"]
    assert panel["status"] == "ok", panel.get("need")
    assert panel["segments"], "the fit should cover at least one segment"
    rows = panel["segments"][0]["rows"]
    middle = [r for r in rows if 0.44 < (r["start"] / max(x["end"] for x in rows)) < 0.56]
    assert middle, "the masked stretch should appear in the bins"
    assert min(r["observed"] for r in middle) < 0.5                # what actually happened is on the row
    assert "never a reason to discount what was actually read" in panel["note"]
    assert "Exploratory" in panel["note"]
    worst_cols = panel["worst"]["columns"]
    assert "Observed % read" in worst_cols and "Predicted % read" in worst_cols
