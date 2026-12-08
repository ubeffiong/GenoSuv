import json

import pytest

from genosuv import (assoc, audit, auspice, conservation, diversity, evolution, forecast, gpc, isnv, modeling, refs,
                     seqio, structure)


def test_bh_and_logistic_recover_effect():
    q = modeling.bh([0.01, 0.04, 0.03, 0.5])
    assert q[0] == pytest.approx(0.04) and all(0 <= x <= 1 for x in q)
    import random
    rnd = random.Random(1)
    X, y = [], []
    for _ in range(400):
        x = rnd.random() < 0.5
        X.append([1.0 if x else 0.0])
        y.append(1.0 if rnd.random() < (0.8 if x else 0.2) else 0.0)
    fit = modeling.logistic(X, y, ["x"])
    assert 8 < fit["x"]["odds_ratio"] < 30 and fit["x"]["p"] < 1e-6      # true OR = 16


def test_diversity_pi_tajima():
    aln = {"a": "AAAAAAAAAA", "b": "AAAAAAAAAT", "c": "AAAAAAAAAA", "d": "AAAAAAAAAA"}
    pi, used = diversity.pi_per_site(aln)
    assert used == 10 and pi == pytest.approx((1 - 6 / 12) / 10)       # one site with 3 A and 1 T -> 0.5
    D, S, cs = diversity.tajima_d(aln)
    assert S == 1 and cs == 10 and D == D
    assert diversity.site_pi(list("AAAA")) == 0.0
    assert diversity.site_pi(["A", "N", "N", "N"]) is None


def test_nj_and_rf():
    aln = {"a": "AAAAAAAAAAAA", "b": "AAAAAAAAAAAT", "c": "CCCCCCCCCCCC", "d": "CCCCCCCCCCCG",
           "e": "GGGGGGGGGGGG", "f": "GGGGGGGGGGGA"}
    ids, D = evolution.jc_matrix(aln)
    t = evolution.neighbor_joining(ids, D)
    assert sorted(t.leaves()) == sorted(ids)
    assert evolution.rf_distance(t, t)["normalised_rf"] == 0.0
    aln2 = dict(aln)
    aln2["a"], aln2["c"] = aln["c"], aln["a"]
    t2 = evolution.neighbor_joining(*evolution.jc_matrix(aln2))
    assert evolution.rf_distance(t, t2)["normalised_rf"] > 0
    assert t.newick().endswith(":0.000000")


def test_isnv_filters(tmp_path):
    from genosuv.simulate import _vcf
    _vcf(tmp_path / "s1.vcf", "chr", [(10, "A", "G", [540, 60], [270, 30], [270, 30]),     # real
                                      (20, "C", "T", [550, 50], [275, 48], [275, 2]),      # strand bias
                                      (30, "G", "A", [54, 6], [27, 3], [27, 3]),           # low depth
                                      (40, "T", "C", [100, 500], [50, 250], [50, 250])])   # major allele
    rows = isnv.call_vcf(tmp_path / "s1.vcf", "s1")
    alt = {r["pos"]: (r["status"], r["reason"]) for r in rows if r["alt"] != r["ref"]}
    assert alt[10][0] == "PASS"
    assert alt[20] == ("FILTERED", "strand_bias")
    assert alt[30] == ("FILTERED", "low_depth")
    assert alt[40][1].startswith("major_allele")
    # at a consensus-level variant the remaining REFERENCE reads are themselves a minor
    # allele: 100 of 600 reads at position 40 (previously invisible, because only ALT
    # alleles were reported)
    ref_minor = [r for r in rows if r["pos"] == 40 and r["alt"] == r["ref"]]
    assert ref_minor and ref_minor[0]["status"] == "PASS"
    assert ref_minor[0]["reason"] == "reference_supporting_minor_allele"
    summ = isnv.summarize({"s1": rows}, [{"sample_id": "s1", "ribavirin": "yes"}])
    assert summ[0]["n_isnv"] == 2 and summ[0]["ribavirin_exposed"] == "yes"


def test_refs_build_filters():
    ok = "ACGT" * 800
    seqs = {"AB1.1 virus": ok, "AB2.1": ok, "AB3.1": "ACGT" * 10, "AB4": ok[:-1] + "A", "AB5": ok}
    ann = {"AB1": {"lineage": "II"}, "AB2": {"lineage": "II"}, "AB3": {"lineage": "III"}, "AB4": {"lineage": "II"}}
    panel, rep = refs.build(seqs, ann)
    reasons = {r["accession"]: r["reason"] for r in rep}
    assert "AB1|II|S" in panel and reasons["AB2"] == "duplicate_sequence"
    assert reasons["AB3"].startswith("length") and reasons["AB5"] == "no_lineage_annotation"


def test_negatives_audit_without_ntc_is_labelled():
    rows = [{"sample_id": "1", "lab_id": "x", "result": "NEGATIVE", "onset_date": "2024-01-01",
             "collection_date": "2024-01-12"}]
    ms = [{"sample": "1", "total_reads": "1000000", "mapped_reads": "200000", "breadth_1X_r": "0.99", "breadth_10X_r": "0.9"}]
    out = audit.negatives_audit(rows, ms)
    assert out[0]["call"] == "LIKELY_MISSED_LASV"
    assert "no_negative_control_available" in out[0]["notes"] and "late_sample" in out[0]["notes"]
    out2 = audit.negatives_audit(rows, ms, ntc_ids=["N"])               # NTC missing from mapstats still unadjusted
    assert "no_negative_control_available" in out2[0]["notes"]


def test_negatives_audit_ntc_adjustment():
    rows = [{"sample_id": "1", "result": "NEGATIVE"}]
    ms = [{"sample": "1", "total_reads": "1000000", "mapped_reads": "100", "breadth_1X_r": "0.2", "breadth_10X_r": "0.0"},
          {"sample": "N", "total_reads": "1000000", "mapped_reads": "50", "breadth_1X_r": "0.2", "breadth_10X_r": "0.0"}]
    # signal present but only 2x the control: not a missed case, and not "no evidence" either
    assert audit.negatives_audit(rows, ms, ntc_ids=["N"])[0]["call"] == "SIGNAL_AT_CONTAMINATION_FLOOR"
    quiet = [{"sample": "1", "total_reads": "1000000", "mapped_reads": "0", "breadth_1X_r": "0.0", "breadth_10X_r": "0.0"},
             {"sample": "N", "total_reads": "1000000", "mapped_reads": "50", "breadth_1X_r": "0.2", "breadth_10X_r": "0.0"}]
    assert audit.negatives_audit(rows, quiet, ntc_ids=["N"])[0]["call"] == "NO_LASV_EVIDENCE"


def test_negatives_audit_clean_control_does_not_mute_every_negative():
    """Regression: a zero-read NTC used to make fold_over_ntc unavailable, so every negative
    was called NO_LASV_EVIDENCE - the audit reassured instead of reporting."""
    rows = [{"sample_id": "1", "result": "NEGATIVE"}]
    ms = [{"sample": "1", "total_reads": "1000000", "mapped_reads": "500000",
           "breadth_1X_r": "0.95", "breadth_10X_r": "0.9"},
          {"sample": "N", "total_reads": "1000000", "mapped_reads": "0", "breadth_1X_r": "0", "breadth_10X_r": "0"}]
    out = audit.negatives_audit(rows, ms, ntc_ids=["N"])[0]
    assert out["call"] == "LIKELY_MISSED_LASV"
    assert "negative_control_clean" in out["notes"]


def test_negatives_audit_index_hopping_floor():
    rows = [{"sample_id": "1", "result": "NEGATIVE"}]
    ms = [{"sample": "1", "total_reads": "1000", "mapped_reads": "10", "breadth_1X_r": "0.3", "breadth_10X_r": "0.0"}]
    out = audit.negatives_audit(rows, ms, hopping={"1": 0.05})[0]
    assert out["call"] == "SIGNAL_AT_CONTAMINATION_FLOOR" and "index_hopping" in out["notes"]


def test_forecast_declines_short_series_and_beats_baseline_flag():
    rows = [{"collection_date": f"2024-{m:02d}-05", "result": "POSITIVE"} for m in range(1, 5) for _ in range(3)]
    ev, fc = forecast.forecast(rows, 2)
    assert ev[0]["model"] == "NONE" and fc == []
    rows = [{"collection_date": f"{2023 + (m - 1) // 12}-{(m - 1) % 12 + 1:02d}-05", "result": "POSITIVE"}
            for m in range(1, 25) for _ in range(5 + (m % 4))]
    ev, fc = forecast.forecast(rows, 3)
    assert len(fc) == 3 and all(r["note"].startswith("EXPLORATORY") for r in fc)


def test_conservation_and_structure():
    import random
    rnd = random.Random(2)
    base = "".join(rnd.choice("ACGT") for _ in range(300))
    aln = {}
    for k in range(8):
        s = list(base)
        for i in range(0, 300, 7):
            if not (100 <= i < 140):
                s[i] = rnd.choice("ACGT")
        aln[f"s{k}"] = "".join(s)
    cands = conservation.annotate_coverage(conservation.candidates(aln, top=5, gc=(0.0, 1.0), tm=(0, 200)), aln)
    assert cands and all(c["frac_exact"] == 1.0 for c in cands)
    assert all(99 <= c["start"] - 1 and c["end"] <= 140 for c in cands)
    sites = [{"pos": 5, "frequency": 0.6}, {"pos": 9, "frequency": 0.1}]
    cx = structure.chimerax(sites, "#2", "B", 10, {20})
    assert "color #2/B:15 red" in cx and "color #2/B:19 yellow" in cx and "#2/B:30" in cx


def test_backtranslate_roundtrip_and_error():
    cds = {"a": "ATGAAATTT", "b": "ATGAAGTTT"}                       # M K F ; M K F
    aln = {"a": "MK-F", "b": "MK-F"}
    assert gpc.backtranslate(aln, cds)["a"] == "ATGAAA---TTT"
    with pytest.raises(ValueError):
        gpc.backtranslate({"a": "MKKK"}, {"a": "ATGAAATTT"})


def test_auspice_structure():
    aln = {"1|S": "AAAAAAAAAAAA", "2|S": "AAAAAAAAAAAT", "3|S": "CCCCCCCCCCCC", "4|S": "CCCCCCCCCCCG"}
    table = [{"sample_id": "1", "lineage": "II", "state": "Bauchi"}, {"sample_id": "3", "lineage": "III"}]
    doc = auspice.build(aln, table)
    assert doc["version"] == "v2" and doc["meta"]["colorings"][0]["key"] == "lineage"
    txt = json.dumps(doc)
    assert '"name": "1_S"' in txt and '"value": "II"' in txt


def test_variant_outcome_planted():
    import random
    rnd = random.Random(4)
    table, muts = [], []
    for i in range(120):
        carrier = i % 3 == 0
        dead = rnd.random() < (0.85 if carrier else 0.25)
        table.append({"sample_id": str(i), "result": "POSITIVE", "outcome": "Dead" if dead else "Alive",
                      "age": rnd.randint(1, 60), "ct_gpc": rnd.uniform(18, 30)})
        if carrier:
            muts.append({"sample": str(i), "pos": 200, "ref": "D", "alt": "N", "type": "sub"})
        if rnd.random() < 0.3:
            muts.append({"sample": str(i), "pos": 50, "ref": "A", "alt": "T", "type": "sub"})
    res = assoc.variant_outcome(muts, table)
    assert res[0]["variant"] == "D200N" and res[0]["fisher_q_bh"] < 0.01 and res[0]["adj_odds_ratio"] > 3


@pytest.mark.slow
def test_full_benchmark_on_simulated_truth(tmp_path):
    from genosuv.benchmark import run
    from genosuv.simulate import simulate
    simulate(tmp_path / "sim", seed=11)
    rows = run(tmp_path / "sim", tmp_path / "out")
    failed = [(r["analysis"], r["value"], r["criterion"]) for r in rows if not r["pass"]]
    assert not failed, failed


def test_interval_score_matches_hand_values():
    # inside the interval the score is the width; a miss adds 2/alpha times the miss
    assert forecast.interval_score(5, 3, 8, 0.1) == 5
    assert abs(forecast.interval_score(10, 3, 8, 0.1) - (5 + 20 * 2)) < 1e-9
    assert abs(forecast.interval_score(1, 3, 8, 0.5) - (5 + 4 * 2)) < 1e-9
    # a perfect median and zero-width intervals score zero
    assert forecast.weighted_interval_score(4, 4, {0.1: (4, 4), 0.5: (4, 4)}) == 0


def test_probabilistic_eval_is_calibrated_on_noise_and_deterministic():
    import random
    rnd = random.Random(7)
    counts = [max(0, round(20 + rnd.gauss(0, 4))) for _ in range(120)]
    a = forecast.probabilistic_eval(counts, horizon=1)
    assert a == forecast.probabilistic_eval(counts, horizon=1)                      # no hidden randomness
    by = {r["model"]: r for r in a}
    assert {"naive_last", "mean_last3", "exp_smoothing", "ensemble"} <= set(by)
    # on stationary noise the smoothed models' 90% interval should cover about 90% (loose, 100+ scores)
    assert 0.8 <= by["exp_smoothing"]["coverage_90"] <= 0.99
    assert by["naive_last"]["relative_wis"] == 1.0
    # forecasting noise from the last value is worse than from a smoothed level
    assert by["exp_smoothing"]["relative_wis"] < 1.0
    # short series: no scoring, and the reason is stated
    short = forecast.forecast_scores([{"collection_date": f"2024-{m:02d}-05", "result": "POSITIVE"} for m in range(1, 5)], 2)
    assert short and short[0]["model"] == "NONE" and "not scored" in short[0]["note"]
