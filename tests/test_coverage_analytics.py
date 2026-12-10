"""The surveillance-question analytics, each checked against a planted truth: a recovered value is the method's doing, not a lucky draw.

They show the methods do what they say when the assumptions hold. They do not show they work on real outbreaks."""
import math

import numpy as np
import pytest

from genosuv import cli, importation, kmerdist, linkage, samplingplan, signallag, superspread
from genosuv.metadata import read_tsv

RNG = np.random.default_rng(7)


def rand_genome(n=3000, seed=1):
    return "".join(np.random.default_rng(seed).choice(list("ACGT"), n))


def mutate(seq, positions):
    s = list(seq)
    for p in positions:
        s[p] = {"A": "C", "C": "G", "G": "T", "T": "A"}[s[p]]
    return "".join(s)


# ------------------------------------------------------------------ cluster rule-in / rule-out
def test_poisson_tails_match_closed_forms():
    assert linkage.poisson_upper(0, 3.0) == 1.0
    assert linkage.poisson_lower(0, 1.0) == pytest.approx(math.exp(-1))
    assert linkage.poisson_upper(2, 1.0) == pytest.approx(1 - math.exp(-1) * 2)


def _chain_set():
    base = rand_genome()
    aln = {"A": base, "B": mutate(base, [100]), "C": mutate(base, range(10, 3000, 50))}      # C is 60 changes from A
    dates = {"A": "2024-01-01", "B": "2024-01-04", "C": "2024-01-03"}
    for i in range(10):                                                                     # a diverse background
        aln[f"U{i}"] = mutate(base, range(i, 3000, 13))
        dates[f"U{i}"] = f"2024-0{1 + i % 9}-15"
    return aln, dates


def test_close_pair_supported_and_distant_pair_ruled_out():
    aln, dates = _chain_set()
    res = linkage.assess(aln, dates, rate=1e-3, slack_days=30)
    assert res["status"] == "ok"
    verdict = {frozenset((r["a"], r["b"])): r["verdict"] for r in res["pairs"]}
    assert verdict[frozenset("AB")] == "supported"
    assert frozenset("AC") not in verdict                                   # 60 changes in 3 days: ruled out, so not listed
    assert res["summary"]["ruled_out"] > 0


def test_low_diversity_set_gives_no_supported_pair():
    base = rand_genome()
    aln = {f"S{i}": mutate(base, [i]) for i in range(8)}                    # every pair differs by 2: closeness is the background
    dates = {k: f"2024-02-0{1 + i}" for i, k in enumerate(aln)}
    res = linkage.assess(aln, dates, rate=1e-3, slack_days=30)
    assert res["summary"]["supported"] == 0
    assert any("little diversity" in s for s in linkage.sentences(res))


def test_identical_genomes_a_year_apart_are_flagged_closer_than_clock():
    base = rand_genome()
    aln = {"A": base, "B": base, "C": mutate(base, range(0, 3000, 7)), "D": mutate(base, range(1, 3000, 5))}
    dates = {"A": "2023-01-01", "B": "2024-01-01", "C": "2023-06-01", "D": "2023-09-01"}
    res = linkage.assess(aln, dates, rate=5e-3, slack_days=0)
    assert any(r["verdict"] == "closer_than_clock" and {r["a"], r["b"]} == {"A", "B"} for r in res["pairs"])


def test_bad_settings_and_missing_dates_are_refused():
    aln = {"A": "ACGT" * 5, "B": "ACGT" * 5}
    assert "rate" in linkage.assess(aln, {}, rate=0)["status"]
    assert "at least 3" in linkage.assess(aln, {"A": "2024-01-01"}, rate=1e-3)["status"]


# ------------------------------------------------------------------ k-mer distance
def test_split_kmers_recover_planted_snps():
    a = rand_genome(4000, 3)
    b = mutate(a, [200, 900, 1700, 2600, 3500])                              # five SNPs, far apart
    res = kmerdist.pairwise({"a": a, "b": b}, k=15)
    row = res["pairs"][0]
    assert row["snps"] == 5
    assert row["shared_fraction"] > 0.95


def test_dense_snps_are_undercounted_and_the_shared_fraction_shows_it():
    a = rand_genome(4000, 4)
    b = mutate(a, range(10, 4000, 6))                                        # a SNP every 6 bases: flanks never match
    row = kmerdist.pairwise({"a": a, "b": b}, k=15)["pairs"][0]
    assert row["snps"] < 4000 / 6
    assert row["shared_fraction"] < 0.2


def test_kmer_bad_k_and_single_genome():
    assert "odd" in kmerdist.pairwise({"a": "ACGT" * 10, "b": "ACGT" * 10}, k=10)["status"]
    assert "at least 2" in kmerdist.pairwise({"a": "ACGT"})["status"]


# ------------------------------------------------------------------ superspreading
def _nb(m, k, n, seed=1):
    return np.random.default_rng(seed).negative_binomial(k, k / (k + m), n)


def test_planted_overdispersion_is_recovered():
    x = _nb(1.0, 0.2, 600)
    f = superspread.fit_nb(x)
    assert 0.1 < f["k"] < 0.4
    assert superspread.share_for(x) < 0.3                                    # a minority carries 80% of spread


def test_poisson_counts_show_no_overdispersion():
    x = np.random.default_rng(2).poisson(1.0, 600)
    k = superspread.fit_nb(x)["k"]
    assert k > 5                                                             # math.inf or a large value
    assert superspread.share_for(x) > 0.4


def test_offspring_counts_take_best_infector_and_ignore_unsampled():
    edges = [{"infector": "A", "infectee": "B", "probability": "0.9"}, {"infector": "C", "infectee": "B", "probability": "0.1"},
             {"infector": "unsampled", "infectee": "D", "probability": "1"}, {"infector": "B", "infectee": "E", "probability": "0.8"}]
    c = superspread.offspring_counts(edges)
    assert c["A"] == 1 and c["B"] == 1 and c["C"] == 0 and "unsampled" not in c
    assert superspread.offspring_counts(edges, min_probability=0.85)["B"] == 0          # the 0.8 edge from B is dropped


def test_few_cases_refused_and_interval_widens_with_fewer_cases():
    assert "at least" in superspread.analyse({str(i): 1 for i in range(5)})["status"]
    big = superspread.analyse({str(i): int(v) for i, v in enumerate(_nb(1.0, 0.3, 400))}, n_boot=200)
    small = superspread.analyse({str(i): int(v) for i, v in enumerate(_nb(1.0, 0.3, 40))}, n_boot=200)
    assert (small["R_hi"] - small["R_lo"]) > (big["R_hi"] - big["R_lo"])
    assert "fewer than 50" in small["reading"]


# ------------------------------------------------------------------ adaptive sampling
STRATA = [
    {"stratum": "A", "cases": 100, "sequenced": 20, "cases_prior": 100},
    {"stratum": "B", "cases": 100, "sequenced": 20, "cases_prior": 25},               # growing
    {"stratum": "C", "cases": 40, "sequenced": 0, "cases_prior": 40},                 # blind spot
    {"stratum": "D", "cases": 10, "sequenced": 10, "cases_prior": 10},                # fully sequenced
]


def test_plan_spends_exactly_the_capacity_and_never_exceeds_cases():
    res = samplingplan.plan(STRATA, 60)
    got = {r["stratum"]: r["allocate"] for r in res["rows"]}
    assert sum(got.values()) == 60
    assert got["D"] == 0
    for r in res["rows"]:
        assert r["allocate"] <= r["cases"] - r["sequenced"]


def test_plan_favours_growth_and_covers_blind_spots():
    got = {r["stratum"]: r for r in samplingplan.plan(STRATA, 60)["rows"]}
    assert got["B"]["allocate"] > got["A"]["allocate"]
    assert got["C"]["allocate"] >= 1 and "blind spot" in got["C"]["reason"]
    assert "growing" in got["B"]["reason"]


def test_fully_representative_plan_ignores_growth():
    got = {r["stratum"]: r["allocate"] for r in samplingplan.plan(STRATA, 40, random_share=1.0, min_blind=0)["rows"]}
    assert abs(got["A"] - got["B"]) <= 1


def test_plan_refuses_nothing_to_allocate_and_bad_settings():
    assert "nothing to allocate" in samplingplan.plan([{"stratum": "A", "cases": 5, "sequenced": 5}, {"stratum": "B", "cases": 3, "sequenced": 3}], 5)["status"]
    assert "capacity" in samplingplan.plan(STRATA, 0)["status"]


def test_chao1_and_coverage_match_hand_values():
    labels = ["a"] * 10 + ["b"] * 5 + ["c"] + ["d"] + ["e", "e"]            # n=19, S=5, f1=2, f2=1
    r = samplingplan.completeness(labels)
    n, s, f1, f2 = 19, 5, 2, 1
    assert r["chao1"] == pytest.approx(s + (n - 1) / n * f1 * (f1 - 1) / (2 * (f2 + 1)), abs=0.01)
    assert r["coverage"] == pytest.approx(1 - f1 / n * ((n - 1) * f1 / ((n - 1) * f1 + 2 * f2)), abs=1e-3)


def test_many_singletons_mean_low_coverage_and_many_unseen():
    many = samplingplan.completeness([f"L{i}" for i in range(30)])
    even = samplingplan.completeness(["a"] * 20 + ["b"] * 20)
    assert many["coverage"] < 0.2 and many["unseen_estimate"] > 50
    assert even["coverage"] > 0.95 and even["unseen_estimate"] == 0


def test_sequenced_share_has_a_wilson_interval():
    r = samplingplan.completeness(["a"] * 10 + ["b"] * 10, reported_cases=100)
    assert r["sequenced_share"] == 0.2 and r["sequenced_share_lo"] < 0.2 < r["sequenced_share_hi"]


# ------------------------------------------------------------------ importations
def _tree(multi=False):
    x = "(((X1:1,X2:1):1,(X3:1,X4:1):1):1,((X5:1,X6:1):1,(X7:1,X8:1):1):1)"
    y = "((Y1:1,Y2:1):1,(Y3:1,Y4:1):1)"
    y2 = "((Y5:1,Y6:1):1,(Y7:1,Y8:1):1)"
    if multi:                                    # two separate Y clades, each nested among X tips
        return f"(((X1:1,X2:1):1,({y}:1,(X3:1,X4:1):1):1):1,((X5:1,X6:1):1,({y2}:1,(X7:1,X8:1):1):1):1);"
    return f"({x}:1,({y}:1,(X9:1,X10:1):1):1);"


def _traits(tree):
    import re
    return {t: t[0] for t in re.findall(r"[XY]\d", tree)}


def test_one_introduction_clade_is_counted_once():
    t = _tree()
    r = importation.analyse(t, _traits(t), "Y", min_tips=2, min_posterior=0.6)
    assert r["status"] == "ok"
    s = r["summary"]
    assert s["introductions"] == 1 and s["largest_introduction"] == 4 and s["singletons"] == 0
    assert s["local_share"] == 1.0


def test_two_separate_clades_are_two_introductions():
    t = _tree(multi=True)
    r = importation.analyse(t, _traits(t), "Y", min_tips=2, min_posterior=0.6)
    assert r["summary"]["introductions"] == 2 and r["summary"]["largest_introduction"] == 4


def test_unresolved_root_is_reported_not_guessed():
    x = "(((X1:1,X2:1):1,(X3:1,X4:1):1):1,((X5:1,X6:1):1,(X7:1,X8:1):1):1)"
    y = "((Y1:1,Y2:1):1,(Y3:1,Y4:1):1)"
    t = f"({x}:1,{y}:1);"                         # the root sits between two equal halves: no place is clear
    r = importation.analyse(t, _traits(t), "Y", min_tips=2, min_posterior=0.6)
    assert r["summary"]["introductions"] == 0 and r["summary"]["entries_from_unresolved_parent"] == 1
    assert "unresolved" in r["summary"]["reading"]


def test_unknown_focal_place_is_refused():
    t = _tree()
    assert "not a place" in importation.analyse(t, _traits(t), "Z", min_tips=2)["status"]


# ------------------------------------------------------------------ signal lead
def _series(lag, n=90, seed=3, noise=0.15):
    rng = np.random.default_rng(seed)
    out = np.maximum(60 + np.cumsum(rng.normal(0, 6, n + lag)), 1)
    gen = out[:n] * (1 + rng.normal(0, noise, n))                           # genomic[t] follows outside[t - lag]
    outside = out[lag:lag + n] if lag else out[:n]
    return np.maximum(outside, 0), np.maximum(gen, 0)


def test_planted_lead_is_recovered_with_sign():
    base = np.maximum(60 + np.cumsum(np.random.default_rng(3).normal(0, 6, 100)), 1)
    outside = base[3:93]                                                     # outside at week t equals base[t+3]
    genomic = base[0:90] * (1 + np.random.default_rng(4).normal(0, 0.1, 90))   # genomic[t] = base[t]: the outside series is 3 weeks AHEAD
    r = signallag.lag_scan(outside, genomic, max_lag=6, permutations=499)
    assert r["summary"]["best_lag_weeks"] == 3 and r["summary"]["p_value"] < 0.05
    assert "LEADS" in r["summary"]["reading"]


def test_independent_series_are_not_significant():
    a = np.maximum(60 + np.cumsum(np.random.default_rng(11).normal(0, 6, 90)), 1)
    b = np.maximum(60 + np.cumsum(np.random.default_rng(12).normal(0, 6, 90)), 1)
    r = signallag.lag_scan(a, b, max_lag=6, permutations=499)
    assert r["summary"]["p_value"] > 0.05


def test_too_few_weeks_and_constant_series_refused():
    assert "at least" in signallag.lag_scan(np.arange(10.0), np.arange(10.0))["status"]
    assert "does not vary" in signallag.lag_scan(np.ones(60), np.arange(60.0), max_lag=3)["status"]


def test_weekly_aggregation_and_fill():
    import datetime as dt
    rows = [{"date": "2024-01-01", "v": "2"}, {"date": "2024-01-03", "v": "3"}, {"date": "2024-01-22", "v": "4"}, {"date": "bad", "v": "9"}]
    w = signallag.weekly(rows, "date", "v")
    assert w[dt.date(2024, 1, 1)] == 5 and w[dt.date(2024, 1, 22)] == 4
    x, y, weeks = signallag.align(w, w, "zero")
    assert len(weeks) == 4 and x[1] == 0
    assert len(signallag.align(w, w, "skip")[2]) == 2


# ------------------------------------------------------------------ the commands
def _tsv(path, rows):
    cols = list(rows[0])
    path.write_text("\n".join(["\t".join(cols)] + ["\t".join(str(r[c]) for c in cols) for r in rows]) + "\n", encoding="utf-8")


def test_command_epi_sampling_plan(tmp_path, capsys):
    _tsv(tmp_path / "s.tsv", STRATA)
    assert cli.main(["epi-sampling-plan", str(tmp_path / "s.tsv"), "--capacity", "30", "--outdir", str(tmp_path / "o")]) == 0
    rows = read_tsv(tmp_path / "o" / "sampling_plan.tsv")
    assert sum(int(r["allocate"]) for r in rows) == 30
    assert "blind spot" in capsys.readouterr().out


def test_command_cluster_link_end_to_end(tmp_path, capsys):
    aln, dates = _chain_set()
    (tmp_path / "a.fasta").write_text("".join(f">{k}\n{v}\n" for k, v in aln.items()), encoding="utf-8")
    _tsv(tmp_path / "t.tsv", [{"sample_id": k, "collection_date": v} for k, v in dates.items()])
    assert cli.main(["cluster-link", str(tmp_path / "a.fasta"), "--table", str(tmp_path / "t.tsv"), "--rate", "0.001", "--outdir", str(tmp_path / "o")]) == 0
    assert (tmp_path / "o" / "cluster_link_summary.tsv").exists()
    assert "ruled out" in capsys.readouterr().out


def test_command_superspread_and_completeness_and_kmer(tmp_path, capsys):
    counts = _nb(1.0, 0.3, 80)
    edges, nxt = [], 1000
    for i, n in enumerate(counts):
        for _ in range(int(n)):
            edges.append({"infector": f"c{i}", "infectee": f"x{nxt}", "probability": 0.9})
            nxt += 1
    _tsv(tmp_path / "e.tsv", edges or [{"infector": "a", "infectee": "b", "probability": 1}])
    assert cli.main(["transmission-superspread", str(tmp_path / "e.tsv"), "--bootstrap", "50", "--outdir", str(tmp_path / "o1")]) == 0
    assert (tmp_path / "o1" / "superspreading_summary.tsv").exists()
    _tsv(tmp_path / "t.tsv", [{"sample_id": f"s{i}", "lineage": f"L{i % 4}"} for i in range(20)])
    assert cli.main(["epi-completeness", str(tmp_path / "t.tsv"), "--outdir", str(tmp_path / "o2")]) == 0
    g = rand_genome(1500, 9)
    (tmp_path / "g.fasta").write_text(f">a\n{g}\n>b\n{mutate(g, [300, 900])}\n", encoding="utf-8")
    assert cli.main(["cluster-kmer", str(tmp_path / "g.fasta"), "--outdir", str(tmp_path / "o3")]) == 0
    assert read_tsv(tmp_path / "o3" / "kmer_distance_pairs.tsv")[0]["snps"] == "2"
