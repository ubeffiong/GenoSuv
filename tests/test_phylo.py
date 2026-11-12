"""Temporal signal, Mantel, onset intervals and the BEAST input gate.

The clock tests use a simulated strict-clock tree whose rate and root date are known, so the
estimate is checked against truth rather than against the code's own output.
"""
from __future__ import annotations

import json
import random

import numpy as np
import pytest

from genosuv import cli, phylo

RATE, ROOT_YEAR = 5e-4, 2017.0


def _sim_clock_tree(dates: dict, rate: float = RATE, root_year: float = ROOT_YEAR, seed: int = 4) -> str:
    """Newick of a tree in which every branch length is (time elapsed) x rate, so root-to-tip
    distance is exactly rate x (sampling date - root year)."""
    rnd = random.Random(seed)

    def build(tips, parent_t):
        if len(tips) == 1:
            n, d = tips[0]
            return f"{n}:{(d - parent_t) * rate:.8f}"
        tips = tips[:]
        rnd.shuffle(tips)
        k = rnd.randint(1, len(tips) - 1)
        t = parent_t + (min(d for _, d in tips) - parent_t) * rnd.uniform(0.05, 0.95)
        parts = [build(tips[:k], t), build(tips[k:], t)]
        return "(" + ",".join(parts) + f"):{(t - parent_t) * rate:.8f}"      # the internal branch carries its time too

    items = list(dates.items())
    root_t = root_year
    a, b = items[: len(items) // 2], items[len(items) // 2:]
    return "(" + build(a, root_t) + "," + build(b, root_t) + ");"


def _iso(y: float) -> str:
    import datetime as dt
    year = int(y)
    day = int((y - year) * 365)
    return (dt.date(year, 1, 1) + dt.timedelta(days=day)).isoformat()


def _dataset(n=40, seed=2):
    rnd = random.Random(seed)
    num = {f"S{i}": rnd.uniform(2021.0, 2024.5) for i in range(n)}
    return num, {k: _iso(v) for k, v in num.items()}


# ---------------------------------------------------------------- dates and Newick
def test_decimal_year_known_values():
    y, approx = phylo.decimal_year("2020-07-01")
    assert abs(y - (2020 + 182 / 366)) < 1e-9 and not approx          # 2020 is a leap year
    y, approx = phylo.decimal_year("2023-06")
    assert approx and abs(y - (2023 + 165 / 365)) < 1e-9
    for bad in ("", "2023", "14/05/2023", "2023-13-01", "2023-02-30", None):
        assert phylo.decimal_year(bad) is None


def test_newick_parser_handles_labels_quotes_and_comments():
    root, nodes = phylo.parse_newick("((A|S:0.1,'B C|S':0.2)95.5/100:0.3,[note]D|S:0.4,E:0.5);")
    names = sorted(n.name for n in nodes if not n.children and n.name)
    assert names == ["A|S", "B C|S", "D|S", "E"]
    inner = [n for n in nodes if n.children and n.parent is not None][0]
    assert inner.name == "95.5/100" and abs(inner.length - 0.3) < 1e-12
    assert len(root.children) == 3                                      # IQ-TREE style unrooted trifurcation
    with pytest.raises(ValueError):
        phylo.parse_newick("(A,B")
    with pytest.raises(ValueError):
        phylo.parse_newick("A;")


# ---------------------------------------------------------------- clock signal
def test_clock_signal_recovers_the_true_rate_and_root_date():
    num, iso = _dataset()
    res = phylo.clock_signal(_sim_clock_tree(num), iso, permutations=99, seed=1)
    assert res["verdict"] == "TEMPORAL_SIGNAL" and res["r2"] > 0.99
    assert abs(res["rate_subs_per_site_per_year"] - RATE) / RATE < 0.05
    assert abs(res["tmrca_year"] - ROOT_YEAR) < 0.3
    assert res["p_randomisation"] <= 0.05 and res["n_tips"] == 40
    assert len(res["tips"]) == 40


def test_clock_signal_finds_the_root_even_when_the_tree_is_unrooted():
    """IQ-TREE trees are unrooted: the best root must be found, not assumed. The root's two edges
    are merged into one (exactly what unrooting does), so the root date is no longer in the tree."""
    num, iso = _dataset()
    root, nodes = phylo.parse_newick(_sim_clock_tree(num))
    a, b = root.children
    assert a.children, "simulated tree too small"
    merged = f"{_nwk(b)[:_nwk(b).rindex(':')]}:{a.length + b.length:.8f}"
    unrooted = "(" + ",".join([_nwk(c) for c in a.children] + [merged]) + ");"
    assert len(phylo.parse_newick(unrooted)[0].children) == len(a.children) + 1
    res = phylo.clock_signal(unrooted, iso, permutations=49, seed=1)
    assert res["verdict"] == "TEMPORAL_SIGNAL" and res["r2"] > 0.99
    assert abs(res["rate_subs_per_site_per_year"] - RATE) / RATE < 0.05
    assert abs(res["tmrca_year"] - ROOT_YEAR) < 0.3


def _nwk(n) -> str:
    if not n.children:
        return f"{n.name}:{n.length:.8f}"
    return "(" + ",".join(_nwk(c) for c in n.children) + f"):{n.length:.8f}"


def test_shuffled_dates_give_no_signal():
    """Same tree, dates assigned at random: the randomisation test must not call this signal."""
    num, iso = _dataset()
    keys = list(iso)
    vals = list(iso.values())
    random.Random(9).shuffle(vals)
    shuffled = dict(zip(keys, vals))
    res = phylo.clock_signal(_sim_clock_tree(num), shuffled, permutations=99, seed=1)
    assert res["verdict"] != "TEMPORAL_SIGNAL", res["p_randomisation"]
    assert res["p_randomisation"] > 0.05


def test_clock_signal_refuses_when_data_are_inadequate():
    num, iso = _dataset(n=6)
    assert phylo.clock_signal(_sim_clock_tree(num), iso)["verdict"] == "INSUFFICIENT_TIPS"
    num, _ = _dataset(n=12)
    same = {k: "2023-01-01" for k in num}
    assert phylo.clock_signal(_sim_clock_tree(num), same)["verdict"] == "NO_DATE_VARIATION"
    # references (3-field ids) and undated tips are left out
    num, iso = _dataset(n=14)
    iso.pop("S0")
    res = phylo.clock_signal(_sim_clock_tree(num), iso, min_tips=5)
    assert res["n_tips"] == 13 and res["n_tips_in_tree"] == 14


# ---------------------------------------------------------------- Mantel
def test_mantel_r_equals_the_plain_correlation_and_detects_structure():
    rnd = np.random.default_rng(3)
    x = rnd.uniform(0, 100, 30)
    A = np.abs(x[:, None] - x[None, :])
    B = A + rnd.normal(0, 5, A.shape)
    B = (B + B.T) / 2
    np.fill_diagonal(B, 0)
    res = phylo.mantel(A, B, permutations=199, seed=1)
    iu = np.triu_indices(30, 1)
    assert abs(res["r"] - round(float(np.corrcoef(A[iu], B[iu])[0, 1]), 4)) < 1e-9
    assert res["p_one_sided"] <= 0.01 and res["pairs"] == 30 * 29 // 2


def test_mantel_null_and_nan_handling():
    rnd = np.random.default_rng(5)
    n = 30
    A = rnd.uniform(0, 1, (n, n)); A = (A + A.T) / 2; np.fill_diagonal(A, 0)
    B = rnd.uniform(0, 1, (n, n)); B = (B + B.T) / 2; np.fill_diagonal(B, 0)
    res = phylo.mantel(A, B, permutations=199, seed=1)
    assert res["p_one_sided"] > 0.05
    A2 = A.copy(); A2[0, 1] = A2[1, 0] = np.nan                         # a pair that could not be compared drops out
    assert phylo.mantel(A2, B, permutations=19, seed=1)["pairs"] == n * (n - 1) // 2 - 1
    assert "note" in phylo.mantel(A[:3, :3], B[:3, :3])


def test_geo_matrix_with_and_without_coordinates():
    M, kind = phylo.geo_matrix(["Toro", "Toro", "Bauchi", ""])
    assert M[0, 1] == 0 and M[0, 2] == 1 and np.isnan(M[0, 3]) and "same place" in kind
    M, kind = phylo.geo_matrix(["Lagos", "Abuja"], {"Lagos": (6.5244, 3.3792), "Abuja": (9.0765, 7.3986)})
    assert 520 < M[0, 1] < 540 and "km" in kind                         # Lagos-Abuja is about 530 km
    M, _ = phylo.geo_matrix(["Lagos", "Nowhere"], {"Lagos": (6.5, 3.4)})
    assert np.isnan(M[0, 1])


def test_spearman_uses_average_ranks_for_ties():
    assert list(phylo._rank(np.array([10.0, 20.0, 20.0, 30.0]))) == [0.0, 1.5, 1.5, 3.0]


# ---------------------------------------------------------------- onset intervals
def test_onset_intervals_summarise_close_pairs_only():
    meta = {f"S{i}": {"onset_date": f"2023-03-{1 + i:02d}"} for i in range(10)}
    pairs = [{"a": f"S{i}", "b": f"S{i + 1}", "snps": 1, "usable": 1} for i in range(9)]
    pairs.append({"a": "S0", "b": "S9", "snps": 40, "usable": 1})       # too distant
    pairs.append({"a": "S0", "b": "S5", "snps": 1, "usable": 0})        # not comparable
    res = phylo.onset_intervals(pairs, meta, max_snps=5)
    assert res["pairs_with_onset"] == 9 and res["median_days"] == 1.0 and res["pct_within_21_days"] == 100.0
    assert "not a serial interval" in res["caveat"]
    assert "note" in phylo.onset_intervals(pairs[:3], meta, 5)
    approx_only = {k: {"onset_date": "2023-03"} for k in meta}          # month-only dates are not used
    assert phylo.onset_intervals(pairs, approx_only, 5)["pairs_with_onset"] == 0


# ---------------------------------------------------------------- BEAST gate
def test_beast_input_requires_dates_and_temporal_signal():
    aln = {f"S{i}|S": "ACGT" * 5 for i in range(12)}
    dates = {f"S{i}": f"2023-0{1 + i % 9}-15" for i in range(12)}
    dates["S3"] = "2023-04"                                              # month only: left out, never invented
    ok = {"verdict": "TEMPORAL_SIGNAL"}
    r = phylo.beast_input(aln, dates, ok, min_tips=10)
    assert r["ready"] and len(r["fasta"]) == 11 and all("|2023-" in k for k in r["fasta"])
    assert any("left out" in w for w in r["warnings"])
    r = phylo.beast_input(aln, dates, {"verdict": "NO_SIGNAL"}, min_tips=10)
    assert not r["ready"] and any("prior" in w for w in r["warnings"])
    assert phylo.beast_input(aln, dates, {"verdict": "NO_SIGNAL"}, min_tips=10, require_signal=False)["ready"]
    assert not phylo.beast_input(aln, dates, None)["ready"]
    assert not phylo.beast_input(aln, dates, ok, min_tips=50)["ready"]


# ---------------------------------------------------------------- CLI end to end
def test_clock_signal_and_beast_input_cli(tmp_path):
    num, iso = _dataset()
    (tmp_path / "t.nwk").write_text(_sim_clock_tree(num))
    table = "sample_id\tcollection_date\n" + "".join(f"{k}\t{v}\n" for k, v in iso.items())
    (tmp_path / "table.tsv").write_text(table)
    out = tmp_path / "clock"
    cli.main(["clock-signal", str(tmp_path / "t.nwk"), "--table", str(tmp_path / "table.tsv"),
              "--outdir", str(out), "--permutations", "49"])
    res = json.loads((out / "clock_signal.json").read_text())
    assert res["verdict"] == "TEMPORAL_SIGNAL"
    assert (out / "clock_tips.tsv").read_text().startswith("tip\tdate")
    from genosuv.seqio import write_fasta
    write_fasta({f"{k}|S": "ACGT" * 10 for k in iso}, tmp_path / "aln.fasta")
    rc = cli.main(["beast-input", str(tmp_path / "aln.fasta"), "--table", str(tmp_path / "table.tsv"),
                   "--clock", str(out / "clock_signal.json"), "--outdir", str(tmp_path / "beast")])
    assert not rc
    assert (tmp_path / "beast" / "beast_tip_dated.fasta").read_text().count(">") == 40
    # no signal -> refused, nothing written
    (out / "ns.json").write_text(json.dumps({"verdict": "NO_SIGNAL"}))
    rc = cli.main(["beast-input", str(tmp_path / "aln.fasta"), "--table", str(tmp_path / "table.tsv"),
                   "--clock", str(out / "ns.json"), "--outdir", str(tmp_path / "beast2")])
    assert rc == 1 and not (tmp_path / "beast2" / "beast_tip_dated.fasta").exists()
