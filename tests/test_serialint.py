"""C8 serial-interval proxy: planted recovery, a null with no link, and the gates."""
import datetime as dt

import numpy as np

from genosuv import serialint as SI

START = dt.date(2024, 1, 1).toordinal()


def _gamma_days(rng, mean, sd, n):
    k, th = (mean / sd) ** 2, sd * sd / mean
    return np.rint(rng.gamma(k, th, n)).astype(int)


def _world(rng, dyads, mean=10.0, sd=4.0, singles=60, linked=True, span=300):
    """Index/secondary dyads 0 SNPs apart, plus unrelated singles. Everyone else is 40 SNPs away."""
    rows, snps, n = [], {}, 0
    ids = []

    def add(day):
        nonlocal n
        n += 1
        pid = f"P{n:04d}"
        rows.append({"sample_id": pid, "onset_date": dt.date.fromordinal(START + int(day)).isoformat()})
        ids.append(pid)
        return pid

    gaps = _gamma_days(rng, mean, sd, dyads)
    pairs = []
    for g in gaps:
        a = rng.integers(0, span)
        pa = add(a)
        pb = add(a + g if linked else rng.integers(0, span))
        pairs.append((pa, pb))
    for _ in range(singles):
        add(rng.integers(0, span))
    close = set(pairs)
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            snps[(ids[i], ids[j])] = 0 if (ids[i], ids[j]) in close else 40
    return rows, snps


def test_planted_gamma_is_recovered_and_is_deterministic():
    rng = np.random.default_rng(3)
    rows, snps = _world(rng, 80, mean=10.0, sd=4.0)
    a = SI.run({"rows": rows, "distances": snps}, {"boot": 60, "perms": 199})
    assert a["status"] == "ok"
    assert abs(a["estimates"]["mean_days"] - 10.0) < 2.0
    assert abs(a["estimates"]["sd_days"] - 4.0) < 2.0
    assert a["estimates"]["linked_share"] > 0.7
    assert a["tests"]["p_close_pairs_closer_than_chance"] < 0.05
    assert a["separated_from_chance"] is True
    lo, hi = a["intervals"]["mean"]
    assert lo <= a["estimates"]["mean_days"] <= hi
    b = SI.run({"rows": rows, "distances": snps}, {"boot": 60, "perms": 199})
    assert a == b


def test_no_link_is_not_called_separated():
    rng = np.random.default_rng(5)
    rows, snps = _world(rng, 80, linked=False, span=400)
    r = SI.run({"rows": rows, "distances": snps}, {"boot": 40, "perms": 199})
    assert r["status"] == "ok"
    assert r["separated_from_chance"] is False
    assert r["suggest_replacing_default"] is False


def test_gates_say_what_to_add():
    rng = np.random.default_rng(1)
    rows, snps = _world(rng, 10)
    r = SI.run({"rows": rows, "distances": snps})
    assert r["status"] == "insufficient" and "at least 30" in r["need"]
    assert SI.run({"rows": [], "distances": {}})["status"] == "not_assessed"
    assert SI.run({"rows": rows, "distances": {}})["status"] == "not_assessed"
    nodate = [{"sample_id": x["sample_id"]} for x in rows]
    assert SI.run({"rows": nodate, "distances": snps})["status"] == "not_assessed"
    dup = rows + rows[:1]
    assert "duplicates" in SI.run({"rows": dup, "distances": snps})["need"]


def test_discretised_gamma_sums_to_one_and_matches_mean():
    p = SI.discretised_gamma(10.0, 4.0)
    assert abs(p.sum() - 1) < 1e-9
    assert abs(float((np.arange(p.size) * p).sum()) - 10.0) < 0.2


def test_bdsky_prepare_refuses_then_summarises(tmp_path):
    from genosuv import bdsky
    aln = {f"S{i}": "ACGT" for i in range(25)}
    dates = {f"S{i}": f"2024-{1 + i // 3:02d}-{1 + i % 28:02d}" for i in range(25)}
    prep = bdsky.prepare(aln, dates)
    assert prep["ready"] and prep["trait"].startswith("S0=2024.")
    assert bdsky.write_prepared(prep, tmp_path)["status"] == "ready"
    short = bdsky.prepare({k: "ACGT" for k in list(aln)[:5]}, dates)
    assert bdsky.write_prepared(short, tmp_path / "x")["status"] == "refused"
    rng = np.random.default_rng(1)
    good = rng.normal(1.5, 0.2, 2000)
    stuck = np.cumsum(rng.normal(0, 0.05, 2000)) + 1.0          # a wandering chain: very low ESS
    log = tmp_path / "b.log"
    log.write_text("Sample\treproductiveNumber_BDSKY_Serial.1\tsamplingProportion_BDSKY_Serial.1\tposterior\n" + "\n".join(
        f"{i}\t{good[i]}\t{0.1 + abs(stuck[i]) * 0.01}\t-1.0" for i in range(2000)) + "\n", encoding="utf-8")
    r = bdsky.summarise(log)
    assert r["status"] == "ok"
    re_row = next(x for x in r["rows"] if x["kind"] == "re")
    assert abs(re_row["median"] - 1.5) < 0.05 and re_row["converged"]
    assert bdsky.summarise(tmp_path / "missing.log")["status"] == "not_assessed"
