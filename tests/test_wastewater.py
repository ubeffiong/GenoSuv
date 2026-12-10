"""Wastewater lineage deconvolution (genosuv/wastewater.py, cli_wastewater.py): NNLS, gates, determinism, planted recovery, outputs."""
import argparse
import json

import numpy as np

from genosuv import cli_wastewater, wastewater as W, wastewater_check as C


def test_nnls_hand_solved():
    # unconstrained least squares gives x = (2, -1); the non-negative optimum is x = (0.5, 0) (worked by hand: residual 0.5 vs 0.8 on x1=0)
    a = np.array([[1.0, 1.0], [1.0, 2.0]])
    x = W.nnls(a, np.array([1.0, 0.0]))
    assert np.allclose(x, [0.5, 0.0], atol=1e-9)
    # an identity system with a negative target clips to zero
    assert np.allclose(W.nnls(np.eye(2), np.array([2.0, -1.0])), [2.0, 0.0])
    # exact non-negative solution recovered
    a = np.array([[1.0, 0.0, 1.0], [0.0, 1.0, 1.0], [1.0, 1.0, 0.0], [2.0, 1.0, 1.0]])
    assert np.allclose(W.nnls(a, a @ np.array([0.3, 0.0, 0.7])), [0.3, 0.0, 0.7], atol=1e-8)


def test_sum_to_one_hand_solved():
    # minimise (p1-0.3)^2 + (p2-0.9)^2 with p1+p2 = 1 -> p = (0.2, 0.8)
    p = W.nnls_sum_to_one(np.eye(2), np.array([0.3, 0.9]))
    assert abs(p.sum() - 1) < 1e-12 and np.allclose(p, [0.2, 0.8], atol=1e-4)
    # the sum-to-one result is non-negative: target (1.5, -0.5) -> (1, 0)
    assert np.allclose(W.nnls_sum_to_one(np.eye(2), np.array([1.5, -0.5])), [1.0, 0.0], atol=1e-4)


def _scenario(depth=2000, sites=60, seed=5, kind="clean", novel=0.0):
    rng = np.random.default_rng(seed)
    x = C.simulate_signature(sites, rng)
    truth = {"A": 0.6 * (1 - novel), "B": 0.3 * (1 - novel), "C": 0.1 * (1 - novel)}
    counts = C.simulate_counts(x, truth, novel, "basal", depth, rng)
    return counts, C._signature(x), truth


def test_planted_recovery_and_sum_to_one():
    counts, sig, truth = _scenario()
    res = W.deconvolve(counts, sig, n_boot=60, seed=3)
    assert res["status"] == "ok"
    tot = sum(v["estimate"] for v in res["raw"].values())
    assert abs(tot - 1.0) < 1e-9
    for k, v in truth.items():
        assert abs(res["raw"][k]["estimate"] - v) < 0.03, k
        row = next(r for r in res["rows"] if r["lineage"] == k)
        assert row["status"] == "estimated" and row["ci_low"] - 0.02 <= v <= row["ci_high"] + 0.02
    assert res["raw"][W.UNASSIGNED]["estimate"] < 0.03


def test_unassigned_fraction_from_basal_novel_lineage():
    counts, sig, _ = _scenario(depth=2000, sites=80, novel=0.2)
    res = W.deconvolve(counts, sig, n_boot=30, seed=1)
    assert abs(res["raw"][W.UNASSIGNED]["estimate"] - 0.2) < 0.04


def test_absent_lineage_not_reported():
    counts, sig, _ = _scenario()
    res = W.deconvolve(counts, sig, n_boot=30, seed=1)
    for lin in ("D", "E", "F"):
        row = next(r for r in res["rows"] if r["lineage"] == lin)
        assert row["status"] in ("below_detection_limit", "not_estimable") and row["estimated_abundance"] is None


def test_gates_return_insufficient_with_advice():
    counts, sig, _ = _scenario(depth=10, sites=60)           # depth under min_depth 50
    res = W.deconvolve(counts, sig)
    assert res["status"] == "insufficient" and "Add deeper sequencing" in res["what_to_add"] and res["rows"] == []
    counts, sig, _ = _scenario(depth=20000, sites=6)           # too few sites
    res = W.deconvolve(counts, sig)
    assert res["status"] == "insufficient" and "signature" in res["what_to_add"]
    assert W.deconvolve({}, sig)["status"] == "insufficient"


def test_collinear_lineages_not_estimable():
    x = np.array([[1, 1, 0], [0, 0, 1]] * 10, dtype=float)    # lineages 1 and 2 identical -> cannot be told apart
    sig = {"lineages": ["P", "Q", "R"], "pos": list(range(1, 21)), "ref": ["A"] * 20, "alt": ["C"] * 20, "X": x}
    rng = np.random.default_rng(1)
    counts = {i + 1: {"ref": "A", "counts": {"A": 5000, "C": int(rng.binomial(10000, 0.3))}} for i in range(20)}
    res = W.deconvolve(counts, sig, n_boot=10)
    st = {r["lineage"]: r["status"] for r in res["rows"]}
    assert st["P"] == "not_estimable" and st["Q"] == "not_estimable"


def test_detection_limit_function():
    assert W.detection_limit(2000, 100) == W.FLOOR                     # floor dominates at depth
    assert W.detection_limit(50, 3) > W.detection_limit(500, 30)       # shrinks with depth and sites
    assert W.detection_limit(0, 5) == 1.0
    assert W.detection_limit(100, 5, error_rate=0.02) > W.detection_limit(100, 5, error_rate=0.002)


def test_determinism_with_seed():
    counts, sig, _ = _scenario()
    a = W.deconvolve(counts, sig, n_boot=40, seed=7)
    b = W.deconvolve(counts, sig, n_boot=40, seed=7)
    c = W.deconvolve(counts, sig, n_boot=40, seed=8)
    assert a["rows"] == b["rows"]
    assert a["rows"] != c["rows"]                                       # interval ends depend on the seed


def test_absent_lineage_false_positive_rate_bound():
    hits = n = 0
    for r in range(40):
        rng = np.random.default_rng(1000 + r)
        x = C.simulate_signature(50, rng)
        counts = C.simulate_counts(x, {"A": 0.6, "B": 0.3, "C": 0.1}, 0.0, "", 2500, rng)
        res = W.deconvolve(counts, C._signature(x), n_boot=10, seed=r)
        if res["status"] != "ok":
            continue
        row = next(q for q in res["rows"] if q["lineage"] == "F")
        hits += row["status"] == "estimated"
        n += 1
        assert all(q["estimated_abundance"] is None or q["estimated_abundance"] >= q["detection_limit"] for q in res["rows"])
    assert n >= 30 and hits / n <= 0.05          # the recorded criterion C3


def test_readers_and_signature_builder(tmp_path):
    vcf = tmp_path / "s.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                   "chr\t5\t.\tA\tC\t.\t.\tDP=100\tGT:AD\t0/1:60,40\nchr\t7\t.\tG\tT\t.\t.\tDP=200;AF=0.25\t.\t.\n", encoding="utf-8")
    c = W.read_counts(vcf)
    assert c[5]["counts"] == {"A": 60, "C": 40} and c[7]["counts"] == {"G": 150, "T": 50}
    mp = tmp_path / "s.pileup"
    mp.write_text("chr\t3\tA\t6\t..,^]C+2AGt$\tIIIIII\n", encoding="utf-8")
    assert W.read_counts(mp)[3]["counts"] == {"A": 3, "C": 1, "G": 0, "T": 1}
    tsv = tmp_path / "s.tsv"
    tsv.write_text("position\tref\talt\tdepth\talt_count\n2\tA\tC\t100\t30\n", encoding="utf-8")
    assert W.read_counts(tsv)[2]["counts"] == {"A": 70, "C": 30}
    aln = {"a1": "AAAC", "a2": "AAAC", "b1": "ACGC", "c1": "ACGT"}
    sig = W.build_signature(aln, {"a1": "L1", "a2": "L1", "b1": "L2", "c1": "L3"})
    assert sig["lineages"] == ["L1", "L2", "L3"] and sig["pos"] == [2, 3, 4]      # column 1 is constant
    p = tmp_path / "sig.tsv"
    W.write_signature(sig, p)
    back = W.read_signature(p)
    assert back["pos"] == sig["pos"] and np.array_equal(back["X"], sig["X"])


def _args(tmp_path, counts, sig, **kw):
    ns = dict(counts=str(counts), format="auto", signature=str(sig), alignment=None, labels=None, ref_id=None, outdir=str(tmp_path / "out"),
              sample_id="s1", min_depth=50, min_sites=10, min_reads=100000, boot=30, seed=1, error_rate=0.005, population_served=None, min_population=10000,
              per_site=False, k=None)
    ns.update(kw)
    return argparse.Namespace(**ns)


def _write_inputs(tmp_path, depth=3000):
    counts, sig, _ = _scenario(depth=depth, sites=40)
    W.write_signature(sig, tmp_path / "sig.tsv")
    with open(tmp_path / "c.tsv", "w", encoding="utf-8") as fh:
        fh.write("position\tref\talt\tref_count\talt_count\n")
        for p, v in counts.items():
            fh.write(f"{p}\tA\tC\t{v['counts']['A']}\t{v['counts']['C']}\n")
    return tmp_path / "c.tsv", tmp_path / "sig.tsv"


def test_cli_outputs_and_status_json(tmp_path):
    c, s = _write_inputs(tmp_path)
    assert cli_wastewater._deconvolve(_args(tmp_path, c, s)) == 0
    st = json.loads((tmp_path / "out" / "wastewater_status.json").read_text(encoding="utf-8"))
    assert st["status"] == "ok" and st["diagnostics"]["usable_sites"] == 40
    assert "not prevalence" in st["interpretation"] and "outbreak" not in json.dumps(st).lower()
    assert st["disclosure"]["aggregate_only"] and st["disclosure"]["ok_to_publish_site_level"] is False      # population unknown
    assert st["detection_limit_table"] and "flow normalisation" in st["not_used"]
    assert "validat" in st["validation"].lower()
    rows = (tmp_path / "out" / "wastewater_abundance.tsv").read_text(encoding="utf-8").splitlines()
    assert rows[0].split("\t")[0] == "lineage" and any(r.startswith("unassigned\t") for r in rows)
    assert not (tmp_path / "out" / "wastewater_sites.tsv").exists()                    # aggregate by default


def test_cli_insufficient_and_per_site_masking(tmp_path):
    c, s = _write_inputs(tmp_path, depth=5)
    assert cli_wastewater._deconvolve(_args(tmp_path, c, s)) == 0
    st = json.loads((tmp_path / "out" / "wastewater_status.json").read_text(encoding="utf-8"))
    assert st["status"] == "insufficient" and st["what_to_add"]
    c, s = _write_inputs(tmp_path, depth=3000)
    c.write_text("position\tref\talt\tref_count\talt_count\n1\tA\tC\t990\t2\n2\tA\tC\t500\t400\n", encoding="utf-8")
    cli_wastewater._deconvolve(_args(tmp_path, c, s, per_site=True, population_served=50000))
    sites = (tmp_path / "out" / "wastewater_sites.tsv").read_text(encoding="utf-8").splitlines()
    assert sites[1].split("\t")[2].startswith("<") and sites[2].split("\t")[2] == "400"   # small alt count masked, large shown
    st = json.loads((tmp_path / "out" / "wastewater_status.json").read_text(encoding="utf-8"))
    assert st["disclosure"]["ok_to_publish_site_level"] is True


def test_cli_small_catchment_not_releasable(tmp_path):
    c, s = _write_inputs(tmp_path)
    cli_wastewater._deconvolve(_args(tmp_path, c, s, population_served=800))
    st = json.loads((tmp_path / "out" / "wastewater_status.json").read_text(encoding="utf-8"))
    assert st["disclosure"]["ok_to_publish_site_level"] is False and "below" in st["disclosure"]["reason"]


def test_gates_in_check_harness():
    cell = C.run_cell("clean", 30, 50, 3, 1, 10)
    assert cell["n_estimated"] == 0 and cell["n_insufficient"] == 3
    cell = C.run_cell("clean", 500, 8, 3, 1, 10)
    assert cell["n_estimated"] == 0


def test_old_thin_cells_now_insufficient():
    # the cells that produced the false positives in the first (failed) validation: 500 reads x 50 sites = 25,000 < min_reads
    for scen in ("clean", "novel_basal"):
        cell = C.run_cell(scen, 500, 50, 5, 1, 10)
        assert cell["n_estimated"] == 0 and cell["n_insufficient"] == 5
    counts, sig, _ = _scenario(depth=500, sites=50)
    res = W.deconvolve(counts, sig)
    assert res["status"] == "insufficient" and "reads in total" in res["what_to_add"]


def test_status_json_keeps_novel_lineage_limitation(tmp_path):
    c, s = _write_inputs(tmp_path)
    cli_wastewater._deconvolve(_args(tmp_path, c, s))
    st = json.loads((tmp_path / "out" / "wastewater_status.json").read_text(encoding="utf-8"))
    assert any("outside the signature" in x and "absent lineages appear" in x for x in st["limitations"])
    assert st["parameters"]["min_reads"] == W.MIN_READS


def test_interval_revision_error_estimate_and_history():
    counts, sig, _ = _scenario(depth=3000, sites=60)
    res = W.deconvolve(counts, sig, n_boot=20, seed=2)
    assert res["status"] == "ok" and 0.0 <= res["diagnostics"]["estimated_error_rate"] <= 0.02      # planted error is 0.002
    assert abs(res["diagnostics"]["estimated_error_rate"] - C.SIM_ERROR) < 0.003
    from genosuv import modelcheck
    ent = modelcheck.load_record()["models"].get(C.KEY)
    if ent:                                          # earlier failed records are never deleted
        assert len(ent.get("history", [])) >= 2 and all(h["status"] == "failed" for h in ent["history"])


def test_committed_record_matches_code_defaults():
    from genosuv import modelcheck
    ent = modelcheck.load_record()["models"][C.KEY]
    assert ent["parameters"]["base_seed"] == C.HOLDOUT_SEED == cli_wastewater.HOLDOUT_DEFAULT
    assert ent["parameters"]["interval_method"] == W.INTERVAL_METHOD == "two_stage"
    assert ent["status"] == "validated_on_simulation" and not ent["failure_reasons"]
    assert [h["status"] for h in ent["history"]] == ["failed"] * 3 and [h["parameters"]["base_seed"] for h in ent["history"]] == [2026, 4242, 777]
    assert ent["development"]["selected"] == W.INTERVAL_METHOD
    # the hold-out seed is outside the development range and not any earlier seed
    assert C.HOLDOUT_SEED not in (2026, 4242, 777) and not 100 <= C.HOLDOUT_SEED <= 199


def test_interval_methods_and_development_range():
    counts, sig, _ = _scenario(depth=2500, sites=60)
    wid = {}
    for m in W.INTERVAL_METHODS:
        res = W.deconvolve(counts, sig, n_boot=40, seed=3, interval_method=m)
        assert res["status"] == "ok" and res["params"]["interval_method"] == m
        row = next(r for r in res["rows"] if r["lineage"] == "A")
        wid[m] = row["ci_high"] - row["ci_low"]
    assert wid["two_stage"] > wid["site_bootstrap"]                    # read-level noise is added on top of the site bootstrap
    try:
        W.deconvolve(counts, sig, interval_method="nope")
        raise AssertionError("unknown method accepted")
    except ValueError:
        pass
    import pytest
    with pytest.raises(ValueError):
        C.develop(seed=31337)                                          # development may not touch the hold-out seed


def test_selection_rule():
    base = {"coverage": 0.9, "false_positive_rate_F": 0.0, "sensitivity_E": 1.0}
    dev = {"site_bootstrap": {"measures": dict(base, coverage=0.89), "why_failed": ["C2: coverage"]},
           "two_stage": {"measures": dict(base, coverage=0.97), "why_failed": []},
           "two_stage_basic": {"measures": dict(base, coverage=0.975), "why_failed": []},
           "site_basic": {"measures": dict(base, coverage=0.99), "why_failed": ["C3: fp"]}}
    assert C.select_method(dev) == "two_stage"                        # tie band 0.005 goes to the earlier; C3-failing method excluded
