"""BEAST skygrid module: input checks, XML, statistics, refusals. A real BEAST run is exercised only when BEAST is installed."""
import csv
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
from phylodyn_sim import simulate  # noqa: E402

from genosuv import beast  # noqa: E402


@pytest.fixture(scope="module")
def sim():
    return simulate(n=16, length=300, seed=3)


def tips_of(sim, n=None):
    p = beast.prepare(sim["aln"], sim["dates"], "S")
    return p["tips"][:n] if n else p["tips"]


# ---------------------------------------------------------------- statistics (checked against known values)
def test_ess_of_independent_samples_is_about_n():
    x = np.random.default_rng(1).normal(size=4000)
    assert 2500 < beast.ess(x) <= 4000


def test_ess_of_ar1_matches_theory():
    rng = np.random.default_rng(2)
    rho, n = 0.9, 40000
    x = np.zeros(n)
    for i in range(1, n):
        x[i] = rho * x[i - 1] + rng.normal()
    theory = n * (1 - rho) / (1 + rho)              # N (1-rho)/(1+rho)
    assert 0.6 * theory < beast.ess(x) < 1.6 * theory


def test_ess_of_constant_or_tiny_series_is_zero():
    assert beast.ess([1.0] * 50) == 0.0 and beast.ess([1, 2, 3]) == 0.0


def test_hpd_is_the_shortest_interval():
    x = np.random.default_rng(3).exponential(1.0, 200000)
    lo, hi = beast.hpd(x, 0.95)                          # exact: [0, -ln 0.05] = [0, 2.996]; the central interval would be [0.025, 3.69]
    assert lo < 0.01 and abs(hi - 2.996) < 0.06
    n = np.random.default_rng(4).normal(0, 1, 200000)
    lo, hi = beast.hpd(n, 0.95)
    assert abs(lo + 1.96) < 0.05 and abs(hi - 1.96) < 0.05
    assert beast.hpd([5.0, 5.0, 5.0]) == (5.0, 5.0)


# ---------------------------------------------------------------- dates
def test_tip_dates_full_month_year_and_garbage():
    assert beast.parse_tip_date("2023-07-02")[2] == "day" and beast.parse_tip_date("2023-07-02")[1] == 0
    m = beast.parse_tip_date("2023-07")
    assert m[2] == "month" and m[1] > 0
    y = beast.parse_tip_date("2023")
    assert y[2] == "year" and y[0] == 2023.5 and y[1] == 1.0
    assert beast.parse_tip_date("") is None and beast.parse_tip_date("sometime") is None and beast.parse_tip_date("0001") is None


def test_prepare_refuses_too_few_dated_tips_with_a_plain_reason(sim):
    dates = {k: v for k, v in list(sim["dates"].items())[:5]}
    p = beast.prepare(sim["aln"], dates, "S", min_dated=10)
    assert not p["ready"] and "only 5" in p["reason"] and "at least 10" in p["reason"]
    assert len(p["dropped"]) == len(sim["aln"]) - 5


def test_prepare_refuses_dates_with_no_spread(sim):
    same = {k: "2024-03-01" for k in sim["dates"]}
    p = beast.prepare(sim["aln"], same, "S")
    assert not p["ready"] and "span only 0 days" in p["reason"]


def test_partial_dates_are_sampled_or_dropped_as_set(sim):
    d = dict(sim["dates"])
    first = next(iter(d))
    d[first] = d[first][:7]                              # YYYY-MM
    keep = beast.prepare(sim["aln"], d, "S", partial="uncertainty")
    drop = beast.prepare(sim["aln"], d, "S", partial="drop")
    assert any(t["precision"] == "month" for t in keep["tips"]) and len(keep["tips"]) == len(sim["aln"])
    assert len(drop["tips"]) == len(sim["aln"]) - 1 and "partial dates are set to be dropped" in drop["dropped"][0]["reason"]


# ---------------------------------------------------------------- XML
@pytest.mark.parametrize("model,clock", [("HKY", "strict"), ("GTR", "relaxed")])
def test_xml_is_well_formed_and_complete(sim, model, clock):
    xml = beast.build_xml(tips_of(sim), "t", model, clock, grid_points=8, cutoff=20.0, chain=1000, sample_every=10)
    root = ET.fromstring(xml)                           # raises if malformed
    ids = {e.get("id") for e in root.iter() if e.get("id")}
    for need in ("taxa", "alignment", "treeModel", "skygrid", "treeLikelihood", "mcmc", "branchRates", "siteModel"):
        assert need in ids
    assert len(list(root.iter("taxon"))) >= len(sim["aln"])
    assert root.find(".//gmrfSkyGridLikelihood//numGridPoints/parameter").get("value") == "7.0"
    assert root.find(".//gmrfSkyGridLikelihood//cutOff/parameter").get("value") == "20.0"
    assert root.find(".//mcmc").get("chainLength") == "1000"
    assert ("ucld.mean" in ids) == (clock == "relaxed") and ("clock.rate" in ids) == (clock == "strict")
    assert ("ac" in ids) == (model == "GTR") and ("kappa" in ids) == (model == "HKY")


def test_uncertain_dates_get_a_tip_age_parameter_and_prior(sim):
    d = dict(sim["dates"])
    k0 = next(iter(d))
    d[k0] = d[k0][:4]
    tips = beast.prepare(sim["aln"], d, "S")["tips"]
    xml = beast.build_xml(tips, "t", chain=1000)
    root = ET.fromstring(xml)
    assert any(e.get("uncertainty") for e in root.iter("date"))
    assert any((e.get("id") or "").startswith("age(") for e in root.iter("parameter"))
    assert root.findall(".//uniformPrior")


def test_xml_rejects_bad_settings(sim):
    with pytest.raises(ValueError):
        beast.build_xml(tips_of(sim), "t", model="JC")
    with pytest.raises(ValueError):
        beast.build_xml(tips_of(sim), "t", grid_points=2)
    with pytest.raises(ValueError):
        beast.build_xml(tips_of(sim, 2), "t")


def test_auto_cutoff_is_at_least_the_floor(sim):
    assert beast.auto_cutoff(tips_of(sim)) >= 5.0


# ---------------------------------------------------------------- log summary
def fake_log(path, n=3000, rate=2e-3, root_h=12.0, k=6, seed=1):
    rng = np.random.default_rng(seed)
    cols = ["state", "posterior", "likelihood", "treeModel.rootHeight", "clock.rate", "skygrid.precision"] + [f"skygrid.logPopSize{i + 1}" for i in range(k)]
    with open(path, "w") as fh:
        fh.write("# BEAST test log\n" + "\t".join(cols) + "\n")
        for i in range(n):
            row = [i * 100, -1000 + rng.normal(), -900 + rng.normal(), root_h + rng.normal(0, 1), rate * np.exp(rng.normal(0, 0.1)), abs(rng.normal(1, 0.2))]
            row += [1.0 + j * 0.1 + rng.normal(0, 0.2) for j in range(k)]
            fh.write("\t".join(str(x) for x in row) + "\n")


def test_summary_reports_rate_tmrca_skygrid_and_convergence(tmp_path):
    fake_log(tmp_path / "x.log")
    res = beast.summarise(tmp_path / "x.log", None, burnin=0.1, cutoff=30.0, max_date=2024.9)
    assert res["ok"] and res["converged"] and "ESS >=" in res["verdict"]
    assert abs(res["clock_rate"]["mean"] - 2e-3) < 3e-4
    t = res["tmrca"]
    assert abs(t["mean_year"] - (2024.9 - 12.0)) < 0.3 and t["hpd_lower_year"] < t["mean_year"] < t["hpd_upper_year"]
    assert len(res["skygrid"]) == 6 and res["skygrid"][0]["years_before_latest_tip_from"] == 0
    assert res["skygrid"][-1]["years_before_latest_tip_to"] == "older than the cutoff"
    beast.write_summary(res, tmp_path, "x")
    assert (tmp_path / "x_summary.tsv").exists() and (tmp_path / "x_skygrid.tsv").exists() and (tmp_path / "x_summary.json").exists()


def test_summary_flags_a_chain_that_has_not_converged(tmp_path):
    rng = np.random.default_rng(7)
    p = tmp_path / "s.log"
    with open(p, "w") as fh:
        fh.write("state\tposterior\tlikelihood\ttreeModel.rootHeight\tclock.rate\tskygrid.precision\n")
        h = 10.0
        for i in range(400):                           # a random walk: very slowly mixing
            h += rng.normal(0, 0.5)
            fh.write(f"{i}\t-10\t-9\t{h}\t0.001\t1\n")
    res = beast.summarise(p, None, 0.1, max_date=2024.0)
    assert not res["converged"] and "NOT CONVERGED" in res["verdict"] and "treeModel.rootHeight" in res["low_ess"]


def test_summary_of_a_tiny_or_empty_log_says_so(tmp_path):
    (tmp_path / "e.log").write_text("# nothing\n")
    assert not beast.summarise(tmp_path / "e.log")["ok"]
    (tmp_path / "t.log").write_text("state\tposterior\n1\t-1\n2\t-2\n")
    assert "too short" in beast.summarise(tmp_path / "t.log")["reason"]


# ---------------------------------------------------------------- orchestration
def write_inputs(tmp, sim, dates=None):
    from genosuv.seqio import write_fasta
    write_fasta(sim["aln"], tmp / "S.aln.fasta")
    rows = [{"sample_id": k, "collection_date": v} for k, v in (dates or sim["dates"]).items()]
    return rows


def test_refusal_is_written_to_the_status_table_and_does_not_raise(tmp_path, sim):
    rows = write_inputs(tmp_path, sim, {k: "" for k in sim["dates"]})
    res = beast.analyse_segment(tmp_path / "S.aln.fasta", rows, tmp_path / "out", "S")
    assert res["status"] == "refused" and "usable date" in res["reason"]
    st = list(csv.DictReader(open(tmp_path / "out" / "beast_status.tsv"), delimiter="\t"))
    assert st[0]["status"] == "refused" and st[0]["segment"] == "S" and st[0]["n_dated"] == "0"
    assert not list((tmp_path / "out").glob("*.xml"))


def test_missing_beast_is_a_recorded_failure_not_a_crash(tmp_path, sim, monkeypatch):
    monkeypatch.setattr(beast, "find_beast", lambda name="beast": None)
    rows = write_inputs(tmp_path, sim)
    res = beast.analyse_segment(tmp_path / "S.aln.fasta", rows, tmp_path / "o", "S", chain=10000)
    assert res["status"] == "failed" and "not installed" in res["reason"]
    assert (tmp_path / "o" / "beast_S.xml").exists()                     # the XML is still there to run by hand


def test_xml_only_mode(tmp_path, sim):
    rows = write_inputs(tmp_path, sim)
    res = beast.analyse_segment(tmp_path / "S.aln.fasta", rows, tmp_path / "o", "S", run=False, chain=10000)
    assert res["status"] == "xml_only" and (tmp_path / "o" / "beast_S_tips.tsv").exists()


def test_beagle_crash_gives_an_actionable_message(tmp_path, monkeypatch):
    monkeypatch.setattr(beast, "find_beast", lambda name="beast": str(tmp_path / "bin" / "beast"))
    (tmp_path / "bin").mkdir()
    (tmp_path / "bin" / "beast").write_text("x")
    (tmp_path / "core.123").write_text("dump")

    class R:
        returncode, stdout, stderr = 134, "# SIGILL (0x4) libhmsbeagle.so.1 beagleLoadPlugins", ""
    r = beast.run_beast(tmp_path / "x.xml", tmp_path, "p", runner=lambda *a, **k: R())
    assert not r["ok"] and "beagle-lib=4.0.1" in r["error"] and not (tmp_path / "core.123").exists()


# ---------------------------------------------------------------- the real tool (skipped when BEAST is not installed)
@pytest.mark.skipif(not beast.find_beast("beast"), reason="BEAST is not installed")
def test_real_beast_short_chain_end_to_end(tmp_path):
    sim = simulate(n=16, length=500, seed=9, rate=5e-3, span=6.0)
    rows = write_inputs(tmp_path, sim)
    res = beast.analyse_segment(tmp_path / "S.aln.fasta", rows, tmp_path / "o", "S", chain=60000, sample_every=60, grid_points=6, min_dated=8)
    assert res["status"] == "done", res
    s = res["summary"]
    assert s["samples_after_burnin"] > 500 and s["clock_rate"]["mean"] > 0 and len(s["skygrid"]) == 6
    assert (tmp_path / "o" / "beast_S_summary.tsv").exists() and (tmp_path / "o" / "beast_S_skygrid.tsv").exists()


# ---------------------------------------------------------------- the command line exactly as the Nextflow process builds it (workflows/lib/PhyloArgs.groovy)
def test_cli_accepts_the_options_nextflow_passes_and_a_refusal_exits_zero(tmp_path, sim):
    from genosuv import cli
    write_inputs(tmp_path, sim, {k: "" for k in sim["dates"]})
    (tmp_path / "table.tsv").write_text("sample_id\tcollection_date\n" + "".join(f"{k}\t\n" for k in sim["dates"]))
    opts = ("--model HKY --clock strict --grid-points 20 --cutoff 0 --chain 10000000 --sample-every 0 --seed 1 --burnin 0.1 "
            "--min-dated 10 --min-span-days 30 --partial uncertainty").split()
    rc = cli.main(["beast-run", str(tmp_path / "S.aln.fasta"), "--table", str(tmp_path / "table.tsv"), "--segment", "S", "--outdir", str(tmp_path / "o"),
                   "--status", str(tmp_path / "o" / "beast_status.tsv"), *opts])
    assert rc == 0
    assert list(csv.DictReader(open(tmp_path / "o" / "beast_status.tsv"), delimiter="\t"))[0]["status"] == "refused"
