"""Transmission-tree module: input checks, caveats, table reading. TransPhylo / outbreaker2 are exercised only when Rscript with those packages exists."""
import csv
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from phylodyn_sim import simulate  # noqa: E402

from genosuv import transmission as T  # noqa: E402
from genosuv.seqio import write_fasta  # noqa: E402


@pytest.fixture(scope="module")
def sim():
    return simulate(n=14, length=400, seed=4)


def rows_of(sim, dates=None):
    return [{"sample_id": k, "collection_date": v} for k, v in (dates or sim["dates"]).items()]


def tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# ---------------------------------------------------------------- helpers
def test_gamma_params_reproduce_mean_and_sd():
    shape, scale = T.gamma_params(10.0, 5.0)
    assert abs(shape * scale - 10.0) < 1e-9 and abs((shape ** 0.5) * scale - 5.0) < 1e-9
    with pytest.raises(ValueError):
        T.gamma_params(0, 1)


def test_treetime_nexus_comments_and_quotes_are_removed():
    nex = "#NEXUS\nBegin Trees;\n tree tree1=[&R] (('A|S'[&date=2020.5]:0.1,B|S:0.2)NODE_1:0.3,C|S:0.4)NODE_0:0.0;\nEnd;"
    nwk = T.nexus_to_newick(nex)
    assert nwk == "(('A|S':0.1,B|S:0.2)NODE_1:0.3,C|S:0.4)NODE_0:0.0;".replace("'", "")
    assert T.nexus_to_newick("(A:1,B:2);") == "(A:1,B:2);"


def test_placeholders_are_detected():
    assert T.uses_placeholders(dict(T.DEFAULTS))
    assert not T.uses_placeholders(dict(T.DEFAULTS, gen_mean_days=7.0))


# ---------------------------------------------------------------- prepare
def test_transphylo_without_a_dated_tree_is_refused_with_a_way_forward(tmp_path, sim):
    p = T.prepare(rows_of(sim), tmp_path, "transphylo", tree=None)
    assert not p["ready"] and "TreeTime" in p["reason"] and "outbreaker2" in p["reason"]


def test_transphylo_prepares_a_tree_with_sample_id_tips(tmp_path, sim):
    tree = tmp_path / "timetree.nexus"
    tree.write_text("#NEXUS\nBegin Trees;\n tree tree1 = " + sim["newick"].replace("X", "X") + "\nEnd;\n")
    # tips in TreeTime's tree carry the segment suffix
    tree.write_text("#NEXUS\nBegin Trees;\n tree tree1 = " + __import__("re").sub(r"(X\d{3})", r"\1|S", sim["newick"]) + "\nEnd;\n")
    p = T.prepare(rows_of(sim), tmp_path / "o", "transphylo", tree=str(tree), segment="S")
    assert p["ready"] and p["n_tips"] == 14 and abs(p["last_sample_year"] - sim["latest"]) < 0.01
    nwk = Path(p["files"]["tree"]).read_text()
    assert "X001:" in nwk and "|S" not in nwk


def test_too_few_dated_tips_is_refused(tmp_path, sim):
    dates = {k: v for k, v in list(sim["dates"].items())[:3]}
    aln = tmp_path / "a.fasta"
    write_fasta(sim["aln"], aln)
    p = T.prepare(rows_of(sim, dates), tmp_path / "o", "outbreaker2", alignment=str(aln))
    assert not p["ready"] and "only 3" in p["reason"]


def test_outbreaker2_inputs_use_days_and_sample_ids(tmp_path, sim):
    aln = tmp_path / "a.fasta"
    write_fasta(sim["aln"], aln)
    p = T.prepare(rows_of(sim), tmp_path / "o", "outbreaker2", alignment=str(aln), segment="S")
    assert p["ready"]
    d = tsv(p["files"]["dates"])
    assert min(int(r["day"]) for r in d) == 0 and d[0]["sample_id"].startswith("X")
    assert all("|" not in k for k in __import__("genosuv.seqio", fromlist=["read_fasta"]).read_fasta(p["files"]["aln"]))


def test_identical_dates_cannot_order_transmission(tmp_path, sim):
    aln = tmp_path / "a.fasta"
    write_fasta(sim["aln"], aln)
    same = {k: "2024-01-01" for k in sim["dates"]}
    p = T.prepare(rows_of(sim, same), tmp_path / "o", "outbreaker2", alignment=str(aln))
    assert not p["ready"] and "same collection date" in p["reason"]


def test_unknown_method_is_a_programming_error(tmp_path, sim):
    with pytest.raises(ValueError):
        T.prepare(rows_of(sim), tmp_path, "magic")


# ---------------------------------------------------------------- run / summarise
def test_every_result_directory_gets_the_caveats_even_when_refused(tmp_path, sim):
    res = T.run(rows_of(sim), tmp_path, "transphylo", tree=None, segment="S")
    assert res["status"] == "refused"
    text = (tmp_path / "TRANSMISSION_CAVEATS.txt").read_text()
    assert "rodent" in text and "could have" in text and "PLACEHOLDER" in text
    st = tsv(tmp_path / "transmission_status.tsv")
    assert st[0]["status"] == "refused" and st[0]["placeholder_parameters"] == "yes"


def test_user_set_parameters_change_the_caveat_wording(tmp_path, sim):
    T.run(rows_of(sim), tmp_path, "transphylo", tree=None, gen_mean_days=7.0)
    text = (tmp_path / "TRANSMISSION_CAVEATS.txt").read_text()
    assert "PLACEHOLDER defaults" not in text and "mean 7.0 d" in text


def test_missing_r_is_recorded_not_raised(tmp_path, sim, monkeypatch):
    aln = tmp_path / "a.fasta"
    write_fasta(sim["aln"], aln)
    monkeypatch.setattr(T, "find_rscript", lambda: None)
    res = T.run(rows_of(sim), tmp_path / "o", "outbreaker2", alignment=str(aln), segment="S")
    assert res["status"] == "failed" and "Rscript" in res["reason"]


def test_r_failure_message_is_kept(tmp_path, sim, monkeypatch):
    aln = tmp_path / "a.fasta"
    write_fasta(sim["aln"], aln)
    monkeypatch.setattr(T, "find_rscript", lambda: "Rscript")

    class P:
        returncode, stdout, stderr = 1, "", "Error: R package 'outbreaker2' is not installed\n"
    res = T.run(rows_of(sim), tmp_path / "o", "outbreaker2", alignment=str(aln), runner=lambda *a, **k: P())
    assert res["status"] == "failed" and "outbreaker2" in res["reason"]


def test_summary_reads_r_tables_and_marks_the_best_link(tmp_path, sim):
    pre = tmp_path / "outbreaker2_S"
    (tmp_path / "outbreaker2_S_links.tsv").write_text("infector\tinfectee\tprobability\nX001\tX002\t0.7\nX003\tX002\t0.3\nunsampled\tX001\t1\n")
    (tmp_path / "outbreaker2_S_params.tsv").write_text("parameter\tmean\tlower95\tupper95\nshare of cases with a sampled infector\t0.5\t0.4\t0.6\n")
    prep = {"options": dict(T.DEFAULTS, method="outbreaker2")}
    res = T.summarise(str(pre), tmp_path, "outbreaker2", prep, "S")
    assert res["ok"] and res["n_infectees"] == 1 and res["n_links"] == 3
    links = tsv(tmp_path / "transmission_links.tsv")
    best = [r for r in links if r["best_for_infectee"] == "yes"]
    assert {(r["infector"], r["infectee"]) for r in best} == {("X001", "X002")}
    assert "placeholder" in tsv(tmp_path / "transmission_summary.tsv")[0]["note"]


def test_summary_without_links_is_a_failure_not_a_crash(tmp_path):
    assert not T.summarise(str(tmp_path / "none"), tmp_path, "transphylo", {"options": dict(T.DEFAULTS)}, "S")["ok"]


# ---------------------------------------------------------------- the real R packages (skipped when absent)
def _r_has(*pkgs):
    r = T.find_rscript()
    if not r:
        return False
    code = " && ".join(f"requireNamespace('{p}', quietly=TRUE)" for p in pkgs)
    return subprocess.run([r, "-e", f"quit(status=ifelse({code}, 0, 1))"], capture_output=True).returncode == 0


def _sim_outbreak(tmp_path, seed=11):
    """A TransPhylo-simulated outbreak with known infectors (tests/sim_transphylo_outbreak.R)."""
    d = tmp_path / "sim"
    r = subprocess.run([T.find_rscript(), str(Path(__file__).parent / "sim_transphylo_outbreak.R"), str(d), str(seed)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-500:]
    truth = {x["infectee"]: x["infector"] for x in tsv(d / "truth.tsv")}
    rows = [{"sample_id": x["sample_id"], "collection_date": x["collection_date"]} for x in tsv(d / "sample_table.tsv")]
    return d, rows, truth


def _top_links(path):
    best = {}
    for r in tsv(path):
        p = float(r["probability"])
        if r["infectee"] not in best or p > best[r["infectee"]][1]:
            best[r["infectee"]] = (r["infector"], p)
    return best


@pytest.mark.skipif(not _r_has("TransPhylo", "ape"), reason="Rscript with TransPhylo is not installed")
def test_real_transphylo_recovers_most_confident_links_of_a_simulated_outbreak(tmp_path):
    d, rows, truth = _sim_outbreak(tmp_path)
    res = T.run(rows, tmp_path / "o", "transphylo", tree=str(d / "timetree.nexus"), segment="S", iterations=8000, burnin=0.5,
                gen_mean_days=10, gen_sd_days=5, samp_mean_days=10, samp_sd_days=5)
    assert res["status"] == "done", res
    best = _top_links(tmp_path / "o" / "transmission_links.tsv")
    confident = [k for k, (inf, p) in best.items() if p >= 0.5 and truth.get(k, "").startswith("T")]
    assert len(confident) >= 10
    right = sum(1 for k in confident if best[k][0] == truth[k])
    assert right / len(confident) >= 0.6, (right, len(confident))             # observed: 30 of 32 at 20000 iterations
    summ = tsv(tmp_path / "o" / "transmission_summary.tsv")
    r = next(x for x in summ if x["parameter"].startswith("R "))
    assert 0.5 < float(r["mean"]) < 3.0 and r["note"] == ""                  # user-set parameters: no placeholder warning


@pytest.mark.skipif(not _r_has("outbreaker2", "ape", "TransPhylo"), reason="Rscript with outbreaker2 and TransPhylo is not installed")
def test_real_outbreaker2_run_on_a_simulated_outbreak(tmp_path):
    from phylodyn_sim import evolve_newick
    d, rows, truth = _sim_outbreak(tmp_path)
    seqs = evolve_newick((d / "sim.nwk").read_text(), length=8000, rate=0.04, seed=3)
    aln = d / "S.aln.fasta"
    write_fasta({k.replace("T", "T", 1): v for k, v in seqs.items()}, aln)           # tip labels T<k>|S
    res = T.run(rows, tmp_path / "o", "outbreaker2", alignment=str(aln), segment="S", iterations=6000, burnin=0.3,
                gen_mean_days=10, gen_sd_days=5, samp_mean_days=10, samp_sd_days=5)
    assert res["status"] == "done", res
    best = _top_links(tmp_path / "o" / "transmission_links.tsv")
    sampled = [k for k, v in truth.items() if v.startswith("T")]
    right = sum(1 for k in sampled if best.get(k, ("", 0))[0] == truth[k])
    assert right / len(sampled) >= 0.5, (right, len(sampled))                       # observed: 32 of 45 at 10000 iterations
    pars = [x["parameter"] for x in tsv(tmp_path / "o" / "transmission_summary.tsv")]
    assert not any("reproduction" in p.lower() or p.startswith("R ") for p in pars)   # outbreaker2 gives no R here, by design


def test_cli_accepts_the_options_nextflow_passes_and_a_refusal_exits_zero(tmp_path, sim):
    from genosuv import cli
    aln = tmp_path / "S.aln.fasta"
    write_fasta(sim["aln"], aln)
    (tmp_path / "table.tsv").write_text("sample_id\tcollection_date\n" + "".join(f"{k}\t\n" for k in sim["dates"]))
    opts = ("--method transphylo --iterations 5000 --burnin 0.5 --seed 1 --min-tips 5 --gen-mean 10 --gen-sd 5 --samp-mean 12 --samp-sd 6").split()
    rc = cli.main(["transmission-run", "--table", str(tmp_path / "table.tsv"), "--alignment", str(aln), "--segment", "S", "--outdir", str(tmp_path / "o"),
                   "--status", str(tmp_path / "o" / "transmission_status.tsv"), *opts])
    assert rc == 0 and (tmp_path / "o" / "TRANSMISSION_CAVEATS.txt").exists()
    assert tsv(tmp_path / "o" / "transmission_status.tsv")[0]["status"] == "refused"
