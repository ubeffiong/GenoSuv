"""BEAST discrete-trait analysis: prior inclusion / Bayes factors against hand-computed values, XML, summaries from canned BEAST files.
A short real BEAST run is exercised only when BEAST is installed (the planted-route validation is tools/dta_validate.py)."""
import itertools
import math
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
from phylodyn_sim import simulate  # noqa: E402

from genosuv import beast, beast_dta  # noqa: E402


# ---------------------------------------------------------------- BSSVS prior and Bayes factor
def _strong(K, arcs):
    r = [[i == j or (i, j) in arcs for j in range(K)] for i in range(K)]
    for k in range(K):
        for i in range(K):
            for j in range(K):
                r[i][j] = r[i][j] or (r[i][k] and r[k][j])
    return all(all(row) for row in r)


def _brute_q(K, mean=math.log(2)):
    pairs = [(i, j) for i in range(K) for j in range(K) if i != j]
    num = den = 0.0
    for bits in itertools.product([0, 1], repeat=len(pairs)):
        k = sum(bits)
        if k < K - 1 or not _strong(K, {p for p, b in zip(pairs, bits) if b}):
            continue
        w = math.exp(-mean) * mean ** (k - (K - 1)) / math.factorial(k - (K - 1))
        num += w * k
        den += w
    return num / den / len(pairs)


def test_two_places_need_both_rates_so_the_prior_inclusion_is_one():
    assert beast_dta.bssvs_prior_inclusion(2)["q"] == pytest.approx(1.0)


def test_three_places_prior_matches_an_independent_enumeration_and_the_known_count():
    pairs = [(i, j) for i in range(3) for j in range(3) if i != j]
    n_strong = sum(_strong(3, {p for p, b in zip(pairs, bits) if b}) for bits in itertools.product([0, 1], repeat=6))
    assert n_strong == 18                                        # strongly connected labelled digraphs on 3 nodes (OEIS A003030)
    got = beast_dta.bssvs_prior_inclusion(3)
    assert got["exact"] and got["q"] == pytest.approx(_brute_q(3), rel=1e-9)
    assert 0.5 < got["q"] < 1.0 and sum(got["k_distribution"].values()) == pytest.approx(1.0)


def test_four_places_prior_matches_independent_enumeration():
    assert beast_dta.bssvs_prior_inclusion(4)["q"] == pytest.approx(_brute_q(4), rel=1e-9)


def test_bayes_factor_values_and_clipping():
    assert beast_dta.bayes_factor(0.5, 0.5, 1000) == pytest.approx(1.0)
    assert beast_dta.bayes_factor(0.9, 0.25, 1000) == pytest.approx(27.0)          # odds 9 over odds 1/3
    assert math.isfinite(beast_dta.bayes_factor(1.0, 0.25, 500))                     # p = 1 is bounded by the sample size, not infinite
    assert beast_dta.bayes_factor(0.0, 0.25, 500) < 1


# ---------------------------------------------------------------- trait preparation and XML
def _rows(sim, places):
    return [{"sample_id": i, "collection_date": sim["dates"][i], "state": places[i]} for i in sim["dates"]]


@pytest.fixture(scope="module")
def sim():
    return simulate(n=16, length=200, seed=3)


def test_trait_pools_small_places_and_refuses_when_nothing_is_left(sim):
    prep = beast.prepare(sim["aln"], sim["dates"], "S")
    ids = [t["sample_id"] for t in prep["tips"]]
    places = {i: ("North" if k < 7 else "South" if k < 14 else "Tiny Place/2") for k, i in enumerate(ids)}
    tr = beast_dta.dta_trait(prep["tips"], _rows(sim, places), "state", 5)
    assert tr["ready"] and tr["pooled"] == ["Tiny Place/2"] and set(tr["labels"].values()) == {"North", "South", "Other"}
    assert all(c.replace("_", "").isalnum() for c in tr["states"])
    one = {i: "North" for i in ids}
    assert not beast_dta.dta_trait(prep["tips"], _rows(sim, one), "state", 5)["ready"]
    none = {i: "" for i in ids}
    assert "at least 4" in beast_dta.dta_trait(prep["tips"], _rows(sim, none), "state", 5)["reason"]


def _xml(sim, bssvs=True, jumps=True):
    prep = beast.prepare(sim["aln"], sim["dates"], "S")
    ids = [t["sample_id"] for t in prep["tips"]]
    places = {i: "ABC"[k % 3] for k, i in enumerate(ids)}
    tr = beast_dta.dta_trait(prep["tips"], _rows(sim, places), "state", 3, bssvs, jumps)
    return beast.build_xml(prep["tips"], "t", chain=1000, sample_every=10, trait=tr, cutoff=30.0), tr


def test_xml_with_a_trait_is_well_formed_and_has_the_bssvs_pieces(sim):
    x, tr = _xml(sim)
    root = ET.fromstring(x)
    assert len(root.findall(".//taxon/attr")) == 16 and {a.text for a in root.findall(".//taxon/attr")} == {"A", "B", "C"}
    model = root.find("svsComplexSubstitutionModel")
    assert model.find("rates/parameter").get("dimension") == "6" and model.find("rateIndicator/parameter").get("dimension") == "6"
    pp = root.find(".//poissonPrior")
    assert float(pp.get("mean")) == pytest.approx(math.log(2)) and pp.get("offset") == "2"
    assert root.find(".//markovJumpsTreeLikelihood") is not None and root.find(".//completeHistoryLogger") is not None
    assert root.find(".//bitFlipInSubstitutionModelOperator") is not None
    assert "location.indicators" in x and 'name="location.states"' in x


def test_xml_without_bssvs_or_jumps_drops_those_parts(sim):
    x, _ = _xml(sim, bssvs=False, jumps=False)
    root = ET.fromstring(x)
    assert root.find("complexSubstitutionModel") is not None and root.find("svsComplexSubstitutionModel") is None
    assert "indicators" not in x and root.find(".//poissonPrior") is None and root.find(".//ancestralTreeLikelihood") is not None
    assert root.find(".//markovJumpsTreeLikelihood") is None


def test_xml_without_a_trait_is_the_old_skygrid_xml(sim):
    prep = beast.prepare(sim["aln"], sim["dates"], "S")
    x = beast.build_xml(prep["tips"], "t", chain=1000, sample_every=10, cutoff=30.0)
    assert "location" not in x and ET.fromstring(x) is not None


def test_nucleotide_frequencies_sum_to_exactly_one():
    for seqs in (["AACGT" * 7 + "A"], ["ACGTTTGCA" * 11], ["AAAAAAAAAAAACCCCCCGGGT"]):
        assert abs(sum(beast._freqs(seqs)) - 1.0) < 1e-12


# ---------------------------------------------------------------- summaries from canned BEAST files
def _canned(tmp_path, ind_ab, n=200):
    """200 samples; indicator A->B is 1 in `ind_ab` of them; everything else 0 except B->A which is always 1. History: A->B jumps = 2 in every sample."""
    hdr = ["state", "posterior", "likelihood", "treeModel.rootHeight", "location.clock.rate", "location.nonZeroRates",
           "location.indicators.A.B", "location.indicators.B.A"]
    rows = []
    rng = __import__("numpy").random.default_rng(0)
    for k in range(n):
        rows.append([k * 10, -100 + rng.normal(), -90 + rng.normal(), 3 + rng.normal() * 0.1, 0.5 + rng.normal() * 0.01, 2 + (k % 2),
                     1 if k < ind_ab else 0, 1])
    (tmp_path / "x.log").write_text("# BEAST\n" + "\t".join(hdr) + "\n" + "\n".join("\t".join(str(v) for v in r) for r in rows) + "\n")
    (tmp_path / "x.history").write_text("# BEAST\nstate\ttotalChangeCount\tcompleteHistory_1\n" + "\n".join(
        f"{k * 10}\t2.0\t{{{{1,0.5,A,B}},{{1,0.7,A,B}}}} 2" for k in range(n)) + "\n")


NEXUS = """#NEXUS
Begin taxa;
Begin trees;
\tTranslate
\t\t1 t1,
\t\t2 t2,
\t\t3 t3,
\t\t4 t4
\t;
tree STATE_0 [&lnP=-1.0,posterior=-1.0] = [&R] ((1[&location="A"]:1.0,2[&location="A"]:1.0)[&location="A"]:2.0,(3[&location="B"]:1.0,4[&location="B"]:1.0)[&location="B"]:2.0)[&location="A"]:0.0;
tree STATE_10 [&lnP=-1.0,posterior=-1.0] = [&R] ((1[&location="A"]:1.0,3[&location="B"]:1.0)[&location="A"]:2.0,(2[&location="A"]:1.0,4[&location="B"]:1.0)[&location="B"]:2.0)[&location="B"]:0.0;
End;
"""


def test_routes_bayes_factors_and_jumps_from_canned_files(tmp_path):
    _canned(tmp_path, ind_ab=180)
    tips = [{"taxon": f"S{i}|S", "date": 2020.0} for i in range(1, 5)]
    tr = {"states": ["A", "B"], "labels": {"A": "North", "B": "South"}, "by_taxon": {t["taxon"]: "A" for t in tips}, "bssvs": True, "pooled": []}
    d = beast_dta.summarise_dta(tmp_path / "x.log", None, tmp_path / "x.history", tips, tr, burnin=0.0)
    r = {(x["from"], x["to"]): x for x in d["routes"]}
    ab = r[("North", "South")]
    assert float(ab["inclusion_posterior"]) == pytest.approx(0.9)
    assert ab["bayes_factor"] == "" and ab["supported"] == "n/a"                    # two places: both rates are forced, no Bayes factor exists
    assert "two places" in d["summary"]["notes"]
    assert float(ab["jumps_mean"]) == pytest.approx(2.0) and ab["jumps_lo"] == "2" and ab["jumps_hi"] == "2"
    assert r[("South", "North")]["inclusion_posterior"] == "1.0000"


def test_support_needs_both_the_bayes_factor_and_the_posterior(tmp_path, monkeypatch):
    monkeypatch.setattr(beast_dta, "bssvs_prior_inclusion", lambda K: {"q": 0.25, "exact": True, "k_distribution": {}, "expected_k": 0.5})
    tips = [{"taxon": f"S{i}|S", "date": 2020.0} for i in range(1, 5)]
    tr = {"states": ["A", "B"], "labels": {"A": "A", "B": "B"}, "by_taxon": {t["taxon"]: "A" for t in tips}, "bssvs": True, "pooled": []}
    _canned(tmp_path, ind_ab=180)                       # p = 0.9, q = 0.25 -> BF 27
    d = beast_dta.summarise_dta(tmp_path / "x.log", None, None, tips, tr, burnin=0.0, min_bf=3.0)
    assert {(x["from"], x["to"]): x["supported"] for x in d["routes"]}[("A", "B")] == "yes"
    _canned(tmp_path, ind_ab=60)                        # p = 0.3, BF 1.29: below 3 and below 0.5
    d = beast_dta.summarise_dta(tmp_path / "x.log", None, None, tips, tr, burnin=0.0, min_bf=3.0)
    assert {(x["from"], x["to"]): x["supported"] for x in d["routes"]}[("A", "B")] == "no"


def test_cluster_tmrca_monophyly_and_node_locations_from_hand_made_trees(tmp_path):
    _canned(tmp_path, ind_ab=100)
    (tmp_path / "x.trees").write_text(NEXUS)
    tips = [{"taxon": f"S{i}|S", "date": 2020.0} for i in range(1, 5)]
    tr = {"states": ["A", "B"], "labels": {"A": "North", "B": "South"}, "by_taxon": {t["taxon"]: "A" for t in tips}, "bssvs": True, "pooled": []}
    clusters = {"S_1": ["S1|S", "S2|S"], "S_2": ["S3|S", "S4|S"]}
    d = beast_dta.summarise_dta(tmp_path / "x.log", tmp_path / "x.trees", None, tips, tr, burnin=0.0, clusters=clusters)
    c = {x["cluster"]: x for x in d["clusters"]}
    # tree 1: {S1,S2} is a clade whose MRCA is at height 1 (age 2019); tree 2: they join at the root, height 3 (age 2017). Mean age 2018.
    assert float(c["S_1"]["tmrca_mean"]) == pytest.approx(2018.0) and float(c["S_1"]["monophyly_posterior"]) == pytest.approx(0.5) and c["S_1"]["n_trees"] == 2
    assert float(c["S_1"]["tmrca_lo"]) == pytest.approx(2017.0) and float(c["S_1"]["tmrca_hi"]) == pytest.approx(2019.0)
    nodes = {x["node"]: x for x in d["nodes"]}
    assert nodes["root"]["location_top"] in ("North", "South") and nodes["root"]["location_probs"] == "North:0.500;South:0.500"
    assert float(nodes["root"]["age_mean"]) == pytest.approx(2017.0)


def test_short_chains_are_flagged_not_converged_and_files_have_fixed_names(tmp_path):
    _canned(tmp_path, ind_ab=100, n=30)
    tips = [{"taxon": f"S{i}|S", "date": 2020.0} for i in range(1, 5)]
    tr = {"states": ["A", "B"], "labels": {"A": "A", "B": "B"}, "by_taxon": {t["taxon"]: "A" for t in tips}, "bssvs": True, "pooled": ["Zed"]}
    d = beast_dta.summarise_dta(tmp_path / "x.log", None, tmp_path / "x.history", tips, tr, burnin=0.1, chain_length=300)
    assert d["converged"] is False and "NOT CONVERGED" in d["summary"]["notes"] and "Zed" in d["summary"]["notes"]
    beast_dta.write_dta(d, tmp_path, "S")
    for f in ("S_dta_routes.tsv", "S_dta_nodes.tsv", "S_dta_clusters.tsv", "S_dta_summary.tsv", "DTA_CAVEATS.txt"):
        assert (tmp_path / f).exists(), f
    head = (tmp_path / "S_dta_routes.tsv").read_text().splitlines()[0]
    assert head.split("\t") == ["from", "to", "jumps_mean", "jumps_lo", "jumps_hi", "inclusion_posterior", "bayes_factor", "supported"]
    assert "panmictic" in (tmp_path / "DTA_CAVEATS.txt").read_text()


def test_a_trait_that_cannot_run_writes_a_status_and_the_skygrid_still_runs(tmp_path, sim):
    from genosuv.seqio import write_fasta
    write_fasta(sim["aln"], tmp_path / "S.aln.fasta")
    rows = [{"sample_id": i, "collection_date": d, "state": "OnlyOne"} for i, d in sim["dates"].items()]
    r = beast.analyse_segment(tmp_path / "S.aln.fasta", rows, tmp_path, "S", None, None, run=False, trait="state", min_dated=10)
    assert r["status"] == "xml_only"
    s = (tmp_path / "S_dta_summary.tsv").read_text()
    assert "not_run" in s and "fewer than two places" in s
    assert "location" not in (tmp_path / "beast_S.xml").read_text()


# ---------------------------------------------------------------- real BEAST (short chain: checks the XML runs and the outputs parse)
@pytest.mark.skipif(beast.find_beast("beast") is None, reason="BEAST is not installed")
def test_real_beast_runs_the_trait_xml_and_the_summary_reads_it(tmp_path):
    s = simulate(n=24, length=300, seed=11, trait=dict(states=["A", "B", "C"], rates={("A", "B"): 0.3, ("B", "C"): 0.25}, root="A"))
    prep = beast.prepare(s["aln"], s["dates"], "S")
    places = {i: s["places"][i] for i in s["places"]}
    rows = [{"sample_id": i, "collection_date": s["dates"][i], "state": places[i]} for i in s["dates"]]
    tr = beast_dta.dta_trait(prep["tips"], rows, "state", 3)
    if not tr["ready"]:
        pytest.skip("the simulated tips did not fill two places")
    xml = beast.build_xml(prep["tips"], "t", chain=4000, sample_every=40, trait=tr, cutoff=40.0)
    (tmp_path / "t.xml").write_text(xml)
    r = beast.run_beast(tmp_path / "t.xml", tmp_path, "t", timeout=600)
    assert r["ok"], r.get("error") or r.get("log_tail")
    d = beast_dta.summarise_dta(tmp_path / "t.log", tmp_path / "t.trees", tmp_path / "t.history", prep["tips"], tr, 0.1, 3.0)
    assert d["summary"]["status"] in ("done", "done_not_converged") and len(d["routes"]) == len(tr["states"]) * (len(tr["states"]) - 1)
    assert d["nodes"] and d["nodes"][0]["kind"] == "root"
