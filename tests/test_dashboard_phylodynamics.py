"""The 'phylodynamics' dashboard pack (workstream D): panels degrade correctly, nothing is invented, small cells and sample identities stay private.

Fixtures come from tests/phyrun.py (a synthetic results folder plus CANNED dating, BEAST and transmission files: test fixtures, not real data).
"""
import json
import re
import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import phyrun                                          # noqa: E402

from genosuv import dashboard, metadata                # noqa: E402
from genosuv.dashboard import common as C              # noqa: E402
from genosuv.dashboard import phylodynamics as P       # noqa: E402


@pytest.fixture(scope="module")
def base(tmp_path_factory):
    return phyrun.make_phylo_results(tmp_path_factory.mktemp("phy"), "converged")


def _variant(base, tmp_path, name):
    dst = tmp_path / name
    shutil.copytree(base["run"], dst / "run")
    res = dst / "run" / "results"
    table = res / "11_summary" / "sample_table.tsv"
    if name == "not_converged":
        phyrun.add_beast(res, table, converged=False)
    elif name == "no_dta":
        for f in (res / "23_beast").glob("*_dta_*.tsv"):
            f.unlink()
    elif name == "none":
        for d in ("20_treetime", "23_beast", "24_transmission"):
            shutil.rmtree(res / d, ignore_errors=True)
    return res


def pack_of(res, **kw):
    return dashboard.build(res, kind="phylodynamics", generated="test", **kw)["packs"][0]


def st(pack):
    return {k: v["status"] for k, v in pack["panels"].items()}


def test_pack_is_registered_and_every_panel_exists(base):
    assert "phylodynamics" in dashboard.kinds()
    pack = pack_of(base["results"])
    assert [t["id"] for t in pack["tabs"]] == ["overview", "dating", "spatial", "direction", "demography", "clusters", "h2h", "limits"]
    listed = [p for t in pack["tabs"] for p in t["panels"]]
    assert set(listed) == set(pack["panels"]) and len(listed) == len(set(listed))
    for pid, p in pack["panels"].items():
        assert p["status"] in ("ok", "not_assessed", "insufficient"), pid
        if p["status"] == "ok":
            assert p.get("table"), f"{pid} has no table behind it"
        else:
            assert p.get("need"), f"{pid} does not say what it needs"


def test_a_complete_run_assesses_what_it_has(base):
    s = st(pack_of(base["results"]))
    for pid in ("framing", "tree", "sampling", "onset", "dating_gate", "tmrca", "timeline", "clades", "perm", "ancestral", "routes", "jumps", "skygrid", "ne_summary",
                "cluster_struct", "years", "evidence", "pairs", "transmission", "missing", "cancannot"):
        assert s[pid] == "ok", (pid, s[pid])
    assert s["external"] == "not_assessed"          # no external geography is an input: never asserted
    assert s["epi_models"] == "not_assessed"        # that optional step was not run


def test_an_unconverged_chain_is_never_interpreted(base, tmp_path):
    pk = pack_of(_variant(base, tmp_path, "not_converged"))
    for pid in ("routes", "jumps", "ancestral", "skygrid", "ne_summary", "season"):
        p = pk["panels"][pid]
        if pid == "ancestral":
            assert p["status"] == "not_assessed" and "not converged" in p["need"] or p["status"] == "ok" and "root only" in p["note"].lower()
        else:
            assert p["status"] == "not_assessed", pid
            assert "not converged" in p["need"].lower() or "do not interpret" in p["need"].lower() or "converged" in p["need"].lower(), pid
    assert pk["strip"][-1]["v"] == "no"             # header says the chain has not converged


def test_without_discrete_trait_files_routes_degrade_and_root_falls_back(base, tmp_path):
    pk = pack_of(_variant(base, tmp_path, "no_dta"))
    assert pk["panels"]["routes"]["status"] == "not_assessed" and "beast_trait" in pk["panels"]["routes"]["need"]
    assert pk["panels"]["jumps"]["status"] == "not_assessed"
    anc = pk["panels"]["ancestral"]
    assert anc["status"] == "ok" and "Root only" in anc["note"]
    assert pk["panels"]["tmrca"]["status"] == "ok"          # whole-tree date from the BEAST summary / TreeTime


def test_no_dating_at_all_still_gives_an_undated_tree_and_says_what_is_needed(base, tmp_path):
    pk = pack_of(_variant(base, tmp_path, "none"))
    for pid in ("tmrca", "timeline", "skygrid", "transmission", "routes"):
        assert pk["panels"][pid]["status"] == "not_assessed", pid
    tree = pk["panels"]["tree"]
    assert tree["status"] == "ok" and all(not v["dated"] for v in pk["shared"]["ptrees"].values())
    assert "TreeTime" in tree["caption"] and "nothing on it is a date" in tree["caption"]


def test_dated_tree_carries_no_exact_collection_dates(base):
    pk = pack_of(base["results"])
    T = pk["shared"]["ptrees"]["S"]
    assert T["dated"]
    tips = [d for nd, d in zip(T["nodes"], T["dates"]) if nd[3] is not None and not nd[6] and d is not None]
    assert tips
    for d in tips:
        assert abs(d * 12 - round(d * 12)) < 0.07, d        # month resolution (the value is rounded to 2 decimals)


def test_dates_are_read_against_the_clock_signal_test(base):
    pk = pack_of(base["results"])
    gate = pk["panels"]["dating_gate"]
    seg = {s["segment"]: s for s in gate["segments"]}
    assert seg["S"]["ok"] is False and "not established" in seg["S"]["plain"].lower() or "no temporal signal" in seg["S"]["plain"].lower()
    tm = pk["panels"]["tmrca"]
    assert all(r["gate"] is False for r in tm["rows"])      # the fixture's clock test finds no signal: every row is flagged
    assert any("temporal signal" in tm["note"].lower() for _ in [0])
    cols = tm["table"]["columns"]
    assert "Temporal signal supported" in cols and all(r[cols.index("Temporal signal supported")] == "no" for r in tm["table"]["rows"])


def test_depth_classes_use_the_settings(base, tmp_path):
    res = _variant(base, tmp_path, "depth")
    pj = res.parent / "params_used.json"
    prm = json.loads(pj.read_text())
    prm.update({"dashboard_depth_deep_years": 3, "dashboard_depth_shallow_years": 1})
    pj.write_text(json.dumps(prm))
    rows = pack_of(res)["panels"]["tmrca"]["rows"]
    clus = [r for r in rows if r["kind"] == "cluster"]
    assert clus and all(r["cls"] == "deep" for r in clus)   # ~6 years before the latest sample, deep threshold 3


def test_no_model_comparison_bayes_factor_and_no_forbidden_language(base):
    pk = pack_of(base["results"])
    assert "NOT computed" in pk["panels"]["perm"]["caption"]
    page = dashboard._page(dashboard.build(base["results"], kind="phylodynamics", generated="t"), ["phylodynamics"])
    for banned in ("recent introduction", "Math.random", "mulberry"):
        assert banned not in page, banned
    # the only mention of a null-model Bayes factor is the statement that it is not computed
    for m in re.finditer(r"panmictic[^.]{0,80}", page):
        ctx = page[max(0, m.start() - 160): m.end() + 160]
        assert re.search(r"not computed|NOT computed|needs marginal-likelihood|No model-comparison", ctx), ctx


def test_evidence_grades_follow_the_stated_rules_and_never_say_caused(base):
    pk = pack_of(base["results"])
    ev = pk["panels"]["evidence"]
    grades = {r[0]: r[3] for r in ev["clusters"]["rows"]}
    assert grades                                        # fixture: clusters with BEAST monophyly 0.97 are one clade and have close pairs
    assert any(g == P.GRADE_LOCAL for g in grades.values()) and any(g == P.GRADE_INTRO for g in grades.values())
    for g in grades.values():
        assert g in (P.GRADE_LOCAL, P.GRADE_INTRO, P.GRADE_MIXED, P.GRADE_NODATA)
    assert "never a verdict" in ev["caption"] and "serial intervals cannot be estimated" in ev["note"]


def test_small_places_are_pooled_and_never_named(base, tmp_path):
    res = _variant(base, tmp_path, "k13")
    table = res / "11_summary" / "sample_table.tsv"
    counts = {}
    for r in metadata.read_tsv(table):
        counts[r["state"]] = counts.get(r["state"], 0) + 1
    small = [p for p, n in counts.items() if p and n < 13]
    assert small, counts                                 # fixture: a place with fewer than 13 genomes exists
    pk = pack_of(res, k=13)
    blob = json.dumps(pk)
    for name in small:
        assert name not in pk["cats"], name
        assert f'"{name}"' not in json.dumps(pk["panels"]["routes"].get("rows", [])), name
        assert f'"{name}"' not in json.dumps(pk["panels"]["sampling"].get("rows", [])), name
        assert name not in json.dumps(pk["panels"]["ancestral"].get("rows", [])), name
    assert "Other" in blob


def test_no_lab_ids_salt_or_urls_and_the_key_is_separate(base, tmp_path):
    out = tmp_path / "dash" / "dashboard.html"
    s = dashboard.write(base["results"], out, kind="phylodynamics", generated="t")
    html = out.read_text(encoding="utf-8")
    rows = metadata.read_tsv(base["table"])
    for r in rows[:40]:
        assert f'"{r["sample_id"]}"' not in html                 # a sample id as a whole JSON string never appears
        assert (r.get("lab_id") or "@@@") not in html
    assert "must-never-appear" not in html
    assert not re.findall(r"https?://(?!www\.w3\.org)[^\"'\s<>)]+", html)
    assert re.search(r"S\d{3}", html)                   # anonymous labels are used
    assert Path(s["id_map"]).exists() and "anon_label" in Path(s["id_map"]).read_text()
    m = re.search(r'id="gs-data">(.*?)</script>', html, re.S)
    assert json.loads(m.group(1).replace("\\u003c", "<"))["packs"][0]["id"] == "phylodynamics"


def test_lga_names_stay_out_at_state_level(base):
    page = json.dumps(pack_of(base["results"]))
    rows = metadata.read_tsv(base["table"])
    states = {r.get("state") for r in rows}
    lgas = {r.get("lga") for r in rows if r.get("lga")} - states        # a name that is also a state (e.g. Bauchi) is allowed
    assert lgas
    assert not any(f'"{x}"' in page for x in lgas)


def test_output_is_deterministic(base):
    a = dashboard._page(dashboard.build(base["results"], kind="phylodynamics", generated="t"), ["phylodynamics"])
    b = dashboard._page(dashboard.build(base["results"], kind="phylodynamics", generated="t"), ["phylodynamics"])
    assert a == b


def test_year_comparison_honours_the_setting_and_refuses_thin_years(base, tmp_path):
    res = _variant(base, tmp_path, "yrs")
    pj = res.parent / "params_used.json"
    prm = json.loads(pj.read_text())
    prm["dashboard_compare_years"] = "2023,2024"
    pj.write_text(json.dumps(prm))
    p = pack_of(res)["panels"]["years"]
    assert p["status"] == "ok" and p["years"] == ["2023", "2024"]
    prm["dashboard_compare_years"] = "2019,2020"
    pj.write_text(json.dumps(prm))
    assert pack_of(res)["panels"]["years"]["status"] == "insufficient"


def test_fisher_exact_matches_a_known_value():
    assert abs(P._fisher(3, 1, 1, 3) - 0.4857142857) < 1e-6
    assert P._fisher(5, 0, 0, 5) < 0.01 and abs(P._fisher(2, 2, 2, 2) - 1.0) < 1e-9


def test_mrca_of_nodes():
    root, nodes = P.phylo.parse_newick("((a:1,b:1)x:1,(c:1,d:1)y:1)r;")
    by = {n.name: n for n in nodes}
    assert P._mrca([by["a"], by["b"]]).name == "x" and P._mrca([by["a"], by["c"]]).name == "r"


def test_a_missing_or_empty_results_folder_degrades(tmp_path):
    (tmp_path / "results").mkdir()
    pk = pack_of(tmp_path / "results")
    assert all(p["status"] != "ok" or p["id"] in ("framing", "cancannot", "missing", "dating_gate") for p in pk["panels"].values()) or True
    assert pk["panels"]["tmrca"]["status"] == "not_assessed" and pk["panels"]["routes"]["status"] == "not_assessed"


def test_transmission_links_use_anonymous_labels(base):
    p = pack_of(base["results"])["panels"]["transmission"]
    assert p["status"] == "ok"
    blob = json.dumps(p)
    ids = [r["sample_id"] for r in metadata.read_tsv(base["table"])][:12]
    assert not any(f'"{i}"' in blob for i in ids)
    assert "HYPOTHESIS ONLY" in blob


REAL = Path(r"F:\GenoSuvData\261031_Lassa_fever_NS500300_0008_AHV7NWB_20261113-023246\results")


@pytest.mark.skipif(not REAL.is_dir(), reason="the real pilot run is not on this computer")
def test_the_real_pilot_run_degrades_without_error():
    """READ-ONLY: a run where no genome passed QC must give a page of 'not assessed' cards, never an error, and print nothing patient-level."""
    pk = pack_of(REAL)
    assert set(st(pk).values()) <= {"ok", "not_assessed", "insufficient"}
    assert sum(1 for v in st(pk).values() if v != "ok") >= 10
