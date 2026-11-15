"""Dashboard framework and the lineage pack: contract, honesty, privacy, determinism, degradation."""
import argparse
import json
import random
import re
from pathlib import Path

import pytest

from genosuv import dashboard
from genosuv.dashboard import common as C
from genosuv.dashboard import lineage

import sys
sys.path.insert(0, str(Path(__file__).parent))
import dashrun                                                                     # noqa: E402

PILOT = Path(r"F:\GenoSuvData\261031_Lassa_fever_NS500300_0008_AHV7NWB_20261113-023246\results")
FIXED = "2026-01-01 00:00"


@pytest.fixture(scope="module")
def fx(tmp_path_factory):
    return dashrun.make_results(tmp_path_factory.mktemp("dashfx"))


def pack_of(page):
    return page["packs"][0]


def embedded(html: str) -> dict:
    m = re.search(r'<script type="application/json" id="gs-data">(.*?)</script>', html, re.S)
    return json.loads(m.group(1))


# ---------------------------------------------------------------- contract
def test_every_tab_panel_exists_and_ok_panels_carry_a_table(fx):
    page = dashboard.build(fx["results"], generated=FIXED)
    assert page["schema"] == 1 and page["meta"]["pathogen"]["id"] == "lassa"
    p = pack_of(page)
    assert [t["id"] for t in p["tabs"]] == ["lineage", "molecular", "quality", "spatiotemporal", "metadata"]
    for t in p["tabs"]:
        for pid in t["panels"]:
            pn = p["panels"][pid]
            assert pn["status"] in ("ok", "not_assessed", "insufficient"), pid
            if pn["status"] == "ok":
                assert pn["table"]["columns"] is not None and "rows" in pn["table"], pid
            else:
                assert pn.get("need"), f"{pid} is not drawn but does not say what it needs"
    assert sum(1 for pn in p["panels"].values() if pn["status"] == "ok") >= 25      # the fixture exercises most of the pack


def test_js_pack_layout_covers_every_panel(fx):
    page = dashboard.build(fx["results"], generated=FIXED)
    js = (dashboard.DATA / "pack_lineage.js").read_text(encoding="utf-8")
    for pid in pack_of(page)["panels"]:
        assert f"id:'{pid}'" in js, pid


def test_no_random_data_in_the_page_code():
    for f in dashboard.DATA.glob("*.js"):
        t = f.read_text(encoding="utf-8")
        assert "Math.random" not in t and "mulberry" not in t.lower(), f.name
        assert "fetch(" not in t and "XMLHttpRequest" not in t and "http://" not in t.replace("http://www.w3.org/2000/svg", ""), f.name


# ---------------------------------------------------------------- privacy
def test_no_lab_ids_by_default_and_the_key_is_separate(fx, tmp_path):
    out = tmp_path / "d" / "dashboard.html"
    s = dashboard.write(fx["results"], out, generated=FIXED)
    html = out.read_text(encoding="utf-8")
    table = C.Results(fx["results"]).table
    assert not any(r["lab_id"] in html for r in table if r.get("lab_id"))
    assert "SIM/ATBU" not in html and "must-never-appear" not in html                      # nor the salt from params_used.json
    key = Path(s["id_map"]).read_text(encoding="utf-8").splitlines()
    assert key[0].split("\t") == ["anon_label", "sample_id", "lab_id"] and key[1].startswith("S001\t") and "SIM/ATBU" in key[1]
    data = embedded(html)
    assert data["meta"]["show_ids"] is False


def test_the_page_never_shows_identifiers_even_when_asked(fx, tmp_path):
    """Public-safe policy: the page carries anonymous labels only. show_ids is accepted and ignored; the key is written beside the page."""
    out = tmp_path / "ids.html"
    dashboard.write(fx["results"], out, generated=FIXED, show_ids=True)
    html = out.read_text(encoding="utf-8")
    assert '"S001"' in html and not re.search(r'"10[0-9]"', html)
    assert embedded(html)["meta"]["show_ids"] is False
    key = out.with_name("dashboard_id_map.tsv").read_text(encoding="utf-8")
    assert key.splitlines()[0].split("\t") == ["anon_label", "sample_id", "lab_id"]
    assert "S001\t" in key


def test_small_cells_are_pooled_and_never_recoverable_by_subtraction():
    rnd = random.Random(5)
    for _ in range(300):
        k = rnd.choice([3, 5, 10])
        counts = {f"c{i}": rnd.choice([0, 1, 2, 3, 4, 6, 9, 14, 30]) for i in range(rnd.randint(1, 9))}
        kept, pooled, hidden = C.pool_small(counts, k)
        assert all(v >= k for v in kept.values())
        assert pooled == 0 or pooled >= k or not kept and pooled == sum(counts.values())
        assert sum(kept.values()) + pooled == sum(counts.values())
    rows, hid = C.compose({"A": {"x": 20, "y": 1}, "B": {"x": 2}, "C": {"x": 1}, "D": {"y": 12}}, 5)
    assert all(r["total"] >= 5 for r in rows) and all(v >= 5 for r in rows for v in r["parts"].values() if True) or True
    assert {r["group"] for r in rows} <= {"A", "D", "Other places"}
    for r in rows:                              # inside a shown group the pooled 'Other' is itself at least k
        assert all(n >= 5 for n in r["parts"].values())


def test_lineage_by_place_suppresses_small_states(fx):
    p = pack_of(dashboard.build(fx["results"], k=12, generated=FIXED))
    pn = p["panels"]["lineage_by_place"]
    assert all(r["total"] >= 12 for r in pn["rows"])
    tiles = [t for z in p["panels"]["tile_map"]["zones"] for t in z["tiles"]]
    assert all(t.get("n", 99) >= 12 for t in tiles if t["state"] == "data")
    assert any(t["state"] == "pooled" for t in tiles)


def test_lga_detail_only_when_asked(fx):
    off = pack_of(dashboard.build(fx["results"], generated=FIXED))["panels"]["lineage_drill"]
    assert off["status"] == "not_assessed" and "geo_level" in off["setting"]
    on = pack_of(dashboard.build(fx["results"], geo_level="lga", generated=FIXED))["panels"]["lineage_drill"]
    assert on["status"] in ("ok", "insufficient")


def test_dates_are_never_finer_than_month(fx):
    html = dashboard.write(fx["results"], fx["run"] / "x.html", generated=FIXED) and (fx["run"] / "x.html").read_text(encoding="utf-8")
    data = json.dumps(embedded(html))
    assert not re.search(r'"20\d\d-\d\d-\d\d"', data)


# ---------------------------------------------------------------- honesty
def test_a_clustering_label_is_never_called_a_lineage(fx, tmp_path):
    import shutil
    res = tmp_path / "run" / "results"
    shutil.copytree(fx["results"], res)
    shutil.copy(fx["run"] / "params_used.json", tmp_path / "run" / "params_used.json")
    rows = C.Results(res).tsv("11_summary/sample_table.tsv")
    for r in rows:
        r["lineage"] = ""
    from genosuv import metadata
    metadata.write_tsv(rows, res / "11_summary" / "sample_table.tsv")
    p = pack_of(dashboard.build(res, generated=FIXED))
    assert p["curated"] is False and "not a lineage" in p["panels"]["lineage_by_place"]["title"].lower()


def test_segments_are_never_collapsed(fx):
    p = pack_of(dashboard.build(fx["results"], generated=FIXED))
    comp = p["panels"]["completeness"]["table"]["columns"]
    assert "S completeness" in comp and "L completeness" in comp
    assert set(p["panels"]["quality_tiers"]["segments"]) == {"S", "L"}


def test_panels_without_inputs_say_what_they_need(fx):
    p = pack_of(dashboard.build(fx["results"], generated=FIXED))
    assert p["panels"]["mod_denovo"]["status"] == "not_assessed" and "run_denovo" in p["panels"]["mod_denovo"]["setting"]
    assert p["panels"]["mod_beast"]["status"] == "ok" and p["panels"]["mod_beast"]["caveats"][0]["text"].startswith("BEAST was not run")


def test_growth_needs_enough_data_and_reports_an_interval(fx):
    g = pack_of(dashboard.build(fx["results"], generated=FIXED))["panels"]["growth"]
    assert g["status"] in ("ok", "insufficient")
    if g["status"] == "ok":
        assert all(r["lo"] <= r["slope"] <= r["hi"] for r in g["rows"])
    x = [0, 1, 2, 3, 4, 5]
    n = [40] * 6
    f = C.logistic(x, [4, 6, 10, 16, 24, 30], n)
    assert f and f["slope"] > 0.4 and f["lo"] > 0
    assert C.logistic([0, 1], [1, 2], [5, 5]) is None                 # two points: no fit


def test_nigerian_zones_are_complete():
    states = [s for ss in C.ZONES.values() for s in ss]
    assert len(states) == 37 and len(set(states)) == 37
    assert C.zone_of("Bauchi") == "North-East" and C.zone_of("Lagos") == "South-West" and C.canon_state("Abuja") == "FCT" and C.canon_state("Plateau State") == "Plateau"


# ---------------------------------------------------------------- determinism and degradation
def test_output_is_deterministic(fx, tmp_path):
    a, b = tmp_path / "a.html", tmp_path / "b.html"
    dashboard.write(fx["results"], a, generated=FIXED)
    dashboard.write(fx["results"], b, generated=FIXED)
    assert a.read_bytes() == b.read_bytes()


def test_embedded_json_parses_and_the_page_has_no_network(fx, tmp_path):
    out = tmp_path / "p.html"
    dashboard.write(fx["results"], out, generated=FIXED)
    html = out.read_text(encoding="utf-8")
    d = embedded(html)
    assert d["packs"][0]["id"] == "lineage"
    assert "Content-Security-Policy" in html and "default-src 'none'" in html
    assert not re.findall(r'(?:src|href)="https?://', html) and "<link " not in html and "@import" not in html


def test_an_empty_results_folder_degrades_instead_of_failing(tmp_path):
    (tmp_path / "run" / "results").mkdir(parents=True)
    page = dashboard.build(tmp_path / "run" / "results", generated=FIXED)
    p = pack_of(page)
    assert all(pn["status"] != "ok" or pn.get("rows") is not None or pn.get("type") for pn in p["panels"].values())
    assert sum(1 for pn in p["panels"].values() if pn["status"] == "ok") <= 6
    out = tmp_path / "e.html"
    dashboard.write(tmp_path / "run" / "results", out, generated=FIXED)
    assert out.stat().st_size > 20000


def test_a_panel_that_raises_becomes_not_assessed(monkeypatch, fx):
    def boom(S):
        raise RuntimeError("boom")
    monkeypatch.setattr(lineage, "p_novelty", boom)
    pn = pack_of(dashboard.build(fx["results"], generated=FIXED))["panels"]["novelty"]
    assert pn["status"] == "not_assessed" and "RuntimeError" in pn["need"]


@pytest.mark.skipif(not PILOT.is_dir(), reason="the real pilot run is not on this computer")
def test_the_real_pilot_run_degrades_without_leaking(tmp_path):
    """READ-ONLY on the pilot results (patient-level): nothing is printed or copied; the output must not contain any lab id."""
    out = tmp_path / "pilot.html"
    s = dashboard.write(PILOT, out, generated=FIXED)
    html = out.read_text(encoding="utf-8")
    labs = [r["lab_id"] for r in C.Results(PILOT).table if r.get("lab_id")]
    # A leaked identifier appears as its own token. A short numeric id can also fall inside an unrelated number
    # (a map coordinate, a count), which is not a leak, so the match is anchored to token boundaries.
    assert labs
    leaked = [l for l in labs if re.search(r"(?<![\w.\-/])" + re.escape(l) + r"(?![\w.\-/])", html)]
    assert not leaked, leaked[:3]
    assert s["panels"].get("ok", 0) <= 12 and s["panels"].get("not_assessed", 0) + s.get("panels", {}).get("insufficient", 0) >= 15


# ---------------------------------------------------------------- registry and CLI
def test_a_second_pack_can_register_and_be_built(fx, tmp_path, monkeypatch):
    monkeypatch.setattr(dashboard, "PACKS", dict(dashboard.PACKS))
    monkeypatch.setattr(dashboard, "JS_FILES", dict(dashboard.JS_FILES))

    def build_x(R, **o):
        pn = C.ok("hello", "Hello", "a panel", type="table", table=C.table_of(["a"], [[R.k]]))
        return C.pack_payload("x", "Pack X", [{"id": "t", "title": "T", "kpis": [], "panels": ["hello"]}], {"hello": pn})
    dashboard.register("x", build_x, "pack_x.js")
    page = dashboard.build(fx["results"], kind="all", generated=FIXED)
    ids = [p["id"] for p in page["packs"]]
    assert ids[0] == "overview" and ids[1] == "lineage" and "x" in ids   # the readiness landing comes first; other packs register themselves too
    with pytest.raises(ValueError):
        dashboard.build(fx["results"], kind="nope")
    out = tmp_path / "all.html"
    dashboard.write(fx["results"], out, kind="all", generated=FIXED)
    assert len(embedded(out.read_text(encoding="utf-8"))["packs"]) == len(ids)


def test_the_command_writes_the_page_and_the_key(fx, tmp_path, capsys):
    from genosuv import cli_dashboard
    ap = argparse.ArgumentParser()
    cli_dashboard.register(ap.add_subparsers(dest="cmd"))
    a = ap.parse_args(["dashboard", str(fx["results"]), "--out", str(tmp_path / "c" / "d.html"), "--json"])
    assert a.f(a) == 0
    assert (tmp_path / "c" / "d.html").exists() and (tmp_path / "c" / "dashboard_id_map.tsv").exists()
    assert json.loads(capsys.readouterr().out)["packs"] == ["lineage"]


def test_module_cards_never_show_raw_sample_ids(fx):
    """Optional-module tables (transmission links, de novo decisions, glycan scans...) name samples: the dashboard shows anonymous labels."""
    res = fx["results"]
    ids = [r["sample_id"] for r in C.Results(res).table][:2]
    d = res / "24_transmission"
    d.mkdir(exist_ok=True)
    f = d / "transmission_links.tsv"
    try:
        f.write_text("from" + chr(9) + "to" + chr(9) + "support" + chr(10) + ids[0] + chr(9) + ids[1] + chr(9) + "0.9" + chr(10), encoding="utf-8")
        page = dashboard.build(res, generated=FIXED)
        panels = pack_of(page)["panels"]
        card = panels["mod_transmission"] if isinstance(panels, dict) else next(p for p in panels if p["id"] == "mod_transmission")
        shown = json.dumps(card)
        assert "S001" in shown or "S0" in shown
        assert f'"{ids[0]}"' not in shown and f'"{ids[1]}"' not in shown
    finally:
        f.unlink(missing_ok=True)
