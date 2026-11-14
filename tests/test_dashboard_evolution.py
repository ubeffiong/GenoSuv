"""The 'evolution' dashboard pack: planted truth, honesty, privacy, degradation."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

from genosuv import dashboard
from genosuv.dashboard import common as C
from genosuv.dashboard import evolution

sys.path.insert(0, str(Path(__file__).parent))
import evorun                                                                       # noqa: E402

PILOT = Path(r"F:\GenoSuvData\261031_Lassa_fever_NS500300_0008_AHV7NWB_20261113-023246\results")
TABS = ["gate", "isnv", "reassort", "recomb", "validation", "clinical", "limits"]


@pytest.fixture(scope="module")
def fx(tmp_path_factory):
    return evorun.make_results(tmp_path_factory.mktemp("evofx"))


@pytest.fixture(scope="module")
def pack(fx):
    return dashboard.build(fx["results"], kind="evolution")["packs"][0]


def test_registered_and_every_tab_panel_exists(pack):
    assert "evolution" in dashboard.kinds()
    assert [t["id"] for t in pack["tabs"]] == TABS
    for t in pack["tabs"]:
        for p in t["panels"]:
            assert pack["panels"][p]["status"] in ("ok", "not_assessed", "insufficient")
    for p in pack["panels"].values():
        if p["status"] == "ok" and p["type"] not in ("ev_text",):
            assert "table" in p, p["id"]


def test_js_layout_covers_every_panel(pack):
    js = (Path(dashboard.__file__).parent.parent / "data" / "dashboard" / "pack_evolution.js").read_text(encoding="utf-8")
    for p in pack["panels"]:
        assert f"id:'{p}'" in js, p
    assert "Math.random" not in js


def test_depth_gate_recovers_planted_failures(fx, pack):
    gated = set(fx["ids"]) - {s for i, s in enumerate(fx["ids"]) if i % evorun.PLANTED["shallow_every"] == 0}
    E = evolution._E(C.Results(fx["results"]))
    assert set(E.gated) <= gated                                           # every planted L-shallow sample is excluded
    got = {r["label"]: r["value"] for r in pack["panels"]["gate_breakdown"]["rows"]}
    assert got["All segments reach the depth"] == len(E.gated)
    assert any(k.startswith("Only S") for k in got)                       # planted: S passes, L does not


def test_burden_follows_planted_depth(pack):
    p = pack["panels"]["isnv_capture"]
    assert p["status"] == "ok"
    assert all(v is not None and v > 0.5 for v in p["rho"].values())       # planted: burden rises with depth


def test_cascade_counts_are_the_files(fx, pack):
    rows = {r["label"]: r["value"] for r in pack["panels"]["isnv_cascade"]["rows"]}
    n = len(fx["ids"])
    assert rows["frequency below the setting"] == 2 * n and rows["depth below the setting"] == 2 * n
    assert rows["kept as an iSNV"] == sum(fx["burden"].values())


def test_screens_are_never_called_findings(fx, pack):
    t = json.dumps(pack["panels"]["recomb_table"]) + json.dumps(pack["panels"]["val_status"]) + json.dumps(pack["panels"]["reassort_hits"])
    assert "screen hit" in t.lower() or "supported, not confirmed" in t
    assert "reassortant confirmed" not in t and "recombinant confirmed" not in t


def test_validation_record_is_read_and_free_text_never_shown(fx, pack):
    s = json.dumps(pack["panels"]["val_detail"])
    assert "not_supported" in s and "free text must never show" not in json.dumps(pack)
    v = {r["label"]: r["value"] for r in pack["panels"]["val_status"]["rows"]}
    assert v.get("not supported by reads") == 1


def test_privacy_no_ids_dates_or_parents_leak(fx, pack):
    blob = json.dumps(pack)
    for sid in fx["ids"][:40]:
        assert f'"{sid}"' not in blob and f"{sid}|S" not in blob
    assert "must-never-appear" not in blob
    assert not any(c in json.dumps(pack["panels"]["recomb_table"]) for c in ("collection_date", "onset"))


def test_clinical_panels_pool_small_groups_and_hits_are_not_joined(fx, pack):
    t = pack["panels"]["clin_outcome"]
    if t["status"] == "ok":
        for r in t["table"]["rows"]:
            n = r[1]
            assert n == "" or n >= 5 or "pooled" in str(r[0])
    assert "identify a person" in json.dumps(pack["panels"]["clin_context"])


def test_deterministic_and_self_contained(fx, tmp_path):
    a, b = tmp_path / "a.html", tmp_path / "b.html"
    dashboard.write(fx["results"], a, kind="evolution", generated="2026-01-01 00:00")
    dashboard.write(fx["results"], b, kind="evolution", generated="2026-01-01 00:00")
    assert a.read_bytes() == b.read_bytes()
    html = a.read_text(encoding="utf-8")
    assert "http://" not in html.replace("http://www.w3.org/2000/svg", "") and "https://" not in html


def test_missing_inputs_degrade_to_not_assessed(tmp_path):
    (tmp_path / "results").mkdir()
    pk = dashboard.build(tmp_path / "results", kind="evolution")["packs"][0]
    assert all(p["status"] != "ok" or p["type"] in ("ev_text", "ev_kv") for p in pk["panels"].values())
    assert pk["panels"]["isnv_burden"]["status"] == "not_assessed"


@pytest.mark.skipif(not PILOT.exists(), reason="the real pilot results are not on this machine")
def test_real_pilot_run_degrades_without_error():
    pk = dashboard.build(PILOT, kind="evolution")["packs"][0]
    st = {p["status"] for p in pk["panels"].values()}
    assert "ok" in st or "insufficient" in st
    assert pk["panels"]["isnv_spectrum"]["status"] in ("insufficient", "not_assessed")      # nothing passes the 100x filter in a quick test
    assert np.isfinite(len(json.dumps(pk)))
