"""The drill passes on a healthy tree, and reports (does not hide) a broken part."""
import json

import pytest

from genosuv import cli_drill, drill


def test_fast_stages_pass_on_synthetic_data(tmp_path):
    res = drill.run(["simulate", "sharing", "repro", "diagnose", "preflight"], tmp_path)
    assert res["ok"], drill.render(res)
    assert [r["stage"] for r in res["stages"]] == ["simulate", "sharing", "repro", "diagnose", "preflight"]
    assert "not a validation" in res["note"]


def test_a_broken_part_is_reported_not_raised(tmp_path, monkeypatch):
    def boom(work, ctx):
        raise RuntimeError("planted failure")
    monkeypatch.setitem(drill.RUNNERS, "repro", boom)
    res = drill.run(["repro", "diagnose"], tmp_path)
    assert not res["ok"] and res["stages"][0]["detail"].startswith("RuntimeError: planted failure") and res["stages"][1]["pass"]


def test_sharing_stage_fails_if_a_restricted_field_would_leak(tmp_path, monkeypatch):
    from genosuv import sharing
    monkeypatch.setattr(sharing, "field_tier", lambda f, p: "open")
    res = drill.run(["sharing"], tmp_path)
    assert not res["ok"] and "restricted field" in res["stages"][0]["detail"]


def test_score_without_simulation_fails_clearly(tmp_path):
    res = drill.run(["score"], tmp_path)
    assert not res["ok"] and "did not run" in res["stages"][0]["detail"]


def test_unknown_stage_and_cli_codes(tmp_path, capsys):
    with pytest.raises(ValueError):
        drill.run(["nope"])
    ns = lambda **k: type("A", (), {"stages": None, "score": False, "workdir": str(tmp_path), "json": True, **k})
    assert cli_drill.cmd_drill(ns(stages=["nope"])) == 2
    assert cli_drill.cmd_drill(ns(stages=["diagnose", "preflight"])) == 0
    assert json.loads(capsys.readouterr().out)["ok"] is True


def test_score_names_the_failed_analyses(tmp_path, monkeypatch):
    from genosuv import benchmark, simulate
    monkeypatch.setattr(benchmark, "run", lambda sim, out: [{"analysis": "lineage_assignment_accuracy", "pass": False}, {"analysis": "x", "pass": True}])
    res = drill.run(["simulate", "score"], tmp_path)
    assert not res["ok"] and "1 of 2 checks pass" in res["stages"][1]["detail"] and "lineage_assignment_accuracy" in res["stages"][1]["detail"]


def test_score_is_opt_in(tmp_path, monkeypatch):
    seen = []
    monkeypatch.setattr(drill, "run", lambda stages, wd: seen.append(list(stages)) or {"ok": True, "stages": [], "workdir": "", "note": ""})
    ns = lambda **k: type("A", (), {"stages": None, "score": False, "workdir": None, "json": True, **k})
    cli_drill.cmd_drill(ns())
    cli_drill.cmd_drill(ns(score=True))
    assert "score" not in seen[0] and "score" in seen[1]
