"""Reproducibility record: hashes and versions only, drift is named, the lock file says when and with what it was made."""
import json
from datetime import date

from genosuv import cli_repro, repro


def make_run(tmp, versions="samtools 1.20\nfastp: 0.23.4\n# comment\n", params=None):
    run = tmp / "run"
    res = run / "results"
    (res / "pipeline_info").mkdir(parents=True)
    if versions is not None:
        (res / "pipeline_info" / "VERSIONS.txt").write_text(versions)
    (run / "params_used.json").write_text(json.dumps(params or {"min_depth": 10, "salt": "SECRET-SALT", "k": 5}))
    return run, res


def test_parse_versions_and_probe_conversion():
    assert repro.parse_versions("samtools 1.20\nfastp: 0.23.4\n# x\nnonsense\nbcftools=v1.19.1") == {"samtools": "1.20", "fastp": "0.23.4", "bcftools": "1.19.1"}
    assert repro.versions_from_probe({"mafft": (0, "v7.526 (2024)"), "iqtree": (127, ""), "fastp": (1, "fastp 0.23.4")}) == {"mafft": "7.526", "fastp": "0.23.4"}


def test_settings_hash_ignores_salts_and_matches_the_dashboard_rule(tmp_path):
    a = repro.settings_hash({"k": 5, "salt": "A"})
    assert a == repro.settings_hash({"k": 5, "salt": "B"}) != repro.settings_hash({"k": 6, "salt": "A"})
    from genosuv.dashboard import common
    run, res = make_run(tmp_path)
    R = common.Results(res, run)
    assert repro.settings_hash(R.params).startswith(R.params_hash())


def test_bundle_has_no_names_or_values_and_notes_what_is_missing(tmp_path):
    run, res = make_run(tmp_path)
    inp = tmp_path / "secret_sheet.csv"
    inp.write_text("patient,name\nX,Y\n")
    b = repro.collect(res, run, inputs={"samplesheet": str(inp)}, lock=tmp_path / "none.lock", digests=tmp_path / "none.json")
    blob = json.dumps(b)
    assert "secret_sheet" not in blob and "patient" not in blob and "SECRET-SALT" not in blob
    assert b["tools"] == {"fastp": "0.23.4", "samtools": "1.20"} and b["inputs"]["samplesheet"]["bytes"] == inp.stat().st_size
    assert "container images are not pinned" in " ".join(b["notes"]) and "no requirements.lock" in b["notes"]


def test_drift_names_each_change(tmp_path):
    run, res = make_run(tmp_path)
    lock = tmp_path / "r.lock"
    lock.write_text("numpy==1.26.0\n")
    rec = repro.collect(res, run, lock=lock, digests=tmp_path / "n.json")
    repro.write(res, rec)
    assert repro.drift(rec, repro.collect(res, run, lock=lock, digests=tmp_path / "n.json")) == []
    (res / "pipeline_info" / "VERSIONS.txt").write_text("samtools 1.21\nfastp 0.23.4\n")
    (run / "params_used.json").write_text(json.dumps({"min_depth": 20}))
    lock.write_text("numpy==2.0.0\n")
    comps = {d["component"] for d in repro.drift(rec, repro.collect(res, run, lock=lock, digests=tmp_path / "n.json"))}
    assert comps == {"tool:samtools", "settings", "lock"}


def test_cli_record_check_and_exit_codes(tmp_path, capsys):
    run, res = make_run(tmp_path)
    ns = lambda **k: type("A", (), {"input": None, "versions": False, **k})
    assert cli_repro.cmd_repro(ns(sub="check", run=str(run))) == 3            # nothing recorded yet
    assert cli_repro.cmd_repro(ns(sub="record", run=str(run))) == 0
    assert (res / "provenance" / "repro.json").is_file()
    assert cli_repro.cmd_repro(ns(sub="check", run=str(run))) == 0
    (run / "params_used.json").write_text("{}")
    assert cli_repro.cmd_repro(ns(sub="check", run=str(run))) == 3
    assert cli_repro.cmd_repro(ns(sub="record", run=str(tmp_path / "nope"))) == 2


def test_versions_file_written_only_when_absent(tmp_path):
    run, res = make_run(tmp_path, versions=None)
    assert repro.record_versions_file(res, {"samtools": "1.20"}) is True
    assert "samtools 1.20" in (res / "pipeline_info" / "VERSIONS.txt").read_text()
    assert repro.record_versions_file(res, {"samtools": "9"}) is False and "9" not in (res / "pipeline_info" / "VERSIONS.txt").read_text()
    assert repro.parse_versions((res / "pipeline_info" / "VERSIONS.txt").read_text()) == {"samtools": "1.20"}


def test_lock_text_has_header_python_version_and_date_and_closure_includes_numpy():
    t = repro.lock_text({"numpy": "1.26.4", "genosuv": "0.1.0"}, date(2026, 12, 10))
    assert "Generated 2026-12-10 with Python 3." in t.splitlines()[1] and "numpy==1.26.4" in t and "genosuv==" not in t
    assert "numpy" in repro.closure()
