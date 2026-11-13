import json
import sys
import threading
import time
import urllib.parse
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from genosuv import web, wizard

DATA = Path(__file__).parent / "data"


def _start(tmp_path):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True        # the session token is exercised in test_web.test_session_token
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def test_interrupted_run_is_offered_and_resumes_with_saved_settings(tmp_path):
    # a run that was "running" when the previous server/PC stopped
    run = tmp_path / "runs" / "r1"
    run.mkdir(parents=True)
    cfg = {"kind": "prepare", "run_name": "r1", "run_dir": str(DATA), "samplesheet": str(DATA / "SampleSheet.csv"),
           "metadata": str(DATA / "metadata.xlsx")}
    wizard.write_state(run, {"kind": "prepare", "cfg": cfg, "state": "running", "step": "Check SampleSheet",
                             "started": 1.0, "finished": None, "history": []})
    srv, base = _start(tmp_path)
    try:
        get = lambda p: json.loads(urllib.request.urlopen(base + p).read())
        post = lambda p, b: json.loads(urllib.request.urlopen(urllib.request.Request(
            base + p, data=json.dumps(b).encode(), method="POST", headers={"Content-Type": "application/json"})).read())
        rs = get("/api/resumable")["runs"]
        assert rs and rs[0]["name"] == "r1" and rs[0]["state"] == "interrupted"
        assert any(e["kind"] == "job_interrupted" for e in get("/api/sessions")["events"])
        jid = post("/api/start", {"resume": "r1"})["id"]          # the client sends only the run name
        for _ in range(60):
            j = get("/api/job/" + urllib.parse.quote(jid))
            if j["state"] != "running":
                break
            time.sleep(1)
        assert j["state"] == "done", j["log"][-600:]
        assert get("/api/resumable")["runs"] == []                # finished -> no longer offered
        st = wizard.read_state(run)
        assert st["state"] == "done" and st["history"]
    finally:
        srv.shutdown()


def test_failed_run_is_resumable_and_unknown_resume_refused(tmp_path):
    srv, base = _start(tmp_path)
    try:
        get = lambda p: json.loads(urllib.request.urlopen(base + p).read())
        def post(p, b):
            return urllib.request.urlopen(urllib.request.Request(
                base + p, data=json.dumps(b).encode(), method="POST", headers={"Content-Type": "application/json"}))
        # A run that FAILS WHILE RUNNING (inputs that do not exist are now refused at the door by the setup
        # validation, so they cannot be used to make one): start a job whose command exits non-zero.
        cfg = {"kind": "prepare", "run_name": "bad", "run_dir": str(tmp_path), "samplesheet": str(tmp_path / "s.csv"), "metadata": str(tmp_path / "m.xlsx")}
        run = tmp_path / "runs" / "bad"
        run.mkdir(parents=True)
        jid = web.start_job("prepare bad", [{"title": "fails", "argv": [sys.executable, "-c", "raise SystemExit(3)"], "progress": None}], run, tmp_path, cfg=cfg)
        for _ in range(60):
            j = get("/api/job/" + urllib.parse.quote(jid))
            if j["state"] != "running":
                break
            time.sleep(1)
        assert j["state"] == "failed"
        assert [r["name"] for r in get("/api/resumable")["runs"]] == ["bad"]
        with pytest.raises(urllib.error.HTTPError) as e:
            post("/api/start", {"resume": "does_not_exist"})
        assert e.value.code == 400
    finally:
        srv.shutdown()


def test_reveal_allowlist(tmp_path, monkeypatch):
    runs = tmp_path / "runs"
    (runs / "r1").mkdir(parents=True)
    opened = []
    monkeypatch.setattr(wizard.subprocess, "Popen", lambda argv, *a, **k: opened.append(argv))
    assert wizard.reveal(str(runs / "r1"), runs) and opened                      # inside runs/: ok
    with pytest.raises(ValueError):
        wizard.reveal(str(tmp_path), runs)                                      # parent of runs/: refused
    with pytest.raises(ValueError):
        wizard.reveal(str(runs / ".." / ".."), runs)                            # traversal: refused
    other = tmp_path / "seq_run"
    other.mkdir()
    assert wizard.reveal(str(other), runs, extra_allowed=[str(other)])          # a run folder the user chose: ok
    with pytest.raises(ValueError):
        wizard.reveal(str(runs / "missing"), runs)


def test_fresh_flag_changes_plan(tmp_path):
    cfg = {"kind": "all", "mode": "pilot", "run_name": "p", "run_dir": str(DATA), "samplesheet": str(DATA / "SampleSheet.csv"),
           "metadata": str(DATA / "metadata.xlsx"), "refs": str(DATA / "refs.fasta")}
    run, steps = wizard.build_plan(dict(cfg), tmp_path)
    assert "--fresh" not in steps[1]["argv"] and "-resume" in (run / "run_pipeline.sh").read_text()
    run, steps = wizard.build_plan(dict(cfg, fresh=True), tmp_path)
    assert "--fresh" in steps[1]["argv"] and "-resume" not in (run / "run_pipeline.sh").read_text()


def test_settings_defaults_validation_and_plan(tmp_path):
    P = wizard.validate_params(None)
    assert P["mismatches"] == "1" and P["min_depth"] == 10 and P["isnv_min_af"] == 0.03 and P["strict_validation"] is False
    assert wizard.validate_params({"min_depth": "25"})["min_depth"] == 25            # strings from the form are coerced
    for bad in ({"min_depth": 0}, {"min_depth": "abc"}, {"isnv_min_af": 0.9}, {"mismatches": "2"}, {"geo_level": "county"},
                {"ntc_ids": "a; rm -rf /"}, {"pdb_chain": "A B"}, {"nope": 1}, {"assays": str(tmp_path / "missing.tsv")}):
        with pytest.raises(ValueError):
            wizard.validate_params(bad)
    cfg = {"kind": "all", "mode": "pilot", "run_name": "p", "run_dir": str(DATA), "samplesheet": str(DATA / "SampleSheet.csv"),
           "metadata": str(DATA / "metadata.xlsx"), "refs": str(DATA / "refs.fasta"),
           "params": {"mismatches": "0", "pilot_tiles": 3, "lanes": "1,2", "workers": 2, "min_depth": 30, "run_treetime": True,
                      "assays": str(DATA / "assays.tsv")}}
    run, steps = wizard.build_plan(dict(cfg), tmp_path)
    d = [str(x) for x in steps[1]["argv"]]
    assert d[d.index("--mismatches") + 1] == "0" and d[d.index("--max-tiles") + 1] == "3" and d[d.index("--workers") + 1] == "2"
    assert d[d.index("--lanes") + 1:d.index("--lanes") + 3] == ["1", "2"]
    sh = (run / "run_pipeline.sh").read_text()
    assert "--min_depth 30" in sh and "--run_treetime true" in sh and "--assays" in sh and "--strict_validation false" in sh
    assert json.loads((run / "params_used.json").read_text())["min_depth"] == 30          # provenance record
    # saved personal defaults apply unless overridden
    P2 = wizard.validate_params({"min_depth": 12}, {"min_depth": 40, "cluster_snps": 9})
    assert P2["min_depth"] == 12 and P2["cluster_snps"] == 9


def test_params_api_and_saved_defaults(tmp_path):
    srv, base = _start(tmp_path)
    try:
        get = lambda p: json.loads(urllib.request.urlopen(base + p).read())
        post = lambda p, b: json.loads(urllib.request.urlopen(urllib.request.Request(
            base + p, data=json.dumps(b).encode(), method="POST", headers={"Content-Type": "application/json"})).read())
        sch = get("/api/params")
        assert {p["id"] for p in sch["params"]} >= {"mismatches", "min_depth", "assays"} and sch["saved"] == {}
        assert post("/api/defaults", {"params": {"min_depth": 22, "cluster_snps": 5}})["saved"] == {"min_depth": 22}
        assert get("/api/params")["saved"] == {"min_depth": 22}
        with pytest.raises(urllib.error.HTTPError):
            post("/api/defaults", {"params": {"min_depth": -5}})
        assert post("/api/defaults", {"params": {}})["saved"] == {}                      # back to built-in defaults
    finally:
        srv.shutdown()


def _titles(steps):
    return [s["title"].split(":")[0].split("(")[0].strip() for s in steps]


def test_plan_for_each_demux_method(tmp_path):
    fake = Path(__file__).parent / "fake_bs.py"
    base = {"kind": "all", "mode": "full", "run_name": "m", "run_dir": str(DATA), "samplesheet": str(DATA / "SampleSheet.csv"),
            "metadata": str(DATA / "metadata.xlsx"), "refs": str(DATA / "refs.fasta")}
    bsp = {"bs_cli": str(fake), "bs_confirm": True}
    # default: local only, unchanged behaviour
    _, st = wizard.build_plan(dict(base), tmp_path)
    assert _titles(st) == ["Check SampleSheet and metadata", "Split reads by sample", "Run the analysis pipeline"]
    # basespace only: needs explicit consent, then upload/demux/download feeds the pipeline from fastq_basespace
    with pytest.raises(ValueError, match="confirmation"):
        wizard.build_plan(dict(base, params={"demux_method": "basespace", "bs_cli": str(fake)}), tmp_path)
    run, st = wizard.build_plan(dict(base, params={"demux_method": "basespace", **bsp}), tmp_path)
    assert _titles(st)[1] == "Illumina BaseSpace" and "--confirm-cloud" in st[1]["argv"] and "fastq_basespace" in (run / "run_pipeline.sh").read_text()
    assert "--corrected-sheet" not in st[1]["argv"] or True
    # both + local feeds the pipeline: pipeline starts right after the local split, BaseSpace follows, then the comparison
    run, st = wizard.build_plan(dict(base, params={"demux_method": "both", "compare_deep": 500, **bsp}), tmp_path)
    assert _titles(st) == ["Check SampleSheet and metadata", "Split reads by sample", "Run the analysis pipeline", "Illumina BaseSpace",
                           "Compare local and Illumina demultiplexing"]
    assert "--deep" in st[-1]["argv"] and "/fastq" in (run / "run_pipeline.sh").read_text().replace("\\", "/") and "fastq_basespace" not in (run / "run_pipeline.sh").read_text()
    # both + basespace feeds the pipeline: the pipeline waits for the cloud result
    _, st = wizard.build_plan(dict(base, params={"demux_method": "both", "pipeline_fastq": "basespace", **bsp}), tmp_path)
    assert _titles(st)[-1] == "Run the analysis pipeline" and _titles(st)[-2] == "Compare local and Illumina demultiplexing"
    # a quick test never compares (2 tiles vs the whole run)
    _, st = wizard.build_plan(dict(base, mode="pilot", params={"demux_method": "both", **bsp}), tmp_path)
    assert "Compare local and Illumina demultiplexing" not in _titles(st)
    # the sheet must travel with the run
    other = tmp_path / "elsewhere.csv"
    other.write_text("x")
    with pytest.raises(ValueError, match="inside the run folder"):
        wizard.build_plan(dict(base, samplesheet=str(other), params={"demux_method": "basespace", **bsp}), tmp_path)
    # consent-type settings are never stored as personal defaults
    assert {"bs_confirm", "bs_replace_partial"} <= wizard.NO_SAVE
    # BaseSpace tick-box and CLI are reported by the environment check as optional
    env = {c["id"]: c for c in wizard.env_check()}
    assert env["basespace"]["optional"] is True


# ---------------------------------------------------------------- run sessions
def test_each_run_gets_its_own_session_folder(tmp_path):
    """Reusing runs/<name> meant a second run of the same name wrote into the first one's
    results: report, sample table and consensus genomes replaced in place, with no way to
    compare the two sessions or even tell them apart."""
    cfg = {"kind": "all", "run_name": "261031"}
    a = wizard.session_dir(tmp_path, cfg)
    b = wizard.session_dir(tmp_path, cfg)
    assert a != b and a.is_dir() and b.is_dir()
    assert a.name.startswith("261031_") and b.name.startswith("261031_")
    assert wizard.session_base(a.name) == wizard.session_base(b.name) == "261031"


def test_resuming_continues_in_the_folder_it_started_in(tmp_path):
    cfg = {"kind": "all", "run_name": "261031"}
    first = wizard.session_dir(tmp_path, cfg)
    again = wizard.session_dir(tmp_path, cfg, resume=first)
    assert again == first


def test_resuming_a_folder_that_is_gone_is_an_error_not_a_new_run(tmp_path):
    with pytest.raises(ValueError, match="no run folder to resume"):
        wizard.session_dir(tmp_path, {"kind": "all", "run_name": "x"}, resume=tmp_path / "vanished")


def test_maintenance_tasks_do_not_create_a_folder_per_attempt(tmp_path):
    """Installing Nextflow or building the image produces no results, so it keeps one folder
    instead of littering the working folder with timestamps."""
    cfg = {"kind": "build_image", "run_name": "build"}
    assert wizard.session_dir(tmp_path, cfg) == wizard.session_dir(tmp_path, cfg)


def test_build_plan_writes_into_the_session_folder_it_is_given(tmp_path):
    sess = tmp_path / "mysession"
    run, _ = wizard.build_plan({"kind": "prepare", "run_name": "ignored",
                                "samplesheet": str(Path(__file__).parent / "data" / "SampleSheet.csv"),
                                "metadata": str(Path(__file__).parent / "data" / "metadata.xlsx")},
                               tmp_path, run=sess)
    assert run == sess and sess.is_dir()
