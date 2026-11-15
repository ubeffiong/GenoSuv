"""A run begins with its inputs (pathogen, data, sample sheet and metadata): created first, started later with those inputs fixed. Repeated starts are one run."""
import json
import shutil
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from genosuv import runtidy, web, wizard

DATA = Path(__file__).parent / "data"


@pytest.fixture
def srv(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOSUV_HOME", str(tmp_path / "home"))
    monkeypatch.setattr(wizard, "env_check", lambda: None)
    web.RECENT_STARTS.clear()
    wd = tmp_path / "wd"
    wd.mkdir()
    reads = tmp_path / "reads"
    shutil.copytree(DATA / "fastq", reads)
    server = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path, workdir=str(wd)))
    server.no_token = True
    threading.Thread(target=server.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{server.server_address[1]}", wd, reads
    server.shutdown()


def post(base, path, body):
    req = urllib.request.Request(base + path, data=json.dumps(body).encode(), method="POST", headers={"Content-Type": "application/json"})
    try:
        r = urllib.request.urlopen(req)
        return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


def get(base, path):
    return json.loads(urllib.request.urlopen(base + path).read())


def inputs(reads, **kw):
    return dict({"mode": "pilot", "input_type": "fastq", "input_path": str(reads), "samplesheet": "", "metadata": str(DATA / "metadata.xlsx"), "run_dir": "",
                 "metadata_map": {}, "run_name": "t", "refs": "", "params": {"pathogen": "lassa"}}, **kw)


def test_creating_a_run_makes_its_folder_with_the_inputs_saved_and_starts_nothing(srv, monkeypatch):
    base, wd, reads = srv
    monkeypatch.setattr(web, "start_job", lambda *a, **k: (_ for _ in ()).throw(AssertionError("creating must not start a job")))
    code, j = post(base, "/api/run/create", inputs(reads))
    assert code == 200 and j["run"].startswith("t_")
    run = wd / j["run"]
    st = wizard.read_state(run)
    assert st["state"] == "created" and st["cfg"]["input_path"] == str(reads) and st["cfg"]["params"]["pathogen"] == "lassa"
    c = get(base, f"/api/run/cfg?run={j['run']}")
    assert c["state"] == "created" and c["cfg"]["input_type"] == "fastq"
    assert not any(k.startswith("_") for k in c["cfg"])


def test_a_double_click_on_create_makes_one_run(srv):
    base, wd, reads = srv
    a = post(base, "/api/run/create", inputs(reads))[1]
    b = post(base, "/api/run/create", inputs(reads))[1]
    assert b["run"] == a["run"] and b.get("duplicate") is True
    assert len([d for d in wd.iterdir() if d.is_dir() and not d.name.startswith(".")]) == 1


def test_inputs_that_do_not_check_out_create_nothing(srv):
    base, wd, reads = srv
    code, j = post(base, "/api/run/create", inputs(reads, input_path=str(reads / "nope")))
    assert code in (400, 422) and j.get("findings") or j.get("error")
    assert [d for d in wd.iterdir() if d.is_dir() and not d.name.startswith(".")] == []


def test_starting_a_created_run_uses_its_saved_inputs_whatever_the_request_says(srv, monkeypatch):
    base, wd, reads = srv
    run = post(base, "/api/run/create", inputs(reads))[1]["run"]
    seen = {}

    def fake_build_plan(body, runs, run=None):
        seen["body"], seen["run"] = body, run
        return run, []
    monkeypatch.setattr(web.wizard, "build_plan", fake_build_plan)
    monkeypatch.setattr(web, "start_job", lambda label, steps, run_dir, cwd, cfg=None: "job-1")
    monkeypatch.setattr(web.wizard, "session_dir", lambda runs_dir, cfg, resume=None: resume)
    from genosuv import setupcheck
    monkeypatch.setattr(setupcheck, "check", lambda *a, **k: [])
    tampered = inputs(reads, input_path="Z:\\somewhere\\else", metadata="other.xlsx", mode="full", params={"pathogen": "ebola", "min_depth": 25}, use_run=run)
    code, j = post(base, "/api/start", dict(tampered, kind="all"))
    assert code == 200 and j["id"] == "job-1" and j["run"] == run
    b = seen["body"]
    assert b["input_path"] == str(reads) and b["metadata"].endswith("metadata.xlsx")        # the three inputs are the saved ones
    assert b["params"]["pathogen"] == "lassa"                                                # including the pathogen
    assert b["params"]["min_depth"] == 25 and b["mode"] == "full"                            # later choices still apply
    assert Path(seen["run"]) == wd / run                                                      # in the folder that was created, not a new one


def test_a_run_that_was_already_started_cannot_be_started_again_as_new(srv):
    base, wd, reads = srv
    run = post(base, "/api/run/create", inputs(reads))[1]["run"]
    st = wizard.read_state(wd / run)
    st["state"] = "done"
    wizard.write_state(wd / run, st)
    code, j = post(base, "/api/start", {"use_run": run, "kind": "all", "mode": "pilot", "params": {}})
    assert code == 400 and "already started" in j["error"]
    code, j = post(base, "/api/start", {"use_run": "no_such_run", "kind": "all"})
    assert code == 400


def test_an_identical_start_request_is_the_same_run_not_a_second_one(srv, monkeypatch):
    base, wd, reads = srv
    from genosuv import setupcheck
    monkeypatch.setattr(setupcheck, "check", lambda *a, **k: [])
    calls = []
    monkeypatch.setattr(web.wizard, "build_plan", lambda body, runs, run=None: (run, []))
    monkeypatch.setattr(web, "start_job", lambda label, steps, run_dir, cwd, cfg=None: calls.append(label) or f"job-{len(calls)}")
    body = dict(inputs(reads), kind="all")
    a = post(base, "/api/start", body)[1]
    b = post(base, "/api/start", body)[1]
    assert len(calls) == 1 and b["id"] == a["id"] and b["run"] == a["run"] and b["duplicate"] is True
    assert len([d for d in wd.iterdir() if d.is_dir() and not d.name.startswith(".")]) == 1
    c = post(base, "/api/start", dict(body, mode="full"))[1]                     # a genuinely different request is a different run
    assert len(calls) == 2 and c["id"] != a["id"]


# ---------------------------------------------------------------- tidy up
def _make(runs: Path, name, cfg, state="done", results=False, reads=False):
    d = runs / name
    d.mkdir(parents=True)
    wizard.write_state(d, {"state": state, "kind": cfg.get("kind"), "cfg": cfg})
    if results:
        (d / "results").mkdir()
        (d / "results" / "x.tsv").write_text("x")
    if reads:
        (d / "fastq").mkdir()
        (d / "fastq" / "a.fq").write_text("x")
    return d


def test_repeated_runs_are_found_oldest_first_and_the_newest_is_kept(tmp_path):
    cfg = {"kind": "prepare", "mode": "check", "input_path": "A", "run_name": "x"}
    import os
    import time
    now = time.time()
    for i, n in enumerate(["x_1", "x_2", "x_3"]):
        d = _make(tmp_path, n, dict(cfg))
        os.utime(d / "run_state.json", (now - 100 + i * 10,) * 2)
        os.utime(d, (now - 100 + i * 10,) * 2)
    _make(tmp_path, "other", dict(cfg, input_path="B"))                                # different settings: not a repeat
    _make(tmp_path, "busy_a", dict(cfg, input_path="C"))
    _make(tmp_path, "busy_b", dict(cfg, input_path="C"))
    out = runtidy.duplicates(tmp_path, running={"busy_b"})
    names = {g["keep"]["name"]: [e["name"] for e in g["extras"]] for g in out["groups"]}
    assert names == {"x_3": ["x_2", "x_1"]} and out["extras"] == 2                      # the running one is left out, so busy_a has no partner


def test_a_repeat_with_results_or_reads_is_flagged_so_the_page_does_not_tick_it(tmp_path):
    cfg = {"kind": "all", "mode": "pilot", "input_path": "A"}
    import os
    import time
    now = time.time()
    a = _make(tmp_path, "r_new", dict(cfg), results=True, reads=True)
    b = _make(tmp_path, "r_old", dict(cfg), results=True, reads=True)
    c = _make(tmp_path, "r_tiny", dict(cfg))
    for i, d in enumerate([c, b, a]):
        os.utime(d / "run_state.json", (now - 50 + i * 10,) * 2)
        os.utime(d, (now - 50 + i * 10,) * 2)
    extras = {e["name"]: e for e in runtidy.duplicates(tmp_path)["groups"][0]["extras"]}
    assert extras["r_old"]["has_results"] and extras["r_old"]["has_reads"]
    assert not extras["r_tiny"]["has_results"] and not extras["r_tiny"]["has_reads"]


def test_the_api_lists_them_and_the_page_lets_the_user_choose(srv):
    base, wd, reads = srv
    cfg = {"kind": "prepare", "mode": "check", "input_path": "A"}
    _make(wd, "d1", dict(cfg))
    _make(wd, "d2", dict(cfg))
    out = get(base, "/api/runs/duplicates")
    assert out["extras"] == 1 and len(out["groups"]) == 1
    html = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    for needle in ("tidyUp", "typeIf:'delete'", "rn_tidy", "nrOpen", "restoreRunInputs", "lockedHtml", "use_run:S.runName", "function hasRun"):
        assert needle in html, needle


def test_a_run_that_was_only_set_up_is_not_a_repeat_and_a_finished_run_is_the_one_kept(tmp_path):
    import os
    import time
    cfg = {"kind": "all", "mode": "pilot", "input_path": "A"}
    now = time.time()
    done = _make(tmp_path, "done_old", dict(cfg), state="done")
    failed = _make(tmp_path, "failed_new", dict(cfg), state="failed")
    created = _make(tmp_path, "created_newest", dict(cfg), state="created")
    for i, d in enumerate([done, failed, created]):
        os.utime(d / "run_state.json", (now - 30 + i * 10,) * 2)
        os.utime(d, (now - 30 + i * 10,) * 2)
    g = runtidy.duplicates(tmp_path)["groups"]
    assert len(g) == 1 and g[0]["keep"]["name"] == "done_old" and [e["name"] for e in g[0]["extras"]] == ["failed_new"]      # created is out; the finished one stays
