import gzip
import json
import shutil
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from genosuv import bsapps, web, wizard

FAKE = Path(__file__).parent / "fake_bs.py"
DATA = Path(__file__).parent / "data"


@pytest.fixture
def server(tmp_path, monkeypatch):
    st = tmp_path / "fake_state.json"
    monkeypatch.setenv("FAKE_BS_STATE", str(st))
    monkeypatch.setenv("FAKE_BS_SAMPLES", "S1,S2")
    monkeypatch.setenv("GENOSUV_BS_CLI", json.dumps([sys.executable, str(FAKE)]))      # inherited by the job subprocesses: no real account is touched
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True        # the session token is exercised in test_web.test_session_token
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{srv.server_address[1]}", st, tmp_path
    srv.shutdown()


def call(base, path, body=None):
    req = urllib.request.Request(base + path, data=None if body is None else json.dumps(body).encode(), method="GET" if body is None else "POST",
                                 headers={"Content-Type": "application/json"})
    try:
        r = urllib.request.urlopen(req)
        return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


def wait(base, jid, secs=90):
    for _ in range(secs * 2):
        j = call(base, "/api/job/" + urllib.parse.quote(jid))[1]
        if j["state"] != "running":
            return j
        time.sleep(0.5)
    raise AssertionError("job did not finish")


def state(p):
    return json.loads(p.read_text())


def test_status_search_options_and_account(server):
    base, st, tmp = server
    s = call(base, "/api/bs/status")[1]
    assert s["found"] and s["logged_in"] and "fake" in s["version"]
    apps = call(base, "/api/bs/apps?term=metagen")[1]["apps"]
    assert [a["name"] for a in apps] == ["DRAGEN Metagenomics Pipeline"]
    sch = call(base, "/api/bs/options?app=18174156")[1]["schema"]
    assert {o["name"] for o in sch} >= {"project-id", "sample-id", "basespace-labs-disclaimer"} and all(not o["name"].startswith("checkbox-dummy") for o in sch)
    assert call(base, "/api/bs/options?app=1%3Brm")[0] == 400
    acc = call(base, "/api/bs/account")[1]
    assert set(acc) >= {"runs", "sessions", "projects"}


def test_doctor_for_a_run_started_in_the_window(server):
    base, st, tmp = server
    run_src = tmp / "seq"
    (run_src / "Data").mkdir(parents=True)
    (run_src / "Data" / "a.bin").write_bytes(b"x" * 20)
    shutil.copy2(DATA / "RunInfo.xml", run_src / "RunInfo.xml")
    shutil.copy2(DATA / "SampleSheet.csv", run_src / "SampleSheet.csv")
    run = tmp.resolve() / "runs" / "r1"
    run.mkdir(parents=True)
    wizard.write_state(run, {"kind": "all", "state": "done", "history": [], "cfg": {"kind": "all", "run_dir": str(run_src), "samplesheet": str(run_src / "SampleSheet.csv"), "mode": "full"}})
    (run / "params_used.json").write_text(json.dumps({"bs_experiment_name": "EXP9"}))
    code, r = call(base, "/api/bs/op", {"op": "doctor", "run": "r1"})
    by = {c["id"]: c for c in r["checks"]}
    assert code == 200 and by["login"]["status"] == "pass" and by["run"]["status"] == "fail" and by["run"]["actions"][0]["id"] == "upload"
    assert by["sheet"]["status"] in ("pass", "warn", "fail") and "sheet" in by
    assert call(base, "/api/bs/op", {"op": "doctor", "run": "nope"})[0] == 400                      # a run that was never started: plain-language error
    assert call(base, "/api/bs/state?run=r1")[1]["cfg"]["experiment_name"] == "EXP9"


def test_launch_app_needs_consent_validates_and_runs_as_a_job(server):
    base, st, tmp = server
    opts = {"project-id": "1", "sample-id": ["S1"], "basespace-labs-disclaimer": True, "app-session-name": "api meta"}
    body = {"op": "launch_app", "app_id": "18174156", "app_name": "Metagenomics", "options": opts}
    launched = lambda: state(st).get("launches", 0) if st.exists() else 0
    code, e = call(base, "/api/bs/op", body)
    assert code == 400 and "Confirm" in e["error"] and launched() == 0                              # no consent: nothing happens
    code, e = call(base, "/api/bs/op", dict(body, confirm_cloud=True, options={"project-id": "1"}))
    assert code == 400 and "Check the options" in e["error"] and launched() == 0                    # invalid options never reach BaseSpace
    code, e = call(base, "/api/bs/op", dict(body, confirm_cloud=True, options=dict(opts, **{"basespace-labs-disclaimer": False})))
    assert code == 400 and "never accepts agreements" in e["error"] and launched() == 0                                 # a legal acceptance is never ticked for the user
    code, j = call(base, "/api/bs/op", dict(body, confirm_cloud=True))
    assert code == 200
    job = wait(base, j["id"])
    assert job["state"] == "done", job["log"][-800:]
    s = state(st)
    assert s["launches"] == 1 and s["appsessions"][0]["opts"]["sample-id"] == "S1" and s["downloads"] == 1
    assert list(Path(j["dir"]).rglob("*.csv"))                                                       # outputs were downloaded


def test_abort_trash_and_license_actions(server, monkeypatch):
    base, st, tmp = server
    run_src = tmp / "seq"
    run_src.mkdir()
    (run_src / "a.bin").write_bytes(b"x")
    from genosuv import basespace as B
    b = B.BS([sys.executable, str(FAKE)], log=lambda *_: None, sleep=lambda s: None)
    B.Workflow({"run_dir": str(run_src), "samplesheet_name": "x", "experiment_name": "E", "outdir": str(tmp / "o"), "samples": [], "confirm_cloud": True, "poll_seconds": 0},
               b, log=lambda *_: None, sleep=lambda s: None, watchdog=False).run(["upload"])
    rid = state(st)["runs"][0]["Id"]
    rec = bsapps.launch_app(b, "19017999", {"app-session-name": "x", "run_folder": rid})
    assert call(base, "/api/bs/op", {"op": "abort", "id": rec["Id"]})[0] == 400                   # abort needs explicit confirmation
    assert call(base, "/api/bs/op", {"op": "abort", "id": rec["Id"], "confirm": True})[0] == 200 and state(st)["killed"] == 1
    code, e = call(base, "/api/bs/op", {"op": "trash", "kind": "run", "id": rid, "confirm": "wrong"})
    assert code == 400 and "type the id" in e["error"] and state(st).get("deleted", 0) == 0
    assert call(base, "/api/bs/op", {"op": "trash", "kind": "run", "id": rid, "confirm": rid})[0] == 200 and state(st)["trashed"] == [["run", rid]]
    opened = []
    monkeypatch.setattr("webbrowser.open", lambda u: opened.append(u))
    code, r = call(base, "/api/bs/op", {"op": "open_license", "app_id": "19017999"})
    assert code == 200 and opened == ["https://basespace.illumina.com/apps"]
    assert call(base, "/api/bs/op", {"op": "open_license", "app_id": "1; calc"})[0] == 400 and len(opened) == 1       # only the vendor page, only valid ids


def test_upload_fastq_and_fix_sheet_jobs(server):
    base, st, tmp = server
    src = tmp / "fastq"
    src.mkdir()
    for sid in ("A", "B"):
        for m in (1, 2):
            (src / f"{sid}_R{m}.fastq.gz").write_bytes(gzip.compress(b"@r\nACGT\n+\nIIII\n" * 5))
    assert call(base, "/api/bs/op", {"op": "upload_fastq", "src": str(src), "project": "P1"})[0] == 400          # no consent
    code, j = call(base, "/api/bs/op", {"op": "upload_fastq", "src": str(src), "project": "P1", "confirm_cloud": True})
    assert code == 200 and wait(base, j["id"])["state"] == "done"
    s = state(st)
    assert s["datasets"][0]["Type"] == "illumina.fastq.v1.8" and len(s["datasets"][0]["files"]) == 4 and s["projects"][0]["Name"] == "P1"
    assert call(base, "/api/bs/op", {"op": "upload_fastq", "src": str(tmp / "missing"), "project": "P1", "confirm_cloud": True})[0] == 400
    # fix sheet on a run that was started in the window
    run_src = tmp / "seq"
    (run_src / "Data").mkdir(parents=True)
    (run_src / "Data" / "a.bin").write_bytes(b"x" * 20)
    shutil.copy2(DATA / "RunInfo.xml", run_src / "RunInfo.xml")
    shutil.copy2(DATA / "SampleSheet.csv", run_src / "SampleSheet.csv")
    run = tmp.resolve() / "runs" / "r2"
    run.mkdir(parents=True)
    wizard.write_state(run, {"kind": "all", "state": "done", "history": [], "cfg": {"kind": "all", "run_dir": str(run_src), "samplesheet": str(run_src / "SampleSheet.csv")}})
    code, j = call(base, "/api/bs/op", {"op": "fix_sheet", "run": "r2", "variant": "i5rc"})
    job = wait(base, j["id"])
    assert code == 200 and job["state"] == "done", job["log"][-600:]
    assert (run / "fastq_basespace" / "SampleSheet.i5rc.csv").exists()
    assert call(base, "/api/bs/op", {"op": "nonsense"})[0] == 400
