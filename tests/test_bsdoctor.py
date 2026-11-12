import json
import re
import shutil
import sys
from pathlib import Path

import pytest

from genosuv import basespace as B, bsdoctor as D, samplesheet
from genosuv.demux import revcomp

FAKE = Path(__file__).parent / "fake_bs.py"
DATA = Path(__file__).parent / "data"

# the real failure text from a failed FASTQ Generation session in the user's own account (ids removed)
REAL_FAIL = """[APP_LOG][2025-05-22 19:19:23.473]: Log Directory: /data/logs
[APP_LOG][2025-05-22 19:19:25.667]: Exception caught: System.NullReferenceException: Object reference not set to an instance of an object
  at Illumina.BaseSpace.NativeApp.Standard.Services.Input.RunResourceRepository.GetSequencingStatistics (Newtonsoft.Json.Linq.JObject jObject) in <filename unknown>:0
Native App Plugin threw exception: System.NullReferenceException: Object reference not set to an instance of an object"""


@pytest.fixture
def env(tmp_path, monkeypatch):
    st = tmp_path / "fake_state.json"
    monkeypatch.setenv("FAKE_BS_STATE", str(st))
    monkeypatch.setenv("FAKE_BS_SAMPLES", "S1,S2")
    run = tmp_path / "RUN"
    (run / "Data").mkdir(parents=True)
    for i in range(4):
        (run / "Data" / f"f{i}.bin").write_bytes(b"x" * 10)
    shutil.copy2(DATA / "RunInfo.xml", run / "RunInfo.xml")
    shutil.copy2(DATA / "SampleSheet.csv", run / "SampleSheet.csv")
    cfg = {"run_dir": str(run), "samplesheet_name": "SampleSheet.csv", "experiment_name": "EXP1", "outdir": str(tmp_path / "out"), "samples": ["S1", "S2"],
           "confirm_cloud": True, "poll_seconds": 0, "watch_seconds": 0, "run_id": "RUN", "skip_preflight": True}
    return cfg, st


def bs():
    return B.BS([sys.executable, str(FAKE)], log=lambda *_: None, sleep=lambda s: None)


def wf(cfg):
    return B.Workflow(cfg, bs(), log=lambda *_: None, sleep=lambda s: None, watchdog=False)


def codes(findings):
    return [f["code"] for f in findings]


def test_catalog_recognises_real_and_typical_failures():
    f = D.explain(REAL_FAIL)
    assert codes(f)[0] == "RUN_STATS_MISSING" and "GENERIC_FAIL" not in codes(f)            # specific beats generic
    assert "GetSequencingStatistics" in f[0]["evidence"] and f[0]["actions"][0]["id"] == "doctor" and "InterOp" in f[0]["cause"]
    lic = D.explain("ERROR: *** BASESPACE.APIAPPLICATIONS.UNSIGNED_LICENSE_PREVENTS_API_APP_LAUNCH: You need to sign the license agreement ***")
    assert codes(lic) == ["LICENSE"] and [a["id"] for a in lic[0]["actions"]] == ["open_license", "retry"]
    cases = {"OverrideCycles Y151;I10;I10;Y151 does not match": "CYCLES", "barcode collision between samples A and B": "INDEX_COLLISION",
             "Sample_ID 'a b' contains an invalid character": "SAMPLE_ID", "SampleSheet could not be parsed: missing section": "SHEET_FORMAT",
             "no samples found for lane 3": "NO_SAMPLES", "Insufficient iCredits for this run": "CREDITS", "HTTP 401 Unauthorized: token expired": "AUTH",
             "403 Forbidden: you do not have access to this project": "PERMISSION", "run files are archived": "ARCHIVED", "429 Too Many Requests": "RATE_LIMIT",
             "dial tcp: connection reset by peer": "NETWORK", "write failed: no space left on device": "DISK", "404 run does not exist": "NOT_FOUND",
             "java.lang.OutOfMemoryError": "RESOURCES", "return code 1": "GENERIC_FAIL"}
    for text, code in cases.items():
        assert code in codes(D.explain(text)), (text, codes(D.explain(text)))
    assert D.explain("everything is fine") == [] and D.explain("") == []
    assert "\x1b" not in D.explain("\x1b[31mERROR\x1b[0m: HTTP 401 Unauthorized")[0]["evidence"]       # colour codes stripped


def test_workflow_errors_carry_the_explanation(env, monkeypatch):
    cfg, st = env
    monkeypatch.setenv("FAKE_BS_NOT_LOGGED_IN", "1")
    with pytest.raises(B.BSError, match="not signed in"):
        wf(cfg).run()
    monkeypatch.delenv("FAKE_BS_NOT_LOGGED_IN")
    monkeypatch.setenv("FAKE_BS_LICENSE", "1")
    with pytest.raises(B.BSError):
        wf(cfg).run()
    saved = json.loads((Path(cfg["outdir"]) / "basespace_state.json").read_text())
    assert saved["last_error"]["stage"] == "launch" and saved["last_error"]["findings"][0]["code"] == "LICENSE"


def test_failed_session_is_diagnosed_from_its_own_log(env, monkeypatch):
    cfg, st = env
    monkeypatch.setenv("FAKE_BS_APP_FAIL", "1")
    monkeypatch.setenv("FAKE_BS_FAIL_LOG", REAL_FAIL)
    with pytest.raises(B.BSError) as e:
        wf(cfg).run()
    msg = str(e.value)
    assert "Aborted" in msg and "return code 1" in msg and "sequencing statistics" in msg and e.value.findings[0]["code"] == "RUN_STATS_MISSING"
    saved = json.loads((Path(cfg["outdir"]) / "basespace_state.json").read_text())
    d = saved["diagnosis"]
    assert d["findings"][0]["code"] == "RUN_STATS_MISSING" and any("GetSequencingStatistics" in l for l in d["log_lines"]) and saved["appsession_id"] is None
    diag_dir = next((Path(cfg["outdir"]) / "diagnostics").iterdir())
    assert (diag_dir / "diagnosis.json").exists() and list(diag_dir.glob("output*.log"))                 # the evidence is kept on disk
    monkeypatch.delenv("FAKE_BS_APP_FAIL")
    wf(cfg).run()                                                                                        # resume: relaunch only
    s = json.loads(st.read_text())
    assert s["uploads"] == 1 and s["launches"] == 2


def test_status_field_is_executionstatus_not_status():
    assert B.session_state({"ExecutionStatus": "Complete", "Status": None}) == "ok"
    assert B.session_state({"ExecutionStatus": "Aborted", "Status": None}) == "failed"
    assert B.session_state({"ExecutionStatus": "Running", "Status": None}) == "running"
    assert B.session_state({"ExecutionStatus": "Needs Attention"}) == "failed"
    assert B.session_state({"Status": "Complete"}) == "ok"
    # an empty or unrecognised status is UNKNOWN, not progress: assuming "running" made the
    # workflow wait for hours on a session that would never finish
    assert B.session_state({}) == "unknown"
    assert B.session_state({"ExecutionStatus": "Reticulating splines"}) == "unknown"


def test_sheet_checks_catch_what_makes_bcl_convert_fail(tmp_path):
    ri = DATA / "RunInfo.xml"
    good = DATA / "SampleSheet.csv"
    txt = good.read_text()
    bad = tmp_path / "bad.csv"                                       # wrong cycles: the real problem on the user's run
    bad.write_text(re.sub(r"OverrideCycles,[^,\n]*", "OverrideCycles,Y151;I10;I10;Y151", txt))
    cyc = [i for i in D.sheet_checks(bad, ri) if i["code"] == "CYCLE_MISMATCH"]
    assert cyc and cyc[0]["fix"] == "fix_sheet" and cyc[0]["level"] == "ERROR"
    ss = samplesheet.SampleSheet.read(good)                          # duplicate id + index, and an illegal id
    rows = ss.sections["BCLConvert_Data"]
    rows.append(list(rows[1]))
    rows.append(["bad id!", "ACGTACGT", "TTTTAAAA"] + [""] * (len(rows[0]) - 3))
    p2 = tmp_path / "dups.csv"
    p2.write_text(ss.to_text())
    got = {i["code"] for i in D.sheet_checks(p2, ri) if i["level"] == "ERROR"}
    assert {"DUP_SAMPLE_ID", "BAD_SAMPLE_ID", "DUP_INDEX"} <= got
    v1 = tmp_path / "v1.csv"                                         # a v1 sheet and a missing file are explained, not crashed on
    v1.write_text("[Data]\nSample_ID,index\nA,ACGT\n")
    assert D.sheet_checks(v1, ri)[0]["code"] == "SHEET_FORMAT"
    assert D.sheet_checks(tmp_path / "none.csv", ri)[0]["code"] == "NO_SHEET"


def test_doctor_reports_each_problem_with_its_fix(env, monkeypatch, tmp_path):
    cfg, st = env
    b = bs()
    r = D.doctor(b, cfg)                                             # nothing uploaded yet: the run is missing and the doctor says how to fix it
    by = {c["id"]: c for c in r["checks"]}
    assert by["cli"]["status"] == "pass" and by["login"]["status"] == "pass" and by["app"]["status"] == "pass" and "4.6.2000" in by["app"]["detail"]
    assert by["run"]["status"] == "fail" and by["run"]["actions"][0]["id"] == "upload" and not r["ok"]
    assert by["license"]["status"] == "info" and by["license"]["actions"][0]["id"] == "open_license"
    wf(cfg).run(["upload"])                                          # after the upload everything about the run passes
    by = {c["id"]: c for c in D.doctor(b, cfg)["checks"]}
    assert by["run"]["status"] == "pass" and by["stats"]["status"] == "pass" and by["integrity"]["status"] == "pass"
    sheet = Path(cfg["run_dir"]) / "SampleSheet.csv"                 # wrong cycles: a failure with a one-click fix
    sheet.write_text(re.sub(r"OverrideCycles,[^,\n]*", "OverrideCycles,Y151;I10;I10;Y151", sheet.read_text()))
    by = {c["id"]: c for c in D.doctor(b, cfg)["checks"]}
    assert by["sheet"]["status"] == "fail" and by["sheet"]["actions"][0]["id"] == "fix_sheet" and "OverrideCycles" in by["sheet"]["detail"]
    by = {c["id"]: c for c in D.doctor(b, dict(cfg, download_bytes=10 ** 18))["checks"]}              # not enough disk space for the download
    assert by["disk"]["status"] == "fail" and by["disk"]["actions"][0]["id"] == "change_workspace"
    monkeypatch.setenv("FAKE_BS_NO_STATS", "1")                      # a run without statistics: the cause of the real NullReference failure
    other = tmp_path / "OTHER"
    shutil.copytree(cfg["run_dir"], other)
    cfg2 = dict(cfg, experiment_name="EXP2", run_id="OTHER", run_dir=str(other), outdir=str(tmp_path / "out2"))
    wf(cfg2).run(["upload"])
    by = {c["id"]: c for c in D.doctor(b, cfg2)["checks"]}
    assert by["stats"]["status"] == "fail" and "InterOp" in by["stats"]["fix"]
    monkeypatch.setenv("FAKE_BS_NOT_LOGGED_IN", "1")                 # not signed in stops early with the sign-in action
    r = D.doctor(b, cfg)
    assert r["checks"][-1]["id"] == "login" and r["checks"][-1]["actions"][0]["id"] == "bs_login"


def test_truncated_download_is_detected_and_fetched_again(env, monkeypatch):
    cfg, st = env
    monkeypatch.setenv("FAKE_BS_DL_SHORT_ONCE", "1")
    logs = []
    w = B.Workflow(dict(cfg, download_mode="all"), bs(), log=logs.append, sleep=lambda s: None, watchdog=False)
    w.run()
    assert any("downloading them again" in m for m in logs) and any("download verified" in m for m in logs)
    out = Path(cfg["outdir"])
    assert all(p.stat().st_size > 20 for p in out.glob("*.fastq.gz"))                       # every file is complete in the end


def test_fix_sheet_variants_reupload_and_reset_dependent_stages(env):
    cfg, st = env
    wf(cfg).run()
    assert json.loads(st.read_text())["launches"] == 1
    sheet = Path(cfg["run_dir"]) / "SampleSheet.csv"
    orig_i2 = [r["Index2"] for r in samplesheet.SampleSheet.read(sheet).table("BCLConvert_Data")]
    w = wf(cfg)
    w.fix_sheet("i5rc")
    out = Path(cfg["outdir"]) / "SampleSheet.i5rc.csv"
    new = samplesheet.SampleSheet.read(out)
    assert [r["Index2"] for r in new.table("BCLConvert_Data")] == [revcomp(x) for x in orig_i2]      # only index 2 changed, and correctly
    assert new.settings("BCLConvert_Settings")["OverrideCycles"] == "Y145;I10;I10;Y145"
    assert w.state["sheet_file"] and w.state["appsession_id"] is None and not w.state["done"].get("launch")
    w.run()                                                                                  # relaunch only: nothing is uploaded again
    s = json.loads(st.read_text())
    assert s["uploads"] == 1 and s["launches"] == 2
    assert s["appsessions"][-1]["opts"]["sample_sheet"] == w.state["sheet_file"]
    with pytest.raises(B.BSError):
        w.fix_sheet("bogus")


def test_preflight_stops_before_launch_and_spends_nothing(env):
    cfg, st = env
    cfg = dict(cfg, skip_preflight=False)          # the shipped sheet says Y151 but the run has 145 cycles
    with pytest.raises(B.BSError, match="no credits were spent") as e:
        wf(cfg).run()
    assert any(f["code"] in ("CYCLES", "SHEET_FORMAT", "RUN_STATS_MISSING") or f["code"] for f in e.value.findings)
    s = json.loads(st.read_text())
    assert s.get("launches", 0) == 0
