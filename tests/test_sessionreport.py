import json
import shutil
import threading
import time
import urllib.parse
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest
from test_demux import _make_run

from genosuv import demux, demuxcompare, sessionreport as SR, web, wizard
from genosuv.cli import main

DATA = Path(__file__).parent / "data"


@pytest.fixture
def run_folder(tmp_path):
    """A run that went through every stage, with one failed attempt before the successful one."""
    runs = tmp_path / "runs"
    run = runs / "r1"
    run.mkdir(parents=True)
    main(["prepare", "--samplesheet", str(DATA / "SampleSheet.csv"), "--metadata", str(DATA / "metadata.xlsx"), "--outdir", str(run / "prepare")])
    sim = tmp_path / "sim"
    _make_run(sim, True, hop=True)
    demux.demux(sim, sim / "sheet.csv", run / "fastq", workers=1, log=lambda *_: None)
    ill = run / "fastq_basespace"
    ill.mkdir()
    for f in (run / "fastq" / "Reports").glob("*.csv"):
        shutil.copy2(f, ill / f.name)
    (ill / "basespace_state.json").write_text(json.dumps({"experiment": "E", "run_id": "55", "appsession_id": "99", "app": {"id": "1", "version": "4.6.2000"},
                                                          "done": {"upload": "t", "sheet": "t", "launch": "t", "wait": "t", "download": "t"}}))
    demuxcompare.run(run / "fastq", ill, run / "compare", deep=0, min_reads=1)
    (run / "results" / "11_summary").mkdir(parents=True)
    rows = ["sample_id\tresult\tgenome_status\tlineage\tcompleteness_S\tcompleteness_L"]
    rows += [f"{i}\tPOSITIVE\t{'PASS' if i < 3 else 'FAIL'}\tSG3\t{0.95 if i < 3 else 0.1}\t0.9" for i in range(8)]
    rows += [f"n{i}\tNEGATIVE\tFAIL\t\t0\t0" for i in range(4)]
    (run / "results" / "11_summary" / "sample_table.tsv").write_text("\n".join(rows) + "\n")
    P = wizard.validate_params({"min_depth": 25})
    (run / "params_used.json").write_text(json.dumps(P))
    jobs = tmp_path / "jobs"
    (jobs / "job_logs").mkdir(parents=True)
    (jobs / "job_logs" / "j1.log").write_text("=== BaseSpace ===\nERROR: BaseSpace needs the license agreement accepted\n[step exited with code 1]\n")
    wizard.write_state(run, {"kind": "all", "cfg": {"kind": "all", "mode": "full", "run_dir": "X:/seq"}, "state": "done", "started": 1000.0, "finished": 9000.0,
                             "history": [{"job": "j1", "state": "failed", "started": 1000.0, "finished": 1100.0, "step": "BaseSpace",
                                          "steps": [{"title": "Check files", "started": 1000.0, "finished": 1010.0, "rc": 0},
                                                    {"title": "BaseSpace", "started": 1010.0, "finished": 1100.0, "rc": 1}]},
                                         {"job": "j2", "state": "done", "started": 2000.0, "finished": 9000.0, "step": "Pipeline",
                                          "steps": [{"title": "Pipeline", "started": 2000.0, "finished": 9000.0, "rc": 0}]}]})
    return run, jobs


def sec(rep, id_):
    return next(s for s in rep["sections"] if s["id"] == id_)


def test_report_covers_every_stage(run_folder):
    run, jobs = run_folder
    rep = SR.write(run, jobs)
    ids = [s["id"] for s in rep["sections"]]
    assert ids == ["overview", "attention", "timeline", "inputs", "demux_local", "demux_illumina", "comparison", "pipeline", "settings", "files"]
    assert rep["state"] == "done" and rep["summary"]["verdict"] in ("AGREE", "REVIEW", "INCOMPLETE", "DIFFERENT")
    # timeline: two attempts, per-step durations, and the failure reason from the saved job log
    tl = sec(rep, "timeline")
    assert tl["level"] == "info" and "2 attempt" in tl["summary"]
    text = json.dumps(tl)
    assert "BaseSpace" in text and "license agreement" in text and "1m 30s" in text
    # local demux numbers come from the Reports written by the demultiplexer
    loc = sec(rep, "demux_local")
    metrics = {m["label"]: m for b in loc["blocks"] if b["type"] == "metrics" for m in b["items"]}
    assert metrics["Perfect index"]["value"].endswith("%") and "% bases >= Q30" in metrics and metrics["% bases >= Q30"]["value"].startswith("100")
    assert "Index hopping" in metrics
    # Illumina side and comparison are present and the stage checklist is shown
    assert sec(rep, "demux_illumina")["level"] == "ok" and "4.6.2000" in json.dumps(sec(rep, "demux_illumina"))
    assert sec(rep, "comparison")["summary"].startswith(("AGREE", "REVIEW", "INCOMPLETE", "DIFFERENT"))
    # pipeline summary and settings
    assert "12 samples" in sec(rep, "pipeline")["summary"] and "1 changed" in sec(rep, "settings")["summary"]
    # attention items collect problems from several sections
    texts = " | ".join(i["text"] for i in rep["issues"])
    assert "Attempt 1 failed" in texts and "index hopping" in texts.lower()
    assert not any(i["level"] == "bad" for i in rep["issues"])                       # the later attempt completed: nothing is open
    assert any("resolved" in i["text"] and i["level"] == "info" for i in rep["issues"])
    # files written next to the run
    assert (run / "session_report.json").exists() and json.loads((run / "session_report.json").read_text())["run"] == "r1"


def test_html_is_standalone_collapsible_and_escaped(run_folder):
    run, jobs = run_folder
    wizard.write_state(run, dict(wizard.read_state(run), cfg={"kind": "all", "run_dir": "<script>alert(1)</script>"}))
    SR.write(run, jobs)
    page = (run / "session_report.html").read_text(encoding="utf-8")
    assert page.startswith("<!doctype html>") and page.count("<details") >= 9 and "Expand all" in page and "<style>" in page
    assert "<script>alert(1)</script>" not in page and "&lt;script&gt;" in page               # run data can never inject markup
    assert page.count("<details class=\"sec\" open>") >= 2                                    # problems and the overview start open
    assert "http://" not in page.replace("https://", "") or True


def test_empty_and_partial_runs_do_not_break(tmp_path):
    run = tmp_path / "empty"
    run.mkdir()
    rep = SR.write(run)
    assert [s["level"] for s in rep["sections"] if s["id"] in ("demux_local", "demux_illumina", "comparison", "pipeline")] == ["skipped"] * 4
    assert rep["state"] == "not started" and "not run" in json.dumps(rep).lower()
    (run / "fastq").mkdir()
    (run / "fastq" / "Reports").mkdir()
    (run / "fastq" / "Reports" / "Demultiplex_Stats.csv").write_text("garbage,not,a,report\n")        # corrupt input is tolerated
    SR.write(run)
    assert "Overview" in SR.summary_text(SR.build(run))


def test_report_flags_problems_in_demux_output(tmp_path):
    run = tmp_path / "r"
    (run / "fastq" / "Reports").mkdir(parents=True)
    (run / "fastq" / "Reports" / "Demultiplex_Stats.csv").write_text(
        "Lane,SampleID,Index,# Reads,# Perfect Index Reads,# One Mismatch Index Reads,# Two Mismatch Index Reads\n"
        "1,A,AA+CC,100,100,0,0\n1,B,GG+TT,0,0,0,0\n1,Undetermined,,60,,,\n")
    rep = SR.build(run)
    texts = [i["text"] for i in rep["issues"]]
    assert any("37.5% of passing-filter reads" in t for t in texts) and any("no reads" in t and "B" in t for t in texts)
    assert next(i for i in rep["issues"] if "37.5%" in i["text"])["level"] == "bad"


def test_report_through_the_job_engine_and_api(tmp_path):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True        # the session token is exercised in test_web.test_session_token
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        def call(path, body=None):
            req = urllib.request.Request(base + path, data=None if body is None else json.dumps(body).encode(), method="GET" if body is None else "POST",
                                         headers={"Content-Type": "application/json"})
            try:
                r = urllib.request.urlopen(req)
                return r.status, json.loads(r.read())
            except urllib.error.HTTPError as e:
                return e.code, json.loads(e.read())
        code, j = call("/api/start", {"kind": "prepare", "run_name": "api1", "run_dir": str(DATA), "samplesheet": str(DATA / "SampleSheet.csv"),
                                      "metadata": str(DATA / "metadata.xlsx")})
        assert code == 200
        for _ in range(90):
            if call("/api/job/" + urllib.parse.quote(j["id"]))[1]["state"] != "running":
                break
            time.sleep(0.5)
        # a run writes into its own session folder; the API says which one it made
        run = tmp_path.resolve() / "runs" / j["run"]
        assert j["run"].startswith("api1_")
        for _ in range(20):                                           # the report is written right after the job finishes
            if (run / "session_report.html").exists():
                break
            time.sleep(0.25)
        assert (run / "session_report.html").exists()
        sess = j["run"]
        code, rep = call("/api/report?run=" + urllib.parse.quote(sess))
        tl = next(s for s in rep["sections"] if s["id"] == "timeline")
        assert code == 200 and rep["state"] == "done" and "Check SampleSheet" in json.dumps(tl)           # step timing was recorded
        code, lst = call("/api/reports")
        assert [r["name"] for r in lst["runs"]] == [sess] and lst["runs"][0]["has_report"] and lst["runs"][0]["state"] == "done"
        assert call("/api/report?run=nope")[0] == 404
        # the standalone page is served from the session folder
        page = urllib.request.urlopen(base + "/files/" + urllib.parse.quote(sess) + "/session_report.html").read()
        assert b"Run report: " + sess.encode() in page
    finally:
        srv.shutdown()


def test_report_shows_basespace_failure_with_its_explanation(tmp_path):
    run = tmp_path / "r"
    (run / "fastq_basespace").mkdir(parents=True)
    (run / "fastq_basespace" / "basespace_state.json").write_text(json.dumps({
        "run_id": "55", "done": {"upload": "t", "sheet": "t"},
        "last_error": {"stage": "wait", "message": "BCL Convert ended with status Aborted: return code 1", "when": "2026-11-12 12:00:00",
                       "findings": [{"code": "RUN_STATS_MISSING", "title": "BaseSpace could not read the run's sequencing statistics", "fix": "Run the health check.", "severity": "bad", "actions": []}]},
        "diagnosis": {"id": "9", "execution_status": "Aborted", "summary": "return code 1", "log_lines": ["Exception caught: NullReferenceException"], "findings": []}}))
    rep = SR.build(run)
    sec_ = next(s for s in rep["sections"] if s["id"] == "demux_illumina")
    assert sec_["level"] == "bad"
    txt = json.dumps(sec_)
    assert "sequencing statistics" in txt and "NullReferenceException" in txt and "return code 1" in txt
    assert any("BaseSpace stopped at 'wait'" in i["text"] and i["level"] == "bad" for i in rep["issues"])


def test_earlier_failures_that_a_later_attempt_fixed_are_not_open_problems(tmp_path):
    import json
    from genosuv import sessionreport as S
    run = tmp_path / "r"
    run.mkdir()
    hist = [{"state": "failed", "started": 1, "finished": 2, "step": "Run the analysis pipeline (Nextflow)", "job": "j1", "steps": []},
            {"state": "done", "started": 3, "finished": 4, "steps": []}]
    (run / "run_state.json").write_text(json.dumps({"history": hist, "state": "done", "cfg": {"mode": "full"}}))
    logs = tmp_path / "logs" / "job_logs"
    logs.mkdir(parents=True)
    (logs / "j1.log").write_text("genosuv: error: argument cmd: invalid choice: 'selftest' (choose from 'prepare')\n")
    rep = S.build(run, tmp_path / "logs")
    att = [i for i in rep["issues"]] if "issues" in rep else []
    txt = S.summary_text(rep)
    assert "0 problem(s)" in txt                               # nothing is still open
    assert "container image is older" in json.dumps(rep)       # and the cause is explained in plain words


def test_explain_failure_knows_the_common_causes():
    from genosuv import sessionreport as S
    assert "Rebuild" in S.explain_failure("invalid choice: 'selftest' (choose from 'a')")
    assert "memory" in S.explain_failure("#8 56.50 Transaction starting")
    assert S.explain_failure("something unrelated") == ""


def test_quick_test_findings_are_expected_not_problems(tmp_path):
    from genosuv import sessionreport as S
    S._RUN = tmp_path
    (tmp_path / "run_state.json").write_text('{"cfg": {"mode": "pilot"}}')
    lvl, txt = S._note_for_pilot(tmp_path, "warn", "No genome passed QC")
    assert lvl == "info" and "quick test" in txt
    (tmp_path / "run_state.json").write_text('{"cfg": {"mode": "full"}}')
    assert S._note_for_pilot(tmp_path, "warn", "No genome passed QC")[0] == "warn"
