"""The left panel's spinners and ticks follow the pipeline's own tasks: each step shows only what its own processes are doing."""
import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from genosuv import nftrack, pipeline_steps, stepmap, web

ROOT = Path(web.__file__).parent.parent
PAGE = ROOT / "genosuv" / "data" / "wizard.html"


def test_every_workflow_process_belongs_to_a_step_and_every_step_exists():
    names = set()
    for f in (ROOT / "workflows").rglob("*.nf"):
        names |= set(re.findall(r"^process\s+([A-Z0-9_]+)\s*\{", f.read_text(encoding="utf-8"), re.M))
    assert names, "no processes found"
    assert sorted(names - set(stepmap.PROCESS_STEP)) == [], "a new process needs an entry in genosuv/stepmap.py"
    ids = {s["id"] for s in pipeline_steps.STEPS}
    assert sorted(set(stepmap.STEP_PROCESSES) - ids) == []
    assert all(s["procs"] == stepmap.procs(s["id"]) for s in pipeline_steps.STEPS)             # the page receives them
    assert len(stepmap.PROCESS_STEP) == sum(len(v) for v in stepmap.STEP_PROCESSES.values())    # no process listed under two steps


LOG = """Nov-15 03:56:56.751 [Task submitter] INFO  nextflow.Session - [38/c223ac] Submitted process > MAP_CONSENSUS (110)
Nov-15 03:56:58.560 [Task monitor] DEBUG n.processor.TaskPollingMonitor - Task completed > TaskHandler[id: 35; name: MAP_CONSENSUS (110); status: COMPLETED; exit: 0; error: -; workDir: /x]
Nov-15 03:56:58.635 [Task submitter] INFO  nextflow.Session - [39/f0fab9] Submitted process > MAP_CONSENSUS (109)
Nov-15 03:57:08.142 [Task submitter] INFO  nextflow.Session - [ea/d2871f] Submitted process > FASTP (1)
Nov-15 03:57:09.000 [Task monitor] DEBUG n.processor.TaskPollingMonitor - Task completed > TaskHandler[id: 36; name: FASTP (1); status: FAILED; exit: 1; error: -; workDir: /x]
Nov-15 03:57:10.000 [Task submitter] INFO  nextflow.Session - [aa/111111] Submitted process > WF:SUB:KRAKEN2 (7)
Nov-15 03:57:11.000 [main] INFO  nextflow.Session - [bb/222222] Cached process > GENOME_QC
"""


def _parse(text):
    tasks = {}
    for line in text.splitlines():
        nftrack.parse_line(line, tasks)
    return nftrack.counts(tasks)


def test_the_log_is_read_into_per_process_counts():
    c = _parse(LOG)
    assert c["MAP_CONSENSUS"] == {"submitted": 2, "pending": 1, "done": 1, "failed": 0, "cached": 0}
    assert c["FASTP"]["failed"] == 1 and c["FASTP"]["pending"] == 0
    assert c["KRAKEN2"]["pending"] == 1                                    # a sub-workflow prefix is dropped
    assert c["GENOME_QC"] == {"submitted": 0, "pending": 0, "done": 0, "failed": 0, "cached": 1}


def test_a_failed_task_that_is_retried_and_succeeds_leaves_no_failure():
    log = (LOG + "[x] Submitted process > FASTP (1)\n"
           "Task completed > TaskHandler[id: 40; name: FASTP (1); status: COMPLETED; exit: 0; error: -; workDir: /x]\n")
    assert _parse(log)["FASTP"] == {"submitted": 1, "pending": 0, "done": 1, "failed": 0, "cached": 0}


def test_progress_reads_only_what_is_new_and_never_half_a_line(tmp_path):
    f = tmp_path / ".nextflow.log"
    f.write_text("[a] Submitted process > FASTP (1)\n[b] Submitted process > FAS", encoding="utf-8")
    nftrack._CACHE.clear()
    assert nftrack.progress(tmp_path) == {"FASTP": {"submitted": 1, "pending": 1, "done": 0, "failed": 0, "cached": 0}}      # the cut line waits
    with open(f, "a", encoding="utf-8") as fh:
        fh.write("TP (2)\nTask completed > TaskHandler[id: 1; name: FASTP (1); status: COMPLETED; exit: 0; error: -;\n")
    c = nftrack.progress(tmp_path)["FASTP"]
    assert (c["submitted"], c["done"], c["pending"]) == (2, 1, 1)
    f.write_text("[a] Submitted process > ISNV (1)\n", encoding="utf-8")                                                  # a fresh attempt: a fresh log
    assert list(nftrack.progress(tmp_path)) == ["ISNV"]
    assert nftrack.progress(tmp_path / "nothing") == {}


def test_the_job_answer_carries_the_counts(tmp_path, monkeypatch):
    (tmp_path / "r1").mkdir()
    (tmp_path / "r1" / ".nextflow.log").write_text("[a] Submitted process > GENOME_QC\n", encoding="utf-8")
    nftrack._CACHE.clear()
    monkeypatch.setitem(web.JOBS, "j1", {"label": "x", "state": "running", "log": "", "run": "r1", "step": "Run the analysis pipeline (Nextflow)", "step_no": 3, "steps": [1, 2, 3],
                                         "progress_file": None, "started": 1.0, "run_path": str(tmp_path / "r1")})
    out = web.job_json("j1", tmp_path)
    assert out["tasks"]["GENOME_QC"]["pending"] == 1


# ------------------------------------------------------------ the page's rules, run under node with stand-ins for the page's own state
HARNESS = r"""
const src = require('fs').readFileSync(process.argv[1], 'utf8');
const start = src.indexOf('function stepTasks(st,tasks)'), end = src.indexOf("/* The clock ticks here, not on the server's answer.");
const code = src.slice(start, end);
const steps = JSON.parse(process.argv[2]);
const PIPE = {steps}, S = {mon: {kind: 'run'}};
const applicable = () => true, inMode = () => true, isOn = () => true, stepById = id => steps.find(s => s.id === id);
eval(code + ';globalThis.live=liveStates;globalThis.fin=finalStates;');
const j = JSON.parse(process.argv[3]);
console.log(JSON.stringify({live: live(j), fin: fin(j)}));
"""


def _run(job):
    steps = [{"id": s["id"], "procs": s["procs"], "optional": s.get("optional", False)} for s in pipeline_steps.STEPS]
    r = subprocess.run(["node", "-e", HARNESS, str(PAGE), json.dumps(steps), json.dumps(job)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return json.loads(r.stdout)


def T(sub=0, pend=0, done=0, failed=0, cached=0):
    return {"submitted": sub, "pending": pend, "done": done, "failed": failed, "cached": cached}


@pytest.mark.skipif(not shutil.which("node"), reason="node is not installed")
def test_only_the_step_that_is_working_shows_a_spinner_and_finished_steps_are_ticked():
    job = {"state": "running", "step": "Run the analysis pipeline (Nextflow)",
           "tasks": {"VALIDATE": T(1, 0, 1), "FASTP": T(10, 0, 10), "MERGE_LANES": T(10, 0, 10), "MAP_CONSENSUS": T(10, 4, 6), "SAMPLE_STATS": T(6, 0, 6)}}
    live = _run(job)["live"]
    assert live["consensus"] == "running"                                    # a task of its own is unfinished
    assert live["qc"] == "done"                                              # all of FASTP and MERGE_LANES finished
    assert "tree" not in live and "outputs" not in live and "dashboard" not in live   # not started: no spinner, no tick
    assert sum(1 for v in live.values() if v == "running") == 1             # exactly one spinner


@pytest.mark.skipif(not shutil.which("node"), reason="node is not installed")
def test_a_failed_task_marks_its_own_step_not_the_others():
    job = {"state": "failed", "step": "Run the analysis pipeline (Nextflow)",
           "tasks": {"FASTP": T(10, 0, 10), "MAP_CONSENSUS": T(10, 0, 8, 2), "GENOME_QC": T(0, 0, 0, 0, 0)}}
    out = _run(job)
    assert out["fin"]["consensus"] == "failed" and out["fin"]["qc"] == "done"
    assert "qcgenome" not in out["fin"]                                      # never started: not failed


@pytest.mark.skipif(not shutil.which("node"), reason="node is not installed")
def test_a_step_cut_off_mid_task_is_where_a_stopped_run_stopped_and_a_finished_run_is_all_done():
    tasks = {"FASTP": T(5, 0, 5), "ALIGN_TREE": T(1, 1, 0)}
    stopped = _run({"state": "cancelled", "step": "Run the analysis pipeline (Nextflow)", "tasks": tasks})["fin"]
    assert stopped["tree"] == "failed" and stopped["qc"] == "done"
    finished = _run({"state": "done", "step": "Run the analysis pipeline (Nextflow)", "tasks": {"FASTP": T(5, 0, 5), "ALIGN_TREE": T(1, 0, 1), "DASHBOARD": T(1, 0, 1)}})["fin"]
    assert finished["tree"] == "done" and finished["dashboard"] == "done" and "isnv" not in finished     # a step that did not run is not ticked


@pytest.mark.skipif(not shutil.which("node"), reason="node is not installed")
def test_reused_work_after_a_resume_counts_as_done_and_the_early_phases_follow_the_job_text():
    live = _run({"state": "running", "step": "Run the analysis pipeline (Nextflow)", "tasks": {"FASTP": T(0, 0, 0, 0, 12), "MAP_CONSENSUS": T(3, 3, 0)}})["live"]
    assert live["qc"] == "done" and live["consensus"] == "running"
    early = _run({"state": "running", "step": "Check SampleSheet and metadata", "tasks": {}})["live"]
    assert early == {"data": "done", "sheet": "running"}
    demux = _run({"state": "running", "step": "Split reads by sample (local demultiplexer)", "tasks": {}})["live"]
    assert demux == {"data": "done", "sheet": "done", "demux": "running"}


def test_a_spinner_belongs_only_to_the_run_being_watched():
    html = PAGE.read_text(encoding="utf-8")
    assert "S.jobj.run===S.runName" in html and "Running · ${a.done+a.failed} of ${a.sub} tasks" in html
