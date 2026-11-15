"""A run never stops silently: every way of failing ends with an ERROR in the log, where the console shows it in red."""
import sys
import time

import pytest

from genosuv import web


def _run(tmp_path, steps, wait=30):
    jid = web.start_job("t " + tmp_path.name, steps, tmp_path, tmp_path)
    for _ in range(wait * 10):
        if web.JOBS[jid]["state"] != "running":
            break
        time.sleep(0.1)
    return web.JOBS[jid]


def _py(code):
    return {"title": "step", "argv": [sys.executable, "-c", code], "progress": None}


def test_a_step_that_fails_says_so_with_its_code_its_meaning_and_its_last_output(tmp_path):
    j = _run(tmp_path, [_py("import sys; print('about to fail'); print('Traceback (most recent call last):'); print('ValueError: nope'); sys.exit(3)")])
    assert j["state"] == "failed"
    log = j["log"]
    assert 'ERROR: step "step" stopped with exit code 3' in log
    assert "ERROR: the last lines of output were:" in log and "ValueError: nope" in log.split("the last lines of output were:")[1]
    assert "ERROR: the run has stopped" in log
    assert log.rstrip().splitlines()[-1].startswith("ERROR:")                 # the reason is at the bottom, not only somewhere above


def test_the_code_is_explained_in_words():
    assert "out of memory" in web.exit_meaning(137) and "out of memory" in web.exit_meaning(-9)
    assert "timed out" in web.exit_meaning(124) and "not found" in web.exit_meaning(127) and "terminated" in web.exit_meaning(143)
    assert "signal 11" in web.exit_meaning(-11) and "does not accept" in web.exit_meaning(2) and "failure" in web.exit_meaning(1)


def test_a_program_that_cannot_start_is_reported_not_swallowed(tmp_path):
    j = _run(tmp_path, [{"title": "missing tool", "argv": ["this-program-does-not-exist-xyz"], "progress": None}])
    assert j["state"] == "failed"
    assert 'ERROR: step "missing tool" could not start:' in j["log"] and "FileNotFoundError" in j["log"] and "ERROR: the run has stopped" in j["log"]


def test_later_steps_do_not_run_after_a_failure_and_earlier_output_is_kept(tmp_path):
    j = _run(tmp_path, [_py("print('first ok')"), _py("import sys; sys.exit(1)"), _py("print('must not run')")])
    assert j["state"] == "failed" and "first ok" in j["log"] and "must not run" not in j["log"]
    assert [r["rc"] for r in j["steps_done"]] == [0, 1]


def test_a_bug_inside_the_runner_still_ends_the_run_with_an_error(tmp_path, monkeypatch):
    def boom():
        raise RuntimeError("env exploded")
    monkeypatch.setattr(web, "_env", boom)
    j = _run(tmp_path, [_py("print(1)")])
    assert j["state"] == "failed"
    assert "could not start: RuntimeError: env exploded" in j["log"]


def test_an_unexpected_error_in_the_thread_is_logged_with_its_traceback(tmp_path, monkeypatch):
    j_steps = [_py("print(1)")]
    orig = web.JOBS.__class__

    class Bad(dict):
        def setdefault(self, *a, **k):
            raise KeyError("steps_done broke")
    jid = "x-bug"
    web.JOBS[jid] = Bad({"id": jid, "slog": None, "cfg": None, "run_path": str(tmp_path), "label": "bug", "state": "running", "log": "", "run": tmp_path.name,
                         "started": time.time(), "steps": [], "step_no": 0, "step": "", "progress_file": None})
    web.run_job(jid, j_steps, tmp_path)
    j = web.JOBS[jid]
    assert j["state"] == "failed" and "GenoSuv itself hit a problem" in j["log"] and "Traceback (most recent call last)" in j["log"]


def test_a_cancelled_run_is_a_warning_not_a_silent_stop(tmp_path):
    jid = web.start_job("cancel " + tmp_path.name, [_py("import time; time.sleep(30)")], tmp_path, tmp_path)
    for _ in range(50):
        if web.JOBS[jid].get("proc"):
            break
        time.sleep(0.1)
    web.JOBS[jid]["cancel"] = True
    web.JOBS[jid]["proc"].kill()
    for _ in range(100):
        if web.JOBS[jid]["state"] != "running":
            break
        time.sleep(0.1)
    j = web.JOBS[jid]
    assert j["state"] == "failed" and "WARNING: cancelled by you" in j["log"]


def test_the_page_colours_errors_red_and_warnings_yellow_and_never_hides_a_console_failure():
    page = (web.Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    for needle in (".lg-err{color:#ff6b6b", ".lg-warn{color:#f4c542", "function logHtml(", "function logClass(", "logHtml(j.log)", "logHtml(j.text||", "ERROR: the console could not be updated"):
        assert needle in page, needle


@pytest.mark.skipif(not __import__("shutil").which("node"), reason="node is not installed")
def test_the_colour_rules_on_real_looking_console_lines():
    import json
    import subprocess
    from pathlib import Path
    here = Path(__file__).parent
    cases = ['ERROR: step "x" stopped with exit code 3', "Traceback (most recent call last):", "ValueError: nope", "Error executing process > 'MAP_CONSENSUS'",
             "Caused by:", "[exit 1]", "[step exited with code 2]", "WARN: No tree/cluster step ran", "WARNING: cancelled by you", "samplesheet: 0 errors, 12 findings",
             "0 warnings", "no errors found", "=== Check SampleSheet and metadata ===", "fastp read1 error rate 0.3%", "[1/3] mapping reads", "Nextflow is not ready", "bash: foo: command not found"]
    out = subprocess.run(["node", str(here / "check_logcolor.js"), str(here.parent / "genosuv" / "data" / "wizard.html"), json.dumps(cases)], capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    got = dict((l, c) for l, c in json.loads(out.stdout))
    for l in cases[:7]:
        assert got[l] == "lg-err", l
    for l in ("WARN: No tree/cluster step ran", "WARNING: cancelled by you", "Nextflow is not ready"):
        assert got[l] == "lg-warn", l
    assert got["bash: foo: command not found"] == "lg-err" and got["=== Check SampleSheet and metadata ==="] == "lg-step"
    for l in ("samplesheet: 0 errors, 12 findings", "0 warnings", "no errors found", "fastp read1 error rate 0.3%", "[1/3] mapping reads"):
        assert got[l] == "", l                                              # numbers of zero and ordinary words are not alarms
