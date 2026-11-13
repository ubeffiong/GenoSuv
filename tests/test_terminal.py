"""The console terminal: a shell in the working folder, recorded in the session log.

A terminal is the one feature here that turns "can read run data" into "can run code on this
computer", so the tests concentrate on its limits: it stays inside the working folder, it is
unavailable when the server is reachable from the network, and nothing it does is invisible.
"""
from __future__ import annotations

import json
import threading
import urllib.error
import urllib.parse
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from genosuv import terminal, web


def _term(tmp_path, allow=True, log=None):
    root = tmp_path / "runs"
    root.mkdir(exist_ok=True)
    return terminal.Terminal(root, log=log, allow=allow)


# ---------------------------------------------------------------- confinement
def test_it_starts_in_the_working_folder(tmp_path):
    t = _term(tmp_path)
    assert t.cwd == tmp_path / "runs" and t.rel_cwd() == "."


def test_cd_stays_inside_the_working_folder(tmp_path):
    t = _term(tmp_path)
    (t.root / "261031_20260101-000000").mkdir()
    t.set_cwd("261031_20260101-000000")
    assert t.rel_cwd() == "261031_20260101-000000"
    t.set_cwd("..")                                   # back to the working folder: allowed
    assert t.rel_cwd() == "."
    with pytest.raises(terminal.TerminalError, match="outside the working folder"):
        t.set_cwd("..")                               # out of it: refused
    with pytest.raises(terminal.TerminalError, match="outside the working folder"):
        t.set_cwd(str(tmp_path))


def test_cd_to_a_missing_folder_says_so(tmp_path):
    with pytest.raises(terminal.TerminalError, match="no such folder"):
        _term(tmp_path).set_cwd("not_here")


def test_cd_is_handled_by_the_terminal_not_the_child(tmp_path):
    """A child process cannot change its parent's directory, so a typed `cd` would appear to
    work and then not: the next command would run somewhere else."""
    t = _term(tmp_path)
    (t.root / "sub").mkdir()
    r = t.run("cd sub")
    assert r["exit"] == 0 and r["cwd"] == "sub" and t.cwd == t.root / "sub"
    r2 = t.run("cd")
    assert r2["cwd"] == "."


# ---------------------------------------------------------------- running
@pytest.mark.skipif(not terminal.available_shells(), reason="no shell on this machine")
def test_a_command_runs_in_the_working_folder_and_returns_its_output(tmp_path):
    t = _term(tmp_path)
    (t.root / "marker.txt").write_text("hello", encoding="utf-8")
    cmd = "Get-ChildItem -Name" if t.shell == "powershell" else "ls"
    r = t.run(cmd)
    assert r["exit"] == 0 and "marker.txt" in r["output"]


@pytest.mark.skipif(not terminal.available_shells(), reason="no shell on this machine")
def test_a_failing_command_reports_its_exit_code(tmp_path):
    t = _term(tmp_path)
    cmd = "exit 3"
    r = t.run(cmd)
    assert r["exit"] == 3


def test_an_empty_command_is_refused(tmp_path):
    with pytest.raises(terminal.TerminalError, match="type a command"):
        _term(tmp_path).run("   ")


def test_an_absurdly_long_command_is_refused(tmp_path):
    with pytest.raises(terminal.TerminalError, match="longer than"):
        _term(tmp_path).run("echo " + "x" * terminal.MAX_COMMAND)


@pytest.mark.skipif(not terminal.available_shells(), reason="no shell on this machine")
def test_output_is_capped(tmp_path, monkeypatch):
    monkeypatch.setattr(terminal, "MAX_OUTPUT", 200)
    t = _term(tmp_path)
    cmd = ("1..500 | ForEach-Object { 'line ' + $_ }" if t.shell == "powershell" else "seq 1 500")
    r = t.run(cmd)
    assert len(r["output"]) <= 260 and "truncated" in r["output"]


# ---------------------------------------------------------------- it is never invisible
def test_every_command_goes_into_the_session_log(tmp_path):
    """The point of running it here rather than in a separate window: the record of a run
    includes what was done to it by hand."""
    seen = []

    class FakeLog:
        def event(self, kind, **kw):
            seen.append((kind, kw))

    t = _term(tmp_path, log=FakeLog())
    (t.root / "sub").mkdir()
    t.run("cd sub")
    assert seen and seen[0][0] == "terminal"
    assert seen[0][1]["command"] == "cd sub" and seen[0][1]["exit"] == 0
    assert t.history and t.history[-1]["command"] == "cd sub"


def test_disabled_when_the_server_is_reachable_from_the_network(tmp_path):
    t = _term(tmp_path, allow=False)
    with pytest.raises(terminal.TerminalError, match="reachable from the network"):
        t.run("echo hi")
    assert t.state()["enabled"] is False


# ---------------------------------------------------------------- through the API
def _start(tmp_path):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def _call(base, path, body=None):
    data = json.dumps(body).encode() if body is not None else None
    req = urllib.request.Request(base + path, data=data, method="POST" if data else "GET",
                                 headers={"Content-Type": "application/json"} if data else {})
    try:
        r = urllib.request.urlopen(req)
        return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


@pytest.mark.skipif(not terminal.available_shells(), reason="no shell on this machine")
def test_the_api_runs_a_command_and_reports_the_working_folder(tmp_path):
    (tmp_path / "runs").mkdir()
    srv, base = _start(tmp_path)
    try:
        code, st = _call(base, "/api/terminal")
        assert code == 200 and st["cwd"] == "." and st["enabled"]
        cmd = "Write-Output ok" if (st.get("shell") == "powershell") else "echo ok"
        code, r = _call(base, "/api/terminal/run", {"command": cmd})
        assert code == 200 and r["exit"] == 0 and "ok" in r["output"]
    finally:
        srv.shutdown()


def test_the_api_refuses_a_folder_outside_the_working_folder(tmp_path):
    (tmp_path / "runs").mkdir()
    srv, base = _start(tmp_path)
    try:
        code, r = _call(base, "/api/terminal/cd", {"path": str(tmp_path)})
        assert code == 400 and "outside the working folder" in r["error"]
    finally:
        srv.shutdown()


def test_the_terminal_needs_the_session_token_like_everything_else(tmp_path):
    (tmp_path / "runs").mkdir()
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))   # token NOT disabled
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        code, _ = _call(base, "/api/terminal/run", {"command": "echo hi"})
        assert code == 403
    finally:
        srv.shutdown()


def test_the_default_shell_is_where_the_pipeline_runs():
    """Windows: WSL, because Nextflow, Docker and the aligners are there and not on the Windows
    PATH. Linux/macOS: the login shell, for the same reason."""
    shells = terminal.available_shells()
    if not shells:
        pytest.skip("no shell here")
    d = terminal.default_shell()
    assert d in shells
    if terminal.IS_WIN and "wsl" in shells:
        assert d == "wsl", "a PowerShell default could not reach the pipeline on Windows"
    if not terminal.IS_WIN and "posix" in shells:
        assert d == "posix"


def test_every_platform_offers_at_least_one_shell():
    """Windows, Linux and macOS must all get a usable terminal."""
    assert terminal.available_shells(), "no shell was offered on this platform"


def test_switching_to_a_shell_this_machine_lacks_is_refused(tmp_path):
    t = _term(tmp_path)
    with pytest.raises(terminal.TerminalError):
        t.use_shell("nonesuch")


@pytest.mark.skipif("powershell" not in terminal.available_shells() or "wsl" not in terminal.available_shells(),
                    reason="needs both WSL and PowerShell")
def test_the_prompt_says_which_shell_the_next_command_lands_in(tmp_path):
    t = _term(tmp_path)
    t.use_shell("wsl")
    assert t.prompt().endswith("$") and "/mnt/" in t.prompt()
    t.use_shell("powershell")
    assert t.prompt().startswith("PS ")


def test_the_page_offers_the_three_views_and_a_narrow_job_selector():
    page = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert 'id="tt"' in page and "Terminal" in page
    assert "max-width:180px" in page, "the job selector was taking a third of the header"
    # the three tabs must answer different questions, and the page must say which
    assert "C_HINT" in page and "sessLine" in page
