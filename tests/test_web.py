import json
import urllib.parse
import threading, time, urllib.request, urllib.error
from http.server import ThreadingHTTPServer
import pytest
from genosuv import web


def _start(tmp_path):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True        # the session token is exercised in test_web.test_session_token
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def test_demo_job_and_security(tmp_path):
    srv, base = _start(tmp_path)
    try:
        assert b"Prepare a run" in urllib.request.urlopen(base + "/classic").read()
        req = urllib.request.Request(base + "/demo", data=b"n=8", method="POST")
        opener = urllib.request.build_opener(urllib.request.HTTPRedirectHandler())
        r = opener.open(req)
        jobpath = r.geturl()
        for _ in range(120):
            body = urllib.request.urlopen(jobpath).read().decode()
            if "running" not in body.split("</h2>")[0]:
                break
            time.sleep(1)
        assert "done" in body.split("</h2>")[0], body[-1500:]
        runs = [p for p in (tmp_path / "runs").iterdir() if not p.name.startswith(".")]
        assert (runs[0] / "results" / "genosuv_report.html").exists()
        # path traversal refused, cross-origin POST refused
        for bad in ("/files/../pyproject.toml", "/files/%2e%2e/x"):
            try:
                urllib.request.urlopen(base + bad); assert False
            except urllib.error.HTTPError as e:
                assert e.code in (403, 404)
        req = urllib.request.Request(base + "/demo", data=b"n=8", method="POST", headers={"Origin": "http://evil.example"})
        try:
            urllib.request.urlopen(req); assert False
        except urllib.error.HTTPError as e:
            assert e.code == 403
    finally:
        srv.shutdown()


def test_prepare_upload(tmp_path):
    from pathlib import Path
    d = Path(__file__).parent / "data"
    srv, base = _start(tmp_path)
    try:
        b = "XBOUNDARYX"
        parts = [("run", None, b"t1")] + [(k, f, (d / f).read_bytes()) for k, f in
                 (("samplesheet", "SampleSheet.csv"), ("metadata", "metadata.xlsx"), ("runinfo", "RunInfo.xml"))]
        body = b""
        for k, f, v in parts:
            body += f'--{b}\r\nContent-Disposition: form-data; name="{k}"'.encode()
            body += (f'; filename="{f}"'.encode() if f else b"") + b"\r\n\r\n" + v + b"\r\n"
        body += f"--{b}--\r\n".encode()
        req = urllib.request.Request(base + "/prepare", data=body, method="POST",
                                     headers={"Content-Type": f"multipart/form-data; boundary={b}"})
        jobpath = urllib.request.urlopen(req).geturl()
        for _ in range(60):
            page = urllib.request.urlopen(jobpath).read().decode()
            if "running" not in page.split("</h2>")[0]:
                break
            time.sleep(1)
        assert "done" in page.split("</h2>")[0], page[-1200:]
        assert (tmp_path / "runs" / "t1" / "prepare" / "prepare_report.html").exists()
    finally:
        srv.shutdown()


def test_wizard_api(tmp_path):
    import json
    from pathlib import Path
    d = Path(__file__).parent / "data"
    srv, base = _start(tmp_path)
    try:
        assert b"Pipeline steps" in urllib.request.urlopen(base + "/").read()
        get = lambda p: json.loads(urllib.request.urlopen(base + p).read())
        det = get("/api/detect?path=" + urllib.parse.quote(str(d)))
        assert det["metadata"].endswith("metadata.xlsx") and det["samplesheet"].endswith("SampleSheet.csv")
        assert get("/api/browse?path=" + urllib.parse.quote(str(d)))["entries"]
        assert {c["id"] for c in get("/api/env")["checks"]} >= {"python", "numpy", "docker", "nextflow"}
        # start a 'check my files' job through the API and follow it
        body = json.dumps({"kind": "prepare", "run_name": "api1", "run_dir": str(d),
                           "samplesheet": det["samplesheet"], "metadata": det["metadata"]}).encode()
        req = urllib.request.Request(base + "/api/start", data=body, method="POST", headers={"Content-Type": "application/json"})
        jid = json.loads(urllib.request.urlopen(req).read())["id"]
        for _ in range(60):
            j = get("/api/job/" + urllib.parse.quote(jid))
            if j["state"] != "running":
                break
            time.sleep(1)
        assert j["state"] == "done", j["log"][-800:]
        assert j["report"].endswith("prepare_report.html")
        # protections: bad Host header, cross-origin API POST, full run without refs
        for hdr, path, data in (({"Host": "evil.example"}, "/api/runs", None),
                                ({"Origin": "http://evil.example", "Content-Type": "application/json"}, "/api/start", b"{}")):
            try:
                urllib.request.urlopen(urllib.request.Request(base + path, data=data, headers=hdr)); assert False
            except urllib.error.HTTPError as e:
                assert e.code == 403
        req = urllib.request.Request(base + "/api/start", data=json.dumps({"kind": "all", "run_name": "x", "run_dir": str(d),
                                     "samplesheet": det["samplesheet"], "metadata": det["metadata"]}).encode(),
                                     method="POST", headers={"Content-Type": "application/json"})
        try:
            urllib.request.urlopen(req); assert False
        except urllib.error.HTTPError as e:
            assert e.code == 400 and b"reference" in e.read()
    finally:
        srv.shutdown()


def test_wsl_path_and_script():
    from genosuv import wizard
    assert wizard.win_to_wsl(r"F:\IRCE Project Drive\a b\c.csv") == "/mnt/f/IRCE Project Drive/a b/c.csv"
    assert wizard.win_to_wsl("/already/posix") == "/already/posix"


def test_app_window_geometry():
    from genosuv import appwindow
    w, h, x, y = appwindow.window_geometry(1920, 1080)
    assert (w, h) == (960, 810) and (x, y) == (480, 135)       # 1/2 width, 3/4 height, centred
    assert appwindow.window_geometry(800, 600)[0] >= 720         # never smaller than a usable minimum


def test_tree_sessions_console(tmp_path):
    import json
    srv, base = _start(tmp_path)
    try:
        (tmp_path / "runs" / "r1" / "sub").mkdir(parents=True)
        (tmp_path / "runs" / "r1" / "sub" / "a.txt").write_text("hello")
        get = lambda p: json.loads(urllib.request.urlopen(base + p).read())
        t = get("/api/tree?path=")
        assert any(e["name"] == "r1" and e["dir"] for e in t["entries"])
        assert not any(e["name"].startswith(".") for e in t["entries"])          # .genosuv stays hidden
        assert get("/api/tree?path=r1/sub")["entries"][0]["name"] == "a.txt"
        for bad in ("/api/tree?path=..", "/api/tree?path=../../"):
            try:
                urllib.request.urlopen(base + bad); assert False
            except urllib.error.HTTPError as e:
                assert e.code in (403, 404)
        # run a job, then check console, session log, saved job log and folder-tree snapshot
        req = urllib.request.Request(base + "/demo", data=b"n=8", method="POST")
        jobpath = urllib.request.build_opener().open(req).geturl()
        for _ in range(120):
            if "running" not in urllib.request.urlopen(jobpath).read().decode().split("</h2>")[0]:
                break
            time.sleep(1)
        con = get("/api/console")
        assert con["state"] == "done" and "demo" in con["text"] and con["jobs"]
        ev = get("/api/sessions")["events"]
        kinds = [e["kind"] for e in ev]
        assert kinds[0] == "server_start" and "job_start" in kinds and "job_end" in kinds
        d = tmp_path / "runs" / ".genosuv"
        assert list((d / "job_logs").glob("*.log")) and "demo_" in (d / "folder_tree.txt").read_text()
        assert "job_end" in (d / "session_log.txt").read_text()
    finally:
        srv.shutdown()


def test_pipeline_script_uses_own_run_dir(tmp_path):
    from genosuv import wizard
    run = tmp_path / "r1"
    cfg = {"fastq_dir": str(run / "fastq"), "samplesheet": str(tmp_path / "s.csv"), "metadata": str(tmp_path / "m.xlsx"),
           "refs": str(tmp_path / "refs.fa")}
    sh = wizard.nextflow_script(cfg, run)
    cd_lines = [l for l in sh.splitlines() if l.startswith("mkdir -p") or l.startswith("cd ")]
    assert cd_lines and "r1" in cd_lines[-1]           # cwd = the run folder, not the shared repo folder
    assert str(wizard.REPO).replace("\\", "/") not in cd_lines[-1].replace("\\", "/")
    assert "-w $HOME/nfwork_r1" in sh                  # work dir also per run


def test_page_and_api_come_from_the_same_version(tmp_path):
    import json
    srv, base = _start(tmp_path)
    try:
        page = urllib.request.urlopen(base + "/").read().decode()
        runs = json.loads(urllib.request.urlopen(base + "/api/runs").read())
        assert "__BUILD__" not in page and "__API__" not in page                       # placeholders filled in once, at server start
        assert f'name="genosuv-build" content="{runs["build"]}"' in page and f'content="{runs["api_level"]}"' in page
        assert runs["api_level"] >= 6
        # the page is served from the process's own copy, so editing the file on disk cannot desynchronise page and API
        from pathlib import Path as P
        f = P(web.__file__).parent / "data" / "wizard.html"
        assert urllib.request.urlopen(base + "/").read() == web.PAGE and web.PAGE.startswith(b"<!doctype html>")
        # an unknown endpoint is reported as such (the page turns this into a clear 'server is out of date' message)
        try:
            urllib.request.urlopen(base + "/api/nope"); assert False
        except urllib.error.HTTPError as e:
            assert e.code == 404 and json.loads(e.read())["error"] == "unknown endpoint"
        # restart is refused while a run is active (it would interrupt it)
        web.JOBS["fake-running"] = {"label": "demo", "state": "running", "run": "x", "log": "", "started": 0}
        try:
            req = urllib.request.Request(base + "/api/restart", data=b"{}", method="POST", headers={"Content-Type": "application/json"})
            try:
                urllib.request.urlopen(req); assert False
            except urllib.error.HTTPError as e:
                assert e.code == 400 and b"in progress" in e.read()
        finally:
            web.JOBS.pop("fake-running")
    finally:
        srv.shutdown()


def test_session_token_required_and_accepted(tmp_path):
    """Without this session's token the UI must refuse: loopback is not authentication."""
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        for path in ("/", "/classic", "/api/workspace"):
            try:
                urllib.request.urlopen(base + path)
                assert False, f"{path} served without a token"
            except urllib.error.HTTPError as e:
                assert e.code == 403
        # query parameter works, and the page hands out a cookie for its own fetches
        r = urllib.request.urlopen(base + "/classic?t=" + web.SESSION_TOKEN)
        assert r.status == 200 and "genosuv_token_" in (r.headers.get("Set-Cookie") or "")
        # header works for API calls
        req = urllib.request.Request(base + "/api/workspace",
                                     headers={"X-GenoSuv-Token": web.SESSION_TOKEN})
        assert urllib.request.urlopen(req).status == 200
        # a wrong token is refused
        req = urllib.request.Request(base + "/api/workspace", headers={"X-GenoSuv-Token": "nope"})
        try:
            urllib.request.urlopen(req)
            assert False, "a wrong token was accepted"
        except urllib.error.HTTPError as e:
            assert e.code == 403
    finally:
        srv.shutdown()


def test_run_files_stream_and_support_range(tmp_path):
    """Run folders hold multi-GB files: they must not be read into memory, and a viewer must
    be able to seek (Range) and resume."""
    runs = tmp_path / "runs" / "R1"
    runs.mkdir(parents=True)
    (runs / "big.txt").write_bytes(b"0123456789" * 100)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        r = urllib.request.urlopen(base + "/files/R1/big.txt")
        assert r.status == 200 and r.headers.get("Accept-Ranges") == "bytes"
        assert len(r.read()) == 1000
        req = urllib.request.Request(base + "/files/R1/big.txt", headers={"Range": "bytes=10-19"})
        r = urllib.request.urlopen(req)
        assert r.status == 206 and r.read() == b"0123456789"
        assert r.headers.get("Content-Range") == "bytes 10-19/1000"
        req = urllib.request.Request(base + "/files/R1/big.txt", headers={"Range": "bytes=5000-"})
        try:
            urllib.request.urlopen(req)
            assert False, "a range past the end must be refused"
        except urllib.error.HTTPError as e:
            assert e.code == 416
    finally:
        srv.shutdown()


def test_dot_folders_are_not_served_or_listed(tmp_path):
    """Was: /files served and listed dot-folders, so an old runs/.app_profile (a browser profile with
    cookies) and the session logs under runs/.genosuv were reachable by URL."""
    runs = tmp_path / "runs"
    (runs / "R1").mkdir(parents=True)
    (runs / "R1" / "ok.txt").write_text("fine")
    (runs / ".app_profile" / "Default").mkdir(parents=True)
    (runs / ".app_profile" / "Default" / "Cookies").write_text("secret")
    (runs / ".genosuv").mkdir()
    (runs / ".genosuv" / "folder_tree.txt").write_text("tree")
    (runs / ".genosuv" / "session_log.txt").write_text("log")
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"

    def code(path):
        try:
            return urllib.request.urlopen(base + path).status
        except urllib.error.HTTPError as e:
            return e.code
    try:
        assert code("/files/R1/ok.txt") == 200
        assert code("/files/.app_profile/Default/Cookies") == 404
        assert code("/files/.app_profile/") == 404
        assert code("/files/.genosuv/session_log.txt") == 404
        assert code("/files/.genosuv/folder_tree.txt") == 200      # the one snapshot the UI links to
        listing = urllib.request.urlopen(base + "/files/").read().decode()
        assert "R1" in listing and ".app_profile" not in listing and ".genosuv" not in listing
    finally:
        srv.shutdown()


def test_a_second_server_cannot_share_the_port(tmp_path):
    """Windows' SO_REUSEADDR let a second `genosuv serve` bind a port that was already being
    listened on; the two then split connections and the page talked to whichever accepted
    first - which looked like "this GenoSuv server is out of date", because sometimes it was."""
    first = web.ExclusiveHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    port = first.server_address[1]
    try:
        with pytest.raises(OSError):
            web.ExclusiveHTTPServer(("127.0.0.1", port), web.make_handler(tmp_path))
    finally:
        first.server_close()


def test_the_page_does_not_claim_there_is_no_access_control():
    """The page said "this page has no login" after a session key was added: a statement about
    security that is out of date in the reassuring direction."""
    from pathlib import Path
    page = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert "has no login and" not in page
    assert "session key" in page


def test_a_job_starts_even_when_the_server_root_does_not_exist(tmp_path):
    """Was: --root only names the directory jobs start in; if it did not exist, Popen raised WinError 267 and the
    job died before it started with a message that read like a bug in the job."""
    from pathlib import Path
    import json
    d = Path(__file__).parent / "data"
    handler = web.make_handler(tmp_path)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), handler)
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        run = tmp_path / "runs" / "r1"
        run.mkdir(parents=True)
        jid = web.start_job("t", [{"title": "echo", "argv": [__import__("sys").executable, "-c", "print('ran')"], "progress": None}],
                            run, tmp_path / "no" / "such" / "root")
        for _ in range(40):
            if web.JOBS[jid]["state"] != "running":
                break
            time.sleep(0.25)
        assert web.JOBS[jid]["state"] == "done", web.JOBS[jid]["log"][-300:]
        assert "ran" in web.JOBS[jid]["log"]
    finally:
        srv.shutdown()


def test_console_header_shows_an_animator_not_a_running_commentary():
    """The header used to read "running · <current step>". The step changed every few seconds,
    so the bar twitched and the text competed with the log underneath it. A running job now
    shows a small spinner; the step name stays reachable as the tooltip."""
    from pathlib import Path
    page = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert "${j.state}${j.step?' · '+j.step:''}" not in page, "the step sentence is back in the header"
    assert "cspin" in page and "@keyframes spin" in page
    assert "prefers-reduced-motion" in page, "an animation needs a reduced-motion fallback"
    # the information is not lost, only moved
    assert "aria-label" in page and "'Running: '+step" in page


def test_a_forgotten_job_is_answered_from_the_runs_saved_state(tmp_path):
    """Restarting the server empties the in-memory job table. Answering 404 and nothing else
    left the page showing "In progress", frozen at whatever percentage it last saw - which is
    exactly what happened to a run that had in fact failed two hours earlier."""
    import json as _json
    runs = tmp_path / "runs" / "r1_20260101-000000"
    runs.mkdir(parents=True)
    (runs / "run_state.json").write_text(_json.dumps(
        {"state": "failed", "step": "Split reads by sample", "started": 1000.0, "finished": 2000.0}),
        encoding="utf-8")
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        # without the run it belonged to there is nothing to look up
        try:
            urllib.request.urlopen(base + "/api/job/gone")
            assert False
        except urllib.error.HTTPError as e:
            assert e.code == 404 and "restarted" in json.loads(e.read())["hint"]
        # with it, the truth is reported instead of a frozen "running"
        r = json.loads(urllib.request.urlopen(
            base + "/api/job/gone?run=r1_20260101-000000").read())
        assert r["state"] == "failed" and r["from_saved_state"] is True
        assert r["elapsed"] == 1000 and "Resume" in r["note"]
    finally:
        srv.shutdown()


def test_the_job_endpoint_sends_the_clock_the_page_needs():
    """The page counts seconds itself; an elapsed figure that only moves when a poll succeeds
    freezes the moment one fails."""
    from pathlib import Path
    src = (Path(web.__file__)).read_text(encoding="utf-8")
    assert '"started": j["started"]' in src and '"now": time.time()' in src
    page = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert "function tickClock" in page and "S.clock=setInterval(tickClock,1000)" in page
    assert "fmtDur" in page, "elapsed should read as 1h 02m 05s, not 3725s"
    assert "not updating (reconnecting" in page, "a failed poll must say so, not freeze silently"


def test_console_views_are_tabs_not_buttons():
    from pathlib import Path
    page = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert 'class="tabs" role="tablist"' in page
    assert "#ch .tabs button.on{background:transparent" in page, "a selected tab must not look like a pressed button"
    assert 'aria-selected' in page


def test_deleting_a_run_needs_confirmation_and_refuses_a_running_one(tmp_path):
    """Deleting a run folder removes results that may be the only copy, so it is deliberate:
    named, confirmed, refused while the run is going, and recorded."""
    runs = tmp_path / "runs"
    (runs / "r1_20260101-000000").mkdir(parents=True)
    (runs / "r1_20260101-000000" / "report.html").write_text("x", encoding="utf-8")
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"

    def post(body):
        req = urllib.request.Request(base + "/api/run/delete", data=json.dumps(body).encode(),
                                     method="POST", headers={"Content-Type": "application/json"})
        try:
            return 200, json.loads(urllib.request.urlopen(req).read())
        except urllib.error.HTTPError as e:
            return e.code, json.loads(e.read())
    try:
        code, r = post({"run": "r1_20260101-000000"})            # no confirmation
        assert code >= 400 and "cannot be undone" in r["error"]
        code, r = post({"run": "../outside", "confirm": True})   # outside the working folder
        assert code >= 400
        assert (runs / "r1_20260101-000000").exists()            # nothing removed yet
        web.JOBS["j"] = {"state": "running", "run": "r1_20260101-000000", "label": "x",
                         "started": 0, "log": "", "step": "", "step_no": 0, "steps": [],
                         "progress_file": None}
        try:
            code, r = post({"run": "r1_20260101-000000", "confirm": True})
            assert code >= 400 and "cancel it" in r["error"]
        finally:
            web.JOBS.pop("j", None)
        code, r = post({"run": "r1_20260101-000000", "confirm": True})
        assert code == 200 and r["deleted"] == "r1_20260101-000000" and r["files"] == 1
        assert not (runs / "r1_20260101-000000").exists()
    finally:
        srv.shutdown()


def test_the_console_bar_does_not_spend_space_on_the_word_console():
    from pathlib import Path
    page = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert '<div id="ch"><b>Console</b>' not in page
    assert 'id="i-trash"' in page and 'data-del=' in page, "a run should be discardable from the list"


def test_the_page_is_re_read_when_it_changes_on_disk(tmp_path, monkeypatch):
    """The Reload button promises to ignore caches, but the stalest cache was the server's own
    copy, read once at startup: the only way to see an updated page was to restart it."""
    src = tmp_path / "wizard.html"
    src.write_text("<html>one __BUILD__</html>", encoding="utf-8")
    monkeypatch.setattr(web, "PAGE_SRC", src)
    web._build_page()
    first = web.current_page()
    assert b"one" in first
    import time as _t
    _t.sleep(0.01)
    src.write_text("<html>two __BUILD__</html>", encoding="utf-8")
    second = web.current_page()
    assert b"two" in second and b"one" not in second
    assert b"__BUILD__" not in second, "the build id should be stamped in"


def test_the_app_shell_is_not_cached_by_the_browser(tmp_path):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
    srv.no_token = True
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        r = urllib.request.urlopen(f"http://127.0.0.1:{srv.server_address[1]}/")
        assert "no-store" in (r.headers.get("Cache-Control") or "")
    finally:
        srv.shutdown()


def test_a_hard_reload_button_exists_and_keeps_the_session_key():
    from pathlib import Path
    page = (Path(web.__file__).parent / "data" / "wizard.html").read_text(encoding="utf-8")
    assert 'id="hreload"' in page and 'id="i-refresh"' in page
    # it must not drop the token: that would land the user on "Forbidden" rather than the app
    assert "new URL(location.href)" in page and "searchParams.set('r'" in page


def test_two_servers_on_one_host_do_not_share_a_session_cookie(tmp_path):
    """A second GenoSuv server on another port must not overwrite the first one's access cookie (the cause of 'Failed to fetch')."""
    import threading
    from http.server import ThreadingHTTPServer
    names = []
    for _ in range(2):
        srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path))
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        try:
            import urllib.request
            r = urllib.request.urlopen(f"http://127.0.0.1:{srv.server_address[1]}/?t={web.SESSION_TOKEN}")
            names.append((r.headers.get("Set-Cookie") or "").split("=")[0])
        finally:
            srv.shutdown()
    assert names[0].startswith("genosuv_token_") and names[0] != names[1]
