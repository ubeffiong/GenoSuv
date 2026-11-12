import json
import os
import string
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from genosuv import web, wizard, workspace

WIN = os.name == "nt"


def unused_drive() -> str:
    for d in "QXYZWVUTS":
        if not Path(f"{d}:\\").exists():
            return d
    pytest.skip("no free drive letter")


def _start(tmp_path, **kw):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path, **kw))
    srv.no_token = True        # the session token is exercised in test_web.test_session_token
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, f"http://127.0.0.1:{srv.server_address[1]}"


def _call(base, path, body=None):
    req = urllib.request.Request(base + path, data=None if body is None else json.dumps(body).encode(),
                                 method="GET" if body is None else "POST", headers={"Content-Type": "application/json"})
    try:
        r = urllib.request.urlopen(req)
        return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


# ---------------------------------------------------------------- validation
def test_check_accepts_existing_and_creatable_folders(tmp_path):
    r = workspace.check(str(tmp_path), probe_wsl=False)
    assert r["ok"] and r["exists"] and not r["will_create"] and r["free"] > 0 and r["kind_label"]
    new = tmp_path / "a" / "b"
    r = workspace.check(str(new), probe_wsl=False)
    assert r["ok"] and r["will_create"] and not new.exists()               # checking never creates anything permanent
    assert not list(tmp_path.glob(".genosuv_write_test*"))                # the write probe cleans up after itself
    assert workspace.check(f'  "{tmp_path}"  ', probe_wsl=False)["ok"]     # quotes/whitespace pasted from Explorer are tolerated


def test_check_rejects_bad_input(tmp_path):
    f = tmp_path / "file.txt"
    f.write_text("x")
    for bad, why in (("", "enter a folder"), ("relative/dir", "full path"), (str(f), "file, not a folder")):
        r = workspace.check(bad, probe_wsl=False)
        assert not r["ok"] and why in r["errors"][0]
    if WIN:
        assert "operating-system" in workspace.check(r"C:\Windows\System32", probe_wsl=False)["errors"][0]
        d = unused_drive()
        r = workspace.check(f"{d}:\\GenoSuvData", probe_wsl=False)
        assert not r["ok"] and "not connected" in r["errors"][0]            # unplugged drive: a clear message, nothing created
        assert not Path(f"{d}:\\").exists()
        r = workspace.check(r"\\server\share\data", probe_wsl=False)
        assert r["kind"] == "network" and not r["ok"]
        assert workspace.is_unc(Path(r"\\server\share\data"))
        with pytest.raises(ValueError, match="network share"):
            workspace.ensure_pipeline_ok(Path(r"\\server\share\data"))      # WSL cannot use UNC paths: refused with the fix
    else:
        assert "operating-system" in workspace.check("/etc/genosuv", probe_wsl=False)["errors"][0]


def test_warnings_for_sync_folders_and_low_space(tmp_path, monkeypatch):
    sync = tmp_path / "OneDrive - Org" / "data"
    r = workspace.check(str(sync), probe_wsl=False)
    assert r["ok"] and any("cloud-sync" in w for w in r["warnings"])
    monkeypatch.setattr(workspace, "LOW_SPACE", 10**18)
    assert any("GB free" in w for w in workspace.check(str(tmp_path), probe_wsl=False)["warnings"])
    (tmp_path / "existing_run").mkdir()
    assert any("already has" in w for w in workspace.check(str(tmp_path), probe_wsl=False)["warnings"])


def test_win_to_wsl_and_unc():
    assert wizard.win_to_wsl(r"E:\My Data\runs") == "/mnt/e/My Data/runs"      # external drive letters map directly


# ---------------------------------------------------------------- persistence and precedence
def test_config_round_trip_and_start_precedence(tmp_path, monkeypatch):
    a, b = tmp_path / "A", tmp_path / "B"
    a.mkdir(); b.mkdir()
    workspace.remember(a)
    workspace.remember(b)
    workspace.remember(a)
    cfg = workspace.load_config()
    assert cfg["workdir"] == str(a) and cfg["recent"][:2] == [str(a), str(b)]            # most recent first, no duplicates
    assert workspace.resolve_start(tmp_path, None, use_config=True).path == a and workspace.resolve_start(tmp_path, None, True).source == "saved"
    assert workspace.resolve_start(tmp_path, None, use_config=False).path == tmp_path.resolve() / "runs"   # tests/legacy: default
    monkeypatch.setenv("GENOSUV_WORKDIR", str(b))
    assert workspace.resolve_start(tmp_path, None, True).path == b                      # env beats saved config
    assert workspace.resolve_start(tmp_path, str(tmp_path / "C"), True).path == tmp_path / "C"   # --workdir beats everything


# ---------------------------------------------------------------- the running server
def test_switch_working_folder_at_runtime(tmp_path):
    srv, base = _start(tmp_path)
    try:
        default = tmp_path.resolve() / "runs"
        code, w = _call(base, "/api/workspace")
        assert code == 200 and w["available"] and Path(w["path"]) == default and w["source"] == "default"
        (default / "old_run").mkdir()
        assert [r["name"] for r in _call(base, "/api/runs")[1]["runs"]] == ["old_run"]
        new = tmp_path / "other_disk" / "genosuv"
        # a missing folder is only created on explicit confirmation
        code, e = _call(base, "/api/workspace/set", {"path": str(new)})
        assert code == 400 and "confirm" in e["error"] and not new.exists()
        code, w = _call(base, "/api/workspace/set", {"path": str(new), "create": True})
        assert code == 200 and Path(w["path"]) == new and new.exists()
        assert _call(base, "/api/runs")[1]["runs"] == []                                  # the new folder is empty: old runs untouched
        assert (default / "old_run").exists()
        assert (new / ".genosuv" / "session_log.txt").exists()                            # logs/tree now live in the chosen folder
        assert "workspace_changed" in (new / ".genosuv" / "session_log.txt").read_text()
        assert workspace.load_config()["workdir"] == str(new)                             # remembered for the next start
        # run folders are created in the chosen folder
        code, j = _call(base, "/api/start", {"kind": "prepare", "run_name": "r1", "samplesheet": str(tmp_path / "nope.csv"),
                                             "metadata": str(tmp_path / "nope.xlsx")})
        assert code == 200 and (new / "r1").is_dir() and not (default / "r1").exists()
        # unusable targets are refused with a reason
        f = tmp_path / "a_file"
        f.write_text("x")
        assert _call(base, "/api/workspace/set", {"path": str(f), "create": True})[0] == 400
        assert _call(base, "/api/workspace/check?path=" + urllib.request.quote(str(f)))[1]["ok"] is False
    finally:
        srv.shutdown()


def test_no_switch_while_a_run_is_active_and_defaults_survive(tmp_path):
    srv, base = _start(tmp_path)
    try:
        assert _call(base, "/api/defaults", {"params": {"min_depth": 33}})[0] == 200
        web.JOBS["busy"] = {"label": "demo", "state": "running", "run": "x", "log": "", "started": 0}
        try:
            code, e = _call(base, "/api/workspace/set", {"path": str(tmp_path / "z"), "create": True})
            assert code == 400 and "run is in progress" in e["error"] and not (tmp_path / "z").exists()
        finally:
            web.JOBS.pop("busy")
        assert _call(base, "/api/workspace/set", {"path": str(tmp_path / "z"), "create": True})[0] == 200
        assert _call(base, "/api/params")[1]["saved"] == {"min_depth": 33}                # personal defaults live in the user's home
    finally:
        srv.shutdown()


def test_unavailable_folder_is_reported_not_replaced(tmp_path):
    missing = (f"{unused_drive()}:\\GenoSuv" if WIN else "/proc/definitely/not/here")
    srv, base = _start(tmp_path, workdir=missing)
    try:
        code, w = _call(base, "/api/workspace")
        assert code == 200 and w["available"] is False and w["path"].replace("/", "\\").lower().startswith(missing.replace("/", "\\").lower()[:3])
        for p in ("/api/runs", "/api/tree?path=", "/api/resumable", "/api/sessions"):
            code, e = _call(base, p)
            assert code == 503 and "not available" in e["error"] and e["workspace"]["available"] is False      # data is refused, not redirected
        assert _call(base, "/api/start", {"kind": "prepare"})[0] == 503
        assert _call(base, "/api/env")[0] == 200 and _call(base, "/api/params")[0] == 200                      # non-data endpoints still work
        assert not (tmp_path / "runs").exists() or not list((tmp_path / "runs").iterdir())                   # nothing was written elsewhere
        # choosing a usable folder recovers the session
        good = tmp_path / "recovered"
        assert _call(base, "/api/workspace/set", {"path": str(good), "create": True})[0] == 200
        assert _call(base, "/api/runs")[0] == 200
    finally:
        srv.shutdown()


def test_saved_folder_that_disappears_then_returns(tmp_path):
    disk = tmp_path / "usb"
    disk.mkdir()
    workspace.remember(disk)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp_path, None, use_config=True))
    srv.no_token = True        # the session token is exercised in test_web.test_session_token
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        assert _call(base, "/api/workspace")[1]["source"] == "saved" and _call(base, "/api/runs")[0] == 200
        import shutil
        shutil.rmtree(disk)                                                  # the drive is unplugged mid-session
        assert _call(base, "/api/runs")[0] == 503                            # noticed immediately, on the next request
        assert _call(base, "/api/workspace/retry", {})[0] == 400             # still gone: retry says so
        disk.mkdir()                                                         # plugged back in
        assert _call(base, "/api/workspace/retry", {})[0] == 200 and _call(base, "/api/runs")[0] == 200
    finally:
        srv.shutdown()
