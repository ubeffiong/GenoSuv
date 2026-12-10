"""The folder picker and input-detection endpoints only open allowed places (G4)."""
import json
import os
import threading
import urllib.error
import urllib.parse
import urllib.request
from http.server import ThreadingHTTPServer

import pytest
from genosuv import pathguard as G, web, wizard


@pytest.fixture
def world(tmp_path, monkeypatch):
    home = tmp_path / "home"
    (home / "data").mkdir(parents=True)
    (home / ".ssh").mkdir()
    (home / ".ssh" / "id_rsa").write_text("secret")
    other = tmp_path / "other"
    other.mkdir()
    (other / "m.csv").write_text("a,b\n1,2\n")
    (other / "notes.pem").write_text("-----BEGIN-----")
    gh = tmp_path / "gsh"
    gh.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))
    monkeypatch.setenv("GENOSUV_HOME", str(gh))
    monkeypatch.delenv("GENOSUV_BROWSE_ROOTS", raising=False)
    monkeypatch.setattr(G, "_on_data_volume", lambda p: False)      # tmp may sit on another drive: test the explicit roots only
    runs = tmp_path / "runs"
    runs.mkdir()
    return dict(home=home, other=other, runs=runs, gsh=gh, tmp=tmp_path)


def test_home_and_working_folder_are_allowed(world):
    assert G.check(world["home"] / "data", world["runs"]) == (world["home"] / "data").resolve()
    assert G.check(world["runs"], world["runs"])


def test_outside_places_are_refused_until_added(world):
    with pytest.raises(G.PathBlocked, match="outside the places"):
        G.check(world["other"], world["runs"])
    G.add_root(world["other"])
    assert G.check(world["other"] / "m.csv", world["runs"])
    G.remove_root(world["other"])
    with pytest.raises(G.PathBlocked):
        G.check(world["other"], world["runs"])


def test_environment_roots(world, monkeypatch):
    monkeypatch.setenv("GENOSUV_BROWSE_ROOTS", str(world["other"]))
    assert G.check(world["other"], world["runs"])


def test_credential_folders_and_the_settings_folder_are_denied_even_inside_home(world):
    for p in (world["home"] / ".ssh", world["home"] / ".ssh" / "id_rsa", world["gsh"], world["home"] / ".aws" / "credentials"):
        with pytest.raises(G.PathBlocked, match="credentials|settings folder"):
            G.check(p, world["runs"])


@pytest.mark.skipif(os.name != "nt", reason="Windows system folders")
def test_windows_system_folders_are_denied():
    for p in (os.environ.get("SystemRoot", r"C:\Windows"), r"C:\Windows\System32\config", r"C:\Program Files"):
        with pytest.raises(G.PathBlocked, match="system folder"):
            G.check(p)


@pytest.mark.skipif(os.name == "nt", reason="POSIX system folders")
def test_posix_system_folders_are_denied():
    for p in ("/etc", "/etc/passwd", "/proc/self", "/root"):
        with pytest.raises(G.PathBlocked):
            G.check(p)


def test_dotdot_traversal_is_resolved_before_judging(world):
    sneaky = world["home"] / "data" / ".." / ".." / "other" / "m.csv"
    with pytest.raises(G.PathBlocked):
        G.check(sneaky, world["runs"])
    sneaky2 = world["home"] / "data" / ".." / ".ssh" / "id_rsa"
    with pytest.raises(G.PathBlocked, match="credentials"):
        G.check(sneaky2, world["runs"])


def test_a_symlink_out_of_an_allowed_folder_is_followed_and_refused(world):
    link = world["home"] / "data" / "escape"
    try:
        os.symlink(world["other"], link, target_is_directory=True)
    except (OSError, NotImplementedError):
        pytest.skip("cannot create symlinks here")
    with pytest.raises(G.PathBlocked):
        G.check(link, world["runs"])
    listing = wizard.browse(str(world["home"] / "data"), world["runs"])
    assert "escape" not in {e["name"] for e in listing["entries"]}


def test_bad_input():
    for bad in ("", None, "a\x00b"):
        with pytest.raises(G.PathBlocked):
            G.check(bad)


def test_a_whole_drive_or_secret_folder_cannot_be_added(world):
    with pytest.raises(G.PathBlocked):
        G.add_root(world["home"] / ".ssh")
    with pytest.raises(G.PathBlocked):
        G.add_root(os.path.abspath(os.sep))


def test_metadata_preview_limits(world, monkeypatch):
    G.add_root(world["other"])
    assert G.metadata_ok(world["other"] / "m.csv", world["runs"])
    with pytest.raises(G.PathBlocked, match="only table files"):
        G.metadata_ok(world["other"] / "notes.pem", world["runs"])
    with pytest.raises(G.PathBlocked, match="not a file"):
        G.metadata_ok(world["other"], world["runs"])
    monkeypatch.setattr(G, "MAX_TABLE_BYTES", 3)
    with pytest.raises(G.PathBlocked, match="larger"):
        G.metadata_ok(world["other"] / "m.csv", world["runs"])


def test_browse_start_points_are_not_the_whole_disk(world):
    r = wizard.browse("", world["runs"])
    assert r["start"] and {"home", "work"} <= {e["kind"] for e in r["entries"]}
    if os.name == "nt":
        assert not any(e["path"].upper().startswith(G.system_drive() + "\\") and e["kind"] == "drive" for e in r["entries"])


def test_browse_hides_secret_children_and_does_not_offer_a_blocked_parent(world):
    r = wizard.browse(str(world["home"]), world["runs"])
    assert ".ssh" not in {e["name"] for e in r["entries"]}                 # dot-folders are skipped anyway
    G.add_root(world["other"])
    r = wizard.browse(str(world["other"]), world["runs"])
    assert r["parent"] == ""                                               # going up would leave the allowed places


# ---- through the web server
def _srv(tmp):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), web.make_handler(tmp))
    srv.no_token = True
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


def test_endpoints_refuse_blocked_paths_and_the_picker_can_allow_a_folder(world):
    srv, base = _srv(world["tmp"])
    try:
        q = lambda p: urllib.parse.quote(str(p))
        code, j = _call(base, "/api/browse?path=" + q(world["other"]))
        assert code == 403 and j["blocked"] and "Allow this folder" in j["error"]
        for ep in ("/api/detect?path=", "/api/inputs/detect?path=", "/api/inputs/metadata?path="):
            assert _call(base, ep + q(world["other"] / "m.csv"))[0] == 403, ep
        assert _call(base, "/api/inputs/metadata?path=" + q(world["home"] / ".ssh" / "id_rsa"))[0] == 403
        assert _call(base, "/api/inputs/detect?path=" + q(world["home"] / "data") + "&metadata=" + q(world["other"] / "m.csv"))[0] == 403
        code, j = _call(base, "/api/browse/roots", {"path": str(world["home"] / ".ssh")})
        assert code == 403
        code, j = _call(base, "/api/browse/roots", {"path": str(world["other"])})
        assert code == 200 and j["roots"]
        code, j = _call(base, "/api/browse?path=" + q(world["other"]))
        assert code == 200 and {e["name"] for e in j["entries"]} >= {"m.csv"}
        code, j = _call(base, "/api/inputs/metadata?path=" + q(world["other"] / "m.csv"))
        assert code == 200 and j["headers"] == ["a", "b"]
        assert _call(base, "/api/inputs/metadata?path=" + q(world["other"] / "notes.pem"))[0] == 403
        code, j = _call(base, "/api/browse/roots", {"remove": str(world["other"])})
        assert code == 200 and j["roots"] == []
        assert _call(base, "/api/browse?path=" + q(world["other"]))[0] == 403
        assert _call(base, "/api/browse")[1]["start"] is True
    finally:
        srv.shutdown()


def test_the_picker_page_has_the_blocked_path_wiring():
    t = (G.Path(__file__).parent.parent / "genosuv" / "data" / "wizard.html").read_text(encoding="utf-8")
    assert "er.blocked=j.blocked" in t and 'id="pa"' in t and "/api/browse/roots" in t
